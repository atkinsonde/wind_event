"""Event detection, based on the wind_events/surge_events SAS macros."""
from __future__ import annotations
from dataclasses import dataclass
import math
from typing import Iterable
import numpy as np
import pandas as pd

@dataclass(frozen=True)
class EventConfig:
    threshold: float = 12.0
    lull_fraction: float = 0.7
    min_core_duration_hours: float = 12.0
    max_event_duration_hours: float = 350.0
    direction_min: float | None = None
    direction_max: float | None = None
    direction_center: float | None = None
    direction_half_width: float | None = None
    # Input columns are normalized to speed and direction before calling detect_events.
    speed_column: str = "speed"
    direction_column: str = "direction"
    time_column: str = "time"

    def __post_init__(self):
        if self.threshold <= 0:
            raise ValueError("threshold must be positive")
        if not 0 < self.lull_fraction <= 1:
            raise ValueError("lull_fraction must be in (0, 1]")
        if self.min_core_duration_hours < 0 or self.max_event_duration_hours <= 0:
            raise ValueError("durations must be nonnegative and max duration positive")
        if (self.direction_min is None) != (self.direction_max is None):
            raise ValueError("set both direction_min and direction_max")
        if (self.direction_center is None) != (self.direction_half_width is None):
            raise ValueError("set both direction_center and direction_half_width")
        if self.direction_min is not None and self.direction_center is not None:
            raise ValueError("choose either a direction interval or center/half-width")


def _direction_mask(direction: pd.Series, config: EventConfig) -> pd.Series:
    valid = direction.notna() & direction.between(0, 360, inclusive="left")
    if config.direction_min is not None:
        lo, hi = config.direction_min % 360, config.direction_max % 360
        sector = direction.ge(lo) & direction.le(hi) if lo <= hi else (direction.ge(lo) | direction.le(hi))
        return valid & sector
    if config.direction_center is not None:
        delta = ((direction - config.direction_center + 180) % 360) - 180
        return valid & delta.abs().le(config.direction_half_width)
    return valid


def _circular_mean(degrees: Iterable[float]) -> float:
    values = np.asarray(list(degrees), dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return float("nan")
    radians = np.deg2rad(values)
    angle = math.degrees(math.atan2(np.sin(radians).mean(), np.cos(radians).mean())) % 360
    return 0.0 if math.isclose(angle, 360.0, abs_tol=1e-10) else angle


def _bridge_lulls(speed: np.ndarray, selected: np.ndarray, lull: float) -> np.ndarray:
    """Bridge a single low sample between qualifying samples, as SAS does."""
    tagged = selected.copy()
    for i in range(1, len(speed) - 1):
        if tagged[i-1] and tagged[i+1] and not tagged[i] and speed[i] >= lull:
            tagged[i] = True
    # Extend each threshold core through adjacent observations until two consecutive
    # observations are below the lull threshold. This is the SAS lead/tail rule.
    cores = np.flatnonzero(selected)
    for i in cores:
        j = i - 1
        while j >= 0 and not tagged[j]:
            if j - 1 >= 0 and speed[j] < lull and speed[j-1] < lull:
                break
            tagged[j] = True
            j -= 1
        j = i + 1
        while j < len(speed) and not tagged[j]:
            if j + 1 < len(speed) and speed[j] < lull and speed[j+1] < lull:
                break
            tagged[j] = True
            j += 1
    return tagged


def _runs(mask: np.ndarray):
    edges = np.diff(np.r_[False, mask, False].astype(int))
    return zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))


def detect_events(data: pd.DataFrame, config: EventConfig = EventConfig()) -> pd.DataFrame:
    """Return one row per event. Timestamps must be regular hourly or six-hourly.

    Wind direction is meteorological FROM direction in degrees clockwise from north.
    A direction filter excludes out-of-sector samples before event detection.
    """
    required = {config.time_column, config.speed_column, config.direction_column}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"missing required columns: {', '.join(sorted(missing))}")
    frame = data[[config.time_column, config.speed_column, config.direction_column]].copy()
    frame.columns = ["time", "speed", "direction"]
    frame["time"] = pd.to_datetime(frame["time"], utc=True)
    frame["speed"] = pd.to_numeric(frame["speed"], errors="coerce")
    frame["direction"] = pd.to_numeric(frame["direction"], errors="coerce")
    frame.loc[(frame.direction < 0) | (frame.direction >= 360), "direction"] = np.nan
    frame = frame.dropna(subset=["time"]).sort_values("time").drop_duplicates("time", keep="last").reset_index(drop=True)
    frame["direction"] = frame["direction"] % 360
    speed = frame.speed.to_numpy(float)
    valid = np.isfinite(speed)
    threshold = valid & (speed >= config.threshold)
    tagged = _bridge_lulls(np.nan_to_num(speed, nan=-np.inf), threshold,
                           config.lull_fraction * config.threshold)
    # Missing values are hard breaks; they are never bridged.
    tagged &= valid
    times = frame.time
    events = []
    for start, stop in _runs(tagged):
        segment = frame.iloc[start:stop]
        if len(segment) < 2:
            continue
        step_hours = float((times.iloc[start + 1] - times.iloc[start]).total_seconds() / 3600)
        if step_hours <= 0:
            continue
        # SAS creates a linear hourly series between observations; use that for core
        # percentile/mean and duration, while retaining observed peak speed.
        hourly = interpolate_to_hourly(segment, time_column="time", speed_column="speed", direction_column="direction")
        if hourly.empty:
            continue
        median = hourly.speed.quantile(0.5)
        core = hourly.loc[hourly.speed > median]
        start_time, end_time = hourly.time.iloc[0], hourly.time.iloc[-1]
        duration = (end_time - start_time).total_seconds() / 3600
        core_duration = len(core)
        if duration > config.max_event_duration_hours or core_duration <= config.min_core_duration_hours:
            continue
        directions = core.direction.dropna()
        core_direction = _circular_mean(directions)
        if (config.direction_min is not None or config.direction_center is not None):
            if not bool(_direction_mask(pd.Series([core_direction]), config).iloc[0]):
                continue
        events.append({
            "event_id": len(events) + 1,
            "start": start_time,
            "end": end_time,
            "duration_hours": duration,
            "threshold_hours": float((segment.speed >= config.threshold).sum() * step_hours),
            "core_duration_hours": core_duration,
            "core_mean_speed": float(core.speed.mean()) if len(core) else np.nan,
            "max_speed": float(segment.speed.max()),
            "core_mean_direction": core_direction,
            "year": int(start_time.year),
            "month": int(start_time.month),
        })
    return pd.DataFrame(events, columns=["event_id", "start", "end", "duration_hours", "threshold_hours", "core_duration_hours", "core_mean_speed", "max_speed", "core_mean_direction", "year", "month"])


def interpolate_to_hourly(data: pd.DataFrame, *, time_column: str = "time", speed_column: str = "speed", direction_column: str = "direction") -> pd.DataFrame:
    """Linearly interpolate six-hourly (or other regular) observations to hourly.

    Wind direction is interpolated by components to handle wraparound (e.g. 350° to 10°).
    Gaps larger than 6 hours are not filled. End points are retained; no extrapolation.
    """
    frame = data[[time_column, speed_column, direction_column]].copy()
    frame.columns = ["time", "speed", "direction"]
    frame.time = pd.to_datetime(frame.time, utc=True)
    frame = frame.sort_values("time").drop_duplicates("time", keep="last").set_index("time")
    if frame.empty:
        return pd.DataFrame(columns=["time", "speed", "direction"])
    frame.speed = pd.to_numeric(frame.speed, errors="coerce")
    frame.direction = pd.to_numeric(frame.direction, errors="coerce") % 360
    ix = pd.date_range(frame.index.min().ceil("h"), frame.index.max().floor("h"), freq="h", tz="UTC")
    expanded = frame.reindex(frame.index.union(ix)).sort_index()
    expanded["speed"] = expanded.speed.interpolate(method="time", limit=6, limit_area="inside")
    rad = np.deg2rad(expanded.direction)
    expanded["_sin"] = np.sin(rad).interpolate(method="time", limit=6, limit_area="inside")
    expanded["_cos"] = np.cos(rad).interpolate(method="time", limit=6, limit_area="inside")
    expanded["direction"] = np.rad2deg(np.arctan2(expanded._sin, expanded._cos)) % 360
    out = expanded.loc[ix, ["speed", "direction"]].reset_index(names="time")
    return out.dropna(subset=["speed"]).reset_index(drop=True)
