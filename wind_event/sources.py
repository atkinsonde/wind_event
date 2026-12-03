"""NOAA station and gridded data readers."""
from __future__ import annotations
from pathlib import Path
import io
import warnings
import numpy as np
import pandas as pd
import requests

GHCNH_BASE = "https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access"


def _utc(value):
    return pd.Timestamp(value, tz="UTC") if pd.Timestamp(value).tzinfo is None else pd.Timestamp(value).tz_convert("UTC")


def fetch_ghcnh_station(station_id: str, start, end, *, cache_dir=".wind_event_cache", format="parquet", timeout=120) -> pd.DataFrame:
    """Fetch one NOAA GHCNh station, retaining its period-of-record data in cache.

    NCEI publishes annual station Parquet files. Use ``format='psv'`` to request the
    station period-of-record PSV file instead (which can be large). Dates are UTC.
    GHCNh wind speed is m/s; 999 is treated as missing for direction.
    """
    station = station_id.strip().upper()
    if not station or any(ch not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-" for ch in station):
        raise ValueError("station_id must be a plain GHCNh station identifier")
    begin, finish = _utc(start), _utc(end)
    if finish < begin:
        raise ValueError("end must not precede start")
    cache = Path(cache_dir).expanduser()
    cache.mkdir(parents=True, exist_ok=True)
    if format not in {"parquet", "psv"}:
        raise ValueError("format must be 'parquet' or 'psv'")
    tables = []
    if format == "psv":
        path = cache / f"{station}.psv"
        url = f"{GHCNH_BASE}/by-station/{station}.psv"
        _download(url, path, timeout)
        raw = pd.read_csv(path, sep="|", low_memory=False)
        tables.append(raw)
    else:
        for year in range(begin.year, finish.year + 1):
            path = cache / f"{station}_{year}.parquet"
            url = f"{GHCNH_BASE}/by-year/{year}/parquet/GHCNh_{station}_{year}.parquet"
            if _download(url, path, timeout):
                tables.append(pd.read_parquet(path))
    if not tables:
        return pd.DataFrame(columns=["time", "speed", "direction"])
    raw = pd.concat(tables, ignore_index=True)
    columns = {str(c).strip().lower(): c for c in raw.columns}
    time_col = next((columns[k] for k in ("date", "datetime", "time") if k in columns), None)
    if time_col is None:
        raise ValueError(f"No observation time column found in GHCNh columns: {list(raw.columns)}")
    def find(*names):
        return next((columns[n] for n in names if n in columns), None)
    speed_col = find("wind_speed", "wind speed")
    direction_col = find("wind_direction", "wind direction")
    if speed_col is None or direction_col is None:
        raise ValueError("GHCNh file must contain wind_speed and wind_direction")
    out = pd.DataFrame({"time": pd.to_datetime(raw[time_col], utc=True, errors="coerce"),
                        "speed": pd.to_numeric(raw[speed_col], errors="coerce"),
                        "direction": pd.to_numeric(raw[direction_col], errors="coerce")})
    out.loc[(out.direction < 0) | (out.direction >= 360), "direction"] = np.nan
    out.loc[(out.speed < 0) | (out.speed >= 999), "speed"] = np.nan
    out = out.dropna(subset=["time"])
    return out.loc[out.time.between(begin, finish)].sort_values("time").drop_duplicates("time").reset_index(drop=True)


def _download(url: str, path: Path, timeout: int):
    if path.exists() and path.stat().st_size:
        return
    response = requests.get(url, timeout=timeout)
    if response.status_code == 404:
        return False
    response.raise_for_status()
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_bytes(response.content)
    temporary.replace(path)
    return True


def _coord_name(ds, names):
    for name in names:
        if name in ds.coords or name in ds.dims:
            return name
    raise ValueError(f"Could not find coordinate among {names}; available: {list(ds.coords)}")


def load_grid_netcdf(path_or_glob, *, start=None, end=None, latitude=None, longitude=None, bbox=None,
                     speed_var="speed", direction_var="direction", u_var=None, v_var=None) -> pd.DataFrame:
    """Read NetCDF/GRIB with xarray and return time, latitude, longitude, speed, direction.

    Select one nearest grid cell with latitude/longitude, or all cells in a bbox
    ``(south, west, north, east)``. Provide speed/direction variables or u/v components.
    """
    try:
        import xarray as xr
    except ImportError as exc:
        raise ImportError("Install wind-event[grid] to read gridded data") from exc
    path = str(path_or_glob)
    engine = "cfgrib" if path.lower().endswith((".grb", ".grib", ".grb2", ".grib2")) else None
    ds = xr.open_mfdataset(path, combine="by_coords", engine=engine, parallel=False) if any(c in path for c in "*?[") else xr.open_dataset(path, engine=engine)
    try:
        tname = _coord_name(ds, ("time", "valid_time"))
        latname = _coord_name(ds, ("latitude", "lat"))
        lonname = _coord_name(ds, ("longitude", "lon"))
        if start is not None: ds = ds.sel({tname: slice(_utc(start), None)})
        if end is not None: ds = ds.sel({tname: slice(None, _utc(end))})
        if latitude is not None and longitude is not None:
            # NARR uses a projected grid: select the closest cell in geographic coordinates.
            lat = ds[latname]; lon = ds[lonname]
            dist = (lat - latitude) ** 2 + (((lon - longitude + 180) % 360) - 180) ** 2
            iy, ix = np.unravel_index(int(dist.argmin()), dist.shape)
            spatial_dims = lat.dims
            indexers = {spatial_dims[0]: iy, spatial_dims[1]: ix} if len(spatial_dims) == 2 else {spatial_dims[0]: iy}
            ds = ds.isel(indexers)
        elif bbox is not None:
            south, west, north, east = bbox
            lat = ds[latname]; lon = ds[lonname]
            mask = (lat >= south) & (lat <= north)
            lon_norm = ((lon + 180) % 360) - 180
            west, east = ((west + 180) % 360) - 180, ((east + 180) % 360) - 180
            mask &= ((lon_norm >= west) & (lon_norm <= east)) if west <= east else ((lon_norm >= west) | (lon_norm <= east))
            ds = ds.where(mask, drop=True)
        elif latitude is not None or longitude is not None:
            raise ValueError("latitude and longitude must be supplied together")
        if u_var and v_var:
            u, v = ds[u_var], ds[v_var]
            speed = np.hypot(u, v)
            direction = (270.0 - np.rad2deg(np.arctan2(v, u))) % 360
        else:
            speed, direction = ds[speed_var], ds[direction_var]
        out = xr.Dataset({"speed": speed, "direction": direction}).to_dataframe().reset_index()
        renames = {tname: "time", latname: "latitude", lonname: "longitude"}
        out = out.rename(columns=renames)
        out["time"] = pd.to_datetime(out.time, utc=True)
        return out.dropna(subset=["speed"]).reset_index(drop=True)
    finally:
        ds.close()


def load_narr_grib(paths, *, start=None, end=None, latitude=None, longitude=None, bbox=None,
                   u_var="u-component_of_wind_height_above_ground", v_var="v-component_of_wind_height_above_ground") -> pd.DataFrame:
    """Read downloaded NOAA NARR-A GRIB files (3-hourly, UTC) using cfgrib."""
    return load_grid_netcdf(paths, start=start, end=end, latitude=latitude, longitude=longitude,
                            bbox=bbox, u_var=u_var, v_var=v_var)
