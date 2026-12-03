from __future__ import annotations
import argparse
import pandas as pd
from .core import EventConfig, detect_events, interpolate_to_hourly
from .sources import fetch_ghcnh_station, load_narr_grib


def main():
    parser = argparse.ArgumentParser(prog="wind-event", description="Detect wind events from NOAA GHCNh or local NARR GRIB")
    sub = parser.add_subparsers(dest="source", required=True)
    station = sub.add_parser("station", help="Fetch GHCNh hourly station data")
    station.add_argument("station_id"); station.add_argument("start"); station.add_argument("end")
    station.add_argument("-o", "--output", default="events.csv"); station.add_argument("--threshold", type=float, default=12)
    station.add_argument("--direction", nargs=2, type=float, metavar=("MIN", "MAX"))
    station.add_argument("--cache", default=".wind_event_cache")
    grid = sub.add_parser("narr", help="Analyze already-downloaded NARR-A GRIB files")
    grid.add_argument("paths"); grid.add_argument("start"); grid.add_argument("end")
    grid.add_argument("-o", "--output", default="events.csv"); grid.add_argument("--threshold", type=float, default=12)
    grid.add_argument("--point", nargs=2, type=float, metavar=("LAT", "LON"))
    grid.add_argument("--bbox", nargs=4, type=float, metavar=("SOUTH", "WEST", "NORTH", "EAST"))
    grid.add_argument("--direction", nargs=2, type=float, metavar=("MIN", "MAX"))
    args = parser.parse_args()
    config = EventConfig(threshold=args.threshold,
                         direction_min=args.direction[0] if args.direction else None,
                         direction_max=args.direction[1] if args.direction else None)
    if args.source == "station":
        data = fetch_ghcnh_station(args.station_id, args.start, args.end, cache_dir=args.cache)
        events = detect_events(data, config)
    else:
        data = load_narr_grib(args.paths, start=args.start, end=args.end,
                              latitude=args.point[0] if args.point else None,
                              longitude=args.point[1] if args.point else None, bbox=args.bbox)
        if "latitude" in data and data.latitude.nunique() > 1:
            results = []
            for (lat, lon), part in data.groupby(["latitude", "longitude"]):
                found = detect_events(part.rename(columns={"time": "time", "speed": "speed", "direction": "direction"}), config)
                if not found.empty:
                    found["latitude"], found["longitude"] = lat, lon
                    results.append(found)
            events = pd.concat(results, ignore_index=True) if results else pd.DataFrame()
        else:
            events = detect_events(data, config)
    events.to_csv(args.output, index=False)
    print(f"Wrote {len(events)} events to {args.output}")

if __name__ == "__main__": main()
