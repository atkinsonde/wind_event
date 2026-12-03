# wind-event

Python translation of the event logic in `Tides_read.sas` and `Tides_read_2012.sas`, with NOAA GHCNh station downloads and readers for gridded NetCDF/GRIB data.

## What the SAS programs do

The two main SAS files have the same duplicated `wind_events` and `surge_events` macros. Both flag observations above a threshold, bridge short lulls, extend the event while speed remains above 70% of the threshold, linearly expand between selected observations, and summarize the upper half of each event. The reported fields include event start/end and duration, peak wind, upper-half mean wind, upper-half mean direction, and upper-half duration. The historical defaults are 12 wind-speed units and a strict `core duration > 12` cutoff; surge events use a threshold of 4.

The 2012 revision processes 2000–2012 instead of 2002–2006, changes Windows paths, and applies a 3.3 tide-unit conversion to selected years. It also calculates a cosine-projected wind component relative to 180 degrees, but the event macro still uses raw speed: the projected speed assignment is commented out. The 2007 and 2012 versions otherwise have no material difference in event identification.

Both scripts select 00, 06, 12, and 18 UTC observations. Although they set a `duration=6` macro variable, it is not used by the SAS logic and the SAS source does not actually create an hourly time series. This package makes hourly linear interpolation explicit when calculating the event core statistics. Gaps beyond six hours are left missing.

## Install

```bash
cd wind_event
python -m pip install -e .
# For gridded files:
python -m pip install -e '.[grid]'
# For NOAA annual Parquet files, also install an engine:
python -m pip install -e '.[parquet]'
```

## NOAA GHCNh station example

GHCNh replaces ISD. NCEI publishes data as bulk annual station Parquet files or a station period-of-record PSV file; this client downloads and caches the annual Parquet files needed for the requested date range. NCEI's GHCNh page describes the current access formats and wind fields: [GHCNh access](https://www.ncei.noaa.gov/products/global-historical-climatology-network-hourly).

```python
from wind_event import EventConfig, detect_events, fetch_ghcnh_station

hourly = fetch_ghcnh_station(
    "USW00026617", "2000-01-01", "2000-12-31 23:59:59",
    cache_dir=".cache/ghcnh",
)
events = detect_events(hourly, EventConfig(
    threshold=12,                 # GHCNh wind speed is m/s
    min_core_duration_hours=12,
    direction_min=135, direction_max=225,  # meteorological FROM direction
))
events.to_csv("nome-events.csv", index=False)
```

NOAA maintains station IDs and records in GHCNh; select a station ID for the desired site before fetching. Events with no valid core wind direction are excluded if a sector filter is requested. The direction bounds can wrap through north, e.g. `direction_min=300, direction_max=40`.

CLI equivalent:

```bash
wind-event station USW00026617 2000-01-01 2000-12-31 --threshold 12 --direction 135 225 -o events.csv
```

## Gridded data and NARR

The reader accepts local NetCDF or GRIB files via xarray. For NARR, download the desired NARR-A GRIB files from NOAA's [NARR archive](https://www.ncei.noaa.gov/data/north-american-regional-reanalysis/access/3-hourly/). NARR is 3-hourly at 00, 03, ..., 21 UTC and uses earth-relative winds; it is not hourly. The package converts U/V components to speed and meteorological FROM direction, and the event summaries linearly interpolate between source times. NARR provides date coverage 1979–2014 and an approximately 32-km grid ([NOAA NARR documentation](https://www.ncei.noaa.gov/products/weather-climate-models/north-american-regional)).

```python
from wind_event import EventConfig, detect_events, load_narr_grib

data = load_narr_grib(
    "data/narr-a_200010*.grb",
    start="2000-10-01", end="2000-10-31 23:59:59",
    latitude=64.5, longitude=-165.4,  # nearest grid cell
)
events = detect_events(data, EventConfig(threshold=12))
```

To select all cells in a box, use `bbox=(south, west, north, east)` instead of latitude/longitude. The output includes latitude and longitude for each cell; call `detect_events` separately for each `(latitude, longitude)` group. You may pass `u_var`/`v_var` if the GRIB variable names differ from the NARR defaults. Generic NetCDF input is available with `load_grid_netcdf` and explicit variable names.

CLI example for already downloaded NARR files:

```bash
wind-event narr 'data/narr-a_200010*.grb' 2000-10-01 2000-10-31 --point 64.5 -165.4 --threshold 12 -o narr-events.csv
```

## Event definition and outputs

`EventConfig` defaults preserve the main wind macro settings: threshold 12, lull fraction 0.7, minimum core duration strictly greater than 12 hours, and maximum synoptic duration 350 hours. The threshold is expressed in the same units as the input speed. The macro uses 12 in the original `NO_MET` file units; the SAS files do not document those units clearly enough to assume a direct conversion to GHCNh. GHCNh wind speed is in m/s, so set the threshold in m/s for GHCNh. The event macro uses an inclusive `GE` comparison; the source preparation uses strict `>`, which only differs for observations exactly equal to the threshold.

A direction sector filters completed events by the circular mean FROM direction of the core winds, preserving event boundaries through lulls. This is distinct from the old projected-speed experiment: define the offshore sector for the site based on its shoreline orientation. Output event columns are `start`, `end`, `duration_hours`, `threshold_hours`, `core_duration_hours`, `core_mean_speed`, `max_speed`, and `core_mean_direction`, plus year/month and event ID. `threshold_hours` is estimated from the observed cadence. Direction is a circular mean, so directions near 0/360 degrees are handled correctly.

The SAS lulling loops rely on ordered, regular input rows. This implementation sorts and de-duplicates timestamps, treats missing speeds as breaks, and bridges one intervening sample when its speed is at least 70% of the threshold. Review and tune the threshold and direction sector for the station/grid and the intended coastal exposure before interpreting results.
