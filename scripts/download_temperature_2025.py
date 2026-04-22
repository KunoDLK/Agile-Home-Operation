from __future__ import annotations

import argparse
import os
import time
from datetime import datetime, timedelta, timezone
from typing import List, Optional, Tuple

import pandas as pd
import requests


OPEN_METEO_ARCHIVE = "https://archive-api.open-meteo.com/v1/archive"


def _ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def _dates_for_year_plus_one_day(year: int) -> Tuple[str, str]:
    """
    Fetch slightly beyond the end of the year so we can interpolate the final 23:30 interval.
    """
    return (f"{year:04d}-01-01", f"{year + 1:04d}-01-01")


def fetch_hourly_temperature_2m_utc(
    *,
    lat: float,
    lon: float,
    year: int,
    session: Optional[requests.Session] = None,
) -> pd.DataFrame:
    """
    Fetch hourly temperature_2m from Open-Meteo Archive in UTC.
    Returns a DataFrame indexed by UTC timestamps (hourly).
    """
    start_date, end_date = _dates_for_year_plus_one_day(year)
    params = {
        "latitude": str(lat),
        "longitude": str(lon),
        "start_date": start_date,
        "end_date": end_date,
        "hourly": "temperature_2m",
        "timezone": "UTC",
    }

    s = session or requests.Session()
    resp = s.get(OPEN_METEO_ARCHIVE, params=params, timeout=60)
    resp.raise_for_status()
    payload = resp.json()

    hourly = payload.get("hourly") or {}
    times = hourly.get("time") or []
    temps = hourly.get("temperature_2m") or []
    if not isinstance(times, list) or not isinstance(temps, list) or len(times) != len(temps):
        raise ValueError("Unexpected Open-Meteo response shape for hourly data")

    if not times:
        return pd.DataFrame(columns=["temp_c"]).set_index(pd.DatetimeIndex([], tz="UTC"))

    idx = pd.to_datetime(times, utc=True)
    df = pd.DataFrame({"temp_c": pd.to_numeric(temps, errors="coerce")}, index=idx)
    df.index.name = "valid_from_utc"
    return df


def to_half_hourly(df_hourly: pd.DataFrame) -> pd.DataFrame:
    """
    Convert hourly to 30-minute timestamps by time interpolation.
    Output index is half-hourly in UTC.
    """
    if df_hourly.empty:
        return df_hourly

    # Ensure monotonic index
    df = df_hourly.sort_index()

    # Create half-hourly grid inclusive of last hour, then interpolate.
    start = df.index.min()
    end = df.index.max()
    half_hour_index = pd.date_range(start=start, end=end, freq="30min", tz="UTC")

    out = df.reindex(half_hour_index)
    out["temp_c"] = out["temp_c"].interpolate(method="time", limit_direction="both")
    out.index.name = "valid_from_utc"
    return out


def add_valid_to_column(df_half_hour: pd.DataFrame) -> pd.DataFrame:
    df = df_half_hour.copy()
    df["valid_to_utc"] = (df.index + pd.Timedelta(minutes=30)).strftime("%Y-%m-%dT%H:%M:%SZ")
    df = df.reset_index()
    df["valid_from_utc"] = df["valid_from_utc"].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    return df[["valid_from_utc", "valid_to_utc", "temp_c"]]


def slice_to_year(df_half_hour: pd.DataFrame, *, year: int) -> pd.DataFrame:
    if df_half_hour.empty:
        return df_half_hour
    start = pd.Timestamp(datetime(year, 1, 1, tzinfo=timezone.utc))
    end = pd.Timestamp(datetime(year + 1, 1, 1, tzinfo=timezone.utc))
    return df_half_hour[(df_half_hour.index >= start) & (df_half_hour.index < end)]


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--lat", type=float, default=54.4942814, help="Latitude (default: user-provided home coords)")
    p.add_argument("--lon", type=float, default=-1.3584102, help="Longitude (default: user-provided home coords)")
    p.add_argument("--out-dir", default="data")
    p.add_argument("--out-file", default=None, help="Output CSV name (default: temperature_<year>_30min.csv)")
    args = p.parse_args(argv)

    df_hourly = fetch_hourly_temperature_2m_utc(lat=args.lat, lon=args.lon, year=args.year)
    df_30 = to_half_hourly(df_hourly)
    df_30 = slice_to_year(df_30, year=args.year)
    df_out = add_valid_to_column(df_30)

    _ensure_dir(args.out_dir)
    out_file = args.out_file or f"temperature_{args.year}_30min.csv"
    out_path = os.path.join(args.out_dir, out_file)
    df_out.to_csv(out_path, index=False)

    print(f"Wrote: {out_path}")
    print(f"Rows: {len(df_out)}")
    if len(df_out):
        print(f"First: {df_out.iloc[0]['valid_from_utc']}  temp_c={df_out.iloc[0]['temp_c']:.3g}")
        print(f"Last : {df_out.iloc[-1]['valid_from_utc']}  temp_c={df_out.iloc[-1]['temp_c']:.3g}")
    print(f"Location: lat={args.lat}, lon={args.lon} (UTC)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

