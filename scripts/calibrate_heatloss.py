from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from typing import Callable, Optional

import pandas as pd


SECONDS_PER_KWH = 3_600_000.0  # W*s per kWh


@dataclass(frozen=True)
class HeatLossCalibration:
    hlc_w_per_k: float
    tin_c: float
    annual_heat_kwh: float
    degree_seconds: float


def load_temperature_30min(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"valid_from_utc", "valid_to_utc", "temp_c"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    df["valid_from_utc"] = pd.to_datetime(df["valid_from_utc"], utc=True)
    df["valid_to_utc"] = pd.to_datetime(df["valid_to_utc"], utc=True)
    df["temp_c"] = pd.to_numeric(df["temp_c"], errors="coerce")
    if df["temp_c"].isna().any():
        bad = int(df["temp_c"].isna().sum())
        raise ValueError(f"Found {bad} invalid temp_c values in {path}")

    df = df.sort_values("valid_from_utc").reset_index(drop=True)
    df["dt_s"] = (df["valid_to_utc"] - df["valid_from_utc"]).dt.total_seconds()
    if (df["dt_s"] <= 0).any():
        raise ValueError("Found non-positive interval durations in temperature data")
    return df


def compute_degree_seconds(df_temp: pd.DataFrame, *, tin_c: float) -> float:
    delta_k = (tin_c - df_temp["temp_c"]).clip(lower=0.0)
    return float((delta_k * df_temp["dt_s"]).sum())


def calibrate_hlc(
    *,
    df_temp: pd.DataFrame,
    tin_c: float,
    annual_heat_kwh: float,
) -> HeatLossCalibration:
    degree_seconds = compute_degree_seconds(df_temp, tin_c=tin_c)
    if degree_seconds <= 0:
        raise ValueError("Degree-seconds is zero; check Tin and temperature data")

    hlc = (annual_heat_kwh * SECONDS_PER_KWH) / degree_seconds  # W/K
    return HeatLossCalibration(
        hlc_w_per_k=float(hlc),
        tin_c=float(tin_c),
        annual_heat_kwh=float(annual_heat_kwh),
        degree_seconds=float(degree_seconds),
    )


def heat_demand_series_kwh(
    df_temp: pd.DataFrame,
    *,
    tin_c: float,
    hlc_w_per_k: float,
) -> pd.DataFrame:
    out = df_temp[["valid_from_utc", "valid_to_utc", "temp_c", "dt_s"]].copy()
    out = out.rename(columns={"temp_c": "t_out_c"})
    out["t_in_c"] = float(tin_c)
    out["delta_t_k"] = (out["t_in_c"] - out["t_out_c"]).clip(lower=0.0)
    out["heat_w"] = float(hlc_w_per_k) * out["delta_t_k"]
    out["heat_kwh"] = (out["heat_w"] * out["dt_s"]) / SECONDS_PER_KWH

    out["valid_from_utc"] = out["valid_from_utc"].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    out["valid_to_utc"] = out["valid_to_utc"].dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    return out[
        [
            "valid_from_utc",
            "valid_to_utc",
            "t_out_c",
            "t_in_c",
            "delta_t_k",
            "heat_kwh",
        ]
    ]


# Placeholder COP interface for the next step.
COPFunction = Callable[[pd.Series], pd.Series]


def cop_placeholder(t_out_c: pd.Series) -> pd.Series:
    """
    Placeholder: constant COP=3.0. Replace with a real curve later.
    """
    return pd.Series(3.0, index=t_out_c.index, dtype="float64")


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def main(argv: Optional[list[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--temp-csv", default="data/temperature_2025_30min.csv")
    p.add_argument("--tin", type=float, default=20.0)
    p.add_argument("--annual-heat-kwh", type=float, default=7889.0)
    p.add_argument("--out-dir", default="data")
    p.add_argument("--out-file", default="heat_demand_2025_30min.csv")
    args = p.parse_args(argv)

    df_temp = load_temperature_30min(args.temp_csv)
    cal = calibrate_hlc(df_temp=df_temp, tin_c=args.tin, annual_heat_kwh=args.annual_heat_kwh)

    df_heat = heat_demand_series_kwh(df_temp, tin_c=cal.tin_c, hlc_w_per_k=cal.hlc_w_per_k)
    ensure_dir(args.out_dir)
    out_path = os.path.join(args.out_dir, args.out_file)
    df_heat.to_csv(out_path, index=False)

    print("Heat-loss calibration")
    print(f"- Tin (°C): {cal.tin_c:g}")
    print(f"- Annual heat target (kWh): {cal.annual_heat_kwh:g}")
    print(f"- Degree-seconds (K·s): {cal.degree_seconds:.6g}")
    print(f"- Calibrated HLC (W/K): {cal.hlc_w_per_k:.6g}")
    print(f"- Wrote: {out_path}")
    print(f"- Sum heat_kwh (kWh): {df_heat['heat_kwh'].sum():.6g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

