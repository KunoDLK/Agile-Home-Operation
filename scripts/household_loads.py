"""
Synthetic and CSV-driven non-heating electrical loads (half-hourly kWh per simulation row).
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

try:
    from zoneinfo import ZoneInfo
except Exception:  # pragma: no cover
    ZoneInfo = None  # type: ignore


def _meal_weights_default() -> np.ndarray:
    """24 hourly weights: breakfast, lunch, dinner bumps."""
    w = np.ones(24, dtype=float)
    for h in range(7, 10):
        w[h] = 1.8
    for h in range(12, 15):
        w[h] = 1.5
    for h in range(17, 21):
        w[h] = 2.2
    return w


def _lights_profile_default() -> np.ndarray:
    """48 half-hour relative weights (evening peak)."""
    p = np.ones(48, dtype=float)
    for s in range(28, 44):  # 14:00–22:00
        p[s] = 1.0 + 0.06 * (s - 28)
    p[34:44] *= 1.35
    return p


def _wet_appliance_series(
    df: pd.DataFrame,
    *,
    tz: Any,
    rng: np.random.Generator,
    cycles_per_week: int,
    energy_kwh_per_cycle: float,
    duration_half_hours: int,
    weekdays: List[int],
    window_start_hour_local: int,
    window_end_hour_local: int,
) -> np.ndarray:
    """Rectangular cycles; energy spread evenly over duration_half_hours per row."""
    n = len(df)
    out = np.zeros(n, dtype=float)
    if cycles_per_week <= 0 or duration_half_hours <= 0 or energy_kwh_per_cycle <= 0:
        return out

    dur = int(duration_half_hours)
    kwh_per_step = float(energy_kwh_per_cycle) / float(dur)
    ws = int(window_start_hour_local) * 2
    we = int(window_end_hour_local) * 2
    start_max = we - dur
    if start_max < ws:
        return out

    ts = pd.to_datetime(df["valid_from_utc"], utc=True).dt.tz_convert(tz)
    iso = ts.dt.isocalendar()
    week_key = (iso.year.astype(int) * 100 + iso.week.astype(int)).to_numpy()
    dates = ts.dt.date.to_numpy()
    slot = (ts.dt.hour * 2 + ts.dt.minute // 30).astype(int).to_numpy()

    uniq_weeks = np.unique(week_key)
    allowed = [int(x) for x in weekdays] if weekdays else [0, 1, 2, 3, 4, 5, 6]

    for wk in uniq_weeks:
        idx_w = np.flatnonzero(week_key == wk)
        if idx_w.size == 0:
            continue
        week_dates = np.unique(dates[idx_w])
        candidate_days = [d for d in week_dates.tolist() if pd.Timestamp(d).weekday() in allowed]
        if not candidate_days:
            continue
        for _ in range(cycles_per_week):
            placed = False
            for _attempt in range(120):
                day = rng.choice(candidate_days)
                start_slot = int(rng.integers(ws, start_max + 1))
                mask = (dates == day) & (slot >= start_slot) & (slot < start_slot + dur)
                ii = np.flatnonzero(mask)
                if ii.size == dur:
                    out[ii] += kwh_per_step
                    placed = True
                    break
            if not placed:
                break
    return out


def build_household_load_kwh_series(df: pd.DataFrame, cfg: Dict[str, Any]) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """
    Returns (total_kwh_per_row, per_category arrays same length as df).
    Categories: always_on, lights, cooking, washing_machine, dishwasher (zeros if disabled).
    """
    n = len(df)
    zero = np.zeros(n, dtype=float)
    breakdown: Dict[str, np.ndarray] = {
        "always_on": zero.copy(),
        "lights": zero.copy(),
        "cooking": zero.copy(),
        "washing_machine": zero.copy(),
        "dishwasher": zero.copy(),
    }

    if not cfg or not cfg.get("enabled", False):
        return zero.copy(), breakdown

    mode = str(cfg.get("mode", "synthetic")).lower()
    if mode == "csv":
        path = str(cfg.get("csv_path", "data/household_load_2025_30min.csv"))
        if not os.path.isfile(path):
            raise FileNotFoundError(f"household_electricity mode csv but missing file: {path}")
        sp = pd.read_csv(path)
        sp["valid_from_utc"] = pd.to_datetime(sp["valid_from_utc"], utc=True)
        if "other_load_kwh" in sp.columns:
            sp["other_load_kwh"] = pd.to_numeric(sp["other_load_kwh"], errors="coerce").fillna(0.0)
            m = df[["valid_from_utc"]].merge(sp[["valid_from_utc", "other_load_kwh"]], on="valid_from_utc", how="left")
            total = m["other_load_kwh"].fillna(0.0).to_numpy(dtype=float)
        elif "other_load_kw" in sp.columns:
            sp["other_load_kw"] = pd.to_numeric(sp["other_load_kw"], errors="coerce").fillna(0.0)
            m = df[["valid_from_utc", "dt_s"]].merge(sp[["valid_from_utc", "other_load_kw"]], on="valid_from_utc", how="left")
            kw = m["other_load_kw"].fillna(0.0).to_numpy(dtype=float)
            dt_h = m["dt_s"].to_numpy(dtype=float) / 3600.0
            total = kw * dt_h
        else:
            raise ValueError(f"PV-style household CSV {path} must contain other_load_kwh or other_load_kw")
        breakdown["always_on"] = total  # stash full csv series in one bucket for plotting/debug
        return total.astype(float), breakdown

    if ZoneInfo is None:
        raise RuntimeError("household_electricity synthetic mode requires zoneinfo (Python 3.9+)")
    tz = ZoneInfo(str(cfg.get("timezone", "Europe/London")))
    seed = int(cfg.get("random_seed", 42))

    dt_s = df["dt_s"].to_numpy(dtype=float)
    dt_h = dt_s / 3600.0

    always_kw = float(cfg.get("always_on_kw", 0.0))
    if always_kw > 0:
        breakdown["always_on"] = always_kw * dt_h

    lights_cfg = cfg.get("lights") or {}
    if isinstance(lights_cfg, dict) and lights_cfg.get("enabled", True):
        raw = lights_cfg.get("profile_w_by_half_hour")
        if isinstance(raw, list) and len(raw) >= 48:
            prof = np.array([float(x) for x in raw[:48]], dtype=float)
        else:
            prof = _lights_profile_default()
        prof = np.maximum(prof, 0.0)
        ts = pd.to_datetime(df["valid_from_utc"], utc=True).dt.tz_convert(tz)
        slot = (ts.dt.hour * 2 + ts.dt.minute // 30).astype(int).to_numpy()
        w_slot = prof[slot] / 1000.0
        lights_kwh = w_slot * dt_h
        ann = lights_cfg.get("annual_kwh")
        if ann is not None and float(ann) > 0 and lights_kwh.sum() > 0:
            lights_kwh = lights_kwh * (float(ann) / float(lights_kwh.sum()))
        breakdown["lights"] = lights_kwh.astype(float)

    cook_cfg = cfg.get("cooking") or {}
    if isinstance(cook_cfg, dict) and cook_cfg.get("enabled", True):
        annual = float(cook_cfg.get("annual_kwh", 0.0))
        if annual > 0:
            mw = cook_cfg.get("meal_weight_by_hour")
            if isinstance(mw, dict):
                w24 = np.ones(24, dtype=float)
                for k, v in mw.items():
                    w24[int(k) % 24] = float(v)
            elif isinstance(mw, list) and len(mw) >= 24:
                w24 = np.array([float(x) for x in mw[:24]], dtype=float)
            else:
                w24 = _meal_weights_default()
            w24 = np.maximum(w24, 0.0)
            day_slot_weight = np.repeat(w24, 2)
            ssum = float(day_slot_weight.sum())
            if ssum <= 0:
                day_slot_weight = np.ones(48, dtype=float)
                ssum = 48.0
            daily_kwh = annual / 365.25
            ts = pd.to_datetime(df["valid_from_utc"], utc=True).dt.tz_convert(tz)
            slot = (ts.dt.hour * 2 + ts.dt.minute // 30).astype(int).to_numpy()
            per_step = daily_kwh * (day_slot_weight[slot] / ssum)
            breakdown["cooking"] = per_step.astype(float)

    def _wet(name: str, *, seed_offset: int = 0) -> None:
        sub = cfg.get(name) or {}
        if not isinstance(sub, dict) or not sub.get("enabled", False):
            return
        rng_w = np.random.default_rng(seed + int(seed_offset))
        arr = _wet_appliance_series(
            df,
            tz=tz,
            rng=rng_w,
            cycles_per_week=int(sub.get("cycles_per_week", 0)),
            energy_kwh_per_cycle=float(sub.get("energy_kwh_per_cycle", 0.0)),
            duration_half_hours=int(sub.get("duration_half_hours", 4)),
            weekdays=[int(x) for x in sub.get("weekdays", [0, 1, 2, 3, 4, 5, 6])],
            window_start_hour_local=int(sub.get("window_start_hour_local", 7)),
            window_end_hour_local=int(sub.get("window_end_hour_local", 22)),
        )
        breakdown[name] = arr

    _wet("washing_machine", seed_offset=0)
    _wet("dishwasher", seed_offset=2048)

    total = np.zeros(n, dtype=float)
    for v in breakdown.values():
        total += v
    return total.astype(float), breakdown
