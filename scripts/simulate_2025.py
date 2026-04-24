from __future__ import annotations

import argparse
import json
import math
import os
from bisect import bisect_right
from dataclasses import dataclass
from datetime import timedelta
from typing import Any, Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from zoneinfo import ZoneInfo
except Exception:  # pragma: no cover
    ZoneInfo = None  # type: ignore

from household_loads import build_household_load_kwh_series


@dataclass(frozen=True)
class CopGrid:
    t_ambient_c: List[float]
    motor_power_percent: List[float]
    cop: List[List[float]]


def load_json(path: str) -> Dict[str, Any]:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def clamp(x: float, lo: float, hi: float) -> float:
    return max(lo, min(hi, x))


def load_cop_grid(params: Dict[str, Any]) -> CopGrid:
    cm = params["heat_pump"]["cop_map"]
    xs = [float(x) for x in cm["t_ambient_c"]]
    ys = [float(x) for x in cm["motor_power_percent"]]
    z = [[float(v) for v in row] for row in cm["cop"]]
    if len(z) != len(xs):
        raise ValueError("COP map row count must match len(t_ambient_c)")
    for i, row in enumerate(z):
        if len(row) != len(ys):
            raise ValueError(f"COP map row {i} length must match len(motor_power_percent)")
    return CopGrid(t_ambient_c=xs, motor_power_percent=ys, cop=z)


def bilinear_cop(grid: CopGrid, *, t_ambient_c: float, motor_power_percent: float) -> float:
    """
    Bilinear interpolation with clamping to grid bounds.
    """
    xs = grid.t_ambient_c
    ys = grid.motor_power_percent
    z = grid.cop

    if len(xs) < 2 or len(ys) < 2:
        raise ValueError("COP grid needs at least 2 points per axis")

    x = clamp(t_ambient_c, xs[0], xs[-1])
    y = clamp(motor_power_percent, ys[0], ys[-1])

    # Find x interval
    i = max(0, min(len(xs) - 2, next((k for k in range(len(xs) - 1) if xs[k] <= x <= xs[k + 1]), len(xs) - 2)))
    # Find y interval
    j = max(0, min(len(ys) - 2, next((k for k in range(len(ys) - 1) if ys[k] <= y <= ys[k + 1]), len(ys) - 2)))

    x0, x1 = xs[i], xs[i + 1]
    y0, y1 = ys[j], ys[j + 1]
    z00 = z[i][j]
    z01 = z[i][j + 1]
    z10 = z[i + 1][j]
    z11 = z[i + 1][j + 1]

    # Avoid division by zero if malformed grid
    tx = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
    ty = 0.0 if y1 == y0 else (y - y0) / (y1 - y0)

    z0 = z00 * (1 - ty) + z01 * ty
    z1 = z10 * (1 - ty) + z11 * ty
    return float(z0 * (1 - tx) + z1 * tx)


def interp1d(xs: List[float], ys: List[float], x: float) -> float:
    if len(xs) != len(ys) or not xs:
        raise ValueError("interp1d requires equal non-empty arrays")
    x = float(x)
    if x <= xs[0]:
        return float(ys[0])
    if x >= xs[-1]:
        return float(ys[-1])
    i = bisect_right(xs, x) - 1
    x0, x1 = xs[i], xs[i + 1]
    y0, y1 = ys[i], ys[i + 1]
    t = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
    return float(y0 * (1 - t) + y1 * t)


@dataclass
class PcmState:
    temp_c: float
    latent_soc: float  # 0=solid at/ below melt band, 1=liquid at/ above melt band, (0,1)=melting at Tm


@dataclass(frozen=True)
class PcmParams:
    mass_kg: float
    melt_point_c: float
    latent_j_per_kg: float
    cp_solid_j_per_kg_k: float
    cp_liquid_j_per_kg_k: float
    ua_w_per_k: float
    pcm_charge_max_w: float
    pcm_discharge_max_w: float
    house_delivery_max_w: float
    coolant_pump_w: float
    discharge_soc: List[float]
    discharge_scale: List[float]
    superheat_enabled: bool
    max_operating_temp_c: float
    cop_penalty_per_k_above_melt: float


def pcm_latent_capacity_j(p: PcmParams) -> float:
    return p.mass_kg * p.latent_j_per_kg


def pcm_discharge_scale(p: PcmParams, latent_soc: float) -> float:
    return interp1d(p.discharge_soc, p.discharge_scale, latent_soc)


def apply_pcm_energy(p: PcmParams, pcm: PcmState, q_in_w: float, dt_s: float) -> None:
    """
    Add `q_in_w` (W) into PCM bulk for `dt_s` seconds, updating temp + latent_soc.
    Positive q adds energy; negative q removes energy.
    """
    dq_j = q_in_w * dt_s
    if dq_j == 0:
        return

    tm = p.melt_point_c
    cap_latent_j = pcm_latent_capacity_j(p)

    def sensible_cap_below_tm() -> float:
        # energy to warm solid from current temp to tm (not including latent)
        if pcm.temp_c >= tm:
            return 0.0
        return p.mass_kg * p.cp_solid_j_per_kg_k * max(0.0, tm - pcm.temp_c)

    def sensible_cap_above_tm() -> float:
        # energy to cool liquid from current temp down to tm (not including latent)
        if pcm.temp_c <= tm:
            return 0.0
        return p.mass_kg * p.cp_liquid_j_per_kg_k * max(0.0, pcm.temp_c - tm)

    remaining = dq_j

    while abs(remaining) > 1e-9:
        if pcm.temp_c < tm:
            cap = sensible_cap_below_tm()
            if remaining > 0:
                use = min(remaining, cap)
                pcm.temp_c += use / (p.mass_kg * p.cp_solid_j_per_kg_k)
                remaining -= use
                if remaining > 0 and pcm.temp_c >= tm - 1e-12:
                    pcm.temp_c = tm
                continue

            # remaining < 0: if we still have latent "liquid fraction" while subcooled,
            # remove latent energy at Tm first (freeze), then cool the solid sensibly.
            if pcm.latent_soc > 1e-12:
                pcm.temp_c = tm
                room_latent = cap_latent_j * max(0.0, pcm.latent_soc)
                use = max(remaining, -room_latent)
                pcm.latent_soc += use / cap_latent_j if cap_latent_j > 0 else 0.0
                pcm.latent_soc = clamp(float(pcm.latent_soc), 0.0, 1.0)
                remaining -= use
                continue

            pcm.temp_c += remaining / (p.mass_kg * p.cp_solid_j_per_kg_k)
            remaining = 0.0
            continue

        if pcm.temp_c > tm:
            cap = sensible_cap_above_tm()
            if remaining < 0:
                use = max(remaining, -cap)
                pcm.temp_c += use / (p.mass_kg * p.cp_liquid_j_per_kg_k)
                remaining -= use
                if remaining < 0 and pcm.temp_c <= tm + 1e-12:
                    pcm.temp_c = tm
                continue

            # remaining > 0 superheating liquid
            pcm.temp_c += remaining / (p.mass_kg * p.cp_liquid_j_per_kg_k)
            remaining = 0.0
            continue

        # pcm.temp_c == tm
        if remaining > 0:
            room_latent = cap_latent_j * max(0.0, 1.0 - pcm.latent_soc)
            use = min(remaining, room_latent)
            pcm.latent_soc += use / cap_latent_j if cap_latent_j > 0 else 0.0
            pcm.latent_soc = clamp(float(pcm.latent_soc), 0.0, 1.0)
            remaining -= use
            if remaining > 0:
                # melt complete -> superheat liquid
                pcm.temp_c = tm + remaining / (p.mass_kg * p.cp_liquid_j_per_kg_k)
                pcm.latent_soc = 1.0
                remaining = 0.0
            continue

        # remaining < 0 at tm: freeze latent first
        room_latent = cap_latent_j * max(0.0, pcm.latent_soc)
        use = max(remaining, -room_latent)
        pcm.latent_soc += use / cap_latent_j if cap_latent_j > 0 else 0.0
        pcm.latent_soc = clamp(float(pcm.latent_soc), 0.0, 1.0)
        remaining -= use
        if remaining < 0:
            pcm.temp_c = tm + remaining / (p.mass_kg * p.cp_solid_j_per_kg_k)
            remaining = 0.0
        continue


def pcm_step_ambient_loss(p: PcmParams, pcm: PcmState, t_out_c: float, dt_s: float) -> float:
    q_loss_w = p.ua_w_per_k * (pcm.temp_c - t_out_c)
    apply_pcm_energy(p, pcm, -q_loss_w, dt_s)
    return float(q_loss_w)


def forecast_horizon_end_local(local_ts, *, release_hour: int) -> Any:
    """
    local_ts: pandas.Timestamp tz-aware in Europe/London
    Rule:
    - before release_hour: horizon end is end of current local day
    - at/after release_hour: horizon end is end of next local day
    """
    if local_ts.tz is None:
        raise ValueError("local_ts must be tz-aware")

    sod = local_ts.normalize()
    eod = sod + timedelta(days=1)
    release_today = sod + timedelta(hours=int(release_hour))

    if local_ts.hour < int(release_hour):
        return eod
    return eod + timedelta(days=1)


@dataclass(frozen=True)
class PcmPlan:
    mode: str  # off|heat_house|charge_pcm|discharge_pcm
    charge_frac: float  # scales pcm_charge_max_w when mode==charge_pcm
    high_price_thr_p_per_kwh: float
    planned_charge_energy_j: float  # energy allocated to THIS step from planner


def forecast_slice_indices(
    *,
    valid_from: np.ndarray,
    cur_ts: pd.Timestamp,
    dt_s: float,
    horizon_end_local: pd.Timestamp,
    tz: ZoneInfo,
    n: int,
) -> Tuple[int, int]:
    _ = dt_s  # kept for API symmetry with simulation step duration; window starts at cur_ts
    horizon_end_utc = pd.Timestamp(horizon_end_local).tz_convert("UTC")
    # Include the **current** interval as index 0 so planner `alloc[0]` matches this step's
    # Agile price (`cur_ts` row). Starting at cur_ts+dt would shift allocations by one
    # half-hour and could trigger `charge_pcm` at expensive prices while energy was meant
    # for a cheaper upcoming slot.
    start_ns = np.datetime64(cur_ts.to_datetime64())
    end_ns = np.datetime64(horizon_end_utc.to_datetime64())
    j0 = int(np.searchsorted(valid_from, start_ns, side="left"))
    j1 = int(np.searchsorted(valid_from, end_ns, side="right"))
    j0 = int(clamp(j0, 0, max(0, n - 1)))
    j1 = int(clamp(j1, 0, n))
    return j0, j1


def high_price_threshold_p_per_kwh(prices: List[float], q: float) -> float:
    if not prices:
        return float("inf")
    return float(pd.Series(prices).quantile(float(q)))


def find_high_segments(is_high: List[bool]) -> List[Tuple[int, int]]:
    segs: List[Tuple[int, int]] = []
    i = 0
    while i < len(is_high):
        if not is_high[i]:
            i += 1
            continue
        j = i
        while j < len(is_high) and is_high[j]:
            j += 1
        segs.append((i, j))
        i = j
    return segs


def simulate_pcm_high_segment_energy(
    *,
    ppcm: PcmParams,
    pcm0: PcmState,
    hlc_w_per_k: float,
    c_j_per_k: float,
    t_set_c: float,
    t_in_c: float,
    t_outs: List[float],
    dts: List[float],
    conservative_discharge: bool = False,
) -> Tuple[float, float]:
    """
    Returns (pcm_energy_removed_j, min_latent_soc) when discharging PCM to cover house
    steady-state heat need during a high-price segment, using conservative Tin=Tset.
    """
    pcm = PcmState(temp_c=float(pcm0.temp_c), latent_soc=float(pcm0.latent_soc))
    removed_j = 0.0
    min_lat = float(pcm.latent_soc)
    t_in = float(t_in_c)
    c = max(1.0, float(c_j_per_k))

    for t_out, dt in zip(t_outs, dts):
        t_out_f = float(t_out)
        dt_f = float(dt)
        q_loss_house_w = hlc_w_per_k * (t_in - t_out_f)

        # Mirror the simulator's high-price PCM policy: only discharge when the house is cold.
        q_pcm = 0.0
        if t_in < t_set_c:
            q_need = min(
                hlc_w_per_k * max(0.0, t_set_c - t_out_f),
                max(0.0, q_loss_house_w),
            )
            if conservative_discharge and ppcm.discharge_scale:
                scale = min(float(x) for x in ppcm.discharge_scale)
            else:
                scale = pcm_discharge_scale(ppcm, pcm.latent_soc)
            q_cap = min(ppcm.pcm_discharge_max_w * scale, ppcm.house_delivery_max_w)
            q_pcm = min(q_cap, q_need)

        dq = q_pcm * dt_f
        removed_j += dq
        apply_pcm_energy(ppcm, pcm, -q_pcm, dt_f)
        min_lat = min(min_lat, float(pcm.latent_soc))

        q_in_house_w = q_pcm
        t_in = t_in + ((q_in_house_w - q_loss_house_w) * dt_f) / c

        # small ambient loss during segment (outside tank)
        pcm_step_ambient_loss(ppcm, pcm, t_out_f, dt_f)

    return float(removed_j), float(min_lat)


def pcm_latent_energy_to_soc_j(ppcm: PcmParams, soc: float) -> float:
    return float(soc) * pcm_latent_capacity_j(ppcm)


def roll_tin_for_planner(
    *,
    t_in_c: float,
    roll_n: int,
    t_outs: List[float],
    dts: List[float],
    hlc_w_per_k: float,
    c_j_per_k: float,
) -> float:
    """Drift Tin forward with no heating (conservative pre-high segment stress)."""
    t_in = float(t_in_c)
    c = max(1.0, float(c_j_per_k))
    n = min(int(roll_n), len(t_outs), len(dts))
    for i in range(max(0, n)):
        tout = float(t_outs[i])
        dt = float(dts[i])
        q_loss_house_w = hlc_w_per_k * (t_in - tout)
        t_in = t_in + ((-q_loss_house_w) * dt) / c
    return float(t_in)


def plan_pcm_action(
    *,
    pcm: PcmState,
    ppcm: PcmParams,
    mpc: Dict[str, Any],
    policy: Dict[str, Any],
    grid: CopGrid,
    rated_motor_power_kw: float,
    min_pct: float,
    max_pct: float,
    t_set_c: float,
    t_in_c: float,
    c_j_per_k: float,
    cur_price: float,
    cur_t_out: float,
    cur_dt_s: float,
    forecast_prices: List[float],
    forecast_t_out: List[float],
    forecast_dt_s: List[float],
    hlc_w_per_k: float,
) -> PcmPlan:
    if not forecast_prices or not forecast_dt_s or len(forecast_prices) != len(forecast_dt_s):
        return PcmPlan(mode="off", charge_frac=0.0, high_price_thr_p_per_kwh=float("nan"), planned_charge_energy_j=0.0)

    high_q = float(policy.get("high_price_quantile", 0.9))
    min_soc_after = float(policy.get("min_soc_after_high", 0.10))
    neg_boost = float(policy.get("negative_price_superheat_boost", 1.35))
    rank_gamma = float(policy.get("charge_rank_gamma", 2.0))
    alloc_eps = float(policy.get("alloc_eps_j", 5000.0))
    conservative_seg = bool(policy.get("conservative_segment_discharge", False))
    roll_n = int(policy.get("horizon_roll_tin_steps", 0))
    cop_rank = bool(policy.get("cop_weight_slot_ranking", False))
    mid_pct = (float(min_pct) + float(max_pct)) / 2.0

    t_in_plan = (
        roll_tin_for_planner(
            t_in_c=t_in_c,
            roll_n=roll_n,
            t_outs=forecast_t_out,
            dts=forecast_dt_s,
            hlc_w_per_k=hlc_w_per_k,
            c_j_per_k=c_j_per_k,
        )
        if roll_n > 0 and forecast_t_out and forecast_dt_s
        else float(t_in_c)
    )

    thr = high_price_threshold_p_per_kwh(forecast_prices, high_q)
    is_high = [float(p) >= thr for p in forecast_prices]
    segs = find_high_segments(is_high)

    n = len(forecast_prices)
    alloc = [0.0 for _ in range(n)]

    cap_latent = pcm_latent_capacity_j(ppcm)
    e_min_after = min_soc_after * cap_latent

    for a, b in segs:
        t_out_seg = forecast_t_out[a:b]
        dt_seg = forecast_dt_s[a:b]
        _removed_j, min_lat = simulate_pcm_high_segment_energy(
            ppcm=ppcm,
            pcm0=pcm,
            hlc_w_per_k=hlc_w_per_k,
            c_j_per_k=c_j_per_k,
            t_set_c=t_set_c,
            t_in_c=t_in_plan,
            t_outs=t_out_seg,
            dts=dt_seg,
            conservative_discharge=conservative_seg,
        )

        e_end = pcm_latent_energy_to_soc_j(ppcm, min_lat)
        need_j = max(0.0, e_min_after - e_end)

        # Candidate charge slots before this high segment (within forecast window)
        cand = [k for k in range(0, a) if not is_high[k]]
        if not cand:
            cand = [k for k in range(0, n) if not is_high[k]]

        if cop_rank:
            def slot_score(k: int) -> float:
                p = float(forecast_prices[k])
                cop = bilinear_cop(grid, t_ambient_c=float(forecast_t_out[k]), motor_power_percent=mid_pct)
                return p / max(0.25, cop)

            cand.sort(key=slot_score)
        else:
            cand.sort(key=lambda k: float(forecast_prices[k]))
        ci = 0
        while need_j > alloc_eps and ci < len(cand):
            k = cand[ci]
            dt_k = float(forecast_dt_s[k])
            max_j = float(ppcm.pcm_charge_max_w) * dt_k
            room = max(0.0, max_j - float(alloc[k]))
            if room <= 0.0:
                ci += 1
                continue
            # Fill remaining bucket capacity even if smaller than alloc_eps (otherwise we can get stuck).
            chunk = min(need_j, room)
            if chunk <= 0.0:
                ci += 1
                continue
            alloc[k] += chunk
            need_j -= chunk
            if room - chunk <= 1e-9:
                ci += 1

    # Opportunistic superheat "dump" on negative prices (doesn't depend on high-price segments).
    if float(cur_price) < 0 and n > 0:
        boost = max(1.0, float(neg_boost))
        extra = max(0.0, (boost - 1.0)) * float(ppcm.pcm_charge_max_w) * float(cur_dt_s)
        if extra > 0.0:
            neg_idx = [k for k in range(n) if float(forecast_prices[k]) < 0.0]
            neg_idx.sort(key=lambda k: float(forecast_prices[k]))
            pool = [0] + neg_idx
            pi = 0
            while extra > 1e-9 and pi < len(pool):
                k = pool[pi]
                dt_k = float(cur_dt_s) if k == 0 else float(forecast_dt_s[k])
                max_j = float(ppcm.pcm_charge_max_w) * dt_k
                room = max(0.0, max_j - float(alloc[k]))
                if room <= 0.0:
                    pi += 1
                    continue
                chunk = min(extra, room)
                alloc[k] += chunk
                extra -= chunk
                if room - chunk <= 1e-9:
                    pi += 1

    # Price-shaped intensity for CURRENT step (index 0): cheaper -> higher charge_frac
    prices_all = [float(cur_price)] + [float(p) for p in forecast_prices]
    p_min = min(prices_all)
    p_max = max(prices_all)
    if p_max - p_min <= 1e-9:
        charge_rank = 1.0
    else:
        w = (p_max - float(cur_price)) / (p_max - p_min)
        charge_rank = float(w**rank_gamma)
    if float(cur_price) < 0:
        charge_rank = min(1.0, charge_rank * neg_boost)

    planned_j = float(alloc[0]) if alloc else 0.0
    max_step_j = float(ppcm.pcm_charge_max_w) * float(cur_dt_s)

    mxp = policy.get("max_charge_import_price_p_per_kwh")
    if mxp is not None and planned_j > alloc_eps and float(cur_price) > float(mxp):
        planned_j = 0.0

    if planned_j > alloc_eps:
        # Planner allocates latent energy requirements in Joules; honor that delivery first.
        # `charge_rank` biases upward on cheap intervals (without shrinking below the planned energy).
        energy_frac = clamp(planned_j / max_step_j, 0.0, 1.0)
        charge_frac = clamp(energy_frac * max(1.0, charge_rank), 0.0, 1.0)
        return PcmPlan(
            mode="charge_pcm",
            charge_frac=float(charge_frac),
            high_price_thr_p_per_kwh=float(thr),
            planned_charge_energy_j=float(planned_j),
        )

    # Discharge during high-price periods when house needs heat
    if float(cur_price) >= thr and t_in_c < t_set_c:
        return PcmPlan(mode="discharge_pcm", charge_frac=0.0, high_price_thr_p_per_kwh=float(thr), planned_charge_energy_j=0.0)

    if t_in_c < t_set_c:
        return PcmPlan(mode="heat_house", charge_frac=0.0, high_price_thr_p_per_kwh=float(thr), planned_charge_energy_j=0.0)

    return PcmPlan(mode="off", charge_frac=0.0, high_price_thr_p_per_kwh=float(thr), planned_charge_energy_j=0.0)


def load_temperature(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["valid_from_utc"] = pd.to_datetime(df["valid_from_utc"], utc=True)
    df["valid_to_utc"] = pd.to_datetime(df["valid_to_utc"], utc=True)
    df["t_out_c"] = pd.to_numeric(df["temp_c"], errors="coerce")
    df["dt_s"] = (df["valid_to_utc"] - df["valid_from_utc"]).dt.total_seconds()
    return df[["valid_from_utc", "valid_to_utc", "t_out_c", "dt_s"]].sort_values("valid_from_utc").reset_index(drop=True)


def load_prices(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["valid_from_utc"] = pd.to_datetime(df["valid_from_utc"], utc=True)
    df["price_p_per_kwh"] = pd.to_numeric(df["value_inc_vat"], errors="coerce")
    return df[["valid_from_utc", "price_p_per_kwh"]].sort_values("valid_from_utc").reset_index(drop=True)


def load_pv_kwh_series(df: pd.DataFrame, pv_cfg: Dict[str, Any]) -> np.ndarray:
    """Return pv_kwh per row of df (same length), aligned on valid_from_utc."""
    n = len(df)
    if not pv_cfg or not pv_cfg.get("enabled", False):
        return np.zeros(n, dtype=float)
    mode = str(pv_cfg.get("mode", "synthetic")).lower()
    if mode == "csv":
        path = str(pv_cfg.get("csv_path", "data/solar_2025_30min.csv"))
        if not os.path.isfile(path):
            raise FileNotFoundError(f"PV mode csv but missing file: {path}")
        sp = pd.read_csv(path)
        sp["valid_from_utc"] = pd.to_datetime(sp["valid_from_utc"], utc=True)
        if "pv_kwh" not in sp.columns:
            raise ValueError(f"PV CSV {path} must contain column pv_kwh")
        sp["pv_kwh"] = pd.to_numeric(sp["pv_kwh"], errors="coerce").fillna(0.0)
        m = df[["valid_from_utc"]].merge(sp[["valid_from_utc", "pv_kwh"]], on="valid_from_utc", how="left")
        return m["pv_kwh"].fillna(0.0).to_numpy(dtype=float)
    # synthetic: diurnal shape scaled by kwp_dc * performance_ratio * sqrt(max(0, sin solar elevation proxy))
    kwp = float(pv_cfg.get("kwp_dc", 4.0))
    pr = float(pv_cfg.get("performance_ratio", 0.75))
    dt_h = df["dt_s"].to_numpy(dtype=float) / 3600.0
    ts = pd.to_datetime(df["valid_from_utc"], utc=True)
    hours = (ts.dt.hour + ts.dt.minute / 60.0).to_numpy(dtype=float)
    day_angle = (hours - 6.0) / 12.0 * math.pi
    clear = np.clip(np.sin(day_angle), 0.0, 1.0)
    season = 0.75 + 0.25 * np.sin(2 * math.pi * (ts.dt.dayofyear.to_numpy(dtype=float) - 80.0) / 365.25)
    peak_kw = kwp * pr * season
    return (peak_kw * clear * dt_h).astype(float)


def site_pv_battery_grid(
    *,
    load_kwh: float,
    pv_kwh: float,
    soc_kwh: float,
    dt_s: float,
    import_price_p_per_kwh: float,
    export_tariff_p_per_kwh: float,
    cfg: Dict[str, Any],
    preexport_kwh: float = 0.0,
) -> Tuple[float, float, float, float, float, float, float, float, float]:
    """
    Returns:
      grid_import_kwh, grid_export_kwh, batt_charge_kwh, batt_discharge_kwh,
      soc_next_kwh, import_cost_gbp, export_credit_gbp (positive £ credited against bill),
      grid_export_pv_direct_kwh (surplus PV not stored, sent to grid),
      grid_export_battery_cmd_kwh (battery discharge to grid on high import price or pre-export).
    """
    if not cfg or not cfg.get("enabled", False):
        net = load_kwh - pv_kwh
        imp = max(0.0, net)
        exp = max(0.0, -net)
        ic = imp * import_price_p_per_kwh / 100.0
        ec = exp * export_tariff_p_per_kwh / 100.0
        return imp, exp, 0.0, 0.0, soc_kwh, ic, ec, exp, 0.0

    dt_h = dt_s / 3600.0
    eta_rt = float(cfg.get("round_trip_efficiency", 0.88))
    eta = max(0.5, min(0.999, math.sqrt(eta_rt)))
    smin = float(cfg["soc_min_kwh"])
    smax = float(cfg["soc_max_kwh"])
    p_chg = float(cfg["max_charge_kw"])
    p_dis = float(cfg["max_discharge_kw"])
    exp_min_p = float(cfg.get("export_min_import_price_p", 40.0))
    high_exp_frac = float(cfg.get("high_price_export_discharge_frac", 0.35))
    neg_charge_frac = float(cfg.get("neg_price_grid_charge_frac", 0.65))

    soc = float(soc_kwh)
    imp_kwh = 0.0
    exp_kwh = 0.0
    exp_pv_kwh = 0.0
    exp_batt_kwh = 0.0
    bch = 0.0
    bdis = 0.0

    net = load_kwh - pv_kwh
    need = max(0.0, net)
    sur = max(0.0, -net)

    max_dis_kwh = min(p_dis * dt_h, max(0.0, (soc - smin) * eta))
    d1 = min(need, max_dis_kwh)
    bdis += d1
    soc -= d1 / eta if eta > 0 else 0.0
    need -= d1

    imp_kwh += need

    if sur > 0:
        max_chg_kwh = min(p_chg * dt_h, max(0.0, (smax - soc) / eta) if eta > 0 else 0.0)
        c1 = min(sur, max_chg_kwh)
        bch += c1
        soc += c1 * eta
        sur -= c1
        exp_kwh += sur
        exp_pv_kwh += sur

    if preexport_kwh > 0 and import_price_p_per_kwh >= 0 and soc > smin + 1e-6:
        head = min(p_dis * dt_h, max(0.0, (soc - smin) * eta))
        d0 = min(float(preexport_kwh), head)
        bdis += d0
        soc -= d0 / eta if eta > 0 else 0.0
        exp_kwh += d0
        exp_batt_kwh += d0

    if import_price_p_per_kwh >= exp_min_p and soc > smin + 1e-6:
        head = min(p_dis * dt_h, max(0.0, (soc - smin) * eta))
        d2 = head * clamp(high_exp_frac, 0.0, 1.0)
        bdis += d2
        soc -= d2 / eta if eta > 0 else 0.0
        exp_kwh += d2
        exp_batt_kwh += d2

    if import_price_p_per_kwh < 0 and soc < smax - 1e-6 and p_chg > 0:
        room = min(p_chg * dt_h, max(0.0, (smax - soc) / eta) if eta > 0 else 0.0)
        extra = room * clamp(neg_charge_frac, 0.0, 1.0)
        bch += extra
        soc += extra * eta
        imp_kwh += extra

    soc = clamp(soc, smin, smax)
    ic = imp_kwh * import_price_p_per_kwh / 100.0
    ec = exp_kwh * export_tariff_p_per_kwh / 100.0
    return imp_kwh, exp_kwh, bch, bdis, soc, ic, ec, exp_pv_kwh, exp_batt_kwh


def solve_hp_control(
    *,
    grid: CopGrid,
    t_out_c: float,
    t_set_c: float,
    t_in_c: float,
    hlc_w_per_k: float,
    rated_motor_power_kw: float,
    min_pct: float,
    max_pct: float,
    kp_w_per_k: float,
    iters: int = 6,
) -> Tuple[float, float, float, float]:
    """
    Returns (hp_pct_effective, hp_pct_command, duty_cycle, cop_command) for this step.

    Controller supplies heat only when the house is below the thermostat setpoint.

    Feed-forward uses the setpoint (not the current Tin) to estimate steady-state heat
    loss against ambient, which avoids the persistent +offset seen when using
    max(0, Tset - Tout) while Tin is already above Tset.

    There is a circular dependency because COP depends on hp_pct, so we iterate.
    """
    if t_in_c >= t_set_c:
        cop_min = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=min_pct)
        return 0.0, 0.0, 0.0, float(cop_min)

    # Steady-state heat needed to hold Tset against outdoor temperature (heating only).
    q_req_w = hlc_w_per_k * max(0.0, t_set_c - t_out_c)
    # Optional proportional boost if still cold (default kp_w_per_k=0)
    q_req_w += kp_w_per_k * max(0.0, t_set_c - t_in_c)

    if q_req_w <= 0:
        cop_min = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=min_pct)
        return 0.0, 0.0, 0.0, float(cop_min)

    # Start with a mid-point guess
    pct = max(min_pct, min(max_pct, 50.0))

    for _ in range(iters):
        cop = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=pct)
        p_req_kw = (q_req_w / 1000.0) / max(0.1, cop)  # kW motor
        pct_req = 100.0 * p_req_kw / max(0.001, rated_motor_power_kw)

        # If requirement is below minimum modulation, approximate with duty-cycling at min_pct.
        if pct_req < min_pct:
            duty = clamp(pct_req / min_pct, 0.0, 1.0)
            cop_min = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=min_pct)
            hp_pct_effective = min_pct * duty
            return float(hp_pct_effective), float(min_pct), float(duty), float(cop_min)

        pct = clamp(pct_req, min_pct, max_pct)

    cop_cmd = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=pct)
    return float(pct), float(pct), 1.0, float(cop_cmd)


def solve_hp_for_target_heat_kw(
    *,
    grid: CopGrid,
    t_out_c: float,
    target_heat_kw: float,
    rated_motor_power_kw: float,
    min_pct: float,
    max_pct: float,
    iters: int = 8,
) -> Tuple[float, float, float, float]:
    """
    Solve for motor% and COP such that delivered heat (kW) ~= target_heat_kw.
    Returns (hp_pct_effective, hp_pct_command, duty, cop_cmd).
    """
    q_req_w = max(0.0, float(target_heat_kw) * 1000.0)
    if q_req_w <= 0:
        cop_min = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=min_pct)
        return 0.0, 0.0, 0.0, float(cop_min)

    pct = max(min_pct, min(max_pct, 50.0))
    for _ in range(iters):
        cop = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=pct)
        p_req_kw = (q_req_w / 1000.0) / max(0.1, cop)
        pct_req = 100.0 * p_req_kw / max(0.001, rated_motor_power_kw)
        if pct_req < min_pct:
            duty = clamp(pct_req / min_pct, 0.0, 1.0)
            cop_min = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=min_pct)
            return float(min_pct * duty), float(min_pct), float(duty), float(cop_min)
        pct = clamp(pct_req, min_pct, max_pct)

    cop_cmd = bilinear_cop(grid, t_ambient_c=t_out_c, motor_power_percent=pct)
    return float(pct), float(pct), 1.0, float(cop_cmd)


def run_simulation(
    *,
    params: Dict[str, Any],
    rated_motor_power_kw_default: float,
    kp_w_per_k: float,
) -> pd.DataFrame:
    temp_path = params["weather"]["source_csv"]
    price_path = "data/agile_2025.csv"

    t_set_c = float(params["calibration_targets"]["tin_c_constant"])
    hlc_w_per_k = float(params["building_model"]["heat_loss_coefficient_w_per_k"])
    c_j_per_k = float(params["building_model"]["thermal_storage"]["effective_heat_capacity_j_per_k"])

    hp = params["heat_pump"]
    rated_motor_power_kw = hp.get("rated_motor_power_kw")
    using_default_motor_power = rated_motor_power_kw is None
    rated_motor_power_kw = float(rated_motor_power_kw) if rated_motor_power_kw is not None else float(rated_motor_power_kw_default)
    min_pct = float(hp["modulation"]["min_motor_power_percent"])
    max_pct = float(hp["modulation"]["max_motor_power_percent"])

    grid = load_cop_grid(params)

    pcm_cfg = params.get("pcm_tank") or {}
    pcm_enabled = bool(pcm_cfg)
    if pcm_enabled and ZoneInfo is None:
        raise RuntimeError("zoneinfo unavailable; use Python 3.9+ for PCM/MPC time rules")

    pcm_params: Optional[PcmParams] = None
    pcm_mpc: Dict[str, Any] = {}
    if pcm_enabled:
        hyd = pcm_cfg.get("hydraulics", {})
        dm = pcm_cfg.get("discharge_map", {})
        sh = pcm_cfg.get("superheat", {})
        loss = pcm_cfg.get("tank_loss", {})
        pcm_mpc = pcm_cfg.get("mpc", {}) or {}

        pcm_params = PcmParams(
            mass_kg=float(pcm_cfg["mass_kg"]),
            melt_point_c=float(pcm_cfg["melt_point_c"]),
            latent_j_per_kg=float(pcm_cfg["latent_kj_per_kg"]) * 1000.0,
            cp_solid_j_per_kg_k=float(pcm_cfg["cp_solid_kj_per_kg_k"]) * 1000.0,
            cp_liquid_j_per_kg_k=float(pcm_cfg["cp_liquid_kj_per_kg_k"]) * 1000.0,
            ua_w_per_k=float(loss.get("ua_w_per_k", 0.05)),
            pcm_charge_max_w=float(hyd.get("pcm_charge_max_kw_th", 8.0)) * 1000.0,
            pcm_discharge_max_w=float(hyd.get("pcm_discharge_max_kw_th", 6.0)) * 1000.0,
            house_delivery_max_w=float(hyd.get("house_delivery_max_kw_th", 8.0)) * 1000.0,
            coolant_pump_w=float(hyd.get("coolant_pump_kw", 0.05)) * 1000.0,
            discharge_soc=[float(x) for x in dm.get("latent_soc", [])],
            discharge_scale=[float(x) for x in dm.get("delivery_scale", [])],
            superheat_enabled=bool(sh.get("enabled", True)),
            max_operating_temp_c=float(sh.get("max_operating_temp_c", 65.0)),
            cop_penalty_per_k_above_melt=float(sh.get("cop_penalty_per_k_above_melt", 0.02)),
        )

    grid_cfg = params.get("grid") or {}
    export_tariff_p_per_kwh = float(grid_cfg.get("export_tariff_p_per_kwh", 15.0))

    pv_cfg = params.get("pv") or {}
    battery_cfg: Dict[str, Any] = dict(params.get("battery") or {})
    if battery_cfg.get("enabled"):
        cap_kwh = float(battery_cfg["capacity_kwh"])
        battery_cfg.setdefault("soc_min_kwh", float(battery_cfg.get("soc_min_frac", 0.05)) * cap_kwh)
        battery_cfg.setdefault("soc_max_kwh", float(battery_cfg.get("soc_max_frac", 0.95)) * cap_kwh)
        battery_cfg.setdefault("max_charge_kw", 5.0)
        battery_cfg.setdefault("max_discharge_kw", 5.0)
        battery_cfg.setdefault("round_trip_efficiency", 0.88)
        battery_cfg.setdefault("export_min_import_price_p", 40.0)
        battery_cfg.setdefault("high_price_export_discharge_frac", 0.35)
        battery_cfg.setdefault("neg_price_grid_charge_frac", 0.65)
        pre = battery_cfg.setdefault("preexport_before_negative", {}) or {}
        if isinstance(pre, dict):
            pre.setdefault("enabled", False)
            pre.setdefault("min_price_p_per_kwh", 0.0)
            pre.setdefault("timezone", "Europe/London")
            pre.setdefault("next_day_release_local_hour", 16)
            pre.setdefault("dynamic_horizon", True)
            pre.setdefault("lookahead_steps", 16)  # fallback if dynamic horizon disabled

    dhw_cfg = params.get("dhw_cylinder") or {}
    dhw_enabled = bool(dhw_cfg.get("enabled", False))
    tz_dhw = ZoneInfo(str(dhw_cfg.get("timezone", "Europe/London"))) if dhw_enabled else None
    draw_prof_raw = dhw_cfg.get("draw_power_w_by_half_hour") if dhw_enabled else None
    if dhw_enabled:
        if isinstance(draw_prof_raw, list) and len(draw_prof_raw) >= 48:
            draw_prof = [float(x) for x in draw_prof_raw[:48]]
        else:
            draw_prof = [float(dhw_cfg.get("draw_power_w_default", 0.0))] * 48
    else:
        draw_prof = [0.0] * 48

    df_t = load_temperature(temp_path)
    df_p = load_prices(price_path)
    df = df_t.merge(df_p, on="valid_from_utc", how="left", validate="one_to_one")
    if df["price_p_per_kwh"].isna().any():
        missing = int(df["price_p_per_kwh"].isna().sum())
        raise ValueError(f"Missing price for {missing} temperature intervals (timestamp join mismatch)")

    dt_arr = df["dt_s"].to_numpy(dtype=float)
    pv_kwh_arr = load_pv_kwh_series(df, pv_cfg if isinstance(pv_cfg, dict) else {})
    hh_cfg = params.get("household_electricity") or {}
    hh_total, hh_breakdown = build_household_load_kwh_series(df, hh_cfg if isinstance(hh_cfg, dict) else {})

    if using_default_motor_power:
        print(
            f"NOTE: params heat_pump.rated_motor_power_kw is null; using default {rated_motor_power_kw:.3g} kW. "
            "Set it in data/simulation_params.json for accuracy."
        )

    # Initialize indoor temperature at setpoint
    t_in = t_set_c

    pcm = PcmState(
        temp_c=float(pcm_cfg.get("initial_temp_c", 35.0)) if pcm_enabled else 20.0,
        latent_soc=float(pcm_cfg.get("initial_latent_soc", 0.5)) if pcm_enabled else 0.0,
    )

    tz_name = str(pcm_mpc.get("timezone", "Europe/London")) if pcm_enabled else "Europe/London"
    tz = ZoneInfo(tz_name) if pcm_enabled else None
    release_hour = int(pcm_mpc.get("next_day_release_local_hour", 16)) if pcm_enabled else 16

    batt_soc_kwh = float(battery_cfg.get("initial_soc_kwh", 0.0)) if battery_cfg.get("enabled") else 0.0
    dhw_t_c = float(dhw_cfg.get("initial_temp_c", 52.0)) if dhw_enabled else float("nan")

    valid_from = df["valid_from_utc"].to_numpy(dtype="datetime64[ns]")
    prices = df["price_p_per_kwh"].to_numpy(dtype=float)
    t_out_arr = df["t_out_c"].to_numpy(dtype=float)

    rows: List[Dict[str, Any]] = []
    for idx, r in enumerate(df.itertuples(index=False)):
        dt_s = float(r.dt_s)
        t_out = float(r.t_out_c)
        price_p = float(r.price_p_per_kwh)

        mode = "heat_house"
        forecast_len = 0
        forecast_high_thr = float("nan")
        pcm_charge_frac = float("nan")
        pcm_planned_charge_j = float("nan")

        if pcm_enabled and pcm_params is not None and tz is not None:
            local_ts = r.valid_from_utc.tz_convert(tz)
            horizon_end = forecast_horizon_end_local(local_ts, release_hour=release_hour)

            j0, j1 = forecast_slice_indices(
                valid_from=valid_from,
                cur_ts=r.valid_from_utc,
                dt_s=dt_s,
                horizon_end_local=horizon_end,
                tz=tz,
                n=len(df),
            )
            forecast_prices = prices[j0:j1].tolist() if j0 < j1 else []
            forecast_t_out = t_out_arr[j0:j1].tolist() if j0 < j1 else []
            forecast_dt_s = dt_arr[j0:j1].tolist() if j0 < j1 else []
            forecast_len = int(len(forecast_prices))

            policy = pcm_mpc.get("charge_policy", {}) or {}
            plan = plan_pcm_action(
                pcm=pcm,
                ppcm=pcm_params,
                mpc=pcm_mpc,
                policy=policy if isinstance(policy, dict) else {},
                grid=grid,
                rated_motor_power_kw=rated_motor_power_kw,
                min_pct=min_pct,
                max_pct=max_pct,
                t_set_c=t_set_c,
                t_in_c=t_in,
                c_j_per_k=c_j_per_k,
                cur_price=price_p,
                cur_t_out=t_out,
                cur_dt_s=dt_s,
                forecast_prices=forecast_prices,
                forecast_t_out=forecast_t_out,
                forecast_dt_s=forecast_dt_s,
                hlc_w_per_k=hlc_w_per_k,
            )
            mode = plan.mode
            forecast_high_thr = float(plan.high_price_thr_p_per_kwh)
            pcm_charge_frac = float(plan.charge_frac) if plan.mode == "charge_pcm" else float("nan")
            pcm_planned_charge_j = float(plan.planned_charge_energy_j) if plan.mode == "charge_pcm" else float("nan")

        # Tank ambient loss always applied on PCM (even if HP off)
        q_pcm_loss_w = 0.0
        if pcm_enabled and pcm_params is not None:
            q_pcm_loss_w = pcm_step_ambient_loss(pcm_params, pcm, t_out, dt_s)

        hp_pct = 0.0
        hp_pct_cmd = 0.0
        duty = 0.0
        cop = bilinear_cop(grid, t_ambient_c=t_out, motor_power_percent=min_pct)
        motor_kw = 0.0
        heat_kw = 0.0
        q_hp_to_house_w = 0.0
        q_hp_to_pcm_w = 0.0
        q_pcm_to_house_w = 0.0
        pump_kw = 0.0

        if pcm_enabled and pcm_params is not None:
            pump_kw = pcm_params.coolant_pump_w / 1000.0 if mode in ("charge_pcm", "discharge_pcm") else 0.0

        if mode == "heat_house":
            hp_pct, hp_pct_cmd, duty, cop = solve_hp_control(
                grid=grid,
                t_out_c=t_out,
                t_set_c=t_set_c,
                t_in_c=t_in,
                hlc_w_per_k=hlc_w_per_k,
                rated_motor_power_kw=rated_motor_power_kw,
                min_pct=min_pct,
                max_pct=max_pct,
                kp_w_per_k=kp_w_per_k,
            )
            motor_kw = rated_motor_power_kw * (hp_pct / 100.0)
            cop0 = bilinear_cop(grid, t_ambient_c=t_out, motor_power_percent=hp_pct_cmd if hp_pct_cmd else min_pct)
            if pcm_enabled and pcm_params is not None and pcm_params.superheat_enabled and pcm.temp_c > pcm_params.melt_point_c:
                over = max(0.0, pcm.temp_c - pcm_params.melt_point_c)
                cop0 = max(0.5, cop0 * (1.0 - pcm_params.cop_penalty_per_k_above_melt * over))
            cop = float(cop0)
            heat_kw = motor_kw * cop
            q_hp_total_w = heat_kw * 1000.0
            if pcm_enabled and pcm_params is not None:
                q_hp_to_house_w = min(q_hp_total_w, pcm_params.house_delivery_max_w)
                q_hp_to_pcm_w = max(0.0, q_hp_total_w - q_hp_to_house_w)
            else:
                q_hp_to_house_w = q_hp_total_w
                q_hp_to_pcm_w = 0.0

        elif mode == "charge_pcm" and pcm_enabled and pcm_params is not None:
            cf = pcm_charge_frac if pcm_charge_frac == pcm_charge_frac else 0.0  # nan -> 0
            cf = clamp(float(cf), 0.0, 1.0)
            target_heat_kw = (pcm_params.pcm_charge_max_w / 1000.0) * cf
            hp_pct, hp_pct_cmd, duty, cop = solve_hp_for_target_heat_kw(
                grid=grid,
                t_out_c=t_out,
                target_heat_kw=target_heat_kw,
                rated_motor_power_kw=rated_motor_power_kw,
                min_pct=min_pct,
                max_pct=max_pct,
            )
            motor_kw = rated_motor_power_kw * (hp_pct / 100.0)
            cop0 = bilinear_cop(grid, t_ambient_c=t_out, motor_power_percent=hp_pct_cmd if hp_pct_cmd else min_pct)
            if pcm_params.superheat_enabled and pcm.temp_c > pcm_params.melt_point_c:
                over = max(0.0, pcm.temp_c - pcm_params.melt_point_c)
                cop0 = max(0.5, cop0 * (1.0 - pcm_params.cop_penalty_per_k_above_melt * over))
            cop = float(cop0)
            heat_kw = motor_kw * cop
            q_hp_total_w = heat_kw * 1000.0
            q_cap_pcm = pcm_params.pcm_charge_max_w * cf
            q_hp_to_pcm_w = min(q_hp_total_w, q_cap_pcm)
            q_hp_to_house_w = max(0.0, q_hp_total_w - q_hp_to_pcm_w)

        elif mode == "discharge_pcm" and pcm_enabled and pcm_params is not None:
            scale = pcm_discharge_scale(pcm_params, pcm.latent_soc)
            q_pcm_to_house_w = min(pcm_params.pcm_discharge_max_w * scale, pcm_params.house_delivery_max_w)

        q_hp_dhw_w = 0.0
        p_imm_w = 0.0
        if dhw_enabled and tz_dhw is not None:
            lt = r.valid_from_utc.tz_convert(tz_dhw)
            slot = (int(lt.hour) * 2 + int(lt.minute) // 30) % 48
            p_draw = float(draw_prof[slot])
            dhw_set = float(dhw_cfg["setpoint_c"])
            dhw_m = float(dhw_cfg.get("mass_kg", 150.0))
            cp_w = float(dhw_cfg.get("water_cp_j_per_kg_k", 4180.0))
            mc = max(1.0, dhw_m * cp_w)
            ua_d = float(dhw_cfg.get("ua_w_per_k", 1.0))
            dhw_hp_max_w = float(dhw_cfg.get("hp_dhw_max_kw_th", 3.0)) * 1000.0
            imm_max_w = float(dhw_cfg.get("immersion_max_kw", 3.0)) * 1000.0
            cheap_p_dhw = float(dhw_cfg.get("cheap_import_price_p_per_kwh", 15.0))
            nb_imm = float(dhw_cfg.get("neg_price_immersion_boost", 1.5))
            frac_hp = float(dhw_cfg.get("hp_dhw_heat_fraction_of_house_delivery", 0.12))
            if dhw_t_c < dhw_set - 0.3:
                q_hp_dhw_w = min(dhw_hp_max_w, frac_hp * max(0.0, q_hp_to_house_w))
            q_hp_to_house_w = max(0.0, q_hp_to_house_w - q_hp_dhw_w)
            if dhw_t_c < dhw_set:
                if price_p < 0:
                    p_imm_w = min(imm_max_w, imm_max_w * min(1.0, nb_imm * (1.0 + (-price_p) / 15.0)))
                elif price_p < cheap_p_dhw and dhw_t_c < dhw_set - 3.0:
                    p_imm_w = min(imm_max_w * 0.35, imm_max_w)
            q_net_w = q_hp_dhw_w + p_imm_w - ua_d * (dhw_t_c - t_out) - p_draw
            dhw_t_c = dhw_t_c + (q_net_w * dt_s) / mc
            dhw_t_c = clamp(dhw_t_c, 5.0, 98.0)

        q_loss_house_w = hlc_w_per_k * (t_in - t_out)
        q_in_house_w = q_hp_to_house_w + q_pcm_to_house_w

        t_in_next = t_in + ((q_in_house_w - q_loss_house_w) * dt_s) / c_j_per_k

        if pcm_enabled and pcm_params is not None:
            apply_pcm_energy(pcm_params, pcm, q_hp_to_pcm_w - q_pcm_to_house_w, dt_s)
            if pcm_params.superheat_enabled:
                pcm.temp_c = min(pcm.temp_c, pcm_params.max_operating_temp_c)

        imm_kw = p_imm_w / 1000.0
        motor_kw_total = motor_kw + pump_kw + imm_kw
        elec_kwh_hp = motor_kw_total * (dt_s / 3600.0)
        elec_kwh_other = float(hh_total[idx])
        elec_kwh_site_load = elec_kwh_hp + elec_kwh_other
        pv_this = float(pv_kwh_arr[idx])
        preexport_kwh = 0.0
        if battery_cfg.get("enabled") and isinstance(battery_cfg.get("preexport_before_negative"), dict):
            pre = battery_cfg["preexport_before_negative"]
            if bool(pre.get("enabled", False)) and price_p >= float(pre.get("min_price_p_per_kwh", 0.0)):
                # Determine lookahead horizon: by default, run to end-of-day or end-of-next-day after 16:00 local.
                j1 = None
                if bool(pre.get("dynamic_horizon", True)) and ZoneInfo is not None:
                    tz_pre = ZoneInfo(str(pre.get("timezone", "Europe/London")))
                    rel = int(pre.get("next_day_release_local_hour", 16))
                    local_ts = r.valid_from_utc.tz_convert(tz_pre)
                    horizon_end = forecast_horizon_end_local(local_ts, release_hour=rel)
                    _j0, _j1 = forecast_slice_indices(
                        valid_from=valid_from,
                        cur_ts=r.valid_from_utc,
                        dt_s=dt_s,
                        horizon_end_local=horizon_end,
                        tz=tz_pre,
                        n=len(df),
                    )
                    j1 = int(_j1)
                if j1 is None:
                    la = int(pre.get("lookahead_steps", 16))
                    j1 = min(len(prices), idx + 1 + max(0, la))
                j1 = max(idx + 1, min(len(prices), int(j1)))
                neg_mask = prices[idx + 1 : j1] < 0.0
                if bool(np.any(neg_mask)):
                    # Approximate future PV surplus using current site load as a proxy.
                    pv_f = pv_kwh_arr[idx + 1 : j1]
                    surplus = np.clip(pv_f - float(elec_kwh_site_load), 0.0, None)
                    exp_surplus_kwh = float(np.sum(surplus[neg_mask]))
                    if exp_surplus_kwh > 1e-9:
                        eta_rt = float(battery_cfg.get("round_trip_efficiency", 0.88))
                        eta = max(0.5, min(0.999, math.sqrt(eta_rt)))
                        smin = float(battery_cfg.get("soc_min_kwh", 0.0))
                        smax = float(battery_cfg.get("soc_max_kwh", 0.0))
                        soc = float(batt_soc_kwh)
                        headroom_soc = max(0.0, smax - soc)
                        need_headroom_soc = exp_surplus_kwh * eta
                        extra_soc = max(0.0, need_headroom_soc - headroom_soc)
                        if extra_soc > 1e-9:
                            dt_h = dt_s / 3600.0
                            p_dis = float(battery_cfg.get("max_discharge_kw", 0.0))
                            max_dis_kwh = min(p_dis * dt_h, max(0.0, (soc - smin) * eta))
                            preexport_kwh = min(max_dis_kwh, extra_soc * eta)
        (
            gimp,
            gexp,
            bch,
            bdis,
            batt_soc_kwh,
            ic_gbp,
            ec_gbp,
            gexp_pv,
            gexp_batt_cmd,
        ) = site_pv_battery_grid(
            load_kwh=float(elec_kwh_site_load),
            pv_kwh=pv_this,
            soc_kwh=batt_soc_kwh,
            dt_s=dt_s,
            import_price_p_per_kwh=price_p,
            export_tariff_p_per_kwh=export_tariff_p_per_kwh,
            cfg=battery_cfg,
            preexport_kwh=float(preexport_kwh),
        )
        net_grid_cost_gbp = float(ic_gbp - ec_gbp)
        ec_pv_gbp = float(gexp_pv * export_tariff_p_per_kwh / 100.0)
        ec_batt_gbp = float(gexp_batt_cmd * export_tariff_p_per_kwh / 100.0)
        import_cash_if_all_grid_gbp = float(elec_kwh_site_load * (price_p / 100.0))
        hp_import_cash_gbp = import_cash_if_all_grid_gbp

        rows.append(
            {
                "valid_from_utc": r.valid_from_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "valid_to_utc": r.valid_to_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "t_out_c": t_out,
                "t_in_c": t_in,
                "t_set_c": t_set_c,
                "pcm_mode": mode if pcm_enabled else "disabled",
                "pcm_temp_c": float(pcm.temp_c) if pcm_enabled else float("nan"),
                "pcm_latent_soc": float(pcm.latent_soc) if pcm_enabled else float("nan"),
                "pcm_loss_w": float(q_pcm_loss_w) if pcm_enabled else float("nan"),
                "forecast_len": int(forecast_len) if pcm_enabled else 0,
                "forecast_high_price_thr_p_per_kwh": forecast_high_thr if pcm_enabled else float("nan"),
                "pcm_charge_frac": pcm_charge_frac if pcm_enabled else float("nan"),
                "pcm_planned_charge_energy_j": pcm_planned_charge_j if pcm_enabled else float("nan"),
                "forecast_cheap_thr_p_per_kwh": float("nan"),
                "forecast_expensive_thr_p_per_kwh": float("nan"),
                "q_hp_to_house_w": float(q_hp_to_house_w),
                "q_hp_to_pcm_w": float(q_hp_to_pcm_w),
                "q_hp_to_dhw_w": float(q_hp_dhw_w),
                "q_pcm_to_house_w": float(q_pcm_to_house_w),
                "hp_pct": hp_pct,
                "hp_pct_cmd": hp_pct_cmd,
                "hp_duty": duty,
                "cop": cop,
                "motor_kw": motor_kw,
                "pump_kw": pump_kw,
                "immersion_kw": float(imm_kw),
                "heat_kw": heat_kw,
                "elec_hp_kwh": float(elec_kwh_hp),
                "elec_household_kwh": float(elec_kwh_other),
                "elec_hh_always_on_kwh": float(hh_breakdown["always_on"][idx]),
                "elec_hh_lights_kwh": float(hh_breakdown["lights"][idx]),
                "elec_hh_cooking_kwh": float(hh_breakdown["cooking"][idx]),
                "elec_hh_washing_machine_kwh": float(hh_breakdown["washing_machine"][idx]),
                "elec_hh_dishwasher_kwh": float(hh_breakdown["dishwasher"][idx]),
                "elec_kwh": float(elec_kwh_site_load),
                "pv_kwh": float(pv_this),
                "grid_import_kwh": float(gimp),
                "grid_export_kwh": float(gexp),
                "grid_export_pv_direct_kwh": float(gexp_pv),
                "grid_export_battery_cmd_kwh": float(gexp_batt_cmd),
                "batt_charge_kwh": float(bch),
                "batt_discharge_kwh": float(bdis),
                "batt_soc_kwh": float(batt_soc_kwh),
                "dhw_t_c": float(dhw_t_c) if dhw_enabled else float("nan"),
                "price_p_per_kwh": price_p,
                "grid_import_cost_gbp": float(ic_gbp),
                "export_credit_gbp": float(ec_gbp),
                "export_credit_pv_direct_gbp": float(ec_pv_gbp),
                "export_credit_battery_cmd_gbp": float(ec_batt_gbp),
                "cost_gbp": float(net_grid_cost_gbp),
                "import_cash_if_all_grid_gbp": float(import_cash_if_all_grid_gbp),
                "hp_import_cash_gbp": float(hp_import_cash_gbp),
                "net_grid_cost_gbp": float(net_grid_cost_gbp),
                "hlc_w_per_k": hlc_w_per_k,
                "c_j_per_k": c_j_per_k,
                "rated_motor_power_kw": rated_motor_power_kw,
                "kp_w_per_k": kp_w_per_k,
            }
        )

        t_in = t_in_next

    out = pd.DataFrame(rows)
    out["cost_gbp_cum"] = out["cost_gbp"].cumsum()
    out["elec_kwh_cum"] = out["elec_kwh"].cumsum()
    if "elec_hp_kwh" in out.columns:
        out["elec_hp_kwh_cum"] = out["elec_hp_kwh"].cumsum()
    if "elec_household_kwh" in out.columns:
        out["elec_household_kwh_cum"] = out["elec_household_kwh"].cumsum()
    if "net_grid_cost_gbp" in out.columns:
        out["net_grid_cost_gbp_cum"] = out["net_grid_cost_gbp"].cumsum()
    return out


def _save_price_binned_export_split(
    df: pd.DataFrame,
    out_dir: str,
    *,
    kwh_col: str,
    cred_col: str,
    title: str,
    ylabel_cred: str,
    ylabel_kwh: str,
    fname: str,
) -> None:
    """Integer Agile import price on x; summed export kWh and flat-rate £ credit per bin."""
    if kwh_col not in df.columns or cred_col not in df.columns:
        return
    if float(df[kwh_col].sum()) <= 1e-12:
        return
    from scipy.interpolate import PchipInterpolator

    tmp_ex = df[["price_p_per_kwh", kwh_col, cred_col]].copy()
    tmp_ex["price_p_int"] = np.rint(tmp_ex["price_p_per_kwh"]).astype(int)
    agg_ex = tmp_ex.groupby("price_p_int", as_index=False)[[kwh_col, cred_col]].sum().sort_values("price_p_int")
    p_min_e = int(agg_ex["price_p_int"].min())
    p_max_e = int(agg_ex["price_p_int"].max())
    full_e = pd.DataFrame({"price_p_int": np.arange(p_min_e, p_max_e + 1, dtype=int)})
    curve_e = full_e.merge(agg_ex, on="price_p_int", how="left").fillna({kwh_col: 0.0, cred_col: 0.0})
    xs_e = curve_e["price_p_int"].to_numpy(dtype=float)
    ys_kwh_e = curve_e[kwh_col].to_numpy(dtype=float)
    ys_cred_e = curve_e[cred_col].to_numpy(dtype=float)

    xs_fine_e = np.linspace(xs_e.min(), xs_e.max(), max(200, len(xs_e) * 8))
    if len(xs_e) >= 2 and bool(np.all(np.diff(xs_e) > 0)):
        if float(np.min(ys_cred_e)) < 0.0:
            cred_fine = np.interp(xs_fine_e, xs_e, ys_cred_e)
        else:
            cred_fine = PchipInterpolator(xs_e, ys_cred_e, extrapolate=True)(xs_fine_e)
        kwh_fine = np.interp(xs_fine_e, xs_e, ys_kwh_e)
    elif len(xs_e) >= 2:
        cred_fine = np.interp(xs_fine_e, xs_e, ys_cred_e)
        kwh_fine = np.interp(xs_fine_e, xs_e, ys_kwh_e)
    else:
        cred_fine = np.full_like(xs_fine_e, ys_cred_e[0] if len(ys_cred_e) else 0.0)
        kwh_fine = np.full_like(xs_fine_e, ys_kwh_e[0] if len(ys_kwh_e) else 0.0)

    fig, ax_l = plt.subplots(figsize=(9, 5))
    ax_l.axhline(0.0, color="0.4", linewidth=0.8, linestyle="--", zorder=1)
    ax_l.scatter(xs_e, ys_cred_e, s=18, color="tab:green", label="Export credit (£) at integer price", zorder=3)
    ax_l.plot(xs_fine_e, cred_fine, color="tab:orange", linewidth=2.0, label="Smoothed export credit (£)", zorder=2)
    pos_c = np.clip(cred_fine, 0.0, None)
    ax_l.fill_between(xs_fine_e, pos_c, 0.0, where=pos_c > 0, color="tab:green", alpha=0.15, interpolate=True)
    ax_l.set_xlabel("Agile import price (p/kWh, inc VAT), rounded to nearest integer")
    ax_l.set_ylabel(ylabel_cred)
    ax_l.set_title(title)
    ax_l.grid(True, alpha=0.25)

    ax_r = ax_l.twinx()
    ax_r.scatter(xs_e, ys_kwh_e, s=14, color="tab:cyan", alpha=0.65, label="Export (kWh) at integer price", zorder=3)
    ax_r.plot(xs_fine_e, kwh_fine, color="tab:blue", linewidth=1.2, alpha=0.85, label="Smoothed export (kWh)", zorder=2)
    ax_r.set_ylabel(ylabel_kwh)

    lines_l, lab_l = ax_l.get_legend_handles_labels()
    lines_r, lab_r = ax_r.get_legend_handles_labels()
    ax_l.legend(lines_l + lines_r, lab_l + lab_r, loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, fname), dpi=150)
    plt.close(fig)


def save_plots(df: pd.DataFrame, out_dir: str, *, rolling_steps: int) -> None:
    ensure_dir(out_dir)
    x = pd.to_datetime(df["valid_from_utc"], utc=True)

    # Temperature plot
    fig, ax = plt.subplots(figsize=(14, 5))
    ax.plot(x, df["t_out_c"], label="T_out (°C)", linewidth=1)
    ax.plot(x, df["t_in_c"], label="T_in (°C)", linewidth=1)
    ax.plot(x, df["t_set_c"], label="T_set (°C)", linewidth=0.8, linestyle="--")
    ax.set_title("Temperatures")
    ax.set_ylabel("°C")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "temperature.png"), dpi=150)
    plt.close(fig)

    # HP percent + COP
    fig, ax1 = plt.subplots(figsize=(14, 5))
    ax1.plot(x, df["hp_pct"], label="HP power (raw, %)", linewidth=0.6, alpha=0.35)
    ax1.set_ylabel("%")
    ax2 = ax1.twinx()
    ax2.plot(x, df["cop"], label="COP (raw)", linewidth=0.6, color="tab:orange", alpha=0.35)

    if rolling_steps > 1:
        hp_roll = df["hp_pct"].rolling(rolling_steps, min_periods=max(2, rolling_steps // 4)).mean()
        cop_roll = df["cop"].rolling(rolling_steps, min_periods=max(2, rolling_steps // 4)).mean()
        ax1.plot(x, hp_roll, label=f"HP power ({rolling_steps}-step mean, %)", linewidth=1.4)
        ax2.plot(
            x,
            cop_roll,
            label=f"COP ({rolling_steps}-step mean)",
            linewidth=1.4,
            color="tab:orange",
            alpha=0.9,
        )

    ax2.set_ylabel("COP")
    ax1.set_title("Heat pump output and COP (raw + rolling mean)")
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "hp_and_cop.png"), dpi=150)
    plt.close(fig)

    # Energy and cost
    fig, ax1 = plt.subplots(figsize=(14, 5))
    ax1.plot(x, df["elec_kwh_cum"], label="Cumulative site electricity (kWh)", linewidth=1)
    if "elec_hp_kwh_cum" in df.columns and float(df["elec_household_kwh"].sum()) > 1e-9:
        ax1.plot(
            x,
            df["elec_hp_kwh_cum"],
            label="Cumulative HP + pump + immersion (kWh)",
            linewidth=0.9,
            linestyle="--",
            alpha=0.75,
        )
        ax1.plot(
            x,
            df["elec_household_kwh_cum"],
            label="Cumulative household loads (kWh)",
            linewidth=0.9,
            linestyle=":",
            alpha=0.75,
        )
    ax1.set_ylabel("kWh")
    ax2 = ax1.twinx()
    cost_cum_col = "net_grid_cost_gbp_cum" if "net_grid_cost_gbp_cum" in df.columns else "cost_gbp_cum"
    ax2.plot(x, df[cost_cum_col], label="Cumulative net grid cost (£)", linewidth=1, color="tab:green", alpha=0.8)
    ax2.set_ylabel("£")
    ax1.set_title("Cumulative electricity use and cost")
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "energy_and_cost.png"), dpi=150)
    plt.close(fig)

    # Household electricity (non-heating) — per step and cumulative breakdown by category
    if "elec_household_kwh" in df.columns and float(df["elec_household_kwh"].sum()) > 1e-9:
        hh_cols = [
            ("elec_hh_always_on_kwh", "Always-on"),
            ("elec_hh_lights_kwh", "Lights"),
            ("elec_hh_cooking_kwh", "Cooking"),
            ("elec_hh_washing_machine_kwh", "Washing machine"),
            ("elec_hh_dishwasher_kwh", "Dishwasher"),
        ]
        fig, (ax_top, ax_bot) = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True)
        ax_top.plot(
            x,
            df["elec_household_kwh"],
            label="Total household (kWh / half-hour)",
            color="tab:brown",
            linewidth=0.45,
            alpha=0.9,
        )
        ax_top.set_ylabel("kWh")
        ax_top.set_title("Household electricity — half-hourly use")
        ax_top.legend(loc="upper right", fontsize=8)
        ax_top.grid(True, alpha=0.2)

        present = [(c, lab) for c, lab in hh_cols if c in df.columns and float(df[c].sum()) > 1e-12]
        if present:
            colors = ["#4c78a8", "#f58518", "#e45756", "#72b7b7", "#54a24b", "#b279a2"]
            prev = np.zeros(len(df), dtype=float)
            for i, (col, lab) in enumerate(present):
                inc = df[col].to_numpy(dtype=float)
                cur = prev + np.cumsum(inc)
                ax_bot.fill_between(
                    x,
                    prev,
                    cur,
                    label=lab,
                    alpha=0.55,
                    color=colors[i % len(colors)],
                    linewidth=0.0,
                )
                prev = cur
        else:
            ax_bot.plot(
                x,
                df["elec_household_kwh"].cumsum(),
                label="Household total (cumulative kWh)",
                color="tab:brown",
                linewidth=1.0,
            )
        ax_bot.set_ylabel("Cumulative kWh")
        ax_bot.set_title("Household electricity — cumulative by end-use category")
        ax_bot.legend(loc="upper left", fontsize=8, ncol=2 if present else 1)
        ax_bot.grid(True, alpha=0.2)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "household_electricity.png"), dpi=150)
        plt.close(fig)

    # Net grid cash at each integer Agile import price (signed; export credits can make bins negative).
    from scipy.interpolate import PchipInterpolator

    cash_col = "net_grid_cost_gbp" if "net_grid_cost_gbp" in df.columns else "cost_gbp"
    tmp = df[["price_p_per_kwh", cash_col]].copy()
    tmp["price_p_int"] = np.rint(tmp["price_p_per_kwh"]).astype(int)
    agg = tmp.groupby("price_p_int", as_index=False)[cash_col].sum().sort_values("price_p_int")

    p_min = int(agg["price_p_int"].min())
    p_max = int(agg["price_p_int"].max())
    full_index = pd.DataFrame({"price_p_int": np.arange(p_min, p_max + 1, dtype=int)})
    curve = full_index.merge(agg, on="price_p_int", how="left").fillna({cash_col: 0.0})

    xs = curve["price_p_int"].to_numpy(dtype=float)
    ys = curve[cash_col].to_numpy(dtype=float)

    xs_fine = np.linspace(xs.min(), xs.max(), max(200, len(xs) * 8))
    if len(xs) >= 2 and bool(np.all(np.diff(xs) > 0)):
        if float(np.min(ys)) < 0.0:
            ys_fine = np.interp(xs_fine, xs, ys)
        else:
            ys_fine = PchipInterpolator(xs, ys, extrapolate=True)(xs_fine)
    elif len(xs) >= 2:
        ys_fine = np.interp(xs_fine, xs, ys)
    else:
        ys_fine = np.full_like(xs_fine, ys[0] if len(ys) else 0.0)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.axhline(0.0, color="0.4", linewidth=0.8, linestyle="--", zorder=1)
    ax.scatter(xs, ys, s=18, color="tab:blue", label="Net £ at integer price", zorder=3)
    ax.plot(xs_fine, ys_fine, color="tab:orange", linewidth=2.0, label="Smoothed curve", zorder=2)
    pos = np.clip(ys_fine, 0.0, None)
    neg = np.clip(ys_fine, None, 0.0)
    ax.fill_between(xs_fine, pos, 0.0, where=pos > 0, color="tab:orange", alpha=0.12, interpolate=True)
    ax.fill_between(xs_fine, neg, 0.0, where=neg < 0, color="tab:green", alpha=0.15, interpolate=True)
    ax.set_title("Net grid cash vs integer Agile import price")
    ax.set_xlabel("Agile import price (p/kWh, inc VAT), rounded to nearest integer")
    ax.set_ylabel("Net grid cash (£) — import cost minus export credit")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "price_vs_energy.png"), dpi=150)
    plt.close(fig)

    # Split grid export: battery discharge to grid (high-price rule) vs PV surplus after charging.
    _save_price_binned_export_split(
        df,
        out_dir,
        kwh_col="grid_export_battery_cmd_kwh",
        cred_col="export_credit_battery_cmd_gbp",
        title="Commanded battery grid export vs integer Agile import price",
        ylabel_cred="Export credit (£) — battery discharge × flat export tariff",
        ylabel_kwh="Battery-commanded grid export (kWh, summed per price bin)",
        fname="price_vs_battery_export.png",
    )
    _save_price_binned_export_split(
        df,
        out_dir,
        kwh_col="grid_export_pv_direct_kwh",
        cred_col="export_credit_pv_direct_gbp",
        title="Solar direct grid export vs integer Agile import price",
        ylabel_cred="Export credit (£) — PV surplus × flat export tariff",
        ylabel_kwh="PV-direct grid export (kWh, summed per price bin)",
        fname="price_vs_pv_direct_export.png",
    )

    # PCM diagnostics (if present)
    if "pcm_mode" in df.columns and str(df["pcm_mode"].iloc[0]) != "disabled":
        fig, ax1 = plt.subplots(figsize=(14, 5))
        ax1.plot(x, df["pcm_temp_c"], label="PCM temp (°C)", linewidth=1)
        ax1.set_ylabel("PCM °C")
        ax2 = ax1.twinx()
        ax2.plot(x, df["pcm_latent_soc"], label="PCM latent SOC", linewidth=1, color="tab:purple", alpha=0.8)
        ax2.set_ylabel("Latent SOC (0..1)")
        ax1.set_title("PCM state")
        lines1, labels1 = ax1.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper right")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "pcm_state.png"), dpi=150)
        plt.close(fig)

        mode_map = {"off": 0, "heat_house": 1, "charge_pcm": 2, "discharge_pcm": 3, "disabled": -1}
        mode_y = df["pcm_mode"].map(lambda m: mode_map.get(str(m), -1)).astype(int)
        fig, ax = plt.subplots(figsize=(14, 3))
        ax.plot(x, mode_y, linewidth=0.8)
        ax.set_yticks([0, 1, 2, 3])
        ax.set_yticklabels(["off", "heat_house", "charge_pcm", "discharge_pcm"])
        ax.set_title("PCM / HP mode (ordinal)")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "pcm_mode.png"), dpi=150)
        plt.close(fig)

    if "dhw_t_c" in df.columns and bool(df["dhw_t_c"].notna().any()):
        fig, ax = plt.subplots(figsize=(14, 4))
        ax.plot(x, df["dhw_t_c"], label="DHW cylinder (°C)", color="tab:red", linewidth=0.9)
        ax.set_ylabel("°C")
        ax.set_title("Hot water cylinder temperature")
        ax.legend(loc="upper right")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "dhw_cylinder.png"), dpi=150)
        plt.close(fig)

    if "pv_kwh" in df.columns and "batt_soc_kwh" in df.columns:
        fig, (axp, axb) = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
        axp.plot(x, df["pv_kwh"], label="PV generation (kWh/step)", color="goldenrod", linewidth=0.5, alpha=0.9)
        if "elec_household_kwh" in df.columns and float(df["elec_household_kwh"].sum()) > 1e-9:
            axp.plot(
                x,
                df["elec_household_kwh"],
                label="Household electricity (kWh/step)",
                color="tab:brown",
                linewidth=0.35,
                alpha=0.65,
            )
        if "grid_import_kwh" in df.columns:
            axp.plot(x, df["grid_import_kwh"], label="Grid import (kWh/step)", color="tab:blue", linewidth=0.35, alpha=0.5)
        if "grid_export_kwh" in df.columns:
            axp.plot(x, -df["grid_export_kwh"], label="Grid export (negated kWh/step)", color="tab:cyan", linewidth=0.35, alpha=0.5)
        axp.set_ylabel("kWh")
        axp.set_title("Solar and grid exchange (per half-hour)")
        axp.legend(loc="upper right", fontsize=8)
        axb.plot(x, df["batt_soc_kwh"], label="Battery SOC (kWh)", color="tab:purple", linewidth=0.9)
        axb.set_ylabel("kWh")
        axb.set_title("Battery state of charge")
        axb.legend(loc="upper right", fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "solar_battery_grid.png"), dpi=150)
        plt.close(fig)


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--params", default="data/simulation_params.json")
    p.add_argument("--rated-motor-kw-default", type=float, default=3.0)
    p.add_argument("--kp-w-per-k", type=float, default=0.0)
    p.add_argument("--out-csv", default="data/sim_2025_30min.csv")
    p.add_argument(
        "--out-plots",
        default=None,
        metavar="DIR",
        help="Plot output directory (defaults: outputs/full_energy with PCM, outputs/regular_thermostat with --no-pcm).",
    )
    p.add_argument(
        "--no-pcm",
        action="store_true",
        help="Ignore pcm_tank in params: baseline thermostat + heat pump only (for comparison plots).",
    )
    p.add_argument(
        "--plot-rolling-steps",
        type=int,
        default=336,
        help="Rolling window size in 30-min steps for HP/COP plot smoothing (default 336 ~= 7 days). Set 0/1 to disable.",
    )
    args = p.parse_args(argv)

    params = load_json(args.params)
    if args.no_pcm:
        params = {k: v for k, v in params.items() if k != "pcm_tank"}
    out_plots = args.out_plots or ("outputs/regular_thermostat" if args.no_pcm else "outputs/full_energy")
    df = run_simulation(
        params=params,
        rated_motor_power_kw_default=args.rated_motor_kw_default,
        kp_w_per_k=args.kp_w_per_k,
    )

    ensure_dir(os.path.dirname(args.out_csv) or ".")
    df.to_csv(args.out_csv, index=False)
    rolling_steps = 0 if args.plot_rolling_steps <= 1 else int(args.plot_rolling_steps)
    save_plots(df, out_plots, rolling_steps=rolling_steps)

    print(f"Wrote: {args.out_csv}")
    print(f"Wrote plots to: {out_plots}/")
    if rolling_steps > 1:
        print(f"Plot smoothing: rolling mean window = {rolling_steps} steps (~{rolling_steps * 0.5:.1f} hours)")
    print(f"Total electricity (kWh): {df['elec_kwh'].sum():.3f}")
    print(f"Total cost (£): {df['cost_gbp'].sum():.2f}")
    print(f"Final indoor temp (°C): {df.iloc[-1]['t_in_c']:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

