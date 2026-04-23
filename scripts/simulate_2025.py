from __future__ import annotations

import argparse
import json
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

            # remaining < 0 cooling solid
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


def choose_pcm_mode(
    *,
    pcm: PcmState,
    ppcm: PcmParams,
    mpc: Dict[str, Any],
    t_set_c: float,
    t_in_c: float,
    forecast_prices: List[float],
    forecast_t_out: List[float],
    forecast_needs_heat: List[bool],
) -> str:
    """
    Returns one of: off, heat_house, charge_pcm, discharge_pcm
    """
    if not forecast_prices:
        return "off"

    charge_q = float(mpc.get("pcm_charge_price_percentile", 0.25))
    discharge_q = float(mpc.get("pcm_discharge_price_percentile", 0.75))
    cheap_thr = float(pd.Series(forecast_prices).quantile(charge_q))
    expensive_thr = float(pd.Series(forecast_prices).quantile(discharge_q))

    target_soc = float(mpc.get("pcm_target_latent_soc", 0.85))
    min_soc_dis = float(mpc.get("pcm_min_latent_soc_to_discharge", 0.15))

    any_need = any(forecast_needs_heat)

    # Discharge if expensive ahead and we have enough stored latent-ish energy
    if (
        t_in_c < t_set_c
        and pcm.latent_soc >= min_soc_dis
        and float(forecast_prices[0]) >= expensive_thr
        and any_need
    ):
        return "discharge_pcm"

    # Charge if cheap now and not already full
    if t_in_c < t_set_c and pcm.latent_soc < target_soc and float(forecast_prices[0]) <= cheap_thr:
        return "charge_pcm"

    # Otherwise fall back to house heating rule handled by caller
    if t_in_c < t_set_c:
        return "heat_house"

    return "off"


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

    df_t = load_temperature(temp_path)
    df_p = load_prices(price_path)
    df = df_t.merge(df_p, on="valid_from_utc", how="left", validate="one_to_one")
    if df["price_p_per_kwh"].isna().any():
        missing = int(df["price_p_per_kwh"].isna().sum())
        raise ValueError(f"Missing price for {missing} temperature intervals (timestamp join mismatch)")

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
        cheap_thr = float("nan")
        expensive_thr = float("nan")

        if pcm_enabled and pcm_params is not None and tz is not None:
            local_ts = r.valid_from_utc.tz_convert(tz)
            horizon_end = forecast_horizon_end_local(local_ts, release_hour=release_hour)

            # future intervals in [next_step, horizon_end)
            start_ns = np.datetime64(r.valid_from_utc.to_datetime64()) + np.timedelta64(int(dt_s * 1e9), "ns")
            end_ns = np.datetime64(pd.Timestamp(horizon_end).tz_convert("UTC").to_datetime64())
            j0 = int(np.searchsorted(valid_from, start_ns, side="left"))
            j1 = int(np.searchsorted(valid_from, end_ns, side="right"))
            j0 = clamp(j0, 0, len(df) - 1)
            j1 = clamp(j1, 0, len(df))
            forecast_prices = prices[j0:j1].tolist() if j0 < j1 else []
            forecast_t_out = t_out_arr[j0:j1].tolist() if j0 < j1 else []
            forecast_needs_heat = [float(t) < t_set_c for t in forecast_t_out] if forecast_t_out else []
            forecast_len = int(len(forecast_prices))

            if forecast_prices:
                cheap_thr = float(pd.Series(forecast_prices).quantile(float(pcm_mpc.get("pcm_charge_price_percentile", 0.25))))
                expensive_thr = float(
                    pd.Series(forecast_prices).quantile(float(pcm_mpc.get("pcm_discharge_price_percentile", 0.75)))
                )

            mode = choose_pcm_mode(
                pcm=pcm,
                ppcm=pcm_params,
                mpc=pcm_mpc,
                t_set_c=t_set_c,
                t_in_c=t_in,
                forecast_prices=forecast_prices,
                forecast_t_out=forecast_t_out,
                forecast_needs_heat=forecast_needs_heat,
            )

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
            target_heat_kw = pcm_params.pcm_charge_max_w / 1000.0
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
            q_hp_to_pcm_w = min(q_hp_total_w, pcm_params.pcm_charge_max_w)
            q_hp_to_house_w = max(0.0, q_hp_total_w - q_hp_to_pcm_w)

        elif mode == "discharge_pcm" and pcm_enabled and pcm_params is not None:
            scale = pcm_discharge_scale(pcm_params, pcm.latent_soc)
            q_pcm_to_house_w = min(pcm_params.pcm_discharge_max_w * scale, pcm_params.house_delivery_max_w)

        q_loss_house_w = hlc_w_per_k * (t_in - t_out)
        q_in_house_w = q_hp_to_house_w + q_pcm_to_house_w

        t_in_next = t_in + ((q_in_house_w - q_loss_house_w) * dt_s) / c_j_per_k

        if pcm_enabled and pcm_params is not None:
            apply_pcm_energy(pcm_params, pcm, q_hp_to_pcm_w - q_pcm_to_house_w, dt_s)
            if pcm_params.superheat_enabled:
                pcm.temp_c = min(pcm.temp_c, pcm_params.max_operating_temp_c)

        motor_kw_total = motor_kw + pump_kw
        elec_kwh = motor_kw_total * (dt_s / 3600.0)
        cost_gbp = elec_kwh * (price_p / 100.0)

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
                "forecast_cheap_thr_p_per_kwh": cheap_thr if pcm_enabled else float("nan"),
                "forecast_expensive_thr_p_per_kwh": expensive_thr if pcm_enabled else float("nan"),
                "q_hp_to_house_w": float(q_hp_to_house_w),
                "q_hp_to_pcm_w": float(q_hp_to_pcm_w),
                "q_pcm_to_house_w": float(q_pcm_to_house_w),
                "hp_pct": hp_pct,
                "hp_pct_cmd": hp_pct_cmd,
                "hp_duty": duty,
                "cop": cop,
                "motor_kw": motor_kw,
                "pump_kw": pump_kw,
                "heat_kw": heat_kw,
                "elec_kwh": elec_kwh,
                "price_p_per_kwh": price_p,
                "cost_gbp": cost_gbp,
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
    return out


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
    ax1.plot(x, df["elec_kwh_cum"], label="Cumulative electricity (kWh)", linewidth=1)
    ax1.set_ylabel("kWh")
    ax2 = ax1.twinx()
    ax2.plot(x, df["cost_gbp_cum"], label="Cumulative cost (£)", linewidth=1, color="tab:green", alpha=0.8)
    ax2.set_ylabel("£")
    ax1.set_title("Cumulative electricity use and cost")
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "energy_and_cost.png"), dpi=150)
    plt.close(fig)

    # Total spend at each integer Agile price (p/kWh inc VAT), with a smooth curve.
    # We bin each 30-min interval to the nearest integer p/kWh and sum `cost_gbp`.
    from scipy.interpolate import PchipInterpolator

    tmp = df[["price_p_per_kwh", "cost_gbp"]].copy()
    tmp["price_p_int"] = np.rint(tmp["price_p_per_kwh"]).astype(int)
    agg = tmp.groupby("price_p_int", as_index=False)["cost_gbp"].sum().sort_values("price_p_int")

    p_min = int(agg["price_p_int"].min())
    p_max = int(agg["price_p_int"].max())
    full_index = pd.DataFrame({"price_p_int": np.arange(p_min, p_max + 1, dtype=int)})
    curve = full_index.merge(agg, on="price_p_int", how="left").fillna({"cost_gbp": 0.0})

    xs = curve["price_p_int"].to_numpy(dtype=float)
    ys = curve["cost_gbp"].to_numpy(dtype=float)

    # Smooth monotone curve through integer points (PCHIP avoids overshoot vs cubic splines)
    xs_fine = np.linspace(xs.min(), xs.max(), max(200, len(xs) * 8))
    if len(xs) >= 2:
        pchip = PchipInterpolator(xs, ys, extrapolate=True)
        ys_fine = pchip(xs_fine)
    else:
        ys_fine = np.full_like(xs_fine, ys[0] if len(ys) else 0.0)
    ys_fine = np.maximum(ys_fine, 0.0)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.scatter(xs, ys, s=18, color="tab:blue", label="Total £ at integer price", zorder=3)
    ax.plot(xs_fine, ys_fine, color="tab:orange", linewidth=2.0, label="Smoothed curve", zorder=2)
    ax.fill_between(xs_fine, ys_fine, 0.0, color="tab:orange", alpha=0.10)
    ax.set_title("Total electricity cost vs integer Agile price")
    ax.set_xlabel("Agile price (p/kWh, inc VAT), rounded to nearest integer")
    ax.set_ylabel("Total electricity cost (£)")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "price_vs_energy.png"), dpi=150)
    plt.close(fig)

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


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--params", default="data/simulation_params.json")
    p.add_argument("--rated-motor-kw-default", type=float, default=3.0)
    p.add_argument("--kp-w-per-k", type=float, default=0.0)
    p.add_argument("--out-csv", default="data/sim_2025_30min.csv")
    p.add_argument("--out-plots", default="outputs")
    p.add_argument(
        "--plot-rolling-steps",
        type=int,
        default=336,
        help="Rolling window size in 30-min steps for HP/COP plot smoothing (default 336 ~= 7 days). Set 0/1 to disable.",
    )
    args = p.parse_args(argv)

    params = load_json(args.params)
    df = run_simulation(
        params=params,
        rated_motor_power_kw_default=args.rated_motor_kw_default,
        kp_w_per_k=args.kp_w_per_k,
    )

    ensure_dir(os.path.dirname(args.out_csv) or ".")
    df.to_csv(args.out_csv, index=False)
    rolling_steps = 0 if args.plot_rolling_steps <= 1 else int(args.plot_rolling_steps)
    save_plots(df, args.out_plots, rolling_steps=rolling_steps)

    print(f"Wrote: {args.out_csv}")
    print(f"Wrote plots to: {args.out_plots}/")
    if rolling_steps > 1:
        print(f"Plot smoothing: rolling mean window = {rolling_steps} steps (~{rolling_steps * 0.5:.1f} hours)")
    print(f"Total electricity (kWh): {df['elec_kwh'].sum():.3f}")
    print(f"Total cost (£): {df['cost_gbp'].sum():.2f}")
    print(f"Final indoor temp (°C): {df.iloc[-1]['t_in_c']:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

