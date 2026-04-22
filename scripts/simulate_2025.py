from __future__ import annotations

import argparse
import json
import os
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import pandas as pd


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
    return CopGrid(
        t_ambient_c=[float(x) for x in cm["t_ambient_c"]],
        motor_power_percent=[float(x) for x in cm["motor_power_percent"]],
        cop=[[float(v) for v in row] for row in cm["cop"]],
    )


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

    Controller aims to supply the heat needed to hold setpoint against ambient
    plus an optional proportional correction term on internal temperature error.

    There is a circular dependency because COP depends on hp_pct, so we iterate.
    """
    # Required heat power (W) at setpoint vs outdoor
    q_req_w = hlc_w_per_k * max(0.0, t_set_c - t_out_c)
    # Optional correction if Tin is drifting (default kp_w_per_k=0)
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

    rows: List[Dict[str, Any]] = []
    for r in df.itertuples(index=False):
        dt_s = float(r.dt_s)
        t_out = float(r.t_out_c)
        price_p = float(r.price_p_per_kwh)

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
        heat_kw = motor_kw * cop

        q_in_w = heat_kw * 1000.0
        q_loss_w = hlc_w_per_k * (t_in - t_out)

        # Euler step
        t_in_next = t_in + ((q_in_w - q_loss_w) * dt_s) / c_j_per_k

        elec_kwh = motor_kw * (dt_s / 3600.0)
        cost_gbp = elec_kwh * (price_p / 100.0)

        rows.append(
            {
                "valid_from_utc": r.valid_from_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "valid_to_utc": r.valid_to_utc.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "t_out_c": t_out,
                "t_in_c": t_in,
                "t_set_c": t_set_c,
                "hp_pct": hp_pct,
                "hp_pct_cmd": hp_pct_cmd,
                "hp_duty": duty,
                "cop": cop,
                "motor_kw": motor_kw,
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


def save_plots(df: pd.DataFrame, out_dir: str) -> None:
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
    ax1.plot(x, df["hp_pct"], label="HP power (%)", linewidth=1)
    ax1.set_ylabel("%")
    ax2 = ax1.twinx()
    ax2.plot(x, df["cop"], label="COP", linewidth=1, color="tab:orange", alpha=0.8)
    ax2.set_ylabel("COP")
    ax1.set_title("Heat pump output and COP")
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


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--params", default="data/simulation_params.json")
    p.add_argument("--rated-motor-kw-default", type=float, default=3.0)
    p.add_argument("--kp-w-per-k", type=float, default=0.0)
    p.add_argument("--out-csv", default="data/sim_2025_30min.csv")
    p.add_argument("--out-plots", default="outputs")
    args = p.parse_args(argv)

    params = load_json(args.params)
    df = run_simulation(
        params=params,
        rated_motor_power_kw_default=args.rated_motor_kw_default,
        kp_w_per_k=args.kp_w_per_k,
    )

    ensure_dir(os.path.dirname(args.out_csv) or ".")
    df.to_csv(args.out_csv, index=False)
    save_plots(df, args.out_plots)

    print(f"Wrote: {args.out_csv}")
    print(f"Wrote plots to: {args.out_plots}/")
    print(f"Total electricity (kWh): {df['elec_kwh'].sum():.3f}")
    print(f"Total cost (£): {df['cost_gbp'].sum():.2f}")
    print(f"Final indoor temp (°C): {df.iloc[-1]['t_in_c']:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

