# Agile Home Operation – Octopus Agile 2025 dataset

This repo contains a small downloader that fetches **all 2025 half-hour electricity prices** for a specific Octopus Agile tariff using `period_from` / `period_to`, follows pagination, and writes clean files suitable for modelling/simulation.

## What it downloads

Endpoint (your link):

- `https://api.octopus.energy/v1/products/AGILE-24-04-03/electricity-tariffs/E-1R-AGILE-24-04-03-M/standard-unit-rates/`

The script queries:

- `period_from=2025-01-01T00:00:00Z`
- `period_to=2026-01-01T00:00:00Z`

## Outputs

Created under `data/`:

- `agile_2025.csv`

Columns:

- `valid_from_utc`, `valid_to_utc` (ISO 8601, UTC)
- `valid_from_local`, `valid_to_local` (ISO 8601, Europe/London)
- `value_inc_vat`, `value_exc_vat` (pence/kWh as provided by Octopus)
- `product_code`, `tariff_code`

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Run

```bash
python scripts/download_agile_2025.py
```

You can override product/tariff/year:

```bash
python scripts/download_agile_2025.py --product AGILE-24-04-03 --tariff E-1R-AGILE-24-04-03-M --year 2025
```

## Temperature (30-minute)

This downloads **historical 2m air temperature** and writes a **30-minute** CSV aligned to the same interval cadence as Agile prices.

```bash
python scripts/download_temperature_2025.py --year 2025 --lat 54.4942814 --lon -1.3584102
```

Output:

- `data/temperature_2025_30min.csv` with `valid_from_utc`, `valid_to_utc`, `temp_c`

## Calibrating building heat loss (house model)

The simulator’s house side uses a **steady-state heat-loss proxy** each half-hour:

\[
Q_{\mathrm{need}}(t) \approx \mathrm{HLC}\cdot \max(0,\; T_{\mathrm{in}} - T_{\mathrm{out}}(t))
\]

where **HLC** is the whole-dwelling heat loss coefficient (**W/K**). To align the model with a known annual heat demand, `scripts/calibrate_heatloss.py` solves for HLC so that, if the house were held at a constant indoor temperature \(T_{\mathrm{in}}\) against your downloaded outdoor series, the **sum of half-hourly heat** over the year matches your **target delivered space heat** (kWh).

**What the script does**

1. Loads `data/temperature_2025_30min.csv` (or `--temp-csv`).
2. Computes **degree-seconds** over the year: \(\sum \max(0, T_{\mathrm{in}} - T_{\mathrm{out}})\,\Delta t\) (units K·s).
3. Sets \(\mathrm{HLC} = (\text{annual heat [kWh]} \times 3.6\times 10^{6}\ \mathrm{J/kWh}) / (\text{degree-seconds})\) so integrated heat equals the target (see `compute_degree_seconds` / `calibrate_hlc` in `scripts/calibrate_heatloss.py`).
4. Writes a check file `data/heat_demand_2025_30min.csv` with per-interval `heat_kwh` (sum should match the target).

**Run (defaults match this repo’s targets)**

```bash
python scripts/calibrate_heatloss.py \
  --temp-csv data/temperature_2025_30min.csv \
  --tin 20 \
  --annual-heat-kwh 7889 \
  --out-dir data \
  --out-file heat_demand_2025_30min.csv
```

**Wire results into the simulator**

Copy the printed **HLC (W/K)** into `data/simulation_params.json`:

- `building_model.heat_loss_coefficient_w_per_k`
- Keep `calibration_targets.space_heat_delivered_kwh` and `calibration_targets.tin_c_constant` consistent with the `--annual-heat-kwh` and `--tin` you used.

Indoor **thermal mass** (`building_model.thermal_storage.effective_heat_capacity_j_per_k`, etc.) is **not** produced by this script; it is set separately (e.g. from EPC-style assumptions) and only affects how fast \(T_{\mathrm{in}}\) moves in `simulate_2025.py`, not the steady-state HLC calibration above.

## Notes for simulation

For a yearly home-energy simulation, you typically:

- Join these half-hour prices to your simulated half-hour consumption profile.
- Compute cost: \(\sum_{intervals} kWh_{interval} \times (pencePerKWh/100)\).

## Simulation (30-minute heat pump + thermostat)

Inputs:

- `data/simulation_params.json` (building parameters, thermal storage, COP map, etc.)
- `data/temperature_2025_30min.csv` (outdoor temperature)
- `data/agile_2025.csv` (electricity prices)

Run:

```bash
python scripts/simulate_2025.py
```

Optional plot smoothing (HP/COP chart only):

```bash
python scripts/simulate_2025.py --plot-rolling-steps 336
```

Baseline thermostat only (no PCM), for comparison with the same price/cost plots:

```bash
python scripts/simulate_2025.py --no-pcm
```

Outputs:

- `data/sim_2025_30min.csv` (per-interval temperatures, HP %, COP, electricity, cost)
- **With PCM + site model (default):** plots under `outputs/full_energy/` (HP/temperature/cost/price charts, PCM state/mode, plus `dhw_cylinder.png` and `solar_battery_grid.png` when those subsystems are enabled). Use `--out-plots outputs/pcm` if you want a different directory (e.g. to preserve an older `outputs/pcm/` tree).
- **Baseline (`--no-pcm`):** default plot directory is `outputs/regular_thermostat/` (same non-PCM figures; no PCM plots). Override with `--out-plots DIR` for either mode.
- **Baseline CSV (optional):** `python scripts/simulate_2025.py --no-pcm --out-csv data/sim_2025_regular_thermostat_30min.csv` writes the comparison time series next to the main `data/sim_2025_30min.csv`.

### Modelled annual totals (2025)

Same weather (`data/temperature_2025_30min.csv`), same Agile prices (`data/agile_2025.csv`), and `data/simulation_params.json` (PCM enabled vs stripped by `--no-pcm`). Totals are sums over the simulated year in each CSV.

| Run | Electricity (kWh) | Cost (£) | Effective price (p/kWh) |
|-----|--------------------:|---------:|--------------------------:|
| Baseline (no PCM) | 2198.0 | 443.29 | 20.17 |
| With PCM + forecast planner | 2259.7 | 395.44 | 17.50 |
| **Difference (PCM − baseline)** | **+61.7** | **−47.85** | **−2.67** |

**Effective price** is the volume-weighted annual average: \((\sum \mathrm{cost\_gbp}) / (\sum \mathrm{elec\_kwh})) \times 100\) → **p/kWh equivalent** across all half-hours. It is **not** the arithmetic mean of the Agile tariff; it reflects when electricity was actually used.

In this model, PCM cuts the annual bill by about **£48** (~**10.8%**) by shifting consumption to cheaper half-hours; metered electricity is about **+2.8%** higher than the baseline, and the effective price falls by about **2.7 p/kWh**. Treat these as illustrative: they depend on the COP map, PCM parameters, hydraulics limits, and the default **3.0 kW** rated motor power when `heat_pump.rated_motor_power_kw` is still `null` in `simulation_params.json`.

#### Figures (same runs as the table)

**Total electricity cost vs integer Agile price** (each half-hour is rounded to the nearest p/kWh; points sum to annual cost; curve is a PCHIP smooth through those points).

Baseline (no PCM):

![Baseline: total £ by rounded Agile price](outputs/regular_thermostat/price_vs_energy.png)

With PCM:

![PCM: total £ by rounded Agile price](outputs/full_energy/price_vs_energy.png)

**Cumulative electricity use and cost**

Baseline:

![Baseline: cumulative kWh and £](outputs/regular_thermostat/energy_and_cost.png)

With PCM:

![PCM: cumulative kWh and £](outputs/full_energy/energy_and_cost.png)

**Indoor vs outdoor temperature**

Baseline:

![Baseline: temperatures](outputs/regular_thermostat/temperature.png)

With PCM:

![PCM: temperatures](outputs/full_energy/temperature.png)

**PCM state and controller mode** (PCM run only)

![PCM tank temperature and latent SOC](outputs/full_energy/pcm_state.png)

![PCM / HP mode over the year](outputs/full_energy/pcm_mode.png)

Other committed plots: `outputs/regular_thermostat/hp_and_cop.png`, `outputs/full_energy/hp_and_cop.png`, `outputs/full_energy/dhw_cylinder.png`, `outputs/full_energy/solar_battery_grid.png`.

Notes:

- If `heat_pump.rated_motor_power_kw` is `null`, the simulator defaults to **3.0 kW** rated motor power. Set the real value in `data/simulation_params.json` when you know it.

Plot interpretation:

- `outputs/full_energy/hp_and_cop.png` shows **raw 30-minute** `hp_pct` and `COP`, plus a **rolling mean** line (default **336 steps ≈ 7 days**).
- `outputs/full_energy/temperature.png` and `outputs/full_energy/energy_and_cost.png` are **not averaged** (they plot raw series; energy/cost plot is cumulative).
- `outputs/full_energy/price_vs_energy.png` bins each half-hour interval to the **nearest integer** Agile import `p/kWh` (inc VAT), sums **net grid cash** (`net_grid_cost_gbp`: import cost minus export credit), plots those totals as points, then a smoothed curve (PCHIP when all bins are non-negative, else linear interpolation). Bins can go **negative** when export credits dominate at that price band.

## PCM tank + forecast-window charging planner (experimental)

`data/simulation_params.json` includes a `pcm_tank` section (hydrated salt PCM, outside tank UA, discharge map, hydraulics limits, superheat cap, and `mpc` rules).

The simulator uses a rolling forecast of Agile prices with this local-time rule:

- **Before 16:00 Europe/London**: forecast window runs to **end of the current local day**
- **At/after 16:00 Europe/London**: forecast window runs to **end of the next local day** (aligned with “next day prices appear at 4pm”)

### Charging / discharge policy (MPC-lite)

Within the forecast window each step:

- Computes a **high-price threshold** as the configured quantile of forecast prices (`pcm_tank.mpc.charge_policy.high_price_quantile`, default **0.9**).
- Finds contiguous **high-price segments** (`price >= threshold`).
- For each high segment, estimates how low PCM **latent SOC** could fall if the house uses PCM for heat while indoor temperature is below setpoint (simple RC step using the same house heat capacity as the main simulation).
- Converts the desired post-segment floor (`pcm_tank.mpc.charge_policy.min_soc_after_high`, default **0.10**) into a **latent-energy budget**, then **greedily allocates** that budget to the **cheapest non-high** half-hours in the window (preferring slots before the segment; falling back to any non-high slot if needed).
- Maps **relative cheapness** within `{current price} ∪ forecast` into a **charge aggressiveness** curve (`charge_rank_gamma`, default **2**): cheaper prices push harder toward `pcm_charge_max_kw_th`, without shrinking below the planner’s allocated energy for that step.
- If the **current** Agile price is **negative**, the planner adds an extra energy allocation controlled by `negative_price_superheat_boost` (default **1.35**) to encourage **superheat charging** toward `pcm_tank.superheat.max_operating_temp_c` (now **80°C** in the bundled params), subject to the HP modulation model.

Controller modes (ordinal plot in `outputs/full_energy/pcm_mode.png`):

- `heat_house`: heat pump heats the house (same baseline thermostat logic)
- `charge_pcm`: heat pump runs targeting PCM charge power on **planner-selected** charge slots (this is the only mode that may charge PCM even if `t_in_c >= t_set_c`)
- `discharge_pcm`: PCM delivers heat into the house during **high-price** intervals, only when the house needs heat (`t_in_c < t_set_c`)

The per-interval CSV includes PCM columns such as `pcm_mode`, `pcm_temp_c`, `pcm_latent_soc`, heat splits (`q_hp_to_house_w`, `q_hp_to_pcm_w`, `q_pcm_to_house_w`), and planner diagnostics:

- `forecast_len`, `forecast_high_price_thr_p_per_kwh`
- `pcm_planned_charge_energy_j`, `pcm_charge_frac` (meaningful when `pcm_mode == charge_pcm`)

