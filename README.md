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

- `data/sim_2025_30min.csv` (per-interval temperatures, HP %, COP, site **`elec_kwh`** = HP path + optional **household** loads, **`elec_hp_kwh`**, **`elec_household_kwh`**, per-category `elec_hh_*` columns, `net_grid_cost_gbp`, `import_cash_if_all_grid_gbp`, PV/battery/grid when enabled)
- **Default site model (HP + optional PV, battery, grid export, DHW, household electricity):** plots under `outputs/full_energy/` — temperature, HP/COP, cumulative energy/cost (with dashed cumulative HP vs household when `household_electricity` is enabled), **net** price-vs-cash chart, plus `dhw_cylinder.png` and `solar_battery_grid.png` when those blocks are enabled in `simulation_params.json`. **PCM is optional:** omit the `pcm_tank` key (as in the bundled params) to run without latent storage; add a `pcm_tank` section to enable PCM plots (`pcm_state.png`, `pcm_mode.png`).
- **Baseline (`--no-pcm`):** strips only `pcm_tank` from params (if present); default plot dir is `outputs/regular_thermostat/`. Override with `--out-plots DIR` for either mode.
- **Baseline CSV (optional):** `python scripts/simulate_2025.py --no-pcm --out-csv data/sim_2025_regular_thermostat_30min.csv` writes the comparison time series next to the main `data/sim_2025_30min.csv`.

### Modelled annual totals (2025)

Same weather (`data/temperature_2025_30min.csv`) and Agile prices (`data/agile_2025.csv`). **Cost** is **net grid cash** (`net_grid_cost_gbp` in the CSV): grid import at the half-hour Agile import price minus export at `grid.export_tariff_p_per_kwh`. **Electricity (kWh)** is total **site** consumption before PV: **`elec_kwh`** = heat-pump path (`elec_hp_kwh`: motor + pump + immersion) plus optional **`elec_household_kwh`** — not grid import.

| Run | Site electricity (kWh) | Net grid cost (£) | Effective price (p/kWh) |
|-----|------------------------:|------------------:|--------------------------:|
| Baseline thermostat only (`data/sim_2025_regular_thermostat_30min.csv`, HP only) | 2198.0 | 443.29 | 20.17 |
| Bundled params: HP + household + synthetic PV + battery + DHW, **no PCM** (`data/sim_2025_30min.csv` after `python scripts/simulate_2025.py`) | 4748.5 | −436.35 | −9.19 |
| **Difference (site − baseline)** | **+2550.5** | **−879.64** | **−29.36** |

The site row mixes **higher import** from extra plug loads with **PV/battery/export** behaviour; net cost is still illustrative — tune `pv`, `battery`, `household_electricity`, and `grid.export_tariff_p_per_kwh` to match your installation.

**Effective price** uses net grid cost divided by site `elec_kwh` as in the table (use `grid_import_kwh` instead if you want a price per imported kWh).

#### Figures (same runs as the table)

Baseline thermostat (`python scripts/simulate_2025.py --no-pcm`): HP-only comparison under `outputs/regular_thermostat/`. The **full site model** with PV, battery, export, DHW, and household loads is shown under **`outputs/full_energy/`** — see [**Adding solar (PV)**](#adding-solar-pv) below for every site plot and PV-oriented setup notes.

**Total electricity cost vs integer Agile price** (each half-hour is rounded to the nearest p/kWh; points sum to annual cost; curve is a PCHIP smooth through those points).

Baseline:

![Baseline: total £ by rounded Agile price](outputs/regular_thermostat/price_vs_energy.png)

**Cumulative electricity use and cost**

Baseline:

![Baseline: cumulative kWh and £](outputs/regular_thermostat/energy_and_cost.png)

**Indoor vs outdoor temperature**

Baseline:

![Baseline: temperatures](outputs/regular_thermostat/temperature.png)

**Baseline HP output and COP** (`outputs/regular_thermostat/hp_and_cop.png`):

![Baseline: HP percent and COP](outputs/regular_thermostat/hp_and_cop.png)

Site-model figures (PV, battery, grid, DHW, household): [full gallery in the next section](#adding-solar-pv). With `pcm_tank` configured, the simulator also writes `pcm_state.png` and `pcm_mode.png` under the same output directory as the site run.

Notes:

- If `heat_pump.rated_motor_power_kw` is `null`, the simulator defaults to **3.0 kW** rated motor power. Set the real value in `data/simulation_params.json` when you know it.

Plot interpretation:

- Site **`hp_and_cop.png`** shows **raw 30-minute** `hp_pct` and `COP`, plus a **rolling mean** line (default **336 steps ≈ 7 days**).
- Site **`temperature.png`** and **`energy_and_cost.png`** are **not averaged** (raw series; energy/cost plot is cumulative). When household loads are enabled, the energy plot adds **dashed** cumulative **`elec_hp_kwh`** and **dotted** cumulative **`elec_household_kwh`** alongside total site **`elec_kwh`**.
- Site **`price_vs_energy.png`** bins each half-hour interval to the **nearest integer** Agile import `p/kWh` (inc VAT), sums **net grid cash** (`net_grid_cost_gbp`: import cost minus export credit), plots those totals as points, then a smoothed curve (PCHIP when all bins are non-negative, else linear interpolation). Bins can go **negative** when export credits dominate at that price band.
- Site **`solar_battery_grid.png`**: per half-hour **PV generation** (`pv_kwh`), **grid import** / **export** (`grid_import_kwh`, `grid_export_kwh`; export shown negated on the chart), and **battery SOC** (`batt_soc_kwh`). If **`household_electricity`** is enabled, a **household electricity** trace (`elec_household_kwh`) is overlaid so you can see plug loads alongside PV and grid exchange.

### Adding solar (PV)

Solar is modelled as **half-hourly electrical generation (kWh per interval)** that offsets site demand before the **battery** and **grid** rules run. You normally configure **`pv`** together with **`battery`** and **`grid`** so exports and SOC behaviour match how you want to interpret the site.

#### `pv` in `data/simulation_params.json`

1. **`enabled`**: `true` to include PV in the site balance each step.
2. **`mode`**:
   - **`synthetic`** (default): a simple **diurnal + seasonal** shape from **`kwp_dc`** (DC nameplate kWp) and **`performance_ratio`**, scaled to each row’s **`dt_s`**. This is an **illustrative** profile, not a full irradiance or shading model.
   - **`csv`**: measured or third-party PV. Set **`csv_path`** (default `data/solar_2025_30min.csv` if omitted). The file must have **`valid_from_utc`** (ISO 8601, **UTC**, aligned with the merged simulation timeline) and **`pv_kwh`** (energy generated in that half-hour, kWh).

#### `battery` and `grid` (how they interact with PV)

- **`battery`**: when **`enabled`**, the simulator tracks **SOC** (`batt_soc_kwh`), **charge/discharge** (`batt_charge_kwh`, `batt_discharge_kwh`), round-trip efficiency, max charge/discharge power, and heuristics such as **export when import price is high** and **extra grid charging on negative prices** (see keys in the bundled JSON: `export_min_import_price_p`, `high_price_export_discharge_frac`, `neg_price_grid_charge_frac`, etc.).
- **`grid.export_tariff_p_per_kwh`**: flat **export** credit (p/kWh) applied to **`grid_export_kwh`** when computing **`net_grid_cost_gbp`**. Import still uses the half-hour **Agile** price from `data/agile_2025.csv`.

#### CSV outputs (PV-relevant columns)

After `python scripts/simulate_2025.py`, `data/sim_2025_30min.csv` includes (among others):

- **`pv_kwh`**, **`grid_import_kwh`**, **`grid_export_kwh`**, **`batt_charge_kwh`**, **`batt_discharge_kwh`**, **`batt_soc_kwh`**
- **`elec_kwh`**, **`elec_hp_kwh`**, **`elec_household_kwh`**, **`elec_hh_*_kwh`** (site demand before PV; household optional)
- **`net_grid_cost_gbp`**, **`import_cash_if_all_grid_gbp`**, **`price_p_per_kwh`**

#### Example results (bundled params, 2025 run)

With **synthetic 5 kWp** and **`performance_ratio` 0.78**, **`pv_kwh`** sums to about **8146 kWh** over the year. **Net grid cost** and self-consumption shape depend on **battery** parameters, **export tariff**, **household** loads, and **HP/DHW** demand — re-run after changing JSON and refresh plots with the same command.

#### Site model — all graphs (`outputs/full_energy/`)

Re-run the simulator to regenerate these files after changing params.

**Net grid cash vs integer Agile import price**

![Site: net grid cash vs Agile import price](outputs/full_energy/price_vs_energy.png)

**Cumulative site electricity and net grid cost** (dashed / dotted splits when household loads are enabled)

![Site: cumulative electricity and cost](outputs/full_energy/energy_and_cost.png)

**Indoor vs outdoor temperature**

![Site: temperatures](outputs/full_energy/temperature.png)

**Heat pump motor percent and COP** (raw + rolling mean)

![Site: HP percent and COP](outputs/full_energy/hp_and_cop.png)

**Solar, grid, battery, and optional household half-hourly kWh**

![Site: PV, grid, battery, household](outputs/full_energy/solar_battery_grid.png)

**Hot water cylinder** (when `dhw_cylinder.enabled` is true)

![Site: DHW cylinder temperature](outputs/full_energy/dhw_cylinder.png)

### Household electricity (non-heating loads)

Optional block **`household_electricity`** in `data/simulation_params.json` adds **half-hourly kWh** that is summed with the heat-pump electrical path before PV/battery/grid. Everything is **30-minute averages** (no sub-minute spikes).

- **`enabled`**: `false` omits the model ( **`elec_household_kwh`** columns are still present as zeros for a stable CSV schema).
- **`mode`**: **`synthetic`** (default) composes loads from the keys below. **`csv`** reads **`valid_from_utc`** plus either **`other_load_kwh`** per interval or **`other_load_kw`** (converted with each row’s **`dt_s`**), merged like the PV CSV.
- **`timezone`**, **`random_seed`**: used for local time-of-day and for placing washing-machine/dishwasher cycles.
- **`always_on_kw`**: constant small power (fridge, standby, networking).
- **`lights`**: optional **`annual_kwh`** scaled to a default evening-heavy **48-slot** profile, or your own **`profile_w_by_half_hour`** (48 values, watts during that half-hour).
- **`cooking`**: **`annual_kwh`** spread using **`meal_weight_by_hour`** (24 weights) or defaults (meal-time bumps).
- **`washing_machine`** / **`dishwasher`**: rectangular **cycles** — **`cycles_per_week`**, **`energy_kwh_per_cycle`**, **`duration_half_hours`**, **`weekdays`** (0=Monday … 6=Sunday), **`window_start_hour_local`** / **`window_end_hour_local`** (half-hour cycles must finish by the end hour boundary).

The CSV includes **`elec_hp_kwh`**, **`elec_household_kwh`**, and per-category **`elec_hh_*_kwh`** columns. **`import_cash_if_all_grid_gbp`** is site **`elec_kwh`** × import price (counterfactual if nothing were self-consumed or exported); **`hp_import_cash_gbp`** is kept as the **same value** for backward compatibility.

## PCM tank + forecast-window charging planner (experimental)

**Optional.** The bundled `data/simulation_params.json` does **not** include PCM. To try it, add a **`pcm_tank`** section (hydrated salt PCM, outside tank UA, discharge map, hydraulics limits, superheat cap, and `mpc` rules). The simulator only writes `pcm_state.png` / `pcm_mode.png` when that block is present and active.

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

