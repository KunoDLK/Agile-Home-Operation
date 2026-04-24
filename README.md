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

- `data/sim_2025_30min.csv` (per-interval temperatures, HP %, COP, site **`elec_kwh`** = HP path + optional **household** loads, **`elec_hp_kwh`**, **`elec_household_kwh`**, per-category `elec_hh_*` columns, **`grid_import_cost_gbp`**, **`export_credit_gbp`**, **`export_credit_pv_direct_gbp`**, **`export_credit_battery_cmd_gbp`**, **`grid_export_pv_direct_kwh`**, **`grid_export_battery_cmd_kwh`** (split export; sum to **`grid_export_kwh`** / credits), `net_grid_cost_gbp`, `import_cash_if_all_grid_gbp`, PV/battery/grid when enabled)
- **Default site model (HP + optional PV, battery, grid export, DHW, household electricity):** plots under `outputs/full_energy/` — temperature, HP/COP, cumulative energy/cost (with dashed cumulative HP vs household when `household_electricity` is enabled), **`price_vs_energy.png`** (net grid cash vs integer Agile import price), **`price_vs_battery_export.png`** / **`price_vs_pv_direct_export.png`** when the matching **split export** totals are non-zero (see plot interpretation), **`household_electricity.png`** when annual household use is non-zero, plus `dhw_cylinder.png` and `solar_battery_grid.png` when those blocks are enabled in `simulation_params.json`. **PCM is optional:** omit the `pcm_tank` key (as in the bundled params) to run without latent storage; add a `pcm_tank` section to enable PCM plots (`pcm_state.png`, `pcm_mode.png`).
- **Baseline (`--no-pcm`):** strips only `pcm_tank` from params (if present); default plot dir is `outputs/regular_thermostat/`. Override with `--out-plots DIR` for either mode.
- **Baseline CSV (optional):** `python scripts/simulate_2025.py --no-pcm --out-csv data/sim_2025_regular_thermostat_30min.csv` writes the comparison time series next to the main `data/sim_2025_30min.csv`.

### Modelled annual totals (2025)

Same weather (`data/temperature_2025_30min.csv`) and Agile prices (`data/agile_2025.csv`). **Cost** is **net grid cash** (`net_grid_cost_gbp` in the CSV): grid import at the half-hour Agile import price minus export at `grid.export_tariff_p_per_kwh`. **Electricity (kWh)** is total **site** consumption before PV: **`elec_kwh`** = heat-pump path (`elec_hp_kwh`: motor + pump + immersion) plus optional **`elec_household_kwh`** — not grid import.

| Run | Site electricity (kWh) | Net grid cost (£) | Effective price (p/kWh) |
|-----|------------------------:|------------------:|--------------------------:|
| Baseline thermostat only (`data/sim_2025_regular_thermostat_30min.csv`, HP only) | 2198.0 | 443.29 | 20.17 |
| Bundled params: HP + household + synthetic PV + battery + DHW, **no PCM** (`data/sim_2025_30min.csv` after `python scripts/simulate_2025.py`) | 4748.5 | −430.33 | −9.06 |
| **Difference (site − baseline)** | **+2550.5** | **−873.62** | **−29.23** |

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

**Site model — grid export vs integer Agile import price** (split export from a full `outputs/full_energy/` run; same x-axis convention as `price_vs_energy.png`):

![Site: battery export credit and kWh vs Agile import price](outputs/full_energy/price_vs_battery_export.png)

![Site: PV-direct export credit and kWh vs Agile import price](outputs/full_energy/price_vs_pv_direct_export.png)

Site-model figures (PV, battery, grid, DHW, household): [full gallery in **Adding solar (PV)**](#adding-solar-pv). With `pcm_tank` configured, the simulator also writes `pcm_state.png` and `pcm_mode.png` under the same output directory as the site run.

Notes:

- If `heat_pump.rated_motor_power_kw` is `null`, the simulator defaults to **3.0 kW** rated motor power. Set the real value in `data/simulation_params.json` when you know it.

Plot interpretation:

- Site **`hp_and_cop.png`** shows **raw 30-minute** `hp_pct` and `COP`, plus a **rolling mean** line (default **336 steps ≈ 7 days**).
- Site **`temperature.png`** and **`energy_and_cost.png`** are **not averaged** (raw series; energy/cost plot is cumulative). When household loads are enabled, the energy plot adds **dashed** cumulative **`elec_hp_kwh`** and **dotted** cumulative **`elec_household_kwh`** alongside total site **`elec_kwh`**.
- Site **`price_vs_energy.png`** bins each half-hour interval to the **nearest integer** Agile import `p/kWh` (inc VAT), sums **net grid cash** (`net_grid_cost_gbp`: import cost minus export credit), plots those totals as points, then a smoothed curve (PCHIP when all bins are non-negative, else linear interpolation). Bins can go **negative** when export credits dominate at that price band.
- Site **`price_vs_battery_export.png`** (when **`grid_export_battery_cmd_kwh`** sums to a positive total): **commanded** export from **battery discharge to the grid** when the half-hour **Agile import** price is at or above **`battery.export_min_import_price_p`** (model step `d2` in `site_pv_battery_grid`). Same integer import-price bins as **`price_vs_energy.png`**: **export credit (£)** on the left, **kWh** on the right.
- Site **`price_vs_pv_direct_export.png`** (when **`grid_export_pv_direct_kwh`** sums to a positive total): **PV surplus** sent to the grid after satisfying site load and **after** absorbing what the battery can charge in that half-hour. Same x-axis convention; **credit (£)** and **kWh** per bin.
- Site **`household_electricity.png`** (only if **`elec_household_kwh`** sums to a positive total): **top** — half-hourly total household kWh; **bottom** — **stacked cumulative** contribution from **`elec_hh_*_kwh`** categories (always-on, lights, cooking, washing machine, dishwasher). If you use **`household_electricity.mode: "csv"`** with no per-category columns, the bottom panel shows a single cumulative total.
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

#### PV / battery / grid export strategy (each half-hour)

The site balance is implemented in **`site_pv_battery_grid`** in [`scripts/simulate_2025.py`](scripts/simulate_2025.py). For each half-hour, **`load_kwh`** is total site electrical demand (heat pump path + household), **`pv_kwh`** is generation, and **`price_p_per_kwh`** is the Agile **import** price for that interval.

1. **Net site balance:** `net = load_kwh − pv_kwh`. If **`net > 0`** (deficit), the battery **discharges into the site** first (up to **`max_discharge_kw`**, SOC floor, and round-trip efficiency) to reduce **`need`**; any remaining **`need`** is **grid import**.
2. **PV surplus:** If **`net < 0`**, surplus **`sur = −net`** charges the battery (up to **`max_charge_kw`** and SOC ceiling). Whatever PV is **left after the battery stops accepting charge** in that same step is **`grid_export_pv_direct_kwh`** — **solar direct export**. That leg is **not** gated on import price; the x-axis on **`price_vs_pv_direct_export.png`** only **correlates** half-hours (many exports happen when Agile happens to be low or mid because those are common price bands when the sun is out).
3. **Commanded battery export:** If the battery is **enabled** and the Agile import price is **≥ `battery.export_min_import_price_p`**, the model exports an extra slice of energy by discharging **`high_price_export_discharge_frac`** of the available discharge “headroom” above the SOC floor — **`grid_export_battery_cmd_kwh`**. This is the **price-triggered** export leg; it clusters around your threshold and high-price periods (see **`price_vs_battery_export.png`**).
4. **Negative import prices:** If **`price_p_per_kwh < 0`**, the model may add **deliberate grid import** to charge the battery (fraction **`neg_price_grid_charge_frac`** of spare charge room), storing cheap energy for later.

Export **cash** in the CSV uses the **flat** SEG-style rate **`grid.export_tariff_p_per_kwh`** on each export kWh (PV-direct and battery-commanded alike). Tune **`export_min_import_price_p`**, **`high_price_export_discharge_frac`**, **`neg_price_grid_charge_frac`**, and power/SOC limits to match how aggressively you want to export vs self-consume.

#### Export vs Agile import price (split)

These plots use the **same integer Agile import price** bins as **`price_vs_energy.png`**: each half-hour is counted in the bin for `round(price_p_per_kwh)`, and **`export_credit_*_gbp`** / **`grid_export_*_kwh`** are **summed** in that bin. Credits use **`grid.export_tariff_p_per_kwh`**. Files are written only if that export stream has a positive annual total.

**Commanded battery grid export** (`outputs/full_energy/price_vs_battery_export.png`) — battery discharge to the grid when import price ≥ **`battery.export_min_import_price_p`**.

![Battery export: credit and kWh vs integer Agile import price](outputs/full_energy/price_vs_battery_export.png)

**Solar direct grid export** (`outputs/full_energy/price_vs_pv_direct_export.png`) — PV surplus exported after site load and after charging the battery up to its limit in that half-hour.

![PV-direct export: credit and kWh vs integer Agile import price](outputs/full_energy/price_vs_pv_direct_export.png)

The same two figures are also listed in **Site model — all graphs** later in this README so every site plot is in one place.

#### CSV outputs (PV-relevant columns)

After `python scripts/simulate_2025.py`, `data/sim_2025_30min.csv` includes (among others):

- **`pv_kwh`**, **`grid_import_kwh`**, **`grid_export_kwh`**, **`batt_charge_kwh`**, **`batt_discharge_kwh`**, **`batt_soc_kwh`**
- **`grid_import_cost_gbp`**, **`export_credit_gbp`**, **`export_credit_pv_direct_gbp`**, **`export_credit_battery_cmd_gbp`**, **`grid_export_pv_direct_kwh`**, **`grid_export_battery_cmd_kwh`** (PV surplus to grid after battery charging; battery discharge to grid when import price ≥ `battery.export_min_import_price_p`; credits use `grid.export_tariff_p_per_kwh`)
- **`elec_kwh`**, **`elec_hp_kwh`**, **`elec_household_kwh`**, **`elec_hh_*_kwh`** (site demand before PV; household optional)
- **`net_grid_cost_gbp`**, **`import_cash_if_all_grid_gbp`**, **`price_p_per_kwh`**

#### Example results (bundled params, 2025 run)

With **synthetic 5 kWp** and **`performance_ratio` 0.78**, **`pv_kwh`** sums to about **8146 kWh** over the year. **Net grid cost** and self-consumption shape depend on **battery** parameters, **export tariff**, **household** loads, and **HP/DHW** demand — re-run after changing JSON and refresh plots with the same command.

#### Site model — all graphs (`outputs/full_energy/`)

Re-run the simulator to regenerate these files after changing params.

**Net grid cash vs integer Agile import price**

![Site: net grid cash vs Agile import price](outputs/full_energy/price_vs_energy.png)

**Commanded battery grid export** (high import-price rule; flat-rate export credit per `grid.export_tariff_p_per_kwh`)

![Site: battery export credit and kWh vs Agile import price](outputs/full_energy/price_vs_battery_export.png)

**Solar direct grid export** (PV surplus after battery charging in the same half-hour)

![Site: PV-direct export credit and kWh vs Agile import price](outputs/full_energy/price_vs_pv_direct_export.png)

**Cumulative site electricity and net grid cost** (dashed / dotted splits when household loads are enabled)

![Site: cumulative electricity and cost](outputs/full_energy/energy_and_cost.png)

**Indoor vs outdoor temperature**

![Site: temperatures](outputs/full_energy/temperature.png)

**Heat pump motor percent and COP** (raw + rolling mean)

![Site: HP percent and COP](outputs/full_energy/hp_and_cop.png)

**Household electricity** (`household_electricity.png`): [figure under **Household electricity (non-heating loads)**](#household-electricity-non-heating-loads) below.

**Solar, grid, battery, and optional household half-hourly kWh**

![Site: PV, grid, battery, household](outputs/full_energy/solar_battery_grid.png)

**Hot water cylinder** (when `dhw_cylinder.enabled` is true)

![Site: DHW cylinder temperature](outputs/full_energy/dhw_cylinder.png)

### Household electricity (non-heating loads)

Written to **`outputs/full_energy/household_electricity.png`** (same filename under `--out-plots` when non-zero annual `elec_household_kwh`): half-hourly total on top, stacked cumulative end-uses below.

![Household electricity — half-hourly use and cumulative by category](outputs/full_energy/household_electricity.png)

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

