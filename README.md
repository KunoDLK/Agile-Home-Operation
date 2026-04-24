# Simulation outputs

This repo’s main simulation is **`scripts/simulate_2025.py`**. It runs a **30‑minute** year (2025) using:

- **Params**: `data/simulation_params.json`
- **Outdoor temperature**: `data/temperature_2025_30min.csv`
- **Octopus Agile import prices**: `data/agile_2025.csv`

It writes a time‑series CSV (**`data/sim_2025_30min.csv`**) and produces the plots documented below.

## Run

```bash
python scripts/simulate_2025.py --out-plots outputs/full_energy --plot-rolling-steps 336
```

- **`--out-plots outputs/full_energy`**: writes the site-model PNGs to `outputs/full_energy/` (these are the images embedded below).
- **`--plot-rolling-steps 336`**: adds a 7‑day rolling mean line to the HP/COP plot (raw series still shown).

## How the simulation works

### Timeline and inputs

- The simulator works in **half‑hour steps**. Each step has:
  - outdoor temperature (`t_out_c`)
  - Agile import price (`price_p_per_kwh`, p/kWh inc VAT)
  - a `dt_s` duration (normally 1800 seconds)

### Space heat + heat pump

- The building is a single-zone thermal store with:
  - a **heat loss coefficient** (W/K)
  - an **effective heat capacity** (J/K)
- A thermostat tries to hold `t_in_c` near `t_set_c`.
- The heat pump electrical power is set via a simple controller and converted to heat using a **COP map** (COP is a bilinear interpolation on outdoor temperature × motor power %).

### DHW cylinder (optional)

If `dhw_cylinder.enabled` is true:

- A lumped DHW cylinder evolves via:
  - HP-to-DHW diversion (`q_hp_to_dhw_w`)
  - immersion heater (`immersion_kw`)
  - losses to ambient and draw profile

### Household electricity (optional)

If `household_electricity.enabled` is true:

- The sim adds **non-heating electrical demand** (`elec_household_kwh`) (always‑on, lights, cooking, washing machine, dishwasher; or CSV mode).
- This is **added to** the heat‑pump electrical path (`elec_hp_kwh`) to form total site demand before PV/battery/grid: `elec_kwh`.

### PV + battery + grid

Each half-hour uses the site balance function `site_pv_battery_grid`:

1. **PV offsets site demand**: `net = load_kwh − pv_kwh`.
2. If **deficit** (`net > 0`): the battery discharges to cover as much as it can, then the remainder is **grid import**.
3. If **surplus** (`net < 0`): PV charges the battery up to its limit; leftover PV becomes **direct PV export** (`grid_export_pv_direct_kwh`).
4. If the Agile import price is **≥ `battery.export_min_import_price_p`**, the model may discharge an extra slice of the battery to the grid as **commanded battery export** (`grid_export_battery_cmd_kwh`).
5. If the Agile import price is **negative**, the model may deliberately **import** to charge the battery (fraction `neg_price_grid_charge_frac` of available charge room).

Costs:

- **Import cost**: grid import kWh × Agile import price.
- **Export credit**: grid export kWh × flat `grid.export_tariff_p_per_kwh`.
- **Net**: `net_grid_cost_gbp = grid_import_cost_gbp − export_credit_gbp`.

---

## Output graphs (embedded)

All images below are written under `outputs/full_energy/` when you run with `--out-plots outputs/full_energy`.

## Battery vs no-battery comparison (same PV)

To compare behaviour with the same PV but **without** the battery, run:

```bash
# With battery (writes outputs/full_energy/*)
python scripts/simulate_2025.py --out-plots outputs/full_energy --out-csv data/sim_2025_with_battery_30min.csv

# No battery (set battery.enabled=false in data/simulation_params.json first)
python scripts/simulate_2025.py --out-plots outputs/no_battery --out-csv data/sim_2025_no_battery_30min.csv
```

From the latest runs in this repo:

- **With battery**: net grid cash ≈ **−£430.33**
- **No battery**: net grid cash ≈ **−£402.60**
- **Difference (with − no)**: **−£27.73** (battery improves net by ~£27.73 in this toy export-credit accounting)

Key differences you should expect:

- **With battery**: lower **grid import**, and some export is shifted into high-price windows via **commanded battery export** (`price_vs_battery_export.png`).
- **No battery**: higher **grid import**, and all export is **PV-direct** (so there is no battery-export plot).

### No-battery plots (`outputs/no_battery/`)

![No battery: solar, grid and battery](outputs/no_battery/solar_battery_grid.png)

Without the battery, you’ll see larger **grid import** and larger **PV-direct export** spikes (no SOC panel behaviour beyond a flat/nonexistent battery).

![No battery: net grid cash vs integer Agile import price](outputs/no_battery/price_vs_energy.png)

This is the same “net £ vs binned Agile import price” chart, but with the battery removed.

![No battery: PV-direct export vs integer Agile import price](outputs/no_battery/price_vs_pv_direct_export.png)

PV-direct export still exists, but **battery-commanded export disappears** when the battery is disabled.

### `outputs/full_energy/temperature.png`

![Temperatures](outputs/full_energy/temperature.png)

Shows **outdoor** temperature (`t_out_c`), **indoor** temperature (`t_in_c`), and the thermostat **setpoint** (`t_set_c`) for the year.

### `outputs/full_energy/hp_and_cop.png`

![Heat pump output and COP](outputs/full_energy/hp_and_cop.png)

Shows the **heat pump motor power %** and **COP** each half-hour (raw), plus an optional rolling mean (set by `--plot-rolling-steps`) for readability.

### `outputs/full_energy/energy_and_cost.png`

![Cumulative electricity and net grid cost](outputs/full_energy/energy_and_cost.png)

Left axis is cumulative **site electricity** `elec_kwh` (kWh). If household electricity is enabled, it also shows the split:

- `elec_hp_kwh` (HP motor + pump + immersion)
- `elec_household_kwh` (non-heating loads)

Right axis is cumulative **net grid cash** (`net_grid_cost_gbp_cum`): import cost minus export credit.

### `outputs/full_energy/solar_battery_grid.png`

![Solar, battery and grid](outputs/full_energy/solar_battery_grid.png)

Top panel shows per-step kWh flows:

- PV generation (`pv_kwh`)
- grid import (`grid_import_kwh`)
- grid export (plotted negated for scale) (`grid_export_kwh`)
- optional household demand overlay (`elec_household_kwh`)

Bottom panel shows battery state of charge (`batt_soc_kwh`).

### `outputs/full_energy/price_vs_energy.png`

![Net grid cash vs integer Agile import price](outputs/full_energy/price_vs_energy.png)

This is **not** a time-series plot. It bins each half-hour by **rounded integer Agile import price** and sums **`net_grid_cost_gbp`** in each bin.

- Positive bins mean “net import cost dominated” at that price band.
- Negative bins mean “export credit dominated” at that price band.

### `outputs/full_energy/price_vs_battery_export.png`

![Commanded battery export vs integer Agile import price](outputs/full_energy/price_vs_battery_export.png)

This bins by the same integer Agile import price, but shows **battery-commanded grid export** (triggered when price ≥ `battery.export_min_import_price_p`):

- left axis: summed **export credit** (`export_credit_battery_cmd_gbp`)
- right axis: summed **export energy** (`grid_export_battery_cmd_kwh`)

### `outputs/full_energy/price_vs_pv_direct_export.png`

![PV-direct export vs integer Agile import price](outputs/full_energy/price_vs_pv_direct_export.png)

Same binning, but for **PV-direct export** (PV surplus after charging the battery in that half-hour):

- left axis: summed **export credit** (`export_credit_pv_direct_gbp`)
- right axis: summed **export energy** (`grid_export_pv_direct_kwh`)

Note: PV-direct export is not price-gated in this model; the x-axis shows the **import** tariff that happened to coincide with sunny/export half-hours.

### `outputs/full_energy/dhw_cylinder.png` (optional)

![DHW cylinder temperature](outputs/full_energy/dhw_cylinder.png)

Only written when `dhw_cylinder.enabled` is true. Shows DHW cylinder temperature (`dhw_t_c`) over time.

### `outputs/full_energy/household_electricity.png` (optional)

![Household electricity](outputs/full_energy/household_electricity.png)

Only written when annual household electricity is non-zero.

- Top: half-hourly total household kWh (`elec_household_kwh`).
- Bottom: stacked cumulative breakdown by end-use category (`elec_hh_*_kwh`).

