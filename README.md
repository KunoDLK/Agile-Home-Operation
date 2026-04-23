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

Outputs:

- `data/sim_2025_30min.csv` (per-interval temperatures, HP %, COP, electricity, cost)
- `outputs/temperature.png`
- `outputs/hp_and_cop.png`
- `outputs/energy_and_cost.png`
- `outputs/price_vs_energy.png` (total £ spent at each integer Agile price + smoothed curve)
- `outputs/pcm_state.png` (PCM temperature + latent state)
- `outputs/pcm_mode.png` (controller mode over time)

Notes:

- If `heat_pump.rated_motor_power_kw` is `null`, the simulator defaults to **3.0 kW** rated motor power. Set the real value in `data/simulation_params.json` when you know it.

Plot interpretation:

- `outputs/hp_and_cop.png` shows **raw 30-minute** `hp_pct` and `COP`, plus a **rolling mean** line (default **336 steps ≈ 7 days**).
- `outputs/temperature.png` and `outputs/energy_and_cost.png` are **not averaged** (they plot raw series; energy/cost plot is cumulative).
- `outputs/price_vs_energy.png` bins each half-hour interval to the **nearest integer** Agile `p/kWh` (inc VAT), sums **`cost_gbp`** for that integer price, plots those totals as points, then draws a **monotone smoothed curve (PCHIP)** through the points. The **sum of the discrete points** equals total annual electricity cost; the filled curve is a visual aid and should be very close to that total when integrated in £·(p/kWh) units, but the exact discrete sum remains the authoritative total.

## PCM tank + price-aware control (experimental)

`data/simulation_params.json` includes a `pcm_tank` section (hydrated salt PCM, outside tank UA, discharge map, hydraulics limits, and `mpc` thresholds).

The simulator uses a simple rolling forecast of Agile prices with this local-time rule:

- **Before 16:00 Europe/London**: forecast window runs to **end of the current local day**
- **At/after 16:00 Europe/London**: forecast window runs to **end of the next local day** (aligned with “next day prices appear at 4pm”)

Controller modes (ordinal plot in `outputs/pcm_mode.png`):

- `heat_house`: heat pump heats the house (same baseline thermostat logic)
- `charge_pcm`: heat pump runs targeting PCM charge power (cheap intervals)
- `discharge_pcm`: PCM delivers heat into the house (expensive intervals, only when the house needs heat)

The per-interval CSV includes PCM columns such as `pcm_mode`, `pcm_temp_c`, `pcm_latent_soc`, heat splits (`q_hp_to_house_w`, `q_hp_to_pcm_w`, `q_pcm_to_house_w`), and forecast diagnostics (`forecast_len`, threshold prices).

