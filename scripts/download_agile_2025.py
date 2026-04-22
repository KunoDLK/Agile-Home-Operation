from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional

import pandas as pd
import requests

try:
    from zoneinfo import ZoneInfo
except Exception:  # pragma: no cover
    ZoneInfo = None  # type: ignore


OCTOPUS_BASE = "https://api.octopus.energy/v1"


def _parse_utc(ts: str) -> datetime:
    # API timestamps are like "2026-04-22T14:30:00Z"
    if not ts.endswith("Z"):
        raise ValueError(f"Expected Zulu timestamp, got: {ts}")
    return datetime.fromisoformat(ts.replace("Z", "+00:00")).astimezone(timezone.utc)


def _iso_z(dt: datetime) -> str:
    return dt.astimezone(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def fetch_all_unit_rates(
    product_code: str,
    tariff_code: str,
    period_from_utc: datetime,
    period_to_utc: datetime,
    *,
    session: Optional[requests.Session] = None,
    page_size: int = 1500,
    polite_sleep_s: float = 0.05,
) -> List[Dict[str, Any]]:
    """
    Returns raw 'results' entries from Octopus API, across all pages.
    """
    if period_from_utc.tzinfo is None or period_to_utc.tzinfo is None:
        raise ValueError("period_from_utc and period_to_utc must be timezone-aware")

    url = (
        f"{OCTOPUS_BASE}/products/{product_code}/electricity-tariffs/"
        f"{tariff_code}/standard-unit-rates/"
    )
    params = {
        "period_from": _iso_z(period_from_utc),
        "period_to": _iso_z(period_to_utc),
        "page_size": str(page_size),
    }

    s = session or requests.Session()

    out: List[Dict[str, Any]] = []
    next_url: Optional[str] = url
    next_params: Optional[Dict[str, str]] = params

    while next_url:
        resp = s.get(next_url, params=next_params, timeout=60)
        resp.raise_for_status()
        payload = resp.json()
        results = payload.get("results", [])
        if not isinstance(results, list):
            raise ValueError("Unexpected API response: results is not a list")
        out.extend(results)

        next_url = payload.get("next")
        next_params = None  # 'next' already includes query string

        if polite_sleep_s:
            time.sleep(polite_sleep_s)

    return out


def normalize_rates(
    raw_results: Iterable[Dict[str, Any]],
    *,
    product_code: str,
    tariff_code: str,
    local_tz: str = "Europe/London",
) -> pd.DataFrame:
    if ZoneInfo is None:
        raise RuntimeError("zoneinfo unavailable; use Python 3.9+")

    tz = ZoneInfo(local_tz)
    rows: List[Dict[str, Any]] = []

    for r in raw_results:
        vf = _parse_utc(r["valid_from"])
        vt = _parse_utc(r["valid_to"])
        rows.append(
            {
                "valid_from_utc": _iso_z(vf),
                "valid_to_utc": _iso_z(vt),
                "valid_from_local": vf.astimezone(tz).replace(microsecond=0).isoformat(),
                "valid_to_local": vt.astimezone(tz).replace(microsecond=0).isoformat(),
                "value_inc_vat": float(r["value_inc_vat"]),
                "value_exc_vat": float(r["value_exc_vat"]),
                "product_code": product_code,
                "tariff_code": tariff_code,
            }
        )

    df = pd.DataFrame(rows)
    if df.empty:
        return df

    df = df.sort_values(["valid_from_utc"], ascending=True).reset_index(drop=True)
    return df


def write_csv(df: pd.DataFrame, out_dir: str, *, stem: str) -> str:
    _ensure_dir(out_dir)
    csv_path = os.path.join(out_dir, f"{stem}.csv")

    df.to_csv(csv_path, index=False)
    return csv_path


def expected_half_hours_in_year(year: int) -> int:
    start = datetime(year, 1, 1, tzinfo=timezone.utc)
    end = datetime(year + 1, 1, 1, tzinfo=timezone.utc)
    seconds = int((end - start).total_seconds())
    return seconds // (30 * 60)


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--product", default="AGILE-24-04-03")
    p.add_argument("--tariff", default="E-1R-AGILE-24-04-03-M")
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--out-dir", default="data")
    p.add_argument("--stem", default=None, help="Output filename stem (default: agile_<year>)")
    p.add_argument("--page-size", type=int, default=1500)
    args = p.parse_args(argv)

    product_code = args.product
    tariff_code = args.tariff
    year = args.year

    period_from_utc = datetime(year, 1, 1, 0, 0, 0, tzinfo=timezone.utc)
    period_to_utc = datetime(year + 1, 1, 1, 0, 0, 0, tzinfo=timezone.utc)

    raw = fetch_all_unit_rates(
        product_code=product_code,
        tariff_code=tariff_code,
        period_from_utc=period_from_utc,
        period_to_utc=period_to_utc,
        page_size=args.page_size,
    )

    df = normalize_rates(raw, product_code=product_code, tariff_code=tariff_code)

    expected = expected_half_hours_in_year(year)
    got = int(len(df))

    stem = args.stem or f"agile_{year}"
    csv_path = write_csv(df, args.out_dir, stem=stem)

    print(f"Downloaded intervals: {got} (expected ~{expected})")
    if got:
        print(f"First interval: {df.iloc[0]['valid_from_utc']} → {df.iloc[0]['valid_to_utc']}")
        print(f"Last interval : {df.iloc[-1]['valid_from_utc']} → {df.iloc[-1]['valid_to_utc']}")
        print(
            "Price stats (inc VAT, p/kWh): "
            f"min={df['value_inc_vat'].min():.4g}, "
            f"mean={df['value_inc_vat'].mean():.4g}, "
            f"max={df['value_inc_vat'].max():.4g}"
        )
    print(f"Wrote: {csv_path}")

    # Don't hard-fail if Octopus has missing/extra intervals due to data issues, but warn.
    if got and abs(got - expected) > 5:
        print(
            f"WARNING: Interval count differs from expected by {got - expected}. "
            "This may indicate missing data or filtering mismatch."
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

