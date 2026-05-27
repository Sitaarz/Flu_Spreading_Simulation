"""Download CDC FluView surveillance data from the Delphi Epidata API.

The Delphi project (Carnegie Mellon) republishes the CDC's ILINet
influenza-like-illness surveillance feed at a weekly cadence keyed by
MMWR epidemiological weeks. This script:

1. Pulls a season's worth of weekly ILI counts for a given region.
2. Picks the latest ``issue`` per epiweek so revisions don't double-count.
3. Distributes each weekly count uniformly across its 7 calendar days to
   produce a daily curve in the shape expected by ``scripts/calibrate.py``
   (two columns ``day, new_infections``; extra metadata columns are kept
   but ignored by the calibrator).
4. Optionally smooths the resulting step function with a centred rolling
   mean.

Example
-------
    # 2017-2018 season, US national, raw ILI counts
    python scripts/fetch_delphi.py --season 2017-2018 --region nat \
        --out data/flu_delphi_2017_2018.csv

    # 2019-2020 season for HHS region 1 (New England), smoothed
    python scripts/fetch_delphi.py --season 2019-2020 --region hhs1 \
        --smooth 7 --out data/flu_delphi_hhs1_2019_2020.csv
"""

from __future__ import annotations

import argparse
from datetime import timedelta
from pathlib import Path
from typing import Sequence

import pandas as pd

try:
    from delphi_epidata import Epidata
    from epiweeks import Week
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "delphi-epidata and epiweeks are required. Install via\n"
        "    pip install delphi-epidata epiweeks"
    ) from exc


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def parse_season(season: str) -> tuple[int, int]:
    """Convert a season string like ``'2017-2018'`` to an epiweek range.

    Flu seasons by convention run from MMWR week 40 of the first year to
    week 20 of the next year (October -> late May).
    """

    try:
        start_year, end_year = (int(part) for part in season.split("-"))
    except ValueError as exc:
        raise SystemExit(f"--season must look like 'YYYY-YYYY', got {season!r}") from exc
    if end_year - start_year != 1:
        raise SystemExit(
            f"--season must span two consecutive years, got {season!r}"
        )
    return start_year * 100 + 40, end_year * 100 + 20


def fetch_fluview(
    regions: Sequence[str], start_ew: int, end_ew: int
) -> pd.DataFrame:
    """Query the Delphi ``fluview`` endpoint and return a tidy DataFrame.

    The API returns one row per (region, epiweek, issue); revised issues
    can shadow the original report. We keep only the latest issue per
    (region, epiweek) so weekly totals are not double-counted.
    """

    res = Epidata.fluview(list(regions), [Epidata.range(start_ew, end_ew)])
    if res.get("result") != 1:
        raise RuntimeError(
            f"Delphi API error: result={res.get('result')} message={res.get('message')!r}"
        )
    epidata = res.get("epidata") or []
    if not epidata:
        raise RuntimeError(
            "Delphi returned an empty payload — check region/epiweek arguments."
        )
    df = pd.DataFrame(epidata)
    df = (
        df.sort_values(["region", "epiweek", "issue"])
          .drop_duplicates(["region", "epiweek"], keep="last")
          .reset_index(drop=True)
    )
    return df


def weekly_to_daily(weekly_df: pd.DataFrame, value_col: str) -> pd.DataFrame:
    """Spread each weekly value across the 7 days of its epiweek.

    Uniform distribution is the most defensible assumption without extra
    information; if the calibrator needs a smoother curve, apply a
    centred rolling mean afterwards via ``--smooth``.
    """

    if value_col not in weekly_df.columns:
        raise SystemExit(
            f"Column {value_col!r} not present in Delphi payload "
            f"(available: {sorted(weekly_df.columns)})"
        )

    weekly_df = weekly_df.sort_values("epiweek").reset_index(drop=True)
    start_date = Week.fromstring(str(weekly_df["epiweek"].iloc[0])).startdate()

    rows: list[dict] = []
    for _, row in weekly_df.iterrows():
        wk = Week.fromstring(str(row["epiweek"]))
        raw = row[value_col]
        weekly_val = 0.0 if pd.isna(raw) else float(raw)
        daily_val = weekly_val / 7.0
        for offset in range(7):
            day_date = wk.startdate() + timedelta(days=offset)
            rows.append(
                {
                    "day": (day_date - start_date).days,
                    "date": day_date.isoformat(),
                    "epiweek": int(row["epiweek"]),
                    "new_infections": daily_val,
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument(
        "--region",
        default="nat",
        help="Delphi region code (e.g. 'nat', 'hhs1'..'hhs10', 'cen1'..'cen9', "
             "or two-letter US state code).",
    )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--season",
        help="Flu season like '2017-2018' (epiweeks YYYY40..(YYYY+1)20).",
    )
    group.add_argument(
        "--epiweeks",
        nargs=2,
        type=int,
        metavar=("FROM", "TO"),
        help="Explicit epiweek range, e.g. --epiweeks 201740 201820.",
    )
    p.add_argument(
        "--value-col",
        default="num_ili",
        choices=["num_ili", "wili", "ili", "num_patients"],
        help="Which fluview column to treat as the case curve "
             "(num_ili = raw ILI count, default).",
    )
    p.add_argument(
        "--smooth",
        type=int,
        default=0,
        help="Optional centred rolling mean window in days (0 = none).",
    )
    p.add_argument(
        "--out",
        type=Path,
        default=Path("data/flu_delphi.csv"),
        help="Destination CSV path.",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    if args.season:
        start_ew, end_ew = parse_season(args.season)
    else:
        start_ew, end_ew = args.epiweeks

    print(
        f"Fetching FluView region={args.region!r}, epiweeks {start_ew}..{end_ew} "
        f"(value column = {args.value_col})"
    )
    weekly = fetch_fluview([args.region], start_ew, end_ew)
    print(f"  -> {len(weekly)} weekly records returned")

    daily = weekly_to_daily(weekly, args.value_col)
    if args.smooth and args.smooth > 1:
        daily["new_infections"] = (
            daily["new_infections"]
            .rolling(args.smooth, center=True, min_periods=1)
            .mean()
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    out_df = daily[["day", "new_infections", "date", "epiweek"]]
    out_df.to_csv(args.out, index=False)

    peak_idx = int(out_df["new_infections"].idxmax())
    print(f"Wrote {len(out_df)} daily rows to {args.out}")
    print(
        f"Peak {args.value_col} = {out_df['new_infections'].iloc[peak_idx]:.2f} "
        f"on day {out_df['day'].iloc[peak_idx]} ({out_df['date'].iloc[peak_idx]})"
    )


if __name__ == "__main__":
    main()
