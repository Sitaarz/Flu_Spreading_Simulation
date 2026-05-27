"""Run many seeded replications and aggregate the results.

The script wraps :class:`flu_abm.model.FluModel` so that ``mesa.batch_run``
can drive it, then computes median + percentile envelopes for the standard
outcome metrics (total attack, peak infectious, time-to-peak) and produces
a fan plot of the daily prevalence.

Example
-------
    python scripts/run_monte_carlo.py --runs 30 --days 180 --n-agents 5000
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flu_abm import FluModel, Params  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Monte Carlo replications of FluModel.")
    parser.add_argument("--runs", type=int, default=20, help="Number of replications.")
    parser.add_argument("--n-agents", type=int, default=5_000)
    parser.add_argument("--days", type=int, default=180)
    parser.add_argument("--initial-infected", type=int, default=10)
    parser.add_argument("--base-seed", type=int, default=1000)
    parser.add_argument(
        "--no-vaccination", action="store_true", help="Disable vaccination."
    )
    parser.add_argument(
        "--no-isolation", action="store_true", help="Disable voluntary isolation."
    )
    parser.add_argument(
        "--no-school-closure", action="store_true", help="Disable school closures."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results"),
        help="Output directory for plots / CSV.",
    )
    return parser.parse_args()


def _build_params(args: argparse.Namespace, seed: int) -> Params:
    return Params(
        n_agents=args.n_agents,
        n_days=args.days,
        rng_seed=seed,
        initial_infected=args.initial_infected,
        vaccination_enabled=not args.no_vaccination,
        isolation_enabled=not args.no_isolation,
        school_closure_enabled=not args.no_school_closure,
    )


def _run_one(args: argparse.Namespace, seed: int) -> pd.DataFrame:
    params = _build_params(args, seed)
    model = FluModel(params)
    model.run(params.n_days)
    df = model.datacollector.get_model_vars_dataframe().reset_index(drop=True)
    df["seed"] = seed
    return df


def _stack_runs(dfs: list[pd.DataFrame]) -> pd.DataFrame:
    """Align all runs to ``[0, n_days]`` by forward-filling early termination."""

    max_day = max(df["day"].max() for df in dfs)
    padded = []
    for df in dfs:
        df = df.set_index("day")
        df = df.reindex(range(int(max_day) + 1))
        df = df.ffill()
        df["day"] = df.index
        padded.append(df.reset_index(drop=True))
    return pd.concat(padded, ignore_index=True)


def _percentile_band(stacked: pd.DataFrame, col: str) -> pd.DataFrame:
    grouped = stacked.groupby("day")[col]
    return pd.DataFrame(
        {
            "p05": grouped.quantile(0.05),
            "p25": grouped.quantile(0.25),
            "p50": grouped.quantile(0.50),
            "p75": grouped.quantile(0.75),
            "p95": grouped.quantile(0.95),
        }
    ).reset_index()


def _plot_fan(bands: dict[str, pd.DataFrame], out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))
    palette = {
        "Susceptible": "tab:blue",
        "Infectious": "tab:red",
        "Recovered": "tab:green",
    }
    for name, band in bands.items():
        color = palette.get(name, "tab:gray")
        ax.fill_between(band["day"], band["p05"], band["p95"], color=color, alpha=0.15)
        ax.fill_between(band["day"], band["p25"], band["p75"], color=color, alpha=0.3)
        ax.plot(band["day"], band["p50"], color=color, lw=2, label=name)
    ax.set_title("Monte Carlo fan plot (median, IQR, 90% band)")
    ax.set_xlabel("Day")
    ax.set_ylabel("Number of agents")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def _summarise(dfs: list[pd.DataFrame], n_agents: int) -> pd.DataFrame:
    rows = []
    for df in dfs:
        infectious = df["Infectious"]
        recovered_final = df["Recovered"].iloc[-1]
        attack = recovered_final + df.iloc[-1][["Exposed", "Presymptomatic",
                                                "Symptomatic", "Asymptomatic"]].sum()
        rows.append(
            {
                "seed": int(df["seed"].iloc[0]),
                "peak_infectious": int(infectious.max()),
                "peak_day": int(infectious.idxmax()),
                "total_infected": int(attack),
                "attack_rate": float(attack) / n_agents,
            }
        )
    return pd.DataFrame(rows)


def _percentile_summary(summary: pd.DataFrame) -> pd.DataFrame:
    metrics = ["peak_infectious", "peak_day", "total_infected", "attack_rate"]
    return summary[metrics].quantile([0.05, 0.5, 0.95]).T.rename(
        columns={0.05: "p05", 0.5: "median", 0.95: "p95"}
    )


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Running {args.runs} replications ...")
    dfs: list[pd.DataFrame] = []
    for i in range(args.runs):
        seed = args.base_seed + i
        df = _run_one(args, seed)
        dfs.append(df)
        print(
            f"  run {i + 1}/{args.runs} (seed={seed}): "
            f"peak={int(df['Infectious'].max())} on day {int(df['Infectious'].idxmax())}, "
            f"recovered_final={int(df['Recovered'].iloc[-1])}"
        )

    stacked = _stack_runs(dfs)
    stacked_path = args.out_dir / "monte_carlo_runs.csv"
    stacked.to_csv(stacked_path, index=False)
    print(f"\nFull time-series written to {stacked_path}")

    bands = {
        name: _percentile_band(stacked, name)
        for name in ("Susceptible", "Infectious", "Recovered")
    }
    _plot_fan(bands, args.out_dir / "monte_carlo_fan.png")
    print(f"Fan plot saved to {args.out_dir / 'monte_carlo_fan.png'}")

    summary = _summarise(dfs, args.n_agents)
    summary_path = args.out_dir / "monte_carlo_summary.csv"
    summary.to_csv(summary_path, index=False)
    print(f"\nPer-run summary written to {summary_path}\n")
    print(summary.describe().to_string())

    print("\nUncertainty bands across runs:")
    print(_percentile_summary(summary).to_string())


if __name__ == "__main__":
    main()
