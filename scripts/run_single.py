"""Run a single FluModel simulation and produce diagnostic plots.

Example
-------
    python scripts/run_single.py --days 180 --seed 42
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # non-interactive backend, suitable for CI / WSL
import matplotlib.pyplot as plt
import pandas as pd

# Allow ``python scripts/run_single.py`` from the project root.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flu_abm import FluModel, Params  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run one FluModel simulation.")
    parser.add_argument("--n-agents", type=int, default=10_000)
    parser.add_argument("--days", type=int, default=180)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--initial-infected", type=int, default=10)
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
        help="Directory for plots and CSV.",
    )
    return parser.parse_args()


def build_params(args: argparse.Namespace) -> Params:
    return Params(
        n_agents=args.n_agents,
        n_days=args.days,
        rng_seed=args.seed,
        initial_infected=args.initial_infected,
        vaccination_enabled=not args.no_vaccination,
        isolation_enabled=not args.no_isolation,
        school_closure_enabled=not args.no_school_closure,
    )


def plot_epidemic_curve(df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))
    df_plot = df.set_index("day")
    cols = ["Susceptible", "Exposed", "Infectious", "Recovered"]
    df_plot[cols].plot(ax=ax, lw=2)
    ax.set_title("Flu ABM — Epidemic Curve (S/E/I/R)")
    ax.set_xlabel("Day")
    ax.set_ylabel("Number of agents")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def plot_incidence(df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 4))
    df.set_index("day")["NewInfections"].plot.area(ax=ax, alpha=0.6, color="tab:red")
    ax.set_title("Daily incidence")
    ax.set_xlabel("Day")
    ax.set_ylabel("New infections")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def plot_school_closure(df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 3))
    ax.fill_between(df["day"], 0, df["SchoolsClosed"], step="post", color="tab:gray", alpha=0.6)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Open", "Closed"])
    ax.set_xlabel("Day")
    ax.set_title("Schools closure status")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    params = build_params(args)
    print("Parameters:")
    for k, v in params.to_dict().items():
        print(f"  {k}: {v}")

    print("\nBuilding model ...")
    model = FluModel(params)
    print(
        f"  population = {len(model.population)}, "
        f"settings: "
        f"{len(model.settings[list(model.settings.keys())[0]])} households, "
        f"{sum(len(s) for s in model.settings.values())} settings total"
    )
    print(f"  vaccinated = {model.n_vaccinated}")

    print(f"\nSimulating {params.n_days} days ...")
    model.run(params.n_days)

    df = model.datacollector.get_model_vars_dataframe().reset_index(drop=True)
    csv_path = args.out_dir / f"single_run_seed{args.seed}.csv"
    df.to_csv(csv_path, index=False)
    print(f"  -> CSV written to {csv_path}")

    plot_epidemic_curve(df, args.out_dir / f"epidemic_curve_seed{args.seed}.png")
    plot_incidence(df, args.out_dir / f"incidence_seed{args.seed}.png")
    plot_school_closure(df, args.out_dir / f"schools_seed{args.seed}.png")
    print(f"  -> Plots written to {args.out_dir}")

    total_ever = model.total_infected_ever
    attack_rate = total_ever / params.n_agents
    peak_day = int(df["Infectious"].idxmax())
    peak_value = int(df["Infectious"].max())
    print("\nSummary:")
    print(f"  total infected (ever) : {total_ever} ({attack_rate:.1%})")
    print(f"  peak infectious       : {peak_value} (day {peak_day})")
    print(f"  epidemic length       : {len(df) - 1} days simulated")


if __name__ == "__main__":
    main()
