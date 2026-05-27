"""Calibrate transmission intensities to a historical incidence curve.

The script accepts a two-column CSV (``day, new_infections``) and searches
the per-setting ``beta_*`` parameters by minimising the mean-squared error
between the simulated and the observed daily incidence curve. A small grid
search is the default because it is robust, deterministic and easy to
reason about, but ``--method scipy`` switches to a derivative-free
optimiser (``scipy.optimize.minimize`` with Nelder-Mead) when SciPy is
available.

Example
-------
    python scripts/calibrate.py --target data/flu_delphi_2017_2018.csv --method grid --n-agents 5000 --days 120
"""

from __future__ import annotations

import argparse
import itertools
import sys
from dataclasses import replace
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flu_abm import FluModel, Params  # noqa: E402


def _plot_fit(
    target_curve: np.ndarray,
    best_params: Params,
    out_path: Path,
    title: str,
) -> None:
    """Save an overlay of the observed target vs the best-fit simulation."""

    try:
        import matplotlib  # noqa: WPS433
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # noqa: WPS433
    except ImportError:  # pragma: no cover
        print("matplotlib not available — skipping fit plot.")
        return

    sim_curve = _simulate(best_params, target_len=len(target_curve))
    n = max(len(sim_curve), len(target_curve))

    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.plot(range(n), target_curve[:n], label="observed (rescaled)", color="black", lw=1.5)
    ax.plot(range(n), sim_curve[:n], label="best-fit simulation", color="tab:red", lw=1.5, alpha=0.85)
    ax.set_xlabel("day")
    ax.set_ylabel("new infections per day")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)
    print(f"Fit plot written to {out_path}")


# ---------------------------------------------------------------------------
# Loss
# ---------------------------------------------------------------------------
# Default cumulative-attack-rate anchor. The observed curve is rescaled so
# that its area equals ``CUMULATIVE_ATTACK_ANCHOR * n_agents`` — i.e. roughly
# a seasonal flu attack rate. Anchoring on cumulative area rather than the
# peak day height is more robust because real ILI curves are noisy near the
# peak and stochastic simulations vary wildly day-to-day.
CUMULATIVE_ATTACK_ANCHOR = 0.20


def _scaled_target(target_df: pd.DataFrame, n_agents: int) -> np.ndarray:
    """Rescale the observed curve to the simulated population size.

    Observed counts typically come from a much larger reference population.
    We rescale them so that the *total* number of cases across the
    observation window equals a plausible seasonal attack rate of the
    simulated population. If the user has already pre-scaled the data they
    can pass ``--no-rescale``.
    """

    obs = target_df["new_infections"].to_numpy(dtype=float)
    total = obs.sum()
    if total <= 0:
        return obs
    return obs * (n_agents * CUMULATIVE_ATTACK_ANCHOR / total)


def _simulate(params: Params, target_len: int | None = None) -> np.ndarray:
    """Run the model and return the daily new-infection curve.

    If ``target_len`` is supplied, the curve is zero-padded (or truncated)
    so it has exactly that many entries. Zero-padding is important during
    calibration because :class:`FluModel` early-stops as soon as the
    epidemic dies out — without padding, a fizzling outbreak would look
    artificially close to a still-rising observed curve.
    """

    model = FluModel(params)
    model.run(params.n_days)
    df = model.datacollector.get_model_vars_dataframe().reset_index(drop=True)
    sim = df["NewInfections"].to_numpy(dtype=float)
    if target_len is not None:
        if len(sim) < target_len:
            sim = np.concatenate([sim, np.zeros(target_len - len(sim))])
        elif len(sim) > target_len:
            sim = sim[:target_len]
    return sim


def _loss(sim_curve: np.ndarray, obs_curve: np.ndarray) -> float:
    """MSE over the full target window, zero-padding the shorter curve."""

    n = max(len(sim_curve), len(obs_curve))
    if n == 0:
        return float("inf")
    sim_p = np.zeros(n)
    sim_p[: len(sim_curve)] = sim_curve
    obs_p = np.zeros(n)
    obs_p[: len(obs_curve)] = obs_curve
    diff = sim_p - obs_p
    return float(np.mean(diff ** 2))


# ---------------------------------------------------------------------------
# Search strategies
# ---------------------------------------------------------------------------
def grid_search(
    base_params: Params,
    target_curve: np.ndarray,
    grid: dict[str, Iterable[float]],
    verbose: bool = True,
) -> tuple[Params, float, pd.DataFrame]:
    """Brute-force grid search over the cartesian product of ``grid``."""

    keys = list(grid)
    values = [list(grid[k]) for k in keys]
    history = []
    best_loss = float("inf")
    best_params = base_params

    for combo in itertools.product(*values):
        overrides = dict(zip(keys, combo))
        params = replace(base_params, **overrides)
        sim = _simulate(params, target_len=len(target_curve))
        loss = _loss(sim, target_curve)
        history.append({**overrides, "loss": loss})
        if verbose:
            cell = ", ".join(f"{k}={v:.3f}" for k, v in overrides.items())
            print(f"  {cell} -> loss = {loss:,.2f}")
        if loss < best_loss:
            best_loss = loss
            best_params = params

    return best_params, best_loss, pd.DataFrame(history)


def scipy_search(
    base_params: Params,
    target_curve: np.ndarray,
    keys: list[str],
    x0: list[float],
    bounds: list[tuple[float, float]],
    verbose: bool = True,
) -> tuple[Params, float, pd.DataFrame]:
    """Derivative-free optimisation via SciPy's Nelder-Mead."""

    try:
        from scipy.optimize import minimize  # type: ignore
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(
            "scipy is required for --method scipy. Install via `pip install scipy`."
        ) from exc

    history: list[dict] = []

    def objective(x: np.ndarray) -> float:
        for v, (lo, hi) in zip(x, bounds):
            if v < lo or v > hi:
                return 1e12  # soft bound penalty
        overrides = {k: float(v) for k, v in zip(keys, x)}
        params = replace(base_params, **overrides)
        sim = _simulate(params, target_len=len(target_curve))
        loss = _loss(sim, target_curve)
        history.append({**overrides, "loss": loss})
        if verbose:
            cell = ", ".join(f"{k}={v:.4f}" for k, v in overrides.items())
            print(f"  {cell} -> loss = {loss:,.2f}")
        return loss

    result = minimize(objective, x0=np.array(x0), method="Nelder-Mead",
                      options={"xatol": 1e-3, "fatol": 1e-1, "maxiter": 60})
    best = {k: float(v) for k, v in zip(keys, result.x)}
    best_params = replace(base_params, **best)
    return best_params, float(result.fun), pd.DataFrame(history)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Calibrate FluModel betas.")
    parser.add_argument(
        "--target",
        type=Path,
        required=True,
        help="CSV with columns `day,new_infections`.",
    )
    parser.add_argument("--n-agents", type=int, default=5_000)
    parser.add_argument("--days", type=int, default=120)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--method", choices=["grid", "scipy"], default="grid")
    parser.add_argument(
        "--no-rescale",
        action="store_true",
        help="Skip rescaling the target curve to the simulated population.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results"),
        help="Where to write search log + best parameters.",
    )
    return parser.parse_args()


def _load_target(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    if not {"day", "new_infections"}.issubset(df.columns):
        raise SystemExit(
            f"Target CSV must have columns 'day,new_infections' — got {list(df.columns)}"
        )
    return df.sort_values("day").reset_index(drop=True)


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    target_df = _load_target(args.target)
    base_params = Params(
        n_agents=args.n_agents,
        n_days=max(args.days, int(target_df["day"].max()) + 1),
        rng_seed=args.seed,
    )
    target_curve = (
        target_df["new_infections"].to_numpy(dtype=float)
        if args.no_rescale
        else _scaled_target(target_df, args.n_agents)
    )

    print(f"Loaded target curve of length {len(target_curve)} days.")
    print(f"Search method: {args.method}\n")

    if args.method == "grid":
        grid = {
            "beta_household": [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45],
            "beta_school":    [0.20, 0.30, 0.40, 0.50, 0.60, 0.70],
            "beta_workplace": [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40],
            "beta_community": [0.02, 0.04, 0.06, 0.08, 0.10, 0.12],
        }
        best_params, best_loss, hist = grid_search(base_params, target_curve, grid)
    else:
        keys = ["beta_household", "beta_school", "beta_workplace", "beta_community"]
        bounds = [(0.0001, 0.6), (0.05, 0.9), (0.02, 0.6), (0.005, 0.15)]
        # Clip the starting point to lie strictly inside the bounds so the
        # soft-bound penalty in ``scipy_search`` never fires at iteration 0.
        x0 = [
            float(np.clip(base_params.beta_household, *bounds[0])),
            float(np.clip(base_params.beta_school,    *bounds[1])),
            float(np.clip(base_params.beta_workplace, *bounds[2])),
            float(np.clip(base_params.beta_community, *bounds[3])),
        ]
        best_params, best_loss, hist = scipy_search(
            base_params, target_curve, keys, x0, bounds
        )

    hist_path = args.out_dir / "calibration_history.csv"
    hist.to_csv(hist_path, index=False)

    print("\n=== Best fit ===")
    print(f"  loss = {best_loss:,.4f}")
    print("  beta_household :", best_params.beta_household)
    print("  beta_school    :", best_params.beta_school)
    print("  beta_workplace :", best_params.beta_workplace)
    print("  beta_community :", best_params.beta_community)
    print(f"\nFull search history written to {hist_path}")

    best_path = args.out_dir / "calibration_best_params.csv"
    pd.Series(best_params.to_dict()).to_csv(best_path, header=False)
    print(f"Best parameter set written to {best_path}")

    _plot_fit(
        target_curve,
        best_params,
        args.out_dir / "calibration_fit.png",
        title=(
            f"Calibration fit ({args.method})  |  "
            f"loss={best_loss:,.2f}  |  target={args.target.name}"
        ),
    )


if __name__ == "__main__":
    main()
