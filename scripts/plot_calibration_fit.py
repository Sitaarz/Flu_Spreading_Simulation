"""Re-plot a calibration fit from a saved best-parameters CSV.

Useful when you want to inspect a previous calibration's quality without
re-running the full search. The companion script ``scripts/calibrate.py``
also writes this plot automatically at the end of every search.

Example
-------
    python scripts/plot_calibration_fit.py \
        --target data/flu_delphi_2017_2018.csv \
        --best-params results/calibration_delphi_2017_2018_grid/calibration_best_params.csv \
        --out results/calibration_delphi_2017_2018_grid/calibration_fit.png
"""

from __future__ import annotations

import argparse
import ast
import sys
from dataclasses import fields
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flu_abm import FluModel, Params  # noqa: E402

# Reuse the calibrator's rescaling and simulation logic so the recomputed MSE
# is comparable to whatever value ``scripts/calibrate.py`` reported originally.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from calibrate import _scaled_target, _simulate, _loss  # noqa: E402


_BOOL_FIELDS = {
    "vaccination_enabled",
    "isolation_enabled",
    "school_closure_enabled",
}


def _coerce(field_name: str, raw: str) -> object:
    """Parse a raw CSV value into the right Python type for ``Params``."""

    raw = raw.strip()
    if field_name in _BOOL_FIELDS:
        return raw.lower() == "true"
    if raw.startswith("{") or raw.startswith("["):
        return ast.literal_eval(raw)
    if raw.lower() in {"none", "nan", ""}:
        return None
    try:
        if "." in raw or "e" in raw.lower():
            return float(raw)
        return int(raw)
    except ValueError:
        return raw


def load_params(path: Path) -> Params:
    """Reconstruct a :class:`Params` instance from the calibrator's CSV output."""

    raw = pd.read_csv(path, header=None, names=["key", "value"], keep_default_na=False)
    allowed = {f.name for f in fields(Params)}
    kwargs = {}
    for _, row in raw.iterrows():
        key = str(row["key"]).strip()
        if key not in allowed:
            continue
        kwargs[key] = _coerce(key, str(row["value"]))
    return Params(**kwargs)


def load_target(path: Path, n_agents: int, rescale: bool) -> np.ndarray:
    df = pd.read_csv(path)
    if "new_infections" not in df.columns:
        raise SystemExit(f"Target CSV must have a 'new_infections' column; got {list(df.columns)}")
    if not rescale:
        return df["new_infections"].to_numpy(dtype=float)
    return _scaled_target(df, n_agents)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--target", type=Path, required=True)
    p.add_argument("--best-params", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--no-rescale", action="store_true",
                   help="Do not rescale the target curve (matches calibrate.py default).")
    p.add_argument("--title", default=None)
    return p.parse_args()


def main() -> None:
    args = parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    params = load_params(args.best_params)
    target_curve = load_target(args.target, params.n_agents, rescale=not args.no_rescale)

    print(f"Simulating with calibrated parameters (n_agents={params.n_agents}, n_days={params.n_days}, seed={params.rng_seed})...")
    sim_curve = _simulate(params, target_len=len(target_curve))
    n = max(len(sim_curve), len(target_curve))
    mse = _loss(sim_curve, target_curve)
    print(f"Recomputed MSE on the rescaled curve (zero-padded to {n} days): {mse:,.2f}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(11, 4.8))
    ax.plot(range(n), target_curve[:n], label="observed (rescaled)", color="black", lw=1.6)
    ax.plot(range(n), sim_curve[:n], label="best-fit simulation", color="tab:red", lw=1.6, alpha=0.85)
    ax.set_xlabel("day")
    ax.set_ylabel("new infections per day")
    ax.set_title(args.title or f"Calibration fit  |  MSE={mse:,.2f}  |  target={args.target.name}")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    plt.close(fig)
    print(f"Fit plot written to {args.out}")


if __name__ == "__main__":
    main()
