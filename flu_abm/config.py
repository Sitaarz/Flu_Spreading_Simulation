"""Centralised parameter container.

All numerical knobs of the simulation live here so that calibration scripts
and sensitivity analyses can sweep them without touching the model code.
The defaults are reasonable starting values for seasonal influenza in a
medium-sized synthetic population (~10 000 agents). They are *not* meant
to be taken as definitive epidemiological estimates; use ``scripts/calibrate.py``
to fit them against historical incidence curves.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any


@dataclass
class Params:
    """Configuration for a single :class:`flu_abm.model.FluModel` run."""

    # ------------------------------------------------------------------
    # Population
    # ------------------------------------------------------------------
    n_agents: int = 10_000
    avg_household_size: float = 2.7
    max_household_size: int = 7
    school_size: int = 300       # avg pupils per school
    workplace_size: int = 25     # avg coworkers per workplace
    n_community_zones: int = 20  # neighbourhood-level mixing pools

    # Age structure (must sum to ~1)
    p_child: float = 0.20
    p_adult: float = 0.60
    p_senior: float = 0.20

    # ------------------------------------------------------------------
    # Disease natural history (durations in days)
    # ------------------------------------------------------------------
    latent_period: float = 1.5         # E -> infectious
    presymp_period: float = 1.0        # PRESYMPTOMATIC -> SYMPTOMATIC
    infectious_period: float = 4.0     # symptomatic / asymptomatic -> R
    p_asymptomatic: float = 0.33       # share of infections that stay asymptomatic
    asymptomatic_relative_infectivity: float = 0.5

    # ------------------------------------------------------------------
    # Transmission intensities (per-day).
    #
    # Within a setting, the per-susceptible exposure rate is
    #     lambda = beta * sum(effective_infectivity) / max(N - 1, 1)
    # so ``beta`` corresponds to the *upper bound* of the per-day per-
    # susceptible infection probability when every other member is fully
    # infectious. Households mix densely; community is diffuse but very
    # large. School beta is the most important driver for flu epidemics
    # (children are super-spreaders for influenza).
    # ------------------------------------------------------------------
    beta_household: float = 0.30
    beta_school: float = 0.60
    beta_workplace: float = 0.30
    beta_community: float = 0.05

    # Per-age-group susceptibility multipliers (children get sick more often).
    susceptibility_by_age: dict[str, float] = field(
        default_factory=lambda: {"CHILD": 1.3, "ADULT": 1.0, "SENIOR": 0.9}
    )
    # Per-age-group infectivity multipliers.
    infectivity_by_age: dict[str, float] = field(
        default_factory=lambda: {"CHILD": 1.2, "ADULT": 1.0, "SENIOR": 1.0}
    )

    # ------------------------------------------------------------------
    # Interventions
    # ------------------------------------------------------------------
    vaccination_enabled: bool = True
    vaccine_efficacy: float = 0.55         # multiplicative reduction in susceptibility
    vaccination_coverage: float = 0.30     # share of population vaccinated pre-season

    isolation_enabled: bool = True
    p_stay_home_if_symptomatic: float = 0.6
    isolation_infectivity_factor: float = 0.25  # residual infectivity at home

    school_closure_enabled: bool = True
    school_closure_threshold: float = 0.01     # fraction of *children* symptomatic
    school_closure_duration: int = 14          # days schools stay shut once triggered

    # ------------------------------------------------------------------
    # Initial conditions / simulation control
    # ------------------------------------------------------------------
    initial_infected: int = 10
    n_days: int = 180
    rng_seed: int | None = 42

    # ------------------------------------------------------------------
    # Utilities
    # ------------------------------------------------------------------
    def to_dict(self) -> dict[str, Any]:
        """Return a plain-dict representation suitable for logging/JSON."""

        return asdict(self)

    def validate(self) -> None:
        """Cheap sanity checks; raises ``ValueError`` on bad inputs."""

        if self.n_agents <= 0:
            raise ValueError("n_agents must be positive")
        if not 0 <= self.p_asymptomatic <= 1:
            raise ValueError("p_asymptomatic must be in [0, 1]")
        if not 0 <= self.vaccine_efficacy <= 1:
            raise ValueError("vaccine_efficacy must be in [0, 1]")
        if not 0 <= self.vaccination_coverage <= 1:
            raise ValueError("vaccination_coverage must be in [0, 1]")
        if not 0 <= self.p_stay_home_if_symptomatic <= 1:
            raise ValueError("p_stay_home_if_symptomatic must be in [0, 1]")
        age_sum = self.p_child + self.p_adult + self.p_senior
        if abs(age_sum - 1.0) > 1e-6:
            raise ValueError(
                f"Age fractions must sum to 1, got {age_sum:.4f}"
            )
        for beta_name in (
            "beta_household",
            "beta_school",
            "beta_workplace",
            "beta_community",
        ):
            if getattr(self, beta_name) < 0:
                raise ValueError(f"{beta_name} must be non-negative")
