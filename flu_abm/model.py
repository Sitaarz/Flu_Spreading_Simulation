"""The :class:`FluModel` orchestrator.

A single simulation step represents one calendar day, decomposed into four
phases that loosely follow how people actually move:

1. **Night** — everyone is at home. Household exposure.
2. **Day** — children go to school (unless schools are closed), adults
   go to workplaces (unless isolating). School + workplace exposure.
3. **Community** — after-work and weekend mixing in neighbourhood zones.
4. **Disease progression + interventions** — agents step forward in the
   SEIR machine, voluntary isolation decisions are made, and the school
   closure trigger is evaluated.

Data is collected at the end of each day via :class:`mesa.DataCollector`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from mesa import DataCollector, Model

from flu_abm.config import Params
from flu_abm.enums import DiseaseState, SettingType
from flu_abm.interventions import (
    apply_vaccination,
    check_school_closure,
    update_isolation,
)
from flu_abm.population import build_population
from flu_abm.transmission import compute_exposures

if TYPE_CHECKING:  # pragma: no cover
    from flu_abm.agent import PersonAgent
    from flu_abm.settings import Setting


# ---------------------------------------------------------------------------
# DataCollector reporters
# ---------------------------------------------------------------------------
def _count_state(state: DiseaseState):
    def _inner(model: "FluModel") -> int:
        return sum(1 for a in model.population if a.state is state)

    _inner.__name__ = f"count_{state.name}"
    return _inner


def _count_infectious(model: "FluModel") -> int:
    return sum(1 for a in model.population if a.is_infectious())


def _count_isolating(model: "FluModel") -> int:
    return sum(1 for a in model.population if a.isolating)


def _new_infections(model: "FluModel") -> int:
    return model.new_infections_today


def _schools_closed_flag(model: "FluModel") -> int:
    return int(model.schools_closed)


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
class FluModel(Model):
    """SEIR-with-presymptomatic influenza ABM."""

    def __init__(self, params: Params | None = None) -> None:
        if params is None:
            params = Params()
        params.validate()
        self.params = params

        # Mesa 3.x: ``rng`` accepts an int seed and constructs a numpy
        # Generator; ``self.random`` (Python's random.Random) is seeded
        # consistently. We use ``rng`` rather than the deprecated ``seed``.
        super().__init__(rng=params.rng_seed)

        # Population is a plain list so we can index it deterministically for
        # reporters / interventions; ``self.agents`` (the Mesa AgentSet) is
        # used for activation only.
        self.population: list[PersonAgent] = []

        # Per-day counters and intervention state.
        self.day: int = 0
        self.new_infections_today: int = 0
        self.schools_closed: bool = False
        self.school_closure_days_left: int = 0

        # Build agents + setting containers.
        self.settings: dict[SettingType, list[Setting]] = build_population(self)

        # Apply pre-season vaccination.
        self.n_vaccinated = apply_vaccination(self, params)

        # Wire up data collection.
        self.datacollector = DataCollector(
            model_reporters={
                "day": "day",
                "Susceptible": _count_state(DiseaseState.SUSCEPTIBLE),
                "Exposed": _count_state(DiseaseState.EXPOSED),
                "Presymptomatic": _count_state(DiseaseState.PRESYMPTOMATIC),
                "Symptomatic": _count_state(DiseaseState.SYMPTOMATIC),
                "Asymptomatic": _count_state(DiseaseState.ASYMPTOMATIC),
                "Recovered": _count_state(DiseaseState.RECOVERED),
                "Infectious": _count_infectious,
                "Isolating": _count_isolating,
                "NewInfections": _new_infections,
                "SchoolsClosed": _schools_closed_flag,
            }
        )
        # Collect the day-0 snapshot.
        self.datacollector.collect(self)

    # ------------------------------------------------------------------
    # Convenience properties
    # ------------------------------------------------------------------
    @property
    def total_infected_ever(self) -> int:
        """Cumulative attack count (everyone past SUSCEPTIBLE)."""

        return sum(1 for a in self.population if a.state is not DiseaseState.SUSCEPTIBLE)

    @property
    def epidemic_active(self) -> bool:
        """True while at least one agent can still propagate the virus."""

        return any(
            a.state in (DiseaseState.EXPOSED,) or a.is_infectious()
            for a in self.population
        )

    # ------------------------------------------------------------------
    # Main step
    # ------------------------------------------------------------------
    def step(self) -> None:
        """Advance the simulation by one day."""

        self.day += 1
        self.new_infections_today = 0

        # --- Phase 1: Night -- household exposure ----------------------
        compute_exposures(self, SettingType.HOUSEHOLD, self.params)

        # --- Phase 2: Day -- school + workplace exposure ---------------
        # School closure flag is evaluated AT THE END of the previous day,
        # so it's already up to date for today's daytime phase.
        if not self.schools_closed:
            compute_exposures(self, SettingType.SCHOOL, self.params)
        compute_exposures(self, SettingType.WORKPLACE, self.params)

        # --- Phase 3: Community exposure -------------------------------
        compute_exposures(self, SettingType.COMMUNITY, self.params)

        # --- Phase 4: Disease progression + interventions --------------
        # advance_disease() also realises any pending_exposure flags set
        # by the transmission phases above.
        self.agents.shuffle_do("advance_disease")

        update_isolation(self, self.params)
        check_school_closure(self, self.params)

        # --- Data collection -------------------------------------------
        self.datacollector.collect(self)

        # Early stopping: nothing left to spread.
        if not self.epidemic_active:
            self.running = False

    # ------------------------------------------------------------------
    # Convenience runners
    # ------------------------------------------------------------------
    def run(self, n_days: int | None = None) -> None:
        """Run the model for ``n_days`` (or ``params.n_days``) steps."""

        if n_days is None:
            n_days = self.params.n_days
        for _ in range(n_days):
            self.step()
            if not self.running:
                break
