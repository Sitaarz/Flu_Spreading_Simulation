"""Agent definition for the flu ABM.

Each :class:`PersonAgent` carries the demographic attributes needed to assign
it to settings (household, school/workplace, community zone), the immunity
state and the disease state machine. Exposures themselves are *not* computed
inside the agent (they live in :mod:`flu_abm.transmission`) because they
require information from every other agent sharing a setting; the agent is
responsible only for its own disease progression and movement pattern.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from mesa import Agent

from flu_abm.enums import AgeGroup, DiseaseState, INFECTIOUS_STATES, SettingType

if TYPE_CHECKING:  # pragma: no cover - import only for static type checking
    from flu_abm.model import FluModel


class PersonAgent(Agent):
    """A single person in the synthetic population.

    Parameters
    ----------
    model:
        The owning :class:`FluModel`. Mesa 3.x assigns a unique ``unique_id``
        automatically, so it is intentionally *not* passed explicitly.
    age_group:
        Demographic bucket controlling default mixing patterns and the
        per-age susceptibility / infectivity multipliers.
    susceptibility, infectivity:
        Per-agent multipliers folded into the local force of infection.
    """

    def __init__(
        self,
        model: "FluModel",
        age_group: AgeGroup,
        susceptibility: float = 1.0,
        infectivity: float = 1.0,
    ) -> None:
        super().__init__(model)

        self.age_group: AgeGroup = age_group
        self.susceptibility: float = float(susceptibility)
        self.infectivity: float = float(infectivity)

        self.household_id: int | None = None
        self.school_id: int | None = None
        self.workplace_id: int | None = None
        self.community_id: int | None = None

        self.vaccinated: bool = False
        self.isolating: bool = False

        self.state: DiseaseState = DiseaseState.SUSCEPTIBLE
        self.time_in_state: float = 0.0
        # If True, this exposure happens "next step" instead of "now" to
        # avoid same-day cascade infections (see transmission.compute_exposures).
        self.pending_exposure: bool = False
        self._will_be_asymptomatic: bool = False
        self.day_infected: int | None = None

    # ------------------------------------------------------------------
    # Queries
    # ------------------------------------------------------------------
    def is_infectious(self) -> bool:
        """Whether the agent currently contributes to others' exposure."""

        return self.state in INFECTIOUS_STATES

    def current_location(self) -> SettingType:
        """Where the agent spends the *daytime* phase of the current day.

        Isolation, school closure (handled in :mod:`flu_abm.interventions`)
        and lack of a workplace/school assignment all funnel agents home.
        """

        if self.isolating:
            return SettingType.HOUSEHOLD

        model = self.model
        if self.age_group is AgeGroup.CHILD:
            if (
                self.school_id is not None
                and not getattr(model, "schools_closed", False)
            ):
                return SettingType.SCHOOL
            return SettingType.HOUSEHOLD

        if self.age_group is AgeGroup.ADULT and self.workplace_id is not None:
            return SettingType.WORKPLACE

        # Seniors and unemployed adults default to community-level mixing.
        return SettingType.COMMUNITY

    def effective_infectivity(self) -> float:
        """Infectivity actually exerted given current state and isolation.

        Asymptomatic infectors transmit less than symptomatic ones, and an
        isolating symptomatic agent reduces contacts further still.
        """

        if not self.is_infectious():
            return 0.0

        base = self.infectivity
        params = self.model.params
        if self.state is DiseaseState.ASYMPTOMATIC:
            base *= params.asymptomatic_relative_infectivity
        if self.isolating:
            base *= params.isolation_infectivity_factor
        return base

    # ------------------------------------------------------------------
    # Disease progression
    # ------------------------------------------------------------------
    def expose(self) -> None:
        """Mark the agent as freshly EXPOSED (called by the transmission module)."""

        if self.state is not DiseaseState.SUSCEPTIBLE:
            return
        self.state = DiseaseState.EXPOSED
        self.time_in_state = 0.0
        self.day_infected = self.model.day
        self._will_be_asymptomatic = (
            self.model.random.random() < self.model.params.p_asymptomatic
        )
        self.model.new_infections_today += 1

    def advance_disease(self) -> None:
        """Drive the SEIR state machine forward by one day."""

        # Realise any deferred exposure recorded by the transmission step.
        if self.pending_exposure:
            self.pending_exposure = False
            self.expose()
            return

        params = self.model.params
        self.time_in_state += 1.0

        if self.state is DiseaseState.EXPOSED:
            if self.time_in_state >= params.latent_period:
                self.state = DiseaseState.PRESYMPTOMATIC
                self.time_in_state = 0.0
        elif self.state is DiseaseState.PRESYMPTOMATIC:
            if self.time_in_state >= params.presymp_period:
                if self._will_be_asymptomatic:
                    self.state = DiseaseState.ASYMPTOMATIC
                else:
                    self.state = DiseaseState.SYMPTOMATIC
                self.time_in_state = 0.0
        elif self.state in (DiseaseState.SYMPTOMATIC, DiseaseState.ASYMPTOMATIC):
            if self.time_in_state >= params.infectious_period:
                self.state = DiseaseState.RECOVERED
                self.time_in_state = 0.0
                self.isolating = False

    # ------------------------------------------------------------------
    # Mesa hook
    # ------------------------------------------------------------------
    def step(self) -> None:
        """Per-tick callback used when :class:`FluModel` shuffles agents.

        Exposure calculations are performed by the model in dedicated phases;
        here we only advance the internal clock.
        """

        self.advance_disease()
