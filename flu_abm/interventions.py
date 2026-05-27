"""Interventions: vaccination, voluntary isolation, school closure.

Each function is independently toggleable via flags on :class:`Params`,
which makes it easy to run counter-factual scenarios (e.g. "what if there
were no school closures?") from the experiment scripts.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from flu_abm.enums import AgeGroup, DiseaseState

if TYPE_CHECKING:  # pragma: no cover
    from flu_abm.agent import PersonAgent
    from flu_abm.config import Params
    from flu_abm.model import FluModel


# ---------------------------------------------------------------------------
# Vaccination
# ---------------------------------------------------------------------------
def apply_vaccination(model: "FluModel", params: "Params" | None = None) -> int:
    """Vaccinate a random ``vaccination_coverage`` fraction of agents.

    Vaccination is modelled as a multiplicative reduction in susceptibility
    by ``(1 - vaccine_efficacy)``. The function is meant to be called once,
    *before* the first simulation step. Returns the number of vaccinated
    agents (useful for logging).
    """

    if params is None:
        params = model.params
    if not params.vaccination_enabled or params.vaccination_coverage <= 0.0:
        return 0

    n_to_vaccinate = int(round(params.vaccination_coverage * len(model.population)))
    if n_to_vaccinate <= 0:
        return 0

    targets = model.random.sample(model.population, n_to_vaccinate)
    for agent in targets:
        if agent.vaccinated:
            continue
        agent.vaccinated = True
        agent.susceptibility *= 1.0 - params.vaccine_efficacy
    return n_to_vaccinate


# ---------------------------------------------------------------------------
# Voluntary isolation
# ---------------------------------------------------------------------------
def voluntary_isolation(agent: "PersonAgent", params: "Params" | None = None) -> None:
    """Decide whether a symptomatic agent stays home today.

    Once an agent has elected to isolate, the decision sticks until they
    recover, mirroring real-world behaviour where people don't oscillate in
    and out of isolation day-by-day.
    """

    if params is None:
        params = agent.model.params
    if not params.isolation_enabled:
        return
    if agent.state is not DiseaseState.SYMPTOMATIC:
        return
    if agent.isolating:
        return

    if agent.model.random.random() < params.p_stay_home_if_symptomatic:
        agent.isolating = True


def update_isolation(model: "FluModel", params: "Params" | None = None) -> None:
    """Apply :func:`voluntary_isolation` to every symptomatic agent."""

    if params is None:
        params = model.params
    if not params.isolation_enabled:
        return
    for agent in model.population:
        if agent.state is DiseaseState.SYMPTOMATIC and not agent.isolating:
            voluntary_isolation(agent, params)


# ---------------------------------------------------------------------------
# School closure
# ---------------------------------------------------------------------------
def check_school_closure(model: "FluModel", params: "Params" | None = None) -> None:
    """Open or close schools depending on the symptomatic-child prevalence.

    State machine, evaluated once per day:

    * If schools are open and the share of symptomatic children exceeds
      ``school_closure_threshold``, close all schools for
      ``school_closure_duration`` days.
    * If schools are closed, decrement the remaining-days counter and
      reopen when it reaches zero.
    """

    if params is None:
        params = model.params
    if not params.school_closure_enabled:
        return

    if model.schools_closed:
        model.school_closure_days_left -= 1
        if model.school_closure_days_left <= 0:
            model.schools_closed = False
            model.school_closure_days_left = 0
        return

    children = [a for a in model.population if a.age_group is AgeGroup.CHILD]
    if not children:
        return

    n_sympt = sum(1 for c in children if c.state is DiseaseState.SYMPTOMATIC)
    share = n_sympt / len(children)
    if share >= params.school_closure_threshold:
        model.schools_closed = True
        model.school_closure_days_left = params.school_closure_duration


__all__ = [
    "apply_vaccination",
    "check_school_closure",
    "update_isolation",
    "voluntary_isolation",
]
