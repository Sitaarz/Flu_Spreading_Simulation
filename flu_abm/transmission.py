"""Local transmission engine.

The infection probability for every susceptible agent ``i`` present in a
setting ``s`` is computed as

    lambda(i, s) = beta_s * (1 / max(N_s - 1, 1)) * sum_{j != i} effective_infectivity(j)
    p_infect(i)  = 1 - exp(- lambda(i, s) * susceptibility_i)

Successful exposures are *deferred* by setting ``agent.pending_exposure = True``;
the actual ``S -> E`` transition is applied later in
:meth:`PersonAgent.advance_disease`. This prevents same-tick cascades where
agent A infects B, who in turn infects C within the same day.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from flu_abm.enums import DiseaseState, SettingType
from flu_abm.settings import (
    local_force_of_infection,
    probability_of_infection,
    setting_members_present_today,
)

if TYPE_CHECKING:  # pragma: no cover
    from flu_abm.config import Params
    from flu_abm.model import FluModel


def _compute_for_setting(model: "FluModel", setting, params: "Params") -> int:  # noqa: ANN001
    """Run one round of exposures inside a single setting.

    Returns the number of *newly* exposed agents (for diagnostics).
    """

    present = setting_members_present_today(setting, setting.setting_type)
    if len(present) <= 1:
        return 0

    # Compute lambda once; it depends only on the present infectors.
    total_infectivity = 0.0
    susceptibles = []
    for agent in present:
        if agent.is_infectious():
            total_infectivity += agent.effective_infectivity()
        elif agent.state is DiseaseState.SUSCEPTIBLE and not agent.pending_exposure:
            susceptibles.append(agent)

    if total_infectivity == 0.0 or not susceptibles:
        return 0

    denom = max(len(present) - 1, 1)
    lambda_local = setting.beta * total_infectivity / denom

    rng = model.random
    n_new = 0
    for agent in susceptibles:
        p = probability_of_infection(lambda_local, agent.susceptibility)
        if p > 0.0 and rng.random() < p:
            agent.pending_exposure = True
            n_new += 1
    return n_new


def compute_exposures(
    model: "FluModel",
    setting_type: SettingType,
    params: "Params" | None = None,
) -> int:
    """Process all settings of ``setting_type`` and return new-exposures count."""

    if params is None:
        params = model.params

    settings = model.settings.get(setting_type, [])
    total_new = 0
    for setting in settings:
        total_new += _compute_for_setting(model, setting, params)
    return total_new


__all__ = [
    "compute_exposures",
    "local_force_of_infection",
    "probability_of_infection",
]
