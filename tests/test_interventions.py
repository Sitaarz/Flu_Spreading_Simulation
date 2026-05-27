from __future__ import annotations

from flu_abm.config import Params
from flu_abm.enums import AgeGroup, DiseaseState
from flu_abm.interventions import (
    apply_vaccination,
    check_school_closure,
    update_isolation,
)
from flu_abm.model import FluModel


def _params(**kw) -> Params:
    base = dict(n_agents=200, n_days=1, rng_seed=1, initial_infected=0,
                n_community_zones=2)
    base.update(kw)
    return Params(**base)


def test_apply_vaccination_coverage_and_efficacy() -> None:
    params = _params(vaccination_coverage=0.5, vaccine_efficacy=0.4)
    model = FluModel(params)
    n_vacc = sum(1 for a in model.population if a.vaccinated)
    assert 0.4 * len(model.population) <= n_vacc <= 0.6 * len(model.population)


def test_vaccination_disabled() -> None:
    params = _params(vaccination_enabled=False)
    model = FluModel(params)
    assert not any(a.vaccinated for a in model.population)


def test_isolation_only_for_symptomatic() -> None:
    params = _params(p_stay_home_if_symptomatic=1.0)
    model = FluModel(params)
    # Pick first agent and make them SYMPTOMATIC, second EXPOSED.
    sym = model.population[0]
    exp = model.population[1]
    sym.state = DiseaseState.SYMPTOMATIC
    exp.state = DiseaseState.EXPOSED

    update_isolation(model, params)
    assert sym.isolating
    assert not exp.isolating


def test_school_closure_triggers_above_threshold() -> None:
    params = _params(
        school_closure_threshold=0.05,
        school_closure_duration=5,
    )
    model = FluModel(params)

    children = [a for a in model.population if a.age_group is AgeGroup.CHILD]
    if not children:
        return  # extremely small populations may have no children

    # Force 10% of children to be SYMPTOMATIC.
    n_to_sym = max(1, len(children) // 10)
    for child in children[:n_to_sym]:
        child.state = DiseaseState.SYMPTOMATIC

    check_school_closure(model, params)
    assert model.schools_closed
    assert model.school_closure_days_left == 5

    # After enough days the closure should lift.
    for _ in range(5):
        check_school_closure(model, params)
    assert not model.schools_closed
