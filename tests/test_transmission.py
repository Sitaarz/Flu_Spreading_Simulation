"""Unit-level checks for the transmission helpers."""

from __future__ import annotations

import math

from flu_abm.config import Params
from flu_abm.enums import DiseaseState, SettingType
from flu_abm.model import FluModel
from flu_abm.settings import (
    local_force_of_infection,
    make_setting,
    probability_of_infection,
)


def test_probability_of_infection_monotone() -> None:
    p1 = probability_of_infection(0.1, 1.0)
    p2 = probability_of_infection(0.5, 1.0)
    assert 0.0 < p1 < p2 < 1.0


def test_probability_of_infection_zero_inputs() -> None:
    assert probability_of_infection(0.0, 1.0) == 0.0
    assert probability_of_infection(1.0, 0.0) == 0.0


def test_force_of_infection_zero_when_no_infectors() -> None:
    params = Params(n_agents=10, initial_infected=0, n_days=1)
    model = FluModel(params)
    setting = model.settings[SettingType.HOUSEHOLD][0]
    assert local_force_of_infection(setting, params) == 0.0


def test_force_of_infection_positive_with_infector() -> None:
    params = Params(n_agents=20, initial_infected=0, n_days=1, n_community_zones=1)
    model = FluModel(params)
    setting = model.settings[SettingType.HOUSEHOLD][0]
    # Force an infector inside the household.
    setting.members[0].state = DiseaseState.SYMPTOMATIC
    setting.members[0].infectivity = 1.0
    assert local_force_of_infection(setting, params) > 0.0


def test_pending_exposure_prevents_within_step_cascade() -> None:
    """Newly exposed agents in a step should not infect anyone in the same step."""

    params = Params(
        n_agents=50,
        initial_infected=1,
        n_days=1,
        rng_seed=42,
        beta_household=10.0,        # huge to force exposure
        beta_school=0.0,
        beta_workplace=0.0,
        beta_community=0.0,
        vaccination_enabled=False,
        isolation_enabled=False,
        school_closure_enabled=False,
    )
    model = FluModel(params)
    initial_infectious = sum(1 for a in model.population if a.is_infectious())
    model.step()
    # After one step, the freshly exposed agents are still EXPOSED, not infectious.
    fresh_exposed = sum(
        1 for a in model.population if a.state == DiseaseState.EXPOSED
    )
    still_infectious = sum(1 for a in model.population if a.is_infectious())
    # No new infectors materialised within the same step.
    assert still_infectious <= initial_infectious
    assert fresh_exposed >= 0
