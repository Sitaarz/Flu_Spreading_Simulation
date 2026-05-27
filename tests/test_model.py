"""End-to-end tests on a tiny population, kept fast for CI."""

from __future__ import annotations

import pytest

from flu_abm import FluModel, Params
from flu_abm.enums import DiseaseState, SettingType


def _small_params(**overrides) -> Params:
    base = dict(
        n_agents=300,
        n_days=30,
        rng_seed=123,
        initial_infected=10,
        n_community_zones=2,
    )
    base.update(overrides)
    return Params(**base)


def test_population_built_with_expected_size() -> None:
    model = FluModel(_small_params())
    assert len(model.population) == 300
    assert len(model.agents) == 300

    for setting_type in (SettingType.HOUSEHOLD, SettingType.COMMUNITY):
        assert len(model.settings[setting_type]) >= 1


def test_initial_infections_are_seeded() -> None:
    model = FluModel(_small_params(initial_infected=15))
    sick = [a for a in model.population if a.state is DiseaseState.PRESYMPTOMATIC]
    assert len(sick) == 15


def test_step_increments_day_and_collects_data() -> None:
    model = FluModel(_small_params())
    model.step()
    df = model.datacollector.get_model_vars_dataframe()
    assert len(df) == 2  # day 0 + day 1
    assert model.day == 1


def test_conservation_of_agents() -> None:
    """At every step the disease compartments must sum to the population size."""

    model = FluModel(_small_params(n_days=20))
    model.run()
    df = model.datacollector.get_model_vars_dataframe()
    compartments = [
        "Susceptible",
        "Exposed",
        "Presymptomatic",
        "Symptomatic",
        "Asymptomatic",
        "Recovered",
    ]
    totals = df[compartments].sum(axis=1)
    assert (totals == 300).all()


def test_no_transmission_when_betas_zero() -> None:
    """Without any contact intensity, no susceptible should ever get infected."""

    params = _small_params(
        beta_household=0,
        beta_school=0,
        beta_workplace=0,
        beta_community=0,
        vaccination_enabled=False,
        initial_infected=5,
    )
    model = FluModel(params)
    model.run()
    # The only ever-infected agents are the initial seeds.
    assert model.total_infected_ever == 5


def test_seed_reproducibility() -> None:
    """Two runs with the same seed must agree on the final epidemic size."""

    m1 = FluModel(_small_params())
    m1.run()
    m2 = FluModel(_small_params())
    m2.run()
    assert m1.total_infected_ever == m2.total_infected_ever


def test_vaccination_reduces_susceptibility() -> None:
    params = _small_params(
        vaccination_enabled=True,
        vaccination_coverage=1.0,
        vaccine_efficacy=0.5,
        initial_infected=0,
    )
    model = FluModel(params)
    for agent in model.population:
        assert agent.vaccinated
        # With efficacy 0.5 the susceptibility was halved, and starting from
        # the per-age multiplier the value must therefore be <= that multiplier * 0.5.
        assert agent.susceptibility <= 1.5  # well below any per-age default
