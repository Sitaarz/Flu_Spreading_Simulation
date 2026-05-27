"""Synthetic population generator.

The functions here turn raw parameter values into a realistically structured
population: agents grouped into households (with mixed ages), children into
schools, working-age adults into workplaces, and everyone into a community
zone. The point is to give the transmission engine a meaningful contact
network instead of an unstructured "soup" of random pairs.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from flu_abm.agent import PersonAgent
from flu_abm.enums import AgeGroup, DiseaseState, SettingType
from flu_abm.settings import (
    Community,
    Household,
    School,
    Setting,
    Workplace,
    make_setting,
)

if TYPE_CHECKING:  # pragma: no cover
    from flu_abm.config import Params
    from flu_abm.model import FluModel


# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
def _sample_age_group(model: "FluModel") -> AgeGroup:
    """Draw an age group from the configured marginal distribution."""

    params = model.params
    r = model.random.random()
    if r < params.p_child:
        return AgeGroup.CHILD
    if r < params.p_child + params.p_adult:
        return AgeGroup.ADULT
    return AgeGroup.SENIOR


def _sample_household_size(model: "FluModel") -> int:
    """Truncated Poisson around ``avg_household_size`` (>=1, <= max)."""

    params = model.params
    # Simple discrete sampling: round a gauss-like draw.
    size = max(1, int(round(model.random.expovariate(1 / params.avg_household_size))))
    return min(size, params.max_household_size)


def _per_agent_multipliers(
    age_group: AgeGroup, params: "Params"
) -> tuple[float, float]:
    """Look up per-age susceptibility / infectivity multipliers."""

    name = age_group.name
    sus = params.susceptibility_by_age.get(name, 1.0)
    inf = params.infectivity_by_age.get(name, 1.0)
    return sus, inf


# ----------------------------------------------------------------------
# Population construction
# ----------------------------------------------------------------------
def assign_households(model: "FluModel") -> list[Household]:
    """Create households with a child/adult/senior mix and a sane size dist.

    The algorithm draws household *sizes* until enough agents are placed,
    then fills each household by sampling age groups so that every
    household has at least one adult or senior (i.e. no "all children"
    households).
    """

    params = model.params
    households: list[Household] = []
    next_setting_id = 0
    agents_left = params.n_agents

    while agents_left > 0:
        size = min(_sample_household_size(model), agents_left)
        household = make_setting(next_setting_id, SettingType.HOUSEHOLD, params)
        assert isinstance(household, Household)
        next_setting_id += 1

        # Make sure each household has at least one non-child if possible
        seed_adult_or_senior = size >= 2

        for slot in range(size):
            if slot == 0 and seed_adult_or_senior:
                # First member: adult or senior, weighted by their marginals.
                adult_weight = params.p_adult / (params.p_adult + params.p_senior)
                age_group = (
                    AgeGroup.ADULT
                    if model.random.random() < adult_weight
                    else AgeGroup.SENIOR
                )
            else:
                age_group = _sample_age_group(model)

            sus, inf = _per_agent_multipliers(age_group, params)
            agent = PersonAgent(
                model,
                age_group=age_group,
                susceptibility=sus,
                infectivity=inf,
            )
            agent.household_id = household.setting_id
            household.add(agent)
            model.population.append(agent)

        households.append(household)
        agents_left -= size

    return households


def assign_schools(model: "FluModel", children: list[PersonAgent]) -> list[School]:
    """Place children into schools of average size ``params.school_size``."""

    params = model.params
    schools: list[School] = []
    if not children:
        return schools

    n_schools = max(1, round(len(children) / params.school_size))
    for school_id in range(n_schools):
        schools.append(
            School(
                setting_id=school_id,
                setting_type=SettingType.SCHOOL,
                beta=params.beta_school,
            )
        )

    model.random.shuffle(children)
    for idx, child in enumerate(children):
        school = schools[idx % n_schools]
        child.school_id = school.setting_id
        school.add(child)

    return schools


def assign_workplaces(
    model: "FluModel", adults: list[PersonAgent]
) -> list[Workplace]:
    """Place working-age adults into workplaces."""

    params = model.params
    workplaces: list[Workplace] = []
    if not adults:
        return workplaces

    # ~80% of adults are in the labour force; the rest stay in community pool.
    workforce = [a for a in adults if model.random.random() < 0.8]
    if not workforce:
        return workplaces

    n_workplaces = max(1, round(len(workforce) / params.workplace_size))
    for wp_id in range(n_workplaces):
        workplaces.append(
            Workplace(
                setting_id=wp_id,
                setting_type=SettingType.WORKPLACE,
                beta=params.beta_workplace,
            )
        )

    model.random.shuffle(workforce)
    for idx, adult in enumerate(workforce):
        wp = workplaces[idx % n_workplaces]
        adult.workplace_id = wp.setting_id
        wp.add(adult)

    return workplaces


def assign_community_zones(model: "FluModel") -> list[Community]:
    """Assign every agent to one community / neighbourhood zone."""

    params = model.params
    zones: list[Community] = [
        Community(
            setting_id=i,
            setting_type=SettingType.COMMUNITY,
            beta=params.beta_community,
        )
        for i in range(params.n_community_zones)
    ]

    for agent in model.population:
        zone = zones[model.random.randrange(params.n_community_zones)]
        agent.community_id = zone.setting_id
        zone.add(agent)

    return zones


def seed_initial_infections(model: "FluModel") -> None:
    """Set ``initial_infected`` agents to PRESYMPTOMATIC so spread starts immediately."""

    params = model.params
    if params.initial_infected <= 0 or not model.population:
        return

    n = min(params.initial_infected, len(model.population))
    seeds = model.random.sample(model.population, n)
    for agent in seeds:
        agent.state = DiseaseState.PRESYMPTOMATIC
        agent.time_in_state = 0.0
        agent.day_infected = 0
        agent._will_be_asymptomatic = (  # noqa: SLF001
            model.random.random() < params.p_asymptomatic
        )


# ----------------------------------------------------------------------
# Public entry point
# ----------------------------------------------------------------------
def build_population(model: "FluModel") -> dict[SettingType, list[Setting]]:
    """Construct agents, settings and seed infections in one call.

    Returns a dictionary mapping :class:`SettingType` to the list of
    setting instances. The :class:`FluModel` stores this directly.
    """

    households = assign_households(model)

    children = [a for a in model.population if a.age_group is AgeGroup.CHILD]
    adults = [a for a in model.population if a.age_group is AgeGroup.ADULT]

    schools = assign_schools(model, children)
    workplaces = assign_workplaces(model, adults)
    communities = assign_community_zones(model)

    seed_initial_infections(model)

    return {
        SettingType.HOUSEHOLD: list(households),
        SettingType.SCHOOL: list(schools),
        SettingType.WORKPLACE: list(workplaces),
        SettingType.COMMUNITY: list(communities),
    }
