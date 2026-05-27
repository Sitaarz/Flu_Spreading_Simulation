from flu_abm.enums import INFECTIOUS_STATES, AgeGroup, DiseaseState, SettingType


def test_disease_states_are_distinct() -> None:
    states = list(DiseaseState)
    assert len(states) == len(set(states))
    assert DiseaseState.SUSCEPTIBLE < DiseaseState.RECOVERED


def test_infectious_states_membership() -> None:
    assert DiseaseState.PRESYMPTOMATIC in INFECTIOUS_STATES
    assert DiseaseState.SYMPTOMATIC in INFECTIOUS_STATES
    assert DiseaseState.ASYMPTOMATIC in INFECTIOUS_STATES
    assert DiseaseState.EXPOSED not in INFECTIOUS_STATES
    assert DiseaseState.RECOVERED not in INFECTIOUS_STATES
    assert DiseaseState.SUSCEPTIBLE not in INFECTIOUS_STATES


def test_age_groups() -> None:
    assert {AgeGroup.CHILD, AgeGroup.ADULT, AgeGroup.SENIOR} == set(AgeGroup)


def test_setting_types() -> None:
    assert {
        SettingType.HOUSEHOLD,
        SettingType.SCHOOL,
        SettingType.WORKPLACE,
        SettingType.COMMUNITY,
    } == set(SettingType)
