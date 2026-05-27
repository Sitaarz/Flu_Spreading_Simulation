import pytest

from flu_abm.config import Params


def test_defaults_validate() -> None:
    Params().validate()


def test_age_fractions_must_sum_to_one() -> None:
    p = Params(p_child=0.3, p_adult=0.3, p_senior=0.3)
    with pytest.raises(ValueError):
        p.validate()


def test_probabilities_are_bounded() -> None:
    with pytest.raises(ValueError):
        Params(vaccine_efficacy=1.2).validate()
    with pytest.raises(ValueError):
        Params(p_asymptomatic=-0.1).validate()
    with pytest.raises(ValueError):
        Params(p_stay_home_if_symptomatic=1.5).validate()


def test_negative_beta_rejected() -> None:
    with pytest.raises(ValueError):
        Params(beta_household=-0.1).validate()


def test_to_dict_roundtrip() -> None:
    p = Params(n_agents=42)
    d = p.to_dict()
    assert d["n_agents"] == 42
    assert "beta_household" in d
