"""Enumerations describing the modelled state space.

The disease progression follows an extended SEIR scheme that captures two
properties relevant for influenza: (1) infectiousness starts *before* the
onset of symptoms (PRESYMPTOMATIC) and (2) a non-trivial share of cases
never develops symptoms (ASYMPTOMATIC) yet still transmits.
"""

from __future__ import annotations

from enum import Enum, IntEnum, auto


class DiseaseState(IntEnum):
    """Compartments used in the agent-level disease progression."""

    SUSCEPTIBLE = 0
    EXPOSED = 1            # infected, not yet infectious (latent period)
    PRESYMPTOMATIC = 2     # infectious, no symptoms yet
    SYMPTOMATIC = 3        # infectious, with symptoms
    ASYMPTOMATIC = 4       # infectious, never develops symptoms
    RECOVERED = 5          # immune (or removed) for the remainder of the run


class AgeGroup(IntEnum):
    """Coarse age stratification used for mixing and severity differences."""

    CHILD = 0    # 0-17
    ADULT = 1    # 18-64
    SENIOR = 2   # 65+


class SettingType(Enum):
    """Locations where transmission can take place during a day."""

    HOUSEHOLD = auto()
    SCHOOL = auto()
    WORKPLACE = auto()
    COMMUNITY = auto()


INFECTIOUS_STATES: frozenset[DiseaseState] = frozenset(
    {
        DiseaseState.PRESYMPTOMATIC,
        DiseaseState.SYMPTOMATIC,
        DiseaseState.ASYMPTOMATIC,
    }
)
"""States in which an agent contributes to the local force of infection."""
