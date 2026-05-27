"""Flu spreading Agent-Based Model (ABM).

A Mesa 3.x implementation of a SEIR-style influenza transmission model
with realistic mixing in households, schools, workplaces and community
settings, plus pharmaceutical and non-pharmaceutical interventions.
"""

from flu_abm.config import Params
from flu_abm.enums import AgeGroup, DiseaseState, SettingType
from flu_abm.model import FluModel

__all__ = ["AgeGroup", "DiseaseState", "FluModel", "Params", "SettingType"]
__version__ = "0.1.0"
