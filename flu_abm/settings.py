"""Setting containers (Household, School, Workplace, Community).

Each setting is a lightweight bag of agent references plus the per-setting
transmission intensity ``beta``. Settings are *not* :class:`mesa.Agent`
instances — Mesa is used here for population scheduling only, the contact
structure itself is encoded by the membership lists below.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from flu_abm.enums import SettingType

if TYPE_CHECKING:  # pragma: no cover
    from flu_abm.agent import PersonAgent
    from flu_abm.config import Params


@dataclass
class Setting:
    """Base class for a contact pool."""

    setting_id: int
    setting_type: SettingType
    beta: float
    members: list["PersonAgent"] = field(default_factory=list)

    def add(self, agent: "PersonAgent") -> None:
        self.members.append(agent)

    def __len__(self) -> int:  # pragma: no cover - convenience
        return len(self.members)


class Household(Setting):
    """Dwelling unit. Active during the *night* phase and for isolating agents."""


class School(Setting):
    """School class/grade pool. Children mix here during daytime."""


class Workplace(Setting):
    """Workplace. Adults mix here during daytime."""


class Community(Setting):
    """Community / neighbourhood zone for after-work and weekend mixing."""


def make_setting(
    setting_id: int, setting_type: SettingType, params: "Params"
) -> Setting:
    """Factory mapping a :class:`SettingType` onto the right concrete class."""

    beta_map = {
        SettingType.HOUSEHOLD: params.beta_household,
        SettingType.SCHOOL: params.beta_school,
        SettingType.WORKPLACE: params.beta_workplace,
        SettingType.COMMUNITY: params.beta_community,
    }
    cls_map = {
        SettingType.HOUSEHOLD: Household,
        SettingType.SCHOOL: School,
        SettingType.WORKPLACE: Workplace,
        SettingType.COMMUNITY: Community,
    }
    cls = cls_map[setting_type]
    return cls(setting_id=setting_id, setting_type=setting_type, beta=beta_map[setting_type])


def local_force_of_infection(setting: Setting, params: "Params") -> float:  # noqa: ARG001
    """Per-susceptible exposure intensity ``lambda`` for a setting.

    We use the frequency-dependent formulation that scales the contribution
    of each infector by ``1 / size``, which keeps the per-capita risk
    bounded in large settings (e.g. community zones with thousands of
    members). For households where the group is small this collapses to
    the classic density-dependent expression.
    """

    size = len(setting.members)
    if size <= 1:
        return 0.0

    total_infectivity = 0.0
    for agent in setting.members:
        if agent.is_infectious():
            # In a setting, an isolating agent still contributes if it is
            # actually present (e.g. household), otherwise it has been
            # filtered out by setting_members_present_today.
            total_infectivity += agent.effective_infectivity()

    if total_infectivity == 0.0:
        return 0.0

    # Frequency-dependent: divide by (size - 1) so a single sick agent in a
    # huge community pool doesn't infect everyone in a day.
    return setting.beta * total_infectivity / max(size - 1, 1)


def setting_members_present_today(
    setting: Setting, day_phase: SettingType
) -> list["PersonAgent"]:
    """Return the subset of members actually present during ``day_phase``.

    The same setting (e.g. a household) is "active" only during specific
    phases of the day. During school/work hours, isolating agents stay home
    and are therefore excluded from school/workplace exposure calculations.
    """

    if day_phase is SettingType.HOUSEHOLD:
        # Everyone is at home overnight. Isolating agents are also here.
        return list(setting.members)

    if day_phase is SettingType.COMMUNITY:
        return [a for a in setting.members if not a.isolating]

    if day_phase is SettingType.SCHOOL:
        return [
            a
            for a in setting.members
            if not a.isolating
            and a.current_location() is SettingType.SCHOOL
        ]

    if day_phase is SettingType.WORKPLACE:
        return [
            a
            for a in setting.members
            if not a.isolating
            and a.current_location() is SettingType.WORKPLACE
        ]

    return list(setting.members)


def probability_of_infection(lambda_local: float, susceptibility: float) -> float:
    """Convert a per-day exposure rate into an infection probability.

    Uses the standard ``1 - exp(-lambda * susceptibility)`` survival form
    so that simultaneous exposures combine correctly without double counting.
    """

    if lambda_local <= 0.0 or susceptibility <= 0.0:
        return 0.0
    return 1.0 - math.exp(-lambda_local * susceptibility)
