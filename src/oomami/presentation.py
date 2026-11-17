"""Bridge the archived presentation's four fixed subgroup curves to schemas."""
from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType
from typing import Mapping

import numpy as np

from .biomarker import BinaryBiomarker, Population
from .schema import StateNode, TreatmentSchema, binary_schema
from .state import StratifiedSurvival, TabulatedSurvival


@dataclass(frozen=True)
class PresentationModel:
    """Fixed decomposition; target prevalence is supplied separately at evaluation.

    This adapter consumes ``build_scenario`` output from presentation.ipynb or
    the archived adaptmark package. It never fits or re-decomposes the curves.
    """

    treatments: Mapping[str, StratifiedSurvival]
    decomposition_prevalence: float
    marker: str = "marker"

    def __post_init__(self):
        object.__setattr__(self, "treatments", MappingProxyType(dict(self.treatments)))

    @classmethod
    def from_scenario(cls, scenario, *, marker: str = "marker"):
        times = np.asarray(scenario["t"], dtype=float)
        if times.ndim != 1 or times.size < 2 or times[0] < 0:
            raise ValueError("Scenario needs a nonnegative 1-D time grid.")
        prepend_zero = times[0] > 0
        grid = np.r_[0.0, times] if prepend_zero else times
        treatments = {}
        for treatment in ("A", "E"):
            strata = {}
            for stratum, suffix in (("positive", "plus"), ("negative", "minus")):
                values = np.asarray(scenario[f"S_{treatment}_{suffix}"], dtype=float)
                values = np.r_[1.0, values] if prepend_zero else values
                strata[stratum] = TabulatedSurvival(grid, values)
            treatments[treatment] = StratifiedSurvival(strata)
        prevalence = float(scenario.get("mu_decomposition", scenario.get("mu", np.nan)))
        if not np.isfinite(prevalence) or not 0 < prevalence < 1:
            raise ValueError("Scenario must specify a decomposition prevalence in (0, 1).")
        return cls(treatments, prevalence, marker)

    def population(self, prevalence: float | None = None) -> Population:
        return Population.binary(self.decomposition_prevalence if prevalence is None else prevalence,
                                 self.marker)

    def adaptive(self, sensitivity: float, specificity: float) -> TreatmentSchema:
        return binary_schema(self.treatments["A"], self.treatments["E"],
                             BinaryBiomarker(self.marker, sensitivity, specificity))

    def uniform(self, treatment: str) -> TreatmentSchema:
        return TreatmentSchema(StateNode(treatment, self.treatments[treatment]), name=f"all-{treatment}")
