"""Latent populations and measurement models, separate from treatment rules."""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from math import isclose, isfinite
from types import MappingProxyType
from typing import Hashable, Mapping


@dataclass(frozen=True)
class Stratum:
    """A joint latent biomarker configuration and its target-population weight.

    Enumerate joint configurations explicitly to represent correlated markers;
    no independence assumption is imposed on their true statuses.
    """

    name: str
    weight: float
    biomarkers: Mapping[str, bool]

    def __post_init__(self):
        if not self.name or not isfinite(self.weight) or not 0 <= self.weight <= 1:
            raise ValueError("A stratum needs a name and a finite weight in [0, 1].")
        if any(type(v) is not bool for v in self.biomarkers.values()):
            raise ValueError("Latent binary biomarker statuses must be bool values.")
        object.__setattr__(self, "biomarkers", MappingProxyType(dict(self.biomarkers)))


@dataclass(frozen=True)
class Population:
    strata: tuple[Stratum, ...]

    def __post_init__(self):
        strata = tuple(self.strata)
        if not strata or len({s.name for s in strata}) != len(strata):
            raise ValueError("Population must contain uniquely named strata.")
        if not isclose(sum(s.weight for s in strata), 1.0, abs_tol=1e-12, rel_tol=0):
            raise ValueError("Population weights must sum to one.")
        object.__setattr__(self, "strata", strata)

    @classmethod
    def binary(cls, prevalence: float, marker: str = "marker"):
        """Target prevalence only; does not redefine subgroup survival curves."""
        return cls((Stratum("positive", prevalence, {marker: True}),
                    Stratum("negative", 1 - prevalence, {marker: False})))


class BiomarkerModel(ABC):
    """Extension point for finite measurement distributions.

    History contains previously observed values keyed by measurement-node name.
    Custom models can condition on history to represent dependent assay errors.
    """

    @abstractmethod
    def probabilities(self, stratum: Stratum,
                      history: Mapping[str, Hashable]) -> Mapping[Hashable, float]:
        ...


@dataclass(frozen=True)
class BinaryBiomarker(BiomarkerModel):
    """Binary assay with sensitivity and specificity relative to a latent marker.

    Distinct measurement nodes are independent conditional on the latent
    stratum. To reuse one reading, refer to its node name in subsequent rules;
    a second measurement node deliberately represents a new assay draw.
    """

    marker: str
    sensitivity: float
    specificity: float

    def __post_init__(self):
        if not self.marker:
            raise ValueError("A latent marker name is required.")
        for value in (self.sensitivity, self.specificity):
            if not isfinite(value) or not 0 <= value <= 1:
                raise ValueError("Sensitivity and specificity must lie in [0, 1].")

    def probabilities(self, stratum: Stratum, history: Mapping[str, Hashable]):
        positive = self.sensitivity if stratum.biomarkers[self.marker] else 1 - self.specificity
        return {True: positive, False: 1 - positive}
