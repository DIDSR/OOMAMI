"""Latent populations and measurement models, separate from treatment rules."""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field, replace
from math import isclose, isfinite
from types import MappingProxyType
from typing import Hashable, Mapping


def _marker_name(marker: str | None) -> str:
    if marker is None:
        return "marker_1"
    if not isinstance(marker, str) or not marker:
        raise ValueError("An explicit marker name must be a nonempty string.")
    return marker


@dataclass(frozen=True)
class Stratum:
    """Define a joint configuration of true biomarker statuses and its population weight.

    Specify joint configurations to represent correlations between biomarkers.
    True statuses need not be independent. Names are optional and assigned by
    Population when omitted. A single Boolean value specifies the default
    marker's true status.
    """

    weight: float
    biomarkers: Mapping[str, bool] | bool
    name: str | None = field(default=None, kw_only=True)

    def __post_init__(self):
        if self.name is not None and (not isinstance(self.name, str) or not self.name):
            raise ValueError("An explicit stratum name must be a nonempty string.")
        if not isfinite(self.weight) or not 0 <= self.weight <= 1:
            raise ValueError("A stratum needs a finite weight in [0, 1].")
        biomarkers = {_marker_name(None): self.biomarkers} if type(self.biomarkers) is bool else dict(self.biomarkers)
        if any(type(v) is not bool for v in biomarkers.values()):
            raise ValueError("Latent binary biomarker statuses must be bool values.")
        object.__setattr__(self, "biomarkers", MappingProxyType(biomarkers))


@dataclass(frozen=True)
class Population:
    """Define a population as a set of weighted strata.

    Unnamed strata receive names such as stratum_1 and stratum_2, skipping
    names already assigned. The population creates named copies of the input
    strata, so the original objects can be reused in other populations.
    """

    strata: tuple[Stratum, ...]
    _definitions: tuple[Stratum, ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        strata = tuple(self.strata)
        if not strata or len({id(s) for s in strata}) != len(strata):
            raise ValueError("Population must contain distinct strata.")
        explicit = [s.name for s in strata if s.name is not None]
        if len(set(explicit)) != len(explicit):
            raise ValueError("Population must contain uniquely named strata.")
        if not isclose(sum(s.weight for s in strata), 1.0, abs_tol=1e-12, rel_tol=0):
            raise ValueError("Population weights must sum to one.")
        used, counter, named = set(explicit), 0, []
        for stratum in strata:
            if stratum.name is None:
                while True:
                    counter += 1
                    name = f"stratum_{counter}"
                    if name not in used:
                        break
                used.add(name)
                stratum = replace(stratum, name=name)
            named.append(stratum)
        object.__setattr__(self, "_definitions", strata)
        object.__setattr__(self, "strata", tuple(named))

    def name_of(self, stratum: Stratum) -> str:
        """Return an input or bound stratum's name in this population."""
        for original, bound in zip(self._definitions, self.strata):
            if stratum is original or stratum is bound:
                return bound.name
        raise KeyError("Stratum does not belong to this population.")

    @classmethod
    def binary(cls, prevalence: float, marker: str | None = None):
        """Create positive and negative strata for a single biomarker.

        The default marker name matches BinaryBiomarker. Supply ``marker=``
        to choose another marker. Changing prevalence leaves the supplied
        subgroup survival curves unchanged.
        """
        marker = _marker_name(marker)
        return cls((Stratum(prevalence, {marker: True}, name="positive"),
                    Stratum(1 - prevalence, {marker: False}, name="negative")))


class BiomarkerModel(ABC):
    """Define a measurement model with a finite set of possible observations.

    History contains previously observed values keyed by measurement-node name.
    Custom models can condition on history to represent dependent assay errors.
    """

    @abstractmethod
    def probabilities(self, stratum: Stratum,
                      history: Mapping[str, Hashable]) -> Mapping[Hashable, float]:
        ...


@dataclass(frozen=True)
class BinaryBiomarker(BiomarkerModel):
    """Model a binary assay with specified sensitivity and specificity.

    Errors at different measurement nodes are independent conditional on the
    latent stratum. To reuse a reading, refer to its node name in later rules.
    A second measurement node represents a new assay result.

    Omit ``marker`` to use marker_1, matching ``Population.binary``. Several
    assays may measure the same latent marker, with each reading stored under
    its measurement node's name. Supply ``marker=`` to select another biomarker.
    """

    sensitivity: float
    specificity: float
    marker: str | None = field(default=None, kw_only=True)

    def __post_init__(self):
        object.__setattr__(self, "marker", _marker_name(self.marker))
        for value in (self.sensitivity, self.specificity):
            if not isfinite(value) or not 0 <= value <= 1:
                raise ValueError("Sensitivity and specificity must lie in [0, 1].")

    def probabilities(self, stratum: Stratum, history: Mapping[str, Hashable]):
        if self.marker not in stratum.biomarkers:
            raise ValueError(f"Marker {self.marker!r} is missing from stratum {stratum.name!r}; "
                             "use the same marker in the assay and population.")
        positive = self.sensitivity if stratum.biomarkers[self.marker] else 1 - self.specificity
        return {True: positive, False: 1 - positive}
