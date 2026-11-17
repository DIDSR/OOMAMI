"""Treatment rules act on observed measurements, never latent truth."""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Hashable, Mapping


class TreatmentModel(ABC):
    """Map measurement history to a named outgoing branch.

    Declare all required measurements and all possible branches so a schema
    can check references and completeness before it is evaluated.
    """

    @property
    @abstractmethod
    def measurements(self) -> tuple[str, ...]:
        ...

    @property
    @abstractmethod
    def branches(self) -> tuple[str, ...]:
        ...

    @abstractmethod
    def choose(self, history: Mapping[str, Hashable]) -> str:
        ...


@dataclass(frozen=True)
class BinarySwitchRule(TreatmentModel):
    """Choose between two branches from one or more binary readings.

    A tuple of measurement names can be combined with ``combine='all'`` or
    ``combine='any'``. Names refer to measurement nodes, so a reading can be
    reused by later rules without drawing a new assay result.
    """

    measurement: str | tuple[str, ...]
    positive: str = "positive"
    negative: str = "negative"
    combine: str = "all"

    def __post_init__(self):
        if (not self.measurements or any(not isinstance(m, str) or not m for m in self.measurements)
                or not self.positive or not self.negative):
            raise ValueError("Measurement and branch names must be nonempty.")
        if self.combine not in ("all", "any"):
            raise ValueError("combine must be 'all' or 'any'.")
        if self.positive == self.negative:
            raise ValueError("Positive and negative branch names must differ.")
        if not isinstance(self.measurement, str):
            object.__setattr__(self, "measurement", tuple(self.measurement))

    @property
    def measurements(self):
        return (self.measurement,) if isinstance(self.measurement, str) else tuple(self.measurement)

    @property
    def branches(self):
        return (self.positive, self.negative)

    def choose(self, history: Mapping[str, Hashable]) -> str:
        results = [history[name] for name in self.measurements]
        if any(type(result) is not bool for result in results):
            raise ValueError("BinarySwitchRule requires binary measurements.")
        result = all(results) if self.combine == "all" else any(results)
        return self.positive if result else self.negative
