"""Survival state segments, with times measured from study entry.

A segment describes survival *conditional on being alive at its start*.
Concatenating segments multiplies these conditional survival probabilities.
All times, including RMST horizons, must use the same unit.
"""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from types import MappingProxyType
from typing import Mapping

import numpy as np
from scipy.integrate import quad


def _interval(start: float, stop: float) -> None:
    if not np.isfinite(start) or start < 0 or np.isnan(stop) or stop <= start:
        raise ValueError("Require finite 0 <= start < stop; stop may be infinity.")


def _times(t, start: float, stop: float):
    values = np.asarray(t, dtype=float)
    if np.any(~np.isfinite(values)) or np.any(values < start) or np.any(values > stop):
        raise ValueError(f"Times must be finite and within [{start}, {stop}].")
    return values


class StateModel(ABC):
    """Define conditional survival over the interval [start, stop].

    Subclasses supply ``start``, ``stop``, and ``survival``. ``stratum`` allows
    survival to depend on a latent subgroup, independently of assay results.
    """

    @property
    @abstractmethod
    def start(self) -> float:
        ...

    @property
    @abstractmethod
    def stop(self) -> float:
        ...

    @abstractmethod
    def survival(self, t, stratum: str = ""):
        """Return P(T > t | T > start, stratum), equal to one at start."""

    def rmst(self, tau: float, stratum: str = "") -> float:
        """Return remaining RMST from this segment's start to time tau."""
        _times(tau, self.start, self.stop)
        if tau == self.start:
            return 0.0
        return float(quad(lambda t: float(self.survival(t, stratum)),
                          self.start, tau, epsabs=1e-9, epsrel=1e-9)[0])


@dataclass(frozen=True)
class WeibullSurvival(StateModel):
    """Model a survival segment with Weibull shape k and scale lambda.

    S(t | start) = exp(((start-origin)/scale)**shape
                       - ((t-origin)/scale)**shape).

    ``origin=0`` uses time since study entry. Set ``origin=start`` to reset
    the Weibull clock when a new treatment begins. The choice specifies how
    time is measured. Neither convention estimates the effect of switching
    treatments from baseline survival curves alone.
    """

    shape: float
    scale: float
    start: float = 0.0
    stop: float = np.inf
    origin: float = 0.0

    def __post_init__(self):
        _interval(self.start, self.stop)
        if not np.isfinite(self.shape) or self.shape <= 0:
            raise ValueError("shape must be finite and positive.")
        if not np.isfinite(self.scale) or self.scale <= 0:
            raise ValueError("scale must be finite and positive.")
        if not np.isfinite(self.origin) or not 0 <= self.origin <= self.start:
            raise ValueError("origin must lie between zero and start.")

    @classmethod
    def from_median(cls, median: float, shape: float, **kwargs):
        """Create a model from a median measured from the Weibull clock origin."""
        if not np.isfinite(median) or median <= 0:
            raise ValueError("median must be finite and positive.")
        if not np.isfinite(shape) or shape <= 0:
            raise ValueError("shape must be finite and positive.")
        return cls(shape=shape, scale=median / np.log(2.0) ** (1.0 / shape), **kwargs)

    def survival(self, t, stratum: str = ""):
        t = _times(t, self.start, self.stop)
        with np.errstate(over="ignore"):
            hazard = ((t - self.origin) / self.scale) ** self.shape
            initial = ((self.start - self.origin) / self.scale) ** self.shape
        return np.exp(initial - hazard)


@dataclass(frozen=True)
class TabulatedSurvival(StateModel):
    """Interpolate survival linearly between supplied curve values.

    Input values specify unconditional survival at times measured from study
    entry, beginning at zero. Invalid values are rejected rather than clipped
    or sorted. Evaluation outside the supplied time range is prohibited.
    """

    times: tuple[float, ...]
    values: tuple[float, ...]
    start: float = 0.0
    stop: float | None = None

    def __post_init__(self):
        t, s = np.asarray(self.times, dtype=float), np.asarray(self.values, dtype=float)
        if (t.ndim != 1 or s.ndim != 1 or t.size < 2 or t.shape != s.shape
                or np.any(~np.isfinite(t)) or np.any(~np.isfinite(s))
                or t[0] != 0 or np.any(np.diff(t) <= 0)):
            raise ValueError("Supply equal finite 1-D arrays on an increasing grid starting at zero.")
        if s[0] != 1 or np.any(s < 0) or np.any(s > 1) or np.any(np.diff(s) > 1e-12):
            raise ValueError("Survival must start at one, lie in [0, 1], and be nonincreasing.")
        stop = float(t[-1]) if self.stop is None else self.stop
        _interval(self.start, stop)
        if stop > t[-1] or np.interp(self.start, t, s) <= 0:
            raise ValueError("Segment must have grid support and positive survival at start.")
        object.__setattr__(self, "times", tuple(t))
        object.__setattr__(self, "values", tuple(s))
        object.__setattr__(self, "stop", stop)

    def survival(self, t, stratum: str = ""):
        t = _times(t, self.start, self.stop)
        return np.interp(t, self.times, self.values) / np.interp(self.start, self.times, self.values)

    def rmst(self, tau: float, stratum: str = "") -> float:
        _times(tau, self.start, self.stop)
        grid = np.asarray(self.times)
        points = np.r_[self.start, grid[(grid > self.start) & (grid < tau)], tau]
        trapezoid = getattr(np, "trapezoid", None) or np.trapz
        return float(trapezoid(self.survival(points), points))

    @classmethod
    def from_mixture(cls, aggregate: StateModel, positive: StateModel,
                     prevalence: float, times):
        """Derive negative-group survival from aggregate and positive-group curves.

        At the supplied prevalence p, the derived curve is
        S_negative = (S_aggregate - p * S_positive) / (1 - p).
        """
        if not np.isfinite(prevalence) or not 0 < prevalence < 1:
            raise ValueError("Decomposition prevalence must lie strictly between zero and one.")
        if aggregate.start != 0 or positive.start != 0:
            raise ValueError("Mixture decomposition requires curves starting at zero.")
        times = np.asarray(times, dtype=float)
        residual = (aggregate.survival(times) - prevalence * positive.survival(times)) / (1 - prevalence)
        return cls(times, residual)


@dataclass(frozen=True)
class StratifiedSurvival(StateModel):
    """Assign a separate survival model to each latent stratum within a state."""

    models: Mapping[str, StateModel]

    def __post_init__(self):
        models = dict(self.models)
        if not models or any(not isinstance(m, StateModel) for m in models.values()):
            raise ValueError("Supply at least one stratum -> StateModel mapping.")
        intervals = {(m.start, m.stop) for m in models.values()}
        if len(intervals) != 1:
            raise ValueError("All stratum models in a state node must share start and stop.")
        object.__setattr__(self, "models", MappingProxyType(models))

    @property
    def start(self):
        return next(iter(self.models.values())).start

    @property
    def stop(self):
        return next(iter(self.models.values())).stop

    def survival(self, t, stratum: str = ""):
        return self.models[stratum].survival(t, stratum)

    def rmst(self, tau: float, stratum: str = "") -> float:
        return self.models[stratum].rmst(tau, stratum)
