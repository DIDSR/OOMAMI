"""Models functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class WeibullModel:
    shape: float
    scale: float
    label: str = ""

    def survival(self, t):
        t = np.clip(np.asarray(t, dtype=float), 0.0, None)
        return np.exp(-np.power(t / self.scale, self.shape))

    @property
    def median(self) -> float:
        return float(self.scale * np.log(2.0) ** (1.0 / self.shape))

def scale_from_median(median: float, shape: float) -> float:
    return median / np.log(2.0) ** (1.0 / shape)

def curve_median(t: np.ndarray, survival: np.ndarray) -> float:
    """Median by interpolation for a monotone survival curve."""
    if survival.min() > 0.5:
        return np.nan
    return float(np.interp(0.5, survival[::-1], t[::-1]))

def weibull_survival(t, shape: float, scale: float):
    t = np.clip(np.asarray(t, dtype=float), 1e-12, None)
    return np.exp(-(t / scale) ** shape)
