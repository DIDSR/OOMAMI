"""Historical functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from pathlib import Path
import warnings
import pandas as pd
from scipy.optimize import minimize, minimize_scalar
from .models import WeibullModel, scale_from_median, weibull_survival

def load_digitized_km(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path)
    required = {"time_months", "arm"}
    if not required.issubset(data.columns):
        raise ValueError(f"CSV must contain {required}; found {list(data.columns)}")
    if "pfs_frac" not in data.columns:
        data["pfs_frac"] = data["pfs_pct"] / 100.0
    data = data.loc[data["time_months"] >= 0].copy()
    data["pfs_frac"] = data["pfs_frac"].clip(0.0, 1.0)
    return data.sort_values(["arm", "time_months"]).reset_index(drop=True)

def _trim_flat_tail(t: np.ndarray, s: np.ndarray):
    """Remove a terminal horizontal digitization segment before fitting."""
    drops = np.where(np.diff(s) < -1e-9)[0]
    if len(drops) == 0:
        return t, s
    return t[: drops[-1] + 2], s[: drops[-1] + 2]

def _spacing_weights(t: np.ndarray) -> np.ndarray:
    edges = np.concatenate(([t[0]], 0.5 * (t[1:] + t[:-1]), [t[-1]]))
    weights = np.maximum(np.diff(edges), 1e-6)
    return weights / weights.sum() * len(t)

def _loglog_initialization(t: np.ndarray, s: np.ndarray):
    keep = (t > 1e-6) & (s > 1e-6) & (s < 1.0 - 1e-9)
    shape, intercept = np.polyfit(np.log(t[keep]), np.log(-np.log(s[keep])), 1)
    shape = float(np.clip(shape, 0.1, 10.0))
    scale = float(np.exp(-intercept / shape))
    return shape, scale

def fit_historical_weibull(
    t,
    s,
    median_anchor: float,
    anchor_strength: float = 50.0,
) -> WeibullModel:
    """Least-squares Weibull fit with a soft penalty on the published median."""
    t = np.asarray(t, dtype=float)
    s = np.asarray(s, dtype=float)
    t, s = _trim_flat_tail(t, s)
    weights = _spacing_weights(t)
    shape0, scale0 = _loglog_initialization(t, s)

    def objective(theta):
        shape, scale = np.exp(theta)
        model = WeibullModel(shape, scale)
        fit_loss = np.sum(weights * (model.survival(t) - s) ** 2)
        anchor_loss = anchor_strength * ((model.median - median_anchor) / median_anchor) ** 2
        return float(fit_loss + anchor_loss)

    result = minimize(
        objective,
        x0=np.log([shape0, scale0]),
        method="Nelder-Mead",
        options={"maxiter": 8000, "maxfev": 8000, "xatol": 1e-8, "fatol": 1e-12},
    )
    if not result.success:
        warnings.warn(f"Historical Weibull fit did not fully converge: {result.message}")
    shape, scale = np.exp(result.x)
    return WeibullModel(float(shape), float(scale))

def fit_aggregate_curve(data: pd.DataFrame, arm_name: str):
    """Fit the aggregate arm while pinning the Weibull median to the digitized crossing."""
    arm_data = data.loc[data["arm"].astype(str) == arm_name].sort_values("time_months")
    t = arm_data["time_months"].to_numpy()
    s = arm_data["pfs_frac"].to_numpy()
    keep = t > 0
    t, s = t[keep], s[keep]
    median = float(arm_data.loc[arm_data["pfs_frac"] <= 0.5, "time_months"].iloc[0])
    spacing = np.gradient(t)

    def objective(shape):
        scale = scale_from_median(median, shape)
        return float(np.sum(spacing * (weibull_survival(t, shape, scale) - s) ** 2))

    shape = float(minimize_scalar(objective, bounds=(0.2, 3.0), method="bounded").x)
    return shape, scale_from_median(median, shape), median
