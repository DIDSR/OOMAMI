"""Survival functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
TRAPEZOID = getattr(np, "trapezoid", None) or np.trapz

def kaplan_meier(times, events=None, z=1.959963985):
    """Kaplan–Meier curve with Greenwood log-log confidence intervals."""
    times = np.asarray(times, dtype=float)
    events = np.ones(times.size, dtype=bool) if events is None else np.asarray(events, dtype=bool)
    order = np.argsort(times, kind="mergesort")
    times, events = times[order], events[order]
    n = times.size

    unique_event_times, n_events = np.unique(times[events], return_counts=True)
    n_events = n_events.astype(float)
    at_risk = (n - np.searchsorted(times, unique_event_times, side="left")).astype(float)
    survival = np.cumprod(1.0 - n_events / at_risk)
    greenwood = np.cumsum(n_events / (at_risk * np.maximum(at_risk - n_events, 1e-12)))

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        se = np.sqrt(greenwood) / np.abs(np.log(np.clip(survival, 1e-12, 1 - 1e-12)))
        exponent = np.clip(z * se, -50, 50)
        lower = survival ** np.exp(exponent)
        upper = survival ** np.exp(-exponent)
    lower = np.nan_to_num(lower, nan=0.0)
    upper = np.nan_to_num(upper, nan=1.0)

    t_step = np.concatenate(([0.0], unique_event_times))
    s_step = np.concatenate(([1.0], survival))
    lower = np.concatenate(([1.0], lower))
    upper = np.concatenate(([1.0], upper))

    finite_times = times[np.isfinite(times)]
    if finite_times.size:
        last_followup = finite_times.max()
        if last_followup > t_step[-1]:
            t_step = np.append(t_step, last_followup)
            s_step = np.append(s_step, s_step[-1])
            lower = np.append(lower, lower[-1])
            upper = np.append(upper, upper[-1])
    return t_step, s_step, lower, upper

def km_median(t_step, survival):
    crossing = np.where(survival <= 0.5)[0]
    return float(t_step[crossing[0]]) if crossing.size else np.nan

def rmst_from_curve(t_grid, survival, tau):
    """Numerically integrate a survival curve from 0 through exactly ``tau``.

    The function inserts t=0 and t=tau when those points are not already on
    the numerical grid, avoiding the small truncation error from stopping at
    the last grid point below tau.
    """
    t_grid = np.asarray(t_grid, dtype=float)
    survival = np.asarray(survival, dtype=float)
    tau = float(tau)

    if t_grid.ndim != 1 or survival.ndim != 1 or t_grid.size != survival.size:
        raise ValueError("t_grid and survival must be one-dimensional arrays of equal length.")
    if t_grid.size < 2 or np.any(np.diff(t_grid) <= 0):
        raise ValueError("t_grid must be strictly increasing and contain at least two points.")
    if tau < 0 or tau > t_grid[-1]:
        raise ValueError("tau must lie between 0 and the end of t_grid.")
    if tau == 0:
        return 0.0

    inside = (t_grid > 0.0) & (t_grid < tau)
    t_eval = np.concatenate(([0.0], t_grid[inside], [tau]))
    s_at_zero = float(np.interp(0.0, t_grid, survival)) if t_grid[0] <= 0 else 1.0
    s_at_tau = float(np.interp(tau, t_grid, survival))
    s_eval = np.concatenate(([s_at_zero], survival[inside], [s_at_tau]))
    return float(TRAPEZOID(s_eval, t_eval))
