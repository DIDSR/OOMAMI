"""Simulation functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from .models import scale_from_median

def sample_weibull(shape, scale, n, rng):
    return scale * (-np.log(rng.uniform(size=n))) ** (1.0 / shape)

def sample_from_curve(t_grid, survival, n, rng):
    """Inverse-transform sample from a monotone numerical survival curve."""
    survival = np.minimum.accumulate(np.asarray(survival, dtype=float))
    u = rng.uniform(size=n)
    order = np.argsort(survival)
    times = np.interp(u, survival[order], t_grid[order])
    times[u < survival[-1]] = np.inf
    return times

def apply_censoring(event_times, rng, accrual=18.0, cutoff=57.0, dropout_annual=0.10):
    n = np.size(event_times)
    entry = rng.uniform(0.0, accrual, n)
    censor_time = cutoff - entry
    if dropout_annual > 0:
        dropout_rate = -np.log(1.0 - dropout_annual) / 12.0
        censor_time = np.minimum(censor_time, rng.exponential(1.0 / dropout_rate, n))
    observed = np.minimum(event_times, censor_time)
    event = event_times <= censor_time
    return observed, event

def run_cohort(
    scenario,
    n,
    seed,
    median_A_plus,
    median_E_population,
    median_E_plus,
    scale_A,
    censor=False,
    accrual=18.0,
    cutoff=None,
    dropout_annual=0.10,
):
    """Simulate all six curves shown in the presentation panels."""
    rng = np.random.default_rng(seed)
    mu = scenario["mu"]
    shape_A = scenario["shape_A"]
    shape_E = scenario["shape_E"]
    t_grid = scenario["t"]

    is_positive = rng.uniform(size=n) < mu
    n_positive = int(is_positive.sum())
    n_negative = int((~is_positive).sum())

    true_event_times = {
        "A_plus": sample_weibull(shape_A, scale_from_median(median_A_plus, shape_A), n_positive, rng),
        "A_minus": sample_from_curve(t_grid, scenario["S_A_minus"], n_negative, rng),
        "A_all": sample_weibull(shape_A, scale_A, n, rng),
        "E_plus": sample_weibull(shape_E, scale_from_median(median_E_plus, shape_E), n_positive, rng),
        "E_minus": sample_from_curve(t_grid, scenario["S_E_minus"], n_negative, rng),
        "E_all": sample_weibull(shape_E, scale_from_median(median_E_population, shape_E), n, rng),
    }

    cutoff = scenario["horizon"] if cutoff is None else cutoff
    cohort = {"n_positive": n_positive, "n_negative": n_negative, "censored": censor}
    for key, event_times in true_event_times.items():
        if censor:
            observed, event = apply_censoring(
                event_times, rng, accrual=accrual,
                cutoff=cutoff, dropout_annual=dropout_annual,
            )
        else:
            observed = np.where(np.isinf(event_times), scenario["horizon"], event_times)
            event = np.isfinite(event_times)
        cohort[f"time_{key}"] = observed
        cohort[f"event_{key}"] = event
    return cohort
