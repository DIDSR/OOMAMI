"""Priority-notebook estimands, uncertainty, enrichment and sample-size functions.

Numerical formulas preserve the research notebook assumptions.
"""
from __future__ import annotations
import numpy as np
from pathlib import Path
from typing import Dict, Iterable
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from .config import DesignConfig
CFG = DesignConfig()
def scale_from_median(median: float, shape: float) -> float:
    return median / np.log(2.0) ** (1.0 / shape)

def weibull_survival(t: np.ndarray, shape: float, scale: float) -> np.ndarray:
    t = np.asarray(t, dtype=float)
    return np.exp(-np.power(np.clip(t, 0.0, None) / scale, shape))

def rmst_from_curve(t: np.ndarray, survival: np.ndarray, tau: float) -> float:
    t = np.asarray(t, dtype=float)
    survival = np.asarray(survival, dtype=float)
    if tau < 0 or tau > t[-1]:
        raise ValueError("tau must be within the modeled curve horizon.")
    inside = (t > 0) & (t < tau)
    x = np.concatenate(([0.0], t[inside], [tau]))
    y = np.concatenate(([1.0], survival[inside], [np.interp(tau, t, survival)]))
    return float((getattr(np, "trapezoid", None) or np.trapz)(y, x))

def build_baseline_curves(cfg: DesignConfig = CFG, n_grid: int = 20_000):
    t = np.linspace(1e-6, cfg.horizon, n_grid)
    s_a_data = weibull_survival(t, cfg.shape_a, cfg.scale_a)
    s_a_plus = weibull_survival(
        t, cfg.shape_a, scale_from_median(cfg.median_a_plus, cfg.shape_a)
    )
    s_a_minus = (s_a_data - cfg.mu_decomposition * s_a_plus) / (
        1.0 - cfg.mu_decomposition
    )

    s_e_data = weibull_survival(
        t,
        cfg.shape_a,
        scale_from_median(cfg.median_e_population, cfg.shape_a),
    )
    s_e_plus = weibull_survival(
        t, cfg.shape_a, scale_from_median(cfg.median_e_plus, cfg.shape_a)
    )
    s_e_minus = (s_e_data - cfg.mu_decomposition * s_e_plus) / (
        1.0 - cfg.mu_decomposition
    )

    curves = {
        "A+": s_a_plus,
        "A-": s_a_minus,
        "E+": s_e_plus,
        "E-": s_e_minus,
    }
    for name, curve in curves.items():
        if curve.min() < -1e-8 or np.any(np.diff(curve) > 1e-8):
            raise ValueError(f"Invalid residual survival curve for {name}.")
    return t, curves

def d_prime_from_operating_point(sensitivity: float, specificity: float) -> float:
    return float(norm.ppf(sensitivity) + norm.ppf(specificity))

def operating_point(d_prime: float, threshold: float):
    sensitivity = float(norm.cdf(d_prime - threshold))
    specificity = float(norm.cdf(threshold))
    return sensitivity, specificity

def delta_rmst(
    rmst: Dict[str, float],
    mu: float,
    sensitivity: float,
    specificity: float,
    comparator: str = "A",
) -> float:
    u_ap, u_am, u_ep, u_em = rmst["A+"], rmst["A-"], rmst["E+"], rmst["E-"]
    strategy = mu * (sensitivity * u_ap + (1.0 - sensitivity) * u_ep) + (
        1.0 - mu
    ) * ((1.0 - specificity) * u_am + specificity * u_em)
    all_a = mu * u_ap + (1.0 - mu) * u_am
    all_e = mu * u_ep + (1.0 - mu) * u_em
    if comparator.upper() == "A":
        return float(strategy - all_a)
    if comparator.upper() == "E":
        return float(strategy - all_e)
    if comparator.lower() in {"best", "best_uniform"}:
        return float(strategy - max(all_a, all_e))
    raise ValueError("comparator must be 'A', 'E', or 'best'.")

def outcome_optimal_threshold(
    d_prime: float, rmst: Dict[str, float], mu: float
) -> float:
    d_plus = rmst["A+"] - rmst["E+"]
    d_minus = rmst["E-"] - rmst["A-"]
    if d_prime <= 0 or d_plus <= 0 or d_minus <= 0 or not (0 < mu < 1):
        raise ValueError("Interior closed-form optimum requires d'>0 and both subgroup contrasts >0.")
    ratio = (1.0 - mu) * d_minus / (mu * d_plus)
    return float(0.5 * d_prime + np.log(ratio) / d_prime)

def delta_gradient(
    rmst: Dict[str, float],
    mu: float,
    sensitivity: float,
    specificity: float,
    comparator: str = "A",
):
    """Gradient ordered as A+, E+, A-, E-, sensitivity, specificity, mu."""
    u_ap, u_am, u_ep, u_em = rmst["A+"], rmst["A-"], rmst["E+"], rmst["E-"]
    if comparator.upper() == "A":
        g_u = np.array(
            [
                -mu * (1.0 - sensitivity),
                mu * (1.0 - sensitivity),
                -(1.0 - mu) * specificity,
                (1.0 - mu) * specificity,
            ],
            dtype=float,
        )
        g_mu = -(1.0 - sensitivity) * (u_ap - u_ep) - specificity * (u_em - u_am)
    elif comparator.upper() == "E":
        g_u = np.array(
            [
                mu * sensitivity,
                -mu * sensitivity,
                (1.0 - mu) * (1.0 - specificity),
                -(1.0 - mu) * (1.0 - specificity),
            ],
            dtype=float,
        )
        g_mu = sensitivity * (u_ap - u_ep) + (1.0 - specificity) * (u_em - u_am)
    else:
        raise ValueError("Analytic gradient here is implemented for fixed comparator A or E.")
    g_eta = mu * (u_ap - u_ep)
    g_zeta = (1.0 - mu) * (u_em - u_am)
    return np.concatenate((g_u, [g_eta, g_zeta, g_mu]))

def sample_from_curve(
    t_grid: np.ndarray, survival: np.ndarray, n: int, rng: np.random.Generator
) -> np.ndarray:
    u = rng.uniform(size=n)
    event_times = np.interp(u, survival[::-1], t_grid[::-1])
    event_times[u < survival[-1]] = np.inf
    return event_times

def apply_censoring(
    event_times: np.ndarray,
    rng: np.random.Generator,
    cfg: DesignConfig = CFG,
):
    n = len(event_times)
    entry = rng.uniform(0.0, cfg.accrual, size=n)
    censor = cfg.horizon - entry
    if cfg.dropout_annual > 0:
        monthly_rate = -np.log(1.0 - cfg.dropout_annual) / 12.0
        censor = np.minimum(censor, rng.exponential(1.0 / monthly_rate, size=n))
    observed = np.minimum(event_times, censor)
    event = event_times <= censor
    return observed, event

def km_rmst_greenwood(
    times: np.ndarray, events: np.ndarray, tau: float
):
    """KM RMST and integrated Greenwood variance.

    Returns support=False if no subject is observed through tau; in that case a
    fully nonparametric RMST to tau is not estimable in this cell.
    """
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=bool)
    if len(times) == 0 or np.max(times) < tau:
        return np.nan, np.nan, False

    order = np.argsort(times, kind="mergesort")
    times, events = times[order], events[order]
    unique_times, first, counts = np.unique(
        times, return_index=True, return_counts=True
    )
    deaths = np.add.reduceat(events.astype(int), first)
    at_risk = len(times) - np.concatenate(([0], np.cumsum(counts[:-1])))

    keep = (unique_times <= tau) & (deaths > 0)
    event_times = unique_times[keep]
    d = deaths[keep].astype(float)
    y = at_risk[keep].astype(float)

    if len(event_times) == 0:
        return float(tau), 0.0, True

    s_after = np.cumprod(1.0 - d / y)
    next_times = np.concatenate((event_times[1:], [tau]))
    widths = np.maximum(next_times - event_times, 0.0)
    interval_area = s_after * widths
    rmst = float(event_times[0] + interval_area.sum())

    tail_area = np.cumsum(interval_area[::-1])[::-1]
    greenwood_increment = np.zeros_like(d)
    ok = y > d
    greenwood_increment[ok] = d[ok] / (y[ok] * (y[ok] - d[ok]))
    variance = float(np.sum(greenwood_increment * tail_area**2))
    return rmst, variance, True

def analytic_variance(
    rmst: Dict[str, float],
    rmst_variances: Dict[str, float],
    mu: float,
    sensitivity: float,
    specificity: float,
    n_roc_positive: int | None = None,
    n_roc_negative: int | None = None,
    var_mu: float = 0.0,
    comparator: str = "A",
):
    grad = delta_gradient(rmst, mu, sensitivity, specificity, comparator=comparator)
    var_u = np.array(
        [
            rmst_variances["A+"],
            rmst_variances["E+"],
            rmst_variances["A-"],
            rmst_variances["E-"],
        ]
    )
    survival_var = float(np.sum(grad[:4] ** 2 * var_u))
    assay_var = 0.0
    if n_roc_positive:
        assay_var += grad[4] ** 2 * sensitivity * (1.0 - sensitivity) / n_roc_positive
    if n_roc_negative:
        assay_var += grad[5] ** 2 * specificity * (1.0 - specificity) / n_roc_negative
    prevalence_var = grad[6] ** 2 * var_mu
    return {
        "survival": survival_var,
        "assay": assay_var,
        "prevalence": prevalence_var,
        "total": survival_var + assay_var + prevalence_var,
    }

def neyman_enrichment_fraction(
    variance_constants: Dict[str, float],
    mu: float,
    sensitivity: float,
    specificity: float,
    comparator: str = "A",
) -> float:
    if comparator.upper() == "A":
        a = mu * (1.0 - sensitivity)
        b = (1.0 - mu) * specificity
    elif comparator.upper() == "E":
        a = mu * sensitivity
        b = (1.0 - mu) * (1.0 - specificity)
    else:
        raise ValueError("Comparator must be A or E.")
    a_term = a * a * (variance_constants["A+"] + variance_constants["E+"])
    b_term = b * b * (variance_constants["A-"] + variance_constants["E-"])
    return float(np.sqrt(a_term) / (np.sqrt(a_term) + np.sqrt(b_term)))

def survival_variance_constant_for_total_n(
    variance_constants: Dict[str, float],
    enrolled_positive_fraction: float,
    mu: float,
    sensitivity: float,
    specificity: float,
    comparator: str = "A",
) -> float:
    r = float(enrolled_positive_fraction)
    if not 0 < r < 1:
        return np.inf
    if comparator.upper() == "A":
        a = mu * (1.0 - sensitivity)
        b = (1.0 - mu) * specificity
    elif comparator.upper() == "E":
        a = mu * sensitivity
        b = (1.0 - mu) * (1.0 - specificity)
    else:
        raise ValueError("Comparator must be A or E.")
    return float(
        2.0
        * (
            a * a * (variance_constants["A+"] + variance_constants["E+"]) / r
            + b * b * (variance_constants["A-"] + variance_constants["E-"]) / (1.0 - r)
        )
    )

def assay_variance_fixed_validation(
    rmst: Dict[str, float],
    mu: float,
    sensitivity: float,
    specificity: float,
    n_positive: int,
    n_negative: int,
) -> float:
    d_plus = rmst["A+"] - rmst["E+"]
    d_minus = rmst["E-"] - rmst["A-"]
    return float(
        (mu * d_plus) ** 2 * sensitivity * (1.0 - sensitivity) / n_positive
        + ((1.0 - mu) * d_minus) ** 2
        * specificity
        * (1.0 - specificity)
        / n_negative
    )

def required_n_for_power(
    delta: float,
    variance_constant: float,
    external_variance: float = 0.0,
    alpha_one_sided: float = 0.025,
    power: float = 0.80,
) -> float:
    if delta <= 0:
        return np.inf
    z = norm.ppf(1.0 - alpha_one_sided) + norm.ppf(power)
    denominator = delta * delta / (z * z) - external_variance
    if denominator <= 0:
        return np.inf
    return float(variance_constant / denominator)

def required_n_for_precision(
    half_width: float,
    variance_constant: float,
    external_variance: float = 0.0,
    alpha_two_sided: float = 0.05,
) -> float:
    z = norm.ppf(1.0 - alpha_two_sided / 2.0)
    denominator = (half_width / z) ** 2 - external_variance
    if denominator <= 0:
        return np.inf
    return float(variance_constant / denominator)

def wilson_interval(successes: int, n: int, alpha: float = 0.05):
    if n <= 0:
        return np.nan, np.nan
    z = norm.ppf(1.0 - alpha / 2.0)
    p = successes / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return float(center - half), float(center + half)

def estimate_binormal_dprime(pos_scores: np.ndarray, neg_scores: np.ndarray) -> float:
    n1, n0 = len(pos_scores), len(neg_scores)
    pooled = np.sqrt(
        ((n1 - 1) * np.var(pos_scores, ddof=1) + (n0 - 1) * np.var(neg_scores, ddof=1))
        / (n1 + n0 - 2)
    )
    return float((np.mean(pos_scores) - np.mean(neg_scores)) / pooled)

def quality_adjusted_cell_utility(
    pfs_rmst: float,
    restricted_toxicity_time: float,
    toxicity_utility: float,
) -> float:
    """Simple Q-TWiST-compatible template before a full multistate model.

    Assumes toxicity time is contained within the progression-free period.
    A toxicity utility of 1 means no penalty; 0 values toxicity time like death.
    """
    if not 0.0 <= toxicity_utility <= 1.0:
        raise ValueError("toxicity_utility must be between 0 and 1")
    if not 0 <= restricted_toxicity_time <= pfs_rmst:
        raise ValueError("Restricted toxicity time must be contained in the PFS RMST.")
    return pfs_rmst - (1.0 - toxicity_utility) * restricted_toxicity_time
