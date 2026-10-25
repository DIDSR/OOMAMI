"""Assay functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from scipy.stats import norm
from .survival import rmst_from_curve
from .scenarios import adaptive_survival_curve

def roc_gain(
    scenario,
    tau,
    sensitivity,
    specificity,
    d_prime=None,
    n_grid=6001,
    mu_target=None,
):
    """RMST utility for fixed subgroup curves in a selected target population.

    ``mu_target`` changes only target-population weights. The historical
    decomposition and all four subgroup curves remain fixed. The returned
    ``gain`` callable is retained as an alias for gain versus target-population
    treat-all-A; gains versus treat-all-E and the better uniform policy are also
    returned explicitly.
    """
    t = scenario["t"]
    u_A_plus = rmst_from_curve(t, scenario["S_A_plus"], tau)
    u_A_minus = rmst_from_curve(t, scenario["S_A_minus"], tau)
    u_E_plus = rmst_from_curve(t, scenario["S_E_plus"], tau)
    u_E_minus = rmst_from_curve(t, scenario["S_E_minus"], tau)

    d_minus = u_E_minus - u_A_minus
    d_plus = u_A_plus - u_E_plus

    mu_target_value = (
        float(scenario.get("mu_decomposition", scenario["mu"]))
        if mu_target is None
        else float(mu_target)
    )
    if not 0.0 <= mu_target_value <= 1.0:
        raise ValueError("mu_target must be between 0 and 1.")

    rmst_all_A = mu_target_value * u_A_plus + (1.0 - mu_target_value) * u_A_minus
    rmst_all_E = mu_target_value * u_E_plus + (1.0 - mu_target_value) * u_E_minus
    rmst_best_uniform = max(rmst_all_A, rmst_all_E)
    best_uniform_regimen = "A" if rmst_all_A >= rmst_all_E else "E"

    def rmst_strategy(true_positive_rate, false_positive_rate):
        return (
            mu_target_value
            * (
                true_positive_rate * u_A_plus
                + (1.0 - true_positive_rate) * u_E_plus
            )
            + (1.0 - mu_target_value)
            * (
                false_positive_rate * u_A_minus
                + (1.0 - false_positive_rate) * u_E_minus
            )
        )

    def gain_vs_A(true_positive_rate, false_positive_rate):
        return rmst_strategy(true_positive_rate, false_positive_rate) - rmst_all_A

    def gain_vs_E(true_positive_rate, false_positive_rate):
        return rmst_strategy(true_positive_rate, false_positive_rate) - rmst_all_E

    def gain_vs_best_uniform(true_positive_rate, false_positive_rate):
        return rmst_strategy(true_positive_rate, false_positive_rate) - rmst_best_uniform

    if d_prime is None:
        d_prime = norm.ppf(sensitivity) + norm.ppf(specificity)

    # Include the two exact ROC endpoints. They correspond to uniform policies:
    # threshold=-inf -> everyone test-positive -> treat-all-A;
    # threshold=+inf -> everyone test-negative -> treat-all-E.
    finite_thresholds = np.linspace(-6.0, 6.0, n_grid)
    thresholds = np.concatenate(([-np.inf], finite_thresholds, [np.inf]))
    false_positive_rate = norm.cdf(-thresholds)
    true_positive_rate = norm.cdf(d_prime - thresholds)
    strategy_values = rmst_strategy(true_positive_rate, false_positive_rate)
    optimum_index = int(np.argmax(strategy_values))

    if optimum_index == 0:
        optimum_policy = "treat-all-A boundary"
    elif optimum_index == len(thresholds) - 1:
        optimum_policy = "treat-all-E boundary"
    else:
        optimum_policy = "interior biomarker threshold"

    youden_threshold = d_prime / 2.0
    fpr_youden = norm.cdf(-youden_threshold)
    tpr_youden = norm.cdf(d_prime - youden_threshold)

    eta_opt = float(true_positive_rate[optimum_index])
    fpr_opt = float(false_positive_rate[optimum_index])
    eta_stated = float(sensitivity)
    fpr_stated = float(1.0 - specificity)

    return {
        "tau": tau,
        "mu_target": mu_target_value,
        "d_minus": d_minus,
        "d_plus": d_plus,
        "rmst_A_plus": u_A_plus,
        "rmst_A_minus": u_A_minus,
        "rmst_E_plus": u_E_plus,
        "rmst_E_minus": u_E_minus,
        "rmst_all_A": rmst_all_A,
        "rmst_all_E": rmst_all_E,
        "rmst_best_uniform": rmst_best_uniform,
        "best_uniform_regimen": best_uniform_regimen,
        "rmst_strategy": rmst_strategy,
        "gain": gain_vs_A,  # backward-compatible alias
        "gain_vs_A": gain_vs_A,
        "gain_vs_E": gain_vs_E,
        "gain_vs_best_uniform": gain_vs_best_uniform,
        "d_prime": d_prime,
        "auc": float(norm.cdf(d_prime / np.sqrt(2))),
        "interior": 0 < optimum_index < len(thresholds) - 1,
        "optimum_policy": optimum_policy,
        "threshold_opt": float(thresholds[optimum_index]),
        "eta_opt": eta_opt,
        "zeta_opt": float(1.0 - fpr_opt),
        "rmst_opt": float(strategy_values[optimum_index]),
        "gain_opt": float(gain_vs_A(eta_opt, fpr_opt)),
        "gain_opt_vs_A": float(gain_vs_A(eta_opt, fpr_opt)),
        "gain_opt_vs_E": float(gain_vs_E(eta_opt, fpr_opt)),
        "gain_opt_vs_best_uniform": float(gain_vs_best_uniform(eta_opt, fpr_opt)),
        "eta_youden": float(tpr_youden),
        "zeta_youden": float(1.0 - fpr_youden),
        "gain_youden": float(gain_vs_A(tpr_youden, fpr_youden)),
        "gain_youden_vs_A": float(gain_vs_A(tpr_youden, fpr_youden)),
        "gain_youden_vs_E": float(gain_vs_E(tpr_youden, fpr_youden)),
        "gain_youden_vs_best_uniform": float(
            gain_vs_best_uniform(tpr_youden, fpr_youden)
        ),
        "gain_stated": float(gain_vs_A(eta_stated, fpr_stated)),
        "gain_stated_vs_A": float(gain_vs_A(eta_stated, fpr_stated)),
        "gain_stated_vs_E": float(gain_vs_E(eta_stated, fpr_stated)),
        "gain_stated_vs_best_uniform": float(
            gain_vs_best_uniform(eta_stated, fpr_stated)
        ),
    }

def predictive_values(mu, sensitivity, specificity):
    mu = float(mu)
    sensitivity = float(sensitivity)
    specificity = float(specificity)
    p_positive = mu * sensitivity + (1.0 - mu) * (1.0 - specificity)
    ppv = mu * sensitivity / p_positive if p_positive > 0 else np.nan
    npv = (
        (1.0 - mu) * specificity / (1.0 - p_positive)
        if p_positive < 1
        else np.nan
    )
    return p_positive, ppv, npv

def effective_survival_curves(scenario, sensitivity, specificity, mu_target=None):
    """Conditional test-result curves and the overall routing-strategy curve.

    The overall curve is calculated directly from the four routing groups, so
    it remains well defined even at a degenerate all-positive or all-negative
    assay threshold.
    """
    mu = (
        scenario.get("mu_decomposition", scenario["mu"])
        if mu_target is None
        else float(mu_target)
    )
    p_positive, ppv, npv = predictive_values(mu, sensitivity, specificity)

    if np.isfinite(ppv):
        s_test_positive = (
            ppv * scenario["S_A_plus"]
            + (1.0 - ppv) * scenario["S_A_minus"]
        )
    else:
        s_test_positive = np.full_like(scenario["t"], np.nan, dtype=float)

    if np.isfinite(npv):
        s_test_negative = (
            (1.0 - npv) * scenario["S_E_plus"]
            + npv * scenario["S_E_minus"]
        )
    else:
        s_test_negative = np.full_like(scenario["t"], np.nan, dtype=float)

    s_adaptive = adaptive_survival_curve(
        scenario, sensitivity, specificity, mu_target=mu
    )
    return s_test_positive, s_test_negative, s_adaptive, p_positive, ppv, npv
