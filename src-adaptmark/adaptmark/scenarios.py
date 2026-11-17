"""Scenarios functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from .models import scale_from_median, weibull_survival

def build_scenario(
    mu,
    shape_A,
    scale_A,
    median_A_plus,
    median_E_population,
    median_E_plus,
    horizon,
    shape_E=None,
    n_grid=20_000,
):
    """Build fixed subgroup curves at decomposition prevalence ``mu``.

    Here ``mu`` is the decomposition prevalence, mu_d. It is used once to
    recover the residual biomarker-negative curves from the aggregate curves.
    Changing a later target-population prevalence must not call this function
    again, because doing so would redefine the subgroup curves.
    """
    mu = float(mu)
    if not 0.0 < mu < 1.0:
        raise ValueError("The decomposition prevalence mu must be strictly between 0 and 1.")

    shape_E = shape_A if shape_E is None else shape_E
    t_grid = np.linspace(1e-6, horizon, n_grid)

    scenario = {
        "t": t_grid,
        "mu": mu,  # backward-compatible alias for mu_decomposition
        "mu_decomposition": mu,
        "shape_A": shape_A,
        "shape_E": shape_E,
        "horizon": horizon,
    }
    scenario["S_A_data"] = weibull_survival(t_grid, shape_A, scale_A)
    scenario["S_A_historical"] = scenario["S_A_data"]
    scenario["S_A_plus"] = weibull_survival(
        t_grid, shape_A, scale_from_median(median_A_plus, shape_A)
    )
    scenario["S_A_minus"] = (
        scenario["S_A_data"] - mu * scenario["S_A_plus"]
    ) / (1 - mu)

    scenario["S_E_data"] = weibull_survival(
        t_grid, shape_E, scale_from_median(median_E_population, shape_E)
    )
    scenario["S_E_reference"] = scenario["S_E_data"]
    scenario["S_E_plus"] = weibull_survival(
        t_grid, shape_E, scale_from_median(median_E_plus, shape_E)
    )
    scenario["S_E_minus"] = (
        scenario["S_E_data"] - mu * scenario["S_E_plus"]
    ) / (1 - mu)

    scenario["valid"] = {
        key: bool(
            scenario[key].min() > -1e-9
            and np.all(np.diff(scenario[key]) <= 1e-9)
        )
        for key in ("S_A_minus", "S_E_minus")
    }
    return scenario

def target_population_survival_curves(scenario, mu_target):
    """Construct uniform-treatment curves in the selected target population.

    The four subgroup curves remain fixed. Only their target-population weights
    change. These modeled target curves are distinct from the historical
    aggregate curve ``S_A_data`` used for decomposition.
    """
    mu_target = float(mu_target)
    if not 0.0 <= mu_target <= 1.0:
        raise ValueError("mu_target must be between 0 and 1.")

    s_all_A = (
        mu_target * scenario["S_A_plus"]
        + (1.0 - mu_target) * scenario["S_A_minus"]
    )
    s_all_E = (
        mu_target * scenario["S_E_plus"]
        + (1.0 - mu_target) * scenario["S_E_minus"]
    )
    return {
        "mu_target": mu_target,
        "S_all_A": s_all_A,
        "S_all_E": s_all_E,
    }

def adaptive_survival_curve(scenario, sensitivity, specificity, mu_target):
    """Overall survival under positive->A and negative->E routing."""
    mu_target = float(mu_target)
    sensitivity = float(sensitivity)
    specificity = float(specificity)
    if not 0.0 <= mu_target <= 1.0:
        raise ValueError("mu_target must be between 0 and 1.")
    if not 0.0 <= sensitivity <= 1.0 or not 0.0 <= specificity <= 1.0:
        raise ValueError("sensitivity and specificity must be between 0 and 1.")

    return (
        mu_target
        * (
            sensitivity * scenario["S_A_plus"]
            + (1.0 - sensitivity) * scenario["S_E_plus"]
        )
        + (1.0 - mu_target)
        * (
            (1.0 - specificity) * scenario["S_A_minus"]
            + specificity * scenario["S_E_minus"]
        )
    )

def maximum_admissible_prevalence(
    shape_A,
    scale_A,
    median_A_plus,
    median_E_population,
    median_E_plus,
    horizon,
    shape_E=None,
    tolerance=1e-4,
):
    """Largest prevalence for which both residual curves remain valid."""
    def valid(mu):
        scenario = build_scenario(
            mu, shape_A, scale_A, median_A_plus,
            median_E_population, median_E_plus,
            horizon, shape_E, n_grid=4000,
        )
        return all(scenario["valid"].values())

    low, high = 1e-3, 0.999
    if valid(high):
        return high
    if not valid(low):
        return np.nan
    while high - low > tolerance:
        midpoint = 0.5 * (low + high)
        if valid(midpoint):
            low = midpoint
        else:
            high = midpoint
    return low
