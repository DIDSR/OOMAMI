"""Plotting functions ported from the supplied presentation notebook."""
from __future__ import annotations
import numpy as np
from matplotlib.lines import Line2D
from scipy.stats import norm
from .models import curve_median
from .survival import kaplan_meier, km_median
RED, GREEN, PURPLE, BLUE, GREY = "crimson", "seagreen", "rebeccapurple", "steelblue", "0.45"

def add_curve_label(
    ax,
    x: float,
    time: np.ndarray,
    survival: np.ndarray,
    text: str,
    color: str,
    y_offset: float = 0.0,
) -> None:
    """Place a text label beside a survival curve at a selected time."""
    y = float(np.interp(x, time, survival))

    ax.annotate(
        text,
        xy=(x, y),
        xytext=(4, y_offset),
        textcoords="offset points",
        color=color,
        fontsize=11,
        fontweight="bold",
        ha="left",
        va="center",
        bbox={
            "facecolor": "white",
            "edgecolor": "none",
            "alpha": 0.70,
            "pad": 1.0,
        },
    )

def draw_km(ax, times, color, events=None, alpha=0.16, show_censor_ticks=True):
    t_step, survival, lower, upper = kaplan_meier(times, events)
    ax.step(t_step, survival, where="post", color=color, lw=1.7, zorder=3)
    ax.fill_between(t_step, lower, upper, step="post", color=color, alpha=alpha, lw=0, zorder=2)
    if show_censor_ticks and events is not None:
        censored_times = np.asarray(times)[~np.asarray(events, dtype=bool)]
        if censored_times.size:
            ax.plot(
                censored_times, np.interp(censored_times, t_step, survival),
                "|", color=color, ms=5, mew=0.9, ls="none", zorder=4,
            )
    return km_median(t_step, survival)

def _target_median(scenario, key):
    return curve_median(scenario["t"], scenario[key])

def plot_km_panels(
    scenario,
    cohort,
    ax_A,
    ax_E,
    n,
    title_A="(a) Regimen A - from MONARCH 2",
    title_E="(b) Regimen E - simulated alternative",
):
    """Draw the paired Regimen A/E panels used repeatedly in the presentation."""
    results = {}
    specs = {
        "A": [
            ("A+", GREEN, "A_plus", "S_A_plus", cohort["n_positive"]),
            ("A−", PURPLE, "A_minus", "S_A_minus", cohort["n_negative"]),
            ("all patients", RED, "A_all", "S_A_data", n),
        ],
        "E": [
            ("E+", GREEN, "E_plus", "S_E_plus", cohort["n_positive"]),
            ("E−", PURPLE, "E_minus", "S_E_minus", cohort["n_negative"]),
            ("all patients", RED, "E_all", "S_E_data", n),
        ],
    }

    for regimen, ax in (("A", ax_A), ("E", ax_E)):
        legend_handles = []
        for label, color, key, curve_key, group_n in specs[regimen]:
            median = draw_km(
                ax,
                cohort[f"time_{key}"],
                color,
                events=cohort[f"event_{key}"],
            )
            results[key] = median
            target = _target_median(scenario, curve_key)
            legend_handles.append(
                Line2D([], [], color=color, lw=1.7,
                       label=f"{label}  n={group_n}, med {target:.1f}")
            )
        ax.legend(handles=legend_handles, fontsize=8.0, loc="upper right", frameon=False)
        ax.set(xlim=(0, scenario["horizon"]), ylim=(0, 1), xlabel="Months", ylabel="PFS")

    ax_A.set_title(title_A, loc="left", fontsize=10.5)
    ax_E.set_title(title_E, loc="left", fontsize=10.5)
    return results

def plot_roc_surface(
    gain_result,
    ax,
    show_youden=True,
    resolution=420,
    show_star=True,
    gain_key="gain",
):
    false_positive = np.linspace(1e-4, 1 - 1e-4, resolution)
    FP, TP = np.meshgrid(false_positive, false_positive)
    utility = gain_result[gain_key](TP, FP)
    limit = np.abs(utility).max()
    mesh = ax.pcolormesh(
        FP, TP, utility, cmap="RdBu_r", vmin=-limit, vmax=limit,
        shading="auto", zorder=1,
    )
    if utility.min() < 0 < utility.max():
        ax.contour(FP, TP, utility, levels=[0], colors="black", linewidths=2.0,
                   linestyles="-.", zorder=3)
    ax.plot([0, 1], [0, 1], color="0.60", lw=0.9, ls=(0, (3, 3)), zorder=2)

    thresholds = np.linspace(-5, 5, 4000)
    roc_x = norm.cdf(-thresholds)
    roc_y = norm.cdf(gain_result["d_prime"] - thresholds)
    ax.plot(roc_x, roc_y, color="black", lw=2.6, zorder=4)

    if show_star:
        ax.plot(
            [1 - gain_result["zeta_opt"]], [gain_result["eta_opt"]],
            marker="*", ms=21, mfc="gold", mec="black", mew=1.4,
            zorder=6, clip_on=False,
        )
    if show_youden:
        ax.plot(
            [1 - gain_result["zeta_youden"]], [gain_result["eta_youden"]],
            marker="o", ms=8, mfc="white", mec="black", mew=1.3, zorder=6,
        )

    ax.set(xlim=(0, 1), ylim=(0, 1),
           xlabel=r"false positive rate  $1-\zeta$",
           ylabel=r"true positive rate  $\eta$")
    return mesh
