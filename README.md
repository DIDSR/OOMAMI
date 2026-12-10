<p align="center">
  <img src="docs/oomami-readme-logo.svg" width="320" alt="OOMAMI logo">
</p>

# OOMAMI

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI is a Python toolkit for simulating and evaluating complex biomarker-driven adaptive cancer treatment strategies.

## Overview

OOMAMI models adaptive therapy as three interacting components:

- **BiomarkerModel**: Describes biomarker measurements, including measurement error.
- **TreatmentModel**: Defines rules that select treatments based on observed biomarker readings.
- **StateModel**: Describes survival during a treatment interval.

OOMAMI combines these components to model how biomarker accuracy and treatment rules influence therapy outcomes under different biological assumptions and clinical scenarios.

## Install

OOMAMI requires Python 3.10 or later. From the repository root, run:

```console
python -m pip install .
```

This installs OOMAMI and its NumPy, SciPy, and Matplotlib dependencies.
For an editable development installation, use `python -m pip install -e .`.

## Example 1: one biomarker, two treatments

With `oomami` installed, this runnable example measures one binary biomarker:
a positive result keeps the patient on A; a negative result switches to E.
Synthetic Weibull curves specify survival under each treatment for each true
marker status. RMST is evaluated through 48 months in the same population for
the adaptive strategy and both treat-all comparators.

```python
from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    StratifiedSurvival, TreatmentNode, TreatmentSchema, WeibullSurvival,
    compare_strategies, evaluate,
)

tau = 48  # time (months) cutoff for RMST analysis
population = Population.binary(prevalence=0.5)

a = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(28, shape=0.7),
    "negative": WeibullSurvival.from_median(9, shape=0.7),
})
e = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(7, shape=0.7),
    "negative": WeibullSurvival.from_median(18, shape=0.7),
})

# Assemble: measurement -> binary rule -> two treatment states.
switch = TreatmentNode(BinarySwitchRule(), {
    "positive": StateNode(a),
    "negative": StateNode(e),
})
adaptive_schema = TreatmentSchema(
    MeasurementNode(BinaryBiomarker(0.8, 0.6), switch))
adaptive = evaluate(adaptive_schema, population, tau)

print(f"Adaptive RMST: {adaptive.rmst:.3f} months")
for label, model in (("A", a), ("E", e)):
    uniform = evaluate(TreatmentSchema(StateNode(model)), population, tau)
    delta = compare_strategies(adaptive, uniform).delta_rmst
    print(f"All {label}: RMST={uniform.rmst:.3f}; adaptive gain={delta:+.3f} months")

# Compare the test-positive/negative groups.
print(f"Treatment outcome RMST difference: {adaptive.pairwise()[0].delta_rmst:+.3f} months")
```

Expected output:

```text
Adaptive RMST: 22.232 months
All A: RMST=21.457; adaptive gain=+0.775 months
All E: RMST=17.898; adaptive gain=+4.334 months
Treatment outcome RMST difference: +3.082 months
```

See the [schema guide](docs/schema.md) for explicit
measurement references and multiple decisions.

An **outcome node** is a `StateNode` without a successor. Access these nodes
through `adaptive_schema.outcomes` and their analysis summaries through
`adaptive.outcomes`. Use `adaptive.compare_outcomes(...)` for RMST comparisons,
or `adaptive.survival(times, outcome="state_1")` for an outcome-specific curve.

## Plot a schema

```python
from oomami import plot
import matplotlib.pyplot as plt

ax = plot(adaptive_schema)
plt.show()
```

The diagram follows the design sketch: rectangles represent survival states,
diamonds represent biomarker measurements, and circles represent treatment
rules. Labeled arrows connect the branches from left to right. Shared nodes
are drawn once, with all incoming arrows retained.

`plot` returns a **Therapy Schema** diagram. Use `plot(adaptive_schema, ax=ax)` to embed
the diagram in an existing figure, or `details=False` for node names alone.
Save it with `ax.figure.savefig("adaptive_schema.svg", bbox_inches="tight")`.

![Adaptive treatment schema](docs/adaptive-schema.svg)

## Plot ROC curves with pragmatic effect

`roc_surface` varies one binary biomarker measurement's sensitivity and
specificity while keeping the population, survival models, and other nodes
fixed. `plot_roc` colors ROC space by the resulting **whole-strategy RMST
gain**. Red indicates gain and blue indicates loss relative to the reference.

```python
from oomami import BinaryBiomarker, MeasurementNode, roc_surface, plot_roc

surface = roc_surface(adaptive_schema, population, tau, "measurement_1")
ax = plot_roc(surface)
plt.show()

# Make one plot for every binary biomarker node in any simulation schema.
for name, node in adaptive_schema.nodes.items():
    if isinstance(node, MeasurementNode) and isinstance(node.model, BinaryBiomarker):
        surface = roc_surface(adaptive_schema, population, tau, name)
        ax = plot_roc(surface)
        ax.figure.savefig(f"{name}_roc.png", bbox_inches="tight")
```

![Biomarker ROC with pragmatic effect](docs/biomarker-roc.png)

The blue point marks the configured assay accuracy; the gold star marks the
best sampled operating point on the ROC, and the dash-dot line marks zero gain.
By default, the reference forces a positive reading at the selected node
(treat-all-A in the single-decision example). Choose `comparator="negative"`,
`comparator="best_uniform"`, or supply an `AnalysisResult` for a fixed comparison
strategy evaluated on the same population and horizon. For later decisions,
the gain includes earlier routing and survival and uses the baseline population.

The default curve is an **assumed equal-variance binormal ROC** through the
configured operating point. A single sensitivity/specificity pair does not
identify an empirical ROC. Supply measured points with `roc=(fpr, tpr)`;
at boundary accuracies (0 or 1), supplied points are needed to draw a curve.
See the [plotting API](docs/api/plotting.rst) for details.

To see how changing this biomarker's accuracy improves or worsens the current
strategy, use `plot_roc_change` with the same surface:

```python
from oomami import plot_roc_change

ax = plot_roc_change(surface)
plt.show()
```

This plot uses `PuOr_r`: orange indicates improvement and purple indicates
loss relative to the current sensitivity and specificity. The current point
is always at zero change, shown in white. Its background is
`RMST(strategy at plotted accuracy) - RMST(strategy at current accuracy)`;
the fixed-treatment comparator cancels. Only the selected biomarker's accuracy
changes, and the effect is measured over the whole baseline population.

![Change in pragmatic effect relative to current biomarker accuracy](docs/biomarker-roc-change.png)

## Example 2: many biomarkers and many treatments

This adaptive therapy example uses an unbalanced tree to model heterogeneous
therapy paths. Patients with a positive first biomarker result proceed through
three binary biomarker decisions, while those with a negative first result stop
after two. The branches give four and two treatment outcomes, respectively,
for six outcomes in total. `marker_1` routes patients to `marker_2` or
`marker_3`, and `marker_2` routes patients to `marker_3` or `marker_4`.
`measurement_3` and `measurement_5` both test `marker_3` at different points
on separate paths. The population includes all 16 joint configurations, with
biomarker-positive prevalences of 30%, 40%, 50%, and 60% for `marker_1` through
`marker_4`, respectively. True biomarker statuses are assumed independent;
each configuration's weight is the product of its status probabilities.

The biomarkers have different hypothetical continuous score distributions.
Ground-truth negatives have mean 0 and standard deviation 1; ground-truth
positives have marker-specific means and standard deviations. Classifying scores
above a threshold as positive gives both the ROC and its current operating point.
Unequal positive and negative variances produce asymmetric ROC curves.

Run from the repository root to regenerate the SVG shown below:

```python
from itertools import product
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    StratifiedSurvival, Stratum, TreatmentNode, TreatmentSchema, WeibullSurvival,
    compare_strategies, evaluate, plot,
)

tau = 48
# Hypothetical scores: negative N(0, 1), positive N(mean, sd**2).
# Each tuple supplies (target AUC, positive SD, current score threshold).
roc_parameters = {
    "marker_1": (0.90, 1.0, 1.0),
    "marker_2": (0.94, 0.75, 1.2),
    "marker_3": (0.88, 0.65, 0.9),
    "marker_4": (0.82, 1.6, 0.6),
}
# AUC = Phi(mean / sqrt(1 + sd**2)); solve for the positive mean.
score_parameters = {
    marker: (float(norm.ppf(auc) * np.sqrt(1 + sd**2)), sd, threshold)
    for marker, (auc, sd, threshold) in roc_parameters.items()
}
assay_by_marker, roc_by_marker = {}, {}
for marker, (mean, sd, threshold) in score_parameters.items():
    sensitivity = float(norm.sf((threshold - mean) / sd))
    specificity = float(norm.cdf(threshold))
    assay_by_marker[marker] = BinaryBiomarker(sensitivity, specificity, marker=marker)
    # Sample the unequal-variance ROC, including its configured operating point.
    fpr = np.unique(np.r_[0., norm.cdf(np.linspace(-8, 8, 2001)),
                          1 - specificity, 1.])
    tpr = norm.sf((norm.isf(fpr) - mean) / sd)
    roc_by_marker[marker] = (fpr, tpr)

# Observed results on the route select the next biomarker.
marker_by_path = {
    (): "marker_1",
    (True,): "marker_2",
    (True, True): "marker_3",
    (True, False): "marker_4",
    (False,): "marker_3",
}
markers = tuple(dict.fromkeys(marker_by_path.values()))
prevalence_by_marker = {
    "marker_1": 0.30,
    "marker_2": 0.40,
    "marker_3": 0.50,
    "marker_4": 0.60,
}
population = Population(tuple(
    Stratum(float(np.prod([
        prevalence_by_marker[m] if value else 1 - prevalence_by_marker[m]
        for m, value in zip(markers, statuses)
    ])), dict(zip(markers, statuses)))
    for statuses in product((True, False), repeat=len(markers))
))

def branch(profile=()):
    if profile not in marker_by_path:
        # Treatment benefit depends only on biomarkers measured on this route.
        tested = [(marker_by_path[profile[:i]], value)
                  for i, value in enumerate(profile)]
        return StateNode(StratifiedSurvival({
            s.name: WeibullSurvival.from_median(
                10 + 6 * sum(s.biomarkers[m] == value for m, value in tested),
                shape=0.7,
            )
            for s in population.strata
        }))
    return MeasurementNode(
        assay_by_marker[marker_by_path[profile]],
        TreatmentNode(BinarySwitchRule(), {
            "positive": branch(profile + (True,)),
            "negative": branch(profile + (False,)),
        }),
    )

platform_schema = TreatmentSchema(branch())
result = evaluate(platform_schema, population, tau)
uniforms = [evaluate(TreatmentSchema(node), population, tau)
            for node in platform_schema.outcomes.values()]
best_uniform = max(uniforms, key=lambda r: r.rmst)
print(f"Treatment outcomes: {len(result.outcomes)}")
print(f"Schema RMST: {result.rmst:.3f} months")
print(f"Gain vs best uniform: {compare_strategies(result, best_uniform).delta_rmst:+.3f} months")

ax = plot(platform_schema, figsize=(16, 10))
ax.figure.savefig("docs/platform-therapy-schema.svg", bbox_inches="tight")
plt.show()
```

Expected output:

```text
Treatment outcomes: 6
Schema RMST: 24.542 months
Gain vs best uniform: +1.529 months
```

![Unbalanced therapy schema with four biomarkers, marker_3 measured at different points on separate paths, and six treatment outcomes](docs/platform-therapy-schema.svg)

### Different ROC shapes and accuracy levels

All four AUCs lie between 0.80 and 0.95: `marker_1` is 0.90, `marker_2` is
0.94, `marker_3` is 0.88, and `marker_4` is 0.82. Positive and negative score
variances are equal only for `marker_1`. `marker_3` uses the same assay
distribution at both of its measurement nodes.

The following overlay shows all four curves and marks their current operating
points with open circles. These are modeled score-threshold ROCs; they are
supplied explicitly to `roc_surface` in the comparison below.

```python
fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
for marker, (mean, sd, threshold) in score_parameters.items():
    fpr, tpr = roc_by_marker[marker]
    # P(positive score > negative score) for independent normal draws.
    auc = float(norm.cdf(mean / np.sqrt(1 + sd**2)))
    line, = ax.plot(fpr, tpr, lw=2,
                    label=f"{marker}: AUC {auc:.3f}, positive SD {sd:g}")
    assay = assay_by_marker[marker]
    ax.plot(1 - assay.specificity, assay.sensitivity, "o", ms=7,
            mfc="white", mec=line.get_color(), mew=1.5)
ax.plot([0, 1], [0, 1], "--", color="0.6", lw=1)
ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="False positive rate (1 - specificity)",
       ylabel="True positive rate (sensitivity)",
       title="Example 2: distinct score distributions and ROC curves")
ax.set_aspect("equal", adjustable="box")
ax.legend(loc="lower right", fontsize=9)
fig.savefig("docs/platform-biomarker-rocs.png", dpi=160, bbox_inches="tight")
plt.show()
```

![Four distinct biomarker ROCs with AUCs between 0.80 and 0.95 and open circles marking current operating points](docs/platform-biomarker-rocs.png)

### Pragmatic effect change along each ROC

Compare `marker_2` at `measurement_2` with `marker_4` at `measurement_4` by
moving each assay's score threshold along its own ROC. Sensitivity and
specificity change together; all other simulation inputs stay fixed.
The selected biomarkers have prevalences of 40% and 60%. Prevalence changes
the population outcome weights and zero-change contour slopes; each assay's
score distributions still determine its ROC shape.

The two panels show each ROC on its pragmatic-effect change surface, using
the same `PuOr_r` color scale in months. Follow the ROC to see the change
in whole-strategy pragmatic effect as the threshold moves.
Current is zero, marked by a white circle; the gold star marks the best
sampled threshold on that ROC. Increasing the false-positive rate corresponds
to lowering the score threshold.

Run this after the Example 2 code to regenerate the comparison:

```python
from oomami import roc_surface, plot_roc_change

surfaces = [roc_surface(platform_schema, population, tau, name,
                        roc=roc_by_marker[platform_schema.nodes[name].model.marker])
            for name in ("measurement_2", "measurement_4")]
# The effect is affine, so its extrema over ROC space occur at the corners.
corners = ((0, 0), (0, 1), (1, 0), (1, 1))
limit = max(abs(float(s.pragmatic_effect_change(fp, tp)))
            for s in surfaces for fp, tp in corners)

fig, axes = plt.subplots(1, 2, figsize=(13, 6), constrained_layout=True)
for ax, surface in zip(axes, surfaces):
    plot_roc_change(surface, ax=ax, colorbar=False)
    for line in ax.lines:
        if line.get_label() == "Supplied ROC":
            line.set_label("Unequal-variance binormal ROC")
        if line.get_label().startswith("Current"):
            line.set_zorder(6)  # Keep Current visible when the optimum is nearby.
    ax.legend(loc="lower right", fontsize=8)
    mesh = ax.collections[0]
    mesh.set_clim(-limit, limit)
    ax.set_title(f"{surface.measurement} ({surface.marker})\n"
                 f"Prevalence {prevalence_by_marker[surface.marker]:.0%}; tau = {tau:g} months")

bar = fig.colorbar(mesh, ax=list(axes), shrink=0.85, pad=0.03)
bar.set_label("Change in whole-strategy pragmatic effect vs current (months)")
fig.savefig("docs/platform-biomarker-roc-change.png", dpi=160, bbox_inches="tight")
plt.show()
```

![Two biomarker ROC surfaces showing pragmatic effect change from Current on a shared purple-orange scale](docs/platform-biomarker-roc-change.png)

## Disclaimer regarding Regulatory Science Tools
The enclosed tool is part of the [Catalog of Regulatory Science Tools](https://cdrh-rst.fda.gov/), which provides a peer-reviewed resource for stakeholders to use where standards and qualified Medical Device Development Tools (MDDTs) do not yet exist. These tools do not replace FDA-recognized standards or MDDTs. This catalog collates a variety of regulatory science tools that the FDA's Center for Devices and Radiological Health's (CDRH) Office of Science and Engineering Labs (OSEL) developed. These tools use the most innovative science to support medical device development and patient access to safe and effective medical devices. If you are considering using a tool from this catalog in your marketing submissions, note that these tools have not been qualified as [Medical Device Development Tools](https://www.fda.gov/medical-devices/medical-device-development-tools-mddt) and the FDA has not evaluated the suitability of these tools within any specific context of use. You may [request feedback or meetings for medical device submissions](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/requests-feedback-and-meetings-medical-device-submissions-q-submission-program) as part of the Q-Submission Program.
For more information about the Catalog of Regulatory Science Tools, email [RST_CDRH@fda.hhs.gov](mailto:RST_CDRH@fda.hhs.gov).
