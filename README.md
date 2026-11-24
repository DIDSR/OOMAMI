<p align="center">
  <img src="docs/oomami-readme-logo.svg" width="320" alt="OOMAMI logo">
</p>

# OOMAMI

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI is a Python toolkit for simulating and evaluating complex biomarker-driven adaptive cancer treatment strategies.

## Overview

OOMAMI models adaptive therapy as three interacting components:

- **StateNode**: Models how tumor state evolves over time under treatment.
- **MeasurementNode**: Models measurement of a biomarker, including measurement noise and bias.
- **TreatmentNode**: Models treatment rules that describe how observed biomarkers map to specific thearpies.

By separating these components, OOMAMI models how biomarker quality and decision rules influence outcomes across a range of biological assumptions and clinical scenarios.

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

## Example 2: many biomarkers and many treatments

This adaptive therapy example branches at three successive binary
biomarker decisions, giving eight treatment outcomes.

Run from the repository root to regenerate the SVG shown below:

```python
from itertools import product
import matplotlib.pyplot as plt
from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    StratifiedSurvival, Stratum, TreatmentNode, TreatmentSchema, WeibullSurvival,
    compare_strategies, evaluate, plot,
)

tau = 48
markers = tuple(f"marker_{i + 1}" for i in range(3))
population = Population(tuple(
    Stratum(1 / 8, dict(zip(markers, statuses)))
    for statuses in product((True, False), repeat=3)
))

def branch(depth=0, profile=()):
    if depth == len(markers):
        return StateNode(StratifiedSurvival({
            s.name: WeibullSurvival.from_median(
                10 + 6 * sum(s.biomarkers[m] == value for m, value in zip(markers, profile)),
                shape=0.7,
            )
            for s in population.strata
        }))
    return MeasurementNode(
        BinaryBiomarker(0.85, 0.8, marker=markers[depth]),
        TreatmentNode(BinarySwitchRule(), {
            "positive": branch(depth + 1, profile + (True,)),
            "negative": branch(depth + 1, profile + (False,)),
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
Treatment outcomes: 8
Schema RMST: 26.089 months
Gain vs best uniform: +3.114 months
```

![Three-level therapy schema with eight treatment outcomes](docs/platform-therapy-schema.svg)

## Status

Draft. In preparation for RST submission.

TODO:
* More examples of multi-phase therapies where one state follows another (e.g., how to model therapy switching?).
* Add visualization (e.g., outcome metric on ROC).
* Submit a JOSS paper (March 2027).
