<p align="center">
  <img src="docs/oomami-readme-logo.svg" width="320" alt="OOMAMI logo">
</p>

# OOMAMI

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI is a Python toolkit for simulating and evaluating complex biomarker-driven adaptive cancer treatment strategies. It helps answer a practical question: given an imperfect biomarker and a therapy that adapts to it, what is the *pragmatic* effect on patient outcomes?

## Overview

OOMAMI models adaptive therapy as three interacting components:

- **StateNode**: Models tumor state evolves over time under treatment.
- **MeasurementNode**: Models observable markers generated from the latent tumor state, including measurement noise and bias.
- **TreatmentNode**: Models treatment rules that map observed biomarkers to treatment decisions.

By separating these pieces, OOMAMI lets you explore how biomarker quality and decision rules influence outcomes across a range of biological assumptions and clinical scenarios.

## Example: one biomarker, two treatments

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

tau = 48  # months
population = Population.binary(prevalence=0.5)
a = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(28, shape=0.7),
    "negative": WeibullSurvival.from_median(9, shape=0.7),
})
e = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(7, shape=0.7),
    "negative": WeibullSurvival.from_median(18, shape=0.7),
})

# Assemble: measurement -> binary rule -> A or E.
leaf_a, leaf_e = StateNode("A", a), StateNode("E", e)
rule = BinarySwitchRule("assay", positive="A", negative="E")
switch = TreatmentNode("switch", rule, {"A": leaf_a, "E": leaf_e})
assay = MeasurementNode("assay", BinaryBiomarker("marker", 0.8, 0.6), switch)
adaptive = evaluate(TreatmentSchema(assay, name="adaptive"), population, tau)
all_a = evaluate(TreatmentSchema(leaf_a, name="all-A"), population, tau)
all_e = evaluate(TreatmentSchema(leaf_e, name="all-E"), population, tau)

for result in (adaptive, all_a, all_e):
    print(f"{result.name} RMST: {result.rmst:.3f} months")
for comparator in (all_a, all_e):
    delta = compare_strategies(adaptive, comparator).delta_rmst
    print(f"Adaptive - {comparator.name}: {delta:+.3f} months")
print(f"Adaptive - best uniform: {adaptive.rmst - max(all_a.rmst, all_e.rmst):+.3f} months")

# Descriptive contrast between the selected test-positive/negative groups.
print(f"A leaf - E leaf: {adaptive.compare_leaves('A', 'E').delta_rmst:+.3f} months")
```

Expected output:

```text
adaptive RMST: 22.232 months
all-A RMST: 21.457 months
all-E RMST: 17.898 months
Adaptive - all-A: +0.775 months
Adaptive - all-E: +4.334 months
Adaptive - best uniform: +0.775 months
A leaf - E leaf: +3.082 months
```

## Status

Research prototype. The `oomami` package in `src/` supports acyclic schemas of
survival segments, biomarker measurements, and binary treatment rules, including
multiple decisions and leaf-to-leaf RMST comparisons. The earlier notebook port
is retained in `src-adaptmark/`.

Install with `python -m pip install -e .`. See the
[schema guide](docs/schema.md) for the model interfaces, time conventions,
notebook adapter, and RMST comparison definitions. Run
`python tests/simple_adaptive_therapy.py` for the simplest example: one assay,
one binary switching rule, and adaptive-versus-treat-all RMST comparisons using
synthetic Weibull curves. The larger five-leaf example and regression tests are
in `tests/test_schema.py`. Evolving biological states and POMDP methods remain
future work.
