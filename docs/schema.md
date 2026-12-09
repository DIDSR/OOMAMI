# Composable treatment schemas

The new package lives in `src/oomami`. The earlier notebook port remains in
`src-adaptmark/adaptmark`. Start with `python tests/simple_adaptive_therapy.py`
for a short, standalone example assembling one assay, one binary rule, and two
treatment outcomes, then comparing adaptive RMST with treat-all A and E.
The three model interfaces follow the supplied design:

| Interface | First implementations | Responsibility |
| --- | --- | --- |
| `StateModel` | `WeibullSurvival`, `StratifiedSurvival`, `TabulatedSurvival` | Conditional survival during a specified interval |
| `BiomarkerModel` | `BinaryBiomarker` | Probabilities of observed results given latent stratum and previous observations |
| `TreatmentModel` | `BinarySwitchRule` | Select a named branch using observed measurements |

Models describe behavior. Nodes connect those models into a schema:

- `StateNode(model, next=None, name=None)` is a survival segment. Without `next`, it is a treatment outcome node.
- `MeasurementNode(model, next, name=None)` records a reading and continues.
- `TreatmentNode(model, branches, name=None)` chooses one outgoing branch.
- `TreatmentSchema(root, name=...)` validates the connected graph.

Consecutive measurement nodes permit multiple biomarkers before one decision.
Any branch can continue through more state, measurement, and treatment nodes.
The same node object can be shared by several branches, permitting an acyclic
graph as well as a tree. Node names are unique within a schema. Validation rejects
cycles, missing branches, rules that reference an unread measurement, and
overlapping or missing state intervals.

## Optional node names

Constructors take the model first and accept an optional, keyword-only `name=`.
If omitted, each schema assigns readable names: `state_1`, `state_2`,
`measurement_1`, `rule_1`, etc. It reserves every explicit name before
assigning defaults, including explicit names on nodes visited later. Duplicate
explicit names are rejected. The same shared node receives one name.

```python
from oomami import StateNode, TreatmentSchema, WeibullSurvival

outcome = StateNode(WeibullSurvival(0.7, 20))
schema = TreatmentSchema(outcome)
print(schema.name_of(outcome))  # state_1
named_outcome = StateNode(WeibullSurvival(0.7, 20), name="Treatment A")
```

Schemas own named copies and do not mutate input nodes: `outcome.name` above stays
`None`, while `schema.root.name` is `state_1`. This permits independent naming
when reusing definitions in different schemas. Use `schema.name_of(node)` for
result lookups with an original node, or inspect `schema.nodes`/`schema.outcomes`.
Generated names depend on graph traversal order, so use explicit names when
you need an identifier to remain stable across changes to the graph.

`BinarySwitchRule()` uses the most recent measurement on each route, so a
simple schema does not need explicit names or string references. To reuse an
earlier reading, name that measurement and pass its name to the rule.

Marker and stratum names are optional as well. `BinaryBiomarker(0.8, 0.6)`
takes sensitivity and specificity first and uses `marker_1`, matching
`Population.binary(0.5)`. To select a different latent marker, pass the same
`marker="HER2"` to the assay and `Population.binary`. A measurement node's name identifies
its observed reading; its model's `marker` selects the true status column in
each population stratum. Distinct measurement nodes can test the same biomarker
at different points on separate paths, as in the README's `measurement_3` and
`measurement_5`, which both test `marker_3`. Include each unique marker key once
in the joint population. To reuse an observed result, reference its measurement
node from another rule.

`Stratum(weight, biomarkers, name=None)` accepts an optional keyword-only name.
`Population` assigns `stratum_1`, `stratum_2`, etc., reserving explicit names
first. A bool can replace a marker mapping for the default single marker:

```python
from oomami import BinaryBiomarker, Population, Stratum

assay_model = BinaryBiomarker(sensitivity=0.8, specificity=0.6)
population = Population((Stratum(0.4, True), Stratum(0.6, False)))
print([stratum.name for stratum in population.strata])  # stratum_1, stratum_2
```

Population naming keeps input definitions unchanged. Use
`population.name_of(stratum)` to obtain an input stratum's assigned name, for
example when constructing a `StratifiedSurvival` mapping for that population.

## A single binary decision

Install the new package from the repository root:

```console
python -m pip install -e .
```

The following example supplies all four treatment/subgroup survival models:

```python
from oomami import (
    BinaryBiomarker, Population, StateNode, StratifiedSurvival,
    TreatmentSchema, WeibullSurvival, binary_schema,
    compare_strategies, evaluate,
)

a = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(28, shape=0.7),
    "negative": WeibullSurvival.from_median(9, shape=0.7),
})
e = StratifiedSurvival({
    "positive": WeibullSurvival.from_median(7, shape=0.7),
    "negative": WeibullSurvival.from_median(18, shape=0.7),
})
population = Population.binary(prevalence=0.5, marker="response")
adaptive_schema = binary_schema(a, e, BinaryBiomarker(0.8, 0.6, marker="response"))
adaptive = evaluate(adaptive_schema, population, tau=48)

# Descriptive difference between observed test-positive and test-negative paths.
outcome_delta = adaptive.compare_outcomes("A", "E")
print(outcome_delta.delta_rmst)  # A minus E

# Policy effect: both policies are evaluated on the same entire population.
all_a = evaluate(TreatmentSchema(StateNode(a, name="A"), name="all-A"), population, 48)
policy_delta = compare_strategies(adaptive, all_a)
print(policy_delta.delta_rmst)  # adaptive minus all-A
```

These illustrative subgroup medians are modeling inputs. Each treatment can
use any `StateModel`, and each schema can contain its own measurements, rules,
and state segments.

## Change the target population

Construct a new population to evaluate the same schema under different marker
prevalences. The supplied survival models remain fixed:

```python
for prevalence in (0.2, 0.5, 0.8):
    population = Population.binary(prevalence, marker="response")
    adaptive = evaluate(adaptive_schema, population, tau=48)
    all_a = evaluate(TreatmentSchema(StateNode(a, name="A"), name="all-A"), population, 48)
    delta = compare_strategies(adaptive, all_a).delta_rmst
    print(f"Prevalence {prevalence:.0%}: adaptive - all-A = {delta:+.3f}")
```

For multiple markers, use `Population` with explicit joint `Stratum` weights.
Therapy names, biomarker names, treatment rules, and graph structure are supplied
by the caller; the analysis does not require a notebook or a scenario dictionary.

`TabulatedSurvival(times, values)` accepts supplied survival curves using
piecewise-linear interpolation. To derive a residual from a mixture model, use
`TabulatedSurvival.from_mixture(aggregate, positive, prevalence, times)`.
Invalid residual survival is rejected rather than clipped into a different
model. `TabulatedSurvival` is not a Kaplan-Meier estimator.

## Assemble the illustrated tree

`tests/test_schema.py` contains the complete runnable `build_example_schema()`.
Each of its five measurements (`assay0` through `assay4`) tests a distinct
biomarker (`b0` through `b4`). The README's unbalanced example uses four
biomarkers across five measurement nodes, with `marker_3` tested at different
points on separate paths.

```text
assay0 -> assay1 -> rule1 (both positive?)
                     + -> outcome1                 [0, infinity)
                     - -> initial               [0, 6]
                          -> assay2 -> rule2
                               + -> middle3     [6, 12]
                                    -> assay3 -> rule3
                                         + -> outcome3+ [12, infinity)
                                         - -> outcome3- [12, infinity)
                               - -> middle4     [6, 12]
                                    -> assay4 -> rule4
                                         + -> outcome4+ [12, infinity)
                                         - -> outcome4- [12, infinity)
```

For example, a later segment and measurement can be attached as follows:

```python
from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    TreatmentNode, TreatmentSchema, WeibullSurvival, evaluate,
)

later_rule = TreatmentNode(BinarySwitchRule("later-assay"), {
    "positive": StateNode(WeibullSurvival(0.7, 30, start=6), name="later-A"),
    "negative": StateNode(WeibullSurvival(0.7, 15, start=6), name="later-E"),
}, name="later-rule")
later_assay = MeasurementNode(BinaryBiomarker(0.9, 0.8, marker="response"), later_rule, name="later-assay")
initial = StateNode(WeibullSurvival(0.7, 20, stop=6), later_assay, name="initial")
later_population = Population.binary(0.5, marker="response")
sequential = evaluate(TreatmentSchema(initial), later_population, tau=48)
```

`BinarySwitchRule(("assay0", "assay1"), combine="all")` requires both readings
to be positive; `combine="any"` requires at least one. A single reading uses
`BinarySwitchRule("assay0")`. A later rule may reference the same reading
again. Creating a new measurement node draws a new reading.

Run the example and tests without an installation:

```console
python tests/test_schema.py
```

It prints all five outcome summaries and ten pairwise delta-RMST values, then
runs the new test suite. For tests only:

```console
python -m unittest discover -s tests -p test_schema.py -v
```

## Plot a schema

To visualize any assembled schema using Matplotlib:

```python
from oomami import plot
import matplotlib.pyplot as plt

ax = plot(adaptive_schema)
plt.show()
```

The diagram uses rectangles for state segments, diamonds for measurements,
and circles for treatment rules, with branch labels on the arrows. It supports
both trees and shared subtrees. `plot` returns an `Axes`, accepts `ax=` and
`figsize=`, and can omit interval/marker details with `details=False`.
It does not show or save figures automatically. Save a diagram using
`ax.figure.savefig("schema.svg", bbox_inches="tight")`.

## Time and survival conventions

All start, stop, and tau values are absolute times since study entry in one
consistent unit. Measurements and decisions are instantaneous. State intervals
must start at zero and join without gaps on each path. Intermediate states
need finite stops; outcome nodes must start by tau and cover tau. Unsupported
extrapolation is rejected.

A Weibull segment uses

```text
Q(t | start) = exp(((start-origin)/scale)^shape - ((t-origin)/scale)^shape)
```

The default `origin=0` preserves the time-since-entry clock. Set `origin=start`
to use time since entering that treatment. Path survival multiplies the
conditional segment survivals; path RMST adds segment areas weighted by the
probability of surviving to each segment. A new segment never restores patients
who experienced the event earlier. A single-decision schema has outcome nodes
starting at zero; later decisions follow finite intermediate segments.

Sequential treatment effects require supplied transition assumptions. Baseline
Weibull fits alone do not identify survival after switching. This first version
has static latent biomarker strata and survival states; it does not implement
evolving biological states, delayed measurements, observation-dependent
within-stratum hazards, censoring, or clinical-effect uncertainty estimation.

## Which RMST is being compared?

For stratum `z`, let `pi[z]` be its population weight. For a complete route `r`,
let `q[r|z]` be the product of its assay-result probabilities and `S[r,z](t)`
the product of its conditional survival segments through time `t`. Then

```text
S_strategy(t) = sum(z,r) pi[z] q[r|z] S[r,z](t)
RMST_strategy(tau) = integral(0, tau) S_strategy(t) dt
```

The calculation enumerates strata and finite measurement histories exactly;
Weibull segment integrals use numerical quadrature. It does not Monte Carlo
sample cohorts. Enumeration can grow exponentially with the number of assays.

Each result exposes:

`schema.outcomes` contains the outcome nodes. `result.outcomes` maps their names
to `OutcomeResult` summaries of the corresponding treatment outcomes.

| Quantity | Meaning |
| --- | --- |
| `result.rmst` | Whole-strategy RMST from zero through tau |
| `result.survival(times)` | Whole-strategy survival through tau |
| `outcome.route_probability` | Baseline probability of potential routing to the outcome, ignoring death |
| `outcome.reach_probability` | Probability of reaching the outcome alive at its start |
| `outcome.path_rmst` | Baseline-to-tau RMST conditional on potential routing to this outcome |
| `outcome.remaining_rmst` | Start-to-tau RMST among patients reaching the outcome alive |
| `outcome.rmst_contribution` | Routing-weighted baseline path area; contributions sum to strategy RMST |

Potential routing assigns hypothetical future readings even to patients who
would experience the event before a later assay. It is a model-based
decomposition, not the observed patient grouping at that future time.
At a baseline decision, route and reach probabilities coincide and the two
conditional RMSTs coincide. At later decisions, survival changes the stratum
composition among those who reach an outcome. `remaining_rmst` uses those survivor
weights. Different outcome starts imply different remaining-time intervals.

`result.compare_outcomes(left, right)` returns `path_rmst(left)-path_rmst(right)`.
Pass `metric="remaining_rmst"` for the remaining-time comparison.
`result.pairwise()` evaluates all pairs with defined conditional RMSTs.
Zero-probability outcomes remain visible with zero contribution and NaN
conditional RMSTs; explicit comparisons involving undefined values raise an
error. `result.survival(times, outcome="name")` returns the baseline potential-path
curve conditional on that outcome.

Outcome comparisons describe selected populations and do not isolate treatment
effects. To compare complete treatment strategies, use `compare_strategies` on
the same `Population` and tau. That function checks both before subtracting
overall RMSTs.

## Extending the three components

For correlated true markers, enumerate their joint configurations with
`Population((Stratum(weight, biomarkers), ...))`. Optional names use
`Stratum(weight, biomarkers, name="subgroup")`. Survival models can
differ by joint stratum using `StratifiedSurvival`. Changing population weights
does not alter those models.

Distinct `BinaryBiomarker` measurements have independent errors conditional on
the latent stratum. Conditional on stratum/history, measurement errors and event
times are independent. A custom `BiomarkerModel.probabilities(stratum, history)`
can condition on earlier readings to represent dependent assay errors. It must
return a finite mapping of outcomes to probabilities summing to one.

Custom `TreatmentModel` subclasses declare `measurements`, `branches`, and
`choose(history)`; they receive observed history rather than latent truth.
Custom `StateModel` subclasses supply `start`, `stop`, and conditional
`survival(t, stratum)`; they may override `rmst(tau, stratum)` for an exact or
specialized integral. The tests include custom assay and multi-input rule
examples. Continuously distributed scores would first need a finite observation
representation or a different integration engine.
