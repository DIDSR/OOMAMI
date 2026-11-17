# Composable treatment schemas

The new package lives in `src/oomami`. The earlier notebook port remains in
`src-adaptmark/adaptmark`. Start with `python tests/simple_adaptive_therapy.py`
for a short, standalone example assembling one assay, one binary rule, and two
treatment leaves, then comparing adaptive RMST with treat-all A and E.
The three model interfaces follow the supplied design:

| Interface | First implementations | Responsibility |
| --- | --- | --- |
| `StateModel` | `WeibullSurvival`, `StratifiedSurvival`, `TabulatedSurvival` | Conditional survival during a specified interval |
| `BiomarkerModel` | `BinaryBiomarker` | Probabilities of observed results given latent stratum and previous observations |
| `TreatmentModel` | `BinarySwitchRule` | Select a named branch using observed measurements |

Models describe behavior. Nodes connect those models into a schema:

- `StateNode(name, model, next=None)` is a survival segment. Without `next`, it is an outcome leaf.
- `MeasurementNode(name, model, next)` records a reading under `name` and continues.
- `TreatmentNode(name, model, branches)` chooses one outgoing branch.
- `TreatmentSchema(root, name=...)` validates the connected graph.

Consecutive measurement nodes permit multiple biomarkers before one decision.
Any branch can continue through more state, measurement, and treatment nodes.
The same node object can be shared by several branches, permitting an acyclic
graph as well as a tree. Node names are globally unique. Validation rejects
cycles, missing branches, rules that reference an unread measurement, and
overlapping or missing state intervals.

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
adaptive_schema = binary_schema(a, e, BinaryBiomarker("response", 0.8, 0.6))
adaptive = evaluate(adaptive_schema, population, tau=48)

# Descriptive difference between observed test-positive and test-negative paths.
leaf_delta = adaptive.compare_leaves("A", "E")
print(leaf_delta.delta_rmst)  # A minus E

# Policy effect: both policies are evaluated on the same entire population.
all_a = evaluate(TreatmentSchema(StateNode("A", a), name="all-A"), population, 48)
policy_delta = compare_strategies(adaptive, all_a)
print(policy_delta.delta_rmst)  # adaptive minus all-A
```

These illustrative subgroup medians are modeling inputs. To preserve the actual
notebook analysis, use the adapter below: its negative curves are residuals,
which are generally not Weibull distributions.

## Reuse the presentation's fixed curves

After running the notebook's model-building cells:

```python
from oomami import PresentationModel, compare_strategies, evaluate

model = PresentationModel.from_scenario(baseline_scenario)
population = model.population(prevalence=0.7)
adaptive = evaluate(model.adaptive(sensitivity=0.8, specificity=0.6), population, 48)
all_a = evaluate(model.uniform("A"), population, 48)
all_e = evaluate(model.uniform("E"), population, 48)
delta_a = compare_strategies(adaptive, all_a).delta_rmst
delta_e = compare_strategies(adaptive, all_e).delta_rmst
delta_best_uniform = adaptive.rmst - max(all_a.rmst, all_e.rmst)
```

`from_scenario` copies and validates the four subgroup curves. It retains the
decomposition prevalence separately from target-population weights. Calling
`model.population(...)` changes those weights without fitting, decomposing,
or modifying any curves. The adapter uses piecewise-linear interpolation and
the same trapezoidal integration convention as the notebook.

To derive a new residual directly from two Weibull assumptions, use
`TabulatedSurvival.from_mixture(aggregate, positive, prevalence, times)`.
Invalid residual survival is rejected rather than clipped into a different
model. `TabulatedSurvival` represents smooth or residual curves by linear
interpolation; it is not a Kaplan-Meier estimator.

## Assemble the illustrated tree

`tests/test_schema.py` contains the complete runnable `build_example_schema()`:

```text
assay0 -> assay1 -> rule1 (both positive?)
                     + -> leaf1                 [0, infinity)
                     - -> initial               [0, 6]
                          -> assay2 -> rule2
                               + -> middle3     [6, 12]
                                    -> assay3 -> rule3
                                         + -> leaf3+ [12, infinity)
                                         - -> leaf3- [12, infinity)
                               - -> middle4     [6, 12]
                                    -> assay4 -> rule4
                                         + -> leaf4+ [12, infinity)
                                         - -> leaf4- [12, infinity)
```

For example, a later segment and measurement can be attached as follows:

```python
from oomami import (
    BinaryBiomarker, BinarySwitchRule, MeasurementNode, Population, StateNode,
    TreatmentNode, TreatmentSchema, WeibullSurvival, evaluate,
)

later_rule = TreatmentNode("later-rule", BinarySwitchRule("later-assay"), {
    "positive": StateNode("later-A", WeibullSurvival(0.7, 30, start=6)),
    "negative": StateNode("later-E", WeibullSurvival(0.7, 15, start=6)),
})
later_assay = MeasurementNode("later-assay", BinaryBiomarker("response", 0.9, 0.8), later_rule)
initial = StateNode("initial", WeibullSurvival(0.7, 20, stop=6), later_assay)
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

It prints all five leaf summaries and ten pairwise delta-RMST values, then
runs the new test suite. For tests only:

```console
python -m unittest discover -s tests -p test_schema.py -v
```

## Time and survival conventions

All start, stop, and tau values are absolute times since study entry in one
consistent unit. Measurements and decisions are instantaneous. State intervals
must start at zero and join without gaps on each path. Intermediate states
need finite stops; terminal states must start by tau and cover tau. Unsupported
extrapolation is rejected.

A Weibull segment uses

```text
Q(t | start) = exp(((start-origin)/scale)^shape - ((t-origin)/scale)^shape)
```

The default `origin=0` preserves the time-since-entry clock. Set `origin=start`
to use time since entering that treatment. Path survival multiplies the
conditional segment survivals; path RMST adds segment areas weighted by the
probability of surviving to each segment. A new segment never restores patients
who experienced the event earlier. For the notebook, all segments start at zero
and there is only one decision.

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

| Quantity | Meaning |
| --- | --- |
| `result.rmst` | Whole-strategy RMST from zero through tau |
| `result.survival(times)` | Whole-strategy survival through tau |
| `leaf.route_probability` | Baseline probability of potential routing to the leaf, ignoring death |
| `leaf.reach_probability` | Probability of reaching the leaf alive at its start |
| `leaf.path_rmst` | Baseline-to-tau RMST conditional on potential routing to this leaf |
| `leaf.remaining_rmst` | Start-to-tau RMST among patients reaching the leaf alive |
| `leaf.rmst_contribution` | Routing-weighted baseline path area; contributions sum to strategy RMST |

Potential routing assigns hypothetical future readings even to patients who
would experience the event before a later assay. It is a model-based
decomposition, not the observed patient grouping at that future time.
At a baseline decision, route and reach probabilities coincide and the two
conditional RMSTs coincide. At later decisions, survival changes the stratum
composition among those who reach a leaf. `remaining_rmst` uses those survivor
weights. Different leaf starts imply different remaining-time intervals.

`result.compare_leaves(left, right)` returns `path_rmst(left)-path_rmst(right)`.
Pass `metric="remaining_rmst"` for the remaining-time comparison.
`result.pairwise()` evaluates all pairs with defined conditional RMSTs.
Zero-probability leaves remain visible with zero contribution and NaN
conditional outcomes; explicit comparisons involving undefined values raise an
error. `result.survival(times, leaf="name")` returns the baseline potential-path
curve conditional on that leaf.

Leaf comparisons describe selected populations and do not isolate treatment
effects. For the notebook's adaptive-versus-uniform delta RMST, use
`compare_strategies` on the same `Population` and tau. That function checks both
before subtracting overall RMSTs.

## Extending the three components

For correlated true markers, enumerate their joint configurations with
`Population((Stratum(name, weight, biomarkers), ...))`. Survival models can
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
