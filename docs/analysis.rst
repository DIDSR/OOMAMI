Survival and RMST analysis
==========================

Evaluating a treatment strategy
-------------------------------

The `evaluate` function takes a `TreatmentSchema`, a `Population`, and a finite, nonnegative
time horizon ``tau`` measured from study entry. It returns an `AnalysisResult`
containing the strategy's restricted mean survival time (RMST) and an
`OutcomeResult` for every terminal state.

For each latent stratum, OOMAMI enumerates the possible measurement histories
and applies the treatment rules to determine each path. Survival along each
path is the product of the conditional survival probabilities across its
segments. These curves are averaged using the stratum and routing
probabilities. RMST is the integral of the resulting population survival
curve from zero to ``tau``.

.. doctest::

   >>> population = Population.binary(0.5)
   >>> schema = TreatmentSchema(StateNode(WeibullSurvival(1, 20)))
   >>> result = evaluate(schema, population, 48)
   >>> round(result.rmst, 3)
   18.186
   >>> float(result.survival(0))
   1.0

``result.survival(times)`` accepts a scalar or an array of times between zero
and ``tau``. Pass ``outcome="state_1"`` to obtain the survival curve from study
entry, conditional on potential routing to that outcome.

Interpreting outcome summaries
------------------------------

.. list-table:: Quantities on each OutcomeResult
   :header-rows: 1
   :widths: 30 70

   * - Attribute
     - Interpretation
   * - ``route_probability``
     - Baseline probability of potential routing to the outcome, ignoring death.
   * - ``reach_probability``
     - Probability of reaching the outcome alive at its start time.
   * - ``path_rmst``
     - RMST from study entry to ``tau``, conditional on potential routing to this outcome.
   * - ``remaining_rmst``
     - RMST from outcome entry to ``tau`` among patients who reach it alive.
   * - ``rmst_contribution``
     - Contribution of paths ending at this outcome to the strategy RMST,
       including earlier state segments.

The outcome contributions sum to ``result.rmst``. For a decision at study
entry, route and reach probabilities coincide, as do path and remaining RMSTs.
For later decisions, survival changes the composition of patients reaching
each state.

Potential routing assigns hypothetical future readings even to patients who
would experience a competing event before the assay. These groups are defined by the
model and cannot be interpreted as observed patient groups at the assay time.

Outcomes with zero routing probability does not contribute to the strategy RMST.
Their conditional quantities are undefined and represented by NaN. Requests
for conditional survival or explicit comparisons involving these outcomes
raise an error. ``pairwise()`` omits pairs with undefined conditional RMST.

Comparing outcomes or whole strategies
--------------------------------------

``result.compare_outcomes(left, right)`` subtracts right from left using
``path_rmst`` by default. ``metric="remaining_rmst"`` compares remaining RMST
among patients who reach each outcome alive. The integration then starts at
each outcome's entry time, which may differ between outcomes.
``result.pairwise()`` compares every pair with defined conditional quantities.
These comparisons describe selected groups and do not isolate treatment effects.

`compare_strategies` compares complete treatment strategies evaluated in the
same population over the same time horizon. It subtracts the right strategy's
RMST from the left strategy's RMST and returns an `RMSTComparison` with
``estimand="strategy_rmst"``.

.. doctest::

   >>> alternative = TreatmentSchema(StateNode(WeibullSurvival(1, 10)))
   >>> other = evaluate(alternative, population, 48)
   >>> comparison = compare_strategies(result, other)
   >>> round(comparison.delta_rmst, 3)
   8.268
   >>> comparison.estimand
   'strategy_rmst'

Reweight the population by creating a new `Population` with different joint
weights, then reevaluate each strategy in that population. The supplied
survival models for each stratum remain fixed.

Evaluating a biomarker in ROC space
-----------------------------------------

Use `roc_surface` to evaluate one binary measurement at different false-positive
and true-positive rates. Its pragmatic effect is whole-strategy RMST minus a
fixed reference strategy's RMST, evaluated in the same population over the
same time horizon. `plot_roc` displays this effect as the background of the
biomarker ROC.

.. doctest::

   >>> schema = binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10),
   ...                        BinaryBiomarker(.8, .6))
   >>> surface = roc_surface(schema, Population.binary(.5), 48, "assay")
   >>> round(surface.operating_effect, 3)
   -3.307
   >>> float(surface.pragmatic_effect(1, 1))
   0.0

The default reference forces everyone reaching the selected measurement to test
positive, leaving the rest of the strategy fixed. In a one-decision schema this
assigns everyone to the positive treatment branch. ``comparator="negative"``
forces a negative reading instead. ``comparator="best_uniform"`` chooses
whichever of these two strategies has the higher RMST. An `AnalysisResult`
can also serve as a comparator. For measurements after study entry, the gain
includes earlier survival and the probability of reaching the measurement.

`plot_roc_change` displays the change in pragmatic effect from the current
sensitivity and specificity. The background equals whole-strategy RMST at each
ROC coordinate minus whole-strategy RMST at the current operating point.
The fixed reference cancels in this difference. Zero change appears in white
on the ``PuOr_r`` scale.
Numeric values are available with ``surface.pragmatic_effect_change(fpr, tpr)``.
See :doc:`plotting` for both views and :doc:`api/plotting` for per-node plotting,
ROC assumptions, and measured ROC samples.
