Survival and RMST analysis
==========================

Evaluate a policy
-----------------

`evaluate` takes a `TreatmentSchema`, a `Population`, and a finite nonnegative
absolute-time horizon ``tau``. It returns an `AnalysisResult` containing the
strategy RMST and an `OutcomeResult` for every terminal state.

For each latent stratum, the engine enumerates possible measurement histories,
routes them through the rules, and multiplies conditional survival segments.
The resulting survival curve is averaged with the population and routing
weights. RMST integrates that curve from zero through ``tau``.

.. doctest::

   >>> population = Population.binary(0.5)
   >>> schema = TreatmentSchema(StateNode(WeibullSurvival(1, 20)))
   >>> result = evaluate(schema, population, 48)
   >>> round(result.rmst, 3)
   18.186
   >>> float(result.survival(0))
   1.0

``result.survival(times)`` accepts a scalar or an array of times between zero
and ``tau``. Pass ``outcome="state_1"`` to obtain a full baseline trajectory
conditional on potential routing to that outcome.

Interpret outcome summaries
---------------------------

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
     - Full baseline-to-tau RMST conditional on potential routing here.
   * - ``remaining_rmst``
     - RMST from outcome entry through tau among those reaching it alive.
   * - ``rmst_contribution``
     - Contribution of routes ending here to the whole strategy RMST,
       including earlier state segments.

Contributions sum to ``result.rmst``. At a baseline decision, route and reach
probabilities coincide, as do path and remaining RMSTs. For later decisions,
survival changes the composition of patients reaching each state.

Potential routing assigns hypothetical future readings even to patients who
would experience the event before the future assay. It is a model
decomposition rather than an observed grouping at that future time.

Zero-probability outcomes retain zero contribution and undefined conditional
quantities represented by NaN. Conditional survival and explicit comparisons
for unreachable outcomes raise an error. ``pairwise()`` omits pairs with
undefined conditional RMST.

Compare outcomes or whole strategies
-------------------------------------

``result.compare_outcomes(left, right)`` subtracts right from left using
``path_rmst`` by default. ``metric="remaining_rmst"`` selects entry-conditioned
remaining RMST; the lower integration limits can then differ between outcomes.
``result.pairwise()`` compares every pair with defined conditional quantities.
These comparisons describe selected groups and do not isolate treatment effects.

`compare_strategies` compares whole policies evaluated on the same population
and through the same horizon. It subtracts the right strategy RMST from the
left and returns an `RMSTComparison` with ``estimand="strategy_rmst"``.

.. doctest::

   >>> alternative = TreatmentSchema(StateNode(WeibullSurvival(1, 10)))
   >>> other = evaluate(alternative, population, 48)
   >>> comparison = compare_strategies(result, other)
   >>> round(comparison.delta_rmst, 3)
   8.268
   >>> comparison.estimand
   'strategy_rmst'

Reweight the population by creating a new `Population` with different joint
weights, then reevaluate each policy against that same population. Supplied
stratum-specific survival models remain fixed.
