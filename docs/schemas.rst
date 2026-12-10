Therapy schemas
===============

OOMAMI creates schemas of adaptive therapies using acyclic graphs. Each node
represents a survival model, a biomarker measurement, or a treatment rule.
The graph connects these nodes to describe the possible treatment paths.

.. list-table:: The three modeling components
   :header-rows: 1
   :widths: 25 35 40

   * - Component
     - Node
     - Purpose
   * - `StateModel`
     - `StateNode`
     - Describes conditional survival during a treatment interval.
   * - `BiomarkerModel`
     - `MeasurementNode`
     - Defines the probabilities of observed biomarker readings.
   * - `TreatmentModel`
     - `TreatmentNode`
     - Selects a branch based on observed readings.

Nodes connect models
----------------------

.. list-table:: Schema nodes
   :header-rows: 1
   :widths: 25 75

   * - Node
     - Behavior
   * - `StateNode`
     - Applies a conditional survival model, then follows ``next`` if supplied.
   * - `MeasurementNode`
     - Records a reading under the node's name, then follows ``next``.
   * - `TreatmentNode`
     - Applies a rule to the observed history and selects a named branch.

A `StateNode` without a successor is a treatment outcome node. Branches may
have different numbers of measurements and survival segments. Branches can
share nodes. Each shared node appears once in the diagram.

`TreatmentSchema` validates the graph when constructed. It rejects cycles,
duplicate names, incomplete branch mappings, rules referencing measurements
that are unavailable on a route, and gaps or overlaps between survival segments.

Names and biomarker identity
-----------------------------

Node names are optional. The schema names unnamed nodes ``state_N``,
``measurement_N``, and ``rule_N`` in traversal order, skipping names that are
already assigned. It creates named copies of the supplied nodes and leaves
the originals unchanged. Use `TreatmentSchema.name_of` to look up the name
assigned to an input node.

.. doctest::

   >>> outcome = StateNode(WeibullSurvival(1, 20))
   >>> schema = TreatmentSchema(outcome)
   >>> schema.name_of(outcome)
   'state_1'
   >>> outcome.name is None
   True

A measurement node's name identifies an observed reading. The ``marker``
attribute of its `BinaryBiomarker` model identifies the corresponding true
biomarker status in the population.
For example, ``measurement_3`` and ``measurement_5`` in :doc:`examples` both
measure ``marker_3`` at different points on separate paths. Their readings have
different node names, but both refer to the same true ``marker_3`` status.

Use explicit node names when identifiers must remain stable as the schema grows.
To reuse an observed result in a later rule, reference its measurement node
instead of adding another measurement.

Populations and measurement models
-----------------------------------

`Population.binary` defines the positive and negative strata for one biomarker.
Its default marker name is ``marker_1``, as in `BinaryBiomarker`:

.. doctest::

   >>> population = Population.binary(0.4)
   >>> population.strata[0].biomarkers['marker_1']
   True
   >>> BinaryBiomarker(0.8, 0.6).marker
   'marker_1'

For several biomarkers, use `Stratum` objects to specify joint configurations
of true biomarker statuses. The stratum weights must sum to one, and each
stratum must include every marker used by the schema. These weights can
represent correlations between true biomarker statuses.

.. code-block:: python

   from oomami import Population, Stratum

   population = Population((
       Stratum(0.4, {"first": True, "second": True}),
       Stratum(0.1, {"first": True, "second": False}),
       Stratum(0.2, {"first": False, "second": True}),
       Stratum(0.3, {"first": False, "second": False}),
   ))

`BinaryBiomarker` takes sensitivity, specificity, and an optional ``marker``.
Measurement errors at different nodes are independent conditional on the
latent stratum. To model dependent assay errors, implement
`BiomarkerModel.probabilities` using the supplied observed history.

Rules use observed history
--------------------------

`BinarySwitchRule` with no measurement argument uses the latest reading on the
current route. Explicit measurement names let rules combine or reuse readings:

.. doctest::

   >>> rule = BinarySwitchRule(("assay0", "assay1"), combine="all")
   >>> rule.choose({"assay0": True, "assay1": False})
   'negative'
   >>> rule = BinarySwitchRule(("assay0", "assay1"), combine="any")
   >>> rule.choose({"assay0": True, "assay1": False})
   'positive'

Custom `TreatmentModel` subclasses specify the required ``measurements`` and
possible ``branches``, and implement ``choose(history)``. Treatment rules use
only the observed history. Biological and measurement models can also use
true biomarker statuses.

Survival segments and time
---------------------------

All start times, stop times, and analysis horizons are measured from study
entry and must use the same unit. Measurements and treatment decisions are
assumed to be instantaneous. Every path begins at time zero, and consecutive
state intervals must have no gaps or overlaps. Intermediate states must have
finite stop times. Terminal states must begin at or before the analysis
horizon and define survival through that horizon, even if their routing
probability is zero.

`WeibullSurvival` uses time since study entry by default. Set ``origin=start``
to use time since entering that treatment segment. Its survival is conditional
on being alive at ``start``. Survival across consecutive segments is the
product of their conditional survival probabilities.

`TabulatedSurvival` interpolates supplied unconditional survival curves beginning
at time zero and conditions them at the segment's start. It prohibits evaluation
outside the supplied grid. `StratifiedSurvival` assigns a different model to
each named population stratum. All models in a state must cover the same interval.

.. _modeling-assumptions:

Modeling assumptions
--------------------

OOMAMI evaluates all possible observed histories within each latent stratum
rather than sampling individual patients. State models define survival.
Measurement errors and event times are independent conditional on stratum and
history. The number of histories can grow exponentially with the number of assays.

Latent biomarker statuses are static. The current implementation does not model
evolving biological states, measurement delays, censoring, or uncertainty in
clinical effects. Modeling survival after a treatment switch requires
assumptions about the transition between treatments. Baseline treatment
curves alone do not determine survival after switching.
