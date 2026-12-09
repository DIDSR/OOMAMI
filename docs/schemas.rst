Therapy schemas
===============

Models define behavior; nodes connect that behavior into a rooted acyclic graph.

.. list-table:: The three modeling components
   :header-rows: 1
   :widths: 25 35 40

   * - Component
     - Connect it with
     - Purpose
   * - `StateModel`
     - `StateNode`
     - Conditional survival during a treatment interval.
   * - `BiomarkerModel`
     - `MeasurementNode`
     - Probabilities of observed biomarker readings.
   * - `TreatmentModel`
     - `TreatmentNode`
     - Select a branch from observed readings.

Nodes connect models
----------------------

.. list-table:: Schema nodes
   :header-rows: 1
   :widths: 25 75

   * - Node
     - Behavior
   * - `StateNode`
     - Apply a conditional survival segment, then follow ``next`` if supplied.
   * - `MeasurementNode`
     - Record a reading under the node's name, then follow ``next``.
   * - `TreatmentNode`
     - Apply a rule to observed history and select one named outgoing branch.

A `StateNode` without a successor is a treatment outcome node. Branches may
have different numbers of measurements and survival segments. Shared subtrees
are supported; each shared node is drawn once in the diagram.

`TreatmentSchema` validates the graph when constructed. It rejects cycles,
duplicate names, incomplete branch mappings, rules referencing measurements
that are unavailable on a route, and gaps or overlaps between survival segments.

Names and biomarker identity
-----------------------------

Node names are optional. The schema assigns ``state_N``, ``measurement_N``,
and ``rule_N`` in traversal order while reserving explicit names first.
Schemas own named copies of the supplied nodes; the original inputs remain
unchanged. Use `TreatmentSchema.name_of` to look up an input node's assigned name.

.. doctest::

   >>> outcome = StateNode(WeibullSurvival(1, 20))
   >>> schema = TreatmentSchema(outcome)
   >>> schema.name_of(outcome)
   'state_1'
   >>> outcome.name is None
   True

A measurement node's name identifies an observed reading. The ``marker`` on its
`BinaryBiomarker` model identifies a true biomarker status in the population.
For example, ``measurement_3`` and ``measurement_5`` in :doc:`examples` both
measure ``marker_3`` at different points on separate paths. Their readings have
different node names, and the population has one ``marker_3`` status column.

Use explicit node names when identifiers must remain stable as the schema grows.
To reuse an observed result in a later rule, reference its measurement node
instead of adding another measurement.

Populations and measurement models
-----------------------------------

`Population.binary` defines the positive and negative strata of one marker.
It matches the default ``marker_1`` used by `BinaryBiomarker`:

.. doctest::

   >>> population = Population.binary(0.4)
   >>> population.strata[0].biomarkers['marker_1']
   True
   >>> BinaryBiomarker(0.8, 0.6).marker
   'marker_1'

For several biomarkers, enumerate joint configurations with `Stratum` objects.
Weights must sum to one. Include every unique marker used by the schema in
each stratum. Joint weights can represent correlated true statuses.

.. code-block:: python

   from oomami import Population, Stratum

   population = Population((
       Stratum(0.4, {"first": True, "second": True}),
       Stratum(0.1, {"first": True, "second": False}),
       Stratum(0.2, {"first": False, "second": True}),
       Stratum(0.3, {"first": False, "second": False}),
   ))

`BinaryBiomarker` takes sensitivity, specificity, and an optional ``marker``.
Its errors are independent between measurement nodes conditional on the latent
stratum. For dependent assay errors, implement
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

Custom `TreatmentModel` subclasses declare their required ``measurements``,
possible ``branches``, and ``choose(history)`` implementation. Rules receive
observed history; latent truth is reserved for the biological and measurement
models.

Survival segments and time
---------------------------

All start, stop, and analysis horizon values are absolute times since study
entry in one consistent unit. Measurements and rules take no time.
Every route begins at time zero, and successive state intervals must meet.
Intermediate states need finite stop times. Terminal states must begin by and
support the analysis horizon, including when their routing probability is zero.

`WeibullSurvival` uses time since study entry by default. Set ``origin=start``
to use time since entering that treatment segment. Its survival is conditional
on being alive at ``start``; concatenating segments multiplies their conditional
survival probabilities.

`TabulatedSurvival` interpolates supplied unconditional survival curves beginning
at time zero and conditions them at the segment's start. It prohibits evaluation
outside the supplied grid. `StratifiedSurvival` assigns a different model to
each named population stratum; all models in a state must share an interval.

.. _modeling-assumptions:

Modeling assumptions
--------------------

The engine enumerates finite latent strata and observed histories exactly;
it does not sample individual patients. State models supply survival, and
measurement errors and event times are independent conditional on stratum and
history. Enumeration can grow exponentially with the number of assays.

Latent biomarker statuses are static. The current implementation does not model
evolving biological states, measurement delays, censoring, or uncertainty in
clinical effects. Survival after switching requires supplied transition
assumptions; baseline treatment curves alone do not identify those transitions.
