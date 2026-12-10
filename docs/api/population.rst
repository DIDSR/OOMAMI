Populations and biomarkers
==========================

.. currentmodule:: oomami

Stratum
-------

.. autoclass:: Stratum
   :members:
   :undoc-members:

``weight`` must be finite and between zero and one. ``biomarkers`` maps marker
names to true Boolean statuses. A single Boolean value specifies the status
of ``marker_1``. ``name`` is an optional keyword-only argument. The population
assigns a name if none is supplied.

Population
----------

.. autoclass:: Population
   :members:
   :undoc-members:
   :exclude-members: _definitions

Supply a nonempty tuple of distinct `Stratum` objects with weights summing to
one. Stratum names must be unique. ``binary(prevalence, marker=...)`` creates
strata named ``positive`` and ``negative`` for a single marker. Prevalence
must lie between zero and one.

``name_of(stratum)`` accepts either the original stratum object or its named
copy in the population. An unknown object raises ``KeyError``.

BiomarkerModel
--------------

.. autoclass:: BiomarkerModel
   :members:
   :undoc-members:

Implement ``probabilities(stratum, history)`` to return a nonempty mapping from
finite, hashable observed values to probabilities. Probabilities must be finite,
between zero and one, and sum to one. The history is a read-only mapping from
measurement node names to observed values. The evaluator records each
observation under the current measurement node's name.

BinaryBiomarker
---------------

.. autoclass:: BinaryBiomarker
   :members:
   :undoc-members:
   :show-inheritance:

``sensitivity`` is the probability of a positive reading when the true biomarker
status is positive. ``specificity`` is the probability of a negative reading
when the true status is negative. Both must be finite and lie between zero
and one.
The selected ``marker`` must exist in every evaluated stratum. Observations
are Python booleans.
