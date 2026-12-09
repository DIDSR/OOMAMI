Populations and biomarkers
==========================

.. currentmodule:: oomami

Stratum
-------

.. autoclass:: Stratum
   :members:
   :undoc-members:

``weight`` must be finite and between zero and one. ``biomarkers`` maps marker
names to true boolean statuses. A single bool is shorthand for ``marker_1``.
``name`` is optional and keyword-only; a population assigns omitted names.

Population
----------

.. autoclass:: Population
   :members:
   :undoc-members:
   :exclude-members: _definitions

Supply a nonempty tuple of distinct `Stratum` objects with weights summing to
one. Names must be unique. ``binary(prevalence, marker=...)`` constructs the
named ``positive`` and ``negative`` strata for a single marker; prevalence
must lie between zero and one.

``name_of(stratum)`` accepts an original or bound stratum object belonging to
this population. Unknown objects raise ``KeyError``.

BiomarkerModel
--------------

.. autoclass:: BiomarkerModel
   :members:
   :undoc-members:

Implement ``probabilities(stratum, history)`` to return a nonempty mapping from
finite, hashable observed values to probabilities. Probabilities must be finite,
between zero and one, and sum to one. History is read-only and keyed by
measurement node name. The evaluator records each returned observation under
the current measurement node's name.

BinaryBiomarker
---------------

.. autoclass:: BinaryBiomarker
   :members:
   :undoc-members:
   :show-inheritance:

``sensitivity`` is the probability of a positive reading for a true-positive
marker; ``specificity`` is the probability of a negative reading for a
true-negative marker. Both must be finite and lie between zero and one.
The selected ``marker`` must exist in every evaluated stratum. Observations
are Python booleans.
