Evaluation and results
======================

.. currentmodule:: oomami

evaluate
--------

.. autofunction:: evaluate

``tau`` must be finite and nonnegative. All time quantities use the same unit.
The function returns an `AnalysisResult`. It raises ``ValueError`` if the
schema does not cover the analysis horizon, a stratum model is missing, or
measurement probabilities or survival values are invalid.

compare_strategies
------------------

.. autofunction:: compare_strategies

The function returns the left strategy's RMST minus the right strategy's RMST
in an `RMSTComparison` with ``estimand="strategy_rmst"``. It raises
``ValueError`` if the populations or time horizons differ.

AnalysisResult
--------------

.. autoclass:: AnalysisResult
   :members:
   :undoc-members:
   :exclude-members: _routes

`evaluate` returns this object. ``name`` is the schema name, ``tau`` is
the analysis horizon, ``population`` is the evaluated population, and ``rmst``
is the whole-strategy RMST. ``outcomes`` is a read-only mapping of terminal
state names to `OutcomeResult` objects.

``survival(times, outcome=None)`` accepts scalar or array-like times between
zero and ``tau``. An unknown outcome raises ``KeyError``. Requesting a survival
curve for an outcome with zero routing probability raises ``ValueError``.

``compare_outcomes`` and ``pairwise`` accept ``metric="path_rmst"`` or
``metric="remaining_rmst"``. Explicit comparisons require defined conditional
RMST values. ``pairwise`` skips outcomes with undefined values.

OutcomeResult
-------------

.. autoclass:: OutcomeResult
   :members:
   :undoc-members:

``name`` identifies the terminal state and ``start`` is its absolute entry time.
See :doc:`../analysis` for the interpretation of all probability and RMST fields.

RMSTComparison
--------------

.. autoclass:: RMSTComparison
   :members:
   :undoc-members:

``left`` and ``right`` identify the strategies or outcome groups. ``tau`` is
the common absolute horizon. ``left_rmst`` and ``right_rmst`` hold the selected
quantities. ``delta_rmst`` is always the left value minus the right value.
``estimand`` is
``strategy_rmst``, ``path_rmst``, or ``remaining_rmst``.
