Evaluation and results
======================

.. currentmodule:: oomami

evaluate
--------

.. autofunction:: evaluate

``tau`` must be finite and nonnegative. All time quantities use the same unit.
Returns an `AnalysisResult`. Invalid schema support, missing stratum models,
and invalid measurement probabilities or state outputs raise ``ValueError``.

compare_strategies
------------------

.. autofunction:: compare_strategies

Returns left minus right in an `RMSTComparison` with
``estimand="strategy_rmst"``. A different population or horizon raises
``ValueError``.

AnalysisResult
--------------

.. autoclass:: AnalysisResult
   :members:
   :undoc-members:
   :exclude-members: _routes

Obtain this object from `evaluate`. ``name`` is the schema name, ``tau`` is
the analysis horizon, ``population`` is the evaluated population, and ``rmst``
is the whole-strategy RMST. ``outcomes`` is a read-only mapping of terminal
state names to `OutcomeResult` objects.

``survival(times, outcome=None)`` accepts scalar or array-like times between
zero and ``tau``. An unknown outcome raises ``KeyError``; unreachable outcome
curves raise ``ValueError``.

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
quantities; ``delta_rmst`` is always left minus right. ``estimand`` is
``strategy_rmst``, ``path_rmst``, or ``remaining_rmst``.
