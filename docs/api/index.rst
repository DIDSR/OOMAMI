API reference
=============

.. py:module:: oomami

All public objects listed below can be imported directly from ``oomami``.
The documentation build reads function signatures, class members, and
docstrings from the package. This reference covers every name in
``oomami.__all__``.

.. toctree::
   :maxdepth: 1

   population
   state
   schema
   treatment
   analysis
   plotting

.. autosummary::
   :nosignatures:

   Population
   Stratum
   BiomarkerModel
   BinaryBiomarker
   StateModel
   WeibullSurvival
   TabulatedSurvival
   StratifiedSurvival
   StateNode
   MeasurementNode
   TreatmentNode
   TreatmentSchema
   binary_schema
   TreatmentModel
   BinarySwitchRule
   evaluate
   compare_strategies
   AnalysisResult
   OutcomeResult
   RMSTComparison
   roc_surface
   ROCResult
   plot_roc
   plot_roc_change
   plot
