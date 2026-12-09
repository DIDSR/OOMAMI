API reference
=============

.. py:module:: oomami

All public objects below are available directly from ``oomami``. Signatures,
class members, and implementation docstrings are read from the package during
the documentation build. The reference covers every name in ``oomami.__all__``.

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
   plot
