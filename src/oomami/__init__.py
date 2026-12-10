"""OOMAMI: composable biomarker-driven treatment schemas and RMST analysis."""
from .analysis import AnalysisResult, OutcomeResult, RMSTComparison, compare_strategies, evaluate
from .biomarker import BiomarkerModel, BinaryBiomarker, Population, Stratum
from .plotting import plot, plot_roc, plot_roc_change
from .roc import ROCResult, roc_surface
from .schema import MeasurementNode, StateNode, TreatmentNode, TreatmentSchema, binary_schema
from .state import StateModel, StratifiedSurvival, TabulatedSurvival, WeibullSurvival
from .treatment import BinarySwitchRule, TreatmentModel

__version__ = "0.1.0"
__all__ = [
    "AnalysisResult", "BiomarkerModel", "BinaryBiomarker", "BinarySwitchRule",
    "OutcomeResult", "MeasurementNode", "Population", "RMSTComparison",
    "StateModel", "StateNode", "StratifiedSurvival", "Stratum", "TabulatedSurvival",
    "TreatmentModel", "TreatmentNode", "TreatmentSchema", "WeibullSurvival", "binary_schema",
    "ROCResult", "compare_strategies", "evaluate", "plot", "plot_roc", "plot_roc_change", "roc_surface",
]
