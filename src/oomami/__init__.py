"""OOMAMI: composable biomarker-driven treatment schemas and RMST analysis."""
from .analysis import AnalysisResult, LeafResult, RMSTComparison, compare_strategies, evaluate
from .biomarker import BiomarkerModel, BinaryBiomarker, Population, Stratum
from .presentation import PresentationModel
from .schema import MeasurementNode, StateNode, TreatmentNode, TreatmentSchema, binary_schema
from .state import StateModel, StratifiedSurvival, TabulatedSurvival, WeibullSurvival
from .treatment import BinarySwitchRule, TreatmentModel

__version__ = "0.1.0"
__all__ = [
    "AnalysisResult", "BiomarkerModel", "BinaryBiomarker", "BinarySwitchRule",
    "LeafResult", "MeasurementNode", "Population", "PresentationModel", "RMSTComparison",
    "StateModel", "StateNode", "StratifiedSurvival", "Stratum", "TabulatedSurvival",
    "TreatmentModel", "TreatmentNode", "TreatmentSchema", "WeibullSurvival", "binary_schema",
    "compare_strategies", "evaluate",
]
