"""Node-specific ROC utility for complete adaptive treatment strategies."""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.stats import norm

from .analysis import AnalysisResult, compare_strategies, evaluate
from .biomarker import BinaryBiomarker, Population
from .schema import MeasurementNode, TreatmentNode, TreatmentSchema


@dataclass(frozen=True)
class ROCResult:
    """Store population RMST gains as one binary measurement's accuracy varies.

    Times and gains use the simulation's time unit. Other measurements, rules,
    survival models, population weights, and the absolute horizon remain fixed.
    Obtain this object with :func:`roc_surface`.
    """

    measurement: str
    marker: str
    tau: float
    sensitivity: float
    specificity: float
    reference_rmst: float
    reference_label: str
    corner_rmsts: tuple[float, float, float, float]
    curve_fpr: np.ndarray
    curve_tpr: np.ndarray
    curve_label: str

    def strategy_rmst(self, false_positive_rate, true_positive_rate):
        """Return strategy RMST from study entry to tau at the given ROC coordinates."""
        fpr, tpr = np.broadcast_arrays(np.asarray(false_positive_rate, dtype=float),
                                       np.asarray(true_positive_rate, dtype=float))
        if (np.any(~np.isfinite(fpr)) or np.any(~np.isfinite(tpr))
                or np.any((fpr < 0) | (fpr > 1)) or np.any((tpr < 0) | (tpr > 1))):
            raise ValueError("ROC coordinates must be finite and lie in [0, 1].")
        r00, r10, r01, r11 = self.corner_rmsts
        return ((1 - fpr) * (1 - tpr) * r00 + fpr * (1 - tpr) * r10
                + (1 - fpr) * tpr * r01 + fpr * tpr * r11)

    def pragmatic_effect(self, false_positive_rate, true_positive_rate):
        """Return strategy RMST minus the fixed reference strategy's RMST."""
        return self.strategy_rmst(false_positive_rate, true_positive_rate) - self.reference_rmst

    def pragmatic_effect_change(self, false_positive_rate, true_positive_rate):
        """Return the change in pragmatic effect from the current assay accuracy.

        This equals strategy RMST at the supplied coordinates minus strategy
        RMST at the configured sensitivity and specificity. The fixed treatment
        comparator cancels, so the change is independent of its selection.
        The result is exactly zero at the current operating point. The method
        accepts scalars or arrays.
        """
        current = self.strategy_rmst(1 - self.specificity, self.sensitivity)
        return self.strategy_rmst(false_positive_rate, true_positive_rate) - current

    @property
    def operating_effect(self) -> float:
        """Return pragmatic effect at the assay's configured sensitivity and specificity."""
        return float(self.pragmatic_effect(1 - self.specificity, self.sensitivity))

    @property
    def optimum(self) -> tuple[float, float, float] | None:
        """Return the best sampled (FPR, TPR, gain), including the ROC endpoints.

        For supplied ROC data, the optimum is selected from the supplied points
        and endpoints. For the assumed binormal curve, it is selected from a
        numerical grid. The result is None when no ROC curve is available.
        """
        if not self.curve_fpr.size:
            return None
        gains = self.pragmatic_effect(self.curve_fpr, self.curve_tpr)
        index = int(np.argmax(gains))
        return float(self.curve_fpr[index]), float(self.curve_tpr[index]), float(gains[index])


def _with_assay(schema, measurement, sensitivity, specificity):
    """Copy a DAG, replacing only the selected assay and retaining node names."""
    copies = {}

    def copy(node):
        if node not in copies:
            changes = {}
            if node.name == measurement:
                changes["model"] = replace(node.model, sensitivity=sensitivity, specificity=specificity)
            if isinstance(node, TreatmentNode):
                changes["branches"] = {key: copy(child) for key, child in node.branches.items()}
            elif node.next is not None:
                changes["next"] = copy(node.next)
            copies[node] = replace(node, **changes)
        return copies[node]

    return TreatmentSchema(copy(schema.root), name=schema.name)


def roc_surface(schema: TreatmentSchema, population: Population, tau: float,
                measurement: str | MeasurementNode, *,
                comparator: str | AnalysisResult = "positive",
                roc: tuple | None = None) -> ROCResult:
    """Compute pragmatic effect over ROC space for a binary measurement node.

    ``measurement`` is a node name, an original MeasurementNode, or its named
    copy in the schema. Only that node's BinaryBiomarker sensitivity and
    specificity vary. Four schema evaluations give the corners of ROC space.
    Interpolation is exact because each path visits this measurement at most
    once. The calculation accounts for earlier survival, correlations between
    latent biomarkers, later decisions, assays that depend on observed history,
    repeated measurements of a biomarker, and shared nodes.

    ``comparator='positive'`` forces a positive reading at this node for everyone
    who reaches it (the paper's all-A comparator in a one-decision schema).
    ``'negative'`` forces a negative reading, and ``'best_uniform'`` chooses
    whichever of these two strategies has the higher RMST. All other nodes
    retain their configured behavior. Pass an AnalysisResult to use a different
    fixed comparator evaluated in the same population through the same tau.
    Gains are evaluated over the population at study entry and include earlier
    survival and the probability of reaching the selected node.

    ``roc=(fpr, tpr)`` supplies ordered ROC samples in [0, 1]. The endpoints
    (0, 0) and (1, 1) are added. Without a supplied curve, the function assumes
    an equal-variance binormal ROC through the configured operating point,
    as in the reference paper. A
    single operating point does not identify an empirical ROC. At sensitivity
    or specificity boundaries this assumption is undefined, so only the
    surface and operating point are available unless ROC samples are supplied.

    The source schema and models are never modified. Custom nonbinary assay
    models are not supported because they do not define sensitivity and specificity.
    """
    if not isinstance(schema, TreatmentSchema):
        raise TypeError("roc_surface expects a TreatmentSchema.")
    schema.validate()
    if isinstance(measurement, MeasurementNode):
        measurement = schema.name_of(measurement)
    node = schema.nodes[measurement]
    if not isinstance(node, MeasurementNode) or not isinstance(node.model, BinaryBiomarker):
        raise ValueError("Select a MeasurementNode with a BinaryBiomarker model.")
    if isinstance(comparator, str):
        if comparator not in ("positive", "negative", "best_uniform"):
            raise ValueError("comparator must be 'positive', 'negative', 'best_uniform', or an AnalysisResult.")
    elif not isinstance(comparator, AnalysisResult):
        raise TypeError("comparator must be a treatment rule name or an AnalysisResult.")

    eta, zeta = node.model.sensitivity, node.model.specificity
    if roc is None:
        if 0 < eta < 1 and 0 < zeta < 1:
            d_prime = norm.ppf(eta) + norm.ppf(zeta)
            fpr = np.unique(np.r_[0., norm.cdf(np.linspace(-8, 8, 1001)), 1 - zeta, 1.])
            tpr = norm.cdf(norm.ppf(fpr) + d_prime)
            curve_label = "Assumed binormal ROC"
        else:
            fpr, tpr = np.array([]), np.array([])
            curve_label = "ROC unspecified at boundary operating point"
    else:
        fpr, tpr = (np.array(values, dtype=float, copy=True) for values in roc)
        if (fpr.ndim != 1 or tpr.ndim != 1 or fpr.size != tpr.size or fpr.size < 2
                or np.any(~np.isfinite(fpr)) or np.any(~np.isfinite(tpr))
                or np.any((fpr < 0) | (fpr > 1)) or np.any((tpr < 0) | (tpr > 1))
                or np.any(np.diff(fpr) < 0) or np.any(np.diff(tpr) < 0)):
            raise ValueError("Supply equally sized, ordered, finite 1D FPR/TPR arrays in [0, 1] with at least two points.")
        fpr, tpr = np.r_[0., fpr, 1.], np.r_[0., tpr, 1.]
        curve_label = "Supplied ROC"
    fpr.setflags(write=False)
    tpr.setflags(write=False)

    corners = tuple(evaluate(_with_assay(schema, measurement, sensitivity, 1 - fp), population, tau)
                    for fp, sensitivity in ((0, 0), (1, 0), (0, 1), (1, 1)))
    rmsts = tuple(result.rmst for result in corners)
    if isinstance(comparator, AnalysisResult):
        compare_strategies(corners[0], comparator)  # Check population and horizon.
        reference, label = comparator.rmst, comparator.name
    else:
        reference = {"positive": rmsts[3], "negative": rmsts[0],
                     "best_uniform": max(rmsts[0], rmsts[3])}[comparator]
        label = {"positive": f"all-positive at {measurement}",
                 "negative": f"all-negative at {measurement}",
                 "best_uniform": f"best uniform reading at {measurement}"}[comparator]
    return ROCResult(measurement, node.model.marker, tau, eta, zeta, reference, label,
                     rmsts, fpr, tpr, curve_label)
