"""Exact finite-mixture RMST evaluation of arbitrary acyclic schemas.

The engine enumerates latent strata and measurement histories, rather than
simulating patients. Assay probabilities are conditional on stratum/history;
event time and measurement errors are conditionally independent given these.
The number of histories can grow exponentially with the number of assays.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations
from math import isclose, isfinite
from types import MappingProxyType
from typing import Mapping

import numpy as np

from .biomarker import Population
from .schema import MeasurementNode, StateNode, TreatmentNode, TreatmentSchema
from .state import StateModel, StratifiedSurvival


@dataclass(frozen=True)
class RMSTComparison:
    left: str
    right: str
    tau: float
    left_rmst: float
    right_rmst: float
    delta_rmst: float
    estimand: str


@dataclass(frozen=True)
class LeafResult:
    """Outcome summary for one terminal state.

    ``route_probability`` is the baseline mass of potential assay histories
    ending here, ignoring death. ``reach_probability`` includes survival to
    this leaf's start. Neither is a treatment randomization probability.

    ``path_rmst`` integrates the full baseline-to-tau trajectory conditional
    on potential routing here. ``remaining_rmst`` integrates start-to-tau
    survival among patients who actually reach this state alive. Undefined
    conditional quantities for zero-mass leaves are NaN.

    ``rmst_contribution`` allocates baseline path RMST to this leaf; these
    contributions sum to the whole strategy RMST, including earlier segments.
    Leaf contrasts are descriptive, since routing changes subgroup composition.
    """

    name: str
    start: float
    route_probability: float
    reach_probability: float
    path_rmst: float
    remaining_rmst: float
    rmst_contribution: float


@dataclass(frozen=True)
class _Route:
    stratum: str
    weight: float
    states: tuple[StateNode, ...]

    def survival(self, times):
        values = np.ones_like(times, dtype=float)
        for node in self.states:
            model = node.model
            active = times >= model.start
            values[active] *= model.survival(np.minimum(times[active], model.stop), self.stratum)
        return values


@dataclass(frozen=True)
class AnalysisResult:
    name: str
    tau: float
    population: Population
    rmst: float
    leaves: Mapping[str, LeafResult]
    _routes: tuple[_Route, ...] = field(repr=False)

    def survival(self, times, *, leaf: str | None = None):
        """Strategy survival, or baseline path survival conditional on a leaf.

        Leaf curves use potential routing, not survival conditioning at entry.
        For entry-conditioned outcomes use ``leaves[name].remaining_rmst``.
        """
        times = np.asarray(times, dtype=float)
        if np.any(~np.isfinite(times)) or np.any(times < 0) or np.any(times > self.tau):
            raise ValueError("Survival times must lie between zero and analysis tau.")
        if leaf is not None and leaf not in self.leaves:
            raise KeyError(leaf)
        routes = self._routes if leaf is None else tuple(r for r in self._routes if r.states[-1].name == leaf)
        mass = sum(r.weight for r in routes)
        if mass == 0:
            raise ValueError("Conditional survival is undefined for an unreachable leaf.")
        return sum((r.weight * r.survival(times) for r in routes), np.zeros_like(times)) / mass

    def compare_leaves(self, left: str, right: str, *, metric: str = "path_rmst") -> RMSTComparison:
        """Return left minus right; choose path_rmst or remaining_rmst.

        The default uses a common baseline and horizon. Remaining-RMST contrasts
        may have different lower integration limits if leaf start times differ.
        These selected-group contrasts do not estimate a causal treatment effect.
        """
        if metric not in ("path_rmst", "remaining_rmst"):
            raise ValueError("metric must be 'path_rmst' or 'remaining_rmst'.")
        a, b = getattr(self.leaves[left], metric), getattr(self.leaves[right], metric)
        if not isfinite(a) or not isfinite(b):
            raise ValueError("Cannot compare a leaf with zero conditioning probability.")
        return RMSTComparison(left, right, self.tau, a, b, a - b, metric)

    def pairwise(self, *, metric: str = "path_rmst") -> tuple[RMSTComparison, ...]:
        """Compare every pair with nonzero conditioning probability."""
        if metric not in ("path_rmst", "remaining_rmst"):
            raise ValueError("metric must be 'path_rmst' or 'remaining_rmst'.")
        names = [name for name, result in self.leaves.items() if isfinite(getattr(result, metric))]
        return tuple(self.compare_leaves(a, b, metric=metric) for a, b in combinations(names, 2))


def evaluate(schema: TreatmentSchema, population: Population, tau: float) -> AnalysisResult:
    """Evaluate a schema at a common finite absolute-time horizon.

    All terminal segments must have begun by tau and support tau, including
    zero-probability leaves. This catches incomplete schema specifications even
    at perfect-assay boundaries. No unsupported curve extrapolation is used.
    """
    schema.validate()
    if not isfinite(tau) or tau < 0:
        raise ValueError("tau must be finite and nonnegative.")
    leaf_nodes = schema.leaves
    for node in schema.nodes.values():
        if isinstance(node, StateNode):
            if isinstance(node.model, StratifiedSurvival):
                missing = {s.name for s in population.strata} - node.model.models.keys()
                if missing:
                    raise ValueError(f"State {node.name!r} lacks models for strata {sorted(missing)}.")
        if node.name in leaf_nodes and not node.model.start <= tau <= node.model.stop:
            raise ValueError(f"Leaf {node.name!r} must start by tau and support tau.")

    routes = []

    def walk(node, stratum, weight, history, states):
        if isinstance(node, StateNode):
            states = states + (node,)
            if node.next is None:
                routes.append(_Route(stratum.name, weight, states))
            else:
                walk(node.next, stratum, weight, history, states)
        elif isinstance(node, MeasurementNode):
            probabilities = dict(node.model.probabilities(stratum, MappingProxyType(history)))
            if (not probabilities or any(not isfinite(p) or p < 0 or p > 1 for p in probabilities.values())
                    or not isclose(sum(probabilities.values()), 1, rel_tol=0, abs_tol=1e-12)):
                raise ValueError(f"Measurement {node.name!r} returned invalid probabilities.")
            for value, probability in probabilities.items():
                if probability > 0:
                    walk(node.next, stratum, weight * probability,
                         {**history, node.name: value}, states)
        elif isinstance(node, TreatmentNode):
            branch = node.model.choose(MappingProxyType(history))
            if branch not in node.branches:
                raise ValueError(f"Rule {node.name!r} selected undeclared branch {branch!r}.")
            walk(node.branches[branch], stratum, weight, history, states)

    for stratum in population.strata:
        if stratum.weight > 0:
            walk(schema.root, stratum, stratum.weight, {}, ())

    totals = {name: [0.0, 0.0, 0.0, 0.0] for name in leaf_nodes}
    cache = {}

    def segment(model: StateModel, stratum, end):
        key = (id(model), stratum, end)
        if key not in cache:
            area = model.rmst(end, stratum)
            survival = float(model.survival(end, stratum))
            if (not isfinite(area) or not 0 <= area <= end - model.start + 1e-9
                    or not isfinite(survival) or not 0 <= survival <= 1):
                raise ValueError("State model returned invalid survival or RMST.")
            cache[key] = (area, survival)
        return cache[key]

    for route in routes:
        alive, area = 1.0, 0.0
        entry_alive, remaining = 1.0, 0.0
        for node in route.states:
            part, survival = segment(node.model, route.stratum, min(tau, node.model.stop))
            if node is route.states[-1]:
                entry_alive, remaining = alive, part
            area += alive * part
            alive *= survival
        total = totals[route.states[-1].name]
        total[0] += route.weight
        total[1] += route.weight * entry_alive
        total[2] += route.weight * area
        total[3] += route.weight * entry_alive * remaining

    leaves = {}
    for name, (mass, reach, contribution, remaining) in totals.items():
        leaves[name] = LeafResult(name, leaf_nodes[name].model.start, mass, reach,
                                  contribution / mass if mass > 0 else np.nan,
                                  remaining / reach if reach > 0 else np.nan, contribution)
    return AnalysisResult(schema.name, tau, population, sum(x.rmst_contribution for x in leaves.values()),
                          MappingProxyType(leaves), tuple(routes))


def compare_strategies(left: AnalysisResult, right: AnalysisResult) -> RMSTComparison:
    """Compare complete policies on the same population and time horizon.

    Use this for notebook-style adaptive versus treat-all comparisons. Leaf
    differences alone generally compare differently selected patient groups.
    """
    if left.tau != right.tau or left.population != right.population:
        raise ValueError("Strategy comparisons require the same population and tau.")
    return RMSTComparison(left.name, right.name, left.tau, left.rmst, right.rmst,
                          left.rmst - right.rmst, "strategy_rmst")
