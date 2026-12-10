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
class OutcomeResult:
    """Summarize the analysis for one treatment outcome node.

    ``route_probability`` is the probability of potential routing to this
    outcome, ignoring death. ``reach_probability`` is the probability of
    reaching the outcome alive. Neither is a treatment randomization probability.

    ``path_rmst`` integrates survival from study entry to tau, conditional on
    potential routing to this outcome. ``remaining_rmst`` integrates survival
    from outcome entry to tau among patients who reach the state alive.
    Conditional quantities are NaN when their conditioning probability is zero.

    ``rmst_contribution`` is this outcome's contribution to the strategy RMST,
    including earlier segments. Contributions sum to the strategy RMST.
    Outcome comparisons are descriptive because routing changes group composition.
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
    outcomes: Mapping[str, OutcomeResult]
    _routes: tuple[_Route, ...] = field(repr=False)

    def survival(self, times, *, outcome: str | None = None):
        """Return strategy survival or survival conditional on potential routing.

        Outcome curves begin at study entry and are conditional on potential
        routing to that outcome. For RMST among patients who reach the outcome
        alive, use ``outcomes[name].remaining_rmst``.
        """
        times = np.asarray(times, dtype=float)
        if np.any(~np.isfinite(times)) or np.any(times < 0) or np.any(times > self.tau):
            raise ValueError("Survival times must lie between zero and analysis tau.")
        if outcome is not None and outcome not in self.outcomes:
            raise KeyError(outcome)
        routes = self._routes if outcome is None else tuple(r for r in self._routes if r.states[-1].name == outcome)
        mass = sum(r.weight for r in routes)
        if mass == 0:
            raise ValueError("Conditional survival is undefined for an unreachable outcome.")
        return sum((r.weight * r.survival(times) for r in routes), np.zeros_like(times)) / mass

    def compare_outcomes(self, left: str, right: str, *, metric: str = "path_rmst") -> RMSTComparison:
        """Return the left outcome's RMST minus the right outcome's RMST.

        Choose ``path_rmst`` or ``remaining_rmst``. The default uses a common
        baseline and horizon. Comparisons of remaining RMST may use different
        integration start times if outcome entry times differ. These comparisons
        describe selected groups and do not estimate a causal treatment effect.
        """
        if metric not in ("path_rmst", "remaining_rmst"):
            raise ValueError("metric must be 'path_rmst' or 'remaining_rmst'.")
        a, b = getattr(self.outcomes[left], metric), getattr(self.outcomes[right], metric)
        if not isfinite(a) or not isfinite(b):
            raise ValueError("Cannot compare an outcome with zero conditioning probability.")
        return RMSTComparison(left, right, self.tau, a, b, a - b, metric)

    def pairwise(self, *, metric: str = "path_rmst") -> tuple[RMSTComparison, ...]:
        """Compare every pair with nonzero conditioning probability."""
        if metric not in ("path_rmst", "remaining_rmst"):
            raise ValueError("metric must be 'path_rmst' or 'remaining_rmst'.")
        names = [name for name, result in self.outcomes.items() if isfinite(getattr(result, metric))]
        return tuple(self.compare_outcomes(a, b, metric=metric) for a, b in combinations(names, 2))


def evaluate(schema: TreatmentSchema, population: Population, tau: float) -> AnalysisResult:
    """Evaluate a schema through a finite time horizon measured from study entry.

    All outcome segments must begin at or before tau and define survival through
    tau, even if their routing probability is zero. This requirement detects
    incomplete schemas even when an assay has perfect sensitivity or
    specificity. Survival curves are not extrapolated beyond their defined range.
    """
    schema.validate()
    if not isfinite(tau) or tau < 0:
        raise ValueError("tau must be finite and nonnegative.")
    outcome_nodes = schema.outcomes
    for node in schema.nodes.values():
        if isinstance(node, StateNode):
            if isinstance(node.model, StratifiedSurvival):
                missing = {s.name for s in population.strata} - node.model.models.keys()
                if missing:
                    raise ValueError(f"State {node.name!r} lacks models for strata {sorted(missing)}.")
        if node.name in outcome_nodes and not node.model.start <= tau <= node.model.stop:
            raise ValueError(f"Outcome {node.name!r} must start by tau and support tau.")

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

    totals = {name: [0.0, 0.0, 0.0, 0.0] for name in outcome_nodes}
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

    outcomes = {}
    for name, (mass, reach, contribution, remaining) in totals.items():
        outcomes[name] = OutcomeResult(
            name, outcome_nodes[name].model.start, mass, reach,
            contribution / mass if mass > 0 else np.nan,
            remaining / reach if reach > 0 else np.nan, contribution)
    return AnalysisResult(schema.name, tau, population, sum(x.rmst_contribution for x in outcomes.values()),
                          MappingProxyType(outcomes), tuple(routes))


def compare_strategies(left: AnalysisResult, right: AnalysisResult) -> RMSTComparison:
    """Compare complete treatment rules on the same population and time horizon.

    Use this to compare complete treatment strategies on one population. Outcome
    differences alone generally compare differently selected patient groups.
    """
    if left.tau != right.tau or left.population != right.population:
        raise ValueError("Strategy comparisons require the same population and tau.")
    return RMSTComparison(left.name, right.name, left.tau, left.rmst, right.rmst,
                          left.rmst - right.rmst, "strategy_rmst")
