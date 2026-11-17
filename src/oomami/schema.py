"""Immutable schema nodes matching the state/measurement/rule design diagram."""
from __future__ import annotations

from dataclasses import dataclass
from math import isclose, isfinite
from types import MappingProxyType
from typing import Mapping, Union

from .biomarker import BiomarkerModel, BinaryBiomarker
from .state import StateModel
from .treatment import BinarySwitchRule, TreatmentModel


@dataclass(frozen=True, eq=False)
class StateNode:
    """A survival segment; a state node without ``next`` is an outcome leaf."""

    name: str
    model: StateModel
    next: Node | None = None


@dataclass(frozen=True, eq=False)
class MeasurementNode:
    """Record a measurement under this node's name, then continue."""

    name: str
    model: BiomarkerModel
    next: Node


@dataclass(frozen=True, eq=False)
class TreatmentNode:
    """Select a child using only the observed measurement history."""

    name: str
    model: TreatmentModel
    branches: Mapping[str, Node]

    def __post_init__(self):
        object.__setattr__(self, "branches", MappingProxyType(dict(self.branches)))


Node = Union[StateNode, MeasurementNode, TreatmentNode]


@dataclass(frozen=True)
class TreatmentSchema:
    """A rooted acyclic graph; ordinary trees and shared subtrees are supported.

    Measurements and rules take no time. State segments must cover contiguous
    intervals starting at zero on every route. A nonterminal segment's stop is
    the time of the next decision. Terminal states must cover the analysis tau.
    """

    root: Node
    name: str = "strategy"

    def __post_init__(self):
        self.validate()

    def validate(self) -> None:
        names = {}

        def visit(node, time, measured, active):
            if not isinstance(node, (StateNode, MeasurementNode, TreatmentNode)):
                raise ValueError("All graph children must be schema nodes.")
            if id(node) in active:
                raise ValueError("Schema contains a cycle.")
            if not isinstance(node.name, str) or not node.name:
                raise ValueError("Every node needs a nonempty string name.")
            if node.name in names and names[node.name] is not node:
                raise ValueError(f"Duplicate node name: {node.name!r}.")
            names[node.name] = node
            active = active | {id(node)}

            if isinstance(node, StateNode):
                if not isinstance(node.model, StateModel):
                    raise ValueError("StateNode requires a StateModel.")
                if not isclose(node.model.start, time, rel_tol=0, abs_tol=1e-12):
                    raise ValueError(f"State {node.name!r} must start at {time}; intervals must be contiguous.")
                if node.next is not None:
                    if not isfinite(node.model.stop):
                        raise ValueError("Nonterminal states need a finite stop time.")
                    visit(node.next, node.model.stop, measured, active)
            elif isinstance(node, MeasurementNode):
                if not isinstance(node.model, BiomarkerModel):
                    raise ValueError("MeasurementNode requires a BiomarkerModel.")
                if node.name in measured:
                    raise ValueError("A measurement name cannot be overwritten on a route.")
                visit(node.next, time, measured | {node.name}, active)
            else:
                if not isinstance(node.model, TreatmentModel):
                    raise ValueError("TreatmentNode requires a TreatmentModel.")
                missing = set(node.model.measurements) - measured
                if missing:
                    raise ValueError(f"Rule {node.name!r} references unmeasured nodes: {sorted(missing)}.")
                if not node.model.branches or set(node.branches) != set(node.model.branches):
                    raise ValueError(f"Branches for {node.name!r} must match the rule's declared branches.")
                for child in node.branches.values():
                    visit(child, time, measured, active)

        visit(self.root, 0.0, frozenset(), frozenset())

    @property
    def nodes(self) -> Mapping[str, Node]:
        nodes = {}

        def collect(node):
            if node.name in nodes:
                return
            nodes[node.name] = node
            if isinstance(node, TreatmentNode):
                for child in node.branches.values():
                    collect(child)
            elif node.next is not None:
                collect(node.next)

        collect(self.root)
        return MappingProxyType(nodes)

    @property
    def leaves(self) -> Mapping[str, StateNode]:
        return MappingProxyType({name: node for name, node in self.nodes.items()
                                 if isinstance(node, StateNode) and node.next is None})


def binary_schema(positive: StateModel, negative: StateModel,
                  biomarker: BinaryBiomarker, *, name: str = "adaptive") -> TreatmentSchema:
    """Notebook topology: one assay, positive -> A, negative -> E."""
    return TreatmentSchema(
        MeasurementNode("assay", biomarker,
                        TreatmentNode("switch", BinarySwitchRule("assay"), {
                            "positive": StateNode("A", positive),
                            "negative": StateNode("E", negative),
                        })), name=name)
