"""Immutable schema nodes matching the state/measurement/rule design diagram."""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import isclose, isfinite
from types import MappingProxyType
from typing import Mapping, Union

from .biomarker import BiomarkerModel, BinaryBiomarker
from .state import StateModel
from .treatment import BinarySwitchRule, TreatmentModel


@dataclass(frozen=True, eq=False)
class StateNode:
    """Represent a survival segment, ending in an outcome if ``next`` is omitted."""

    model: StateModel
    next: Node | None = None
    name: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, eq=False)
class MeasurementNode:
    """Record a measurement under this node's name, then continue."""

    model: BiomarkerModel
    next: Node
    name: str | None = field(default=None, kw_only=True)


@dataclass(frozen=True, eq=False)
class TreatmentNode:
    """Select a child using only the observed measurement history."""

    model: TreatmentModel
    branches: Mapping[str, Node]
    name: str | None = field(default=None, kw_only=True)

    def __post_init__(self):
        object.__setattr__(self, "branches", MappingProxyType(dict(self.branches)))


Node = Union[StateNode, MeasurementNode, TreatmentNode]


@dataclass(frozen=True)
class TreatmentSchema:
    """Represent an adaptive therapy as a rooted acyclic graph.

    Branches can share nodes. Measurements and treatment decisions are assumed
    to be instantaneous. State intervals must be contiguous and start at zero
    on every path. Each intermediate segment ends at the next decision.
    Outcome nodes must define survival through the analysis horizon ``tau``.

    Unnamed nodes receive names such as state_1, measurement_1, and rule_1 in
    traversal order, skipping names already assigned. The schema creates
    named copies of the input nodes and leaves the originals unchanged.
    """

    root: Node
    name: str = "Therapy Schema"
    _names: Mapping[Node, str] = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        # Reserve explicit names before allocating any defaults. Keep the
        # caller's immutable nodes untouched so sharing across schemas is safe.
        originals, reserved = {}, {}

        def collect(node, active):
            if not isinstance(node, (StateNode, MeasurementNode, TreatmentNode)):
                raise ValueError("All graph children must be schema nodes.")
            if id(node) in active:
                raise ValueError("Schema contains a cycle.")
            if node in originals:
                return
            if node.name is not None:
                if not isinstance(node.name, str) or not node.name:
                    raise ValueError("Explicit node names must be nonempty strings.")
                if node.name in reserved:
                    raise ValueError(f"Duplicate node name: {node.name!r}.")
                reserved[node.name] = node
            originals[node] = node.name
            children = node.branches.values() if isinstance(node, TreatmentNode) else (
                () if node.next is None else (node.next,))
            for child in children:
                collect(child, active | {id(node)})

        collect(self.root, frozenset())
        counters = {StateNode: 0, MeasurementNode: 0, TreatmentNode: 0}
        prefixes = {StateNode: "state", MeasurementNode: "measurement", TreatmentNode: "rule"}
        used = set(reserved)
        for node, name in originals.items():
            if name is None:
                kind = next(kind for kind in counters if isinstance(node, kind))
                while True:
                    counters[kind] += 1
                    name = f"{prefixes[kind]}_{counters[kind]}"
                    if name not in used:
                        break
                used.add(name)
                originals[node] = name

        bound = {}

        def bind(node):
            if node not in bound:
                changes = {"name": originals[node]}
                if isinstance(node, TreatmentNode):
                    changes["branches"] = {key: bind(child) for key, child in node.branches.items()}
                elif node.next is not None:
                    changes["next"] = bind(node.next)
                bound[node] = replace(node, **changes)
            return bound[node]

        object.__setattr__(self, "root", bind(self.root))
        object.__setattr__(self, "_names", MappingProxyType({
            **originals, **{bound[node]: name for node, name in originals.items()}}))
        self.validate()

    def name_of(self, node: Node) -> str:
        """Return an original or bound node's name within this schema.

        The schema creates named copies of its input nodes. An unnamed input
        node keeps ``name=None``. Its assigned name may differ between schemas.
        """
        return self._names[node]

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
                        raise ValueError("Intermediate states need a finite stop time.")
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
                if isinstance(node.model, BinarySwitchRule) and node.model.measurement is None and not measured:
                    raise ValueError(f"Rule {node.name!r} requires a preceding measurement.")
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
    def outcomes(self) -> Mapping[str, StateNode]:
        """Return the treatment outcome nodes, which are states without a successor."""
        return MappingProxyType({name: node for name, node in self.nodes.items()
                                 if isinstance(node, StateNode) and node.next is None})


def binary_schema(positive: StateModel, negative: StateModel,
                  biomarker: BinaryBiomarker, *, name: str = "Therapy Schema") -> TreatmentSchema:
    """Create a schema in which a positive assay selects A and a negative assay selects E."""
    return TreatmentSchema(
        MeasurementNode(biomarker,
                        TreatmentNode(BinarySwitchRule("assay"), {
                            "positive": StateNode(positive, name="A"),
                            "negative": StateNode(negative, name="E"),
                        }, name="switch"), name="assay"), name=name)
