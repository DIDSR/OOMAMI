"""Matplotlib diagrams of state, measurement, and treatment-rule schemas."""
from __future__ import annotations

from collections import Counter, deque
from textwrap import fill
from typing import TYPE_CHECKING

from .schema import MeasurementNode, StateNode, TreatmentNode, TreatmentSchema
from .treatment import BinarySwitchRule

if TYPE_CHECKING:
    from matplotlib.axes import Axes


def _children(node):
    if isinstance(node, TreatmentNode):
        return tuple(node.branches.items())
    return () if node.next is None else ((None, node.next),)


def _positions(schema, row_gap):
    """Order branches vertically and use longest-path depth for DAG columns."""
    nodes = schema.nodes
    incoming = Counter(child.name for node in nodes.values() for _, child in _children(node))
    pending = deque(name for name in nodes if incoming[name] == 0)
    depths = {name: 0 for name in pending}
    order = []
    while pending:
        name = pending.popleft()
        order.append(name)
        for _, child in _children(nodes[name]):
            depths[child.name] = max(depths.get(child.name, 0), depths[name] + 1)
            incoming[child.name] -= 1
            if incoming[child.name] == 0:
                pending.append(child.name)

    # The traversal order of schema.outcomes preserves the rule's branch order.
    desired = {name: -i * row_gap for i, name in enumerate(schema.outcomes)}
    for name in reversed(order):
        if name not in desired:
            children = {child.name for _, child in _children(nodes[name])}
            desired[name] = sum(desired[child] for child in children) / len(children)

    positions = {}
    for depth in sorted(set(depths.values())):
        layer = sorted((name for name in order if depths[name] == depth),
                       key=lambda name: -desired[name])
        rows = []
        for name in layer:
            rows.append(min(desired[name], rows[-1] - row_gap) if rows else desired[name])
        shift = (sum(desired[name] for name in layer) - sum(rows)) / len(layer)
        positions.update({name: (depth * 3.2, row + shift) for name, row in zip(layer, rows)})
    return positions


def plot(schema: TreatmentSchema, ax: Axes | None = None, *,
         figsize: tuple[float, float] | None = None, details: bool = True) -> Axes:
    """Draw a left-to-right schema and return its Matplotlib Axes.

    Rectangles are survival states, diamonds are biomarker measurements, and
    circles are treatment rules, following the OOMAMI design diagram. Arrows
    show the graph structure, not elapsed time or routing probabilities.
    Shared nodes are drawn once, with all incoming branches retained.

    ``details`` adds state intervals and model/marker names below node labels.
    Supply ``ax`` to embed in a figure; ``figsize`` applies only to new figures.
    This function does not call ``show`` or save files, and importing oomami
    does not import pyplot or change the Matplotlib backend or plotting style.

    Example::

        from oomami import plot
        import matplotlib.pyplot as plt
        ax = plot(adaptive_schema)
        plt.show()
        # ax.figure.savefig("schema.svg", bbox_inches="tight")
    """
    if not isinstance(schema, TreatmentSchema):
        raise TypeError("plot expects a TreatmentSchema.")
    schema.validate()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon

    nodes = schema.nodes
    labels = {}
    for name, node in nodes.items():
        label = fill(name, width=18)
        if details:
            if isinstance(node, StateNode):
                stop = "∞" if node.model.stop == float("inf") else f"{node.model.stop:g}"
                label += f"\nt = {node.model.start:g}–{stop}"
            elif isinstance(node, MeasurementNode):
                label += "\n" + fill(getattr(node.model, "marker", type(node.model).__name__), width=18)
        labels[name] = label
    row_gap = max(2.2, max(label.count("\n") + 1 for label in labels.values()) * .25 + 1.2)
    positions = _positions(schema, row_gap)
    xs, ys = zip(*positions.values())
    if ax is None:
        size = figsize or (max(6, (max(xs) + 3) * .65), max(3.2, (max(ys) - min(ys) + 3) * .65))
        _, ax = plt.subplots(figsize=size, constrained_layout=True)

    colors = {StateNode: "#e5eef7", MeasurementNode: "#fff1d6", TreatmentNode: "#e4f0e8"}
    patches = {}
    for name, node in nodes.items():
        x, y = positions[name]
        style = dict(facecolor=colors[type(node)], edgecolor="#29343b", linewidth=1.6, zorder=2)
        if isinstance(node, StateNode):
            patch = FancyBboxPatch((x - .8, y - .4), 1.6, .8,
                                   boxstyle="round,pad=0.02,rounding_size=0.15", **style)
        elif isinstance(node, MeasurementNode):
            patch = Polygon([(x - .8, y), (x, y + .46), (x + .8, y), (x, y - .46)], **style)
        else:
            patch = Circle((x, y), .46, **style)
        patch.set_gid(f"node:{name}")
        ax.add_patch(patch)
        patches[name] = patch
        ax.text(x, y - .65, labels[name], ha="center", va="top", fontsize=9,
                color="#29343b", zorder=3, gid=f"label:{name}")

    for name, node in nodes.items():
        edges = _children(node)
        counts = Counter(child.name for _, child in edges)
        seen = Counter()
        x0, y0 = positions[name]
        for branch, child in edges:
            x1, y1 = positions[child.name]
            # Distinct arcs preserve both outcomes if they share one child.
            curvature = .28 * (seen[child.name] - (counts[child.name] - 1) / 2)
            seen[child.name] += 1
            arrow = FancyArrowPatch((x0, y0), (x1, y1), patchA=patches[name], patchB=patches[child.name],
                                    connectionstyle=f"arc3,rad={curvature}", arrowstyle="-|>",
                                    mutation_scale=13, linewidth=1.4, color="#4c5960", zorder=1)
            arrow.set_gid(f"edge:{name}:{branch}:{child.name}")
            ax.add_patch(arrow)
            if branch is not None:
                label = branch
                if isinstance(node.model, BinarySwitchRule):
                    result = "positive" if branch == node.model.positive else "negative"
                    label = result if branch == result else f"{result} ({branch})"
                lx = (x0 + x1) / 2 + curvature * (y1 - y0) / 2
                ly = (y0 + y1) / 2 - curvature * (x1 - x0) / 2
                ax.text(lx, ly + (.16 if curvature <= 0 else -.16), fill(label, width=18),
                        ha="center", va="center", fontsize=8, color="#4c5960", zorder=3,
                        bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=.9))

    handles = [Line2D([], [], linestyle="", marker=marker, markersize=9,
                      markerfacecolor=colors[kind], markeredgecolor="#29343b", label=label)
               for kind, marker, label in ((StateNode, "s", "State"),
                                           (MeasurementNode, "D", "Biomarker"),
                                           (TreatmentNode, "o", "Treatment rule"))]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.01),
              ncol=3, frameon=False, fontsize=9, borderaxespad=0)
    ax.set_title(schema.name, loc="left", fontsize=14, pad=36)
    label_room = max(label.count("\n") + 1 for label in labels.values()) * .25 + .8
    ax.set_xlim(min(xs) - 1.3, max(xs) + 1.3)
    ax.set_ylim(min(ys) - label_room, max(ys) + .9)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    return ax
