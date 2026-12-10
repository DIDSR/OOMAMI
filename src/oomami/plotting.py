"""Matplotlib diagrams of state, measurement, and treatment-rule schemas."""
from __future__ import annotations

from collections import Counter, deque
from textwrap import fill
from typing import TYPE_CHECKING

from .schema import MeasurementNode, StateNode, TreatmentNode, TreatmentSchema
from .roc import ROCResult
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
    Supply ``ax`` to draw on existing axes. ``figsize`` applies only to new figures.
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


def plot_roc(result: ROCResult, ax: Axes | None = None, *,
             figsize: tuple[float, float] | None = None, resolution: int = 201,
             cmap: str = "RdBu_r", colorbar: bool = True) -> Axes:
    """Plot a node's ROC with pragmatic effect (RMST gain) as the background.

    Build ``result`` with :func:`oomami.roc_surface`. Red denotes gain and blue
    loss with the default colormap. The scale is symmetric about zero. A
    dash-dot contour marks zero gain when the surface crosses zero. The
    configured operating point is blue and the best sampled ROC point is a
    gold star, including uniform-reading endpoints. Boundary operating points
    without a supplied ROC show the surface and current point only.

    The function returns a Matplotlib Axes object without showing or saving
    the figure. ``ax`` supplies existing axes. ``colorbar=False`` omits the scale.
    RMST gain uses the same time unit as the simulation, displayed generically
    as time units rather than assuming months.
    """
    return _plot_roc(result, ax, figsize=figsize, resolution=resolution,
                     cmap=cmap, colorbar=colorbar, relative_to_current=False)


def plot_roc_change(result: ROCResult, ax: Axes | None = None, *,
                    figsize: tuple[float, float] | None = None, resolution: int = 201,
                    cmap: str = "PuOr_r", colorbar: bool = True) -> Axes:
    """Plot the change in overall pragmatic effect from current assay accuracy.

    Build ``result`` with :func:`oomami.roc_surface`. The background is strategy
    RMST at each ROC coordinate minus strategy RMST at the configured
    sensitivity and specificity, with all other simulation inputs fixed. This
    is also the change in pragmatic effect against any fixed therapy comparator.

    The default PuOr_r colormap shows improvements in orange and losses in
    purple. The scale is symmetric about zero, with its midpoint set to pure
    white. The current point is a white circle at exactly zero change. A
    dash-dot contour marks no change when both gains and losses occur, and a
    gold star marks the best sampled point on the ROC. The current coordinates
    are included in the background grid even at coarse plotting resolutions.

    Options and return value follow :func:`plot_roc`. When sensitivity or
    specificity equals zero or one, the plot shows the background and current
    point even without a supplied ROC.
    """
    return _plot_roc(result, ax, figsize=figsize, resolution=resolution,
                     cmap=cmap, colorbar=colorbar, relative_to_current=True)


def _plot_roc(result, ax, *, figsize, resolution, cmap, colorbar, relative_to_current):
    """Shared ROC rendering for fixed-reference effects and current-point changes."""
    if not isinstance(result, ROCResult):
        raise TypeError("ROC plots expect a ROCResult from roc_surface.")
    if isinstance(resolution, bool) or not isinstance(resolution, int) or resolution < 2:
        raise ValueError("resolution must be an integer of at least two.")

    import numpy as np
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=figsize or (7.5, 6), constrained_layout=True)
    coordinates = np.linspace(0, 1, resolution)
    current_fp, current_tp = 1 - result.specificity, result.sensitivity
    if relative_to_current:
        from matplotlib.colors import ListedColormap

        # An odd-length palette makes zero select an exact, pure-white entry.
        palette = plt.get_cmap(cmap)(np.linspace(0, 1, 257))
        palette[128] = (1, 1, 1, 1)
        cmap = ListedColormap(palette, name=cmap)
        fp, tp = np.meshgrid(np.unique(np.r_[coordinates, current_fp]),
                             np.unique(np.r_[coordinates, current_tp]))
        effect_at = result.pragmatic_effect_change
        colorbar_label = "Change in pragmatic effect: RMST gain vs current (time units)"
        title = f"Change in pragmatic effect vs current; tau = {result.tau:g}"
        current_color, current_edge = "white", "black"
        metric = "change"
        mesh_kind = "pragmatic-effect-change"
    else:
        fp, tp = np.meshgrid(coordinates, coordinates)
        effect_at = result.pragmatic_effect
        colorbar_label = "Pragmatic effect: RMST gain (time units)"
        title = f"RMST gain vs {result.reference_label}; tau = {result.tau:g}"
        current_color, current_edge = "#1674c5", "white"
        metric = "gain"
        mesh_kind = "pragmatic-effect"
    effect = effect_at(fp, tp)
    limit = float(np.max(np.abs(effect))) or 1.0
    mesh = ax.pcolormesh(fp, tp, effect, cmap=cmap, vmin=-limit, vmax=limit,
                         shading="gouraud", rasterized=True, zorder=0)
    mesh.set_gid(f"{mesh_kind}:{result.measurement}")
    if effect.min() < 0 < effect.max():
        ax.contour(fp, tp, effect, levels=[0], colors="black", linewidths=1.4,
                   linestyles="-.", zorder=2)
    ax.plot([0, 1], [0, 1], color="0.5", lw=1, ls="--", zorder=1)
    if result.curve_fpr.size:
        ax.plot(result.curve_fpr, result.curve_tpr, color="black", lw=2,
                label=result.curve_label, zorder=3)
    current_effect = float(effect_at(current_fp, current_tp))
    ax.plot(current_fp, current_tp, "o", color=current_color,
            mec=current_edge, ms=8, label=f"Current ({metric} {current_effect:+.3g})",
            zorder=4, clip_on=False)
    optimum = result.optimum
    if optimum is not None:
        x, y, _ = optimum
        gain = float(effect_at(x, y))
        ax.plot(x, y, "*", mfc="gold", mec="black", ms=17,
                label=f"Best on ROC ({metric} {gain:+.3g})", zorder=5, clip_on=False)
    if colorbar:
        bar = ax.figure.colorbar(mesh, ax=ax, pad=.03)
        bar.set_label(colorbar_label)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="False positive rate (1 - specificity)",
           ylabel="True positive rate (sensitivity)")
    ax.set_title(f"{result.measurement} ({result.marker})\n{title}")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="lower right", fontsize=8)
    return ax
