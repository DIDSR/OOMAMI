ROC surfaces and pragmatic effect
=================================

.. currentmodule:: oomami

A receiver operating characteristic (ROC) curve describes how sensitivity
and specificity change with the assay threshold. OOMAMI evaluates each binary
measurement across ROC space while keeping the population, survival models,
treatment rules, other measurements, and analysis horizon fixed. The two
plots show either the effect relative to a reference strategy or the change
from the current biomarker accuracy:

.. list-table:: Choose an ROC plot
   :header-rows: 1
   :widths: 25 45 30

   * - View
     - Background color represents
     - Functions
   * - ROC surface
     - Whole-strategy RMST minus a fixed reference strategy's RMST.
     - `roc_surface`, then `plot_roc`
   * - ROC surface change
     - Whole-strategy RMST at the plotted accuracy minus RMST at the current accuracy.
     - `roc_surface`, then `plot_roc_change`

``roc_surface`` returns the `ROCResult` used by both plots.
``plot_roc_change`` displays the change from the current accuracy. The values
are also available through ``surface.pragmatic_effect_change(fpr, tpr)``.

Create the two plots
--------------------

After constructing ``adaptive_schema``, ``population``, and ``tau`` in
:doc:`quickstart`, select a biomarker by its measurement node's name:

.. code-block:: python

   from oomami import roc_surface, plot_roc, plot_roc_change
   import matplotlib.pyplot as plt

   surface = roc_surface(adaptive_schema, population, tau, "measurement_1")
   plot_roc(surface)
   plot_roc_change(surface)
   plt.show()

Both functions return a Matplotlib ``Axes`` object. Supply ``ax=`` to draw
on existing axes. To save a plot, assign the returned object to ``ax`` and
call ``ax.figure.savefig("roc.png", bbox_inches="tight")``.

ROC surface: comparison with a fixed strategy
----------------------------------------------

`plot_roc` uses ``RdBu_r``: red indicates a positive pragmatic effect and blue
indicates a negative effect. The blue circle marks the configured sensitivity
and specificity. The gold star marks the best sampled operating point on the
ROC. A dash-dot contour marks zero effect when the surface includes both
positive and negative values.
All effect values use the simulation's time unit.

The default reference, ``comparator="positive"``, forces a positive reading
for everyone reaching the selected node. In a schema with one binary decision,
this assigns everyone to the positive treatment branch. In a larger schema,
all other decisions follow their configured rules. Choose ``"negative"`` to
force a negative reading, or ``"best_uniform"`` to use whichever of these two
strategies has the higher RMST. You can also pass an `AnalysisResult` from a
different strategy evaluated in the same population over the same time horizon.

.. image:: biomarker-roc.png
   :alt: ROC with red-blue whole-strategy RMST gain against a fixed reference.

ROC surface change: comparison with current accuracy
----------------------------------------------------

`plot_roc_change` uses ``PuOr_r``: orange indicates improvement over the current
accuracy, and purple indicates loss. Zero change appears in white. The white
circle marks the current operating point, labeled "Current" in the plot.
The dash-dot contour connects coordinates with zero change. The gold star
marks the best sampled point on the ROC and shows its improvement over the
current operating point.

The background equals
``surface.pragmatic_effect(fpr, tpr) - surface.operating_effect``.
The fixed-treatment comparator cancels, so this view is independent of the
selected comparator. The change is evaluated over the population at study
entry and includes earlier treatment decisions and survival.

.. image:: biomarker-roc-change.png
   :alt: Purple-orange ROC surface with exactly zero change in white at Current.

Follow the ROC to examine the effect of changing the assay threshold.
Sensitivity and specificity change together along that curve. The surrounding
surface describes other possible accuracy combinations. See :doc:`examples`
for two measurement nodes with different ROC shapes and prevalences on a shared
color scale.

Assumed and supplied ROC curves
--------------------------------

By default, ``roc_surface`` assumes an equal-variance binormal ROC through
the configured sensitivity and specificity. To use an empirical ROC or a model
with unequal positive and negative score variances, supply paired samples:

.. code-block:: python

   surface = roc_surface(adaptive_schema, population, tau, "measurement_1",
                         roc=(false_positive_rates, true_positive_rates))
   ax = plot_roc_change(surface)

The supplied arrays must be one-dimensional, finite, nondecreasing, and bounded
by 0 and 1. The endpoints (0, 0) and (1, 1) are included when finding the best
sampled operating point. The default ROC is undefined when sensitivity or
specificity equals 0 or 1. Supply a curve to plot an ROC at these boundary
values. Prevalence affects the weights of outcome groups and the slopes of
contours of equal effect. The conditional score distributions determine the
ROC shape.

See :doc:`api/plotting` for parameters, per-node plotting, result methods,
and boundary behavior.
