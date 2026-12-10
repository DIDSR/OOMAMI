Plotting
========

.. currentmodule:: oomami

See :doc:`../plotting` for the ROC surface and ROC surface change user guide.
`roc_surface` computes the result used by both plots. `plot_roc` shows the
effect relative to a fixed reference strategy. `plot_roc_change` shows the
change from the current biomarker accuracy.

.. autofunction:: plot

``schema`` must be a valid `TreatmentSchema`. ``ax`` optionally supplies an
existing Matplotlib ``Axes`` object. ``figsize`` sets the size of a new figure,
and ``details=False`` shows only node names in the labels. The function returns
the ``Axes`` object.

Node labels, including generated ``rule_N`` names, come from the schema.
State intervals and biomarker identities appear when details are enabled.
The function validates the schema and draws all incoming edges for shared
nodes. It neither shows nor saves the figure.

ROC surface: pragmatic effect against a fixed strategy
--------------------------------------------------------

.. autofunction:: roc_surface

.. autoclass:: ROCResult
   :members:
   :undoc-members:

.. autofunction:: plot_roc

Choose a measurement by its node name, or pass either the original
`MeasurementNode` or its named copy in the schema. Any `BinaryBiomarker`
measurement can be analyzed, including measurements after earlier treatment
and different assays of the same latent biomarker. Nonbinary measurement
models do not define the sensitivity and specificity axes required here.

.. code-block:: python

   from oomami import BinaryBiomarker, MeasurementNode, roc_surface, plot_roc
   import matplotlib.pyplot as plt

   # schema, population, and tau are the inputs to your simulation.
   for name, node in schema.nodes.items():
       if isinstance(node, MeasurementNode) and isinstance(node.model, BinaryBiomarker):
           surface = roc_surface(schema, population, tau, name)
           ax = plot_roc(surface)
           ax.figure.savefig(f"{name}_roc.png", bbox_inches="tight")
   plt.show()

The color scale is RMST gain in the simulation's time unit. With the default
colormap, red means gain and blue means loss; zero is centered on the scale.
The title identifies the measurement, latent marker, comparator, and horizon.
A blue point marks configured accuracy, a gold star marks the best sampled
ROC point, and a dash-dot contour marks zero gain when the surface crosses zero.
The colorbar can be omitted with ``colorbar=False``. Use ``ax=`` for an existing
axes, ``figsize=`` to set a new figure's size, and ``resolution=`` to set the
number of points in the background grid.

.. image:: ../biomarker-roc.png
   :alt: Biomarker ROC with an RMST-gain background, current operating point, zero-gain contour, and optimum.

Reference strategies
~~~~~~~~~~~~~~~~~~~~

The default ``comparator="positive"`` forces a positive reading for everyone
reaching the selected node. ``"negative"`` forces a negative reading, and
``"best_uniform"`` chooses whichever of these two strategies has the higher
RMST. For a single measurement followed by two treatments, these options give
everyone treatment A, everyone treatment E, or whichever treatment has the
higher RMST. In a larger schema, all other decisions remain adaptive, so
forcing one reading can still lead to several terminal treatments.

For a different reference, pass an `AnalysisResult` from `evaluate` on the same
population and ``tau``:

.. code-block:: python

   reference = evaluate(reference_schema, population, tau)
   surface = roc_surface(schema, population, tau, "measurement_1",
                         comparator=reference)
   ax = plot_roc(surface)

The effect is the strategy RMST from study entry to ``tau`` minus the reference
RMST. It includes earlier survival and the probability of reaching the node.
It is evaluated over the population at study entry rather than conditional on
reaching the node alive. A node with zero probability of being reached has
zero effect relative to a reference that forces a positive or negative reading.

ROC assumptions and supplied data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Without supplied ROC samples, an equal-variance binormal curve is assumed,
with ``d_prime = norm.ppf(sensitivity) + norm.ppf(specificity)``. It passes
through the configured operating point. This assumption follows the reference
paper's visualization and is identified in the legend. The curve is not
estimated from a single binary operating point. The binormal curve is undefined
when sensitivity or specificity equals zero or one. In that case, the plot shows
the background and current operating point without an ROC curve or a star.

Supply paired, nondecreasing, finite one-dimensional arrays in [0, 1] to use
measured or externally modeled ROC samples instead:

.. code-block:: python

   surface = roc_surface(schema, population, tau, "measurement_1",
                         roc=([0, .1, .3, 1], [0, .5, .85, 1]))

The endpoints (0, 0) and (1, 1), which force negative and positive readings,
are included. The star marks the highest gain among the supplied samples and
endpoints, or on a dense grid along the assumed binormal curve. It can lie at
an endpoint. ``surface.optimum`` returns
``(fpr, tpr, gain)`` or ``None`` if no ROC was specified at a boundary accuracy.
``surface.operating_effect`` gives the gain at configured accuracy regardless
of the chosen curve. ``surface.pragmatic_effect(fpr, tpr)`` and
``surface.strategy_rmst(fpr, tpr)`` accept scalars or broadcastable arrays.

The surface is computed exactly for the finite-mixture model from four complete
schema evaluations at its corners. The calculation uses no patient sampling
or refitting of survival models. Plot resolution affects only rendering.
The source schema, measurement models, and supplied
ROC arrays remain unchanged.

ROC surface change: effect relative to current accuracy
---------------------------------------------------------

.. autofunction:: plot_roc_change

Reuse the same `ROCResult` to plot the change from the biomarker's current
sensitivity and specificity:

.. code-block:: python

   from oomami import roc_surface, plot_roc_change

   surface = roc_surface(schema, population, tau, "measurement_1")
   ax = plot_roc_change(surface)
   ax.figure.savefig("measurement_1_roc_change.png", bbox_inches="tight")

At each coordinate the background represents
``surface.pragmatic_effect(fpr, tpr) - surface.operating_effect``. This is
equivalent to whole-strategy RMST at the plotted accuracy minus whole-strategy
RMST at the current accuracy. All other nodes, the population, and the analysis
horizon stay fixed. Earlier routing and survival remain part of the calculation.
The fixed reference strategy cancels, so choosing a different ``comparator``
does not affect this plot.

The default colormap is ``PuOr_r``, with purple for losses and orange for
improvements. Zero change maps to pure white on a symmetric color scale. The
current accuracy coordinates are included in the rendering grid, so their
background is exactly white even at coarse resolution. A white circle with a
black outline marks the current operating point. The dash-dot contour connects
coordinates with zero change. The gold star marks the best sampled ROC point
and shows its improvement over the current operating point.

Options for axes, figure size, resolution, colormap, and colorbar follow
`plot_roc`. This function also supports supplied ROC curves, boundary accuracies,
and nodes with zero routing probability. Use `plot_roc_change` in the loop
above to plot every binary measurement node.

The numeric change is also available directly:

.. doctest::

   >>> schema = binary_schema(WeibullSurvival(1, 20), WeibullSurvival(1, 10),
   ...                        BinaryBiomarker(.8, .6))
   >>> surface = roc_surface(schema, Population.binary(.5), 48, "assay")
   >>> float(surface.pragmatic_effect_change(1 - surface.specificity, surface.sensitivity))
   0.0
   >>> round(float(surface.pragmatic_effect_change(1, 1)), 3)
   3.307

.. image:: ../biomarker-roc-change.png
   :alt: Purple-orange ROC surface with zero change in white at current sensitivity and specificity.
