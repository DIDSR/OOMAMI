Therapy with many biomarkers
===========================================

OOMAMI is designed to model arbitrary adaptive therapies utilizing many different biomarkers, treatment rules, and lines of therapy.
This example models a more complex adaptive therapy utilizing many biomarkers and rules.
A positive first result leads to three measurements in total, and a negative
first result leads to two. The schema has six treatment outcomes.

Four biomarkers are measured at five locations in the therapy schema. ``measurement_3`` and
``measurement_5`` both assess ``marker_3`` at different points on separate
paths. Their results are stored under their respective measurement node names.
The population includes all 16 joint configurations of true biomarker
statuses. Prevalences are 30%, 40%, 50%, and 60% for ``marker_1`` through
``marker_4``, respectively.
True biomarker statuses are assumed to be independent. Each configuration's
weight is the product of its status probabilities. Treatment benefit depends
on the biomarkers measured along that path.

Biomarker score distributions differ in their means and variances. Scores
for patients with a true negative status follow a standard normal distribution.
Scores for patients with a true positive status follow a normal distribution
with a mean and variance specific to each biomarker. Each assay's sensitivity
and specificity are derived from its current threshold. Unequal positive and
negative score variances produce asymmetric ROC curves.

Run the following from the repository root to regenerate the diagram.
This code is included directly from Example 2 in the README.

.. literalinclude:: ../README.md
   :language: python
   :start-at: from itertools import product
   :end-at: plt.show()

Expected output:

.. literalinclude:: ../README.md
   :language: text
   :start-at: Treatment outcomes: 6
   :end-at: Gain vs best uniform: +1.529 months

.. image:: platform-therapy-schema.svg
   :alt: Unbalanced schema with rule_N nodes and marker_3 at measurement_3 and measurement_5.

To find the best uniform comparator, each terminal treatment model is evaluated
as a strategy that assigns that treatment to everyone in the same population.
The reported gain is the adaptive strategy's RMST minus the highest RMST among
these uniform strategies.

Plotting options
----------------

`plot` returns a Matplotlib ``Axes``. Rectangles represent survival states,
diamonds represent measurements, and circles represent treatment rules.
Treatment rule nodes receive names of the form ``rule_N``. Arrows show the
possible paths, and horizontal spacing does not represent elapsed time.

.. code-block:: python

   ax = plot(platform_schema, figsize=(16, 10), details=False)
   ax.figure.savefig("schema.svg", bbox_inches="tight")

Pass ``ax=`` to embed the diagram in an existing figure. With ``details=True``,
labels also show survival intervals and biomarker names. Shared nodes appear
once, with all incoming arrows shown.

Different ROC shapes and accuracy levels
-----------------------------------------

The areas under the ROC curves (AUCs) are 0.90 for ``marker_1``, 0.94 for
``marker_2``, 0.88 for ``marker_3``, and 0.82 for ``marker_4``. Positive-score
standard deviations are 1.00, 0.75, 0.65, and 1.60, respectively, compared with
a negative-score standard deviation of 1.00. The same ``marker_3`` assay is
used at both of its measurement nodes. Open circles mark the current
operating points.

.. literalinclude:: ../README.md
   :language: python
   :start-at: fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
   :end-at: plt.show()

.. image:: platform-biomarker-rocs.png
   :alt: Four biomarker ROC curves with different accuracy levels and variance ratios.

Pragmatic effect change along each ROC
--------------------------------------------------

Compare ``marker_2`` at ``measurement_2`` with ``marker_4`` at
``measurement_4`` by moving each assay's threshold along its own modeled ROC.
The curves are supplied explicitly to ``roc_surface``. Sensitivity and
specificity change together while all other simulation inputs stay fixed.

The two selected biomarkers have prevalences of 40% and 60%. Prevalence affects
the weights of outcome groups and the slopes of the contours showing zero
change. The assay score distributions determine the ROC shape.

.. literalinclude:: ../README.md
   :language: python
   :start-at: from oomami import roc_surface, plot_roc_change
   :end-at: plt.show()

.. image:: platform-biomarker-roc-change.png
   :alt: Two biomarker ROC surfaces showing pragmatic effect change from Current on a shared color scale.

The two panels share the same ``PuOr_r`` color limits in months, with zero
change shown in white. Follow each ROC to see how changing the threshold
affects the strategy's pragmatic effect. A white circle marks the current
operating point at zero change, and a gold star marks the best sampled
threshold on each ROC. Lowering the score threshold increases the
false-positive rate.
