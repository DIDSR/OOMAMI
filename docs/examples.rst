A therapy with many biomarkers
===========================================

This example represents heterogeneous therapy paths. A positive first result
leads to three measurements in total; a negative first result leads to two.
There are six treatment outcomes.

The five measurement nodes use four biomarkers. ``measurement_3`` and
``measurement_5`` both assess ``marker_3`` at different points on separate
paths. Their results are stored under their respective measurement node names.
The population enumerates all 16 joint true-status configurations with equal
weights. Treatment benefit depends on markers measured on the corresponding
route.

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
   :end-at: Gain vs best uniform: +2.014 months

.. image:: platform-therapy-schema.svg
   :alt: Unbalanced schema with rule_N nodes and marker_3 at measurement_3 and measurement_5.

The best uniform comparator evaluates each terminal treatment model as a
standalone treat-all policy in the same population. The gain compares the
adaptive policy with the uniform policy having the highest RMST.

Plotting options
----------------

`plot` returns a Matplotlib ``Axes``. Rectangles represent survival states,
diamonds represent measurements, and circles represent treatment rules.
``rule_N`` labels are generated for treatment rule nodes. Edges show routing;
horizontal spacing does not represent elapsed time.

.. code-block:: python

   ax = plot(platform_schema, figsize=(16, 10), details=False)
   ax.figure.savefig("schema.svg", bbox_inches="tight")

Pass ``ax=`` to embed the diagram in an existing figure. With ``details=True``,
labels also show survival intervals and marker identities. Shared nodes appear
once, retaining all incoming edges.
