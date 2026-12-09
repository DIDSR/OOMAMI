Quickstart
==========

Installation
------------

OOMAMI requires Python 3.10 or later and depends on NumPy, SciPy, and Matplotlib.
From the repository root, install the package:

.. code-block:: console

   python -m pip install -e .

Example: a therapy with one biomarker and two treatments
--------------------------------------------------------

This example describes the simplest biomarker-driven therapy. A binary biomarker is measured, 
a treatment rule dispatches the patient to a corresponding line of therapy, and
and the outcomes of the two therapies are evaluated. A positive reading selects A; a negative reading
selects E. Each treatment has a supplied survival model for each true marker
status. The outcomes are evaluated via RMST through month 48.

The code below is included directly from the repository README.

.. literalinclude:: ../README.md
   :language: python
   :start-at: from oomami import (
   :end-at: print(f"Treatment outcome RMST difference:

Expected output:

.. literalinclude:: ../README.md
   :language: text
   :start-at: Adaptive RMST: 22.232 months
   :end-at: Treatment outcome RMST difference: +3.082 months

The standalone version is also available as
:download:`simple_adaptive_therapy.py <../tests/simple_adaptive_therapy.py>`.
Run it from the repository root:

.. code-block:: console

   python tests/simple_adaptive_therapy.py

Inspect the result
------------------

``adaptive_schema.outcomes`` contains the terminal `StateNode` objects.
``adaptive.outcomes`` contains their `OutcomeResult` summaries. For example:

.. code-block:: python

   print(adaptive.rmst)
   print(adaptive.outcomes["state_1"].route_probability)
   print(adaptive.survival([0, 12, 24, 48]))
   print(adaptive.compare_outcomes("state_1", "state_2").delta_rmst)

`compare_strategies` compares policies evaluated in the same population and
through the same horizon. ``compare_outcomes`` describes groups selected by
the schema's biomarker rules. See :doc:`analysis` for the distinction and
the interpretation of each reported quantity.

Draw the schema
---------------

.. code-block:: python

   from oomami import plot
   import matplotlib.pyplot as plt

   ax = plot(adaptive_schema)
   ax.figure.savefig("adaptive_schema.svg", bbox_inches="tight")
   plt.show()

.. image:: adaptive-schema.svg
   :alt: One measurement, one rule, and two treatment outcome states.

Continue with :doc:`schemas` to assemble larger graphs, or :doc:`examples` for
the unbalanced therapy tree.
