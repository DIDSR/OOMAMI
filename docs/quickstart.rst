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

This example uses one binary biomarker to choose between two treatments.
The treatment rule channels a patient with a positive biomarker reading to treatment A, and channels a patient with a negative biomarker reading to treatment E. 
Each treatment has a survival model for each true biomarker status. 
The analysis below compares the adaptive strategy with giving everyone treatment A or treatment E, using restricted mean survival time (RMST) evaluated at 48 months.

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

For more detailed results, users may consult ``adaptive_schema.outcomes``, which contains the terminal `StateNode` objects, and ``adaptive.outcomes``, which contains their `OutcomeResult` summaries. The following
code displays the strategy RMST, an outcome's routing probability, survival
probabilities, and the RMST difference between two outcome groups:

.. code-block:: python

   print(adaptive.rmst)
   print(adaptive.outcomes["state_1"].route_probability)
   print(adaptive.survival([0, 12, 24, 48]))
   print(adaptive.compare_outcomes("state_1", "state_2").delta_rmst)

`compare_strategies` compares treatment strategies evaluated in the same
population over the same time horizon. ``compare_outcomes`` compares groups selected by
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

Continue with :doc:`plotting` for ROC surfaces and changes in pragmatic effect,
:doc:`schemas` to assemble larger graphs, or :doc:`examples` for the unbalanced
therapy tree.
