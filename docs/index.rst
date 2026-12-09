OOMAMI documentation
====================

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI composes biomarker measurements, treatment rules, and survival states
into adaptive therapy schemas. Evaluate those schemas on a specified population
to obtain survival curves and restricted mean survival time (RMST), then compare
whole strategies or describe their treatment outcome groups.

Start with :doc:`quickstart`, explore the :doc:`examples`, or look up a class
or function in the :doc:`api/index`.

.. list-table:: The three modeling components
   :header-rows: 1
   :widths: 25 35 40

   * - Component
     - Connect it with
     - Purpose
   * - `StateModel`
     - `StateNode`
     - Conditional survival during a treatment interval.
   * - `BiomarkerModel`
     - `MeasurementNode`
     - Probabilities of observed biomarker readings.
   * - `TreatmentModel`
     - `TreatmentNode`
     - Select a branch from observed readings.

.. toctree::
   :maxdepth: 2
   :caption: User guide

   quickstart
   schemas
   analysis
   examples

.. toctree::
   :maxdepth: 2
   :caption: Reference and development

   api/index
   building

Scope
-----

This documentation covers the implemented ``oomami`` package in ``src/oomami``
and its public imports. The historical notebook port in
``src-adaptmark/adaptmark`` is separate from this API.

The current engine enumerates finite latent biomarker strata and measurement
histories. Survival is specified by supplied state models. See
:ref:`modeling-assumptions` for the supported biological and time conventions.

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
