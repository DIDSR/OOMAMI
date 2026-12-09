Plotting
========

.. currentmodule:: oomami

.. autofunction:: plot

``schema`` must be a valid `TreatmentSchema`. ``ax`` optionally supplies an
existing Matplotlib axes. ``figsize`` sets the size of a new figure, and
``details=False`` reduces node labels to their names. Returns the axes.

Node labels, including generated ``rule_N`` names, come from the schema.
State intervals and biomarker identities appear when details are enabled.
The function validates the schema and draws all incoming edges for shared
nodes. It neither shows nor saves the figure.
