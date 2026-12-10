Schema nodes and graphs
=======================

.. currentmodule:: oomami

StateNode
---------

.. autoclass:: StateNode
   :members:
   :undoc-members:

``model`` is a `StateModel`. ``next`` optionally points to the next schema
node. A state node without a successor is a treatment outcome node.

MeasurementNode
---------------

.. autoclass:: MeasurementNode
   :members:
   :undoc-members:

``model`` is a `BiomarkerModel`. ``next`` is required. The node's assigned name
becomes the key for its observed reading in rule history.

TreatmentNode
-------------

.. autoclass:: TreatmentNode
   :members:
   :undoc-members:

``model`` is a `TreatmentModel`. ``branches`` maps each branch name declared
by the model to its successor node. Generated names use ``rule_N`` because
these nodes represent treatment rules.

TreatmentSchema
---------------

.. autoclass:: TreatmentSchema
   :members:
   :undoc-members:
   :exclude-members: _names

``root`` can be any schema node. The default diagram and analysis name is
``Therapy Schema``. ``nodes`` maps node names to the schema's named copies of
the nodes. ``outcomes`` contains only terminal state nodes. Both mappings
are read-only.

``validate()`` checks graph structure, interval continuity, branch completeness,
and measurement references. ``name_of(node)`` accepts either an original node
or its named copy in the schema. It raises ``KeyError`` for an unknown node.

binary_schema
-------------

.. autofunction:: binary_schema

``positive`` and ``negative`` are survival models, while ``biomarker`` is a
`BinaryBiomarker`. The function creates an ``assay`` measurement, a ``switch``
rule, and terminal states named ``A`` and ``E``. Supply ``name=`` to label the
whole strategy.
