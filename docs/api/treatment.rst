Treatment rules
===============

.. currentmodule:: oomami

TreatmentModel
--------------

.. autoclass:: TreatmentModel
   :members:
   :undoc-members:

Custom rules define ``measurements`` as a tuple of required measurement node
names and ``branches`` as a tuple of possible branch names. Their
``choose(history)`` method returns one of these branch names. The history
is read-only.
Every explicitly required measurement must be available on every route reaching
the rule.

BinarySwitchRule
----------------

.. autoclass:: BinarySwitchRule
   :members:
   :undoc-members:
   :show-inheritance:

``measurement`` can be one measurement node name, a tuple of names, or ``None``.
The default uses the most recent observed reading on the current route.
With ``combine="all"``, the rule selects the positive branch only if every
specified reading is positive. With ``combine="any"``, at least one positive
reading is sufficient.

``positive`` and ``negative`` customize the returned branch names and must be
distinct nonempty strings. All selected readings must be Python booleans.
The default branch names are ``positive`` and ``negative``.
