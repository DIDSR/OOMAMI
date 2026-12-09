Treatment rules
===============

.. currentmodule:: oomami

TreatmentModel
--------------

.. autoclass:: TreatmentModel
   :members:
   :undoc-members:

Custom rules expose ``measurements`` as a tuple of required measurement node
names, ``branches`` as a tuple of possible branch names, and
``choose(history)`` returning one declared branch name. History is read-only.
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
``combine="all"`` requires every specified reading to be positive;
``combine="any"`` requires at least one positive reading.

``positive`` and ``negative`` customize the returned branch names and must be
distinct nonempty strings. All selected readings must be Python booleans.
The default branch names are ``positive`` and ``negative``.
