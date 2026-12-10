Survival models
===============

.. currentmodule:: oomami

StateModel
----------

.. autoclass:: StateModel
   :members:
   :undoc-members:

Implement ``start``, ``stop``, and ``survival(t, stratum)``. Survival must equal
one at the segment's start and represent conditional survival thereafter.
The default ``rmst`` method numerically integrates conditional survival from
``start`` to ``tau``, measured from study entry. Custom implementations may
use an exact integral. ``stratum`` is a population stratum name.

WeibullSurvival
---------------

.. autoclass:: WeibullSurvival
   :members:
   :undoc-members:
   :inherited-members:
   :show-inheritance:

``shape`` and ``scale`` must be finite and positive. ``start`` must be finite,
and the interval must satisfy ``0 <= start < stop``. ``stop`` may be infinite.
``origin`` must lie between zero and ``start``. Evaluation outside the
interval is rejected.

``from_median(median, shape, **kwargs)`` converts a positive median measured
from the Weibull clock origin to a scale parameter. Extra arguments are passed
to the constructor. The median argument describes the underlying Weibull
distribution rather than remaining lifetime conditional on segment entry.

TabulatedSurvival
-----------------

.. autoclass:: TabulatedSurvival
   :members:
   :undoc-members:
   :show-inheritance:

``times`` and ``values`` are equal-length one-dimensional sequences with at
least two points. Times must be finite, strictly increasing, and start at zero.
Survival values must start at one, remain between zero and one, and be
nonincreasing. The default stop is the last supplied time. Positive survival
at the segment's start is required.

``from_mixture(aggregate, positive, prevalence, times)`` derives the negative
group's survival curve from the aggregate and positive-group curves in a
two-group mixture. Both input curves must begin at time zero. Prevalence must
be strictly between zero and one, and the derived curve must satisfy the same
survival constraints as any tabulated curve. Invalid curves are rejected.

StratifiedSurvival
------------------

.. autoclass:: StratifiedSurvival
   :members:
   :undoc-members:
   :show-inheritance:

``models`` maps population stratum names to `StateModel` objects. Every model
must have the same start and stop times. During evaluation, the mapping must
contain every population stratum, including strata with zero weight.
