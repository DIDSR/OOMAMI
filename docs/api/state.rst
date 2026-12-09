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
The default ``rmst`` numerically integrates the segment from ``start`` to the
absolute horizon ``tau``. Custom implementations may override it with an exact
integral. ``stratum`` is a population stratum name.

WeibullSurvival
---------------

.. autoclass:: WeibullSurvival
   :members:
   :undoc-members:
   :inherited-members:
   :show-inheritance:

``shape`` and ``scale`` must be finite and positive. The interval requires
finite ``0 <= start < stop``; ``stop`` may be infinity. ``origin`` must lie
between zero and ``start``. Evaluation outside the interval is rejected.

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

``from_mixture(aggregate, positive, prevalence, times)`` derives a residual
curve from a two-group mixture. Both input curves must start at zero, prevalence
must be strictly between zero and one, and the resulting curve must satisfy
the same validation. Invalid residual curves are rejected.

StratifiedSurvival
------------------

.. autoclass:: StratifiedSurvival
   :members:
   :undoc-members:
   :show-inheritance:

``models`` maps population stratum names to `StateModel` objects. Every model
must share the same start and stop. During evaluation the mapping must contain
every population stratum, including strata with zero weight.
