# Extending adaptmark

The package uses `src/` so tests exercise the installed package. Modules hold reusable calculations; examples orchestrate runs and write outputs. Importing adaptmark does not simulate cohorts, create folders, fit data, change plotting defaults, or open figures.

| Module | Responsibility |
| --- | --- |
| `config.py` | Frozen `DesignConfig` settings |
| `models.py` | Weibull models and median helpers |
| `historical.py` | Load digitized KM data; anchored and median-pinned fits |
| `survival.py` | KM estimation, median, smooth-curve RMST |
| `scenarios.py` | Fixed subgroup decomposition and target reweighting |
| `simulation.py` | Event sampling, censoring, synthetic cohorts |
| `assay.py` | Predictive values, ROC utility, threshold choice |
| `design.py` | Pure priority-notebook utility and variance functions |
| `study.py` | Configurable `DesignStudy`, ROC bootstrap, coverage, enrichment |
| `trial_design.py` | Original `TrialDesign` B/C/P calculations and threshold-selection simulations |
| `digitization.py` | Guided screenshot tracing, exact step RMST, exports |
| `plotting.py` | Axes-based plots; callers own saving and closing |
| `workflows.py` | Example analyses that compose public functions |

To add a feature, put its numerical functions in one module, pass data/settings explicitly, accept a NumPy generator or seed for randomness, and add a small example and a scientific-behavior test. Expose only stable entry points from `__init__.py`.

Possible later modules are `policies.py`, `endpoints.py`, `validation.py`, `trial_success.py`, and `pomdp/`. They are not empty promises in the current API. A future POMDP layer can consume survival/utility functions while defining its own state, action, observation and transition interfaces.

`DesignStudy` intentionally retains the priority notebook's inverse-sampling and RMST conventions. `simulation.py` and `survival.py` retain the presentation notebook conventions. Do not silently merge the two: reversing a grid versus sorting repeated survival values can alter seeded simulations. CheckMate step-function RMST also differs intentionally from integration of smooth modeled curves.
