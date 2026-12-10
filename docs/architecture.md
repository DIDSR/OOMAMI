# Extending OOMAMI

The package lives in `src/oomami`. Models define behavior, nodes connect them into a therapy schema, and the analysis engine evaluates the schema on a supplied population. Importing `oomami` does not run an analysis, create output folders, or show figures.

| Module | Responsibility |
| --- | --- |
| `biomarker.py` | Joint latent strata, population weights, and finite measurement distributions |
| `state.py` | Conditional survival segments: Weibull, tabulated, and stratum-specific models |
| `treatment.py` | Rules selecting named branches from observed measurement history |
| `schema.py` | Immutable nodes, schema validation, naming, and the binary-schema helper |
| `analysis.py` | Finite-mixture survival and RMST evaluation, outcome summaries, and comparisons |
| `roc.py` | Node-specific ROC surfaces, strategy RMST, and pragmatic-effect changes |
| `plotting.py` | Matplotlib therapy schema diagrams and ROC plots |
| `__init__.py` | Public API exports and package version |

## Extend the models

- Implement `StateModel.start`, `stop`, and `survival(t, stratum)` for a new conditional survival segment. Override `rmst` when an exact integral is available; the default uses numerical quadrature.
- Implement `BiomarkerModel.probabilities(stratum, history)` for a new finite observation model. It returns observation probabilities and may condition on previous readings.
- Implement `TreatmentModel.measurements`, `branches`, and `choose(history)` for a new decision rule. Rules use observed readings rather than latent truth.

Connect models with `StateNode`, `MeasurementNode`, and `TreatmentNode`. Every route starts at zero and its state intervals must be contiguous. Branches can have different depths, and acyclic shared subtrees are supported.

Measurement names identify observed readings; marker names identify true-status columns in the population. Different measurement nodes may assess the same marker at different points on separate paths. To reuse a reading, reference its measurement name from another rule.

## Maintain the public API

Export public objects through `oomami.__all__` and document them under `docs/api/`. Keep numerical behavior independent of plotting and file output. Add examples and checks that verify the intended scientific or structural behavior.

See [the schema guide](schema.md) for composition and time conventions and [the plotting guide](plotting.rst) for ROC surfaces and changes from current accuracy.
