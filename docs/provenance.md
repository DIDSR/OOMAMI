# Model inputs and scientific limitations

OOMAMI evaluates caller-supplied therapy schemas and populations. The current API does not fit clinical data or infer treatment effects automatically.

## Inputs

- `Population` specifies joint true biomarker statuses and their target-population weights.
- `BinaryBiomarker` specifies sensitivity and specificity for a selected marker. Custom `BiomarkerModel` implementations can define finite observation distributions conditional on stratum and observed history.
- `TreatmentModel` implementations specify how observed readings select treatment branches.
- `StateModel` implementations specify conditional survival during each treatment interval. `StratifiedSurvival` supports different survival models for different latent strata.

The Weibull medians, assay properties, and population weights in the README and quickstart notebook are synthetic modeling inputs. They are examples of the API rather than fitted clinical estimates.

Changing target-population weights leaves the supplied stratum-specific survival models unchanged. Include every unique marker used by a schema in its population definitions. Measurements of the same marker on separate paths use that marker's shared true-status column.

## Interpretation and assumptions

The engine enumerates latent strata and finite observation histories. It evaluates survival curves and restricted mean survival time (RMST) from these mixtures; it does not sample patient cohorts. Measurement errors and event times are independent conditional on stratum and history. Binary assay errors are independent between measurement nodes conditional on stratum; custom measurement models may condition on history to represent dependent errors.

Biomarker statuses are static. Measurements and rules are instantaneous. Survival segments use a common absolute-time scale, and intermediate intervals must be contiguous. Survival after switching requires supplied transition assumptions; baseline survival curves alone do not identify switching effects.

Outcome comparisons describe groups selected by biomarker rules. Whole-strategy comparisons require the same population and horizon. Neither comparison supplies clinical-effect uncertainty estimates. Censoring, evolving biological states, measurement delays, and prospective trial operating characteristics are outside the current implementation.

See [the analysis guide](analysis.rst) for outcome estimands and [the API reference](api/index.rst) for the implemented interfaces.
