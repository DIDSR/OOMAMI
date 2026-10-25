# Source and scientific limitations

All scientific inputs here come from the supplied files. No new clinical evidence or treatment recommendation has been added.

- `ADAPT_presentation_figures_mu_target_corrected.ipynb`: historical fitting, Weibull models, fixed subgroup decomposition, target-prevalence reweighting, simulation and ROC utility.
- `ADAPT.ipynb`: B/C/P design approximations, plug-in variance, Monte Carlo checks, threshold-selection regret/optimism.
- `ADAPT_priority_goals_simulation.ipynb`: `DesignConfig`, independent ROC validation, integrated Greenwood RMST variance, enrichment, coverage and utility functions.
- `checkmate057_pdl1_digitization(1).ipynb`: exact embedded source image, axis calibrations, manual guides, monotone tracing and descriptive digitized summaries.
- `km_PIK3CA_wildtype_steps.csv`: copied unchanged to package data.

The standalone `image(7).png` was not substituted for the digitization notebook's embedded image: the calibration must match the exact pixels.

The bundled `notebooks/originals/` preserve the code and narrative of the four notebooks, with stored outputs cleared. Use `examples/reproduce_notebook.py` for the original figure sequences, GIF, and extended notebook analyses. The primary API and rewritten quickstart do not execute these notebooks.

## Important distinctions

Decomposition prevalence determines the four subgroup curves. Target prevalence changes weights only. Enrolled biomarker-positive fraction determines allocation/precision and is a third distinct parameter.

The priority notebook uses rounded fitted values (`shape_a=0.534`, `scale_a=33.963`). The presentation workflow refits the CSV at full precision. They are intentionally separate defaults; match all model inputs before comparing results.

`DesignStudy` requires the interior outcome-optimal-threshold assumptions (positive d-prime and positive contrasts in both subgroups). Use `roc_gain` to compare boundary policies when those assumptions fail.

`run_coverage_simulation` measures the probability that the lower 95% CI exceeds zero **among supported replicates**, not probability of approval or general trial success. It holds the threshold fixed. It does not jointly learn and validate an adaptive policy. Unsupported RMST replicates are reported; they are not filled by extrapolation.

The B/C/P formulas are notebook research approximations. B and C apply to the positive-benefit alternative; do not interpret squared negative effects as superiority power. C uses expected screening counts and the original switching-fraction adjustment. P assumes independent subgroup estimates and the indicated ROC uncertainty model. The internal-ROC approximation does not introduce covariance corrections. Retrospective digitized curves do not validate prospective trial operating characteristics.

Screenshot traces are approximate group-level curves, not original patient data. Numbers at risk do not recover exact censoring/event times. PD-L1 group membership is not an individual treatment-benefit ground truth. The alternative regimen and subgroup medians in simulations remain assumptions, not observed trial findings.

Changes made for packaging: imports have no execution side effects; contexts hold configuration; NumPy integration is version compatible; invalid config and toxicity-time bounds are rejected; nonpositive benefit returns infinite required superiority sample size. Positive-effect notebook parity is checked separately.

No open-source license was selected on your behalf. Review rights for bundled screenshots/data and choose a license before publishing the repository.
