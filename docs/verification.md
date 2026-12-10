# Verification - 2026-12-10

The current OOMAMI checks cover schema construction, analysis, naming, and plotting:

- `tests/test_schema.py`: finite-mixture RMST and survival, sequential intervals, survivor selection, shared outcomes, boundary probabilities, custom measurement models and rules, population reweighting, and validation.
- `tests/test_node_names.py`: deterministic default names, explicit-name reservation, shared nodes, immutable reuse, marker selection, and population names.
- `tests/test_plotting.py`: node shapes, labels, shared-node placement, incoming edges, and SVG export.
- `tests/test_roc.py`: the paper's RMST-gain formula, direct reevaluation at every measurement in a sequential schema, shared measurements, reused readings, repeated markers, history-dependent downstream assays, comparator choices, prevalence and assay boundaries, supplied ROC validation, numerical optimum, unreachable nodes, and plot export. Change-from-current checks cover direct strategy differences, comparator cancellation, zero at every current node, the PuOr_r palette with pure white at off-grid current coordinates, and constant or boundary surfaces.

Run these checks from the repository root:

```console
python -m unittest discover -s tests -p test_schema.py
python -m unittest discover -s tests -p test_node_names.py
python -m unittest discover -s tests -p test_plotting.py
python -m unittest discover -s tests -p test_roc.py
```

Build the documentation and run its short executable examples:

```console
python -m sphinx -b html -W --keep-going docs docs/_build/html
python -m sphinx -b doctest -W --keep-going docs docs/_build/doctest
```

The README contains runnable examples for a single binary decision and an unbalanced six-outcome tree. The Sphinx quickstart and example pages include their code directly. `notebooks/01_package_quickstart.ipynb` also demonstrates the current public API, population reweighting, outcome summaries, and plotting.

Validation for this update: all 45 current package tests and 29 documentation doctest checks passed. The HTML build completed without warnings. The README's ROC examples rendered to `docs/biomarker-roc.png` and `docs/biomarker-roc-change.png`.

Example 2 was executed with marker-specific normal score distributions and unequal variances. Its AUCs (0.90, 0.94, 0.88, and 0.82) lie in [0.80, 0.95]. Independent true-status prevalences are 0.30, 0.40, 0.50, and 0.60; all 16 joint-stratum weights sum to one and reproduce those marginal prevalences. Derived operating points were checked against the supplied ROC samples, including endpoints and monotonicity. The regenerated schema, four-ROC overlay, and two shared-scale ROC surfaces are `docs/platform-therapy-schema.svg`, `docs/platform-biomarker-rocs.png`, and `docs/platform-biomarker-roc-change.png`. Each surface marks zero change at Current and the best sampled threshold along its ROC. RMST and AUCs were recomputed for this configuration.

Unfiltered test discovery also finds `tests/test_parity.py`, which targets the archived `adaptmark` package. That test module cannot load in the current environment because `adaptmark` is not installed; it is separate from the 45 current OOMAMI tests above.

These are software checks of the specified model behavior. They do not establish scientific validation of the input assumptions. Minimum dependency versions, a live Jupyter kernel session, and remote CI execution were not checked in this update.
