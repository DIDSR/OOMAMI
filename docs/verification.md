# Verification — 2026-10-25

Verified locally with Python 3.12. Built and installed both an editable package and a standalone wheel. Ran the 18-test suite against the installed wheel: all tests passed. The GitHub Actions matrix is provided but has not been run remotely.

The nine notebook-parity tests independently execute functions from the archived notebooks and compare historical fits, subgroup curves, prevalence-dependent ROC optima, seeded cohorts, priority RMST values, variance constants, bootstrap outputs, coverage summaries, B/C/P design estimates and pixel traces. Positive-effect numerical comparisons use relative tolerance 1e-12; the pixel-coordinate DataFrames match exactly.

Additional checks cover study isolation, invalid settings, unsupported RMST horizons, nonpositive superiority effects, perfect-assay allocation, toxicity-time bounds, a known KM integral, mixture identities and uniform-policy boundaries.

Completed end-to-end runs:

- Baseline package workflow: historical fit, survival and ROC figures, B/C/P CSV.
- Priority package workflow with smoke settings.
- CheckMate package workflow: all CSV, JSON, PNG and SVG exports. The exported digitized-curve CSV matches the original notebook's CSV exactly.
- Every code cell in the new quickstart, executed as Python in order.
- All four archived notebook workflows via `examples/reproduce_notebook.py`, including the full priority and original ADAPT simulation repetitions. GIF generation was skipped.

Inspected baseline ROC and CheckMate treatment-panel images. Original figure workflows preserve the original styling; new API exports may use different figure styling and summary column names.

Not verified: GIF rendering, a live Jupyter kernel session, minimum dependency versions, the remote CI matrix, scientific validation of the source model assumptions, or prospective trial operating characteristics. Numerical agreement with notebooks is a software regression check.
