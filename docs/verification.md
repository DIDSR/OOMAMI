# Verification - 2026-12-09

The current OOMAMI checks cover schema construction, analysis, naming, and plotting:

- `tests/test_schema.py`: finite-mixture RMST and survival, sequential intervals, survivor selection, shared outcomes, boundary probabilities, custom measurement models and rules, population reweighting, and validation.
- `tests/test_node_names.py`: deterministic default names, explicit-name reservation, shared nodes, immutable reuse, marker selection, and population names.
- `tests/test_plotting.py`: node shapes, labels, shared-node placement, incoming edges, and SVG export.

Run these checks from the repository root:

```console
python -m unittest discover -s tests -p test_schema.py
python -m unittest discover -s tests -p test_node_names.py
python -m unittest discover -s tests -p test_plotting.py
```

Build the documentation and run its short executable examples:

```console
python -m sphinx -b html -W --keep-going docs docs/_build/html
python -m sphinx -b doctest -W --keep-going docs docs/_build/doctest
```

The README contains runnable examples for a single binary decision and an unbalanced six-outcome tree. The Sphinx quickstart and example pages include their code directly. `notebooks/01_package_quickstart.ipynb` also demonstrates the current public API, population reweighting, outcome summaries, and plotting.

Validation for this update: all 32 current package tests and 21 documentation doctest checks passed; the HTML build completed without warnings, and the updated quickstart notebook's code cells executed successfully.

These are software checks of the specified model behavior. They do not establish scientific validation of the input assumptions. Minimum dependency versions, a live Jupyter kernel session, and remote CI execution were not checked in this update.
