Build and maintain the documentation
====================================

Build HTML
----------

From the repository root, install the documentation requirements and build with
warnings treated as errors:

.. code-block:: console

   python -m pip install -r docs/requirements.txt
   python -m sphinx -b html -W --keep-going docs docs/_build/html

``docs/requirements.txt`` explicitly lists Sphinx >=7.4,<10 and installs OOMAMI
with its runtime dependencies for API imports. Those dependencies are declared
in ``pyproject.toml``: NumPy >=1.24, SciPy >=1.10, and Matplotlib >=3.7.
Python 3.10 or later is required. Sphinx provides the Alabaster theme and all
extensions used by this site.

Alternatively, ``python -m pip install -e ".[docs]"`` installs the same
dependencies using the documentation extra in ``pyproject.toml``. Keep the
Sphinx version range consistent between that extra and ``docs/requirements.txt``.

Open ``docs/_build/html/index.html`` in a browser. The generated site includes
search, the API index, and implementation source links. All assets are local;
the build does not require a remote inventory, font, or CDN.

To serve the output over HTTP:

.. code-block:: console

   python -m http.server 8000 --directory docs/_build/html

Then visit ``http://localhost:8000``. Press Ctrl+C to stop the server.

The generated HTML directory is static and can be uploaded to a static hosting
service. This repository configuration builds locally and does not publish
automatically. Generated output is ignored by version control.

Check executable examples
-------------------------

Run the short interactive examples in the guides with Sphinx's doctest builder:

.. code-block:: console

   python -m sphinx -b doctest -W --keep-going docs docs/_build/doctest

The quickstart and unbalanced example code blocks are included directly from
``README.md``. Run those complete examples from the repository root to check
their printed results and regenerate the tracked schema SVGs.

Maintain the API reference
---------------------------

The reference uses Sphinx's built-in
`autodoc <https://www.sphinx-doc.org/en/master/usage/extensions/autodoc.html>`_
extension. It imports ``src/oomami`` during the build and reads live signatures,
class members, and docstrings. The package version is also read from the source.

When adding a public object, export it through ``oomami.__all__``, document it
on the appropriate page under ``docs/api``, and add it to the summary table in
``docs/api/index.rst``. Keep usage guidance and parameter constraints consistent
with the implementation, then run the HTML and doctest builds.

The existing Markdown documents remain available in the repository. Sphinx
uses the reStructuredText pages as its navigation and reference sources.
