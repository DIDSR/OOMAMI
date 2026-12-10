REM HTML build
python -m pip install -r docs/requirements.txt
python -m sphinx -b html -W --keep-going docs docs/_build/html

REM PDF build
REM conda install -c conda-forge miktex inkscape
REM miktex also required a lot of dependencies (used Codex for this)
@REM python -m pip install -r docs/requirements-pdf.txt
@REM python -m sphinx -M latexpdf docs docs/_build_pdf -t pdf -W --keep-going