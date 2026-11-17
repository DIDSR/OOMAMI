"""Bundled source data supplied with the notebooks; see docs/provenance.md."""
from importlib.resources import files
def data_path(name):
    return files(__package__).joinpath(name)
