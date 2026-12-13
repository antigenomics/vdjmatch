"""Rank peptide–MHC evidence with annotate_repertoires.

Python ``annotate`` runs the edit-ball search exposed by ``vdjmatch match``.
Use ``annotate_repertoires`` for the inverse-rank peptide–MHC workflow of
``vdjmatch annotate``. Calibrated calls require a matched null bank.

``vdjmatch.precursor`` (T-cell precursor frequency for an epitope) needs the optional
``vdjmatch[precursor]`` extra and is deliberately **not** imported here — importing vdjmatch must
never pull in the recombination model.
"""
from importlib.metadata import PackageNotFoundError, version as _version

try:                                          # single source of truth: the installed distribution
    __version__ = _version("vdjmatch")
except PackageNotFoundError:                  # pragma: no cover - source tree without an install
    __version__ = "0+unknown"

def __getattr__(name):
    # CLI sets numerical budgets before importing the tabular/search runtime.
    if name in {"Annotator", "annotate", "TcrnetMatcher"}:
        from .api import Annotator, annotate, TcrnetMatcher
        return {"Annotator": Annotator, "annotate": annotate, "TcrnetMatcher": TcrnetMatcher}[name]
    if name == "receptor_distances":
        from .distances import receptor_distances
        return receptor_distances
    if name == "summarize_neighborhoods":
        from .aggregate.neighborhoods import summarize_neighborhoods
        return summarize_neighborhoods
    if name == "annotate_repertoires":
        from .runner.annotation import annotate_repertoires
        return annotate_repertoires
    raise AttributeError(name)

__all__ = ["receptor_distances", "summarize_neighborhoods", "annotate_repertoires", "Annotator", "annotate", "TcrnetMatcher", "__version__"]
