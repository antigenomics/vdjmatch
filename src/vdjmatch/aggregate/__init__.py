"""Aggregate search evidence and produce repertoire and manuscript tables.

The peptide–MHC scoring rule lives in runner.scoring. The best_call export
selects edit-search hits using the NED-v1 reducer.
"""

__all__ = ["epitope_summary", "best_call"]


def __getattr__(name):
    # CLI registration can import aggregation helpers before selecting its CPU budget.
    if name in __all__:
        from . import enrichment
        return getattr(enrichment, name)
    raise AttributeError(name)
