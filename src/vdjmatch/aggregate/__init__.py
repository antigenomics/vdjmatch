"""Epitope-level enrichment aggregation."""

__all__ = ["epitope_summary", "best_call"]


def __getattr__(name):
    # CLI registration can import aggregation helpers before selecting its CPU budget.
    if name in __all__:
        from . import enrichment
        return getattr(enrichment, name)
    raise AttributeError(name)
