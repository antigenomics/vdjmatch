"""VDJdb fetch, cache, and parse."""

from .vdjdb import fetch_latest, fetch_hf, load, provenance, reference_tag, replicated
from . import schema

__all__ = ["fetch_latest", "fetch_hf", "load", "provenance", "reference_tag", "replicated", "schema"]


def input_identities(paths):
    """Preserve directory reference provenance alongside raw file digests."""
    from .cache import sha256

    return {str(p): provenance(p) if p.is_dir() else sha256(p) for p in paths}
