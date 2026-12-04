"""Reproducible ``match`` parameters as a JSON-serialisable dataclass.

``Params`` captures every knob the ``match`` subcommand exposes (search scope, scoring matrix,
gene-match constraints, E-value/alignment toggles, species, threads). It can be loaded from a JSON
config, merged with explicit CLI overrides, and written back next to a run so any annotation is
reproducible from its ``<prefix>.params.json``.
"""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path


GRADED_FAMILIES = ('unit', 'v-unit', 'weighted', 'v-weighted')
#: Proximity half-distances in deployed distance units. Twelve units charge
#: one maximally dissimilar central CDR3 substitution; one is the baseline unit.
TRANSFER_DISTANCE_UNITS = {"transfer-12": 12., "transfer-1": 1., "rank-decision": 1.}
NEIGHBORHOOD_ARMS = ("hard", "early", "inverse-rank", "inverse-rank-distinct", "inverse-rank-shell",
                     "inverse-rank-taper", "knn-density", "kernel-odds", *TRANSFER_DISTANCE_UNITS)

#: Default neighbourhood size for ``knn-density``: DBSCAN's minPts less the point itself,
#: the same k the clustering verb selects a radius for, and the smallest k at which a
#: neighbourhood is more than the single nearest hit.
KNN_K = 2


@dataclasses.dataclass
class Params:
    """Effective ``match`` parameters (one run's full configuration)."""

    scope: str = "1,0,0,1"  # subs,ins,dels,total-edits
    matrix: str = "vdjam"  # "vdjam" | "none"
    min_score: int = 0  # minimum VDJdb confidence score
    match_v: bool = False  # require V gene to match
    match_j: bool = False  # require J gene to match
    evalue: bool = True  # compute control-calibrated E-value
    align: bool = True  # emit per-hit CIGAR/alignment
    species: str = "HomoSapiens"  # species filter
    locus: str | None = None  # single-chain reference selector and missing query-locus hint
    threads: int = 0  # automatic native budget, using allocated physical cores

    def validate(self) -> None:
        """Reject invalid numerical budgets and configuration types."""
        from .match.scope import parse_scope

        parse_scope(self.scope)
        for name in ("threads", "min_score"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError(f"{name} must be a nonnegative integer")
        for name in ("match_v", "match_j", "evalue", "align"):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be boolean")
        if self.matrix not in {"vdjam", "none"}:
            raise ValueError("matrix must be vdjam or none")
        if not isinstance(self.species, str) or not self.species:
            raise ValueError("species must be a nonempty string")
        if self.locus not in (None, "TRA", "TRB"):
            raise ValueError("locus must be TRA, TRB or None")

    @classmethod
    def defaults(cls) -> "Params":
        """Return a ``Params`` with all default values."""
        return cls()

    @classmethod
    def from_json(cls, path) -> "Params":
        """Load params from a JSON file, ignoring unknown keys."""
        data = json.loads(Path(path).read_text())
        fields = {f.name for f in dataclasses.fields(cls)}
        out = cls(**{k: v for k, v in data.items() if k in fields})
        out.validate()
        return out

    def to_json(self, path) -> None:
        """Write params to ``path`` as pretty-printed JSON."""
        Path(path).write_text(json.dumps(dataclasses.asdict(self), indent=2) + "\n")
