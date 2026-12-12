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


# Number of copies of CDR1/CDR2, CDR2.5 and the MHC-contact framework block.
V_REGION_COPIES = {
    "cdr12plus": (1, 1, 0),
    "cdr12": (1, 0, 0),
    "double-cdr12": (2, 1, 0),
    "cdr12plus-mhc": (1, 1, 1),
    "cdr12-fmu": (1, 0, 1),
}

GRADED_FAMILIES = ('unit', 'v-unit', 'weighted', 'v-weighted')
#: ``knn-density`` fixes the neighbourhood size and lets the radius move, so two targets
#: of very different reference counts are asked the same question; every other arm fixes
#: a hit-defined ball instead. See :mod:`vdjmatch.evalue.knn_density`.
#: The one scoring route. Ordinary annotation and every benchmark replay score through
#: this rule; there is no second route to fall back to.
DEFAULT_NEIGHBORHOOD = "inverse-rank"

NEIGHBORHOOD_ARMS = ("hard", "early", "inverse-rank", "inverse-rank-distinct", "inverse-rank-shell", "inverse-rank-taper", "knn-density", "order-statistic")

#: Default neighbourhood size for ``knn-density``: DBSCAN's minPts less the point itself,
#: the same k the clustering verb selects a radius for, and the smallest k at which a
#: neighbourhood is more than the single nearest hit.
KNN_K = 2

#: How the inverse-rank similarity term is placed on a common scale across targets of
#: unequal reference count. ``none`` leaves the frozen scorer untouched. ``order-statistic``
#: subtracts the proximity a target of that size yields under the lane's own background
#: distance distribution, which is what :func:`vdjmatch.evalue.neighborhood.order_statistic_proximity`
#: returns; the correction is a per-target constant, so ranking *within* one target --
#: which is what the TCRvdb and measured-NLV curves read -- is unchanged wherever the
#: whole rank budget is reached.
NEIGHBORHOOD_CENTRING = ("none", "order-statistic", "standardised", "tail-probability")

#: Observations the smallest order-statistic quantile the rank budget asks for must rest
#: on. The smallest quantile is ``1 / (N + 1)`` for the largest target, so the number of
#: background receptors to probe follows from it and the reference size rather than being
#: chosen: ``probes = MIN_TAIL_SAMPLES * (N + 1) / reference``, within the bounds below.
MIN_TAIL_SAMPLES = 1000
MIN_BACKGROUND_PROBES = 64
MAX_BACKGROUND_PROBES = 2048
BACKGROUND_SEED = 20261209

#: Prior on which declared target a supported query belongs to. ``catalogue-share`` is
#: the target's share of the declared reference records, in bits, which is the ordinary
#: Bayes prior and carries a slope of one bit per doubling of the pool.
TARGET_PRIORS = ("none", "catalogue-share")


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

# Historical stem4 kernel, shared by detailed evidence and reference calibration.
STEM4_GEOMETRY = dict(matrix="blosum62", ctrim=3, stem_depth=4, stem_weight=1.0,
                      v_loop_weight=1, v_regions="cdr12plus", alphabet="full",
                      position_weighting="uniform")
