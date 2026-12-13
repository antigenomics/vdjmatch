"""Sparse, cutoff-bound VDJmatch membership for fixed observed and mock TRB panels."""

import numpy as np
import polars as pl
from scipy.sparse import coo_matrix
from seqtree import Index, amino_acids

from ..evalue.v_alleles import _eligible, _prepare
from ..evalue.fixed_target import fixed_target_scores
from ..match.geometry import distance_matrix, precompute_v_loop_distances
from ..match.scope import search_params

GEOMETRY_KEYS = ["cdr3b", "nativeb"]
PANEL_KEYS = ["group_id", "replicate"]


def _normalized(frame, context):
    renamed = frame.rename({"junction_aa": "cdr3b", "v": "vb"})
    return _prepare(renamed, "b", context["model"], species=context["species"]).filter(_eligible("b", "native", 5))


class _PanelScorer:
    """Shortlist by a lower bound, then apply the frozen score to full panels."""

    def __init__(self, junctions, native_v, groups, context, geometry,
                 cutoff, threads):
        self.junctions = list(junctions)
        self.v = list(native_v)
        self.groups = groups
        self.context = context
        self.alleles, self.correction = geometry
        _, native_v_cost = context["tables"]["TRB"]
        self.weighted_v = native_v_cost + self.correction
        assert self.weighted_v.min() >= 0
        self.cutoff = cutoff
        self.threads = threads
        self.ref_v = np.searchsorted(self.alleles, self.v)
        self.radius = -cutoff
        # Every insertion, deletion or substitution costs at least three units
        # in the native weighted CDR3 metric. This is checked against the
        # prepared matrix, and the native single-gap objective dominates
        # unrestricted unit Levenshtein at the same minimum per-edit cost.
        aa = [amino_acids().index(letter) for letter in "ACDEFGHIKLMNPQRSTVWY"]
        c = context["costs"][np.ix_(aa, aa)]
        off_diag = c[~np.eye(len(c), dtype=bool)]
        self.edit_cost = 3 * min(off_diag[off_diag > 0].min(), context["distance_units"][0])
        assert np.min(np.diag(c)) == np.max(np.diag(c)) == 0
        assert not np.any((off_diag == 0))  # the repertoire alphabet has no zero-cost substitutions
        self.budget = max(0, int(np.floor(self.radius / self.edit_cost)))
        self.cores = [seq[3:-2] for seq in self.junctions]
        self.nonempty = np.flatnonzero([bool(s) for s in self.cores])
        self.index = Index.build([self.cores[i] for i in self.nonempty], alphabet="aa") if self.nonempty.size else None

        refs = np.concatenate(self.groups)
        panels = np.repeat(np.arange(len(self.groups)), [len(g) for g in self.groups])
        self.membership = coo_matrix(
            (np.ones(refs.size, dtype=bool), (refs, panels)),
            shape=(len(self.cores), len(self.groups)),
        ).tocsr()

    def _distance(self, seq, v, refs, r_v):
        workers = min(self.threads, max(1, len(seq) * len(refs) // 100_000))
        return distance_matrix(seq, refs, v, r_v, species="human", threads=workers,
                               v_loop_distances=self.context, allow_short=True)

    def _pairs(self, query, reference, nonempty, index, q_v, r_v, offsets, radius):
        """Return all pairs whose unrestricted edit and V costs meet a certified bound."""
        if not query or not reference or radius < 0:
            return np.empty((0, 2), dtype=np.intp)
        q_len = np.fromiter(map(len, query), dtype=np.intp, count=len(query))
        r_len = np.fromiter(map(len, reference), dtype=np.intp, count=len(reference))
        q_nonempty = np.flatnonzero(q_len)
        gap = 6 * self.context["distance_units"][0]
        radius = np.nextafter(radius, np.inf)
        maximum = int(np.floor(2 * radius))
        edit_limit = int(np.floor(radius / self.edit_cost))
        batches = []

        def retain(q, r, bound):
            keep = bound + offsets[q_v[q], r_v[r]] <= radius
            if keep.any():
                batches.append(np.column_stack((q[keep], r[keep])))

        if index is not None and q_nonempty.size:
            # The trie uses penalty zero to mean an unrestricted weighted
            # search, so explicitly use exact sequence equality at radius zero.
            params = search_params(
                f"{edit_limit},{edit_limit},{edit_limit},{edit_limit}",
                **(dict(matrix=self.context["count_matrix"], max_penalty=maximum,
                        gap_open=gap, gap_extend=gap) if maximum else {}),
            )

            def consume(start, stop, hits):
                block = np.asarray(hits)
                if block.size:
                    retain(q_nonempty[block[:, 0]], nonempty[block[:, 1]], block[:, 2] * 0.5)

            index.search_batch_consume([query[i] for i in q_nonempty], params, consume,
                                       threads=self.threads, chunk_size=1024, max_hit_bytes=64 * 1024**2)

        # An empty core costs exactly one linear gap against a nonempty
        # core. Handle it explicitly because the trie omits empty strings.
        def empty_pairs(q, r):
            if q.size and r.size:
                qi = np.repeat(q, r.size)
                ri = np.tile(r, q.size)
                retain(qi, ri, gap * 0.5 * (q_len[qi] + r_len[ri]))

        empty_pairs(np.flatnonzero(q_len == 0), np.flatnonzero(r_len * gap <= maximum))
        empty_pairs(np.flatnonzero((q_len > 0) & (q_len * gap <= maximum)), np.flatnonzero(r_len == 0))
        return np.concatenate(batches) if batches else np.empty((0, 2), dtype=np.intp)

    def batches(self, sequences, alleles):
        """Yield candidate observation indices and their panel membership masks."""
        q_v = np.searchsorted(self.alleles, alleles)
        for start in range(0, len(sequences), 32_768):
            stop = min(start + 32_768, len(sequences))
            trimmed = [s[3:-2] for s in sequences[start:stop]]
            v = q_v[start:stop]
            pairs = self._pairs(trimmed, self.cores, self.nonempty, self.index, v, self.ref_v,
                                self.weighted_v, self.radius)
            if not pairs.size:
                continue
            q, r = pairs.T
            eligible, local = np.unique(q, return_inverse=True)
            hits = coo_matrix(
                (np.ones(q.size, dtype=bool), (local, r)), shape=(eligible.size, len(self.cores))
            ).tocsr()
            panels = (hits @ self.membership).tocsc()
            passed = np.zeros((eligible.size, len(self.groups)), dtype=bool)
            for i, cols in enumerate(self.groups):
                rows = panels.indices[panels.indptr[i]:panels.indptr[i + 1]]
                limit = max(1, 4_000_000 // max(1, len(cols)))
                refs = [self.junctions[j] for j in cols]
                r_v = [self.v[j] for j in cols]
                for offset in range(0, rows.size, limit):
                    block = rows[offset:offset+limit]
                    positions = start + eligible[block]
                    native = self._distance([sequences[j] for j in positions], [alleles[j] for j in positions], refs, r_v)
                    delta = self.correction[np.ix_(q_v[positions], self.ref_v[cols])]
                    _, result = fixed_target_scores(native, delta,
                                                    np.zeros(native.shape, dtype=bool))
                    passed[block, i] = result >= self.cutoff
            yield start + eligible, passed


class VxMockPanels:
    """Count observations within the nearest-distance cutoff for each fixed panel."""

    def __init__(self, cutoff):
        self.context = precompute_v_loop_distances(species="human")
        self.cutoff = cutoff
        self.ready_panels = None
        self.sample_audit = []

    def initialize(self, panels, threads):
        self.inventory = panels.select(PANEL_KEYS).unique().sort(PANEL_KEYS)
        prepared = _normalized(panels, self.context).select(*PANEL_KEYS, *GEOMETRY_KEYS).unique()
        keys = prepared.select(GEOMETRY_KEYS).unique().sort(GEOMETRY_KEYS).with_row_index("key")
        prepared = prepared.join(keys, on=GEOMETRY_KEYS, validate="m:1")
        groups = {
            identity: part.sort("key")
            for identity, part in prepared.partition_by(*PANEL_KEYS, as_dict=True).items()
        }
        members = []
        for identity in self.inventory.iter_rows():
            rows = groups.get(identity, prepared.head(0))
            members.append(rows["key"].to_numpy())
        from ..match.score_rule import _regional_corrections

        if not keys.height:
            raise ValueError("no resolved receptor key in any VDJmatch reference panel")
        geometry = _regional_corrections(self.context, "TRB")
        self.scorer = _PanelScorer(keys["cdr3b"], keys["nativeb"], members,
                                  self.context, geometry, self.cutoff, threads)
        self.ready_panels = panels
        print(f"{len(keys):,} unique panel keys; "
              f"edit shortlist bound {self.scorer.budget}", flush=True)

    def count(self, observations, panels, *, threads):
        if self.ready_panels is None:
            self.initialize(panels, threads)
        if panels is not self.ready_panels:
            raise ValueError("VDJmatch requires the same fixed panels throughout the run")
        queries = _normalized(observations, self.context).group_by(GEOMETRY_KEYS).agg(
            pl.len().alias("source_rows"),
            pl.col("count").sum().alias("reads"),
            pl.col("count").alias("abundances"),
        ).sort(GEOMETRY_KEYS)
        query_seq = queries["cdr3b"].to_list()
        query_v = queries["nativeb"].to_list()
        abundances = [[] for _ in range(self.inventory.height)]
        shortlisted = 0
        for positions, matches in self.scorer.batches(query_seq, query_v):
            shortlisted += len(positions)
            for j in np.flatnonzero(matches.any(axis=0)):
                selected = positions[matches[:, j]]
                abundance = queries[selected.tolist()]["abundances"].explode(empty_as_null=True).to_list()
                abundances[j].extend(abundance)
        result = self.inventory.with_columns(
            pl.Series("matched_records", [len(v) for v in abundances], dtype=pl.Int64),
            pl.Series("matched_reads", [sum(v) for v in abundances], dtype=pl.Int64),
            pl.Series("matched_abundances", abundances, dtype=pl.List(pl.Int64)),
        )
        self.sample_audit.append({
            "source_rows": observations.height,
            "resolved_rows": int(queries["source_rows"].sum()),
            "distinct_geometry_keys": queries.height,
            "shortlisted_geometry_keys": shortlisted,
        })
        print(f"Geometry keys {queries.height:,}; shortlisted {shortlisted:,} across all panels", flush=True)
        return result
