"""Soft-V search uses BLOSUM62 on aligned CDR1, CDR2 and HV4.

Historical replay uses the following CDR1 + CDR2 baseline.

A V-gene match is itself a strong specificity prior (same-V CDR3 neighbours share an epitope far more
often than cross-V ones; see ``bench/vgene_strat.py`` (removed; in git history)). To extend that prior to germline-similar genes
(e.g. ``TRBV5-1`` ≈ ``TRBV5-8``) we compare V genes by their germline CDR1 and CDR2 loops — the two
principal antigen/MHC-contacting regions outside CDR3 — bundled in ``resources/vgene/human_v_cdr12.tsv``
(first allele per family, from ``mirpy``'s IMGT region annotation). The DE-loop / "CDR2.5" sits inside
FWR3. This historical similarity uses CDR1 and CDR2. The aligned geometry in
``match.geometry`` includes CDR2.5 in cdr12plus. Annotation uses cdr12-fmu instead.

Similarity is the ``difflib`` ratio over the concatenated CDR1+CDR2 string (stdlib, length-robust);
single-linkage clustering at a similarity cut yields fuzzy V groups.
"""
from __future__ import annotations

from difflib import SequenceMatcher
from importlib import resources

from .regions import gene_family


def load_v_cdr12(chain: str | None = None, path=None) -> dict[str, str]:
    """Map V gene family -> germline ``CDR1+CDR2`` string (optionally filtered to one ``chain``)."""
    src = path or (resources.files("vdjmatch.resources") / "vgene" / "human_v_cdr12.tsv")
    out: dict[str, str] = {}
    with open(src) as fh:
        next(fh)
        for line in fh:
            ch, v, c1, c2 = line.rstrip("\n").split("\t")
            if chain is None or ch == chain:
                out[v] = c1 + c2
    return out


def load_v_regions(chain: str | None = None, path=None) -> dict[str, dict[str, str]]:
    """Map V gene family -> germline framework/CDR regions ``{fwr1,cdr1,fwr2,cdr2,fwr3}`` (first
    allele per family, from ``resources/vgene/human_v_regions.tsv``; the DE-loop/"CDR2.5" lives inside
    ``fwr3``). Used to ask which FR/CDR region's identity, if any, recovers the same-V prior."""
    src = path or (resources.files("vdjmatch.resources") / "vgene" / "human_v_regions.tsv")
    out: dict[str, dict[str, str]] = {}
    with open(src) as fh:
        hdr = next(fh).rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if chain is None or d["chain"] == chain:
                out[d["v"]] = {r: d[r] for r in ("fwr1", "cdr1", "fwr2", "cdr2", "fwr3")}
    return out


_LOOPS: dict[str, str] = {}


def _similarity(f1, f2, loops):
    if f1 == f2:
        return 1.0
    l1, l2 = loops.get(f1), loops.get(f2)
    if not l1 or not l2:
        return 0.0
    return SequenceMatcher(None, l1, l2).ratio()


def soft_hit_weights(hits, locus, species, scale):
    """Resolve each distinct junction once per hit batch, before the radius reductions."""
    import polars as pl
    from ..evalue.control import _organism
    from .v_loop_model import load_v_loops, resolve_with_fallback

    try:
        organism = _organism(species)
    except ValueError:
        # No species-specific template for an untyped or mixed catalogue.
        return pl.lit(1.0).alias("_vweight")
    model = load_v_loops(organism)
    sides = ("query", "db")
    calls = pl.concat([hits[side + "_v"] for side in sides])
    junctions = pl.concat([hits[side + "_cdr3"] for side in sides])
    alleles, _, _ = resolve_with_fallback(calls, model, locus=locus, junctions=junctions, species=organism)
    pairs = pl.DataFrame({"_qv": alleles[:hits.height], "_dv": alleles[hits.height:]})
    unique = pairs.unique()
    unique = unique.with_columns(pl.Series("_vweight", soft_v_weights(unique, model=model, scale=scale)))
    return pairs.join(unique, on=pairs.columns, how="left", maintain_order="left", nulls_equal=True)["_vweight"]


def soft_v_weights(pairs, species="human", *, model=None, scale=1.0):
    """BLOSUM62 on aligned CDR1, CDR2 and HV4. One ceiling costs one maximal junction substitution.

    Return neutral weights for unmodelled pairs. Keep allele-specific loops.
    Scale is the junction substitution ceiling divided by the edit-search temperature.
    """
    import numpy as np
    import polars as pl
    from .geometry import _v_loop_groups
    from .scoring import germline_costs
    from .v_loop_model import load_v_loops, resolve_with_fallback
    from ..evalue.control import _organism

    weights = np.ones(pairs.height)
    if pairs.is_empty() or pairs["_qv"].equals(pairs["_dv"]):
        return weights
    calls = pl.concat([pairs["_qv"], pairs["_dv"]])
    if model is None:
        model = load_v_loops(_organism(species))
        calls, _, _ = resolve_with_fallback(calls, model, locus=None, junctions=None, species=species)
    alleles = calls.to_list()
    left, right = alleles[:pairs.height], alleles[pairs.height:]
    for locus in ("TRA", "TRB"):
        rows = [i for i, (a, b) in enumerate(zip(left, right))
                if a and b and a != b and model[a]["locus"] == model[b]["locus"] == locus]
        if rows:
            genes = [side[i] for side in (left, right) for i in rows]
            distances, indices = _v_loop_groups(genes, model, germline_costs(scale))
            weights[rows] = np.exp(-distances[indices[:len(rows)], indices[len(rows):]])
    return weights


def precompute_v_similarities(query_genes, reference_genes=None, *, loops=None):
    """Run-local directed legacy CDR1+CDR2 ratios for the used gene families.

    SequenceMatcher can be asymmetric: query/reference order is retained. Unknown
    same-family calls still receive 1, including the two empty-family calls.
    An explicit loop model is optional; the default preserves the shipped human
    model used by the historical scorer. No computed table is globally retained.
    """
    queries=sorted({gene_family(v) for v in query_genes})
    references=queries if reference_genes is None else sorted({gene_family(v) for v in reference_genes})
    loops=load_v_cdr12() if loops is None else loops
    return {(q,r):_similarity(q,r,loops) for q in queries for r in references}


def vsim(v1: str | None, v2: str | None) -> float:
    """Germline CDR1+CDR2 similarity in ``[0,1]`` between two V genes (1.0 = same family or identical
    loops; 0.0 if either loop is unknown). Allele suffixes are stripped; IMGT gene names retain slashes."""
    if not _LOOPS:
        _LOOPS.update(load_v_cdr12())
    f1, f2 = gene_family(v1), gene_family(v2)
    return _similarity(f1,f2,_LOOPS)


def v_clusters(chain: str, cut: float = 0.8) -> dict[str, int]:
    """Single-linkage cluster V families at a CDR1+CDR2 similarity ``cut``; returns ``v -> cluster_id``.
    Genes whose contacting loops are >= ``cut`` similar are merged (fuzzy V matching)."""
    loops = load_v_cdr12(chain)
    vs = sorted(loops)
    parent = {v: v for v in vs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(vs):
        for b in vs[i + 1:]:
            if SequenceMatcher(None, loops[a], loops[b]).ratio() >= cut:
                parent[find(a)] = find(b)
    roots = {}
    return {v: roots.setdefault(find(v), len(roots)) for v in vs}


def _demo():
    assert vsim("TRBV5-1", "TRBV5-1*02") == 1.0          # same family / allele -> identical
    assert vsim("TRBV5-1", "NOPE") == 0.0                # unknown gene -> 0
    # contacting-loop similarity tracks germline relatedness but NOT family number: TRBV5-1 and
    # TRBV5-8 share CDR1 yet differ in CDR2, so they are only moderately similar.
    assert vsim("TRBV5-1", "TRBV5-8") > vsim("TRBV5-1", "TRBV19")
    cl = v_clusters("TRB", cut=0.8)
    assert len(set(cl.values())) < len(cl)               # some genes merge into fuzzy V groups
    merged = next((a, b) for a in cl for b in cl if a < b and cl[a] == cl[b])
    print("vsim(5-1,5-8)=%.3f  vsim(5-1,19)=%.3f  TRB groups=%d/%d (e.g. %s~%s)"
          % (vsim("TRBV5-1", "TRBV5-8"), vsim("TRBV5-1", "TRBV19"),
             len(set(cl.values())), len(cl), merged[0], merged[1]))


if __name__ == "__main__":
    _demo()
