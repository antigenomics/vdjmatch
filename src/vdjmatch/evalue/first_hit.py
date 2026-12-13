"""First-hit (adaptive-scope) control-calibrated E-values.

This diagnostic evaluates E at each query's nearest VDJdb hit within
``max_edits``, ``max_ins`` and ``max_dels``. The matched control count at that
radius determines the expected number of neighbours. The radius alone does
not establish significance. Each side uses one wide search and counts at
smaller radii are derived from the per-hit edit
decomposition. ``E = (N/M)·n_control(r*)``; ``p_enrichment = Poisson P(X ≥ n_target(r*) | E)``.
"""

from __future__ import annotations

from seqtree import Index, SearchParams
from seqtree.evalue import evalue_result

from .._util import progress


def scope(
    max_edits: int = 5, max_ins: int = 2, max_dels: int = 2, **kw
) -> SearchParams:
    """First-hit search ball: up to ``max_edits`` total edits, at most ``max_ins`` ins and ``max_dels``
    del (default 5 / 2 / 2)."""
    return SearchParams(
        max_subs=max_edits,
        max_ins=max_ins,
        max_dels=max_dels,
        max_total_edits=max_edits,
        engine="seqtm",
        **kw,
    )


def _cost_lists(idx: Index, queries, params, threads, exclude_exact, chunk, desc, prog):
    out = []
    qs = queries if isinstance(queries, list) else list(queries)
    size = chunk if chunk > 0 else len(qs) or 1
    starts = range(0, len(qs), size)
    for start in progress(starts, total=len(starts), desc=desc, enable=prog):
        for hl in idx.search_batch(qs[start:start + size], params, threads):
            cs = [(h.n_subs + h.n_ins + h.n_dels, h.ref_id) for h in hl]
            if exclude_exact:
                cs = [(c, r) for c, r in cs if c > 0]
            out.append(
                sorted(cs, key=lambda x: x[0])
            )  # by total-edit cost, nearest first
    return out


def scan(
    target: Index,
    target_epi: list[str],
    control: Index,
    queries,
    *,
    target_v: list[str] | None = None,
    params: SearchParams | None = None,
    threads: int = 0,
    exclude_exact: bool = False,
    chunk: int = 10000,
    progress: bool = False,
):
    """One wide search per side. Returns ``(target_hits, control_costs)`` where ``target_hits[q]`` is a
    cost-sorted list of ``(total_edits, epitope)`` — or ``(total_edits, epitope, ref_v)`` when
    ``target_v`` (ref_id -> V gene) is given, for the V+CDR3 joint E-value — and ``control_costs[q]`` a
    cost-sorted list of edits. ``target_epi`` maps each target ``ref_id`` to its epitope. ``chunk`` bounds
    memory / drives the progress bar (``progress=True``)."""
    params = params or scope()
    queries = list(queries)
    th = _cost_lists(target, queries, params, threads, exclude_exact, chunk, "search: target", progress)
    ch = _cost_lists(control, queries, params, threads, exclude_exact, chunk, "search: control", progress)
    if target_v is not None:
        target_hits = [[(c, target_epi[r], target_v[r]) for c, r in t] for t in th]
    else:
        target_hits = [[(c, target_epi[r]) for c, r in t] for t in th]
    return (target_hits, [[c for c, _ in cc] for cc in ch])


def pvalue(
    target_hits, control_costs, N: int, M: int, epitope: str | None = None
) -> dict:
    """First-hit E-value at the nearest (optionally ``epitope``-restricted) target hit:
    ``E = (N/M)·n_control(r*)``, ``p_enrichment = P(X ≥ n_target(r*) | E)``. ``N`` is the target size
    (use the epitope's size when ``epitope`` is set), ``M`` the control size."""
    th = (
        target_hits
        if epitope is None
        else [hit for hit in target_hits if hit[1] == epitope]
    )
    if not th:
        return {
            "radius": None,
            "n_target": 0,
            "n_control": 0,
            "E": 0.0,
            "p_enrichment": 1.0,
        }
    r = th[0][0]
    n_t = sum(hit[0] <= r for hit in th)
    n_c = sum(1 for c in control_costs if c <= r)
    result = evalue_result(n_t, n_c, N, M)
    return {"radius": r, **result}
