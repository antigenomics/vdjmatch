"""Region-aware CDR3 scoring: weight substitutions by where they fall in the rearrangement.

The germline-encoded V/J flanks of a CDR3 are near-invariant and their residues are determined by
gene choice, not antigen-driven selection; the non-template (NDN) core is where specificity-relevant
variation lives (see the scoring appendix, and Shcherbinin et al. 2023 on contacting regions). We
therefore weight each CDR3 position by ``1 - germline_retention`` — NDN positions get full weight,
germline flanks little — and score substitutions with the NDN-derived VDJAM matrix. The per-gene
germline-retention profiles are precomputed from the OLGA recombination model by ``mirpy``
(``mir.basic.trimming``) and shipped as ``resources/trimming/human_vj_retention.tsv``.
"""
from __future__ import annotations

import re
from importlib import resources

_ALLELE = re.compile(r"\*.*$")


def gene_family(g: str | None) -> str:
    """Strip allele suffixes, retaining IMGT gene names such as TRAV23/DV6: ``TRBV19*01`` -> ``TRBV19``."""
    return _ALLELE.sub("", g) if g else ""


def load_retention(path=None) -> dict[tuple[str, str, str], list[float]]:
    """Load germline-retention profiles, keyed by ``(chain, segment, gene_family)`` ->
    ``[p_retain per offset]`` (V from the N-anchor, J from the C-anchor). First allele per family."""
    src = path or (resources.files("vdjmatch.resources") / "trimming" / "human_vj_retention.tsv")
    out: dict[tuple[str, str, str], list[float]] = {}
    with open(src) as fh:
        next(fh)
        for line in fh:
            chain, seg, gene, off, p, _aa = line.rstrip("\n").split("\t")
            key = (chain, seg, gene_family(gene))
            out.setdefault(key, []).append(float(p))
    return out


def position_weights(length: int, v: str | None, j: str | None, chain: str,
                     ret: dict) -> list[float]:
    """Per-CDR3-position substitution weight ``= 1 - max(V-side, J-side) germline retention``.
    NDN core -> ~1; germline V/J flanks -> ~0. Unknown genes contribute 0 retention (full weight)."""
    rv = ret.get((chain, "V", gene_family(v)), [])
    rj = ret.get((chain, "J", gene_family(j)), [])
    w = []
    for i in range(length):
        a = rv[i] if i < len(rv) else 0.0
        k = length - 1 - i
        b = rj[k] if k < len(rj) else 0.0
        w.append(1.0 - max(a, b))
    return w


_RETENTION: dict | None = None


def germline_retention(chain: str, v: str | None, j: str | None, length: int) -> list[float]:
    """``r_i``, the probability that junction position ``i`` is still germline-encoded.

    This is the complement of :func:`position_weights`, named for the quantity it is, and
    reading the shipped profiles once per process. The profiles are an immutable published
    input, not a computed result carried between runs.
    """
    global _RETENTION
    if _RETENTION is None:
        _RETENTION = load_retention()
    return [1.0 - w for w in position_weights(length, v, j, chain, _RETENTION)]


def ndn_weights(length: int, v: str | None, j: str | None, chain: str, *,
                boundary: tuple[int, int] | None = None) -> list[float]:
    """Per-position junction weight: non-templated share times informativeness.

    .. math::

        \\omega_i \\;\\propto\\; (1 - r_i)\\, I_i, \\qquad \\textstyle\\sum_i \\omega_i = L

    ``r_i`` is the germline retention of :func:`germline_retention`, so ``1 - r_i`` is the
    probability that position ``i`` carries non-templated sequence: it is near zero at the
    conserved anchors, rises to one across the N-D-N core and falls again, and it is
    specific to the called V and J and to the junction's length, because the J-side profile
    is anchored at the C terminus. ``I_i`` is the empirical informativeness of
    :func:`significance_weights`, already at mean one.

    The product says a position earns weight when it is both *variable* -- the recombination
    model did not fix it -- and *discriminating* -- neighbours that differ there tend not to
    share an epitope. Neither factor is chosen; both are read off existing profiles, and
    there is no free parameter. Normalising the sum to ``L`` keeps the junction weight
    ``w_J`` meaning what it meant under uniform weights.

    ``boundary`` is the record's own resolved ARDA markup as a half-open ``(v_end, j_start)``
    junction interval. Where it is supplied it *measures* what the retention profile only
    predicts, so positions outside it are germline with certainty and carry no weight of
    their own; the V genes they encode are already scored by the aligned V-loop term. Where
    it is absent the model's graded profile stands on its own.
    """
    if length < 1:
        return []
    retained = germline_retention(chain, v, j, length)
    if boundary is not None:
        start, end = boundary
        if not 0 <= start <= end <= length:
            raise ValueError("ARDA boundaries must be a half-open junction interval")
        retained = [1.0 if i < start or i >= end else r for i, r in enumerate(retained)]
    informative = significance_weights(length)
    raw = [(1.0 - r) * s for r, s in zip(retained, informative)]
    total = sum(raw)
    if total <= 0:
        return [1.0] * length
    return [length * x / total for x in raw]


def load_significance(path=None) -> tuple[list[float], list[float]]:
    """End-anchored positional informativeness profiles ``(p_same_V, p_same_J)`` indexed by offset
    from the V- and J-anchors, from ``bench/scoring_analysis.py`` (removed; in git history). ``p_same[d]`` = P(neighbour shares
    epitope | a single substitution at offset ``d`` from that anchor), Beta-Binomial-smoothed; offsets
    ``>=`` the last index are pooled (the NDN core). High near the conserved anchors, low in the core."""
    src = path or (resources.files("vdjmatch.resources") / "trimming" / "position_significance.tsv")
    v: dict[int, float] = {}
    j: dict[int, float] = {}
    with open(src) as fh:
        next(fh)
        for line in fh:
            side, off, _n, p = line.rstrip("\n").split("\t")
            (v if side == "V" else j)[int(off)] = float(p)
    pv = [v[d] for d in range(len(v))]
    pj = [j[d] for d in range(len(j))]
    return pv, pj


_SIG: tuple[list[float], list[float]] | None = None


def significance_weights(length: int, sig=None) -> list[float]:
    """Per-position informativeness weight for a length-``length`` CDR3, **anchored from both ends**:
    a position is uninformative if it sits near *either* the germline V or J anchor (fixed absolute
    offsets), informative in the NDN core. ``omega(p) = 1 - max(p_same_V[dV], p_same_J[dJ])`` with
    ``dV=p``, ``dJ=L-1-p`` (capped at the profile length), normalised to mean 1. Gene-agnostic (cf. the
    gene-specific germline-retention weights of :func:`position_weights`)."""
    global _SIG
    if length < 2:
        return [1.0] * length
    pv, pj = sig if sig is not None else _SIG or load_significance()
    if sig is None and _SIG is None:
        _SIG = (pv, pj)
    raw = []
    for p in range(length):
        dv = min(p, len(pv) - 1)
        dj = min(length - 1 - p, len(pj) - 1)
        raw.append(1.0 - max(pv[dv], pj[dj]))
    mean = sum(raw) / len(raw) or 1.0
    return [w / mean for w in raw]


def significance_pssm(length: int, base: str = "blosum62", scale: int = 100):
    """Experiment-(2) as a native seqtree PSSM: a fixed-width ``PositionalMatrix`` that scales the
    base substitution matrix by the per-position informativeness factor (centre > V/J borders), so
    the engine itself up-weights central mismatches. ``pen(pos,a,b) = weight[pos] · base(a,b)``."""
    from seqtree import PositionalMatrix, SubstitutionMatrix
    b = getattr(SubstitutionMatrix, base)()
    w = [max(1, round(scale * x)) for x in significance_weights(length)]
    return PositionalMatrix.from_weights(b, w)


def vdjam_penalties(path=None) -> dict[tuple[str, str], float]:
    """Squared-distance penalty ``pen(a,b)=s_aa+s_bb-2*s_ab`` from the VDJAM similarity table
    (seqtree's ``from_similarity`` convention), computed in Python for region-aware rescoring."""
    src = path or (resources.files("vdjmatch.resources") / "vdjam.txt")
    sim: dict[tuple[str, str], float] = {}
    with open(src) as fh:
        next(fh)
        for line in fh:
            a, b, s = line.split()
            sim[(a, b)] = float(s)
    aas = sorted({a for a, _ in sim})
    return {(a, b): sim[(a, a)] + sim[(b, b)] - 2 * sim[(a, b)] for a in aas for b in aas}


def substitution_score(qseq: str, rseq: str, v: str | None, j: str | None, chain: str,
                       ret: dict, pen: dict) -> float:
    """Region-weighted substitution score between two equal-length CDR3s (the no-indel case, e.g.
    scope ``s,0,0,s``). Sum over mismatched positions of ``weight(pos) * VDJAM_penalty``; lower =
    more similar. For gapped alignments use :func:`aligned_score`."""
    w = position_weights(len(qseq), v, j, chain, ret)
    total = 0.0
    for i, (a, b) in enumerate(zip(qseq, rseq)):
        if a != b:
            total += w[i] * pen.get((a, b), 0.0)
    return total


def aligned_score(aligned_query: str, aligned_ref: str, ops: str, v: str | None, j: str | None,
                  chain: str, ret: dict, pen: dict, gap: float = 1.0) -> float:
    """Region-weighted score from a seqtree alignment (gapped query/ref strings + per-column ops
    M/S/I/D). Substitutions are weighted by the query position's NDN weight and the VDJAM penalty;
    indels carry a flat ``gap`` penalty. Lower = more similar."""
    w = position_weights(len(aligned_query.replace("-", "")), v, j, chain, ret)
    qpos, total = 0, 0.0
    for q, r, op in zip(aligned_query, aligned_ref, ops):
        if op == "M":
            qpos += 1
        elif op == "S":
            total += (w[qpos] if qpos < len(w) else 1.0) * pen.get((q, r), 0.0)
            qpos += 1
        elif op == "I":          # insertion in query: consumes a query residue
            total += gap; qpos += 1
        elif op == "D":          # deletion from query: consumes a ref residue only
            total += gap
    return total


def annotate_ndn_boundaries(frame, *, species):
    """ARDA half-open boundaries on unchanged junction/V keys, with explicit fallback.

    Supplied J calls must agree for a key. Missing/ambiguous calls and repaired or
    unusable boundaries retain the row with uniform full substitution weight.
    One existing ARDA batch annotates unique supported keys; no sequence is repaired.
    """
    import polars as pl
    try:
        from arda.cdr3fix import markup_batch
    except ImportError as exc:
        raise RuntimeError('NDN annotation requires installed arda.cdr3fix.markup_batch') from exc
    keys=['cdr3','_allele']
    if 'j' not in frame.columns:
        frame=frame.with_columns(pl.lit(None,dtype=pl.String).alias('j'))
    calls=frame.with_columns(pl.col('j').str.strip_chars().str.to_uppercase().alias('_boundary_j'))
    calls=calls.with_columns(pl.when(pl.col('_boundary_j').str.contains(r'[,;+|*]') | (pl.col('_boundary_j')==''))
        .then(pl.col('_boundary_j')).otherwise(pl.col('_boundary_j')+'*01').alias('_boundary_j'))
    catalog=calls.group_by(keys,maintain_order=True).agg(pl.col('_boundary_j').unique().alias('_j_calls'))
    catalog=catalog.with_columns(
        pl.when(pl.col('_j_calls').list.len()==1).then(pl.col('_j_calls').list.first()).alias('_j'),
        pl.when(pl.col('_j_calls').list.len()!=1).then(pl.lit('conflicting_j_uniform'))
        .when(pl.col('_j_calls').list.first().is_null() | (pl.col('_j_calls').list.first()==''))
        .then(pl.lit('missing_call_uniform')).otherwise(pl.lit('pending')).alias('boundary_status'))
    catalog=catalog.with_columns(
        pl.when(pl.col('boundary_status')=='pending').then(
            pl.when(pl.col('_j').str.contains(r'[,;+|]') | pl.col('_allele').str.contains(r'[,;+|]'))
            .then(pl.lit('ambiguous_call_uniform')).otherwise(pl.lit('pending')))
        .otherwise(pl.col('boundary_status')).alias('boundary_status'))
    supported=catalog.filter(pl.col('boundary_status')=='pending')
    if supported.height:
        marks=markup_batch(supported,cdr3='cdr3',v='_allele',j='_j',organism=species,max_replace=0)
        if marks.height!=supported.height:
            raise RuntimeError('ARDA batch changed boundary row count')
        supported=pl.concat([supported,marks.select('cdr3_repaired','v_end','j_start',pl.col('v_call').alias('_markup_v'),pl.col('j_call').alias('_markup_j'))],how='horizontal')
        supported=supported.with_columns(
            pl.when(pl.col('cdr3')!=pl.col('cdr3_repaired')).then(pl.lit('annotation_changed_uniform'))
            .when((pl.col('_markup_v')!=pl.col('_allele')) |
                  (pl.col('_markup_j')!=pl.when(pl.col('_j').str.contains(r'\*')).then(pl.col('_j')).otherwise(pl.col('_j')+'*01')))
            .then(pl.lit('gene_changed_uniform'))
            .when(pl.col('v_end').is_null() | pl.col('j_start').is_null() |
                  (pl.col('v_end')<0) | (pl.col('j_start')<pl.col('v_end')) |
                  (pl.col('j_start')>pl.col('cdr3').str.len_chars()))
            .then(pl.lit('unavailable_uniform')).otherwise(pl.lit('annotated')).alias('boundary_status'))
        catalog=catalog.join(supported.select(*keys,'v_end','j_start',pl.col('boundary_status').alias('_status')),
            on=keys,how='left',validate='1:1',maintain_order='left').with_columns(
                pl.coalesce('_status','boundary_status').alias('boundary_status'))
    else:
        catalog=catalog.with_columns(pl.lit(None,dtype=pl.Int64).alias('v_end'),
                                     pl.lit(None,dtype=pl.Int64).alias('j_start'))
    result=catalog.select(*keys,'v_end','j_start','boundary_status').with_columns(
        *(pl.when(pl.col('boundary_status')=='annotated').then(pl.col(c)).otherwise(None).alias(c)
          for c in ('v_end','j_start')))
    return frame.join(result,on=keys,how='left',validate='m:1',maintain_order='left')


def load_position_profile(path) -> dict[tuple[str, str], list[float]]:
    """End-anchored per-position substitution-cost multipliers, keyed by ``(locus, side)``.

    TSV with header ``locus side offset multiplier``. ``side`` is ``cys`` for offsets counted
    from the conserved Cys104 anchor and ``fw`` for offsets counted back from Phe/Trp118; both
    sides are required for a declared locus, and each must run contiguously from offset 0. The
    last declared offset is the **pooled core**: deeper positions reuse it, exactly as
    :func:`load_significance` pools its tail.

    Anchoring at both ends rather than tabulating ``(length, position)`` is what makes the file
    estimable. Valid human TRB carries 105,677 source records over 29 junction lengths, of which
    12 lengths hold fewer than 30 records each and six hold exactly one; a per-length table asks
    for numbers no cohort can support at the tails, and covers nothing it did not enumerate.
    Pooled anchor offsets cover every length, including unseen ones.

    Multiplier ``1`` leaves a position's cost unchanged. The multiplier scales substitution costs
    only: not gaps, and not ``geometry.distance_units``, so the search radius, the cutoff ladder
    and the gap cost stay derived from the matrix maximum. A nonuniform profile
    changes nominal scaling at the same radius. Mean-one normalisation preserves average nominal
    cost scaling, not neighbour identities; only an all-ones profile guarantees equivalence.
    """
    rows: dict[tuple[str, str], dict[int, float]] = {}
    with open(path) as fh:
        header = next(fh, '').rstrip('\n').split('\t')
        if header != ['locus', 'side', 'offset', 'multiplier']:
            raise ValueError('position profile needs a locus/side/offset/multiplier header')
        for line in fh:
            if not line.strip():
                continue
            locus, side, offset, multiplier = line.rstrip('\n').split('\t')
            offset, multiplier = int(offset), float(multiplier)
            if locus not in ('TRA', 'TRB'):
                raise ValueError('position profile locus must be TRA or TRB')
            if side not in ('cys', 'fw'):
                raise ValueError('position profile side must be cys or fw')
            if offset < 0:
                raise ValueError('position profile offsets must be nonnegative')
            if not multiplier == multiplier or multiplier in (float('inf'), float('-inf')) or multiplier < 0:
                raise ValueError('position profile multipliers must be finite and nonnegative')
            frame = rows.setdefault((locus, side), {})
            if offset in frame:
                raise ValueError(f'duplicate position profile row for {locus} {side} offset {offset}')
            frame[offset] = multiplier
    if not rows:
        raise ValueError('position profile is empty')
    profile = {}
    for (locus, side), frame in sorted(rows.items()):
        if set(frame) != set(range(len(frame))):
            raise ValueError(f'position profile for {locus} {side} must run contiguously from offset 0')
        profile[(locus, side)] = [frame[i] for i in range(len(frame))]
    for locus in {locus for locus, _ in profile}:
        if (locus, 'cys') not in profile or (locus, 'fw') not in profile:
            raise ValueError(f'position profile for {locus} needs both the cys and fw sides')
    return profile


def profile_multipliers(profile, locus, length) -> list[float]:
    """Per-position multipliers for one junction length, from the two anchor-counted sides.

    Position ``p`` is counted ``p`` from the Cys anchor and ``length-1-p`` from the Phe/Trp
    anchor, each offset capped at that side's pooled core, and the two sides combine by
    **minimum** -- the convention of :func:`significance_weights`, whose
    ``omega = 1 - max(p_same_V, p_same_J)`` is the same statement about costs rather than
    proximities: either anchor's germline constraint is enough to hold a column down, and
    neither needs the other's agreement to do it.

    The two counts therefore converge once ``length-1`` exceeds the two declared depths: every
    interior position carries ``min`` of the two pooled cores, so no length is special and none
    has to be enumerated. Where exactly one side still has reach -- the ramps near each anchor --
    the other side contributes its core, so the near anchor governs whenever it is the lower of
    the two.
    """
    cys, fw = profile[(locus, 'cys')], profile[(locus, 'fw')]
    return [min(cys[min(p, len(cys)-1)], fw[min(length-1-p, len(fw)-1)]) for p in range(length)]


def profile_weights(profile, locus, lengths, ctrim, scale=100) -> dict[int, list[int]]:
    """Native ``position_weights_by_length`` table for one locus, from a loaded profile.

    The flanks the geometry trims (first 3, last ``ctrim``) carry weight 0 whatever the profile
    says there, exactly as the uniform table does, so an all-ones profile reproduces the
    unmodified weights bit-for-bit. Interior weights are ``round(scale*multiplier)``; unlike the
    significance route they are not floored to 1, so a 0 multiplier genuinely ignores a column.
    Every length is covered, so no cohort tail can leave the table short.
    """
    if (locus, 'cys') not in profile:
        raise ValueError(f'position profile does not declare {locus}')
    weights = {}
    for length in lengths:
        row = profile_multipliers(profile, locus, length)
        weights[length] = [0]*3 + [round(scale*m) for m in row[3:length-ctrim]] + [0]*ctrim
    return weights


def position_profile_summary(profile) -> dict:
    """Per-locus anchor depths and multiplier range, for provenance in a run manifest."""
    summary = {}
    for locus in sorted({locus for locus, _ in profile}):
        sides = {side: profile[(locus, side)] for side in ('cys', 'fw')}
        values = [m for row in sides.values() for m in row]
        summary[locus] = dict(cys_offsets=len(sides['cys']), fw_offsets=len(sides['fw']),
                              core=dict(cys=sides['cys'][-1], fw=sides['fw'][-1]),
                              min=min(values), max=max(values), mean=sum(values)/len(values))
    return summary


#: Loci whose recombination the bundled model describes, by ``(organism, locus)``. Read
#: once per process from the owning model rather than listed here: the model is what knows
#: whether a locus recombines through a D segment, and it says so in ``chain_type``.
_CHAIN_TYPE: dict[tuple[str, str], str] = {}


def chain_type(chain: str, species: str = "human") -> str:
    """``"VDJ"`` or ``"VJ"`` for this locus, read off the bundled recombination model.

    This is a property of the receptor's recombination and of nothing else -- not of a
    cohort, an assay or a benchmark outcome. It is the fact the junction weighting has to
    be decided on, so it is read from the model that owns it.
    """
    key = (species, chain)
    if key not in _CHAIN_TYPE:
        from vdjtools.model import load_bundled

        # ``organism`` is the documented argument; a ``mouse_TRA``-style key passed as
        # ``locus`` resolves only on a case-insensitive filesystem.
        model = load_bundled(chain, organism=species)
        if model.chain_type not in ("VDJ", "VJ"):
            raise ValueError(
                f"unexpected chain type {model.chain_type!r} for {species} {chain}")
        _CHAIN_TYPE[key] = model.chain_type
    return _CHAIN_TYPE[key]


def has_d_segment(chain: str, species: str = "human") -> bool:
    """Whether this locus recombines through a D segment."""
    return chain_type(chain, species) == "VDJ"


def shapes_the_junction(chain: str, species: str = "human") -> bool:
    r"""Whether position weighting has structure to exploit on this locus.

    A **VJ** junction carries one contiguous non-templated insert between a single V trim
    and a single J trim, so the V- and J-anchored retention profile is very nearly the whole
    description of it: reweighting by that profile mostly rescales a junction whose
    variability is already one block, and the mean-one renormalisation then moves weight
    between positions that do not differ in kind.

    A **VDJ** junction carries *two* independent inserts, VD and DJ, flanking a templated D
    segment. Position-to-position variability is genuinely structured there -- templated in
    the middle, non-templated on either side of it -- so :func:`ndn_weights` has real shape
    to find and the weighting is worth paying for.

    The rule is therefore :func:`has_d_segment`, decided from the recombination model before
    any comparison, never from which lane happened to win one.
    """
    return has_d_segment(chain, species)
