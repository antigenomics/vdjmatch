"""Resolve V alleles and check receptor eligibility for fixed-catalogue scoring."""

import polars as pl

from ..match.v_loop_model import resolve_with_fallback


def _prepare(frame, chains, model, *, species="human"):
    for c in chains:
        locus = 'TRA' if c == 'a' else 'TRB'
        raw = frame['v' + c]
        alleles, fallback, proposals = resolve_with_fallback(raw, model, locus=locus,
                                                    junctions=frame["cdr3" + c], species=species)
        frame = frame.with_columns(alleles.alias("native" + c), fallback.alias("v_fallback_" + c),
                                   proposals.alias("v_proposals_" + c))
    return frame


def _eligible(chains, allele, minimum):
    return pl.all_horizontal([
        pl.col(allele + c).is_not_null()
        & pl.col('cdr3' + c).str.contains(f'^[ACDEFGHIKLMNPQRSTVWY]{{{minimum},}}$').fill_null(False)
        for c in chains
    ])
