"""The receptor preparation the scorers share.

This module ranked declared targets by two empirical tails until 1.4.0 retired the
`equal-tail` command. `equal_tail_scores`, its sparse reduction and the `_nearest` block
traversal that served only it went with the verb, and are in git at 6a69e91d. What stays
is what live code reaches for: `_prepare`, which resolves V alleles and records every
imputation, and `_eligible`, the five-residue minimum on resolved inputs. `cli/score.py`
uses both on every query and reference population it builds.
"""
import polars as pl

from ..match.geometry import impute_reference_v_alleles, resolve_v_alleles


def _prepare(frame, chains, model):
    for c in chains:
        locus = 'TRA' if c == 'a' else 'TRB'
        raw = frame['v' + c]
        allele, imputed = impute_reference_v_alleles(raw, model, locus=locus)
        # A fallback template supplies geometry without merging distinct unknown V calls.
        raw_key = pl.struct(pl.col('v' + c).alias('v')).struct.json_encode()
        frame = frame.with_columns(
            resolve_v_alleles(raw, model, locus=locus).alias('native' + c),
            allele.alias('allele' + c), imputed.alias('imputed' + c),
        ).with_columns(pl.when('imputed' + c).then(raw_key).otherwise('allele' + c).alias('key' + c))
    return frame


def _eligible(chains, allele, minimum):
    return pl.all_horizontal([
        pl.col(allele + c).is_not_null()
        & pl.col('cdr3' + c).str.contains(f'^[ACDEFGHIKLMNPQRSTVWY]{{{minimum},}}$').fill_null(False)
        for c in chains
    ])
