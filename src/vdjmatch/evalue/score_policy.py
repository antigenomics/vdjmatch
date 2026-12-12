"""Apply a frozen reference-only class policy to continuous component scores.

This experimental reducer does not fit a policy, score receptors, calibrate
calls or alter the annotation default. Its inputs are final component tables
and a separately frozen reference-model policy.
"""

from ..reference import VDJDB_SPECIES

KEY = ['species', 'locus', 'epitope']
ROUTES = {'V_dominant': 'rule_v_score',
          'junction_projection_dominant': 'rule_rank_score',
          'general_fallback': 'original'}
FAST_ROUTES = {'v_only': 'rule_v_score',
               'motif_only': 'rule_exact3_score / rule_v_score',
               'v_and_motif': 'rule_exact3_score',
               'no_supported_axis': 'original'}
OUTPUT = ['reference_class', 'selected_score_column', 'policy_score', 'policy_status']


def apply_reference_policy(scores, policy, *, original_column='original_score'):
    """Select existing components without using labels or dropping query rows."""
    import polars as pl
    required = {*KEY, original_column}
    if not required <= set(scores.columns) or not {*KEY, 'reference_class'} <= set(policy.columns):
        raise ValueError('component scores and policy require species/locus/epitope and declared score/class columns')
    if set(OUTPUT) & set(scores.columns) or any(c.startswith('_policy_') for c in scores.columns):
        raise ValueError('score input contains reserved policy output columns')
    if policy.select(KEY).is_duplicated().any() or policy.select(pl.any_horizontal(pl.col(KEY).is_null()).any()).item():
        raise ValueError('policy identities must be unique and non-null')
    classes = set(policy['reference_class'])
    if policy['reference_class'].null_count() or not classes <= set(ROUTES) | set(FAST_ROUTES):
        raise ValueError('unknown or missing reference policy class')
    fast = bool(classes & set(FAST_ROUTES))
    if not fast:
        required.update(('rule_v_score', 'rule_rank_score'))
    else:
        if classes & {'v_only', 'motif_only', 'V_dominant'}:
            required.add('rule_v_score')
        if classes & {'motif_only', 'v_and_motif'}:
            required.add('rule_exact3_score')
        if 'junction_projection_dominant' in classes:
            required.add('rule_rank_score')
    if not required <= set(scores.columns):
        raise ValueError('component scores require declared policy score columns')
    join_keys = ['_policy_'+k for k in KEY]
    aliases = VDJDB_SPECIES
    def keys(frame):
        return frame.with_columns(*[(pl.col(k).replace(aliases) if k=='species' else pl.col(k))
            .alias(j) for k,j in zip(KEY,join_keys)])
    selected = keys(policy.select(*KEY,'reference_class')).select(*join_keys,'reference_class')
    # Alias-normalised identities must remain injective as well.
    if selected.select(join_keys).is_duplicated().any():
        raise ValueError('policy species aliases collide')
    out = keys(scores).join(selected,on=join_keys,how='left',validate='m:1',maintain_order='left')
    if fast:
        desired = pl.col('reference_class').replace_strict(ROUTES | FAST_ROUTES,default='original')
        original = pl.col(original_column).cast(pl.Float64)
        def component(name):
            return pl.col(name).cast(pl.Float64) if name in scores.columns else pl.lit(None,dtype=pl.Float64)
        v, motif, rank = (component(c) for c in ('rule_v_score','rule_exact3_score','rule_rank_score'))
        conditional = pl.when(v.is_finite() & (v>0)).then(motif/v)
        new = pl.col('reference_class').is_in(list(FAST_ROUTES)).fill_null(False)
        paired = new & pl.col('locus').str.to_uppercase().is_in(['PAIRED','TRA+TRB'])
        desired = pl.when(paired).then(pl.lit('original')).otherwise(desired)
        chosen = (pl.when(desired=='rule_v_score').then(v)
            .when(desired=='rule_rank_score').then(rank)
            .when(desired=='rule_exact3_score').then(motif)
            .when(desired=='rule_exact3_score / rule_v_score').then(conditional).otherwise(original))
        usable = chosen.is_finite().fill_null(False)
        fallback = new & ~usable & original.is_finite().fill_null(False)
        out = out.with_columns(
            pl.when(fallback).then(original).when(usable).then(chosen).alias('policy_score'),
            pl.when(fallback | (desired=='original')).then(pl.lit(original_column))
                .otherwise(desired).alias('selected_score_column'),
            pl.when(~usable & ~original.is_finite().fill_null(False)).then(pl.lit('no_finite_score'))
                .when(pl.col('reference_class').is_null()).then(pl.lit('no_reference_profile'))
                .when(paired).then(pl.lit('paired_default'))
                .when(desired=='original').then(pl.lit('reference_fallback'))
                .when(fallback).then(pl.lit('component_unavailable_default_fallback'))
                .when(~usable).then(pl.lit('component_unavailable_no_score'))
                .otherwise(pl.lit('selected_component')).alias('policy_status'),
            pl.col('reference_class').fill_null('general_fallback'))
        return out.drop(join_keys)
    desired = pl.col('reference_class').replace_strict(ROUTES,default='original')
    v = pl.col('rule_v_score').cast(pl.Float64)
    r = pl.col('rule_rank_score').cast(pl.Float64)
    original = pl.col(original_column).cast(pl.Float64)
    chosen = pl.when(desired=='rule_v_score').then(v).when(desired=='rule_rank_score').then(r).otherwise(original)
    usable = chosen.is_finite().fill_null(False)
    out = out.with_columns(
        pl.when(usable).then(chosen).alias('policy_score'),
        pl.when(desired!='original').then(desired).otherwise(pl.lit(original_column)).alias('selected_score_column'),
        pl.when(~usable & ~original.is_finite().fill_null(False)).then(pl.lit('no_finite_score'))
          .when(pl.col('reference_class').is_null()).then(pl.lit('no_reference_profile'))
          .when(desired=='original').then(pl.lit('reference_fallback'))
          .when(~usable).then(pl.lit('component_unavailable_no_score')).otherwise(pl.lit('selected_component')).alias('policy_status'),
        pl.col('reference_class').fill_null('general_fallback'))
    return out.drop(join_keys)
