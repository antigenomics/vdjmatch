"""Prepare linked chain inputs and preserve their source identities."""

def _paired_input(path, raw, model, organism, *, resolved_v_nearest=False):
    """Preserve raw pair/chain identities, including rows dropped during ingestion."""
    import polars as pl
    from .. import io
    from ..match.geometry import impute_reference_v_alleles
    from ..aggregate.candidates import PMHC
    if 'clone_id' not in raw.columns:
        raise ValueError('paired AIRR input requires clone_id linkage')
    locus=pl.col('locus').str.to_uppercase() if 'locus' in raw.columns else pl.col('v_call').str.slice(0,3).str.to_uppercase()
    raw=raw.with_columns(pl.col('clone_id').cast(pl.String).alias('pair_id'),locus.alias('_locus'))
    if raw.filter(pl.col('pair_id').is_null() | (pl.col('pair_id')=='')).height:
        raise ValueError('every paired row requires nonempty clone_id linkage')
    if raw.filter(~pl.col('_locus').is_in(['TRA','TRB']).fill_null(False)).height:
        raise ValueError('paired rows require explicit TRA/TRB roles when V calls do not establish locus')
    if raw.group_by('pair_id','_locus').len().filter(pl.col('len')>1).height:
        raise ValueError('ambiguous paired input: multiple rows for one clone/locus')
    metadata=[c for c in ['species',*PMHC] if c in raw.columns]
    if 'species' in metadata:
        raw=raw.with_columns(pl.col('species').str.strip_chars().str.to_lowercase().replace(
            {'human':'human','homosapiens':'human','homo sapiens':'human',
             'mouse':'mouse','musmusculus':'mouse','mus musculus':'mouse'}).alias('_species'))
    shared=['_species' if c=='species' else c for c in metadata]
    if shared and raw.group_by('pair_id').agg(*(pl.col(c).n_unique().alias(c) for c in shared)).filter(
            pl.any_horizontal(*(pl.col(c)>1 for c in shared))).height:
        raise ValueError('paired query has conflicting species or peptide/MHC annotations')
    v_column=io.columns._resolve(raw).get('v')
    pairs=raw.group_by('pair_id',maintain_order=True).agg(
        pl.col('clone_id').first(),*(pl.col(c).first() for c in metadata),
        *[pl.col(c).filter(pl.col('_locus')==locus).first().alias(c+suffix)
          for locus,suffix in [('TRA','a'),('TRB','b')]
          for c in ['query_id',*(['sequence_id'] if 'sequence_id' in raw.columns else [])]],
        *[(pl.col(v_column).filter(pl.col('_locus')==locus).first() if v_column else
           pl.lit(None,dtype=pl.String)).alias('v_call_'+name)
          for locus,name in [('TRA','alpha'),('TRB','beta')]])
    pairs=pairs.with_row_index('query_id')
    cells,ingestion=io.read_cell(path,link='clone_id',source='airr',valid_aa=False,return_report=True)
    # Chain IDs and V calls come from raw rows, including missing/invalid sequences.
    cells=cells.drop([c for c in cells.columns if c.startswith('query_id') or c.startswith('sequence_id')])
    pairs=pairs.join(cells,on='pair_id',how='left',validate='1:1',maintain_order='left')
    sequence_pattern = r'^[ACDEFGHIKLMNPQRSTVWY]{5,}$' if resolved_v_nearest else r'^[ACDEFGHIKLMNPQRSTVWY]{8,}$'
    for suffix,locus,name in [('a','TRA','alpha'),('b','TRB','beta')]:
        allele='_allele'+suffix
        if resolved_v_nearest:
            from ..match.v_loop_model import resolve_with_fallback
            alleles, imputed, proposals = resolve_with_fallback(pairs['v_call_'+name], model, locus=locus,
                                                        junctions=pairs["cdr3"+suffix], species=organism)
            pairs = pairs.with_columns(proposals.alias("v_proposals_" + suffix),
                                       imputed.alias("v_fallback_" + suffix), alleles.alias("native" + suffix))
        else:
            alleles, imputed = impute_reference_v_alleles(pairs['v_call_'+name], model, locus=locus,
                                                          junctions=pairs["cdr3"+suffix], species=organism)
        pairs=pairs.with_columns(alleles.alias(allele), imputed.alias('v_geometry_imputed_'+name)).with_columns(
            pl.when(pl.col('v_geometry_imputed_'+name)).then(pl.struct(pl.col('v_call_'+name).alias('v')).struct.json_encode())
                .otherwise(pl.col(allele)).alias('_v_key'+suffix))
        allowed=[v for v,m in model.items() if m['locus']==locus]
        pairs=pairs.with_columns(
            pl.col('cdr3'+suffix).str.contains(sequence_pattern).fill_null(False).alias('_sequence_valid'+suffix),
            pl.col(allele).is_in(allowed).fill_null(False).alias('_gene_valid'+suffix))
        pairs=pairs.with_columns((pl.col('_sequence_valid'+suffix)&pl.col('_gene_valid'+suffix)).alias('_valid'+suffix))
    species_ok=(pl.col('species').str.strip_chars().str.to_lowercase().is_in(
        ['human','homosapiens','homo sapiens'] if organism=='human' else ['mouse','musmusculus','mus musculus'])
        if 'species' in pairs.columns else pl.lit(True))
    pairs=pairs.with_columns(
        (pl.col('_valida') & pl.col('_validb') & species_ok.fill_null(False)).alias('available'),
        pl.when(~species_ok.fill_null(False)).then(pl.lit('unselected_species'))
        .when(pl.col('query_ida').is_null()).then(pl.lit('missing_alpha'))
        .when(pl.col('query_idb').is_null()).then(pl.lit('missing_beta'))
        .when(~pl.col('_sequence_valida')).then(pl.lit('invalid_alpha_query'))
        .when(~pl.col('_sequence_validb')).then(pl.lit('invalid_beta_query'))
        .when(~pl.col('_gene_valida')).then(pl.lit('unknown_alpha_gene'))
        .when(~pl.col('_gene_validb')).then(pl.lit('unknown_beta_gene'))
        .otherwise(pl.lit('searched')).alias('status'))
    return pairs,ingestion
