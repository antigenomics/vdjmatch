"""What survives the retired ``equal-tail`` verb.

1.4.0 retired that command surface along with twelve others, and said the modules stay
where live code imports them. `_queries` is such code: `cli/score.py` reads a query
table through it. The parser and the verb body are in git at 6a69e91d.

The LLL-LLW-ELA mini-assignment, which this command used to run, had already moved to
`score --reference-format labels` -- the three-pMHC assay read as a fixed mini-database
and queried through the ordinary target scorer.
"""
def _queries(path, locus, species, *, declared=True):
    import polars as pl
    from ..aggregate.candidates import PMHC
    from ..db.schema import normalize_mhc_class
    from ..evalue.control import _organism
    from ..io.airr import normalize_annotation_input
    raw, report = normalize_annotation_input(path)
    pfields = PMHC if declared else []
    missing = [c for c in pfields if c not in raw]
    if missing:
        raise ValueError('declared candidate pMHC requires columns: ' + ', '.join(missing))
    if 'species' not in raw:
        raw = raw.with_columns(pl.lit(species).alias('species'))
    species_map = {v:_organism(v) for v in raw['species'].drop_nulls().unique()}
    raw = raw.with_columns(pl.col('species').replace_strict(species_map,default=None).alias('species'),
                           pl.col('locus').str.strip_chars().str.to_uppercase().replace({'ALPHA':'TRA','BETA':'TRB'}),
                           pl.col('junction_aa').str.strip_chars().str.to_uppercase())
    if declared:
        raw = raw.with_columns(pl.col(*PMHC).str.strip_chars()).with_columns(
            normalize_mhc_class(pl.col('mhc_class')))
    if locus == 'paired':
        if 'pair_id' not in raw:
            raise ValueError('linked queries require pair_id, cell_id or clone_id')
        if raw.filter(pl.col('pair_id').is_null() | (pl.col('pair_id').str.strip_chars()=='')).height:
            raise ValueError('missing paired query identity')
        if raw.group_by('pair_id').agg(pl.col('species', *pfields).n_unique()).filter(
            pl.any_horizontal(pl.col('species', *pfields)>1)).height:
            raise ValueError('paired query has conflicting species or candidate pMHC')
    raw = raw.filter(pl.col('species') == species)
    if locus in ('TRA','TRB'):
        raw = raw.filter(pl.col('locus') == locus)
    if declared and raw.filter(pl.any_horizontal([pl.col(c).str.strip_chars().eq('').fill_null(True) for c in PMHC])).height:
        raise ValueError('each query requires nonempty epitope, mhc_a, mhc_b and mhc_class')
    if locus != 'paired':
        c = 'a' if locus == 'TRA' else 'b'
        return raw.select('query_id',*[k for k in ('sequence_id','pair_id','source_query_id') if k in raw],
                          'species',*pfields,pl.col('junction_aa').alias('cdr3'+c),pl.col('v_call').alias('v'+c)), report
    if raw.filter(~pl.col('locus').is_in(['TRA','TRB']).fill_null(False)).height:
        raise ValueError('paired input requires unambiguous TRA/TRB chain roles')
    if raw.group_by('pair_id','locus').len().filter(pl.col('len')>1).height:
        raise ValueError('multiple chains per pair and locus')
    q = raw.group_by('pair_id', maintain_order=True).agg(
        pl.col('species',*pfields).first(),
        *[pl.col(column).filter(pl.col('locus')==axis).first().alias(name+c)
          for axis,c in [('TRA','a'),('TRB','b')]
          for column,name in [('junction_aa','cdr3'),('v_call','v'),('query_id','chain_query_id')]],
    )
    return q.with_columns(pl.col('pair_id').alias('query_id')), report
