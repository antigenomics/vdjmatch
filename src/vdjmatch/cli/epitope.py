"""CLI inputs and exports for pooled epitope diagnostics."""
from ..aggregate.epitope import pool_epitopes


def load_reference(a, species, *, locus=None, keep_tail_chains=False):
    """Use the existing loader; pool before selecting a chain so labels agree."""
    from .. import db
    locus = locus if locus is not None else getattr(a, 'locus', None)
    if not getattr(a, 'epitope_profiles', False):
        return db.load(a.vdjdb, species=species, gene=locus, epitope=a.epitope), dict(epitope_profiles=False)
    if getattr(a, 'targets_from_sample', None):
        raise ValueError('epitope profiles cannot use compatible-MHC target unions')
    raw = db.load(a.vdjdb, species=species, epitope=a.epitope)
    pooled, info = pool_epitopes(raw, reference_population=a.reference_population,
        min_records=a.min_records, keep_tail_chains=keep_tail_chains)
    if locus is not None:
        import polars as pl
        pooled = pooled.filter(pl.col('gene') == locus)
    return pooled, info


def add_options(parser, *, default=False):
    parser.add_argument('--epitope-profiles', action='store_true', default=default,
        help='pool MHC contexts per epitope; use a shared modal MHC-A/B label')
    parser.add_argument('--min-records', type=int, default=30,
        help='minimum valid source records per species/chain/epitope for profiles (default: 30)')


def write_tables(prefix, info):
    """Flat cohort/label deliverables, including the tail reserved for later studies."""
    if not info.get('epitope_profiles'):
        return []
    import polars as pl
    from pathlib import Path
    paths = []
    for key, suffix in [('epitope_labels', 'epitopes'), ('epitope_inventory', 'eligibility')]:
        path = Path(str(prefix)+'.'+suffix+'.tsv')
        path.parent.mkdir(parents=True, exist_ok=True)
        pl.DataFrame(info[key]).write_csv(path, separator='\t')
        paths.append(path)
    return paths
