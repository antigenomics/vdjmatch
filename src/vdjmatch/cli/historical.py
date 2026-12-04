"""What survives the retired ``historical-density`` verb.

`dae734e4` retired that command surface -- it only reproduced an arm the deployed
score does not use -- and said the modules stay where live code imports them. Two
functions here are such code: `assayed_targets`, which the score, the equal-tail
reduction and the fixed-scope runner all reach for, and `_take_prepared`. The verb,
its parser and its 445-line body are in git at 6a69e91d and nowhere else, which is
where a retired arm belongs.
"""
def _take_prepared(prepared, queries, reference, counts):
    if counts is None or not queries.height or not reference.height:
        return None
    if not prepared:
        raise ValueError('missing prepared density neighbour population')
    return prepared.popleft()


def assayed_targets(queries, raw, reference, species):
    """Yield declared target, aligned query rows and compatible reference union.

    Query IDs are validated before joining; search-key deduplication never defines
    benchmark membership. Species aliases follow the existing control contract.
    """
    import polars as pl
    from ..aggregate.candidates import PMHC
    from ..db.schema import mhc_compatible
    from ..evalue.control import _organism
    required = ['query_id', 'species', *PMHC]
    missing = sorted(set(required) - set(raw.columns))
    if missing:
        raise ValueError('sample-declared targets require columns: '+', '.join(missing))
    if raw['query_id'].null_count() or raw['query_id'].n_unique() != raw.height:
        raise ValueError('query_id must be unique and non-null')
    organism = _organism(species)
    aliases = ['human', 'homosapiens', 'homo sapiens'] if organism == 'human' else ['mouse', 'musmusculus', 'mus musculus']
    metadata = raw.filter(pl.col('species').str.strip_chars().str.to_lowercase().is_in(aliases))
    joined = queries.join(metadata.select(required), on='query_id', how='inner',
                          validate='1:1', maintain_order='left')
    reference_schema = reference.schema
    partitionable = all(reference_schema.get(column) == pl.String for column in ('epitope', 'mhc_class'))
    reference_parts = None
    empty_reference = reference.head(0)
    for key, part in joined.group_by(PMHC, maintain_order=True):
        task = dict(zip(PMHC, key))
        if any(not isinstance(value, str) or not value.strip() for value in key):
            selected = empty_reference
        else:
            compatible = mhc_compatible('mhc_a', task['mhc_a']) & mhc_compatible('mhc_b', task['mhc_b'])
            if partitionable:
                if reference_parts is None:
                    reference_parts = reference.partition_by('epitope', 'mhc_class', as_dict=True, maintain_order=True)
                pool = reference_parts.get((task['epitope'], task['mhc_class']), empty_reference)
                selected = pool.filter(compatible)
            else:
                selected = reference.filter(
                    (pl.col('epitope') == task['epitope']) &
                    (pl.col('mhc_class') == task['mhc_class']) & compatible)
        yield task, part, selected
