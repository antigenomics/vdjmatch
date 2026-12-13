"""Select assay targets and their compatible reference records."""

def assayed_targets(queries, raw, reference, species):
    """Yield declared target, aligned query rows and compatible reference union.

    Query IDs are validated before joining; search-key deduplication never defines
    benchmark membership. Species aliases follow the existing control contract.
    """
    import polars as pl
    from ..aggregate.candidates import PMHC
    from ..db.schema import compatible_mhc_labels, mhc_compatible, normalize_mhc_class, normalize_mhc_label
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
    # Apply the same conventions as db.schema.normalize to the declared side.
    # User-defined labels remain case-sensitive.
    if "label" not in reference.columns and metadata.schema["epitope"] == pl.String:
        metadata = metadata.with_columns(pl.col("epitope").str.to_uppercase())
    if metadata.schema["mhc_class"] == pl.String:
        metadata = metadata.with_columns(normalize_mhc_class(pl.col("mhc_class")))
    joined = queries.join(metadata.select(required), on='query_id', how='inner',
                          validate='1:1', maintain_order='left')
    reference_schema = reference.schema
    partitionable = all(reference_schema.get(column) == pl.String for column in ('epitope', 'mhc_class'))
    reference_parts = None
    pool_labels = {}
    empty_reference = reference.head(0)
    for key, part in joined.group_by(PMHC, maintain_order=True):
        task = dict(zip(PMHC, key))
        if any(not isinstance(value, str) or not value.strip() for value in key):
            selected = empty_reference
        else:
            if partitionable:
                if reference_parts is None:
                    reference_parts = reference.partition_by('epitope', 'mhc_class', as_dict=True, maintain_order=True)
                pool_key = (task['epitope'], task['mhc_class'])
                pool = reference_parts.get(pool_key, empty_reference)
                if pool_key not in pool_labels:
                    pool_labels[pool_key] = tuple(
                        normalize_mhc_label(pool[column]).to_list() for column in ('mhc_a', 'mhc_b'))
                labels_a, labels_b = pool_labels[pool_key]
                mask = [a and b for a, b in zip(compatible_mhc_labels(labels_a, task['mhc_a']),
                                                compatible_mhc_labels(labels_b, task['mhc_b']))]
                selected = pool.filter(pl.Series(mask, dtype=pl.Boolean)) if mask else pool
            else:
                compatible = mhc_compatible('mhc_a', task['mhc_a']) & mhc_compatible('mhc_b', task['mhc_b'])
                selected = reference.filter(
                    (pl.col('epitope') == task['epitope']) &
                    (pl.col('mhc_class') == task['mhc_class']) & compatible)
        yield task, part, selected
