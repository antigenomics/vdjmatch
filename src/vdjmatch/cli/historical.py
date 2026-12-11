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


def _normalised_restrictions(frame, column):
    """The pool's MHC labels under the comparison convention, nulls retained.

    ``None`` is not a label and never matches, which is what the expression form's
    ``fill_null(False)`` says; keeping it distinct from the empty string preserves that.
    """
    import polars as pl

    return (frame[column].str.strip_chars().str.to_uppercase()
            .str.replace(r"^HLA-", "").to_list())


def _compatible_labels(labels, value):
    """Which labels intersect ``value`` at the declared field resolution.

    The row-wise form of :func:`vdjmatch.db.schema.mhc_compatible`: a family restriction
    and a descendant allele are compatible, distinct sibling alleles are not.
    """
    if not isinstance(value, str) or not value.strip():
        raise ValueError("MHC compatibility requires a nonempty restriction")
    selected = value.strip().upper().removeprefix("HLA-")
    allowed = {selected, *(selected[:i] for i, character in enumerate(selected) if character == ":")}
    prefix = selected + ":"
    return [label is not None and (label in allowed or label.startswith(prefix)) for label in labels]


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
                # The comparison convention -- strip, upper-case, drop an optional
                # ``HLA-`` prefix -- is a property of the reference column, not of the
                # target being asked about, so it is derived once per pool instead of
                # once per target. A human TRB catalogue declares a few thousand targets
                # over a few hundred pools, and re-deriving the same strings for each of
                # them was most of what building the catalogue cost.
                if pool_key not in pool_labels:
                    pool_labels[pool_key] = tuple(
                        _normalised_restrictions(pool, column) for column in ('mhc_a', 'mhc_b'))
                labels_a, labels_b = pool_labels[pool_key]
                mask = [a and b for a, b in zip(_compatible_labels(labels_a, task['mhc_a']),
                                                _compatible_labels(labels_b, task['mhc_b']))]
                selected = pool.filter(pl.Series(mask, dtype=pl.Boolean)) if mask else pool
            else:
                compatible = mhc_compatible('mhc_a', task['mhc_a']) & mhc_compatible('mhc_b', task['mhc_b'])
                selected = reference.filter(
                    (pl.col('epitope') == task['epitope']) &
                    (pl.col('mhc_class') == task['mhc_class']) & compatible)
        yield task, part, selected
