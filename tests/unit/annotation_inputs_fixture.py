"""Shared sample/reference builder for the ``evidence`` command tests.

Extracted from the removed kernel-evidence suite, which owned this fixture."""
import polars as pl


def evidence_inputs(tmp_path, paired):
    """Sample/reference pair for the ``evidence`` command, with the awkward rows that the
    removed kernel-evidence suite used to own: an orphan junction with no neighbour, an
    unresolvable V call, a target missing its MHC, and a tied twin epitope.
    """
    import importlib.util
    from pathlib import Path

    path = Path(__file__).with_name('test_grouped_kernel_selection.py')
    spec = importlib.util.spec_from_file_location('grouped_kernel_selection', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sample, reference = module.fixture(tmp_path, paired)

    raw = pl.read_csv(sample, separator='\t')
    first = raw.head(2 if paired else 1)
    orphan = first.with_columns(
        (pl.lit('orphan-') + pl.col('sequence_id')).alias('sequence_id'),
        pl.lit('orphan').alias('clone_id'),
        pl.when(pl.col('locus') == 'TRB').then(pl.lit('C' + 'W' * 90 + 'F'))
          .otherwise(pl.col('junction_aa')).alias('junction_aa'))
    invalid = first.with_columns(
        (pl.lit('invalid-') + pl.col('sequence_id')).alias('sequence_id'),
        pl.lit('invalid').alias('clone_id'), pl.lit('UNKNOWN').alias('v_call'))
    invalid_target = first.with_columns(
        (pl.col('sequence_id') + '-target').alias('sequence_id'),
        pl.lit('invalid-target').alias('clone_id'),
        pl.lit(None, dtype=pl.String).alias('mhc_a'))
    pl.concat([raw, orphan, invalid, invalid_target]).write_csv(sample, separator='\t')

    refs = pl.read_csv(reference, separator='\t').with_columns(pl.col('complex_id').cast(pl.String))
    twin = refs.filter(pl.col('epitope') == 'C').with_columns(
        pl.lit('TIE').alias('epitope'), (pl.col('complex_id') + '-tie').alias('complex_id'))
    if paired:
        unlinked = refs.filter(pl.col('gene') == 'TRA').head(1).with_columns(
            pl.lit('D-unlinked').alias('epitope'), pl.lit('0').alias('complex_id'))
        refs = pl.concat([refs, unlinked])
    pl.concat([refs, twin]).write_csv(reference, separator='\t')
    return sample, reference
