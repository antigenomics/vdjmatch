"""Ordered class geometry preserves matrix units and raw receptor identity."""
import numpy as np
import polars as pl
import pytest

from vdjmatch.evalue.epitope_rules import IMGT_CLASSES
from vdjmatch.match.geometry import (
    _cdr3_options, _substitution_costs, amino_acids, distance_matrix,
    distance_units, load_v_loops, paired_total_distance_mass_batch,
    reference_nearest_distances, total_distance_count_batch,
)


def test_class_matrix_and_v_loops_share_geometry():
    alphabet = amino_acids()
    full = _substitution_costs()
    coarse = _substitution_costs(alphabet='imgt')
    for i, a in enumerate(alphabet):
        ca = IMGT_CLASSES.get(a, a)
        ai = [k for k, x in enumerate(alphabet) if IMGT_CLASSES.get(x, x) == ca]
        for j, b in enumerate(alphabet):
            cb = IMGT_CLASSES.get(b, b)
            bi = [k for k, x in enumerate(alphabet) if IMGT_CLASSES.get(x, x) == cb]
            assert coarse[i, j] == (0 if ca == cb else full[np.ix_(ai, bi)].min())
    np.testing.assert_array_equal(coarse, coarse.T)
    assert np.all(coarse <= full)
    scale, _ = distance_units(coarse)
    options = _cdr3_options(costs=coarse)
    assert options['gap_open'] == options['gap_extend'] == 2 * scale

    model = load_v_loops('human')
    a, b = 'TRBV19*01', 'TRBV20-1*01'
    loops = lambda v: ''.join(model[v][c] for c in ('cdr1', 'cdr2', 'cdr25'))
    expected = sum(coarse[alphabet.index(x), alphabet.index(y)]
                   for x, y in zip(loops(a), loops(b)) if x in IMGT_CLASSES and y in IMGT_CLASSES)
    junction = 'CASSLTQETQYF'
    observed = distance_matrix([junction], [junction], [a], [b], alphabet='imgt')
    assert observed[0, 0] == expected
    np.testing.assert_array_equal(_substitution_costs(alphabet='full'), full)
    with pytest.raises(ValueError):
        _substitution_costs(alphabet='unknown')
    frame = pl.DataFrame({'seq0': ['CASSLTQETQYF', 'CATTLTQETQYF'], 'v0': [a, a]})
    np.testing.assert_array_equal(reference_nearest_distances(frame, alphabet='imgt'), [0, 0])
    assert np.all(reference_nearest_distances(frame) > 0)


@pytest.mark.parametrize('paired', [False, True])
def test_class_zero_distance_excludes_only_raw_exact_receptor(paired):
    q, alias = 'CASSLTQETQYF', 'CATTLTQETQYF'
    assert q != alias
    if paired:
        count, _ = paired_total_distance_mass_batch(
            [q], [q], [q, alias], [q, q], ['TRAV1-1*01'], ['TRBV19*01'],
            ['TRAV1-1*01'] * 2, ['TRBV19*01'] * 2, [[0]],
            alphabet='imgt', exclude_exact=True)
        # Marginal zero-distance matches from two different references do not
        # constitute a linked match when each reference's other chain differs.
        wrong = 'CASSFFQETQYF'
        unlinked, _ = paired_total_distance_mass_batch(
            [q], [q], [alias, wrong], [wrong, alias], ['TRAV1-1*01'], ['TRBV19*01'],
            ['TRAV1-1*01'] * 2, ['TRBV19*01'] * 2, [[0]], alphabet='imgt')
        assert unlinked == [[0]]
    else:
        count = total_distance_count_batch([q], [q, alias], ['TRBV19*01'],
            ['TRBV19*01'] * 2, [[0]], alphabet='imgt', exclude_exact=True)
    assert count == [[1]]


