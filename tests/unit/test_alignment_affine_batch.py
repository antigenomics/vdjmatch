from itertools import product

import numpy as np
import pytest
from seqtree import SubstitutionMatrix

from vdjmatch.match import affine_blosum62_distance_matrix, alignment_distance


@pytest.mark.parametrize("gap_open,gap_extend", [(0, 0), (1, 4), (4, 1), (11, 1)])
def test_matrix_matches_reference_gap_and_deleted_residue_costs(gap_open, gap_extend):
    queries = ["", "ARND", "CASSF", "CATSF", "CASF"]
    references = ["CADF", "CATSF", "", "CASF", "YKV"]
    matrix = SubstitutionMatrix.blosum62()
    expected = [
        alignment_distance(
            q, r, substitution="blosum62",
            gap_length=lambda length: 2 * (gap_open + (length - 1) * gap_extend),
            deleted_residues=lambda segment: sum(matrix.similarity(a, a) for a in segment),
        )
        for q, r in product(queries, references)
    ]
    observed = affine_blosum62_distance_matrix(
        queries, references, gap_open=gap_open, gap_extend=gap_extend, weight=.75, threads=2,
    )
    np.testing.assert_array_equal(observed, .75 * np.reshape(expected, (len(queries), len(references))))


def test_matrix_validates_alphabet_and_affine_settings():
    assert affine_blosum62_distance_matrix([], ["CASSF"]).shape == (0, 1)
    np.testing.assert_array_equal(affine_blosum62_distance_matrix(["CASSF"], ["CATSF"], weight=0), [[0]])
    with pytest.raises(ValueError, match="canonical"):
        affine_blosum62_distance_matrix(["CASXF"], ["CASSF"])
    with pytest.raises(ValueError, match="gap"):
        affine_blosum62_distance_matrix(["CASSF"], ["CATSF"], gap_open=-1)
    with pytest.raises(ValueError, match="weight"):
        affine_blosum62_distance_matrix(["CASSF"], ["CATSF"], weight=float("inf"))
