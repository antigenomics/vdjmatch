from itertools import product
from math import inf

import numpy as np
import pytest

from vdjmatch.match import alignment_distance, junction_distance_matrix, regional_distance


@pytest.mark.parametrize("method,gap", [("hamming", None), ("levenshtein", float)])
@pytest.mark.parametrize("v_penalty", [0, 0.5, inf])
def test_native_junction_matrix_matches_scalar_on_complete_mixed_lengths(method, gap, v_penalty):
    queries = ["CASSF", "", "CASSF", "CASF", "CATSF", "cassf"]
    references = ["CATSF", "CASF", "", "CASSF", "CASSFF"]
    query_v = ["V1", "V1", "V2", "V1", None, "V1"]
    reference_v = ["V1", "V2", "V1", "V1", None]
    expected = np.array([
        regional_distance([(query, reference, 1, {"gap_length": gap})], v_pairs=[(qv, rv)], v_penalty=v_penalty)
        for (query, qv), (reference, rv) in product(zip(queries, query_v), zip(references, reference_v))
    ]).reshape(len(queries), len(references))
    actual = junction_distance_matrix(
        queries, references, method=method, query_v=query_v, reference_v=reference_v, v_penalty=v_penalty, threads=1,
    )
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(junction_distance_matrix(
        queries, references, method=method, query_v=query_v, reference_v=reference_v, v_penalty=v_penalty, threads=2,
    ), actual)


def test_native_junction_axes_and_boundary_validation():
    assert junction_distance_matrix([], ["CASSF"]).shape == (0, 1)
    assert junction_distance_matrix(["CASSF"], [], method="levenshtein").shape == (1, 0)
    assert junction_distance_matrix(["CASSF"], ["CASTF"])[0, 0] == alignment_distance("CASSF", "CASTF") == 1
    with pytest.raises(ValueError, match="ASCII"):
        junction_distance_matrix(["CÉSF"], ["CASSF"])
    with pytest.raises(ValueError, match="V call"):
        junction_distance_matrix(["CASSF"], ["CASSF"], query_v=["V1"], v_penalty=inf)
    with pytest.raises(ValueError, match="threads"):
        junction_distance_matrix([], [], threads=-1)
