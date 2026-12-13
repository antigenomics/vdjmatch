from itertools import product
from math import inf

import numpy as np
import pytest

from vdjmatch.match.alignment import alignment_distance, junction_distance_matrix, regional_distance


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


def test_replay_distance_presets_preserve_full_junction_edits_and_native_trim():
    from vdjmatch.runner.scoring import _experimental_distances
    from vdjmatch.match.alignment import affine_blosum62_distance_matrix, native_affine_cdr3_options
    from vdjmatch.match.geometry import distance_matrix, precompute_v_loop_distances

    context = precompute_v_loop_distances(species="human", v_regions="cdr12")
    options = dict(species="human", threads=1, v_loop_distances=context, allow_short=True)
    affine = native_affine_cdr3_options(2 * context["distance_units"][0])
    # The gap scales with the deployed table: it is derived from the native gap handed in,
    # not a constant. OPEN DEFECT: the conversion divides by a ratio computed from a capped
    # BLOSUM62 construction, so feeding it a native gap on a different scale mixes units.
    # The affine-cdr3 path is a diagnostic geometry; the deployed score does not use it.
    assert affine["gap_open"] == affine["gap_extend"]
    assert affine["weight"] == 0.7953386744355426
    assert affine["gap_open"] == native_affine_cdr3_options(2 * context["distance_units"][0])["gap_open"]
    q, r = [["CASSASEQYF"]], [["CASSASEQYF", "CTSSASEQYF", "CASSSEQYF"]]
    qv, rv = [["TRBV19*01"]], [["TRBV19*01"] * 3]
    np.testing.assert_array_equal(
        _experimental_distances(q, r, qv, rv, options, "hamming", affine), [[0, 1, inf]]
    )
    np.testing.assert_array_equal(
        _experimental_distances(q, r, qv, rv, options, "levenshtein", affine), [[0, 1, 1]]
    )
    native = distance_matrix(q[0], r[0], qv[0], rv[0], **options)
    np.testing.assert_array_equal(
        _experimental_distances(q, r, qv, rv, options, "edit-bridge", affine) - native, [[0, .5, .5]]
    )
    affine_dist = _experimental_distances(q, r, qv, rv, options, "affine-cdr3", affine)
    assert affine_dist[0, 0] == affine_dist[0, 1] == 0 < affine_dist[0, 2]
    paired = (q + [["CAVRDSNYQLIW"]], r + [["CAVRDSNFQLIW", "CAVRTNYQLIW", "CAVRDNYQLIW"]],
              qv + [["TRAV12-1*01"]], rv + [["TRAV12-2*01"] * 3])
    native_parts = [distance_matrix(*chain, return_cdr3=True, **options) for chain in zip(*paired, strict=True)]
    loops = sum(total - junction for total, junction in native_parts).astype(float)
    for query, reference in zip(*paired[:2], strict=True):
        loops += affine_blosum62_distance_matrix([s[3:-2] for s in query], [s[3:-2] for s in reference],
                                                 threads=1, **affine)
    np.testing.assert_array_equal(_experimental_distances(*paired, options, "affine-cdr3", affine), loops)
