r"""The junction term's shape, threaded through the dense distance.

:func:`regions.ndn_weights` has been testable since it was written, but the weights could
not reach any benchmark: the dense :func:`geometry.distance_matrix` is what the scoring
paths call and it took no profile. These tests pin the three properties that make the
threaded arm a change of *shape* rather than of scale, and the one that makes it safe:

* uniform weights reproduce the deployed integers exactly, so the arm has a null setting;
* the profile is renormalised to mean one **after** the terminal trim, so :math:`w_J` keeps
  the meaning it has under uniform weights;
* a non-templated core mismatch is charged more than a germline flank mismatch;
* a malformed profile is refused rather than padded.
"""
import numpy as np
import pytest

from vdjmatch.match.geometry import WEIGHT_QUANTUM, _trimmed_weight_rows, distance_matrix
from vdjmatch.match.regions import ndn_weights

QUERIES = ["CASSIRSSYEQYF", "CASSLAPGATNEKLFF", "CAWSVSGGGYEQYF"]
REFERENCES = ["CASSIRWSYEQYF", "CASSPAPGATNEKLFF", "CASSIRSSYEQYF", "CASSQDRGNYGYTF"]
V = "TRBV19*01"


def distances(**kwargs):
    return np.asarray(distance_matrix(QUERIES, REFERENCES, [V] * len(QUERIES),
                                      [V] * len(REFERENCES), **kwargs))


@pytest.mark.parametrize("profile", [None, 1.0, 7.5])
def test_a_flat_profile_reproduces_the_deployed_distance_exactly(profile):
    """Any constant weight is the null setting: the arm must have one."""
    rows = (None if profile is None else
            [[profile] * len(s) for s in QUERIES])
    cols = (None if profile is None else
            [[profile] * len(s) for s in REFERENCES])
    if profile is None:
        rows, cols = [None] * len(QUERIES), [None] * len(REFERENCES)
    assert np.array_equal(distances(),
                          distances(query_profiles=rows, reference_profiles=cols))


def test_the_profile_is_renormalised_after_the_trim_not_before():
    """Mean one over the trimmed core is what keeps the junction weight meaning w_J."""
    sequence = "CASSIRSSYEQYF"
    profile = ndn_weights(len(sequence), V, "TRBJ2-7*01", "TRB")
    row, = _trimmed_weight_rows([sequence], [profile], 2)
    assert len(row) == len(sequence) - 5
    assert sum(row) == pytest.approx(WEIGHT_QUANTUM * len(row), rel=1e-3)
    # The trim removes exactly the low-weight germline anchors, so the surviving core
    # averages well above one. Renormalising before the trim would leave that inflation in
    # and silently multiply the junction weight w_J.
    kept = profile[3:-2]
    assert sum(kept) / len(kept) > 1.5


def test_the_non_templated_core_is_charged_more_than_the_germline_flank():
    query = ["CASSIRSSYEQYF"]
    core, flank = ["CASSIRWSYEQYF"], ["CASSIRSSYEQYW"]
    genes = [V]
    profile = [ndn_weights(len(query[0]), V, "TRBJ2-7*01", "TRB")]

    def charge(reference):
        kwargs = dict(query_profiles=profile,
                      reference_profiles=[ndn_weights(len(reference[0]), V, "TRBJ2-7*01", "TRB")])
        return int(np.asarray(distance_matrix(query, reference, genes, genes, **kwargs))[0, 0])

    assert charge(core) > charge(flank)


def test_a_profile_of_the_wrong_length_or_sign_is_refused():
    good = [[1.0] * len(s) for s in REFERENCES]
    for bad in ([[1.0] * 3 for _ in QUERIES],
                [[-1.0] + [1.0] * (len(s) - 1) for s in QUERIES],
                [[float("nan")] + [1.0] * (len(s) - 1) for s in QUERIES]):
        with pytest.raises(ValueError):
            distances(query_profiles=bad, reference_profiles=good)
    with pytest.raises(ValueError):
        distances(query_profiles=[[1.0] * len(QUERIES[0])], reference_profiles=good)


def test_an_unknown_profile_falls_back_to_uniform_not_to_zero():
    """An unknown position is not an uninformative one."""
    rows = [None, [1.0] * len(QUERIES[1]), None]
    cols = [None] * len(REFERENCES)
    assert np.array_equal(distances(), distances(query_profiles=rows, reference_profiles=cols))
