"""HDBSCAN* reads a population dense at two scales, which one radius cannot."""
import numpy as np

from vdjmatch.match.cluster import NOISE, dbscan, hdbscan


def _population():
    """Three planted groups, two tight and one loose. No single radius resolves all three:
    small enough for the tight pair and the loose group is noise, large enough for the
    loose group and everything is one cluster."""
    rng = np.random.default_rng(0)
    points = np.concatenate([rng.normal(0, 0.1, (20, 2)), rng.normal(5, 0.1, (20, 2)),
                             rng.normal(12, 1.2, (30, 2))])
    matrix = np.linalg.norm(points[:, None] - points[None], axis=-1)
    truth = np.repeat([0, 1, 2], [20, 20, 30])
    return [np.sort(row) for row in matrix], [np.argsort(row) for row in matrix], truth


def test_it_separates_what_one_radius_merges():
    distances, indices, _ = _population()
    merged = dbscan(distances, indices, 8.0, 3)
    kept = hdbscan(distances, indices, 8.0, 3)
    assert len(set(merged[merged != NOISE])) == 1
    assert len(set(kept[kept != NOISE])) > 1


def test_no_cluster_spans_two_planted_groups():
    distances, indices, truth = _population()
    labels = hdbscan(distances, indices, 8.0, 3)
    for cluster in set(labels[labels != NOISE]):
        assert len(set(truth[labels == cluster])) == 1


def test_the_answer_does_not_move_with_the_radius():
    """The reason to prefer it: there is no cut, so widening the search cannot change what
    was already resolvable inside it."""
    distances, indices, _ = _population()
    near = hdbscan(distances, indices, 8.0, 3)
    far = hdbscan(distances, indices, 20.0, 3)
    assert np.array_equal(near, far)


def test_exact_duplicates_keep_their_edge():
    """A zero distance is a real pair; a zero in a sparse matrix is an absent one, so
    without care identical receptors lose their edge to the encoding and never cluster.
    Two separated triples, because the root is never a cluster."""
    block = np.zeros((3, 3))
    far = np.full((3, 3), 9.0)
    matrix = np.block([[block, far], [far, block]])
    distances = [np.sort(row) for row in matrix]
    indices = [np.argsort(row) for row in matrix]
    labels = hdbscan(distances, indices, 9.5, 3)
    assert labels[0] == labels[1] == labels[2] != NOISE
    assert labels[3] == labels[4] == labels[5] != NOISE
    assert labels[0] != labels[3]


def test_the_root_is_never_a_cluster():
    """It holds the whole thresholded forest, so calling it a cluster would cluster the
    population by construction."""
    matrix = np.zeros((4, 4))
    distances = [np.sort(row) for row in matrix]
    indices = [np.argsort(row) for row in matrix]
    assert set(hdbscan(distances, indices, 1.0, 3)) == {NOISE}


def test_unclustered_points_are_noise_marked():
    distances, indices, _ = _population()
    labels = hdbscan(distances, indices, 8.0, 3)
    assert set(labels[labels < 0]) <= {NOISE}
