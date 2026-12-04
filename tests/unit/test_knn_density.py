"""The density ratio is a ratio of counts: the volume cancels, so nothing metric enters."""
import numpy as np
import pytest

from vdjmatch.evalue.knn_density import count_within, density_ratio_bits, kth_distance


def test_the_volume_cancels_so_the_score_is_scale_free():
    """Multiplying every distance by c>0 moves both radii together and changes no count,
    which is the whole reason this form needs no volume formula for the receptor metric."""
    target = [np.array([1., 2., 3., 9.]), np.array([.5, 4., 4., 7.])]
    background = [np.array([4., 8., 20.]), np.array([1., 2., 3., 4., 5.])]
    args = dict(k=3, n_target=100, n_background=10_000)

    def score(c):
        radius = kth_distance([d * c for d in target], 3)
        return density_ratio_bits(radius, count_within([d * c for d in background], radius),
                                  **args)

    np.testing.assert_allclose(score(1.), score(977.), rtol=0, atol=0)


def test_equal_local_density_is_zero_bits():
    """k of N_e inside r against the same proportion of N_0 is no evidence at all."""
    k, n_target, n_background = 4, 200, 10_000
    # The count at which the background's Jeffreys share equals k/N_e exactly.
    balanced = (k / n_target) * (n_background + 1) - 0.5
    bits = density_ratio_bits(np.array([5.]), np.array([balanced]),
                              k=k, n_target=n_target, n_background=n_background)
    assert bits[0] == pytest.approx(0.0, abs=1e-12)


def test_a_denser_target_scores_positive_and_a_sparser_one_negative():
    radius = np.array([3., 3.])
    bits = density_ratio_bits(radius, np.array([1., 900.]),
                              k=4, n_target=200, n_background=10_000)
    assert bits[0] > 0 > bits[1]


def test_no_kth_target_neighbour_is_not_a_score():
    """A query with fewer than k target neighbours has no radius, so it has no density --
    not a density of zero, which would read as evidence against the target."""
    radius = kth_distance([np.array([1., 2.])], 4)
    assert np.isinf(radius[0])
    assert np.isnan(density_ratio_bits(radius, np.array([0.]),
                                       k=4, n_target=10, n_background=10)[0])


def test_an_empty_background_ball_stays_finite_on_the_jeffreys_count():
    bits = density_ratio_bits(np.array([2.]), np.array([0.]),
                              k=2, n_target=50, n_background=1_000)
    assert np.isfinite(bits[0]) and bits[0] > 0


def test_boundary_ties_are_counted_in():
    """Two references at the same distance are the same evidence; which one the search
    returned first must not change the score."""
    assert count_within([np.array([1., 3., 3., 3., 9.])], np.array([3.]))[0] == 4


def test_the_target_size_enters_so_targets_of_different_size_compare():
    """The defect of a hit-defined ball: the same local crowding around a large target
    is less surprising than around a small one, and only the ratio form says so."""
    radius, counts = np.array([4.]), np.array([10.])
    small = density_ratio_bits(radius, counts, k=4, n_target=50, n_background=10_000)
    large = density_ratio_bits(radius, counts, k=4, n_target=5_000, n_background=10_000)
    assert small[0] - large[0] == pytest.approx(np.log2(5_000 / 50))


def test_degenerate_inputs_raise_rather_than_return_a_number():
    for kwargs in (dict(k=0, n_target=5, n_background=5),
                   dict(k=1, n_target=0, n_background=5),
                   dict(k=1, n_target=5, n_background=0)):
        with pytest.raises(ValueError):
            density_ratio_bits(np.array([1.]), np.array([1.]), **kwargs)
    with pytest.raises(ValueError):
        density_ratio_bits(np.array([1., 2.]), np.array([1.]), k=1, n_target=5,
                           n_background=5)
    with pytest.raises(ValueError):
        density_ratio_bits(np.array([1.]), np.array([-1.]), k=1, n_target=5,
                           n_background=5)


def test_a_query_with_no_finite_radius_counts_no_neighbours():
    """An unsupported query has no k-th target neighbour, so its radius is infinite.
    Counting every background receptor as inside it would make the densest possible
    background out of the queries the rule knows least about."""
    import numpy as np

    from vdjmatch.evalue.knn_density import count_within

    distances = [np.array([1.0, 2.0, 3.0]), np.array([0.5, 4.0])]
    assert list(count_within(distances, np.array([np.inf, 1.0]))) == [0.0, 1.0]


def test_one_radius_per_query_is_required():
    import numpy as np
    import pytest

    from vdjmatch.evalue.knn_density import count_within

    with pytest.raises(ValueError, match="one radius per query"):
        count_within([np.array([1.0]), np.array([2.0])], np.array([1.0]))


def test_the_density_ratio_is_reachable_as_a_neighbourhood_arm():
    """The derived form is of no use while no verb can name it. `knn-density` is an
    ordinary `--neighborhood` choice, so the arm is selectable wherever the hit-defined
    ball is, and the two are compared by changing one word on the command line."""
    import numpy as np

    from vdjmatch.config import KNN_K, NEIGHBORHOOD_ARMS
    from vdjmatch.evalue.neighborhood import neighborhood_score

    assert "knn-density" in NEIGHBORHOOD_ARMS

    # Query 0 sits inside the target cloud, query 1 inside the background cloud, and
    # query 2 has only one target neighbour, so at k=2 it has no radius at all.
    target = np.array([[1., 2., 9.], [8., 9., np.inf], [3., np.inf, np.inf]])
    control = np.array([[7., 8., 9., 9.], [1., 2., 3., 4.], [5., 6., 7., 8.]])
    bits = neighborhood_score(target, control, arm="knn-density")
    assert bits[0] > 0 > bits[1], "the sign is which population crowds the query"
    assert np.isnan(bits[2]), "no k-th target neighbour is not a score of zero"

    # k is the only free number, and lowering it gives the short query a radius.
    one = neighborhood_score(target, control, arm="knn-density", knn_k=1)
    assert np.isfinite(one).all()
    assert KNN_K == 2, "minPts less the point itself, as the clustering verb counts it"


def test_the_target_count_enters_as_exactly_minus_log2_of_itself():
    r"""`N_e` is an additive shift in bits, which is what makes the prior family exact.

    The density ratio is a likelihood, so assigning a receptor to a target is a posterior
    question and the target prior has to be named: `P(e|q) \propto \hat\rho_e(q)\,\pi_e`.
    Writing `\pi_e \propto N_e^\alpha` and substituting `\hat\rho_e = (k/N_e)/V(r)` gives

        score_alpha = log2[ k*N0 / (N_e^(1-alpha) * n0(r)) ] = score_0 + alpha*log2(N_e)

    so the two arms this package ships are one formula at its two ends: `alpha = 1` is a
    prior proportional to the reference count, where `N_e` cancels and the expression is
    the catalogue-frequency behaviour the inverse-rank ladder has, and `alpha = 0` is the
    uniform prior, which is this module as written.

    That reparameterisation is exact only because `N_e` enters as a clean additive
    `-log2(N_e)` and touches nothing else -- not the radius, not the background count, not
    the Jeffreys rate. This pins it, so a future change that makes the target count
    interact with anything else fails here rather than silently invalidating the algebra.
    """
    import numpy as np

    from vdjmatch.evalue.knn_density import density_ratio_bits

    radius = np.array([2.0, 5.0, 11.0, np.inf])
    background = np.array([0.0, 3.0, 40.0, 0.0])
    common = dict(target_kth=radius, background_within=background, k=2, n_background=5000)

    one = density_ratio_bits(**common, n_target=1)
    for n_target in (7, 87, 233, 898, 108063):
        shifted = density_ratio_bits(**common, n_target=n_target) + np.log2(n_target)
        np.testing.assert_allclose(shifted[:3], one[:3], rtol=0, atol=1e-12)
        assert np.isnan(shifted[3]) and np.isnan(one[3]), (
            "a query with no k-th target neighbour stays nan at every target count")


def test_the_alpha_family_interpolates_between_the_two_shipped_arms():
    """`alpha = 1` removes the target count entirely; `alpha = 0` keeps all of it."""
    import numpy as np

    from vdjmatch.evalue.knn_density import density_ratio_bits

    radius = np.array([3.0, 9.0])
    background = np.array([1.0, 12.0])
    counts = np.array([87, 898])          # two targets of very different mass
    common = dict(target_kth=radius, background_within=background, k=2, n_background=5000)

    base = np.array([density_ratio_bits(**common, n_target=int(n))[i]
                     for i, n in enumerate(counts)])
    # alpha = 1: the count is fully credited back, so the two targets are compared on
    # their neighbourhoods alone and the 10.3x mass difference has no effect left.
    at_one = base + 1.0 * np.log2(counts)
    neutral = np.array([density_ratio_bits(**common, n_target=1)[i]
                        for i in range(len(counts))])
    np.testing.assert_allclose(at_one, neutral, rtol=0, atol=1e-12)
    # A fraction in between credits back exactly that fraction, monotonically.
    half = base + 0.5 * np.log2(counts)
    assert np.all(base <= half) and np.all(half <= at_one), (
        "the family is monotone in alpha for a positive target count")
