"""The junction weight as a product of two measured profiles, not a step.

``regions.ndn_weights`` says a junction position earns weight when it is both *variable* --
the recombination model did not fix it -- and *discriminating* -- neighbours differing there
tend not to share an epitope. Both factors are read off shipped profiles, so these tests
check that the rule is the product it claims to be, that it has no free constant, and that
the native geometry charges a core mismatch more than a flank mismatch because of it.
"""
import pytest

from vdjmatch.match.geometry import total_distance_count_batch
from vdjmatch.match.regions import (
    germline_retention, ndn_weights, significance_weights,
)

CHAIN, V, J = "TRB", "TRBV19*01", "TRBJ2-7*01"


def test_retention_stops_at_first_allele_and_is_species_specific():
    gene = "TRBV12-4"
    assert germline_retention("TRB", gene, None, 17)[14] == 0
    assert ndn_weights(17, gene, None, "TRB")[14] > 0
    mouse = ndn_weights(17, gene, None, "TRB", species="mouse")
    assert mouse == pytest.approx(significance_weights(17))
    assert mouse != ndn_weights(17, gene, None, "TRB")


def test_the_weight_is_the_product_of_the_two_profiles_at_mean_one():
    length = 13
    retention = germline_retention(CHAIN, V, J, length)
    informative = significance_weights(length)
    weights = ndn_weights(length, V, J, CHAIN)
    raw = [(1 - r) * s for r, s in zip(retention, informative)]
    total = sum(raw)
    assert weights == pytest.approx([length * x / total for x in raw])
    # Mean one keeps the junction weight w_J meaning what it meant under uniform weights.
    assert sum(weights) == pytest.approx(length)


def test_the_non_templated_core_outweighs_the_germline_flanks():
    weights = ndn_weights(13, V, J, CHAIN)
    retention = germline_retention(CHAIN, V, J, 13)
    core = [w for w, r in zip(weights, retention) if r < 0.2]
    flank = [w for w, r in zip(weights, retention) if r > 0.8]
    assert core and flank
    assert min(core) > max(flank)


def test_the_profile_depends_on_the_genes_and_on_the_junction_length():
    """A gene-agnostic or length-agnostic weight would make these equal."""
    assert ndn_weights(13, V, J, CHAIN) != ndn_weights(13, "TRBV7-9*01", J, CHAIN)
    assert ndn_weights(13, V, J, CHAIN) != ndn_weights(13, V, "TRBJ1-1*01", CHAIN)
    short, long = ndn_weights(13, V, J, CHAIN), ndn_weights(16, V, J, CHAIN)
    assert len(short) == 13 and len(long) == 16
    assert short[:5] != long[:5]


def test_an_unknown_gene_falls_back_to_informativeness_alone():
    """Retention is unknown, not zero-weighted: the second profile still applies."""
    assert ndn_weights(13, None, None, CHAIN) == pytest.approx(significance_weights(13))


def test_a_resolved_boundary_removes_the_positions_it_measures_as_germline():
    weights = ndn_weights(13, V, J, CHAIN, boundary=(5, 9))
    assert all(w == 0 for i, w in enumerate(weights) if i < 5 or i >= 9)
    assert all(w > 0 for w in weights[5:9])
    assert sum(weights) == pytest.approx(13)
    for bad in ((9, 5), (0, 14), (-1, 5)):
        with pytest.raises(ValueError, match="half-open"):
            ndn_weights(13, V, J, CHAIN, boundary=bad)


def _unit():
    """The deployed residue ceiling: every cutoff below is expressed in these."""
    from vdjmatch.match.geometry import distance_units
    return distance_units()[0]


def test_the_native_geometry_charges_the_core_more_than_the_flank():
    from conftest import native_per_input_geometry

    query = ["CASSIRSSYEQYF"]
    core, flank = ["CASSIRWSYEQYF"], ["CWSSIRSSYEQYF"]
    genes = ["TRBV19*01"]
    profile = [ndn_weights(len(query[0]), V, J, CHAIN)]
    if not native_per_input_geometry():
        with pytest.raises(RuntimeError, match="native per-input"):
            total_distance_count_batch(query, core, genes, genes, [[600 * _unit()]],
                                       position_weighting="retention",
                                       query_boundaries=profile, reference_boundaries=profile)
        return

    def reach(references):
        """Smallest native cutoff at which the single reference is a hit."""
        unit = _unit()
        cutoffs = list(range(0, 6000 * unit + 1, max(1, 15 * unit)))
        counts = total_distance_count_batch(
            query, references, genes, genes, [cutoffs], position_weighting="retention",
            query_boundaries=profile, reference_boundaries=profile)[0]
        return next(c for c, n in zip(cutoffs, counts) if n)

    # Same substitution cost, different position: the core mismatch is charged far more.
    assert reach(core) > 4 * reach(flank)
    # The deployed uniform geometry trims position one away entirely, so it charges nothing.
    assert total_distance_count_batch(query, flank, genes, genes, [[0]],
                                      position_weighting="uniform")[0] == [1]


@pytest.mark.parametrize("profiles", [None, [[1.0] * 12], [[1.0, -1.0] + [1.0] * 11],
                                      [[float("nan")] + [1.0] * 12]])
def test_a_malformed_profile_is_refused_rather_than_padded(profiles):
    from conftest import native_per_input_geometry
    if not native_per_input_geometry():
        pytest.skip("native per-input positional weights unavailable")
    query = ["CASSIRSSYEQYF"]
    with pytest.raises(ValueError):
        total_distance_count_batch(query, query, ["TRBV19*01"], ["TRBV19*01"], [[2400]],
                                   position_weighting="retention",
                                   query_boundaries=profiles,
                                   reference_boundaries=[[1.0] * 13])
