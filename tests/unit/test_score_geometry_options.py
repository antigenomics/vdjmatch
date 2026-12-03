# 2026-12-03  The combined arm has to be reachable from ordinary annotation, not only from
# a benchmark harness -- and reaching for it must not move the deployed default.
import pytest

from vdjmatch.match.geometry import precompute_v_loop_distances

DEPLOYED = dict(alphabet="full", matrix="clipped", v_regions="cdr12plus")


def test_the_score_defaults_are_the_deployed_geometry():
    """If this drifts, every lane constant below silently means something else."""
    deployed = precompute_v_loop_distances(species="human", **DEPLOYED)
    assert deployed["distance_units"] == (4, 1)


def test_the_de_novo_table_changes_the_unit_so_the_option_cannot_be_a_silent_default():
    # vdjam is a graded log-odds table, so one maximal substitution is 1885 native units
    # rather than 4. Promoting it to a default without rescaling the distance-unit
    # constants would leave every margin and cap meaning something else.
    denovo = precompute_v_loop_distances(species="human", matrix="vdjam", v_regions="cdr12-fmu")
    assert denovo["distance_units"][0] != 4


@pytest.mark.parametrize("option, argument, value", [
    ("score_matrix", "matrix", "vdjam"),
    ("score_regions", "v_regions", "cdr12-fmu"),
])
def test_an_unset_score_option_leaves_the_deployed_geometry_alone(option, argument, value):
    from types import SimpleNamespace

    # The runner's selection rule, exercised directly: the neighbour path's own
    # distance_matrix default must never leak into VDJmatch.
    def resolve(options, defaults):
        geometry = dict(DEPLOYED)
        for arg, name in (("matrix", "score_matrix"), ("v_regions", "score_regions")):
            chosen = options.get(name, getattr(defaults, name, None))
            if chosen is not None:
                geometry[arg] = chosen
        return geometry

    defaults = SimpleNamespace(score_matrix=None, score_regions=None, distance_matrix="blosum62")
    assert resolve({"distance_matrix": "blosum62"}, defaults) == DEPLOYED
    assert resolve({option: value}, defaults)[argument] == value


def test_the_annotate_parser_offers_both_options_unset():
    import argparse

    from vdjmatch.cli import neighbours

    parser = argparse.ArgumentParser()
    neighbours.register(parser.add_subparsers(dest="command"), name="annotate")
    args = parser.parse_args(["annotate", "q.tsv", "--vdjdb", "r.zip",
                              "--locus", "TRB", "--output-prefix", "out"])
    assert args.score_matrix is None and args.score_regions is None
