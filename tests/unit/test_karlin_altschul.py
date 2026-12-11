r"""The scale that decides whether a score matrix is evidence, and in what units.

Karlin and Altschul's :math:`\sum p_a p_b e^{\lambda S(a,b)} = 1` has a positive root exactly
when some score is positive and the expected score under independence is negative. These
tests pin the solver against a case solvable by hand, pin the defining property of the
rearrangement table -- that it is already in bits against its own marginal -- and pin that
the deployed clipped table has no root, which is why the paper may not call its totals bits.
"""
import numpy as np
import pytest

from vdjmatch.match.geometry import REARRANGEMENT_MODELS, _substitution_costs, amino_acids
from vdjmatch.match.rearrangement import STANDARD, karlin_altschul_scale, log_odds


def _model(bundled):
    from vdjtools.model import load_bundled

    locus, organism = bundled if isinstance(bundled, tuple) else (bundled, "human")
    return load_bundled(locus, organism=organism)


def test_the_scale_solves_the_equation_it_claims_to_solve():
    scores = np.array([[1.0, -2.0], [-2.0, 1.0]])
    p = np.array([0.5, 0.5])
    scale = karlin_altschul_scale(scores, p)
    assert scale > 0
    assert float((np.outer(p, p) * np.exp(scale * scores)).sum()) == pytest.approx(1.0)
    # A composition is normalised, so an unnormalised one gives the same scale.
    assert karlin_altschul_scale(scores, [2.0, 2.0]) == pytest.approx(scale)


@pytest.mark.parametrize("scores,why", [
    (np.array([[0.0, -1.0], [-1.0, 0.0]]), "no positive score"),
    (np.array([[1.0, 1.0], [1.0, 1.0]]), "expected score is positive"),
    (np.array([[1.0, -1.0], [-1.0, 1.0]]), "expected score is exactly zero"),
])
def test_a_matrix_without_a_root_returns_none_rather_than_a_number(scores, why):
    assert karlin_altschul_scale(scores, [1.0, 1.0]) is None, why


@pytest.mark.parametrize("bundled", sorted(set(REARRANGEMENT_MODELS.values()), key=str))
def test_the_rearrangement_table_is_in_bits_against_its_own_marginal(bundled):
    """The defining property: a log-odds matrix scores one bit per stated bit."""
    scores, _, marginal = log_odds(_model(bundled))
    scale = karlin_altschul_scale(scores, marginal)
    assert scale / np.log(2) == pytest.approx(1.0, abs=1e-6)


def test_the_deployed_clipped_table_has_no_scale_either_way():
    """Neither orientation admits a root, which is why its totals are not bits."""
    symbols = amino_acids()
    keep = [symbols.index(a) for a in STANDARD]
    cost = _substitution_costs("full", "vdjam").astype(float)[np.ix_(keep, keep)]
    composition = np.ones(len(STANDARD))
    # As the cost itself: every score is at best zero, so no positive score exists.
    assert karlin_altschul_scale(-cost, composition) is None
    # As the similarity it implies, B* - delta: a random pair scores favourably on average.
    implied = cost.max() - cost
    assert float((np.outer(composition, composition) * implied).sum()) > 0
    assert karlin_altschul_scale(implied, composition) is None


def test_a_malformed_call_is_refused():
    with pytest.raises(ValueError, match="square"):
        karlin_altschul_scale(np.zeros((2, 3)), [1.0, 1.0])
    with pytest.raises(ValueError, match="one composition entry"):
        karlin_altschul_scale(np.zeros((2, 2)), [1.0])
    with pytest.raises(ValueError, match="carry mass"):
        karlin_altschul_scale(np.eye(2), [0.0, 0.0])
    with pytest.raises(ValueError, match="finite and nonnegative"):
        karlin_altschul_scale(np.eye(2), [1.0, -1.0])


def test_the_cli_reports_the_scale_against_the_junctions_it_is_given(tmp_path):
    """The number the paper quotes must come out of the published command."""
    import polars as pl

    from vdjmatch.cli.matrix_scale import main

    junctions = tmp_path / "j.tsv"
    junctions.write_text("cdr3\n" + "\n".join(
        ["CASSIRSSYEQYF", "CASSLGQAYEQYF", "CAVRDSNYQLIW", "CASSPGQGAETQYF"] * 40) + "\n")

    class Options:
        matrix = ["mj", "blosum62", "vdjam", "rearrangement-human-TRB"]
        junction_column = "cdr3"
        cys_trim, anchor_trim = 3, 1
        output_prefix = str(tmp_path / "out")

    Options.junctions = str(junctions)
    assert main(Options) == 0
    out = pl.read_csv(f"{Options.output_prefix}.matrix-scale.tsv", separator="\t")
    by = {r["matrix"]: r for r in out.to_dicts()}

    # A table that is not log-odds has no Karlin-Altschul root, and the command must say
    # so rather than guess. The contact-energy comparator is the case in point.
    assert by["mj"]["is_log_odds_matrix"] is False
    assert by["mj"]["lambda_nats_per_unit"] is None
    assert by["mj"]["expected_score_under_independence"] > 0
    # The tables the score may be read in bits from.
    for name in ("blosum62", "vdjam", "rearrangement-human-TRB"):
        assert by[name]["is_log_odds_matrix"] is True
        assert by[name]["lambda_nats_per_unit"] > 0
        assert by[name]["expected_score_under_independence"] < 0
        # lambda is a scale, so lambda * S is scale-free and comparable across tables.
        assert 0 < by[name]["max_score_bits"] < 10
    assert by["vdjam"]["residues_scored"] == 160 * 9 + 0  # trims applied to every junction


def test_the_cli_refuses_an_unknown_rearrangement_model(tmp_path):
    from vdjmatch.cli.matrix_scale import _scores

    with pytest.raises(ValueError, match="unknown rearrangement model"):
        _scores("rearrangement-human-IGH", STANDARD)


def test_the_composition_is_read_off_the_scored_core_and_refuses_an_empty_one():
    """lambda is a property of the table *and* the composition it is evaluated against,
    so the residues counted have to be the ones the junction term actually scores: the
    anchors it trims contribute nothing to the sum and so nothing to p."""
    import pytest

    from vdjmatch.cli.matrix_scale import composition
    from vdjmatch.match.rearrangement import STANDARD

    counts, scored = composition(["CASSLGGEEGYTF"], cys_trim=3, anchor_trim=1,
                                 symbols=STANDARD)
    assert scored == len("CASSLGGEEGYTF") - 4
    assert counts.sum() == scored
    assert counts[STANDARD.index("C")] == 0, "the trimmed cysteine is not scored"

    # Trimming more than a junction holds leaves nothing, which is not a composition.
    with pytest.raises(ValueError, match="no scored residue"):
        composition(["CASF"], cys_trim=3, anchor_trim=1, symbols=STANDARD)
    with pytest.raises(ValueError, match="trims must be nonnegative"):
        composition(["CASSLGGEEGYTF"], cys_trim=-1, anchor_trim=1, symbols=STANDARD)


def test_a_missing_junction_column_is_named(tmp_path):
    import pytest

    from vdjmatch.cli.__main__ import main

    junctions = tmp_path / "j.tsv"
    junctions.write_text("junction_aa\nCASSLGGEEGYTF\n")
    with pytest.raises(SystemExit):
        main(["matrix-scale", "--matrix", "blosum62", "--junctions", str(junctions),
              "--junction-column", "cdr3", "--output-prefix", str(tmp_path / "x")])


def test_a_vdjam_cost_is_two_similarity_units_per_substitution():
    """The deployed cost and the scale's similarity are not the same currency.

    Karlin-Altschul is solved on the similarity orientation, which is what
    ``matrix-scale`` reads, while the deployed score carries a cost. VDJAM's cost is
    ``M(a,b) = S(a,a) + S(b,b) - 2 S(a,b)``, whose two diagonal terms are fixed by the
    sequences rather than by the alignment, so moving one aligned pair by one similarity
    unit moves the cost by two. Anything converting the solved root into a rate per
    distance unit has to halve it, and that factor is invisible in a diff.
    """
    import numpy as np

    from vdjmatch.match.geometry import _substitution_costs, amino_acids
    from vdjmatch.match.rearrangement import STANDARD
    from vdjmatch.match.scoring import load_vdjam

    table = load_vdjam()
    similarity = np.array([[table.similarity(a, b) for b in STANDARD] for a in STANDARD], float)
    full = amino_acids()
    cost = _substitution_costs("full", "vdjam").astype(float)[
        np.ix_([full.index(a) for a in STANDARD], [full.index(a) for a in STANDARD])]

    diagonal = np.diag(similarity)
    expected = np.add.outer(diagonal, diagonal) - 2 * similarity

    # Every exchange involving cysteine is charged the table's ceiling by the cysteine
    # rule, so those rows and columns are an override of the identity rather than an
    # instance of it. The identity is the statement about the rest of the table.
    rest = np.ones(expected.shape, bool)
    rest[STANDARD.index("C"), :] = rest[:, STANDARD.index("C")] = False
    # The shipped cost table is integral, so a pair may sit one unit either side.
    assert np.abs(cost - expected)[rest].max() <= 2
    assert np.median(np.abs(cost - expected)[rest]) <= 1

    # The same statement at the level the score actually works at. Over an alignment of
    # two junctions the cost sums to ``sum S(a,a) + sum S(b,b) - 2 sum S(a,b)``, and the
    # first two terms are fixed by the sequences, so the slope of the summed cost against
    # the summed similarity is exactly -2. That is the factor any conversion of the
    # Karlin-Altschul root into a rate per distance unit has to carry.
    index = {residue: i for i, residue in enumerate(STANDARD)}
    left = "ASSLGGEEGYTF"
    for right in ("ASSLGGEEGYTF", "ASSLGGEDGYTF", "ASSLAGEDGYTW", "TSSLAGEDGYTW"):
        pairs = [(index[x], index[y]) for x, y in zip(left, right, strict=True)]
        assert all("C" not in (STANDARD[i], STANDARD[j]) for i, j in pairs)
        summed_cost = sum(cost[i, j] for i, j in pairs)
        self_scores = sum(similarity[i, i] + similarity[j, j] for i, j in pairs)
        summed_similarity = sum(similarity[i, j] for i, j in pairs)
        assert abs(summed_cost - (self_scores - 2 * summed_similarity)) <= 2 * len(pairs)
