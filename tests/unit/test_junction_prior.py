"""The research codon coupling, origin conditioning, and amino-acid-only projection."""
from itertools import product
from importlib import resources

import numpy as np
import polars as pl
import pytest

from vdjmatch.match import junction_prior as jp
from vdjmatch.match.scoring import load_vdjam, load_vdjam_penalties


@pytest.fixture
def prior(tmp_path):
    """Minimal synthetic annotated counts with different codon, origin and preceding-base effects."""
    codons, _, _ = jp._genetic_code()
    common = {"species": "human", "locus": "TRB"}
    codon_rows, positions, transitions = [], [], []
    for origin, previous, previous_aa, position in [
            ("V,V,V", "START", "START", 0), ("J,J,J", "T", "W", 1),
            ("N1,D,D", "T", "C", 1), ("N1,D,D", "C", "C", 1),
            ("N2,N2,N2", "G", "A", 2)]:
        total = 0
        for codon in codons:
            count = 1 + 18 * (codon[0] == previous) + 60 * (origin == "N1,D,D" and codon == "CTG")
            total += count
            codon_rows.append(dict(common, origin_triplet=origin, previous_nt=previous,
                                   codon=codon, count=count))
        positions.append(dict(common, junction_length_aa=3, position_aa=position,
                              previous_aa=previous_aa, previous_nt=previous, origin_triplet=origin, count=total))
    for origin, previous, nt in product(("V", "J", "D", "N1", "N2"), jp.NUCLEOTIDES, jp.NUCLEOTIDES):
        transitions.append(dict(common, origin=origin, orientation="coding_5to3", previous_nt=previous,
                                nt=nt, count=1 + (previous == nt)))
        # DJ counts collected in the opposite direction cannot enter this coding-direction estimate.
        if origin == "N2":
            transitions.append(dict(common, origin=origin, orientation="synthesis_reverse", previous_nt=previous,
                                    nt=nt, count=1000000))
    for name, rows in (("codon-origin-counts", codon_rows), ("transitions", transitions),
                       ("position-origin-context", positions)):
        pl.DataFrame(rows).write_csv(tmp_path / f"{name}.tsv", separator="\t")
    return jp.JunctionPrior.from_counts(tmp_path, species="human", locus="TRB")


def test_coupling_preserves_fitted_amino_acid_marginal():
    codons, bases, aa = jp._genetic_code()
    pi = np.arange(1, len(codons) + 1, dtype=float)
    pi /= pi.sum()
    joint = jp._amino_acid_joint(pi, bases, aa)
    np.testing.assert_allclose(joint.T, joint)
    np.testing.assert_allclose(joint.sum(axis=1), pi @ aa)
    assert np.linalg.eigvalsh(joint).min() > 0


def test_time_is_one_expected_actual_change():
    # Two equally frequent codons connected at one site have jump rate one in
    # either direction after normalization. The probability of an odd number
    # of jumps during a unit-rate Poisson interval has a closed form.
    bases = np.array([[0, 0, 0], [1, 0, 0]])
    joint = jp._amino_acid_joint(np.array([0.5, 0.5]), bases, np.eye(2))
    changed = (1 - np.exp(-2)) / 2
    np.testing.assert_allclose(joint, np.array([[1 - changed, changed], [changed, 1 - changed]]) / 2)


def test_context_mixes_joints_before_scoring(prior):
    base = dict(length=3, pos=1, previous_aa="C", origin_triplet=("N1", "D", "D"))
    joint_t = prior.amino_acid_joint(**base, previous_nt="T")
    joint_c = prior.amino_acid_joint(**base, previous_nt="C")
    assert not np.allclose(joint_t, joint_c)
    ids, counts = prior.support[3, 1, "C"]
    expected = np.average(prior.joints[ids], axis=0, weights=counts)
    np.testing.assert_allclose(prior.amino_acid_joint(**base), expected)
    np.testing.assert_allclose(prior.amino_acid_joint(**{**base, "origin_triplet": ("CORE",) * 3}), expected)
    assert not np.allclose(prior.project_cost(expected),
                           np.average([prior.project_cost(prior.joints[i]) for i in ids],
                                      axis=0, weights=counts))


def test_endpoint_batch_and_known_nucleotide(prior):
    seqs = ["CLA", "WLA", "CLA", "LM"]
    separate = [prior.endpoint_rows(s) for s in seqs]
    for observed, expected in zip(prior.endpoint_rows_batch(seqs), separate):
        np.testing.assert_array_equal(observed, expected)
        assert observed.flags.c_contiguous
    assert not np.allclose(separate[0][1], separate[1][1])  # preceding C or W
    base = dict(length=3, pos=1, previous_aa="C", previous_nt="T", origin_triplet=("N1", "D", "D"))
    nt_rows = prior.endpoint_rows("CLA", junction_nt="TGTCTGGCT", origin_triplets=[None, base["origin_triplet"], None])
    expected = prior.scale * prior.project_cost(prior.amino_acid_joint(**base))
    np.testing.assert_allclose(nt_rows[1], expected[jp.STANDARD.index("L")])
    ambiguous = prior.endpoint_rows("CLA", junction_nt="TGNCTGGCT")
    np.testing.assert_allclose(ambiguous[1], separate[0][1])
    np.testing.assert_array_equal(prior.amino_acid_joint(origin_triplet=("P",) * 3),
                                  prior.amino_acid_joint())
    with pytest.raises(ValueError, match="coding frame"):
        prior.endpoint_rows("CLA", junction_nt="TGTCTGCAT")
    with pytest.raises(ValueError, match="origin triplet"):
        prior.endpoint_rows("CLA", origin_triplets=[("V",) * 3])


def test_native_unit_uses_canonical_pooled_costs(prior):
    # Under the one projection the pooled joint returns the VDJAM penalties themselves.
    pooled_cost = prior.scale * prior.project_cost(prior.amino_acid_joint())
    np.testing.assert_array_equal(pooled_cost, prior._penalties)
    assert pooled_cost[~np.eye(20, dtype=bool)].mean() == pytest.approx(652.4029167931409)


def test_contextual_anchor_uses_source_precision_and_preserves_static_scorer(prior):
    source = resources.files("vdjmatch.resources").joinpath("vdjam.txt").read_text()
    scores = {(a, b): float(value) for a, b, value in (line.split() for line in source.splitlines()[1:])}
    native = load_vdjam()
    penalties = load_vdjam_penalties()
    assert penalties.dtype == np.float64
    cysteine = jp.STANDARD.index("C")
    for i, a in enumerate(jp.STANDARD):
        for j, b in enumerate(jp.STANDARD):
            aa, bb, ab = scores[a, a], scores[b, b], scores[a, b]
            assert scores[b, a] == ab
            if cysteine not in (i, j) or i == j:
                assert penalties[i, j] == (aa + bb - 2 * ab) * 100
            else:
                assert penalties[i, j] == penalties.max()
            assert native.similarity(a, b) == round(ab * 100)
            assert native.penalty(a, b) == round(penalties[i, j])
    np.testing.assert_array_equal(prior._penalties, penalties)
    np.testing.assert_array_equal(penalties.diagonal(), np.zeros(20))
    # A/C is a cysteine exchange, so the rule puts it at the ceiling rather than at its own
    # Gram value of 655.4106250526274.
    assert penalties[jp.STANDARD.index("A"), jp.STANDARD.index("C")] == pytest.approx(1453.2629253072748)
    from seqtree import amino_acids
    from vdjmatch.match.geometry import _substitution_costs
    grid = [[native.penalty(a, b) for b in amino_acids()] for a in amino_acids()]
    np.testing.assert_array_equal(grid, _substitution_costs())
    assert native.penalty("A", "C") == native.penalty("C", "B") == 1453


def test_empirical_loss_matches_explicit_joint_couplings():
    # The first and third rows have identical alternatives; the others share some
    # mass but leave a choice among distinct residual outcomes.
    joint = np.array([[4, 2, 4, 0], [2, 0, 2, 6], [4, 2, 4, 0], [0, 6, 0, 2]], dtype=float)
    penalties = np.array([[0, 2, 9, 1], [2, 0, 3, 5], [9, 3, 0, 6], [1, 5, 6, 0]])
    actual = jp._empirical_loss(joint, penalties)
    for a, b in product(range(len(joint)), repeat=2):
        p, q = joint[a] / joint[a].sum(), joint[b] / joint[b].sum()
        common = np.minimum(p, q)
        coupled = np.diag(common)
        delta = (p - common).sum()
        if delta:
            coupled += np.outer(p - common, q - common) / delta
        np.testing.assert_allclose(coupled.sum(axis=1), p)
        np.testing.assert_allclose(coupled.sum(axis=0), q)
        assert actual[a, b] == pytest.approx(np.sum(coupled * penalties))
    assert actual[0, 2] == 0
    np.testing.assert_array_equal(actual.T, actual)
    assert np.all(actual >= 0)


def test_empirical_loss_point_masses_recover_source_precision_penalties():
    penalties = load_vdjam_penalties()
    joint = np.diag(np.arange(1, len(jp.STANDARD) + 1, dtype=float))
    np.testing.assert_array_equal(jp._empirical_loss(joint, penalties), penalties)


def test_the_pair_relative_loss_is_the_only_projection(prior, tmp_path):
    """One projection, applied unconditionally: there is nothing to select."""
    import inspect
    assert "projection" not in inspect.signature(jp.JunctionPrior.from_counts).parameters
    assert "projection" not in inspect.signature(jp.JunctionPrior.__init__).parameters
    assert not hasattr(jp, "_gram")
    assert prior.scale == 1
    # No instance carries a projection to report; the manifest reads the module constant,
    # so the recorded name and the applied rule cannot drift apart.
    assert not hasattr(prior, "projection")
    assert jp.PROJECTION == "pair-relative-loss"


def test_the_score_manifest_reports_the_projection_constant(prior, tmp_path):
    from vdjmatch.runner.scoring import _score_binding, resolve_scoring_rule

    context, options, _, _ = resolve_scoring_rule(
        species="human", locus="TRB", chains="b", junction_prior=tmp_path)
    binding = _score_binding(2, False, context=context, species="human", locus="TRB",
                             distance_options=options)
    assert binding["score_geometry"]["junction_prior"]["projection"] == jp.PROJECTION


def test_pair_relative_loss_recovers_each_pooled_penalty(prior, tmp_path):
    coupled = jp.JunctionPrior.from_counts(tmp_path, species="human", locus="TRB")
    pooled = coupled.amino_acid_joint()
    np.testing.assert_array_equal(coupled.project_cost(pooled), coupled._penalties)
    assert coupled.scale == 1
    conditional = prior.amino_acid_joint(length=3, pos=1, previous_aa="C")
    loss = jp._empirical_loss(conditional, coupled._penalties)
    denom = jp._empirical_loss(pooled, coupled._penalties)
    expected = coupled._penalties * np.divide(loss, denom, out=np.ones_like(loss), where=denom > 0)
    np.testing.assert_allclose(coupled.endpoint_rows("CLA")[1], expected[jp.STANDARD.index("L")])
    np.testing.assert_array_equal(expected.diagonal(), np.zeros(len(jp.STANDARD)))


def test_zero_pooled_pair_loss_keeps_original_penalty():
    joint = np.ones((len(jp.STANDARD), len(jp.STANDARD)))
    fit = jp.JunctionPrior([joint], {("F", "A"): 0}, {(None, None, None): {0: 1}})
    np.testing.assert_array_equal(fit.project_cost(np.eye(len(jp.STANDARD))), fit._penalties)


def test_resolved_scoring_rule_records_prior_input_digests(prior, tmp_path):
    import hashlib
    from vdjmatch.runner.scoring import resolve_scoring_rule

    context, _, _, _ = resolve_scoring_rule(
        species="human", locus="TRB", chains="b", junction_prior=tmp_path)
    assert context["junction_prior_sha256"] == {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in tmp_path.glob("*.tsv")
    }
