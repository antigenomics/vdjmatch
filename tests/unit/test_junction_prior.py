"""The research codon coupling, origin conditioning, and amino-acid-only projection."""
from itertools import product

import numpy as np
import polars as pl
import pytest

from vdjmatch.match import junction_prior as jp
from vdjmatch.match.scoring import load_vdjam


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
    gram = jp._gram(joint)
    assert np.all(gram >= 0)
    np.testing.assert_array_equal(np.diag(gram), 0)
    assert gram[jp.STANDARD.index("A"), jp.STANDARD.index("W")] > 0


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
    assert not np.allclose(jp._gram(expected), np.average([jp._gram(prior.joints[i]) for i in ids],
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
    expected = prior.scale * jp._gram(prior.amino_acid_joint(**base))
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
    original = load_vdjam()
    native_mean = np.mean([original.penalty(a, b) for a in jp.STANDARD for b in jp.STANDARD if a != b])
    pooled_cost = prior.scale * jp._gram(prior.amino_acid_joint())
    assert pooled_cost[~np.eye(20, dtype=bool)].mean() == pytest.approx(native_mean)
