"""What each candidate substitution table claims about itself.

Three tables, three claims. ``clipped`` is the deployed one and is pinned here so that a
change to the shared construction cannot move it silently. ``minmax`` claims to be the same
affine map with the ceiling removed. ``rearrangement-<species>-<locus>`` claims to be a
log-odds matrix read off the recombination model, which is a testable property: the
expected score is positive under the joint it was derived from and negative under
independence, which is exactly the condition that gives Karlin--Altschul a positive root.
"""
import numpy as np
import pytest
from seqtree import SubstitutionMatrix, amino_acids

from vdjmatch.match.geometry import (
    REARRANGEMENT_MODELS, _substitution_costs, distance_units, graded_costs,
)
from vdjmatch.match.rearrangement import (
    STANDARD, codon_distribution, codon_transition, cost_table, log_odds,
    neighbour_operator, nucleotide_composition,
)

SYMBOLS = amino_acids()
OFF_DIAGONAL = ~np.eye(len(SYMBOLS), dtype=bool)


def _blosum():
    matrix = SubstitutionMatrix.blosum62()
    return np.asarray([[matrix.similarity(a, b) for b in SYMBOLS] for a in SYMBOLS])


def _model(bundled):
    """``bundled`` is a ``(locus, organism)`` pair, or a bare human locus."""
    locus, organism = bundled if isinstance(bundled, tuple) else (bundled, "human")
    return pytest.importorskip("vdjtools.model").load_bundled(locus, organism=organism)


def test_the_deployed_table_is_the_clipped_blosum_map_it_has_always_been():
    similarity = _blosum()
    offset = similarity[OFF_DIAGONAL].max()
    expected = np.where(np.eye(len(SYMBOLS), dtype=bool), 0,
                        np.clip(offset - similarity, 0, offset))
    assert np.array_equal(_substitution_costs(), expected)
    assert distance_units(_substitution_costs()) == (4, 1)


def test_minmax_is_the_same_map_without_the_ceiling():
    similarity = _blosum()
    offset = similarity[OFF_DIAGONAL].max()
    table = _substitution_costs(matrix="minmax")
    expected = np.where(np.eye(len(SYMBOLS), dtype=bool), 0, offset - similarity)
    assert np.array_equal(table, expected)
    # Below the ceiling the two tables agree exactly, so nothing BLOSUM62 already separates
    # is reordered; above it, the pairs the deployed table pins are spread apart again.
    deployed = _substitution_costs()
    below = deployed < offset
    assert np.array_equal(table[below], deployed[below])
    assert (deployed[OFF_DIAGONAL] == offset).sum() == 494
    assert (table[OFF_DIAGONAL] == table[OFF_DIAGONAL].max()).sum() == 66


@pytest.mark.parametrize("matrix", ["clipped", "minmax"])
def test_the_discreteness_axis_survives_a_change_of_table(matrix):
    """Exact and one-mismatch matching stay the two ends whatever the graded table is."""
    graded = _substitution_costs(matrix=matrix)
    assert np.array_equal(graded_costs(0, matrix=matrix), graded)
    discrete = graded_costs(1, matrix=matrix)
    assert np.array_equal(np.diag(discrete), np.zeros(len(SYMBOLS)))
    assert set(discrete[OFF_DIAGONAL].tolist()) == {int(graded.max())}
    for fraction in (0.25, 0.5, 0.75):
        table = graded_costs(fraction, matrix=matrix)
        assert table.dtype == np.int32 and table.min() >= 0
        assert table.max() <= graded.max()


@pytest.mark.parametrize("bundled", sorted(set(REARRANGEMENT_MODELS.values()), key=str))
def test_the_rearrangement_table_is_a_log_odds_matrix(bundled):
    scores, joint, marginal = log_odds(_model(bundled))
    assert joint.shape == (len(STANDARD), len(STANDARD))
    assert joint.sum() == pytest.approx(1.0)
    assert np.allclose(joint, joint.T)
    assert np.allclose(marginal, joint.sum(axis=1))
    # The defining pair of inequalities. Positive under the joint means related receptors
    # score above chance; negative under independence means the score has a positive
    # Karlin-Altschul root and is therefore in bits. The deployed clipped table has no
    # such root, which is why its units are not bits.
    assert float((joint * scores).sum()) > 0
    assert float((np.outer(marginal, marginal) * scores).sum()) < 0


@pytest.mark.parametrize("bundled", sorted(set(REARRANGEMENT_MODELS.values()), key=str))
def test_rearrangement_costs_are_the_same_affine_map_as_minmax(bundled):
    scores, _, _ = log_odds(_model(bundled))
    off = ~np.eye(len(STANDARD), dtype=bool)
    table = cost_table(_model(bundled))
    assert np.array_equal(np.diag(table), np.zeros(len(STANDARD), dtype=int))
    assert table[off].min() == 0 and table.min() >= 0
    assert np.array_equal(table[off], np.rint(2 * (scores[off].max() - scores[off])))


def test_the_substitution_prior_is_specific_to_the_locus_and_the_species():
    """If the matrix were not read off the model, these would all be the same table."""
    compositions = {name: nucleotide_composition(_model(name))
                    for name in sorted(set(REARRANGEMENT_MODELS.values()), key=str)}
    for composition in compositions.values():
        assert composition.sum() == pytest.approx(1.0)
    human, mouse = compositions[("TRA", "human")], compositions[("TRA", "mouse")]
    assert not np.allclose(human, mouse, atol=1e-3)
    assert not np.allclose(compositions[("TRA", "human")],
                           compositions[("TRB", "human")], atol=1e-3)
    tables = [cost_table(_model(name)) for name in sorted(set(REARRANGEMENT_MODELS.values()), key=str)]
    assert not any(np.array_equal(tables[0], other) for other in tables[1:])


def test_a_vanishing_substitution_rate_lands_on_the_single_change_neighbourhood():
    model = _model("TRB")
    codons = set(codon_distribution(model))
    neighbours = neighbour_operator(codons)
    transfer = codon_transition(codons, nucleotide_composition(model), mutations=1e-4)
    for codon in sorted(codons)[:8]:
        away = {target: p for target, p in transfer[codon].items() if target != codon}
        single = {target: p for target, p in away.items()
                  if sum(a != b for a, b in zip(codon, target)) == 1}
        assert set(single) == set(neighbours[codon])
        assert sum(single.values()) / sum(away.values()) > 0.999


def test_every_residue_pair_is_reachable_so_no_cost_is_infinite():
    """Why the process is continuous rather than one discrete substitution.

    One single-nucleotide change reaches at most nine of the sixty-one sense codons, so
    most ordered residue pairs carry no mass at all under the discrete operator and their
    log-odds is minus infinity -- an unusable cost. Letting the nucleotides follow the
    model's own substitution process for a declared amount of time gives every pair mass.
    """
    model = _model("TRB")
    pi = codon_distribution(model)
    index = {residue: i for i, residue in enumerate(STANDARD)}
    from vdjtools.model import translate

    discrete = np.zeros((len(STANDARD), len(STANDARD)))
    for codon, transfer in neighbour_operator(set(pi)).items():
        for target, p in transfer.items():
            discrete[index[translate(codon)], index[translate(target)]] += pi[codon] * p
    unreachable = int((discrete + discrete.T == 0).sum())
    assert unreachable > 0, "the discrete operator is expected to leave residue pairs empty"
    assert np.isfinite(cost_table(model)).all()


@pytest.mark.parametrize("name", ["rearrangement-human-TRG", "rearrangement-rhesus-TRA",
                                  "rearrangement-human", "rearrangement-"])
def test_an_unmodelled_locus_is_refused_rather_than_silently_substituted(name):
    with pytest.raises(ValueError, match="must name one of"):
        _substitution_costs(matrix=name)


@pytest.mark.parametrize("species,locus", sorted(REARRANGEMENT_MODELS))
def test_the_named_matrix_reaches_the_native_geometry(species, locus):
    table = _substitution_costs(matrix=f"rearrangement-{species}-{locus}")
    assert table.shape == (len(SYMBOLS), len(SYMBOLS))
    assert np.array_equal(np.diag(table), np.zeros(len(SYMBOLS)))
    scale, quantum = distance_units(table)
    assert scale > 0 and quantum >= 1


def test_the_uncapped_table_is_reachable_from_the_scoring_cli():
    """The arm must be runnable through the published CLI, not only from the library.

    `score --reference-format labels` is what the LLL-LLW-ELA mini-assignment runs: the
    three-pMHC assay is read as a fixed mini-database and queried through the ordinary
    target scorer. It is also the only benchmark lane where VDJmatch computes its own
    junction distance -- the TCRvdb and measured-NLV lanes score a rectangle of distances
    supplied by the native comparator, so a substitution table cannot reach them. The
    choice and the context it resolves to are pinned together.

    This used to read `equal-tail`'s parser, which 1.4.0 retired; the lane had already
    moved to `score`, so the assertion was being made against a command nobody runs.
    """
    import argparse

    from vdjmatch.cli.rule_options import add_rule_options
    from vdjmatch.match.geometry import precompute_v_loop_distances

    parser = argparse.ArgumentParser()
    add_rule_options(parser)
    choices = next(a.choices for a in parser._actions if a.dest == 'score_matrix')
    assert 'minmax' in choices

    deployed = precompute_v_loop_distances()
    arm = precompute_v_loop_distances(matrix='minmax')
    assert arm['matrix'] == 'minmax'
    # Twice the scale, because the cap removed was at half the widest BLOSUM62 spread.
    assert arm['distance_units'][0] == 2 * deployed['distance_units'][0]
    # Shape, not scale: no constant takes one aligned V-loop table to the other.
    a, b = deployed['tables']['TRB'][1].astype(float), arm['tables']['TRB'][1].astype(float)
    nonzero = a > 0
    ratio = b[nonzero] / a[nonzero]
    assert ratio.min() < ratio.max()


def test_bundled_models_are_addressed_by_organism_not_a_prefixed_locus():
    """``load_bundled`` takes ``organism``; a ``mouse_TRA``-style key passed as ``locus``
    builds the directory name ``MOUSE_TRA``, which resolves on a case-insensitive
    filesystem and raises on Linux. Caught only in CI until this test existed."""
    from vdjtools.model.bundled import _bundled_key, list_bundled

    from vdjmatch.match.geometry import REARRANGEMENT_MODELS

    available = set(list_bundled()["isalgo"])
    for (species, locus), (name, organism) in REARRANGEMENT_MODELS.items():
        assert organism == species and name == locus
        key = _bundled_key("isalgo", name, organism)
        assert key in available, f"{species} {locus} resolves to {key!r}, not a bundled model"


def test_mouse_and_human_rearrangement_costs_differ():
    """Loading the wrong organism is silent -- the human model answers for mouse. The two
    tables must not coincide."""
    import numpy as np

    from vdjmatch.match.geometry import _rearrangement_costs

    human = _rearrangement_costs("rearrangement-human-TRB")
    mouse = _rearrangement_costs("rearrangement-mouse-TRB")
    assert not np.array_equal(human, mouse)


def test_rearrangement_reaches_the_scoring_verbs_and_routes_by_species_and_locus():
    """The species/locus log-odds table existed in the geometry but no comparing verb
    could name it, so nothing the manuscript reports through the CLI could use it."""
    from vdjmatch.cli.rule_options import TABLES, resolve_matrix
    from vdjmatch.match.geometry import REARRANGEMENT_MODELS, _substitution_costs

    assert "rearrangement" in TABLES
    for species, locus in REARRANGEMENT_MODELS:
        name = resolve_matrix("rearrangement", species, locus)
        assert name == f"rearrangement-{species}-{locus}"
        assert _substitution_costs("full", name).shape == (24, 24)
    assert resolve_matrix("clipped", "human", "TRB") == "clipped"
    assert resolve_matrix(None, "human", "TRB") is None
    with pytest.raises(ValueError, match="none is bundled"):
        resolve_matrix("rearrangement", "human", "paired")


def test_the_score_verb_resolves_the_rearrangement_name_per_run():
    """`rule_options` could resolve the name, but `score` -- the verb every benchmark lane
    runs -- read the raw string and handed `rearrangement` to the geometry, which refuses
    anything but `rearrangement-<species>-<locus>`. So the arm was unreachable exactly
    where it had to be measured."""
    import argparse
    from pathlib import Path

    from vdjmatch.cli import score
    from vdjmatch.cli.rule_options import add_rule_options, resolve_matrix

    source = Path(score.__file__).read_text()
    assert "resolve_matrix(score_matrix, species, locus)" in source, (
        "the score verb must resolve the model-routed name, not pass it through")

    parser = argparse.ArgumentParser()
    add_rule_options(parser)
    assert "rearrangement" in next(a.choices for a in parser._actions if a.dest == "score_matrix")

    for locus in ("TRA", "TRB"):
        assert resolve_matrix("rearrangement", "human", locus) == f"rearrangement-human-{locus}"
    # Two chains, two models, one geometry context: refused rather than scored with one
    # chain's prior. The paired view of this arm is an open item, not a silent default.
    with pytest.raises(ValueError, match="none is bundled"):
        resolve_matrix("rearrangement", "human", "paired")


def test_the_shipped_default_is_the_rule_the_benchmarks_report():
    """The package shipped `clipped`/`cdr12plus`/`uniform` while every reported number was
    measured on `vdjam`/`cdr12-fmu`/`auto`, so an ordinary annotation did not compare
    receptors the way the manuscript says VDJmatch compares them. 1.5.0 makes the measured
    rule the default; this pins the three names together so they cannot drift apart again.
    """
    import argparse

    from vdjmatch.cli import score
    from vdjmatch.cli.rule_options import DEFAULT_RULE

    assert DEFAULT_RULE == {"matrix": "vdjam", "regions": "cdr12-fmu", "weighting": "auto"}

    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers()
    score.register(subparsers)
    defaults = {a.dest: a.default for a in subparsers.choices["score"]._actions}
    # The matrix stays unset in the parser so a named table can still be told from an
    # unnamed one; `score` resolves the unnamed case to the default.
    assert defaults["score_matrix"] is None
    assert defaults["score_regions"] == DEFAULT_RULE["regions"]
    assert defaults["score_position_weighting"] == DEFAULT_RULE["weighting"]
    assert "default: vdjam" in next(
        a.help for a in subparsers.choices["score"]._actions if a.dest == "score_matrix")
