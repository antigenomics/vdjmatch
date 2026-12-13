"""The junction/CDR3 anchor contract, as properties rather than as examples.

A junction is the IMGT CDR3 plus the conserved Cys104 and Phe/Trp118 anchors. Confusing
them shifts every alignment by one residue at each end and nothing downstream detects it:
the search still runs and still returns hits. The rule is that an anchor is never
fabricated and a supplied junction is carried through unchanged -- stated in docstrings,
and checked only by a few hand-written examples, which is the wrong instrument for a rule
that must hold for every sequence.
"""
import polars as pl
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from vdjmatch.io.columns import normalize_query

# The canonical twenty. Ambiguity codes are a separate contract and are not asserted here.
RESIDUES = "ACDEFGHIKLMNPQRSTVWY"
junctions = st.text(alphabet=RESIDUES, min_size=5, max_size=30)


def frame(column, sequences):
    return pl.DataFrame({column: list(sequences), "v": ["TRBV19*01"] * len(sequences),
                         "j": ["TRBJ2-1*01"] * len(sequences), "locus": ["TRB"] * len(sequences)})


# ------------------------------------------------------------------ never fabricate

@settings(max_examples=50, deadline=None)
@given(sequence=junctions)
def test_a_bare_cdr3_is_refused_whatever_it_contains(sequence):
    """No amino-acid string is accepted as a junction when it was declared a CDR3."""
    with pytest.raises(ValueError, match="cannot be matched without a supplied junction_aa"):
        normalize_query(frame("cdr3_aa", [sequence]), source="auto", sequence_convention="cdr3")


@settings(max_examples=50, deadline=None)
@given(sequence=junctions)
def test_airr_alias_requires_an_initial_cysteine(sequence):
    table = frame("cdr3_aa", [sequence]).rename({"v": "v_call", "j": "j_call"})
    if sequence.startswith("C"):
        assert normalize_query(table, source="airr")["cdr3"].item() == sequence
    else:
        with pytest.raises(ValueError, match="AIRR input requires junction_aa"):
            normalize_query(table, source="airr")
    both = table.with_columns(pl.lit("CASSF").alias("junction_aa"))
    assert normalize_query(both)["cdr3"].item() == "CASSF"


@pytest.mark.parametrize("sequence", [
    "CASSLGQAYEQYF",      # a junction: C at the N terminus, F at the C terminus
    "ASSLGQAYEQY",        # the same receptor's CDR3, which is what must be refused
    "CCCCC",              # anchors that are also the whole sequence
    "CASSF",              # the shortest supported junction
])
def test_the_refusal_does_not_depend_on_the_sequence_looking_like_a_junction(sequence):
    """A CDR3 that happens to start with C and end with F is still a CDR3.

    This is the case a residue-sniffing heuristic would get wrong, and the reason the
    convention is declared by the caller rather than guessed from the characters.
    """
    with pytest.raises(ValueError):
        normalize_query(frame("cdr3_aa", [sequence]), source="auto", sequence_convention="cdr3")


# ------------------------------------------------------------------ carry through

@settings(max_examples=50, deadline=None)
@given(sequences=st.lists(junctions, min_size=1, max_size=8))
def test_a_supplied_junction_is_carried_through_unchanged(sequences):
    """Uppercase canonical junctions survive normalization residue for residue, in order."""
    out = normalize_query(frame("junction_aa", sequences), source="auto")
    assert out["cdr3"].to_list() == sequences


@settings(max_examples=40, deadline=None)
@given(sequences=st.lists(junctions, min_size=1, max_size=6))
def test_normalization_is_idempotent(sequences):
    """Normalizing an already normalized table changes nothing.

    A conversion applied twice is how an off-by-one anchor shift becomes an off-by-two,
    so the fixed point is worth asserting rather than assuming.
    """
    once = normalize_query(frame("junction_aa", sequences), source="auto")
    twice = normalize_query(frame("junction_aa", once["cdr3"].to_list()), source="auto")
    assert once["cdr3"].to_list() == twice["cdr3"].to_list()


@settings(max_examples=40, deadline=None)
@given(sequences=st.lists(junctions, min_size=1, max_size=6))
def test_case_and_surrounding_space_do_not_change_the_sequence(sequences):
    """Lowercase and padded input normalizes to the same residues, not to a shifted one."""
    padded = [f"  {s.lower()} " for s in sequences]
    assert normalize_query(frame("junction_aa", padded), source="auto")["cdr3"].to_list() == sequences
