r"""Measured contact weights for the aligned V-loop columns.

The V-loop term sums one substitution cost per aligned column at unit weight, and the
deployed paired score then multiplies whole regions by three constants -- ``1 + 1/256`` for
CDR1, ``3/4 + 1/256`` for CDR2, ``3/2 + 1/256`` for CDR2.5 -- that appear in no publication
and that the neighbourhood path does not apply. This module replaces them with a
measurement: how often each IMGT position of the V domain is actually in contact with the
ligand, taken from the structural atlas in :mod:`vdjmatch.resources.contacts`.

The aligned loop fields are fixed-width IMGT-gapped strings, so a column index *is* an IMGT
position -- CDR1 is IMGT 27-38, CDR2 is 56-65, CDR2.5 is 81-86 -- and the whole change is a
per-column factor inside the existing sum:

.. math::

   d_V(x, y) \;=\; \sum_{p \in \text{IMGT}} c_p \, \delta(x_p, y_p),
   \qquad \sum_p c_p = \text{(number of columns)}

The mean-one normalisation keeps the block's total mass exactly what unit weights gave it,
so this arm changes the *shape* of the V term and not its scale.

Two statistics are declared for :math:`c_p`, before any comparison, and they are not the
same quantity:

``prevalence`` (the default)
    :math:`c_p \propto (s_p + \tfrac12)/(S + 1)`, the fraction of complexes in which
    position :math:`p` contacts the partner at all. A rate in :math:`[0, 1]`, so a position
    that is in contact in most structures cannot be more than a few times the weight of one
    that is in contact in a few.
``mass``
    :math:`c_p \propto n_p + \tfrac12`, the number of measured heavy-atom contacts. An
    unbounded count: on human TRB against the peptide it gives IMGT 37 a weight of 9.18
    where twenty of the twenty-eight columns sit at 0.02, which all but deletes them.

Both use the Jeffreys half-count the rest of the package uses, which is what keeps a
position the atlas never saw in contact cheap rather than free.

Three partners are measured separately, and the structural priority is to evaluate them
separately before any combination:

``peptide``
    The positions that touch the antigen. CDR1 dominates: IMGT 37 and 38 alone carry 300 of
    the 711 peptide contacts of human TRB on class I.
``mhc``
    The positions that touch the restriction element. CDR2 is nine times more MHC-facing
    than peptide-facing (4,100 contacts against 455 over the whole atlas), which is the
    germline-bias picture, measured.
``opposite_chain``
    The alpha-beta pairing interface, which is overwhelmingly FR2 (15,316 of 20,530
    opposite-chain contacts) and so barely touches the three loops this term scores.

Mouse TRA carries a seven-wide CDR2.5 where every other species and locus carries six -- the
IMGT release this alignment was built from inserts one extra position there. The extra
column is mapped past IMGT 86, finds nothing in the atlas, and takes the smoothing floor.
"""
from __future__ import annotations

from pathlib import Path

#: First IMGT position of each aligned loop field. The fields are contiguous from here.
LOOP_START = {"cdr1": 27, "cdr2": 56, "cdr25": 81}

#: Order the loop fields are concatenated in by the V-loop term.
LOOP_ORDER = ("cdr1", "cdr2", "cdr25")

#: Which contact partner a weighting arm reads.
PARTNERS = ("peptide", "mhc", "opposite_chain")

#: Jeffreys, as everywhere else in this package.
PSEUDOCOUNT = 0.5

#: Declared statistics for the per-column weight. See the module docstring.
STATISTICS = ("prevalence", "mass")

_ATLAS = None


def atlas_path() -> Path:
    return Path(__file__).resolve().parent.parent / "resources" / "contacts" / "imgt-contact-positions.tsv"


def load_atlas():
    """The shipped contact table, read once per process.

    Reading a packaged input file is not a computed cache: nothing derived is written back,
    and every weight below is recomputed from it on each call.
    """
    global _ATLAS
    if _ATLAS is None:
        import polars as pl

        _ATLAS = pl.read_csv(atlas_path(), separator="\t")
    return _ATLAS


def contact_counts(species, locus, partner, *, mhc_class=None):
    """One stratum as ``({position: contacts}, {position: structures}, structures_eligible)``.

    MHC classes are pooled unless one is named. Pooling adds the contacts and the contacting
    structures, and takes the eligible denominator as the sum over the pooled classes, since
    a structure belongs to exactly one of them.
    """
    import polars as pl

    if partner not in PARTNERS:
        raise ValueError(f"contact partner must be one of {', '.join(PARTNERS)}")
    table = load_atlas().filter(
        (pl.col("species") == species) & (pl.col("locus") == locus)
        & (pl.col("partner") == partner))
    if mhc_class is not None:
        table = table.filter(pl.col("mhc_class") == mhc_class)
    if not table.height:
        raise ValueError(f"the contact atlas has no {species} {locus} {partner} rows"
                         + (f" for MHC class {mhc_class}" if mhc_class else ""))
    grouped = table.group_by("imgt_position").agg(
        pl.col("contacts").sum(), pl.col("structures").sum())
    eligible = (table.group_by("mhc_class").agg(pl.col("structures_eligible").max())
                ["structures_eligible"].sum())
    return (dict(zip(grouped["imgt_position"], grouped["contacts"])),
            dict(zip(grouped["imgt_position"], grouped["structures"])),
            int(eligible))


def loop_columns(widths) -> list[int]:
    """The IMGT position of each aligned column, given each loop field's width."""
    if set(widths) != set(LOOP_ORDER):
        raise ValueError(f"widths are required for {', '.join(LOOP_ORDER)}")
    return [LOOP_START[field] + offset
            for field in LOOP_ORDER for offset in range(widths[field])]


def column_weights(species, locus, partner, widths, *, mhc_class=None,
                   statistic="prevalence"):
    """Per-column weights for the V-loop sum, with mean one over the columns.

    Mean one, not sum one: the block keeps exactly the mass unit weights gave it, so this
    changes which positions the V term listens to and not how loudly the V term speaks
    against the junction term beside it. ``statistic`` picks between the two declared
    quantities of the module docstring.
    """
    if statistic not in STATISTICS:
        raise ValueError(f"statistic must be one of {', '.join(STATISTICS)}")
    contacts, structures, eligible = contact_counts(
        species, locus, partner, mhc_class=mhc_class)
    columns = loop_columns(widths)
    if statistic == "mass":
        raw = [contacts.get(position, 0) + PSEUDOCOUNT for position in columns]
    else:
        raw = [(structures.get(position, 0) + PSEUDOCOUNT) / (eligible + 1)
               for position in columns]
    scale = len(raw) / sum(raw)
    return [value * scale for value in raw]


#: Minimum number of structures a TRA--TRB position pair must be seen in before the
#: interface term scores it. Ad-hoc and round: a pair recorded in fewer than ten complexes
#: is one or two crystals' worth of evidence, and the atlas holds 357.
MIN_INTERFACE_STRUCTURES = 10

#: The aligned V-region table the interface term reads, one IMGT-gapped amino acid per
#: position through the conserved Cys104. Built from the same IMGT V-QUEST release the
#: loop fields come from; it reproduces 547 of the 553 shipped loop fields exactly, the
#: six exceptions being mouse TRAV near-duplicates.
ALIGNED_V = "imgt-aligned-v.tsv"


def aligned_v_table(species):
    """``allele -> IMGT-gapped amino acids`` per locus, for one species."""
    import csv

    out = {"TRA": {}, "TRB": {}}
    with (Path(__file__).resolve().parent.parent / "resources" / "contacts" / ALIGNED_V).open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["species"] == species:
                out[row["locus"]][row["allele"]] = row["aligned_v"]
    if not out["TRA"] or not out["TRB"]:
        raise ValueError(f"no aligned V region for {species}")
    return out


def interface_pairs(species, *, min_structures=MIN_INTERFACE_STRUCTURES, mhc_class=None):
    r"""Measured TRA--TRB contact position pairs and their weights, at mean one.

    Returns ``(pairs, weights)`` with ``pairs`` a list of ``(imgt_alpha, imgt_beta)`` and
    ``weights`` the same length, :math:`f_{pq} \propto n_{pq} + \tfrac12` normalised so the
    weights average one. MHC classes are pooled unless one is named: the alpha-beta
    interface is an interface between two receptor chains and does not depend on what the
    receptor is bound to, which is also what the atlas shows.

    This is the only place the pairs are read. They are *pairs*, not two sets of positions:
    a reweighting of each chain's own columns was measured and is worse than doing nothing
    (``opposite_chain``), because the contacts are in FR2, which the loop term never scores.
    """
    import csv

    counts = {}
    path = Path(__file__).resolve().parent.parent / "resources" / "contacts" / "imgt-contact-pairs.tsv"
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["species"] != species or row["locus_from"] != "TRA":
                continue
            if mhc_class is not None and row["mhc_class"] != mhc_class:
                continue
            key = (int(row["imgt_position_from"]), int(row["imgt_position_to"]))
            n, s = counts.get(key, (0, 0))
            counts[key] = (n + int(row["contacts"]), s + int(row["structures"]))
    kept = sorted(k for k, (_, s) in counts.items() if s >= min_structures)
    if not kept:
        raise ValueError(f"no {species} TRA-TRB pair reaches {min_structures} structures")
    raw = [counts[k][0] + PSEUDOCOUNT for k in kept]
    total = sum(raw)
    return kept, [len(kept) * x / total for x in raw]


def interface_distance(species, query_alpha_v, query_beta_v, reference_alpha_v,
                       reference_beta_v, costs, *, weight=1.0, scale=1,
                       min_structures=MIN_INTERFACE_STRUCTURES):
    r"""Cost of the broken alpha--beta contacts, as a query-by-reference rectangle.

    .. math::

       d_{\alpha\beta}(x, y) \;=\; w_I \sum_{(p,q) \in I} f_{pq}\,
       \max\{\delta(x^\alpha_p, y^\alpha_p),\; \delta(x^\beta_q, y^\beta_q)\}

    A contact is a joint property of two residues, so it is as broken as its worse half --
    the same rule the joint V-J stem term already uses, and the reason this cannot be
    written as a sum of two per-chain terms. **The term exists only when both chains are
    scored together**; a single-chain query has no alpha--beta interface, by construction.

    ``costs`` is the substitution table in the geometry's own units. Gaps and unknown
    symbols cost nothing, as elsewhere. Alleles absent from the aligned table contribute
    nothing rather than a maximal charge: a missing alignment is not a broken contact.
    """
    import numpy as np

    from .geometry import amino_acids

    pairs, pair_weights = interface_pairs(species, min_structures=min_structures)
    aligned = aligned_v_table(species)
    index = {a: i for i, a in enumerate(amino_acids())}
    lut = np.asarray(costs, dtype=float)

    def residues(alleles, locus):
        # A bare gene name means *01, the same contract the rest of the geometry uses.
        table = aligned[locus]
        return [table.get(a if "*" in a else a + "*01") for a in alleles]

    def profile(alpha, beta):
        """One row per receptor: the substitution-table index at each paired position."""
        rows = np.full((len(alpha), len(pairs), 2), -1, dtype=np.int16)
        for i, (a, b) in enumerate(zip(alpha, beta)):
            for j, (p, q) in enumerate(pairs):
                if a is not None and p <= len(a):
                    rows[i, j, 0] = index.get(a[p - 1], -1)
                if b is not None and q <= len(b):
                    rows[i, j, 1] = index.get(b[q - 1], -1)
        return rows

    q = profile(residues(query_alpha_v, "TRA"), residues(query_beta_v, "TRB"))
    r = profile(residues(reference_alpha_v, "TRA"), residues(reference_beta_v, "TRB"))
    w = np.asarray(pair_weights, dtype=float)
    def side(j, chain):
        qi, ri = q[:, j, chain], r[:, j, chain]
        known = (qi[:, None] >= 0) & (ri[None, :] >= 0)
        return np.where(known, lut[np.clip(qi, 0, None)[:, None],
                                   np.clip(ri, 0, None)[None, :]], 0.0)

    out = np.zeros((len(q), len(r)), dtype=float)
    for j in range(len(pairs)):
        out += w[j] * np.maximum(side(j, 0), side(j, 1))
    return weight * scale * out


#: The two contact-defined framework regions, named so a formula can refer to them.
#:
#: ``F_mu`` (:math:`F_\mu`) is the **MHC-contacting framework region**: the IMGT framework
#: positions measured in contact with MHC. ``F_pi`` (:math:`F_\pi`) is the **pairing
#: framework region**: the framework positions measured in contact with the opposite
#: receptor chain, which is a set of position *pairs* rather than positions and is scored by
#: :func:`interface_distance`.
#:
#: Neither is an IMGT region. They are measured subsets of FR1--FR4 defined by what a
#: residue touches, which is the point: FR enters the score because structures put it at an
#: interface, not because a numbering scheme names it.
F_MU, F_PI = "F_mu", "F_pi"


def framework_contact_positions(species, locus, partner, widths,
                                *, min_structures=MIN_INTERFACE_STRUCTURES, mhc_class=None):
    r"""Contact-defined framework positions and their weights, at mean one.

    With ``partner="mhc"`` this is :math:`F_\mu`, the MHC-contacting framework region.
    Returns ``(positions, weights)``.

    The germline term sums the loop fields and stops at their boundaries; the atlas records
    contacts beyond them. This selects every position with at least ``min_structures``
    supporting structures that is **not already a loop column**. Membership is decided by
    the shipped column mapping, :func:`loop_columns`, and never by the atlas's own region
    label, because the two disagree at the boundaries -- which is also why ``widths`` is an
    argument: narrowing or dropping a loop field moves positions into :math:`F_\mu`, and the
    selection has to follow.

    Weights are :math:`c_p \propto n_p + \tfrac12` normalised to mean one over the selected
    positions, the same Jeffreys-smoothed prevalence :func:`interface_pairs` uses, so each
    selected position counts for one loop column and the block carries the mass the
    structures support rather than a mass chosen for it.

    Measured on the shipped atlas with CDR1 and CDR2 as the only loop fields,
    :math:`F_\mu` is 7 positions in human TRA and TRB, 2 in mouse TRA and 4 in mouse TRB.
    Position 55, immediately before CDR2, is selected in all four strata; 66 and 67,
    immediately after it, in three; and 82 and 84, flanking the old CDR2.5 window, carry the
    heaviest human TRA and the fourth-heaviest human TRB weight. Peptide-contacting
    framework positions are negligible beside these -- 123 contacts against 1,724 at the
    same floor, and every one of them already selected by :math:`F_\mu` -- so there is no
    third term to build.
    """
    import numpy as np

    if partner not in PARTNERS:
        raise ValueError(f"contact partner must be one of {', '.join(PARTNERS)}")
    if min_structures < 1:
        raise ValueError("a position needs at least one supporting structure")
    contacts, structures, _ = contact_counts(species, locus, partner, mhc_class=mhc_class)
    scored = set(loop_columns(widths))
    selected = sorted(p for p, n in structures.items()
                      if n >= min_structures and p not in scored)
    if not selected:
        raise ValueError(f"no {species} {locus} {partner}-facing position outside the loop "
                         f"columns has {min_structures} supporting structures")
    raw = np.array([contacts[p] + PSEUDOCOUNT for p in selected], dtype=float)
    return selected, (raw * len(raw) / raw.sum()).tolist()
