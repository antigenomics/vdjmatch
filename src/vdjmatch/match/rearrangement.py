"""A substitution matrix read off the rearrangement model instead of off an alignment.

BLOSUM62 is a log-odds matrix for *conserved protein blocks*: it says which residues
replace one another in homologous proteins under selection. A junction's non-templated
core is not that. Those residues are the translation of nucleotides that terminal
deoxynucleotidyl transferase added without a template, so two receptors whose junctions
differ at an N-encoded position differ because the recombination machinery drew a
different nucleotide there, not because a protein tolerated an exchange.

This module builds the matrix for that process. Let :math:`\\pi(c)` be the probability of
sense codon :math:`c` in a non-templated insertion under a recombination model, and
:math:`T(c \\to d)` the probability of reaching sense codon :math:`d` from :math:`c` under
the nucleotide substitution model. Writing :math:`C_a` for the codons of residue :math:`a`,

.. math::

   q(a,b) = \\sum_{c \\in C_a} \\pi(c) \\sum_{d \\in C_b} T(c \\to d), \\qquad
   p(a) = \\sum_b \\bar q(a,b), \\qquad
   S(a,b) = \\log_2 \\frac{\\bar q(a,b)}{p(a)\\,p(b)},

with :math:`\\bar q` the symmetrised joint. :math:`S` is a log-odds score by construction:
:math:`\\bar q` is a distribution over ordered residue pairs and :math:`p` is its own
marginal, so the Karlin--Altschul :math:`\\lambda` exists and the score is in bits.

Everything here is taken from the model. :math:`\\pi` comes from the model's own insertion
process -- the initial nucleotide distribution, the dinucleotide transition matrix and the
insertion-length distribution -- so the codon composition is the one the locus actually
produces, and it differs between human and mouse and between TRA and TRB. :math:`T` applies
the F81 transition at each of the three positions using the insertion nucleotide
composition. Its default time corresponds to one expected substitution per codon.
The three probabilities are multiplied and conditioned on a sense destination.

The legacy VDJAM table estimates substitution log odds from same-antigen CDR3 groups,
weighted by the probability of non-templated origin. The historical VDJAMr comparator
instead averages over synonymous source codons and their nine possible single-base
changes. Each proposed change retains weight 1/9, including proposals leading to a stop.

The score becomes a cost by the same affine map the BLOSUM-derived tables use: subtract it
from the largest score between distinct residues, so the most interchangeable pair costs
nothing and nothing is pinned to a ceiling.
"""
from __future__ import annotations

import numpy as np

NUCLEOTIDES = "ACGT"
STANDARD = "ACDEFGHIKLMNPQRSTVWY"
#: Codon positions times alternative bases at each, i.e. the single-substitution neighbourhood.
NEIGHBOURS_PER_CODON = 3 * 3
#: BLOSUM62 is published in half-bits; keeping the same unit makes the two tables comparable.
HALF_BITS = 2
#: Units per bit for the deployed codon table. Half-bits is the BLOSUM convention and is the
#: right unit for *printing* a comparison with BLOSUM62, but it is far too coarse to score
#: with: the log-odds span about seven bits, so a half-bit grid admits only fourteen distinct
#: costs and ties 21% of residue pairs into one group. Those ties enter at the bottom of the
#: score and propagate into distances, ranks and the final call. The criterion is therefore
#: the empirical table's own resolution -- the smallest power of ten whose largest tied group
#: falls below VDJAM's 1.8% -- which is 1,000 units per bit, giving 168 distinct costs and a
#: largest tied group of 1.2%. Nothing about a benchmark enters this choice.
RESOLVED_SCALE = 1000


def _segments(model):
    """Each non-templated insertion of the locus as (initial, transition, length) tables.

    TRB inserts twice, between V and D and between D and J; TRA inserts once, between V
    and J. The D segment itself is germline and is not part of this process.
    """
    present = [name for name in ("vd", "dj", "vj") if f"{name}_dinucl" in model.tables]
    if not present:
        raise ValueError("model carries no non-templated insertion process")
    out = []
    for name in present:
        first = model.tables[f"{name}_first_nt"].sort("nt")["p"].to_numpy().astype(float)
        frame = model.tables[f"{name}_dinucl"]
        transition = np.zeros((4, 4))
        for source, target, p in frame.select("from_nt", "to_nt", "p").iter_rows():
            transition[int(source), int(target)] = float(p)
        lengths = model.tables[f"{name}_ins"]
        out.append((name, first / first.sum(),
                    transition / transition.sum(axis=1, keepdims=True),
                    lengths.sort(lengths.columns[0])["p"].to_numpy().astype(float)))
    return out


def _triplet_distribution(first, transition, lengths):
    """Distribution of three consecutive bases at a uniformly chosen in-insert codon.

    A codon of the insertion starts at some offset ``i`` of a run of length ``L``, and
    only offsets with ``i + 3 <= L`` lie wholly inside it. Averaging the chain's position
    ``i`` distribution over those offsets, weighted by the model's own length
    distribution, gives the base composition at the codon's first position; the two
    remaining bases follow from the transition matrix.
    """
    weight = np.zeros(max(len(lengths), 1))
    for length, mass in enumerate(lengths):
        for offset in range(max(0, length - 2)):
            weight[offset] += mass
    if not weight.sum():
        raise ValueError("insertion length distribution admits no complete codon")
    weight = weight / weight.sum()
    position, start = first.copy(), np.zeros(4)
    for offset, share in enumerate(weight):
        start += share * position
        position = position @ transition
    return start[:, None, None] * transition[:, :, None] * transition[None, :, :]


def _insertion_triplets(model):
    """Codon-position triplet distribution of the locus's non-templated insertions.

    Insertions are mixed by their expected number of complete codons, so a locus that
    inserts twice weights each junction by how much sequence it actually contributes.
    """
    triplets = np.zeros((4, 4, 4))
    total = 0.0
    for _, first, transition, lengths in _segments(model):
        codons = sum(mass * max(0, length - 2) for length, mass in enumerate(lengths))
        triplets += codons * _triplet_distribution(first, transition, lengths)
        total += codons
    if total <= 0:
        raise ValueError("model inserts no complete codon")
    return triplets / total


def nucleotide_composition(model):
    """Base composition of the model's inserted codons, averaged over the three positions.

    This is the distribution the substitution process of :func:`codon_transition` drifts
    toward, and it is what makes the matrix locus- and species-specific.
    """
    triplets = _insertion_triplets(model)
    return (triplets.sum(axis=(1, 2)) + triplets.sum(axis=(0, 2)) + triplets.sum(axis=(0, 1))) / 3


def codon_distribution(model):
    """``pi`` over sense codons, keyed by codon string, from the model's insertion process."""
    from vdjtools.model import translate

    triplets = _insertion_triplets(model)
    out = {}
    for i, a in enumerate(NUCLEOTIDES):
        for k, b in enumerate(NUCLEOTIDES):
            for n, c in enumerate(NUCLEOTIDES):
                codon = a + b + c
                if translate(codon) != "*":
                    out[codon] = float(triplets[i, k, n])
    mass = sum(out.values())
    return {codon: p / mass for codon, p in out.items()}


def neighbour_operator(codons):
    """One uniform single-nucleotide change, conditioned on a sense destination.

    Each sense codon has nine single-nucleotide neighbours. Those that read as a stop are
    excluded and the remaining mass is renormalised. The historical VDJAMr comparator
    counts the same sense neighbours with a fixed denominator of nine. As
    ``mutations -> 0``, the leading off-diagonal probabilities of :func:`codon_transition`
    have this same support, with weights determined by insertion base composition.
    """
    out = {}
    for codon in codons:
        reachable = {}
        for position in range(3):
            for base in NUCLEOTIDES:
                if base == codon[position]:
                    continue
                neighbour = codon[:position] + base + codon[position + 1:]
                if neighbour in codons:
                    reachable[neighbour] = reachable.get(neighbour, 0) + 1 / NEIGHBOURS_PER_CODON
        mass = sum(reachable.values())
        if not mass:
            raise ValueError(f"codon {codon} reaches no sense codon in one substitution")
        out[codon] = {neighbour: p / mass for neighbour, p in reachable.items()}
    return out


def codon_transition(codons, equilibrium, *, mutations=1.0):
    """``T(c -> d)`` after ``mutations`` expected nucleotide substitutions per codon.

    A single substitution reaches only nine of the sixty-one sense codons, so most residue
    pairs have no mass at all and their log-odds is minus infinity. The process that fixes
    this is the one the nucleotides actually follow: each base is replaced at random and
    redrawn from the insertion's own composition ``equilibrium``, which is Felsenstein's
    1981 model with the recombination model supplying the equilibrium frequencies. Over
    per-site time ``t`` that gives

        P_t(n -> n') = e^{-beta t} [n = n'] + (1 - e^{-beta t}) equilibrium(n'),
        beta = 1 / (1 - sum equilibrium^2),

    so ``t`` counts expected substitutions per site and ``mutations = 3t`` counts them per
    codon. One expected substitution per codon is the continuous reading of the single
    change the discrete operator makes, and it is a declared constant rather than a fitted
    one. Sense conditioning is applied once, to the codon, as before.
    """
    if not np.isfinite(mutations) or mutations <= 0:
        raise ValueError("mutations per codon must be finite and positive")
    equilibrium = np.asarray(equilibrium, dtype=float)
    equilibrium = equilibrium / equilibrium.sum()
    identity = float(np.sum(equilibrium ** 2))
    if identity >= 1:
        raise ValueError("a degenerate nucleotide composition has no substitution process")
    retained = np.exp(-(mutations / 3) / (1 - identity))
    site = retained * np.eye(4) + (1 - retained) * equilibrium[None, :]
    position = {base: i for i, base in enumerate(NUCLEOTIDES)}
    out = {}
    for codon in codons:
        reachable = {}
        for target in codons:
            p = 1.0
            for source_base, target_base in zip(codon, target):
                p *= site[position[source_base], position[target_base]]
            reachable[target] = p
        mass = sum(reachable.values())
        out[codon] = {target: p / mass for target, p in reachable.items()}
    return out


def log_odds(model, *, mutations=1.0):
    """``S(a,b)`` in bits over the standard twenty, and the joint it was derived from.

    Returns ``(scores, joint, marginal)`` with ``scores`` a 20x20 array in ``STANDARD``
    order. ``joint`` sums to one and ``marginal`` is its own margin, so the expected score
    under ``joint`` is nonnegative and under independence it is not.
    """
    from vdjtools.model import translate

    pi = codon_distribution(model)
    transfer = codon_transition(set(pi), nucleotide_composition(model), mutations=mutations)
    index = {residue: i for i, residue in enumerate(STANDARD)}
    joint = np.zeros((len(STANDARD), len(STANDARD)))
    for codon, mass in pi.items():
        row = index[translate(codon)]
        for neighbour, p in transfer[codon].items():
            joint[row, index[translate(neighbour)]] += mass * p
    joint = (joint + joint.T) / 2
    joint /= joint.sum()
    marginal = joint.sum(axis=1)
    if np.any(marginal <= 0):
        raise ValueError("a standard residue carries no non-templated mass")
    with np.errstate(divide="ignore"):
        scores = np.log2(joint / np.outer(marginal, marginal))
    return scores, joint, marginal


def cost_table(model, *, scale=HALF_BITS, mutations=1.0):
    """Integer substitution costs over ``STANDARD``, zero on the diagonal.

    The cost of exchanging two distinct residues is how far below the most interchangeable
    distinct pair the log-odds places them, in units of ``1/scale`` bits. Cysteine exchanges take the largest non-cysteine penalty
    before the costs are rounded to integers.
    """
    from .scoring import cysteine_ceiling

    scores, _, _ = log_odds(model, mutations=mutations)
    off = ~np.eye(len(STANDARD), dtype=bool)
    if not np.isfinite(scores[off]).all():
        raise ValueError("a residue pair is unreachable in one substitution; costs are unbounded")
    costs = scale * (scores[off].max() - scores)
    costs[~off] = 0.0
    # The same cysteine rule the empirical table carries: the codon model says how often a
    # cysteine codon turns into another, which is a statement about the nucleotides, not
    # about whether the loop survives. CDR3 has no internal cysteine to speak of, so the
    # exchange is charged the ceiling here too and the two tables stay comparable.
    costs = np.rint(cysteine_ceiling(costs)).astype(int)
    if costs.min() < 0:
        raise ValueError("substitution costs must be nonnegative")
    return costs


def write_cost_table(path, model, *, scale=HALF_BITS):
    """Write the cost table in the ``aa.1 aa.2 cost`` format ``scoring.load_cost_table`` reads."""
    costs = cost_table(model, scale=scale)
    lines = ["aa.1\taa.2\tcost"]
    for i, a in enumerate(STANDARD):
        for b in STANDARD[i:]:
            lines.append(f"{a}\t{b}\t{costs[i, STANDARD.index(b)]}")
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return costs


def karlin_altschul_scale(scores, composition):
    r"""The scale :math:`\lambda` that puts a score matrix in nats, or ``None``.

    Karlin and Altschul's equation is

    .. math::

       \sum_{a,b} p_a\,p_b\,e^{\lambda S(a,b)} = 1 ,

    with :math:`S` the score matrix and :math:`p` the residue composition the scores will be
    seen against. A positive root exists exactly when some score is positive and the expected
    score under independence is negative -- a matrix that scores a random pair favourably on
    average has no scale and its totals are not evidence for anything.

    When the root exists, :math:`\lambda S` is in nats and :math:`\lambda S/\ln 2` in bits, so
    the junction term becomes a log-likelihood ratio and the E-value tail is the BLAST one.
    ``None`` says the matrix is not a log-odds matrix against this composition; it is a
    statement about the pair, not about the matrix alone.
    """
    from scipy.optimize import brentq

    scores = np.asarray(scores, dtype=float)
    composition = np.asarray(composition, dtype=float)
    if scores.ndim != 2 or scores.shape[0] != scores.shape[1]:
        raise ValueError("scores must be a square matrix")
    if composition.shape != (len(scores),):
        raise ValueError("one composition entry per score row is required")
    if np.any(composition < 0) or not np.isfinite(composition).all():
        raise ValueError("a composition must be finite and nonnegative")
    total = composition.sum()
    if total <= 0:
        raise ValueError("a composition must carry mass")
    p = np.outer(composition / total, composition / total)
    if not np.isfinite(scores).all():
        raise ValueError("scores must be finite")
    if scores.max() <= 0:
        return None
    if float((p * scores).sum()) >= 0:
        return None

    def gap(scale):
        return float((p * np.exp(scale * scores)).sum()) - 1.0

    upper = 1e-3
    while gap(upper) < 0 and upper < 1e3:
        upper *= 2
    if gap(upper) < 0:
        return None
    return float(brentq(gap, 1e-12, upper))
