"""Research codon substitution costs from observed, annotated nucleotide junctions.

The fitted law gives a sense codon's frequency at a specified triplet of
nucleotide origins and preceding coding base. Its reversible Markov coupling
represents alternatives drawn in that context. Time is fixed to one expected
actual base change at stationarity; it is not a measured rearrangement or
somatic mutation rate. Summing the coupled joint over synonymous codons
gives residue-pair probabilities. Marginalize uncertain context *before*
projecting the residue joint to Gram costs in bits or expected empirical
VDJAM substitution penalties.
"""
from __future__ import annotations

from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .rearrangement import NUCLEOTIDES, STANDARD


def _genetic_code():
    from vdjtools.model import translate

    codons = ["".join(c) for c in product(NUCLEOTIDES, repeat=3)]
    codons = [c for c in codons if translate(c) in STANDARD]
    bases = np.array([[NUCLEOTIDES.index(b) for b in c] for c in codons])
    translations = np.eye(len(STANDARD))[[STANDARD.index(translate(c)) for c in codons]]
    return codons, bases, translations


def _amino_acid_joint(pi, bases, translations):
    """Joint of two sense codons at stationarity, projected to their amino acids.

    Each site redraws from its fitted conditional distribution given the other
    two bases. One time unit gives one expected genuine nucleotide change.
    """
    generator = np.zeros((len(pi), len(pi)))
    for site in range(3):
        others = [i for i in range(3) if i != site]
        same = (bases[:, None, others] == bases[None, :, others]).all(axis=-1)
        weights = same * pi[None, :]
        generator += weights / weights.sum(axis=1, keepdims=True)
    np.fill_diagonal(generator, 0)
    exit_rate = generator.sum(axis=1)
    np.fill_diagonal(generator, -exit_rate)
    transition = expm(generator / np.dot(pi, exit_rate))
    joint = translations.T @ (pi[:, None] * transition) @ translations
    return (joint + joint.T) / 2


def _gram(joint):
    """Residue Gram costs in bits. Marginal terms in the log odds cancel."""
    if np.any(joint <= 0) or not np.isfinite(joint).all():
        raise ValueError("the sense-codon coupling must give positive joint mass to every residue pair")
    log_joint = np.log2(joint)
    diagonal = np.diag(log_joint)
    result = diagonal[:, None] + diagonal[None, :] - 2 * log_joint
    if result.min() < -1e-8:
        raise ValueError("the reversible coupling produced a negative residue Gram cost")
    return np.maximum(result, 0)


def _empirical_loss(joint, penalties):
    """Expected VDJAM loss under maximal overlap, with independent residual draws.

    Each joint row gives the alternatives conditional on its observed residue.
    The common mass of two such rows is matched at zero cost. For the residual
    mass delta, the expected loss is positive.T @ penalties @ negative / delta,
    where positive and negative are the two disjoint residual measures.
    """
    mass = joint.sum(axis=1, keepdims=True)
    if not np.isfinite(mass).all() or (mass <= 0).any() or (joint < 0).any():
        raise ValueError("empirical loss requires nonnegative joint mass and a positive mass for each residue")
    conditional = joint / mass
    a, b = np.triu_indices(len(joint), k=1)
    difference = conditional[a] - conditional[b]
    positive = np.maximum(difference, 0)
    negative = np.maximum(-difference, 0)
    delta = np.abs(difference).sum(axis=1, keepdims=True) / 2
    # Normalize only one residual: the other carries the probability delta of
    # entering the unmatched part. Equal rows have two identically zero residuals.
    np.divide(positive, delta, out=positive, where=delta > 0)
    losses = np.sum((positive @ penalties) * negative, axis=1)
    out = np.zeros_like(conditional)
    out[a, b] = out[b, a] = losses
    return out


def _origin(code):
    # The two germline flanks share a prior. Keep D and the two TRB inserts distinct.
    return "F" if code in {"V", "J"} else code


def _triplet(value):
    parts = value.split(",") if isinstance(value, str) else value
    if len(parts) != 3:
        raise ValueError("the origin triplet requires one origin code per nucleotide")
    return tuple(_origin(code) for code in parts)


def _load_table(directory, filename, species, locus, columns):
    import polars as pl

    return (pl.scan_csv(Path(directory) / filename, separator="\t")
            .filter((pl.col("species") == species) & (pl.col("locus") == locus))
            .select(columns).collect())


class JunctionPrior:
    """One species and locus, fitted from the original annotated junction count tables."""

    @classmethod
    def from_counts(cls, directory, *, species, locus, projection="gram"):
        """Read the three sufficient-statistic tables from one junction fitting run."""
        codons, bases, translations = _genetic_code()
        codon_index = {c: i for i, c in enumerate(codons)}
        observations = defaultdict(lambda: np.zeros(len(codons)))
        columns = ["origin_triplet", "previous_nt", "codon", "count"]
        for origin, previous, codon, count in _load_table(
                directory, "codon-origin-counts.tsv", species, locus, columns).iter_rows():
            if codon in codon_index:
                observations[_triplet(origin), previous][codon_index[codon]] += count
        if not observations:
            raise ValueError(f"no observed sense codons for {species} {locus}")

        transition_counts = defaultdict(lambda: np.zeros(4))
        columns = ["origin", "orientation", "previous_nt", "nt", "count"]
        for origin, orientation, previous, nt, count in _load_table(
                directory, "transitions.tsv", species, locus, columns).iter_rows():
            if orientation == "coding_5to3" and nt in NUCLEOTIDES:
                transition_counts[_origin(origin), previous][NUCLEOTIDES.index(nt)] += count
        pooled = sum(transition_counts.values(), start=np.zeros(4))
        if (pooled <= 0).any():
            raise ValueError(f"coding-direction transition counts must represent all four bases for {species} {locus}")
        pooled /= pooled.sum()

        def probabilities(origin, previous):
            counts = transition_counts[origin, previous]
            # One total base observation at the pooled composition gives every base support.
            return (counts + pooled) / (counts.sum() + 1)

        joints = []
        context_ids = {}
        for (origin, previous), counts in observations.items():
            first = probabilities(origin[0], previous)
            middle = np.stack([probabilities(origin[1], nt) for nt in NUCLEOTIDES])
            last = np.stack([probabilities(origin[2], nt) for nt in NUCLEOTIDES])
            x, y, z = bases.T
            markov = first[x] * middle[x, y] * last[y, z]
            # One total sense-codon observation, centered on this origin/previous-base
            # Markov law. Actual codon counts determine synonymous usage as support grows.
            pi = (counts + markov / markov.sum()) / (counts.sum() + 1)
            context_ids[origin, previous] = len(joints)
            joints.append(_amino_acid_joint(pi, bases, translations))

        columns = ["junction_length_aa", "position_aa", "previous_aa", "previous_nt",
                   "origin_triplet", "count"]
        positions = _load_table(directory, "position-origin-context.tsv", species, locus, columns)
        support = defaultdict(lambda: defaultdict(int))
        for length, pos, prev_aa, prev_nt, origin, count in positions.iter_rows():
            context = context_ids.get((_triplet(origin), prev_nt))
            if context is None:
                raise ValueError(f"no observed codon stratum for {origin}, {prev_nt}")
            for key in ((length, pos, prev_aa), (length, pos, None),
                        (None, None, prev_aa), (None, None, None)):
                support[key][context] += count
        if not support:
            raise ValueError(f"no positional counts for {species} {locus}")
        return cls(joints, context_ids, support, projection=projection)

    def __init__(self, joints, context_ids, support, *, projection="gram"):
        from .scoring import load_vdjam

        self.contexts = tuple(context_ids)
        self.observed_origins = {code for origin, _ in self.contexts for code in origin}
        self.joints = np.stack(joints)
        self.support = {
            key: (np.array(list(counts), dtype=int), np.array(list(counts.values()), dtype=float))
            for key, counts in support.items()
        }
        if projection not in {"gram", "empirical-loss", "pair-relative-loss"}:
            raise ValueError("projection must be gram, empirical-loss or pair-relative-loss")
        self.projection = projection
        original = load_vdjam()
        self._penalties = np.array([[original.penalty(a, b) for b in STANDARD] for a in STANDARD])
        mismatches = ~np.eye(len(STANDARD), dtype=bool)
        pooled = self.amino_acid_joint()
        if projection == "pair-relative-loss":
            self._pooled_loss = _empirical_loss(pooled, self._penalties)
            self.scale = 1.0
        else:
            pooled_mean = self.project_cost(pooled)[mismatches].mean()
            if pooled_mean <= 0:
                raise ValueError("the pooled residue projection has no positive mismatch loss for scale calibration")
            self.scale = float(self._penalties[mismatches].mean() / pooled_mean)
        self._costs = {}

    def project_cost(self, joint):
        """Return the unscaled residue loss matrix for a context-marginalized joint."""
        if self.projection == "gram":
            return _gram(joint)
        loss = _empirical_loss(joint, self._penalties)
        if self.projection == "empirical-loss":
            return loss
        # A zero pooled loss gives no scale for the conditional contrast. Retain
        # that pair's empirical penalty, including the zero diagonal.
        ratio = np.divide(loss, self._pooled_loss, out=np.ones_like(loss), where=self._pooled_loss > 0)
        return self._penalties * ratio

    def amino_acid_joint(self, *, length=None, pos=None, previous_aa=None,
                         previous_nt=None, origin_triplet=None):
        """Marginalize joint probabilities over empirically compatible endpoint contexts.

        CORE denotes the central region between the two flanks. At TRB this
        includes D, N1, N2 and central NDN of unresolved finer origin.
        A P segment cannot be identified separately from the training markup
        when that markup supplies no P label. Marginalize its unresolved base
        origin in that case, preserving any other known origins in the codon.
        """
        origin = _triplet(origin_triplet) if origin_triplet is not None else None
        if origin is not None and "P" not in self.observed_origins:
            origin = tuple("ANY" if code == "P" else code for code in origin)
        keys = ((length, pos, previous_aa), (length, pos, None),
                (None, None, previous_aa), (None, None, None))
        for key in keys:
            if key not in self.support:
                continue
            ids, weights = self.support[key]
            if origin is not None or previous_nt is not None:
                def compatible(idx):
                    observed, base = self.contexts[idx]
                    if previous_nt is not None and previous_nt != base:
                        return False
                    if origin is None:
                        return True
                    core = {"N", "N1", "D", "N2", "NDN"}
                    return all(a == b or (a == "CORE" and b in core) or a == "ANY"
                               for a, b in zip(origin, observed))
                keep = np.fromiter((compatible(idx) for idx in ids), dtype=bool, count=len(ids))
                ids, weights = ids[keep], weights[keep]
            if weights.size:
                return np.einsum("i,ijk->jk", weights / weights.sum(), self.joints[ids])
        raise ValueError(f"no fitted junction observations for preceding base {previous_nt} and origin {origin}")

    def _cost(self, length, pos, previous_aa, previous_nt=None, origin=None):
        key = length, pos, previous_aa, previous_nt, origin
        if key not in self._costs:
            joint = self.amino_acid_joint(length=length, pos=pos, previous_aa=previous_aa,
                                          previous_nt=previous_nt, origin_triplet=origin)
            self._costs[key] = self.scale * self.project_cost(joint)
        return self._costs[key]

    def endpoint_rows(self, junction_aa, *, junction_nt=None, origin_triplets=None):
        """Return one 20-cost row per residue, in STANDARD order and native VDJAM units."""
        return self.endpoint_rows_batch(
            [junction_aa], junction_nt=None if junction_nt is None else [junction_nt],
            origin_triplets=None if origin_triplets is None else [origin_triplets])[0]

    def endpoint_rows_batch(self, junctions, *, junction_nt=None, origin_triplets=None):
        """Group distinct sequence contexts within one in-memory query or reference batch.

        AA-only rows marginalize preceding nucleotide and origin, conditioned on
        junction length, position and the observed preceding amino acid. Optional
        observed nucleotides supply the actual preceding base; the source synonymous
        codon in the coupling still follows the fitted prior. An ambiguous N base
        contributes only the amino-acid evidence at the next codon. Origins can be passed
        directly when a validated V/J or D boundary assignment is available.
        """
        from vdjtools.model import translate

        junctions = list(junctions)
        results = [None] * len(junctions)
        groups = defaultdict(list)
        for i, seq in enumerate(junctions):
            if not seq or any(a not in STANDARD for a in seq):
                raise ValueError("junctions must contain canonical amino acids")
            groups[len(seq)].append(i)
        alphabet = np.full(256, -1, dtype=int)
        alphabet[list(STANDARD.encode())] = np.arange(len(STANDARD))
        for optional in (junction_nt, origin_triplets):
            if optional is not None and len(optional) != len(junctions):
                raise ValueError("optional endpoint evidence must align to the junction batch")
        for length, ids in groups.items():
            encoded = b"".join(junctions[i].encode() for i in ids)
            residues = alphabet[np.frombuffer(encoded, dtype=np.uint8)].reshape(-1, length)
            block = np.empty((len(ids), length, len(STANDARD)))
            if junction_nt is None and origin_triplets is None:
                for pos in range(length):
                    previous = residues[:, pos - 1] if pos else np.full(len(ids), -1)
                    for aa in np.unique(previous):
                        rows = np.flatnonzero(previous == aa)
                        matrix = self._cost(length, pos, "START" if aa == -1 else STANDARD[aa])
                        block[rows, pos] = matrix[residues[rows, pos]]
            else:
                for row, i in enumerate(ids):
                    nt = None if junction_nt is None else junction_nt[i]
                    origins = None if origin_triplets is None else origin_triplets[i]
                    if nt is not None:
                        if len(nt) != 3 * length or any(b not in "ACGTN" for b in nt):
                            raise ValueError("nucleotide and amino-acid junctions must agree in the coding frame")
                        for pos, aa in enumerate(junctions[i]):
                            codon = nt[3 * pos:3 * pos + 3]
                            options = [NUCLEOTIDES if b == "N" else b for b in codon]
                            if not any(translate("".join(c)) == aa for c in product(*options)):
                                raise ValueError("nucleotide and amino-acid junctions must agree in the coding frame")
                    if origins is not None and len(origins) != length:
                        raise ValueError("provide one nucleotide-origin triplet per junction codon")
                    for pos, residue in enumerate(residues[row]):
                        preceding = None if nt is None else (nt[3 * pos - 1] if pos else "START")
                        if preceding == "N":
                            preceding = None
                        origin = None if origins is None or origins[pos] is None else _triplet(origins[pos])
                        matrix = self._cost(length, pos, junctions[i][pos - 1] if pos else "START",
                                            preceding, origin)
                        block[row, pos] = matrix[residue]
            for i, matrix in zip(ids, block):
                results[i] = matrix
        return results
