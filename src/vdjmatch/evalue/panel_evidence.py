"""One-versus-many panel evidence: what the references say that distance does not.

A declared panel asks *which of these targets*, not *is this a binder*, so the evidence
for a target is its reference population's composition against the rest of the declared
panel's. Each channel here is the same statistic in the same unit -- the summed
log-odds, in bits, of the query's own features under the target's reference profile
against the pooled profile of every other declared target, with a Dirichlet(1/2)
(Jeffreys) prior on every category, the smoothing the package already uses for rates.

The reference panel fixes the category counts and vocabulary for every query.
The exact-hit policy applies separately to the distance hit list.

CDR3 positions are indexed from *both ends* of the trimmed junction -- the first half
numbered from the N-terminal flank and the second from the C-terminal -- so junctions of
unequal length share their conserved flanks and differ in how much middle they carry.
``span`` caps how many positions each end contributes, which is what stops a long
junction inventing positions a short one can never fill.
"""

from __future__ import annotations

import numpy as np

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
#: Dirichlet(1/2) per category, the Jeffreys prior the binomial rates already carry.
ALPHA = 0.5
#: The deployed junction trim: Cys104 and two residues in, Phe118 and one residue in.
TRIM = (3, 2)
#: Positions each end of the trimmed junction contributes.
SPAN = 8

_CODE = {a: i for i, a in enumerate(AMINO_ACIDS)}


def junction_cells(junctions, *, span=SPAN, trim=TRIM):
    """Flat ``(row, slot, residue)`` coordinates of every indexed junction residue.

    Slots ``0 .. span-1`` count in from the N-terminal flank and ``span .. 2*span-1``
    out from the C-terminal one. Residues outside the alphabet and positions beyond the
    span are simply absent, contributing no evidence rather than a stand-in for it.
    """
    rows, slots, residues = [], [], []
    for row, junction in enumerate(junctions):
        if not junction:
            continue
        core = junction[trim[0]:len(junction) - trim[1]]
        half = len(core) // 2
        for i, residue in enumerate(core):
            code = _CODE.get(residue)
            if code is None:
                continue
            offset = i if i < half else len(core) - i - 1
            if offset >= span:
                continue
            slot = offset if i < half else span + offset
            rows.append(row)
            slots.append(slot)
            residues.append(code)
    return (np.asarray(rows, dtype=np.int64), np.asarray(slots, dtype=np.int64),
            np.asarray(residues, dtype=np.int64))


def categorical_cells(values, vocabulary):
    """One ``(row, slot 0, category)`` coordinate per value present in the vocabulary."""
    rows, residues = [], []
    for row, value in enumerate(values):
        code = vocabulary.get(value)
        if code is not None:
            rows.append(row)
            residues.append(code)
    return np.asarray(rows, dtype=np.int64), np.zeros(len(rows), dtype=np.int64), \
        np.asarray(residues, dtype=np.int64)


def panel_evidence(query_junctions, reference_junctions, groups, *,
                   query_values=None, reference_values=None, span=SPAN, trim=TRIM):
    """Summed one-versus-many bits for every query against every declared target.

    ``query_values`` / ``reference_values`` add one categorical channel -- the V gene in
    the deployed rule -- scored by the same statistic over its own vocabulary. Channels
    sum at unit weight because each is already in bits.
    """
    from scipy.sparse import csr_matrix

    references = len(reference_junctions)
    queries = len(query_junctions)
    if (query_values is None) != (reference_values is None):
        raise ValueError("supply both query and reference categorical values")
    if reference_values is not None and (len(reference_values) != references or len(query_values) != queries):
        raise ValueError("supply one categorical value per junction")
    owners = np.repeat(np.arange(len(groups)), [len(group) for group in groups])
    members = np.concatenate(groups).astype(np.intp) if groups else np.empty(0, dtype=np.intp)
    membership = csr_matrix((np.ones(len(members)), (owners, members)), shape=(len(groups), references))

    def channel(reference_cells, query_cells, slots, categories):
        def features(coordinates, size):
            row, slot, category = coordinates
            return csr_matrix((np.ones(len(row)), (row, slot * categories + category)),
                              shape=(size, slots * categories))

        counts = (membership @ features(reference_cells, references)).toarray()
        own = counts.reshape(len(groups), slots, categories)
        rest = own.sum(axis=0) - own
        fore = (own + ALPHA) / (own.sum(axis=2, keepdims=True) + categories * ALPHA)
        back = (rest + ALPHA) / (rest.sum(axis=2, keepdims=True) + categories * ALPHA)
        bits = (np.log2(fore) - np.log2(back)).reshape(len(groups), slots * categories)
        return features(query_cells, queries) @ bits.T

    out = channel(junction_cells(reference_junctions, span=span, trim=trim),
                  junction_cells(query_junctions, span=span, trim=trim), 2 * span, len(AMINO_ACIDS))
    if reference_values is not None:
        vocabulary = {value: i for i, value in enumerate(sorted(set(reference_values) - {None, ""}))}
        out += channel(categorical_cells(reference_values, vocabulary),
                       categorical_cells(query_values, vocabulary), 1, max(1, len(vocabulary)))
    return out
