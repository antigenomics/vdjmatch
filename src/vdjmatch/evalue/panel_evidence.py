"""One-versus-many panel evidence: what the references say that distance does not.

A declared panel asks *which of these targets*, not *is this a binder*, so the evidence
for a target is its reference population's composition against the rest of the declared
panel's. Each channel here is the same statistic in the same unit -- the summed
log-odds, in bits, of the query's own features under the target's reference profile
against the pooled profile of every other declared target, with a Dirichlet(1/2)
(Jeffreys) prior on every category, the smoothing the package already uses for rates.

Two properties the rest of the scorer depends on:

* **No free coefficient.** The prior is Jeffreys, the vocabulary is the alphabet, and
  the channels sum at unit weight. Nothing is fitted and nothing is chosen by outcome.
* **The query's own junction is withdrawn** from every profile before it is scored, by
  its exact multiplicity in each target, so a construct cannot be evidence for itself.
  That is the benchmark hit-list exclusion carried into the model: the hit list and the
  profile exclude the same records, and the reference population is otherwise untouched.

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
#: Queries scored per evidence block, so a long lane does not materialise one array.
QUERY_BLOCK = 2048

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


def _row_spans(rows, size):
    """CSR offsets into coordinate arrays sorted by row."""
    counts = np.bincount(rows, minlength=size)
    starts = np.zeros(size + 1, dtype=np.int64)
    np.cumsum(counts, out=starts[1:])
    return starts


class PanelProfiles:
    """Per-target category counts over a flat ``slot x category`` cell space."""

    def __init__(self, cells, rows, groups, references, *, slots, categories):
        self.slots, self.categories = slots, categories
        self.width = slots * categories
        order = np.argsort(rows, kind="stable")
        self.cells, self.rows = cells[order], rows[order]
        self.starts = _row_spans(self.rows, references)
        sizes = [len(members) for members in groups]
        owner = np.repeat(np.arange(len(groups), dtype=np.int64), sizes)
        member = np.concatenate([np.asarray(m, dtype=np.int64) for m in groups]) if groups \
            else np.zeros(0, dtype=np.int64)
        member = np.clip(member, 0, len(self.starts) - 2)
        repeat = self.starts[member + 1] - self.starts[member]
        index = np.repeat(self.starts[member], repeat) + _within(repeat)
        self.counts = np.bincount(
            np.repeat(owner, repeat) * self.width + self.cells[index],
            minlength=len(groups) * self.width).astype(float).reshape(len(groups), self.width)
        self.per_slot = self.counts.reshape(-1, slots, categories).sum(axis=2)
        self.total = self.counts.sum(axis=0)
        self.total_per_slot = self.per_slot.sum(axis=0)

    def withdraw(self, rows, targets):
        """Counts to remove, as ``(target, cell)`` pairs, for the given reference rows.

        ``rows`` and ``targets`` are parallel: one entry per declaration of a reference
        row under a target. A row leaves whichever cells it actually occupies in *this*
        channel, which is not the query's own cell whenever the channel reads a feature
        the shared junction does not fix -- the V gene, for one.
        """
        if not len(rows):
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        repeat = self.starts[rows + 1] - self.starts[rows]
        index = np.repeat(self.starts[rows], repeat) + _within(repeat)
        return np.repeat(targets, repeat), self.cells[index]

    def log_odds(self, query_cells, held_targets, held_cells, n_targets):
        """Bits for every target, from one query's cells and the withdrawn records.

        Only the cells and slots this query touches are ever materialised, so the cost
        is the query's junction length and not the size of the declared panel.
        """
        if not len(query_cells):
            return np.zeros(n_targets)
        cells, repeats = np.unique(query_cells, return_counts=True)
        slots, slot_at = np.unique(cells // self.categories, return_inverse=True)
        own = self.counts[:, cells].astype(float)
        own_slot = self.per_slot[:, slots].astype(float)[:, slot_at]
        pooled = np.tile(self.total[cells], (n_targets, 1))
        pooled_slot = np.tile(self.total_per_slot[slots][slot_at], (n_targets, 1))
        if len(held_cells):
            at = np.searchsorted(cells, held_cells)
            on = (at < len(cells)) & (cells[np.minimum(at, len(cells) - 1)] == held_cells)
            if on.any():
                gone = np.bincount(held_targets[on] * len(cells) + at[on],
                                   minlength=n_targets * len(cells)).reshape(n_targets, -1)
                own -= gone
                pooled -= gone.sum(axis=0)
            held_slots = held_cells // self.categories
            at = np.searchsorted(slots, held_slots)
            on = (at < len(slots)) & (slots[np.minimum(at, len(slots) - 1)] == held_slots)
            if on.any():
                gone = np.bincount(held_targets[on] * len(slots) + at[on],
                                   minlength=n_targets * len(slots)).reshape(n_targets, -1)
                own_slot -= gone[:, slot_at]
                pooled_slot -= gone.sum(axis=0)[slot_at]
        rest, rest_slot = pooled - own, pooled_slot - own_slot
        fore = (own + ALPHA) / (own_slot + self.categories * ALPHA)
        back = (rest + ALPHA) / (rest_slot + self.categories * ALPHA)
        return (repeats * (np.log2(fore) - np.log2(back))).sum(axis=1)


def _within(repeat):
    """``0,1,..,r-1`` concatenated for every ``r`` in ``repeat``."""
    total = int(repeat.sum())
    if not total:
        return np.zeros(0, dtype=np.int64)
    starts = np.zeros(len(repeat) + 1, dtype=np.int64)
    np.cumsum(repeat, out=starts[1:])
    return np.arange(total, dtype=np.int64) - np.repeat(starts[:-1], repeat)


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
                   query_values=None, reference_values=None, span=SPAN, trim=TRIM,
                   block=QUERY_BLOCK):
    """Summed one-versus-many bits for every query against every declared target.

    ``query_values`` / ``reference_values`` add one categorical channel -- the V gene in
    the deployed rule -- scored by the same statistic over its own vocabulary. Channels
    sum at unit weight because each is already in bits.
    """
    channels = []
    rows, slots, residues = junction_cells(reference_junctions, span=span, trim=trim)
    references = len(reference_junctions)
    channels.append((PanelProfiles(slots * 20 + residues, rows, groups, references,
                                   slots=2 * span, categories=20),
                     junction_cells(query_junctions, span=span, trim=trim)))
    if reference_values is not None:
        vocabulary = {v: i for i, v in enumerate(sorted({*reference_values, *(query_values or ())}
                                                        - {None, ""}))}
        rows, slots, residues = categorical_cells(reference_values, vocabulary)
        channels.append((PanelProfiles(residues, rows, groups, references,
                                       slots=1, categories=max(1, len(vocabulary))),
                         categorical_cells(query_values, vocabulary)))

    sharing = _shared_rows(query_junctions, reference_junctions)
    declared = _declarations(groups, references)
    out = np.zeros((len(query_junctions), len(groups)))
    prepared = []
    for profiles, (qrows, qslots, qresidues) in channels:
        cells = qslots * profiles.categories + qresidues
        order = np.argsort(qrows, kind="stable")
        prepared.append((profiles, cells[order], _row_spans(qrows[order], len(query_junctions))))
    for i in range(len(query_junctions)):
        rows, targets = _declared_rows(sharing[i], declared)
        for profiles, cells, spans in prepared:
            held_targets, held_cells = profiles.withdraw(rows, targets)
            out[i] += profiles.log_odds(cells[spans[i]:spans[i + 1]],
                                        held_targets, held_cells, len(groups))
    return out


def _declarations(groups, references):
    """Reference row -> the declared targets holding it, as CSR offsets and values."""
    if not groups:
        return np.zeros(references + 1, dtype=np.int64), np.zeros(0, dtype=np.int64)
    sizes = [len(members) for members in groups]
    owner = np.repeat(np.arange(len(groups), dtype=np.int64), sizes)
    member = np.concatenate([np.asarray(m, dtype=np.int64) for m in groups])
    order = np.argsort(member, kind="stable")
    return _row_spans(member[order], references), owner[order]


def _declared_rows(rows, declared):
    """Expand reference rows into parallel ``(row, target)`` declaration pairs."""
    starts, target_of = declared
    if not len(rows):
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    repeat = starts[rows + 1] - starts[rows]
    index = np.repeat(starts[rows], repeat) + _within(repeat)
    return np.repeat(rows, repeat), target_of[index]


def _shared_rows(query_junctions, reference_junctions):
    """Per query, the reference rows carrying exactly its own junction."""
    reference = np.asarray(reference_junctions, dtype=object)
    empty = np.zeros(0, dtype=np.int64)
    if not len(reference):
        return [empty] * len(query_junctions)
    codes, inverse = np.unique(reference, return_inverse=True)
    lookup = {code: i for i, code in enumerate(codes)}
    order = np.argsort(inverse, kind="stable")
    starts = _row_spans(inverse[order], len(codes))
    out = []
    for junction in query_junctions:
        code = lookup.get(junction)
        out.append(empty if code is None else order[starts[code]:starts[code + 1]])
    return out
