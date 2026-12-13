r"""Report whether a substitution table is a log-odds matrix, and in what units.

The junction term is a sum of residue scores, so whether that sum is *evidence* depends on
one number: the Karlin--Altschul scale :math:`\lambda` solving
:math:`\sum_{a,b} p_a p_b e^{\lambda S(a,b)} = 1`. It exists only when some score is positive
and the expected score under independence is negative. The composition :math:`p` is read off
the junctions actually being scored, not assumed, because a table published against one
composition need not be a log-odds matrix against another.
"""


def register(subparsers):
    parser = subparsers.add_parser(
        "matrix-scale",
        help="Karlin-Altschul scale of a substitution table under an observed composition")
    parser.add_argument("--matrix", action="append", required=True,
                        help="table name, repeatable: blosum62, pam250, mj, vdjam, "
                             "rearrangement-<species>-<locus>, or a cost-table path")
    parser.add_argument("--junctions", required=True,
                        help="TSV of junctions supplying the residue composition")
    parser.add_argument("--junction-column", default="junction_aa",
                        help="column holding the junction amino-acid sequence")
    parser.add_argument("--cys-trim", type=int, default=3,
                        help="leading residues excluded, as the junction term excludes them")
    parser.add_argument("--anchor-trim", type=int, default=1,
                        help="trailing residues excluded, as the junction term excludes them")
    parser.add_argument("--write-cost-table", metavar="MATRIX",
                        help="also write that table in the integer `aa.1 aa.2 cost` form "
                             "`--neighborhood-cost-table` reads, so a table this verb "
                             "reports on can actually be scored with. Only a bundled "
                             "rearrangement model has no other way to produce one")
    parser.add_argument("--output-prefix", required=True)
    parser.set_defaults(func=main)
    return parser


def composition(junctions, *, cys_trim, anchor_trim, symbols):
    """Residue frequencies over the scored core of each junction."""
    import numpy as np

    if cys_trim < 0 or anchor_trim < 0:
        raise ValueError("trims must be nonnegative")
    index = {residue: i for i, residue in enumerate(symbols)}
    counts = np.zeros(len(symbols))
    scored = 0
    for sequence in junctions:
        core = sequence[cys_trim:len(sequence) - anchor_trim] if anchor_trim else sequence[cys_trim:]
        for residue in core:
            if residue in index:
                counts[index[residue]] += 1
                scored += 1
    if not scored:
        raise ValueError("the junctions supplied no scored residue")
    return counts, scored


def main(a):
    import numpy as np
    import polars as pl

    from ..match.rearrangement import STANDARD, karlin_altschul_scale

    frame = pl.read_csv(a.junctions, separator="\t", infer_schema_length=0)
    from ..io.columns import junction_column
    column = junction_column(frame, a.junction_column)
    if column not in frame.columns:
        raise ValueError(f"{a.junctions} has no column {a.junction_column!r}")
    sequences = [s for s in frame[column].str.strip_chars().str.to_uppercase().to_list() if s]
    counts, scored = composition(sequences, cys_trim=a.cys_trim, anchor_trim=a.anchor_trim,
                                 symbols=STANDARD)
    p = counts / counts.sum()

    rows = []
    for name in a.matrix:
        scores = _scores(name, STANDARD)
        expected = float((np.outer(p, p) * scores).sum())
        scale = karlin_altschul_scale(scores, p)
        rows.append({
            "matrix": name,
            "junctions": len(sequences),
            "residues_scored": scored,
            "max_score": float(scores.max()),
            "expected_score_under_independence": expected,
            "lambda_nats_per_unit": scale,
            "bits_per_unit": None if scale is None else scale / np.log(2),
            # lambda * S is scale-free, so this is the one column comparable across tables
            # whose entries are in different units: the best single substitution, in bits.
            "max_score_bits": None if scale is None else scale * float(scores.max()) / np.log(2),
            "is_log_odds_matrix": scale is not None,
        })
    out = pl.DataFrame(rows)
    path = f"{a.output_prefix}.matrix-scale.tsv"
    out.write_csv(path, separator="\t")
    print(out)
    print(f"wrote {path}")
    if getattr(a, "write_cost_table", None):
        print(f"wrote {_write_costs(a.write_cost_table, a.output_prefix)}")
    return 0


def _write_costs(name, prefix):
    """The named table as integer costs, in the format the scorer loads.

    Costs, not similarities: `max - S` on half-bit quanta, which is the orientation
    `load_cost_table` and the native engine both expect, with zero on the diagonal.
    """
    from ..match.geometry import REARRANGEMENT_MODELS, REARRANGEMENT_PREFIX
    from ..match.rearrangement import write_cost_table

    if not name.startswith(REARRANGEMENT_PREFIX):
        raise ValueError("--write-cost-table takes a rearrangement-<species>-<locus> "
                         "model; every other table already has a file")
    from vdjtools.model import load_bundled

    species, _, locus = name[len(REARRANGEMENT_PREFIX):].partition("-")
    if (species, locus) not in REARRANGEMENT_MODELS:
        known = ", ".join(f"{s}-{l}" for s, l in sorted(REARRANGEMENT_MODELS))
        raise ValueError(f"unknown rearrangement model {species}-{locus}; known: {known}")
    bundled, organism = REARRANGEMENT_MODELS[(species, locus)]
    path = f"{prefix}.{name}.cost.tsv"
    write_cost_table(path, load_bundled(bundled, organism=organism))
    return path


def _scores(name, symbols):
    """The table in its similarity orientation -- the only one Karlin-Altschul applies to."""
    import numpy as np

    from ..match.geometry import REARRANGEMENT_PREFIX, _substitution_costs
    from ..match.rearrangement import log_odds

    if name.startswith(REARRANGEMENT_PREFIX):
        from vdjtools.model import load_bundled

        from ..match.geometry import REARRANGEMENT_MODELS

        species, _, locus = name[len(REARRANGEMENT_PREFIX):].partition("-")
        if (species, locus) not in REARRANGEMENT_MODELS:
            known = ", ".join(f"{s}-{l}" for s, l in sorted(REARRANGEMENT_MODELS))
            raise ValueError(f"unknown rearrangement model {species}-{locus}; known: {known}")
        name, organism = REARRANGEMENT_MODELS[(species, locus)]
        return log_odds(load_bundled(name, organism=organism))[0]
    if name in ("blosum62", "pam250", "mj", "vdjam"):
        from seqtree import SubstitutionMatrix

        from ..match.scoring import load_vdjam

        table = (load_vdjam() if name == "vdjam"
                 else getattr(SubstitutionMatrix, {"mj": "structural"}.get(name, name))())
        return np.array([[table.similarity(a, b) for b in symbols] for a in symbols], float)
    # A cost table has no intrinsic zero, so report the similarity it implies, max cost minus
    # cost. That is the orientation in which a positive expected score is the defect.
    from ..match.geometry import amino_acids

    full = amino_acids()
    keep = [full.index(a) for a in symbols]
    cost = _substitution_costs("full", name).astype(float)[np.ix_(keep, keep)]
    return cost.max() - cost
