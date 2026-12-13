"""The scoring rule as command-line options, declared once and meant the same everywhere.

Commands that construct receptor distances, including ``dist`` and ``score``, share this group. A rule is therefore stated the same way whichever verb a script
reaches for, lands in the same place in every run receipt, and is resolved by the same
:func:`vdjmatch.runner.scoring.resolve_scoring_rule`. A script can pin the rule once in a shell variable and
pass it to each command unchanged, which is what keeps a pipeline's stages comparable.
"""

from ..config import DEFAULT_RULE, V_REGION_COPIES, resolve_matrix as resolve_matrix

#: ``rearrangement`` is not a file. It is resolved per run to the log-odds table of the
#: recombination model that actually generated the receptors being compared --
#: ``rearrangement-<species>-<locus>`` -- so human TRB and mouse TRA are scored by their own
#: priors rather than by one table standing in for both. It is the only entry here whose
#: value depends on ``--species`` and ``--locus``; every other name is a fixed table.
GERMLINE_HELP = (
    "Germline distances are precomputed once per run from bundled IMGT alignments. "
    "The default VDJAM rule scales templated BLOSUM62 to the junction ceiling. "
    "The default cdr12-fmu covers CDR1, CDR2 and MHC-facing framework positions. "
    "Use --score-regions cdr12plus for CDR1, CDR2 and HV4 (CDR2.5).")
TABLES = ("vdjam", "rearrangement")
WEIGHTINGS = ("uniform", "ndn", "auto")

def add_rule_options(parser, *, default_regions=None):
    """Attach the scoring-rule group to one subcommand's parser."""
    group = parser.add_argument_group(
        "scoring rule",
        "How receptors are compared. Identical options on every comparing verb.")
    group.add_argument("--score-matrix", choices=TABLES, default=None,
                       help=f"Substitution table (default: {DEFAULT_RULE['matrix']}). The 2018 "
                            "'vdjam' table gives empirical log odds for substitutions in "
                            "same-antigen CDR3 groups. 'rearrangement' derives log odds from "
                            "this run's species and locus model. Changing the table "
                            "changes the distance unit, which the margins and caps track.")
    group.add_argument("--score-regions", choices=tuple(V_REGION_COPIES),
                       default=default_regions or DEFAULT_RULE["regions"],
                       help="Germline regions the score covers. 'cdr12-fmu' is the IMGT "
                            "decomposition with no CDR2.5 pseudo-loop: CDR1, CDR2 and "
                            "F_mu, the framework positions measured against MHC.")
    group.add_argument("--score-position-weighting", choices=WEIGHTINGS,
                       default=DEFAULT_RULE["weighting"],
                       help="Shape the junction term by the non-templated share of each "
                            "position times its informativeness. 'auto' applies it where "
                            "the locus carries a D segment. ndn uses profiles, unlike evidence with fixed ARDA flank weights.")
    group.add_argument("--score-mhc-class", choices=("MHCI", "MHCII"), default=None,
                       help="Use contact weights measured for this MHC class. By default, pool both classes.")
    group.add_argument("--score-interface-weight", type=float, default=0.0,
                       help="Weight of the measured alpha-beta contact term. A property of "
                            "two chains together, so it is absent on a single chain rather "
                            "than approximated there.")
    return group
