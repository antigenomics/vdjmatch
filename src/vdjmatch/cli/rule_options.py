"""The scoring rule as command-line options, declared once and meant the same everywhere.

Every verb that compares receptors -- ``dist``, ``score``, ``best``, ``bet``, ``cluster``
-- takes this one group. A rule is therefore stated the same way whichever verb a script
reaches for, lands in the same place in every run receipt, and is resolved by the same
:mod:`vdjmatch.match.score_rule`. A script can pin the rule once in a shell variable and
pass it to each command unchanged, which is what keeps a pipeline's stages comparable.
"""

TABLES = ("clipped", "blosum62", "vdjam", "minmax", "mj")
REGIONS = ("cdr12plus", "cdr12", "double-cdr12", "cdr12plus-mhc", "cdr12-fmu")
WEIGHTINGS = ("uniform", "ndn", "auto")


def add_rule_options(parser, *, default_regions=None):
    """Attach the scoring-rule group to one subcommand's parser."""
    group = parser.add_argument_group(
        "scoring rule",
        "How receptors are compared. Identical options on every comparing verb.")
    group.add_argument("--score-matrix", choices=TABLES, default=None,
                       help="Substitution table. The deployed 'clipped' table is not a "
                            "log-odds matrix and admits no Karlin-Altschul scale; 'vdjam', "
                            "the rearrangement-derived table, does. Changing the table "
                            "changes the distance unit, which the margins and caps track.")
    group.add_argument("--score-regions", choices=REGIONS, default=default_regions,
                       help="Germline regions the score covers. 'cdr12-fmu' is the IMGT "
                            "decomposition with no CDR2.5 pseudo-loop: CDR1, CDR2 and "
                            "F_mu, the framework positions measured against MHC.")
    group.add_argument("--score-position-weighting", choices=WEIGHTINGS, default="uniform",
                       help="Shape the junction term by the non-templated share of each "
                            "position times its informativeness. 'auto' applies it where "
                            "the recombination model says the locus carries a D segment.")
    group.add_argument("--score-mhc-class", choices=("MHCI", "MHCII"), default=None,
                       help="Restrict the measured contact weights to one MHC class. The "
                            "atlas measures HV4 (IMGT 81-86) as class-dependent, and the "
                            "direction flips with the locus -- human TRA puts 7.49%% of its "
                            "MHC-facing contacts there on class I against 2.54%% on class "
                            "II, while mouse TRA runs the other way, 2.73%% against 8.50%% "
                            "-- so pooling averages strata that disagree. Unset pools them, "
                            "which is what every result before 4 December 2026 did.")
    group.add_argument("--score-interface-weight", type=float, default=0.0,
                       help="Weight of the measured alpha-beta contact term. A property of "
                            "two chains together, so it is absent on a single chain rather "
                            "than approximated there.")
    return group


def rule_from_args(args):
    """The declared rule, as the keywords the geometry and the receipt both take."""
    return {
        "matrix": getattr(args, "score_matrix", None),
        "v_regions": getattr(args, "score_regions", None),
        "position_weighting": getattr(args, "score_position_weighting", "uniform"),
        "mhc_class": getattr(args, "score_mhc_class", None),
        "interface_weight": getattr(args, "score_interface_weight", 0.0),
    }
