"""The scoring rule as command-line options, declared once and meant the same everywhere.

Every verb that compares receptors -- ``dist``, ``score``, ``best``, ``bet``, ``cluster``
-- takes this one group. A rule is therefore stated the same way whichever verb a script
reaches for, lands in the same place in every run receipt, and is resolved by the same
:mod:`vdjmatch.match.score_rule`. A script can pin the rule once in a shell variable and
pass it to each command unchanged, which is what keeps a pipeline's stages comparable.
"""

#: ``rearrangement`` is not a file. It is resolved per run to the log-odds table of the
#: recombination model that actually generated the receptors being compared --
#: ``rearrangement-<species>-<locus>`` -- so human TRB and mouse TRA are scored by their own
#: priors rather than by one table standing in for both. It is the only entry here whose
#: value depends on ``--species`` and ``--locus``; every other name is a fixed table.
TABLES = ("clipped", "blosum62", "vdjam", "minmax", "mj", "rearrangement")
REGIONS = ("cdr12plus", "cdr12", "double-cdr12", "cdr12plus-mhc", "cdr12-fmu")
WEIGHTINGS = ("uniform", "ndn", "auto")

#: The rule the benchmarks are reported on, and from 1.5.0 the shipped default. It is the
#: rule every number in the manuscript was measured with, so an ordinary annotation and a
#: benchmark lane now compare receptors the same way without the caller restating it. The
#: three names are measured choices, not tuned ones: `vdjam` is the published
#: rearrangement-derived table, which unlike the older `clipped` default admits a
#: Karlin-Altschul scale; `cdr12-fmu` is the IMGT decomposition with the framework
#: positions the contact atlas measures against MHC and no CDR2.5 pseudo-loop; `auto`
#: shapes the junction term by the non-templated share where the recombination model says
#: the locus carries a D segment, and leaves it flat where it does not.
DEFAULT_RULE = {"matrix": "vdjam", "regions": "cdr12-fmu", "weighting": "auto"}


def add_rule_options(parser, *, default_regions=None):
    """Attach the scoring-rule group to one subcommand's parser."""
    group = parser.add_argument_group(
        "scoring rule",
        "How receptors are compared. Identical options on every comparing verb.")
    group.add_argument("--score-matrix", choices=TABLES, default=None,
                       help=f"Substitution table (default: {DEFAULT_RULE['matrix']}). The deployed 'clipped' table is not a "
                            "log-odds matrix and admits no Karlin-Altschul scale; 'vdjam', "
                            "the published rearrangement-derived table, does, and so does "
                            "'rearrangement', which is read from this run's own species and "
                            "locus model rather than from a shipped file. Changing the table "
                            "changes the distance unit, which the margins and caps track.")
    group.add_argument("--score-regions", choices=REGIONS,
                       default=default_regions or DEFAULT_RULE["regions"],
                       help="Germline regions the score covers. 'cdr12-fmu' is the IMGT "
                            "decomposition with no CDR2.5 pseudo-loop: CDR1, CDR2 and "
                            "F_mu, the framework positions measured against MHC.")
    group.add_argument("--score-position-weighting", choices=WEIGHTINGS,
                       default=DEFAULT_RULE["weighting"],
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


def resolve_matrix(matrix, species, locus):
    """``rearrangement`` -> the table of this run's own model; every other name unchanged.

    The pair is a property of the receptors being compared -- which recombination model
    produced them -- and never of an epitope, a benchmark or an outcome, so this is the
    routing the 30 November preset rule allows and not a selection. A locus the bundled
    models do not cover raises here rather than silently scoring mouse with a human prior.
    """
    if matrix != "rearrangement":
        return matrix
    from ..match.geometry import REARRANGEMENT_MODELS
    if (species, locus) not in REARRANGEMENT_MODELS:
        known = ", ".join(f"{s} {l}" for s, l in sorted(REARRANGEMENT_MODELS))
        raise ValueError(
            f"--score-matrix rearrangement reads the recombination model of the receptors "
            f"being compared, and none is bundled for {species} {locus}; bundled: {known}. "
            f"For paired receptors resolve it per chain, or name a fixed table instead")
    return f"rearrangement-{species}-{locus}"


def rule_from_args(args):
    """The declared rule, as the keywords the geometry and the receipt both take."""
    return {
        "matrix": resolve_matrix(getattr(args, "score_matrix", None),
                                 getattr(args, "species", None),
                                 getattr(args, "locus", None)),
        "v_regions": getattr(args, "score_regions", None),
        "position_weighting": getattr(args, "score_position_weighting", "uniform"),
        "mhc_class": getattr(args, "score_mhc_class", None),
        "interface_weight": getattr(args, "score_interface_weight", 0.0),
    }
