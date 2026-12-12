"""The scoring rule as command-line options, declared once and meant the same everywhere.

Every verb that compares receptors -- ``dist``, ``score``, ``best``, ``bet``, ``cluster``
-- takes this one group. A rule is therefore stated the same way whichever verb a script
reaches for, lands in the same place in every run receipt, and is resolved by the same
:mod:`vdjmatch.match.score_rule`. A script can pin the rule once in a shell variable and
pass it to each command unchanged, which is what keeps a pipeline's stages comparable.
"""

from ..config import V_REGION_COPIES

#: ``rearrangement`` is not a file. It is resolved per run to the log-odds table of the
#: recombination model that actually generated the receptors being compared --
#: ``rearrangement-<species>-<locus>`` -- so human TRB and mouse TRA are scored by their own
#: priors rather than by one table standing in for both. It is the only entry here whose
#: value depends on ``--species`` and ``--locus``; every other name is a fixed table.
TABLES = ("vdjam", "rearrangement")
WEIGHTINGS = ("uniform", "ndn", "auto")

#: The benchmark alignment rule, the default for score and dist since 1.5.0.
#: `vdjam` is the 2018 empirical log-odds table for substitutions in same-antigen CDR3
#: groups. Its raw similarity scores admit a Karlin-Altschul scale on the pinned
#: reference. `cdr12-fmu` is the IMGT decomposition with the framework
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
                            "the recombination model says the locus carries a D segment.")
    group.add_argument("--score-mhc-class", choices=("MHCI", "MHCII"), default=None,
                       help="Use contact weights measured for this MHC class. By default, pool both classes.")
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
