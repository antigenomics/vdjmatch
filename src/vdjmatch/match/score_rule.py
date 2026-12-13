"""How a scoring run is configured, in one place, for every path that scores a receptor.

The rule used to exist twice: once in the ordinary search path and once in the
fixed-rectangle comparison, each assembling the same call to
:func:`~vdjmatch.match.geometry.distance_matrix` from its own arguments. Two copies of a
rule are two rules, and the measured one was not always the shipped one -- a component
could reach one path and not the other, and a number could be quoted from a path a user
cannot run.

The geometry itself stays in :mod:`vdjmatch.match.geometry`. What lives here is which
chains carry a shaped junction term, what the profiles are, and whether the paired
interface term applies.
"""

#: One maximal substitution in the deployed VDJAM table. A graded table such as
#: ``vdjam`` puts the same substitution at 1,453, so a distance is only comparable with a
#: published cutoff once it is expressed in this unit.
DEPLOYED_UNIT = 4

POSITION_WEIGHTINGS = ("uniform", "ndn", "auto")


def deployed_scale(context):
    """The factor that puts a context's distances into the deployed unit."""
    return DEPLOYED_UNIT / context["distance_units"][0]


def junction_shaping(position_weighting, species, loci):
    """Per chain: does this locus carry an NDN-shaped junction weight?

    ``"uniform"`` shapes nothing and ``"ndn"`` shapes every chain. ``"auto"`` reads the
    recombination model through :func:`~vdjmatch.match.regions.shapes_the_junction`: a
    locus that recombines through a D segment carries two independent non-templated
    inserts flanking a templated segment where a VJ locus carries one contiguous insert,
    so the model says which is which rather than the caller naming a chain.
    """
    if position_weighting not in POSITION_WEIGHTINGS:
        raise ValueError("position weighting must be " + ", ".join(POSITION_WEIGHTINGS))
    if position_weighting == "auto":
        from .regions import shapes_the_junction

        return [bool(shapes_the_junction(locus, species)) for locus in loci]
    return [position_weighting == "ndn"] * len(loci)


def ndn_profiles(junctions, v_calls, locus):
    """One :func:`~vdjmatch.match.regions.ndn_weights` row per junction.

    The J call is unknown on a scored rectangle, so the J-side retention falls back to
    flat and the V-side still shapes the profile.
    """
    from .regions import ndn_weights

    return [ndn_weights(len(junction), v, None, locus)
            for junction, v in zip(junctions, v_calls)]


def loci_for(chains):
    """``"ab"`` is alpha then beta, in the order the paired geometry expects them."""
    return ["TRA" if chain == "a" else "TRB" for chain in chains]


def profiles_or_flat(shaped, junctions, v_calls, locus):
    """Profiles for a shaped chain, and one ``None`` per row for a chain that is not."""
    return ndn_profiles(junctions, v_calls, locus) if shaped else [None] * len(junctions)


def block_extras(shaped, chains, *, query=None, reference=None, reference_weights=None,
                 interface_weight=0.0):
    """The geometry keyword arguments a shaped junction and a paired interface need.

    ``query`` and ``reference`` are per-chain profile lists already resolved by
    :func:`profiles_or_flat`; either may be omitted where that side is supplied elsewhere.
    ``reference_weights`` is the same reference side already trimmed, for a caller that
    searches one reference set in several query blocks.
    The interface term is a property of two chains together, so it is *absent* on a single
    chain rather than approximated there.
    """
    extras = {}
    if len(chains) == 2 and interface_weight:
        extras["interface_weight"] = interface_weight
    if not any(shaped):
        return extras
    query_names = (["query_profiles"],
                   ["query_profiles_alpha", "query_profiles_beta"])[len(chains) - 1]
    reference_names = (["reference_profiles"],
                       ["reference_profiles_alpha", "reference_profiles_beta"])[len(chains) - 1]
    weight_names = (["reference_weights"],
                    ["reference_weights_alpha", "reference_weights_beta"])[len(chains) - 1]
    for names, profiles in ((query_names, query), (reference_names, reference),
                            (weight_names, reference_weights)):
        if profiles is None:
            continue
        for name, profile in zip(names, profiles, strict=True):
            extras[name] = profile
    return extras


# V-loop correction used by fixed rectangles without measured contact weights,
# including mock-panel replays.
REGION_WEIGHTS = {"cdr1": 1 + 1 / 256, "cdr2": 3 / 4 + 1 / 256, "cdr25": 3 / 2 + 1 / 256}


def _regional_corrections(context, locus):
    """Adjust a comparator's V-loop distances for the fixed-target rectangle.

    The rectangle uses per-loop coefficients or, for a unit-weighted comparator,
    the difference introduced by measured contact weights. Ordinary catalogue
    searches use the selected native V-region table directly.
    """
    from ..config import V_REGION_COPIES
    from .geometry import _v_loop_groups

    alleles = context["tables"][locus][0]
    if context.get("contact_partner"):
        weights = context["contact_weights"][locus]
        shaped, indices = _v_loop_groups(alleles.tolist(), context["model"],
                                         context["costs"], column_weights=weights)
        flat, flat_indices = _v_loop_groups(alleles.tolist(), context["model"],
                                            context["costs"])
        if not (indices == flat_indices).all():
            raise AssertionError("weighted and unit V-loop tables disagree on allele order")
        difference = shaped.astype(float) - flat.astype(float)
        return alleles, difference[indices[:, None], indices]
    correction = 0
    for region, weight in REGION_WEIGHTS.items():
        if region == "cdr25" and not V_REGION_COPIES[context["v_regions"]][1]:
            continue
        partial = {gene: {name: entry[name] if name == region else "" for name in REGION_WEIGHTS}
                   for gene, entry in context["model"].items()}
        distance, indices = _v_loop_groups(alleles.tolist(), partial, context["costs"])
        correction = correction + (weight - 1) * distance[indices[:, None], indices]
    return alleles, correction
