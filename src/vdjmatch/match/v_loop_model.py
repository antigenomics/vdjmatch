"""Aligned V-loop templates and allele resolution."""

import csv
from importlib import resources


def load_v_loops(species='human'):
    """Bundled, source-pinned aligned loop templates keyed by exact allele."""
    if species not in ('human','mouse','rhesus'):
        raise ValueError('species must be human, mouse or rhesus')
    path=resources.files('vdjmatch.resources')/'vloops'/f'{species}_v_loops.tsv'
    with path.open() as f:
        return {r['allele']:r for r in csv.DictReader(f,delimiter='\t')}


def resolve_v_alleles(calls, model, *, locus=None):
    """Resolve exact/model-proven co-locus spellings, preserving callers' raw calls.

    Omitted allele means *01. Only a unique modeled co-locus gene can supply an
    omitted /DV suffix or slash, or an underscore in place of /DV;
    no gene-family prefix or first comma call is chosen.
    Unknown alleles, missing inputs, cross-locus calls and ambiguous aliases are null.
    Mouse -DV and /DV spellings merge only when their aligned templates agree.
    """
    import polars as pl
    values = pl.Series(calls, dtype=pl.String)
    unique = values.drop_nulls().unique()
    lookup = _v_allele_lookup(model)
    resolved = [lookup.get(raw.strip()) for raw in unique]
    if locus is not None:
        resolved = [g if g and model[g]["locus"] == locus else None for g in resolved]
    return values.replace_strict(unique,pl.Series(resolved,dtype=pl.String),default=None,return_dtype=pl.String)



def resolve_with_fallback(calls, model, *, locus, junctions, species):
    """Keep exact calls, then use a same-gene template or ARDA's locus-specific proposal.

    Return the chosen template, fallback flag and number of tied, modelled ARDA proposals.
    Zero proposals means no ARDA proposal was used.
    """
    import polars as pl

    raw = pl.Series(calls, dtype=pl.String).str.strip_chars().str.to_uppercase()
    alleles = resolve_v_alleles(raw, model, locus=locus)
    fallback = alleles.is_null()
    counts = pl.repeat(0, len(raw), dtype=pl.UInt32, eager=True)
    if not alleles.null_count():
        return alleles, fallback & alleles.is_not_null(), counts

    by_gene = {}
    for allele in sorted(model):
        if locus is None or model[allele]["locus"] == locus:
            by_gene.setdefault(allele.split("*")[0], allele)
    # Apply the same model-proven /DV spelling rules to an absent allele.
    for token, allele in _v_allele_lookup(model).items():
        if "*" not in token and allele and (locus is None or model[allele]["locus"] == locus):
            by_gene.setdefault(token, allele)
    ambiguous = raw.fill_null("").str.contains(r"[,;|+]|\*.*\*|/TR[ABGD]V")
    gene = raw.set(ambiguous, None).str.split("*").list.first()
    same = gene.replace_strict(by_gene, default=None, return_dtype=pl.String)
    alleles = alleles.fill_null(same)
    if not alleles.null_count() or junctions is None or locus is None:
        return alleles, fallback & alleles.is_not_null(), counts

    seq = pl.Series(junctions, dtype=pl.String).str.strip_chars().str.to_uppercase()
    # Do not silently override an explicit cross-locus or ambiguous call.
    supplied = raw.fill_null("")
    foreign = supplied.str.contains(r"^(?:TR[ABGD]|IG[HKL])V") & ~supplied.str.starts_with(locus + "V")
    # VDJdb explicitly assigns some TRDV calls to TRA junctions. Keep the
    # declared chain and use its junction fallback when no template exists.
    if locus == "TRA":
        foreign &= ~supplied.str.starts_with("TRDV")
    missing = alleles.is_null() & ~ambiguous & ~foreign
    missing &= seq.str.contains(r"^C[ACDEFGHIKLMNPQRSTVWY]{4,}$").fill_null(False)
    if missing.any():
        from arda.cdr3fix import guess_alleles, load_anchors

        anchors = load_anchors(species)
        proposals = {}
        for junction in seq.filter(missing).unique():
            candidates = guess_alleles(junction, "V", locus, anchors, min_gain=0, organism=species)
            supported = [a for a in candidates if a in model and model[a]["locus"] == locus]
            if supported:
                proposals[junction] = supported
        if proposals:
            keys = seq.set(~missing, None)
            guesses = keys.replace_strict({k: v[0] for k, v in proposals.items()}, default=None, return_dtype=pl.String)
            counts = keys.replace_strict({k: len(v) for k, v in proposals.items()}, default=0, return_dtype=pl.UInt32)
            alleles = alleles.fill_null(guesses)
    return alleles, fallback & alleles.is_not_null(), counts


def impute_reference_v_alleles(calls, model, *, locus, cdr_loops=('cdr1', 'cdr2', 'cdr25'),
                               impute=True, junctions=None, species="human"):
    """Resolve complete loop templates for replay, retaining original keys and flags."""
    import polars as pl
    if not impute:
        alleles = resolve_v_alleles(calls, model, locus=locus)
        return alleles, pl.repeat(False, len(alleles), eager=True).alias('v_geometry_imputed')
    complete = {a: row for a, row in model.items() if row['locus'] == locus and all(
        row[loop].replace('.', '') and set(row[loop].replace('.', '')) <= set('ACDEFGHIKLMNPQRSTVWY')
        for loop in cdr_loops)}
    if not complete and len(calls):
        raise ValueError('no complete co-locus V-loop template for reference imputation')
    alleles, imputed, _ = resolve_with_fallback(calls, complete, locus=locus, junctions=junctions, species=species)
    return alleles, imputed.alias('v_geometry_imputed')


def with_v_keys(frame, model, species, locus, *, seq="cdr3", v="v", allele="_allele",
                flag="v_geometry_imputed", key="_v_key"):
    """Share modeled loops without collapsing distinct unresolved V calls into one search key."""
    import polars as pl

    alleles, imputed = impute_reference_v_alleles(frame[v], model, locus=locus,
                                                  junctions=frame[seq], species=species)
    original = pl.struct(pl.col(v).alias("v")).struct.json_encode()
    return frame.with_columns(alleles.alias(allele), imputed.alias(flag),
                              pl.when(imputed).then(original).otherwise(alleles).alias(key))


def _v_allele_aliases(model):
    """Model-proven spelling map; independent of query/reference populations."""
    aliases={};exact_targets={}
    for key,meta in model.items():
        gene,allele=key.split('*')
        canonical=gene.replace('-DV','/DV')+'*'+allele
        if canonical not in model or any(meta[c]!=model[canonical][c] for c in ('locus','cdr1','cdr2','cdr25')):
            canonical=key
        exact_targets[key]=canonical
        forms={gene}
        if '/DV' in canonical:
            full=canonical.split('*')[0]
            forms.update([full,full.replace('/DV','_DV'),full.replace('/',''),full.split('/DV')[0]])
        for form in forms:
            tokens=[form+'*'+allele]+([form] if allele=='01' else [])
            for token in tokens:
                aliases.setdefault(token,set()).add(canonical)
    return aliases,exact_targets


def _v_allele_lookup(model):
    aliases,exact_targets=_v_allele_aliases(model)
    tokens=set(aliases)|set(exact_targets)
    lookup={}
    for token in tokens:
        exact=token if '*' in token else token+'*01'
        candidates={exact_targets[exact]} if exact in model else aliases.get(token,set())
        lookup[token]=next(iter(candidates)) if len(candidates)==1 else None
    return lookup


def _resolved_v_calls(calls,model,v_loop_distances=None,*,locus=None):
    if v_loop_distances is None or 'resolved_calls' not in v_loop_distances:
        return resolve_v_alleles(calls,model,locus=locus).to_list()
    lookup=v_loop_distances['resolved_calls']
    genes=[lookup.get(v.strip()) if isinstance(v,str) else None for v in calls]
    if locus is not None:
        genes=[g if g is not None and model[g]['locus']==locus else None for g in genes]
    return genes
