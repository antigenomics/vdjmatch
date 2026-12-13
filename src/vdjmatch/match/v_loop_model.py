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
    aliases,exact_targets=_v_allele_aliases(model)
    values=pl.Series(calls,dtype=pl.String)
    unique=values.drop_nulls().unique()
    resolved=[]
    for raw in unique:
        token=raw.strip()
        exact=token if '*' in token else token+'*01'
        candidates={exact_targets[exact]} if exact in model else aliases.get(token,set())
        target=next(iter(candidates)) if len(candidates)==1 else None
        resolved.append(target if target is not None and (locus is None or model[target]['locus']==locus) else None)
    return values.replace_strict(unique,pl.Series(resolved,dtype=pl.String),default=None,return_dtype=pl.String)



def impute_reference_v_alleles(calls, model, *, locus, cdr_loops=('cdr1', 'cdr2', 'cdr25'), impute=True):
    """Fixed-population loop templates; preserve raw keys and flag every fallback.

    Use the first complete co-locus template in lexical order for unresolved
    calls. This fixed model choice cannot change when queries or mocks change.
    No target labels enter.
    """
    import polars as pl
    if not impute:
        alleles = resolve_v_alleles(calls, model, locus=locus)
        return alleles, pl.repeat(False, len(alleles), eager=True).alias('v_geometry_imputed')
    complete = {a: row for a, row in model.items() if row['locus'] == locus and all(
        row[loop].replace('.', '') and set(row[loop].replace('.', '')) <= set('ACDEFGHIKLMNPQRSTVWY')
        for loop in cdr_loops)}
    alleles = resolve_v_alleles(calls, complete, locus=locus)
    missing = alleles.is_null().rename('v_geometry_imputed')
    if missing.any():
        if not complete:
            raise ValueError('no complete co-locus V-loop template for reference imputation')
        alleles = alleles.fill_null(min(complete))
    return alleles, missing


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
