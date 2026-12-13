---
name: vdjmatch
description: Use for VDJmatch analysis of human or mouse TCRs, including VDJdb or custom reference annotation, receptor neighborhoods, clustering, sample coverage, repertoire enrichment and manuscript replay.
---

# VDJmatch

Choose the output the user needs before choosing the command. Check
`vdjmatch --version` and the installed command's help. The neighborhood
API and `summarize` require a checkout or release that includes them.

| Question | Entry point | Unit of the result |
| --- | --- | --- |
| Which peptide–MHC targets have support? | `vdjmatch annotate` or `annotate_repertoires` | Selection per query and receptor view |
| Which supplied labels match? | `vdjmatch match` or `Annotator.from_labels` | Fixed-scope hits |
| Which receptors are nearby? | `vdjmatch dist` or `receptor_distances` | Directed query–reference links |
| How much of each sample was selected? | `vdjmatch summarize` or `summarize_neighborhoods` | Union of matched rows per query group and sample |
| Which receptors form dense groups? | `vdjmatch cluster` | Cluster members. Left join to the roster to recover noise |
| Is the repertoire enriched? | `repertoire-exact` and `repertoire-report` | Observed endpoint against matched mock panels |

For [calibration, clustering, repertoire inference and paper replay](references/advanced-workflows.md),
check the relevant contract before changing a reference, graph or denominator.

## Prepare the population

- Prefer AIRR `junction_aa` with both anchors. Check producer conventions for
  legacy `cdr3` or `cdr3_aa`. A sequence lacking the initial cysteine cannot
  serve as an anchored junction. Never invent flanking residues.
- Preserve allele calls, sample identity and original row IDs. Link TRA and
  TRB using an observed pair identifier. Do not select one of several
  chains silently. For wide pairs use `junction_aa_alpha`, `junction_aa_beta`,
  `v_call_alpha` and `v_call_beta`.
- Keep the entire query population in one batched search. Use `threads=0`
  for allocated CPUs or honor a smaller user budget. Avoid per-row workers.
  Use VDJtools for standard repertoire ingestion and summaries.

## Annotate a repertoire

`vdjmatch annotate airr.tsv --vdjdb reference.zip -o annotation` uses an
explicit archive. Omit `--vdjdb` to fetch the package's pinned release.
Custom VDJdb tables need receptor species, chain, junction, V gene and
peptide–MHC labels. For simple junction–label rows use `match` with
`--reference-format labels`. See the [input guide](../../docs/how-to.rst).

Use `--species` for the receptor organism. Restricting antigen species,
peptide or MHC changes the competition. For a calibrated search, keep the
matched reference and filter the resulting calls. Ordinary annotation
retains exact hits. Keep ties, missing partners and unsupported rows visible.
Inspect `v_fallback_a` and `v_fallback_b` when V calls were inferred.
Ranked evidence alone gives no binding probability.

## Find neighbors and measure coverage

For nearest other rows within one table, omit the reference and use
`--exclude-self --nearest 1`. Other rows with the same junction remain
eligible and all boundary ties survive. To measure coverage within a
specified radius, retain **all** links inside it. Ask for the intended
distance limit if none was provided. Nearest-only links answer a different
question. The CLI streams results but still evaluates the distance plane in blocks.

For example, find exact-distance links to a sample collection and count
each selected row once within each panel. Use fresh output paths.

```sh
vdjmatch dist panel.tsv --reference samples.tsv --id-col query_id \
  --reference-id-col receptor_id --radius 0 --output links.tsv
vdjmatch summarize --edges links.tsv --queries panel.tsv --reference samples.tsv \
  --id-col query_id --reference-id-col receptor_id --group-col panel \
  --sample-col sample_id --count-col duplicate_count --output coverage.tsv
```

IDs must be unique across each complete input. Pass the original tables
with the same axis IDs to both steps. When using row positions keep the
order unchanged. For one-table searches with named IDs, pass that table
twice to `summarize` and specify **both** ID options.

Omit `--count-col` for unit row weights. A sample with no matches still
contributes its entire denominator. Zero total weight gives a null
fraction. Overlapping panels can count the same receptor separately.
Omit `--group-col` for their union. Check that matched counts never exceed
sample totals. See the [worked example](../../docs/distances.rst) and
[paired mouse panel](../../examples/paired_neighbors.ipynb).
