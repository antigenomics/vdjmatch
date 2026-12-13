# Bundled scoring resources

## Specificity scoring

The default scorer reads the 400 empirical similarities in `vdjam.txt` from
`legacy-java` tag `1.3.1`, originally in `src/main/resources/`. It forms
`s(a,a) + s(b,b) − 2s(a,b)` from the source similarities `s` for residues
`a` and `b`, then charges each cysteine exchange the maximum penalty. The
junction scorer keeps float64 precision. The edit index rounds these penalties.

The three aggregate tables in `junction-prior/` parameterize pair-relative VDJAM
for human and mouse TRA and TRB. They derive from the four annotated nucleotide
pools in [AIRR Control](https://huggingface.co/datasets/isalgo/airr_control/tree/6aa39f9).
The score manifest records the SHA-256 of each table. These parameters contain
codon and origin counts, without individual clonotypes or generation probabilities.

The `auto` position profile for TRB uses `trimming/position_significance.tsv`
with the first allele per human V gene in `trimming/human_vj_retention.tsv`.
Mouse TRB uses positional informativeness alone. The catalogue scorer supplies
no J call for this profile.

The allele-specific IMGT alignments in `vloops/` include CDR1, CDR2 and HV4.
See [loop provenance](vloops/provenance.json) and the [license](vloops/LICENSE).
The default `cdr12-fmu` geometry uses CDR1, CDR2 and MHC-facing positions
outside these loops. The edit search's soft V term uses CDR1, CDR2 and HV4.
Both use BLOSUM62 on aligned templates, scaled to the junction substitution
ceiling. Integer replay has its own substitution and region settings.

[Contact provenance](contacts/provenance.json) records the TCRen atlas
revision and digests. The aligned V table was built by VDJmatch's
`scripts/build_imgt_aligned_v.py` from the V-QUEST reference used for that atlas.
Forty of the 348 mouse loop alleles have no matching aligned V row. Gaps
in those framework positions contribute zero distance.

## Historical replay

The same legacy Java release supplied `score_coef.txt` (four complementary
log-log fits by species and locus) and `segm_score.txt` (pairwise segment
and CDR scores). The frozen fit uses a sequence similarity adjustment
`S(q,r) − max(S(q,q),S(r,r))` for query `q` and reference `r`.
The two human gene tables under `vgene/` support historical gene-family
similarity calculations.
