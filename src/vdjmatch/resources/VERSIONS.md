# Bundled resources

Provenance of the scoring resources carried over from the legacy Java vdjmatch
(`legacy-java` branch, tag `1.3.1`). These are the v1 ("vdjam-2018") defaults; the
manuscript re-derives segment/chain-specific matrices ("vdjam-2026") that drop in here
without code changes.

| File | Origin | Format | Use |
|------|--------|--------|-----|
| `vdjam.txt` | legacy `src/main/resources/vdjam.txt` | TSV `aa.1 aa.2 score` (similarity) | TCR CDR3 substitution similarity → `seqtree.SubstitutionMatrix.from_similarity` |
| `score_coef.txt` | legacy `src/main/resources/score_coef.txt` | TSV per (species, gene, fun) | cloglog GLM coefficients over S(V),S(CDR1),S(CDR2),S(J),S(CDR3),indels |
| `segm_score.txt` | legacy `src/main/resources/segm_score.txt` | TSV V/J + CDR1/CDR2 pairwise scores | segment similarity terms S(V), S(J) |

`vdjam.txt` similarity → penalty follows seqtree's convention `pen(a,b)=s_aa+s_bb−2·s_ab`,
the residue-level Gram transform. This is distinct from the legacy SM2
sequence-alignment score `S(q,r)−max(S(q,q),S(r,r))`; the two conventions must not
be substituted when reproducing the original fitted score.

## Junction context

The three aggregate tables in `junction-prior/` parameterize pair-relative VDJAM
for human and mouse TRA and TRB. They derive from the four annotated nucleotide
pools in [AIRR Control](https://huggingface.co/datasets/isalgo/airr_control/tree/6aa39f9).
The score manifest records the SHA-256 of each table. These parameters contain
codon and origin counts, without individual clonotypes or generation probabilities.
