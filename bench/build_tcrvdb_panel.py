"""Build the public, label-free TCRvdb panel (dataset_5) for the airr_benchmark mirror.

2026-12-02. The TCRvdb assay readout is access-restricted: the validated /
non-validated calls, and every statistic they derive from (log2 fold change,
p-value, adjusted p-value), stay private. The receptor sequences and their
identifiers do not. This builds a panel carrying **only sequences, gene calls,
identifiers and target context** -- no outcome column of any kind.

Source of record is the definitive internal construct list,
`2026-immrep26-kaggle/immrep26/test.csv`: 2,636 genuinely paired constructs over
eight epitopes, each with a stable `tcr_id`.

Author calls cover five epitopes (GIL, GLC, NLV, TTD, YLQ; 2,034 constructs) in
the author-call table named by $TCRVDB_AUTHOR_CALLS. The remaining three
epitopes (CIN 243, LLW 229, LTD 130; **602** constructs) have no author-released
calls and are covered by our own reproduction, which is still being refined. None
of those calls are written here or published.

    python bench/build_tcrvdb_panel.py [--check]
"""
import argparse
import csv
import gzip
import os
import io
from pathlib import Path

# Input locations are overridable, and the author-call table is named only by an
# environment variable: it is an embargoed file and this repository is public.
KAGGLE = Path(os.environ.get("TCRVDB_PROJECT", Path.home() / "vcs/projects/2026-immrep26-kaggle"))
SOURCE = Path(os.environ.get("TCRVDB_CONSTRUCTS", KAGGLE / "immrep26/test.csv"))
AUTHOR_CALLS = Path(os.environ["TCRVDB_AUTHOR_CALLS"]) if "TCRVDB_AUTHOR_CALLS" in os.environ else None
OUT = Path(os.environ.get("TCRVDB_OUT", Path.home() / "hf/airr_benchmark/vdjmatch"))

# Receptor definition, identifier and target context only. Any column that could
# carry or proxy the assay outcome is deliberately absent.
COLS = ["tcr_id", "species", "cdr3_alpha", "v_alpha", "j_alpha",
        "cdr3_beta", "v_beta", "j_beta", "epitope", "mhc_class", "mhc_a", "mhc_b"]
FORBIDDEN = {"binder", "pos", "neg", "ambiguous", "padj", "pvalue", "p_value",
             "log2fc", "log2foldchange", "score", "label", "call", "vdjdb_score"}


def rows():
    for r in csv.DictReader(SOURCE.open()):
        hla = r["hla_long"] or r["hla_short"]
        yield {
            "tcr_id": r["tcr_id"], "species": "human",
            "cdr3_alpha": r["cdr3_alpha_aa"], "v_alpha": r["TRAV_IMGT"], "j_alpha": r["TRAJ_IMGT"],
            "cdr3_beta": r["cdr3_beta_aa"], "v_beta": r["TRBV_IMGT"], "j_beta": r["TRBJ_IMGT"],
            "epitope": r["epitope_aa"], "mhc_class": "MHCI",
            "mhc_a": f"HLA-{hla}" if not hla.startswith("HLA-") else hla, "mhc_b": "B2M",
        }


def write_tsv(path, header, records):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=header, delimiter="\t", lineterminator="\n",
                       extrasaction="raise")
    w.writeheader()
    for rec in records:
        w.writerow(rec)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as gz:
        gz.write(buf.getvalue().encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify only, write nothing")
    args = parser.parse_args()

    data = list(rows())
    assert len(data) == 2636, len(data)
    assert len({r["tcr_id"] for r in data}) == len(data), "tcr_id must be unique"
    assert all(r["cdr3_alpha"] and r["cdr3_beta"] for r in data), "every construct is paired"
    leaked = FORBIDDEN & set(COLS)
    assert not leaked, f"outcome column would be published: {leaked}"

    # The three epitopes with no author-released calls must still be present as
    # sequences; it is only their calls that are withheld.
    if AUTHOR_CALLS is None:
        print("TCRVDB_AUTHOR_CALLS not set: skipping the author-coverage assertion")
    else:
        with_calls = {r["epitope_aa"] for r in csv.DictReader(AUTHOR_CALLS.open())}
        held = sorted({r["epitope"] for r in data} - with_calls)
        n_held = sum(1 for r in data if r["epitope"] in held)
        print(f"epitopes without author calls: {held} -> {n_held} constructs")
        assert n_held == 602, n_held

    if args.check:
        print("check only, nothing written")
        return

    write_tsv(OUT / "dataset_5.tsv.gz", COLS, data)
    # AIRR reshape: one row per chain, linked by clone_id, no labels.
    airr_cols = ["clone_id", "junction_aa", "v_call", "j_call", "species",
                 "epitope", "mhc_class", "mhc_a", "mhc_b"]

    def chain(rec, which):
        return {"clone_id": rec["tcr_id"], "junction_aa": rec[f"cdr3_{which}"],
                "v_call": rec[f"v_{which}"], "j_call": rec[f"j_{which}"],
                **{k: rec[k] for k in ("species", "epitope", "mhc_class", "mhc_a", "mhc_b")}}

    write_tsv(OUT / "airr/dataset_5_paired_TRA.tsv.gz", airr_cols, [chain(r, "alpha") for r in data])
    write_tsv(OUT / "airr/dataset_5_paired_TRB.tsv.gz", airr_cols, [chain(r, "beta") for r in data])
    both = [c for r in data for c in (chain(r, "alpha"), chain(r, "beta"))]
    write_tsv(OUT / "airr/dataset_5_paired.tsv.gz", airr_cols, both)
    print(f"wrote dataset_5 ({len(data)} constructs) and AIRR splits, label-free")


if __name__ == "__main__":
    main()
