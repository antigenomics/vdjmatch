"""Exercise the documented CLI with an installed wheel and synthetic inputs."""

import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import sysconfig
from importlib.metadata import distribution, version
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "examples" / "inputs"


def cli(*args, error=None, timeout=60):
    executable = Path(sysconfig.get_path("scripts")) / "vdjmatch"
    result = subprocess.run(
        [str(executable), *map(str, args)], text=True, capture_output=True,
        timeout=timeout, env={k: v for k, v in os.environ.items() if k != "PYTHONPATH"},
    )
    output = result.stdout + result.stderr
    if error is None:
        assert result.returncode == 0, (args, output)
    else:
        assert result.returncode != 0 and error in output, (args, output)
    return output


def rows(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def installed():
    import vdjmatch

    assert sys.prefix != sys.base_prefix, "Use a fresh virtual environment"
    wheel = distribution("vdjmatch")
    assert Path(vdjmatch.__file__).resolve() == Path(
        wheel.locate_file("vdjmatch/__init__.py")
    ).resolve()
    assert wheel.read_text("WHEEL"), "Expected installed wheel metadata"
    # pip records a direct URL for local wheel paths but omits it for index installs.
    direct_url = wheel.read_text("direct_url.json")
    if direct_url is not None:
        origin = json.loads(direct_url)
        assert origin.get("url", "").endswith(".whl") and "archive_info" in origin, origin
    print(
        f"Python {sys.version.split()[0]} | "
        + " | ".join(f"{name} {version(name)}" for name in ("vdjmatch", "seqtree", "vdjtools", "polars")),
        flush=True,
    )


def read_json(path):
    return json.loads(Path(path).read_text())


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def human():
    reference = INPUTS / "reference.tsv"
    command = ("annotate", "--metadata", INPUTS / "samples.tsv", "--vdjdb", reference)
    for count in (1, 2):
        cli(*command, "--threads", count, "-o", f"cohort-{count}")
        manifest = read_json(f"cohort-{count}.manifest.json")
        assert manifest["native_threads"] == count
        assert manifest["reference"]["input_sha256"] == sha256(reference)
    for suffix in ("queries.tsv", "selection.tsv"):
        assert Path(f"cohort-1.{suffix}").read_bytes() == Path(f"cohort-2.{suffix}").read_bytes()

    queries = INPUTS / "cohort" / "sample_a.tsv"
    Path("edit.tsv").write_text(queries.read_text().replace("TRBV19", "TRBV2"))
    for mode in ("soft-v", "no-soft-v"):
        cli("match", "edit.tsv", "--vdjdb", reference, "--locus", "TRB", "--no-evalue",
            "--scope", "1,0,0,1", "--" + mode, "-o", mode)
    assert Path("soft-v.edit.hits.txt").read_bytes() == Path("no-soft-v.edit.hits.txt").read_bytes()
    weighted, plain = (rows(f"{mode}.edit.candidates.txt") for mode in ("soft-v", "no-soft-v"))
    assert len(weighted) == len(plain) == 2
    for a, b in zip(weighted, plain):
        assert math.isclose(float(a["ned_score"]) / float(b["ned_score"]), math.exp(-191 * 1453 / (26 * 400)))
    command = ("annotate", queries, "--vdjdb", reference, "--locus", "TRB", "--threads", 1)
    cli(*command, "-o", "human")
    cli(*command, "--exclude-exact", "-o", "human-masked")
    retained, masked = (rows(f"{name}.selection.tsv") for name in ("human", "human-masked"))
    for table in (retained, masked):
        assert [(row["score_model"], row["selected_epitope"]) for row in table] == [("vdjmatch", "DEMO_A")] * 2
    assert all(float(row["score"]) > 0 for row in retained)
    # The pair-relative VDJAM rule changed this result before the reuse refactor.
    # Allow binary64 library differences while keeping the same-install CLI check exact.
    expected = -0.47744411498048045
    assert all(math.isclose(float(row["score"]), expected, rel_tol=0, abs_tol=2e-15)
               for row in masked)
    queries = Path("deployed-queries.tsv")
    queries.write_text("query_id\tjunction_aa\tv_call\tlocus\n"
                       "0\tCASSIRSSYEQYF\tTRBV19\tTRB\n1\tCASSIRSSYDQYF\tTRBV19\tTRB\n")
    cli("score", queries, "--vdjdb", reference, "--reference-format", "labels",
        "--species", "human", "--locus", "TRB", "--neighborhood", "inverse-rank",
        "--exclude-exact", "--threads", 1, "--output-dir", "deployed")
    assert [row["maximum"] for row in rows("deployed/maxima.tsv")] == [
        row["score"] for row in masked]

    cli("annotate", INPUTS / "paired.tsv", "--vdjdb", reference, "--locus", "paired", "--threads", 1, "-o", "human-pair")
    pair, partial = rows("human-pair.selection.tsv")
    assert pair["selected_epitope"] == "DEMO_A"
    assert partial["score"] == ""
    assert len(rows("human-pair.TRA.selection.tsv")) == 2

    cli("reference-structure", "--vdjdb", reference, "--locus", "TRB",
        "--threads", 1, "--output-prefix", "clusters")
    clusters = rows("clusters.structures.tsv")
    assert {row["epitope"]: (row["components"], float(row["clustered_fraction"]))
            for row in clusters} == {"DEMO_A": ("1", 1.0), "DEMO_B": ("1", 1.0)}


def mouse():
    # Three actual TRA/TRB pairs. Two share a junction pair but have different
    # targets. The other pair is an unambiguous exact query and null fixture.
    ref = ["gene\tcdr3\tv\tj\tspecies\tepitope\tmhc_a\tmhc_b\tmhc_class\tcomplex_id"]
    for i, (alpha, beta, target) in enumerate((
        ("CASAAAAAFF", "CASSRRRRFF", "DEMO_U"),
        ("CASGGGGGFF", "CASSLLLLFF", "DEMO_X"),
        ("CASGGGGGFF", "CASSLLLLFF", "DEMO_Y"),
    ), start=1):
        info = f"MusMusculus\t{target}\tH2-Kb\tB2M\tMHCI\t{i}"
        ref.append(f"TRA\t{alpha}\tTRAV1*01\tTRAJ1*01\t{info}")
        ref.append(f"TRB\t{beta}\tTRBV1*01\tTRBJ1-1*01\t{info}")
    with ZipFile("mouse-reference.zip", "w") as archive:
        archive.writestr("vdjdb.txt", "\n".join(ref) + "\n")

    header = "query_id\tpair_id\tjunction_aa_alpha\tv_alpha\tjunction_aa_beta\tv_beta\n"
    unique = "unique\tunique\tCASAAAAAFF\tTRAV1*01\tCASSRRRRFF\tTRBV1*01\n"
    tie = "tie\ttie\tCASGGGGGFF\tTRAV1*01\tCASSLLLLFF\tTRBV1*01\n"
    partial = "partial\tpartial\tCASAAAAAFF\tTRAV1*01\t\t\n"
    Path("mouse.tsv").write_text(header + unique + tie + partial)
    Path("mouse-null.tsv").write_text(header + unique.replace("unique", "null"))
    options = ("--vdjdb", "mouse-reference.zip", "--species", "mouse", "--locus", "paired", "--threads", 1)

    # No rule options: the null bank has to be scored by the same rule as the queries, and
    # ordinary annotation resolves the deployed one, so naming a rule here is how the bank
    # and the query would come to disagree.
    cli("score", "mouse-null.tsv", *options, "--maxima-only", "--null-source", "synthetic", "--output-dir", "null")
    cli("calibrate-ordered-calls", "null/maxima.tsv", "--target-fpr", ".01", "--confidence", ".95", "--output", "ordered.json")
    recipe = read_json("ordered.json")
    assert recipe["action"] == "abstain_all"
    assert recipe["nulls"] == [{"source": "synthetic", "queries": 1, "calls": 0, "call_rate": 0}]

    args = ("annotate", "mouse.tsv", *options)
    cli(*args, "--score-null-dir", "null", "-o", "mouse-result")
    # One row per query per selected target: the unique query, both equally supported
    # targets of the tied query, and the unsupported one. A tied query is reported, not
    # withheld, and its calibration is a property of the query, so both of its rows carry
    # the same null tail.
    unique_row, first_tie, second_tie, unsupported = rows("mouse-result.selection.tsv")
    assert unique_row["selected_epitope"] == "DEMO_U"
    assert float(unique_row["score"]) == 1.584962500721156
    assert float(unique_row["E_null"]) == 1
    assert unique_row["null_tail_count"] == unique_row["null_queries"] == "1"
    assert [row["selected_epitope"] for row in (first_tie, second_tie)] == ["DEMO_X", "DEMO_Y"]
    for row in (first_tie, second_tie):
        assert row["tied"] == "true" and row["score"] == "" and row["null_queries"] == "1"
        assert row["selection_status"] == "ambiguous" and row["query_id"] == first_tie["query_id"]
    assert unsupported["score"] == unsupported["selected_epitope"] == ""
    for chain in ("TRA", "TRB"):
        assert rows(f"mouse-result.{chain}.selection.tsv")[0]["selected_epitope"] == "DEMO_U"

    cli(*args, "--exclude-exact", "-o", "mouse-masked")
    assert rows("mouse-masked.selection.tsv")[0]["score"] == ""
    cli(*args, "--exclude-exact", "--score-null-dir", "null", "-o", "mismatched", error="exact-hit policy")

    from seqtree.gapblock import RankedNeighborhood
    assert callable(RankedNeighborhood.reduce)
    Path("mouse-ranked.tsv").write_text(header + unique + tie)
    for count in (1, 2):
        cli("score", "mouse-ranked.tsv", *options[:-1], count, "--neighborhood", "inverse-rank",
            "--maxima-only", "--output-dir", f"ranked-{count}")
    assert Path("ranked-1/maxima.tsv").read_bytes() == Path("ranked-2/maxima.tsv").read_bytes()
    ranked_unique, ranked_tie = rows("ranked-1/maxima.tsv")
    assert "DEMO_U" in ranked_unique["target"]
    assert ranked_tie["tied"] == "true" and ranked_tie["score"] == ""

    # Hiding the declared peptide is `--exclude-exact` here and `reference-calls
    # --leave-epitope-out` for a full leave-peptide-out replay; `score` carried a third
    # spelling of it, which went with the kernel ladder in 1.6.0.
    cli("score", "mouse-null.tsv", *options, "--exclude-exact", "--maxima-only",
        "--output-dir", "masked-null")
    [masked_null] = rows("masked-null/maxima.tsv")
    assert masked_null["score"] == ""


def repertoire_and_errors():
    header = "junction_aa\tv_call\tj_call\tlocus\tduplicate_count\n"
    Path("sample.tsv").write_text(header + "CASSF\tTRBV2\tTRBJ1-1\tTRB\t3\n")
    Path("samples.tsv").write_text("sample_id\tpath\nS0\tsample.tsv\n")
    Path("control.tsv").write_text("junction_aa\tv\tj\toccurrences\nCASSF\tTRBV2\tTRBJ1-1\t100\n")
    Path("reference.tsv").write_text(
        "cdr3\tgene\tv\tj\tspecies\tepitope\tmhc_a\tmhc_b\tmhc_class\n"
        "CASSF\tTRB\tTRBV2\tTRBJ1-1\tHomoSapiens\tDEMO_A\tHLA-A*02:01\tB2M\tMHCI\n"
    )
    cli("bet", "samples.tsv", "--vdjdb", "reference.tsv", "--control", "control.tsv",
        "--pgen-mismatches", 0, "--mock-replicates", 200, "--seed", 7, "--threads", 1, "--output-prefix", "enrichment")
    [result] = rows("enrichment.summary.tsv")
    assert (result["matched_records"], result["matched_reads"]) == ("1", "3")
    import polars as pl

    assert pl.read_parquet("enrichment.mocks.parquet").height == 200

    Path("bare-cdr3.tsv").write_text("locus\tv_call\tcdr3_aa\nTRB\tTRBV19\tASSIRSSYEQY\n")
    cli("annotate", "bare-cdr3.tsv", "--vdjdb", "reference.tsv", "--threads", 1,
        "-o", "bad-input", error="junction_aa")
    cli("reference-coverage", "--vdjdb", "reference.tsv", "--threads", 1, "--locus", "TRB",
        "--geometry", "levenshtein", "--output-prefix", "coverage", error="vdjmatch[diagnostics]")


def latest():
    cli("match", INPUTS / "database_queries.tsv", "--cache", "reference-inputs", "--threads", 2,
        "--species", "HomoSapiens", "--locus", "TRB", "--fresh-reference", "--scope", "0,0,0,0", "--no-evalue",
        "-o", "acquired", timeout=360)
    [receipt] = Path("reference-inputs").glob("github/*/release.json")
    release = read_json(receipt)
    assert sha256(receipt.with_name("release.zip")) == release["sha256"]
    assert release["tag"] and release["source"] == "github"
    print(f"Acquired VDJdb {release['tag']} | SHA256 {release['sha256']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch-latest", action="store_true", help="also acquire the public VDJdb release")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="vdjmatch-wheel-") as workdir:
        os.chdir(workdir)
        installed()
        score_help = cli("score", "--help")
        for retired in ("--calibrated-distance", "kernel-odds", "transfer-12", "transfer-1", "rank-decision"):
            assert retired not in score_help, retired
        assert "annotate" in cli("--help")
        human()
        mouse()
        repertoire_and_errors()
        if args.fetch_latest:
            latest()
    print("Installed-wheel smoke passed", flush=True)


if __name__ == "__main__":
    main()
