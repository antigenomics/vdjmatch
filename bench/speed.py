#!/usr/bin/env python
"""Where the time goes in the vdjmatch CLI.  # 2026-12-11

An analysis is a sequence of CLI calls, so "the analysis takes an hour" is always a
statement about some verb and some input size. This measures each verb a user actually
runs, at two input sizes, and splits the wall time into the part that does not depend on
the input and the part that does:

    wall(n) = fixed + marginal * n

Two sizes give both. The split is the whole point: a verb whose cost is nearly all
``fixed`` is paying for loading a reference or importing a library and will not get faster
by sampling less, while a verb whose cost is nearly all ``marginal`` is doing per-item work
and is where batching or vectorising pays. Reporting only a single total hides which of the
two you are looking at, which is how a 70-minute pass gets planned as a 3-minute one.

Writes one TSV, one row per (verb, size), with wall seconds, summed process-tree CPU
seconds, peak RSS and the implied per-item cost. Run:

    python bench/speed.py --output bench/out/speed.tsv

Nothing here is a scientific result; it is synthetic or background input and it recomputes
no benchmark. Inputs are built fresh on every run.
"""
from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

RULE = ["--score-matrix", "vdjam", "--score-regions", "cdr12-fmu",
        "--score-position-weighting", "auto"]


def measure(command, env=None):
    """Wall seconds, summed process-tree CPU seconds and peak RSS in MB."""
    import resource

    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    done = subprocess.run(command, capture_output=True, text=True,
                          env=None if env is None else dict(os.environ, **env))
    wall = time.monotonic() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = ((after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime))
    # macOS reports maxrss in bytes, Linux in kilobytes.
    scale = 1 << 20 if sys.platform == "darwin" else 1 << 10
    peak = after.ru_maxrss / scale
    if done.returncode:
        # An audit reports what it could not measure and keeps going: one verb whose
        # inputs do not suit a size is not a reason to lose the other measurements.
        return None, (done.stderr or done.stdout or "").strip().splitlines()[-1:], None
    return wall, cpu, peak


#: The installed console script, so the measurement is of what a user runs.
EXECUTABLE = str(Path(sys.executable).with_name("vdjmatch"))


def vdjmatch(*arguments):
    return [EXECUTABLE, *map(str, arguments)]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("bench/out/speed.tsv"))
    parser.add_argument("--work", type=Path, default=Path("bench/out/speed-work"))
    parser.add_argument("--vdjdb", type=Path, help="release archive; default is the fetched one")
    parser.add_argument("--control", type=Path,
                        default=Path.home() / "hf/airr_control/vdjdb-web-control/HomoSapiens.TRB.txt.gz")
    parser.add_argument("--threads", type=int, default=0, help="0 reads the machine")
    parser.add_argument("--sizes", type=int, nargs=2, default=(100, 400),
                        help="two query counts; the pair is what splits fixed from marginal")
    parser.add_argument("--only", nargs="*", help="verbs to measure (default: all)")
    a = parser.parse_args(argv)

    from vdjtools.cores import kernel_threads

    threads = a.threads or kernel_threads()
    work = a.work
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    a.output.parent.mkdir(parents=True, exist_ok=True)

    release = a.vdjdb
    if release is None:
        # The fetched release archive: a downloaded, digest-verified input, never a
        # computed result.
        from vdjmatch.db.cache import cache_dir

        archives = sorted(cache_dir().glob("github/*/release.zip"))
        if not archives:
            raise SystemExit("no fetched release; run `vdjmatch update` or pass --vdjdb")
        release = archives[-1]

    rows = []

    def record(verb, size, command, env=None):
        if a.only and verb not in a.only:
            return None
        wall, cpu, peak = measure(command, env)
        if wall is None:
            print(f"{verb:<16} n={size:<6} not measured: {' '.join(cpu)[:90]}", flush=True)
            return None
        rows.append(dict(verb=verb, size=size, wall_s=round(wall, 3), cpu_s=round(cpu, 3),
                         peak_rss_mb=round(peak, 1), threads=threads,
                         ms_per_item=round(1000 * wall / size, 3)))
        print(f"{verb:<16} n={size:<6} {wall:7.2f} s wall  {cpu:8.2f} s cpu  "
              f"{peak:7.0f} MB  {1000 * wall / size:8.2f} ms/item", flush=True)
        return rows[-1]

    for size in a.sizes:
        bank = work / f"bank-{size}"
        record("background", size,
               vdjmatch("background", "--species", "human", "--locus", "TRB",
                        "--seed", "20260722", "-n", size,
                        "--from-control", a.control, "--output-dir", bank))
        if not bank.exists():   # --only skipped it, but later verbs need the queries
            subprocess.run(vdjmatch("background", "--species", "human", "--locus", "TRB",
                                    "--seed", "20260722", "-n", size,
                                    "--from-control", a.control, "--output-dir", bank),
                           check=True, capture_output=True)
        queries = bank / "queries.tsv"

        record("score", size,
               vdjmatch("score", queries, "--vdjdb", release, "--species", "human",
                        "--locus", "TRB", "--neighborhood", "inverse-rank", *RULE,
                        "--maxima-only", "--null-source", "control",
                        "--threads", threads, "--output-dir", work / f"score-{size}"))
        record("annotate", size,
               vdjmatch("annotate", queries, "--vdjdb", release, "--locus", "TRB",
                        "--threads", threads, "-o", work / f"annotate-{size}"))
        cohort = work / f"cohort-{size}.tsv"
        record("cohort", size,
               vdjmatch("cohort", "--vdjdb", release, "--species", "human", "--locus", "TRB",
                        "--min-records", 30, "--balanced-cap", max(2, size // 20),
                        "--output", cohort))
        if cohort.exists():
            edges = work / f"edges-{size}.tsv"
            # ``cohort`` names its columns by chain; ``dist`` reads the bare AIRR
            # spellings, which is the pairing the analysis stage uses too.
            record("dist", size,
                   vdjmatch("dist", cohort, "--reference", cohort, "--species", "human",
                            "--locus", "TRB", "--radius", 48,
                            "--junction-col", "junction_aa_beta", "--v-col", "v_call_beta",
                            "--id-col", "receptor_id", "--reference-id-col", "receptor_id",
                            *RULE, "--output", edges))
            if edges.exists():
                record("cluster", size,
                       vdjmatch("cluster", "--edges", edges, "--population", cohort,
                                "--min-points", 4, "--search-radius", 48,
                                "--junction-col", "junction_aa_beta",
                                "--geometry", "raw", "--output", work / f"cluster-{size}.tsv"))

    with a.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nwrote {a.output}\n")
    small, large = a.sizes
    print(f"{'verb':<16}{'fixed s':>10}{'marginal ms/item':>20}{'fixed share at n=' + str(large):>24}")
    for verb in dict.fromkeys(row["verb"] for row in rows):
        at = {row["size"]: row["wall_s"] for row in rows if row["verb"] == verb}
        if small not in at or large not in at:
            continue
        marginal = (at[large] - at[small]) / (large - small)
        fixed = at[small] - marginal * small
        print(f"{verb:<16}{fixed:>10.2f}{1000 * marginal:>20.2f}"
              f"{max(0.0, fixed) / at[large]:>23.0%}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
