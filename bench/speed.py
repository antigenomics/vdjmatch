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
import tempfile
import subprocess
import sys
import time
from pathlib import Path

RULE = ["--score-matrix", "vdjam", "--score-regions", "cdr12-fmu",
        "--score-position-weighting", "auto"]


def measure(command, env=None):
    """Collect per-command resource usage without inheriting earlier RSS peaks."""
    started = time.monotonic()
    with tempfile.TemporaryFile() as log, subprocess.Popen(
        command, stdout=log, stderr=subprocess.STDOUT,
        env=None if env is None else dict(os.environ, **env),
    ) as process:
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
        wall = time.monotonic() - started
        if process.returncode:
            log.seek(0)
            return None, log.read().decode(errors="replace").strip().splitlines()[-1:], None
    cpu = usage.ru_utime + usage.ru_stime
    peak = usage.ru_maxrss / (1 << 20 if sys.platform == "darwin" else 1 << 10)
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
    parser.add_argument("--only", nargs="+", choices=("background", "score", "annotate", "cohort", "dist", "cluster"), help="verbs to measure (default: all)")
    a = parser.parse_args(argv)

    from vdjtools.cores import kernel_threads

    if not 0 < a.sizes[0] < a.sizes[1] or a.threads < 0:
        parser.error("sizes must be positive and increasing, threads non-negative")
    threads = kernel_threads(a.threads)
    a.work.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(dir=a.work, prefix="run-"))
    a.output.parent.mkdir(parents=True, exist_ok=True)

    release = a.vdjdb
    if release is None and a.only != ["background"]:
        from vdjmatch import db

        release = db.fetch_latest(pin=db.reference_tag())

    rows = []

    def record(verb, size, command, *, needed_by=()):
        if a.only and verb not in a.only:
            if set(a.only).intersection(needed_by):
                subprocess.run(command, check=True)
            return
        wall, cpu, peak = measure(command)
        if wall is None:
            print(f"{verb:<16} n={size:<6} not measured: {' '.join(cpu)[:90]}", flush=True)
            return None
        rows.append(dict(verb=verb, size=size, wall_s=wall, cpu_s=cpu,
                         peak_rss_mib=peak, threads=threads if "--threads" in command else None,
                         ms_per_item=1000 * wall / size))
        print(f"{verb:<16} n={size:<6} {wall:7.2f} s wall  {cpu:8.2f} s cpu  "
              f"{peak:7.0f} MiB  {1000 * wall / size:8.2f} ms/item", flush=True)
        return rows[-1]

    for size in a.sizes:
        bank = work / f"bank-{size}"
        record("background", size,
               vdjmatch("background", "--species", "human", "--locus", "TRB",
                        "--seed", "20260722", "-n", size,
                        "--from-control", a.control, "--output-dir", bank), needed_by=("score", "annotate"))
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
                        "--output", cohort), needed_by=("dist", "cluster"))
        if cohort.exists():
            with cohort.open() as handle:
                count = sum(1 for _ in csv.DictReader(handle, delimiter="\t"))
            if not count:
                continue
            edges = work / f"edges-{size}.tsv"
            # ``cohort`` names its columns by chain; ``dist`` reads the bare AIRR
            # spellings, which is the pairing the analysis stage uses too.
            record("dist", count,
                   vdjmatch("dist", cohort, "--reference", cohort, "--species", "human",
                            "--locus", "TRB", "--radius", 48,
                            "--junction-col", "junction_aa_beta", "--v-col", "v_call_beta",
                            "--id-col", "receptor_id", "--reference-id-col", "receptor_id",
                            *RULE, "--threads", threads, "--output", edges), needed_by=("cluster",))
            if edges.exists():
                record("cluster", count,
                       vdjmatch("cluster", "--edges", edges, "--population", cohort,
                                "--min-points", 4, "--search-radius", 48,
                                "--junction-col", "junction_aa_beta",
                                "--geometry", "raw", "--output", work / f"cluster-{size}.tsv"))

    if not rows:
        raise SystemExit("no measurements succeeded")
    with a.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nwrote {a.output}\n")
    print(f"{'verb':<16}{'fixed s':>10}{'marginal ms/item':>20}{'fixed share at max n':>24}")
    for verb in dict.fromkeys(row["verb"] for row in rows):
        at = {row["size"]: row["wall_s"] for row in rows if row["verb"] == verb}
        if len(at) != 2:
            continue
        small, large = sorted(at)
        marginal = (at[large] - at[small]) / (large - small)
        fixed = at[small] - marginal * small
        print(f"{verb:<16}{fixed:>10.2f}{1000 * marginal:>20.2f}"
              f"{max(0.0, fixed) / at[large]:>23.0%}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
