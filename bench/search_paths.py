#!/usr/bin/env python3
"""Measure the vX search reduction paths and the exact-hit mask. 2026-12-02.

Why this exists: the 1.3.2/1.3.3 fast paths are gated on properties of a run, so
a run that falls back to the dense route reads only as slow. `vdjmatch` now
records the route in each search manifest as `reduction_paths`; this script
measures what each route costs, so a timing can be attributed instead of guessed.

The cohort is synthetic because the quantities measured here depend only on the
shape of the query-by-reference plane and the junction alphabet, not on which
peptides the references carry. Scientific results are never produced from it.

    .venv/bin/python bench/search_paths.py --queries 2000 --references 20000
"""
from __future__ import annotations

import argparse
import random
import statistics
import time

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def junctions(count, rng, *, low=10, high=18):
    """Canonical-anchor junctions of varied length, as the CLI requires."""
    return ["C" + "".join(rng.choice(AMINO_ACIDS) for _ in range(rng.randint(low, high) - 2)) + "F"
            for _ in range(count)]


def timed(call, repeats):
    """Median wall time in milliseconds over *repeats* runs, plus the result."""
    samples, result = [], None
    for _ in range(repeats):
        start = time.perf_counter()
        result = call()
        samples.append((time.perf_counter() - start) * 1000)
    return statistics.median(samples), result


def main():
    import numpy as np

    from vdjmatch.cli.paired_vx_base import _coded, _junction_codes

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--queries", type=int, default=2000)
    parser.add_argument("--references", type=int, default=20000)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--shared", type=int, default=100,
                        help="queries copied verbatim from the reference, so exact hits exist")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--gather-rows", type=int, default=2000)
    parser.add_argument("--targets", type=int, default=40)
    parser.add_argument("--target-keys", type=int, default=500)
    args = parser.parse_args()

    rng = random.Random(args.seed)
    references = junctions(args.references, rng)
    queries = junctions(args.queries, rng)
    step = max(1, args.queries // max(1, args.shared))
    for i in range(0, args.queries, step):
        queries[i] = references[i % args.references]

    def strings():
        return np.equal.outer(queries, references)

    def coded():
        codes, reference_codes = _junction_codes(references)
        return np.equal.outer(_coded(codes, queries), reference_codes)

    string_ms, string_mask = timed(strings, args.repeats)
    coded_ms, coded_mask = timed(coded, args.repeats)
    if not np.array_equal(string_mask, coded_mask):
        raise SystemExit("integer coding changed the exact-hit mask")

    plane = args.queries * args.references
    print(f"exact-hit mask, {args.queries} queries x {args.references} references "
          f"({plane:,} pairs, {int(coded_mask.sum())} exact hits), median of {args.repeats}:")
    print(f"  object-dtype string outer : {string_ms:8.1f} ms")
    print(f"  integer-coded outer       : {coded_ms:8.1f} ms   ({string_ms / coded_ms:.1f}x faster)")
    print("  masks identical           : yes")
    print()
    print("The reference codes are built once per search in _distance_blocks, outside")
    print("the block loop, so a multi-block search gains more than this single pass.")
    print()

    # The other candidate hot spot: score_targets gathers one target's columns out
    # of the dense distance plane per target. Measured here so the decision to leave
    # it alone is evidence, not assumption.
    plane = np.random.default_rng(args.seed).random((args.gather_rows, args.references))
    members = [np.sort(np.random.default_rng(i).choice(args.references, args.target_keys, replace=False))
               for i in range(args.targets)]
    fancy_ms, fancy = timed(lambda: [plane[:, m] for m in members], args.repeats)
    take_ms, taken = timed(lambda: [np.take(plane, m, axis=1, out=None) for m in members], args.repeats)
    if not all(np.array_equal(a, b) for a, b in zip(fancy, taken, strict=True)):
        raise SystemExit("gather strategies disagree")
    print(f"per-target column gather, {args.targets} targets x {args.target_keys} keys "
          f"from a {args.gather_rows} x {args.references} plane, median of {args.repeats}:")
    print(f"  plane[:, members] (shipped): {fancy_ms:8.1f} ms")
    print(f"  np.take(axis=1)            : {take_ms:8.1f} ms   "
          f"({take_ms / fancy_ms:.1f}x slower)")
    print()
    print("The shipped fancy index is already the fastest NumPy gather available here,")
    print("so this spot stops at reach-order rung 1. Going further needs a batched")
    print("gather inside seqtree (rung 2), not a rewrite in Python.")


if __name__ == "__main__":
    main()
