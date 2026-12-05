"""Check the historical codon-step retrieval costs by independent enumeration of the standard code.

Run with the supplementary retrieval-costs.tsv as the single argument.
"""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isclose
from pathlib import Path


def audit(table):
    # NCBI translation table 1 in TCAG cartesian-product order, including three stops.
    amino_acids = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    code = dict(zip(product("TCAG", repeat=3), amino_acids, strict=True))
    sense = {codon: aa for codon, aa in code.items() if aa != "*"}
    sizes = Counter(sense.values())
    edges = Counter()
    for c, d in combinations(sense, 2):
        if sum(x != y for x, y in zip(c, d)) == 1 and sense[c] != sense[d]:
            edges[tuple(sorted((sense[c], sense[d])))] += 1
    # Each edge can be traversed in either direction. A codon has nine possible base changes.
    pairs = list(combinations(sorted(sizes), 2))
    similarity = {}
    for a, b in pairs:
        forward = Fraction(edges[a, b], 9 * sizes[a])
        reverse = Fraction(edges[a, b], 9 * sizes[b])
        similarity[a, b] = (forward + reverse) / 2
    maximum = max(similarity.values())
    costs = {pair: maximum - value for pair, value in similarity.items()}
    with table.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    keys = [(r["aa1"], r["aa2"]) for r in rows]
    if len(keys) != 400 or set(keys) != set(product(sizes, repeat=2)):
        raise ValueError("the exported table must contain each of the 400 directed pairs exactly once")
    for row, (a, b) in zip(rows, keys, strict=True):
        expected = 0 if a == b else costs[tuple(sorted((a, b)))]
        if not isclose(float(row["vdjamr"]), float(expected), rel_tol=0, abs_tol=1e-15):
            raise ValueError(f"{a}/{b}: observed {row['vdjamr']}, expected {expected}")
    print("cost\tunordered_off_diagonal_pairs")
    for cost, count in sorted(Counter(costs.values()).items()):
        print(f"{cost}\t{count}")
    zero_cost = [f"{a}/{b}" for (a, b), cost in costs.items() if cost == 0]
    print("zero-cost substitutions:", ", ".join(zero_cost))
    print("codon pairs differing by one base and encoding different amino acids:", sum(edges.values()))
    print("amino-acid pairs accessible by one base change:", len(edges), "of", len(pairs))
    print("directed cells verified, including the identity diagonal:", len(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("retrieval_costs", type=Path)
    audit(parser.parse_args().retrieval_costs)
