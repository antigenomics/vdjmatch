# 2026-12-03  Build the IMGT-aligned V-region amino-acid table the alpha:beta interface
# term needs. The shipped vloops table keeps CDR1/CDR2/CDR2.5 only; the measured TRA-TRB
# contact pairs sit at FR1/FR2/FR3 positions (IMGT 1-10, 43-51, 69-72, 101, 103), so the
# aligned residue at an arbitrary IMGT position has to come from the reference directly.
# Input: IMGT V-QUEST reference directory, IMGT-gapped nucleotide V-REGION fasta.
import csv
import hashlib
import sys
from pathlib import Path

REF = Path(sys.argv[1])
OUT = Path(sys.argv[2])
POSITIONS = 104  # fixed width on the loop-aligned frame, prior to locus shifting
SPECIES = {"human": "Homo_sapiens", "mouse": "Mus_musculus"}
CODONS = {}
for b1 in "tcag":
    for b2 in "tcag":
        for b3 in "tcag":
            CODONS[b1 + b2 + b3] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[
                len(CODONS)]


def translate(gapped):
    """One amino acid per IMGT codon; a fully gapped codon is a gap, a partial one unknown."""
    out = []
    for i in range(0, len(gapped) - 2, 3):
        codon = gapped[i:i + 3]
        if codon == "...":
            out.append(".")
        elif "." in codon or codon not in CODONS:
            out.append("X")
        else:
            out.append(CODONS[codon])
    return "".join(out)


rows = []
for species, folder in SPECIES.items():
    for locus in ("TRAV", "TRBV"):
        path = REF / folder / "TR" / f"{locus}.fasta"
        name, seq = None, []
        records = []
        for line in path.read_text().splitlines():
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(seq)))
                name, seq = line, []
            else:
                seq.append(line.strip())
        if name:
            records.append((name, "".join(seq)))
        for header, nt in records:
            f = header[1:].split("|")
            if len(f) < 5 or f[4] != "V-REGION":
                continue
            allele = f[1]
            aa = translate(nt.lower())
            if len(aa) < POSITIONS:
                aa = aa + "." * (POSITIONS - len(aa))
            rows.append((species, locus[:3], allele, aa[:POSITIONS]))

# IMGT alleles repeat across accessions; keep the last, as the vloops table does.
table = {(s, l, a): aa for s, l, a, aa in rows}

# The release's records do not all begin at IMGT position one: mouse TRAV carries one
# leading position the numbering does not count. Rather than assume, read the offset off
# our own aligned loop table, which is built on the same numbering the contact atlas uses.
#: First IMGT position of each aligned loop field. Widths are read off the table
#: itself: mouse TRA carries a 29th aligned position, in CDR2.5.
LOOP_STARTS = (("cdr1", 27), ("cdr2", 56), ("cdr25", 81))
VLOOPS = Path(__file__).resolve().parents[1] / "src/vdjmatch/resources/vloops"
shift = {}
for species in SPECIES:
    want = {}
    with (VLOOPS / f"{species}_v_loops.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            want[r["allele"]] = (r["locus"], r["cdr1"], r["cdr2"], r["cdr25"])
    for locus in ("TRA", "TRB"):
        scores = {}
        for offset in range(-3, 4):
            hit = 0
            for (s, l, a), aa in table.items():
                if s != species or l != locus or a not in want or want[a][0] != locus:
                    continue
                fields = tuple(aa[start - 1 + offset:start - 1 + offset + len(field)]
                               for (_, start), field in zip(LOOP_STARTS, want[a][1:]))
                hit += fields == want[a][1:]
            scores[offset] = hit
        best = max(scores, key=scores.get)
        if not scores[best]:
            raise SystemExit(f"no offset reproduces the shipped {species} {locus} loops")
        shift[(species, locus)] = best
        print(f"offset {species} {locus}: {best} ({scores[best]} alleles agree)")
pad = "." * 8
table = {k: (pad + aa)[8 + shift[(k[0], k[1])]:][:POSITIONS].ljust(POSITIONS, ".")
         for k, aa in table.items()}
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as fh:
    fh.write("species\tlocus\tallele\taligned_v\n")
    for (s, l, a), aa in sorted(table.items()):
        fh.write(f"{s}\t{l}\t{a}\t{aa}\n")
print("alleles", len(table))
for s in SPECIES:
    for l in ("TRA", "TRB"):
        n = sum(1 for k in table if k[0] == s and k[1] == l)
        print(f"  {s} {l}: {n}")
print("sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())
