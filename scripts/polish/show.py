"""Show a flagged stretch: the specimen's two alleles, the column consensus of
all 1,792 records, a few nearest records, and per-base read evidence.

Usage: python show.py <pilot_dir> <alignments_dir> <spec> <locus> <col_start> <col_end> [pad]
"""
import gzip
import sys
from collections import Counter
from pathlib import Path

P, A, spec, locus = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
c0, c1 = int(sys.argv[5]), int(sys.argv[6])
pad = int(sys.argv[7]) if len(sys.argv) > 7 else 15
lo, hi = max(1, c0 - pad), c1 + pad

recs = {}
name = None
with gzip.open(A / f"{locus}.fasta.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            name = line[1:].split()[0]
            recs[name] = []
        else:
            recs[name].append(line.strip())
recs = {k: "".join(v)[lo - 1:hi] for k, v in recs.items()}
cons = "".join(Counter(r[i] for r in recs.values() if r[i] not in "-N?").most_common(1)[0][0]
               if any(r[i] not in "-N?" for r in recs.values()) else "-" for i in range(hi - lo + 1))
mine = [f"{spec}_seq1", f"{spec}_seq2"]


def dist(a, b):
    return sum(x != y for x, y in zip(a, b) if x not in "-N" and y not in "-N")


others = sorted((k for k in recs if not k.startswith(spec + "_") and recs[k].strip("-N")),
                key=lambda k: dist(recs[k], recs[mine[0]]))[:6]
mark = "".join("^" if c0 <= lo + i <= c1 else " " for i in range(hi - lo + 1))
print(f"{locus} columns {lo}-{hi} (flagged {c0}-{c1})")
print(f"{'consensus':16s} {cons}")
for k in mine:
    diff = "".join(b if b != c else "." for b, c in zip(recs[k], cons))
    print(f"{k:16s} {diff}")
for k in others:
    diff = "".join(b if b != c else "." for b, c in zip(recs[k], cons))
    print(f"{k:16s} {diff}")
print(f"{'':16s} {mark}")

for a in ("1", "2"):
    print(f"\nreads vs {spec}_seq{a} (col pos orig depth A C G T del ins clip)")
    with gzip.open(P / "evidence" / f"{spec}.seq{a}.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            v = line.split("\t")
            if v[0] == locus and c0 - 3 <= int(v[3]) <= c1 + 3:
                print("  " + " ".join(v[3:]).rstrip())
