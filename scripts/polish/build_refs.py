"""Build per-allele references for pilot specimens from the merged alignments.

For each specimen writes refs/<spec>.seq1.fa and refs/<spec>.seq2.fa (one
contig per locus, ungapped) and refs/<spec>.colmap.tsv.gz mapping every
ungapped position back to its alignment column.

Usage: python build_refs.py <alignments_dir> <specimens.tsv> <out_dir>
"""
import gzip
import sys
from pathlib import Path

aln_dir, spec_file, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
specs = [l.split("\t")[0] for l in spec_file.read_text().splitlines() if l.strip()]
wanted = {f"{s}_seq{a}": (s, a) for s in specs for a in (1, 2)}


def read_fasta(path):
    name, seq = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name:
        yield name, "".join(seq)


loci = sorted((p.name.split(".")[0] for p in aln_dir.glob("L*.fasta.gz")), key=lambda x: int(x[1:]))
fa = {(s, a): open(out / f"{s}.seq{a}.fa", "w") for s in specs for a in (1, 2)}
cm = {s: gzip.open(out / f"{s}.colmap.tsv.gz", "wt") for s in specs}
for h in cm.values():
    h.write("locus\tallele\tpos\tcolumn\tbase\n")
empty = 0
for locus in loci:
    for name, seq in read_fasta(aln_dir / f"{locus}.fasta.gz"):
        if name not in wanted:
            continue
        s, a = wanted[name]
        ungapped = []
        for col, b in enumerate(seq, 1):
            if b not in "-?":
                ungapped.append(b.upper())
                cm[s].write(f"{locus}\t{a}\t{len(ungapped)}\t{col}\t{b.upper()}\n")
        if not ungapped or set(ungapped) <= {"N"}:
            empty += 1
            continue
        fa[s, a].write(f">{locus}\n{''.join(ungapped)}\n")
for h in list(fa.values()) + list(cm.values()):
    h.close()
print(f"{len(loci)} loci, {len(specs)} specimens, {empty} empty allele records skipped")
