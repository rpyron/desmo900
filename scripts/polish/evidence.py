"""Per-position read evidence for one specimen allele.

Combines samtools mpileup (base counts at BQ/MQ>=20, overlapping mates counted
once) with clip boundaries from the BAM. Writes
evidence/<spec>.seq<a>.tsv.gz with one row per ungapped reference position,
keyed back to the alignment column.

Usage: python evidence.py <work_dir> <spec> <allele>
"""
import gzip
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

P, spec, a = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
ref = P / "refs" / f"{spec}.seq{a}.fa"
bam = P / "maps" / f"{spec}.seq{a}.bam"
out = P / "evidence" / f"{spec}.seq{a}.tsv.gz"

# Column map for this allele.
colmap = {}
with gzip.open(P / "refs" / f"{spec}.colmap.tsv.gz", "rt") as fh:
    next(fh)
    for line in fh:
        locus, al, pos, col, base = line.rstrip("\n").split("\t")
        if al == a:
            colmap[locus, int(pos)] = int(col)

# Clip boundaries: position where a read's soft clip begins (1-based ref pos
# of the first unaligned-but-would-be base, attributed to the adjacent aligned
# base). Only clips of >=5 bases count.
clips = defaultdict(int)
cig = re.compile(r"(\d+)([MIDNSHP=X])")
view = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE, text=True)
for line in view.stdout:
    f = line.split("\t", 6)
    locus, start, cigar = f[2], int(f[3]), f[5]
    ops = cig.findall(cigar)
    reflen = sum(int(n) for n, o in ops if o in "MDN=X")
    if ops[0][1] == "S" and int(ops[0][0]) >= 5:
        clips[locus, start] += 1
    if ops[-1][1] == "S" and int(ops[-1][0]) >= 5:
        clips[locus, start + reflen - 1] += 1
view.wait()

mp = subprocess.Popen(
    ["samtools", "mpileup", "-a", "-A", "-B", "-Q", "20", "-q", "20", "-d", "0",
     "--ff", "UNMAP,SECONDARY,QCFAIL,DUP", "-f", str(ref), str(bam)],
    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
indel = re.compile(r"[+-](\d+)")
with gzip.open(out, "wt") as o:
    o.write("locus\tallele\tpos\tcolumn\tref\tdepth\tA\tC\tG\tT\tdel\tins\tclip\n")
    for line in mp.stdout:
        locus, pos, rb, _, s = line.split("\t")[:5]
        pos, rb = int(pos), rb.upper()
        n = {"A": 0, "C": 0, "G": 0, "T": 0, "*": 0}
        ins = 0
        i = 0
        while i < len(s):
            c = s[i]
            if c == "^":
                i += 2
                continue
            if c in "+-":
                m = indel.match(s, i)
                k = int(m.group(1))
                if c == "+":
                    ins += 1
                i = m.end() + k
                continue
            if c in ".,":
                if rb in n:
                    n[rb] += 1
            elif c.upper() in n:
                n[c.upper()] += 1
            i += 1
        depth = sum(n.values())
        o.write(f"{locus}\t{a}\t{pos}\t{colmap[locus, pos]}\t{rb}\t{depth}\t"
                f"{n['A']}\t{n['C']}\t{n['G']}\t{n['T']}\t{n['*']}\t{ins}\t{clips[locus, pos]}\n")
mp.wait()
print(f"{spec} seq{a}: evidence written to {out}")
