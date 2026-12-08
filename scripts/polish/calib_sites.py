"""Checks 1 and 2: allele balance at known heterozygous sites and the noise
ceiling at homozygous sites, from the per-allele evidence tables.

Known SNP heterozygote: both originals are A/C/G/T, differ, and each base is
confirmed in its own mapping. Reported per mapping:
  ref_frac   fraction of fragments carrying the mapped allele's own base
             (what the screen sees; reference bias pushes it up)
  minor_frac pooled minor fraction, (b_minor)/(b1+b2) summed over both maps
Known indel heterozygote: one original has a base, the other a gap. In the
mapping to the allele with the base, the deletion fraction is the max over
+-5 bp (deletions in repeats are left-shifted by the aligner).
Homozygous site: both originals carry the same A/C/G/T. Noise is the
fraction of fragments not carrying it in the seq1 mapping.
Columns inside flagged stretches are excluded.

Usage: python calib_sites.py <pilot_dir> <spec> [...]
Writes calib/sites.json and prints summaries.
"""
import gzip
import json
import sys
from collections import defaultdict
from math import comb
from pathlib import Path

P = Path(sys.argv[1])
specs = sys.argv[2:]
(P / "calib").mkdir(exist_ok=True)
BINS = [(10, 20), (20, 40), (40, 80), (80, 160), (160, 10**6)]


def load(spec, a):
    rows = {}
    with gzip.open(P / "evidence" / f"{spec}.seq{a}.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            v = line.rstrip("\n").split("\t")
            n = dict(zip("ACGT-", map(int, v[6:11])))
            rows[v[0], int(v[3])] = (int(v[2]), v[4], int(v[5]), n, int(v[11]))
    return rows


def flagged(spec):
    out = set()
    with open(P / "evidence" / f"{spec}.stretches.tsv") as fh:
        next(fh)
        for line in fh:
            v = line.split("\t")
            for c in range(int(v[4]) - 5, int(v[5]) + 6):
                out.add((v[0], c))
    return out


def pct(xs, q):
    xs = sorted(xs)
    return xs[min(len(xs) - 1, int(q * len(xs)))] if xs else float("nan")


def binom_lower(n, q):
    """q-quantile of Binomial(n, 0.5) / n."""
    acc = 0.0
    for k in range(n + 1):
        acc += comb(n, k) / 2 ** n
        if acc >= q:
            return k / n
    return 1.0


snp, indel, homo = [], [], []
for spec in specs:
    e1, e2 = load(spec, "1"), load(spec, "2")
    bad = flagged(spec)
    cols = set(e1) | set(e2)
    for key in cols:
        if key in bad:
            continue
        r1, r2 = e1.get(key), e2.get(key)
        if r1 and r2:
            b1, b2 = r1[1], r2[1]
            if b1 in "ACGT" and b2 in "ACGT":
                if b1 != b2:
                    d1 = r1[3][b1] + r1[3][b2]
                    d2 = r2[3][b1] + r2[3][b2]
                    if r1[3][b1] >= 3 and r2[3][b2] >= 3 and d1 >= 10 and d2 >= 10:
                        pooled_minor = min(r1[3][b1] + r2[3][b1], r1[3][b2] + r2[3][b2]) / (d1 + d2)
                        snp.append({"spec": spec, "depth": (d1 + d2) // 2,
                                    "ref_frac": [r1[3][b1] / r1[2], r2[3][b2] / r2[2]],
                                    "minor_frac": pooled_minor})
                elif r1[2] >= 10:
                    homo.append({"spec": spec, "depth": r1[2], "noise": 1 - r1[3][b1] / r1[2]})
        # indel het: base in one allele, gap (no row) in the other
        for have, other, ev in ((r1, r2, e1), (r2, r1, e2)):
            if have and not other and have[2] >= 10:
                locus, col = key
                # only the first column of a gap run, to count each indel once
                prev = (locus, col - 1)
                if prev in ev and ((prev in e1) and (prev in e2)):
                    pos = have[0]
                    best = 0.0
                    for c2 in range(col - 5, col + 6):
                        rr = ev.get((locus, c2))
                        if rr and rr[2] >= 10:
                            best = max(best, rr[3]["-"] / rr[2])
                    indel.append({"spec": spec, "depth": have[2], "del_frac": best})

json.dump({"snp": snp, "indel": indel, "homo_n": len(homo)}, open(P / "calib" / "sites.json", "w"))

print(f"CHECK 1: allele balance at {len(snp):,} known SNP heterozygotes (depth >= 10 in both maps)")
print("  depth bin    n      pooled minor fraction: 0.1%   1%    5%   median | Binomial(0.5) 1%")
for lo, hi in BINS:
    xs = [s["minor_frac"] for s in snp if lo <= s["depth"] < hi]
    if xs:
        mid = min(hi, 4 * lo) if hi < 10**6 else lo * 2
        print(f"  {lo:>4}-{hi if hi < 10**6 else '':<5} {len(xs):6,}   "
              f"{pct(xs, .001):.3f} {pct(xs, .01):.3f} {pct(xs, .05):.3f} {pct(xs, .5):.3f}  | "
              f"{binom_lower((lo + min(hi, 2 * lo)) // 2 * 2, .01):.3f}")
rf = [x for s in snp for x in s["ref_frac"]]
print(f"  own-base fraction in its own mapping (what the screen sees): "
      f"0.1% {pct(rf, .001):.3f}  1% {pct(rf, .01):.3f}  5% {pct(rf, .05):.3f}  median {pct(rf, .5):.3f}")
lowtail = [s for s in snp if s["minor_frac"] < 0.30]
print(f"  SNP hets with pooled minor fraction < 30%: {len(lowtail)} ({100 * len(lowtail) / len(snp):.2f}%); "
      f"by specimen {dict((sp, sum(1 for s in lowtail if s['spec'] == sp)) for sp in specs)}")

print(f"\nCHECK 1b: deletion fraction at {len(indel):,} known indel heterozygotes (allele with the bases mapped)")
xs = [s["del_frac"] for s in indel]
print(f"  1% {pct(xs, .01):.3f}  5% {pct(xs, .05):.3f}  10% {pct(xs, .10):.3f}  25% {pct(xs, .25):.3f}  median {pct(xs, .5):.3f}")
for cut in (0.1, 0.2, 0.3):
    print(f"  below {cut:.0%}: {100 * sum(1 for x in xs if x < cut) / len(xs):.1f}%")

print(f"\nCHECK 2: noise at {len(homo):,} homozygous sites (depth >= 10, seq1 mapping)")
print("  depth bin    n          non-matching fraction: 99%    99.9%   99.99%   max")
for lo, hi in BINS:
    xs = [h["noise"] for h in homo if lo <= h["depth"] < hi]
    if xs:
        print(f"  {lo:>4}-{hi if hi < 10**6 else '':<5} {len(xs):9,}   {pct(xs, .99):.3f}  {pct(xs, .999):.3f}  {pct(xs, .9999):.3f}  {max(xs):.3f}")
xs = [h["noise"] for h in homo]
print("  sites by non-matching fraction:", {f">={c:.0%}": sum(1 for x in xs if x >= c) for c in (0.05, 0.10, 0.15, 0.20, 0.30, 0.40)})
