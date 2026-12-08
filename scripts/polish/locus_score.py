"""Per-locus paralog score and heterozygote balance on clean loci.

Odd site: a known SNP het with pooled minor fraction < 0.30, or a homozygous
site (depth >= 20) where >= 20% of fragments carry another base.
Score = odd sites per 1,000 tested bases, pooled over specimens, and the number
of specimens with any odd site. Also recomputes the SNP-het balance using only
loci below the score cut, and measures indel-het deletion fractions using gap
runs that are internal to the gapped allele (bases on both sides).

Usage: python locus_score.py <pilot_dir> <cut> <spec> [...]
"""
import gzip, sys, json
from collections import Counter, defaultdict
from pathlib import Path
P, CUT, specs = Path(sys.argv[1]), float(sys.argv[2]), sys.argv[3:]

def load(s, a):
    r = {}
    with gzip.open(P / "evidence" / f"{s}.seq{a}.tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            v = l.rstrip("\n").split("\t")
            r[v[0], int(v[3])] = (v[4], int(v[5]), dict(zip("ACGT-", map(int, v[6:11]))))
    return r

def pct(xs, q):
    xs = sorted(xs); return xs[min(len(xs) - 1, int(q * len(xs)))] if xs else float("nan")

tested, odd, odd_specs = Counter(), Counter(), defaultdict(set)
hets = []  # (locus, depth, minor)
indels = []
for s in specs:
    e1, e2 = load(s, "1"), load(s, "2")
    for k in set(e1) & set(e2):
        b1, d1, n1 = e1[k]; b2, d2, n2 = e2[k]
        if b1 not in "ACGT" or b2 not in "ACGT" or d1 < 10:
            continue
        tested[k[0]] += 1
        if b1 != b2 and n1[b1] >= 3 and n2[b2] >= 3 and d2 >= 10:
            mf = min(n1[b1] + n2[b1], n1[b2] + n2[b2]) / (n1[b1] + n1[b2] + n2[b1] + n2[b2])
            hets.append((k[0], (d1 + d2) // 2, mf))
            if mf < 0.30:
                odd[k[0]] += 1; odd_specs[k[0]].add(s)
        elif b1 == b2 and d1 >= 20 and 1 - n1[b1] / d1 >= 0.20:
            odd[k[0]] += 1; odd_specs[k[0]].add(s)
    # internal indel hets: run of columns where one allele has bases and the other a gap,
    # flanked on both sides by columns where both have bases.
    for have, other in ((e1, e2), (e2, e1)):
        cols = sorted(k for k in have if k not in other)
        runs, cur = [], []
        for k in cols:
            if cur and k[0] == cur[-1][0] and k[1] == cur[-1][1] + 1:
                cur.append(k)
            else:
                if cur: runs.append(cur)
                cur = [k]
        if cur: runs.append(cur)
        for run in runs:
            locus, a, b = run[0][0], run[0][1], run[-1][1]
            if (locus, a - 1) in other and (locus, b + 1) in other and (locus, a - 1) in have and (locus, b + 1) in have:
                best = 0.0
                for c in range(a - 5, b + 6):
                    rr = have.get((locus, c))
                    if rr and rr[1] >= 10:
                        best = max(best, rr[2]["-"] / rr[1])
                if have.get((locus, a), (0, 0))[1] >= 10:
                    indels.append((locus, b - a + 1, best))

score = {l: 1000 * odd[l] / tested[l] for l in tested}
xs = sorted(score.values(), reverse=True)
print(f"{len(tested)} loci tested. Odd sites per 1,000 tested bases, highest 25:")
for l, v in sorted(score.items(), key=lambda kv: -kv[1])[:25]:
    print(f"  {l:5s} {v:6.2f}  ({odd[l]} sites, {len(odd_specs[l])} of {len(specs)} specimens)")
print("  distribution of scores:", {f">={c}": sum(1 for v in xs if v >= c) for c in (0.5, 1, 2, 5, 10, 20)})
para = {l for l, v in score.items() if v >= CUT}
print(f"\nLoci at score >= {CUT}: {len(para)}: {', '.join(sorted(para, key=lambda l: int(l[1:])))}")

print("\nSNP-het pooled minor fraction (0.1%, 1%, 5%, median):")
for name, sel in (("all loci", hets), ("clean loci", [h for h in hets if h[0] not in para]), ("flagged loci", [h for h in hets if h[0] in para])):
    m = [h[2] for h in sel]
    print(f"  {name:12s} n={len(m):5d}  {pct(m,.001):.3f} {pct(m,.01):.3f} {pct(m,.05):.3f} {pct(m,.5):.3f}  below 30%: {100*sum(1 for x in m if x<.3)/max(len(m),1):.2f}%")
for lo, hi in ((10, 40), (40, 100), (100, 10**6)):
    m = [h[2] for h in hets if h[0] not in para and lo <= h[1] < hi]
    print(f"    clean, depth {lo}-{hi if hi<10**6 else ''}: n={len(m)}  1% {pct(m,.01):.3f}  5% {pct(m,.05):.3f}")

d = [x[2] for x in indels]
print(f"\nInternal indel hets: {len(indels)}; deletion fraction 5% {pct(d,.05):.3f} 10% {pct(d,.1):.3f} 25% {pct(d,.25):.3f} median {pct(d,.5):.3f}")
print("  zero-deletion cases by length:", Counter(x[1] for x in indels if x[2] == 0).most_common(8))
print("  by length (n, median del frac):", {L: (len(v), round(pct(v, .5), 2)) for L, v in sorted(((L, [x[2] for x in indels if x[1] == L]) for L in {x[1] for x in indels}))[:10]})
json.dump({"score": score, "odd": odd, "specs": {k: sorted(v) for k, v in odd_specs.items()}, "para": sorted(para)}, open(P / "calib" / "locus_score.json", "w"))
