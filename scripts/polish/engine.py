"""Screen + fix engine with explicit parameters, for calibration and sweeps.

Screen (liberal, for recall): an allele position is a candidate when
  * its own base is carried by < SCREEN_F of fragments at depth >= SCREEN_D, or
  * both originals carry the same base but >= HET_FLOOR of fragments carry
    another one at depth >= 10 (a possible missed heterozygote).
Candidates within MERGE bp on the same locus become one window (both alleles
are always decided together).

Fix (conservative, for precision): fragments spanning the window +- PAD
columns, pooled across both mappings, one per fragment. BQ_MODE controls base
quality: "all" (every window base >= 20), "one" (at most one below), "none".
If CLUSTER, a haplotype within one edit of a more common one and holding
<= NOISE of its count is merged into it (sequencing error). Then with top two
haplotypes c1 >= c2 and f2 = c2 / (c1 + c2):
  insufficient  n < MIN_SPAN
  mixed         c1 + c2 < PAIR_F * n
  homozygous    f2 < NOISE (or c2 < 2), and the counts reject a heterozygote
                with minor fraction HOM_TEST (binomial P(X <= c2) < ALPHA)
                -> both alleles take the top haplotype
  heterozygous  f2 >= HET_FLOOR and c2 >= 3, and the counts reject noise
                (binomial P(X >= c2 | NOISE) < ALPHA) -> each allele takes the closer one
  uncertain     homozygous- or heterozygous-looking but too few fragments to pass
                its test -> no edit
  imbalanced    otherwise                      -> no edit
Defaults: NOISE 0.10 (99.9% of homozygous sites), HET_FLOOR 0.20 (1% of
heterozygotes on clean loci).
"""
import gzip
import re
import subprocess
from collections import Counter
from pathlib import Path

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
IU = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "N": "ACGT",
      "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}
DEFAULT = dict(SCREEN_F=0.30, SCREEN_D=6, HET_FLOOR=0.20, NOISE=0.10, MERGE=10, PAD=6,
               MIN_SPAN=6, BQ_MODE="all", PAIR_F=0.80, CLUSTER=True, HOM_TEST=0.30, ALPHA=0.01)


def binom_le(k, n, p):
    from math import comb
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(0, k + 1))


class Specimen:
    def __init__(self, P, spec):
        self.P, self.spec = Path(P), spec
        self.ev = {a: self._load(a) for a in "12"}
        self.cm = {}
        with gzip.open(self.P / "refs" / f"{spec}.colmap.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                locus, a, pos, col, base = line.rstrip("\n").split("\t")
                self.cm.setdefault((locus, a), {})[int(col)] = (int(pos), base)
        self._reads = {}

    def _load(self, a):
        r = {}
        with gzip.open(self.P / "evidence" / f"{self.spec}.seq{a}.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                v = line.rstrip("\n").split("\t")
                r[v[0], int(v[3])] = (v[4], int(v[5]), dict(zip("ACGT-", map(int, v[6:11]))))
        return r

    def screen(self, p):
        hits = set()
        for a in "12":
            other = self.ev["2" if a == "1" else "1"]
            for k, (b, d, n) in self.ev[a].items():
                if b not in IU and b not in "ACGT":
                    continue
                if b == "N" or d < p["SCREEN_D"]:
                    continue
                sup = sum(n[x] for x in IU.get(b, b))
                if sup < p["SCREEN_F"] * d:
                    hits.add(k)
                elif a == "1" and b in "ACGT" and d >= 10 and k in other and other[k][0] == b:
                    if max(n[x] for x in "ACGT-" if x != b) >= p["HET_FLOOR"] * d:
                        hits.add(k)
        wins, cur = [], None
        for locus, col in sorted(hits):
            if cur and cur[0] == locus and col - cur[2] <= p["MERGE"]:
                cur[2] = col
            else:
                if cur:
                    wins.append(tuple(cur))
                cur = [locus, col, col]
        if cur:
            wins.append(tuple(cur))
        return wins

    def _span(self, a, locus, lpos, rpos, bq_mode):
        key = (a, locus, lpos, rpos, bq_mode)
        if key in self._reads:
            return self._reads[key]
        bam = self.P / "maps" / f"{self.spec}.seq{a}.bam"
        res = subprocess.run(["samtools", "view", str(bam), f"{locus}:{lpos}-{rpos}"],
                             capture_output=True, text=True, check=True)
        out = {}
        for line in res.stdout.splitlines():
            f = line.split("\t")
            name, start, cigar, seq, qual = f[0], int(f[3]), f[5], f[9], f[10]
            r, q, qmap = start, 0, {}
            for n, op in CIG.findall(cigar):
                n = int(n)
                if op in "M=X":
                    for k in range(n):
                        qmap[r + k] = q + k
                    r += n
                    q += n
                elif op == "I" or op == "S":
                    q += n
                elif op in "DN":
                    for k in range(n):
                        qmap[r + k] = None
                    r += n
            if qmap.get(lpos) is None or qmap.get(rpos) is None:
                continue
            qs, qe = qmap[lpos], qmap[rpos]
            if qe < qs:
                continue
            low = sum(1 for c in qual[qs:qe + 1] if ord(c) - 33 < 20)
            if (bq_mode == "all" and low) or (bq_mode == "one" and low > 1):
                continue
            out.setdefault(name, seq[qs:qe + 1].upper())
        self._reads[key] = out
        return out

    def decide(self, win, p):
        locus, c0, c1 = win
        cm1, cm2 = self.cm.get((locus, "1"), {}), self.cm.get((locus, "2"), {})
        common = [c for c in cm1 if c in cm2]
        if not common:
            return {"decision": "no_anchor"}
        cs = set(common)
        left = c0 - p["PAD"]
        while left not in cs and left >= min(common):
            left -= 1
        right = c1 + p["PAD"]
        while right not in cs and right <= max(common):
            right += 1
        if left not in cs or right not in cs:
            return {"decision": "no_anchor"}
        o1 = "".join(cm1[c][1] for c in range(left, right + 1) if c in cm1)
        o2 = "".join(cm2[c][1] for c in range(left, right + 1) if c in cm2)
        frags = {}
        for a, cm in (("1", cm1), ("2", cm2)):
            for nm, s in self._span(a, locus, cm[left][0], cm[right][0], p["BQ_MODE"]).items():
                frags.setdefault(nm, s)
        counts = Counter(frags.values())
        if p["CLUSTER"]:
            order = [h for h, _ in counts.most_common()]
            merged = Counter()
            for h in order:
                tgt = next((m for m in merged if merged[m] * p["NOISE"] >= counts[h] and lev(m, h, 1) <= 1), None)
                merged[tgt or h] += counts[h]
            counts = merged
        ranked = counts.most_common()
        n = sum(counts.values())
        rec = {"win": [left, right], "orig1": o1, "orig2": o2, "n": n,
               "haps": ranked[:4]}
        c1n = ranked[0][1] if ranked else 0
        c2n = ranked[1][1] if len(ranked) > 1 else 0
        f2 = c2n / (c1n + c2n) if c1n + c2n else 0
        rec["f2"] = round(f2, 3)
        if n < p["MIN_SPAN"]:
            rec["decision"] = "insufficient"
        elif c1n + c2n < p["PAIR_F"] * n:
            rec["decision"] = "mixed"
        elif f2 < p["NOISE"] or c2n < 2:
            if binom_le(c2n, c1n + c2n, p["HOM_TEST"]) >= p["ALPHA"]:
                rec["decision"] = "uncertain"
            else:
                rec.update(decision="homozygous", new1=ranked[0][0], new2=ranked[0][0])
        elif f2 >= p["HET_FLOOR"] and c2n >= 3 and 1 - binom_le(c2n - 1, c1n + c2n, p["NOISE"]) >= p["ALPHA"]:
            rec["decision"] = "uncertain"
        elif f2 >= p["HET_FLOOR"] and c2n >= 3:
            h1, h2 = ranked[0][0], ranked[1][0]
            if lev(o1, h1) + lev(o2, h2) > lev(o1, h2) + lev(o2, h1):
                h1, h2 = h2, h1
            rec.update(decision="heterozygous", new1=h1, new2=h2)
        else:
            rec["decision"] = "imbalanced"
        if "new1" in rec:
            rec["edit1"] = 0 if consistent(o1, rec["new1"]) else lev(o1, rec["new1"])
            rec["edit2"] = 0 if consistent(o2, rec["new2"]) else lev(o2, rec["new2"])
            rec["length_change"] = len(o1) != len(rec["new1"]) or len(o2) != len(rec["new2"])
            if rec["edit1"] == 0 and rec["edit2"] == 0:
                rec["decision"] += "_confirmed"
        return rec


def consistent(o, r):
    return len(o) == len(r) and all(x == y or y in IU.get(x, "") for x, y in zip(o, r))


def lev(a, b, cap=None):
    if cap is not None and abs(len(a) - len(b)) > cap:
        return cap + 1
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]
