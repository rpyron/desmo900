"""Per-specimen screen, decision and phase evidence for the read-tested polish.

All thresholds come from config.json (see load_config). The pieces:

Screen (liberal, for recall). An allele position is a candidate when, at
depth >= screen.min_depth,
  * its own base is carried by < screen.own_base_below of fragments, or
  * >= screen.insertion_frac of fragments carry an insertion after it, or
  * both originals carry the same base but >= decide.het_floor of fragments
    carry another one (depth >= screen.missed_het_depth; a possible missed
    heterozygote).
Candidates within screen.merge_bp on a locus form one window.

Window anchors. Each window is padded by at least window.pad_min columns, and
each anchor moves outward (up to window.pad_max) until it is not inside a
homopolymer run in either allele, so indels in runs are captured whole.
Windows whose padded ranges overlap are merged and re-anchored. A window
longer than window.max_columns is not decided ("too_long").

Decision (conservative, for precision). Fragments spanning both anchors are
pooled across the seq1 and seq2 mappings (one per fragment, every window base
at quality >= window.base_quality). Near-duplicate haplotypes within one edit
holding <= decide.noise of a more common one are merged. With the top two
haplotypes c1 >= c2 and f2 = c2 / (c1 + c2):
  insufficient  n < decide.min_spanning
  mixed         c1 + c2 < decide.top_two_share * n
  homozygous    f2 < decide.noise (or c2 < 2), and the counts reject a
                heterozygote at minor fraction decide.hom_test_minor
                (binomial P(X <= c2) < decide.alpha)
  heterozygous  f2 >= decide.het_floor and c2 >= 3, and the counts reject
                noise (binomial P(X >= c2 | decide.noise) < decide.alpha)
  uncertain     looks homozygous or heterozygous but fails its test
  imbalanced    anything else
Homozygous: both alleles take the top haplotype. Heterozygous: each allele
takes the closer haplotype.

Phase of an added heterozygote. Spanning reads already phase every new SNP
inside a window with each other, so one site decides the orientation of the
whole window: it is linked to the nearest read-supported heterozygote outside
the window. Read-supported means pooled minor fraction >= decide.het_floor;
false heterozygotes are never used as anchors.

Paralog evidence (recorded here, applied in phase 2): per locus, tested and
odd sites, and conflicting links between adjacent read-supported
heterozygotes (fragments pairing them in more than two ways).
"""
import gzip
import hashlib
import json
import re
import subprocess
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
IU = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
      "K": "GT", "M": "AC", "N": "ACGT", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}
HERE = Path(__file__).resolve().parent


def load_config(path=None):
    cfg = json.loads(Path(path or HERE / "config.json").read_text())
    cfg.pop("_comment", None)
    blob = json.dumps(cfg, sort_keys=True).encode()
    cfg["hash"] = hashlib.sha256(blob).hexdigest()[:12]
    return cfg


def binom_le(k, n, p):
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(0, k + 1))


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


def edit_type(r):
    """What an accepted proposal does, independent of window size."""
    if not (r.get("edit1") or r.get("edit2")):
        return None
    if r["length_change"]:
        return "indel"
    if r["orig1"] != r["orig2"] and r["new1"] == r["new2"]:
        return "remove_het"
    if r["orig1"] == r["orig2"] and r["new1"] != r["new2"]:
        return "add_het"
    return "other_sub"


class Specimen:
    def __init__(self, work, spec, cfg):
        self.W, self.spec, self.cfg = Path(work), spec, cfg
        self.ev = {a: self._load(a) for a in "12"}
        self.cm = {}
        with gzip.open(self.W / "refs" / f"{spec}.colmap.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                locus, a, pos, col, base = line.rstrip("\n").split("\t")
                self.cm.setdefault((locus, a), {})[int(col)] = (int(pos), base)
        self._reads, self._frags = {}, {}

    def _load(self, a):
        r = {}
        with gzip.open(self.W / "evidence" / f"{self.spec}.seq{a}.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                v = line.rstrip("\n").split("\t")
                r[v[0], int(v[3])] = (v[4], int(v[5]), dict(zip("ACGT-", map(int, v[6:11]))), int(v[11]))
        return r

    # ---------------------------------------------------------------- stats
    def stats(self):
        tot = conf = unv = 0
        for a in "12":
            for (b, d, n, _) in self.ev[a].values():
                if b == "N" or b not in IU:
                    continue
                tot += 1
                if d < 3:
                    unv += 1
                else:
                    sup = sum(n[x] for x in IU[b])
                    conf += sup >= 3 and sup >= 0.2 * d
        return {"bases": tot, "confirmed": conf, "unverified": unv}

    def locus_stats(self):
        """Per locus: [tested sites, odd sites] for the paralog score."""
        pc = self.cfg["paralog"]
        out = defaultdict(lambda: [0, 0])
        e1, e2 = self.ev["1"], self.ev["2"]
        for k in set(e1) & set(e2):
            b1, d1, n1, _ = e1[k]
            b2, d2, n2, _ = e2[k]
            if b1 not in "ACGT" or b2 not in "ACGT" or d1 < 10:
                continue
            out[k[0]][0] += 1
            if b1 != b2 and n1[b1] >= 3 and n2[b2] >= 3 and d2 >= 10:
                mf = min(n1[b1] + n2[b1], n1[b2] + n2[b2]) / (n1[b1] + n1[b2] + n2[b1] + n2[b2])
                out[k[0]][1] += mf < pc["odd_het_minor_below"]
            elif b1 == b2 and d1 >= pc["odd_hom_depth"] and 1 - n1[b1] / d1 >= pc["odd_hom_other_at_least"]:
                out[k[0]][1] += 1
        return dict(out)

    # ---------------------------------------------------------------- screen
    def screen(self):
        sc, floor = self.cfg["screen"], self.cfg["decide"]["het_floor"]
        hits = set()
        for a in "12":
            other = self.ev["2" if a == "1" else "1"]
            for k, (b, d, n, ins) in self.ev[a].items():
                if b == "N" or b not in IU or d < sc["min_depth"]:
                    continue
                sup = sum(n[x] for x in IU[b])
                if sup < sc["own_base_below"] * d or ins >= sc["insertion_frac"] * d:
                    hits.add(k)
                elif (a == "1" and b in "ACGT" and d >= sc["missed_het_depth"] and k in other
                      and other[k][0] == b and max(n[x] for x in "ACGT-" if x != b) >= floor * d):
                    hits.add(k)
        raw, cur = [], None
        for locus, col in sorted(hits, key=lambda k: (k[0], k[1])):
            if cur and cur[0] == locus and col - cur[2] <= sc["merge_bp"]:
                cur[2] = col
            else:
                if cur:
                    raw.append(tuple(cur))
                cur = [locus, col, col]
        if cur:
            raw.append(tuple(cur))
        # anchor, then merge windows whose padded ranges overlap, until stable
        wins = []
        for w in raw:
            a = self.anchors(w)
            if wins and a and wins[-1][3] and wins[-1][0] == w[0] and a[0] <= wins[-1][3][1]:
                prev = wins.pop()
                merged = (w[0], prev[1], w[2])
                wins.append(merged + (self.anchors(merged),))
            else:
                wins.append(w + (a,))
        return wins

    def anchors(self, win):
        locus, c0, c1 = win
        wc = self.cfg["window"]
        cm1, cm2 = self.cm.get((locus, "1"), {}), self.cm.get((locus, "2"), {})
        common = sorted(c for c in cm1 if c in cm2)
        if not common:
            return None
        cs = set(common)

        def in_run(c, step):
            # anchor c is inside a run if its base equals the next common column inward
            nxt = c + step
            while nxt not in cs and common[0] <= nxt <= common[-1]:
                nxt += step
            if nxt not in cs:
                return False
            return any(cm[c][1] == cm[nxt][1] for cm in (cm1, cm2))

        left = c0 - wc["pad_min"]
        while left not in cs and left >= common[0]:
            left -= 1
        while left in cs and c0 - left < wc["pad_max"] and in_run(left, +1):
            left -= 1
            while left not in cs and left >= common[0]:
                left -= 1
        right = c1 + wc["pad_min"]
        while right not in cs and right <= common[-1]:
            right += 1
        while right in cs and right - c1 < wc["pad_max"] and in_run(right, -1):
            right += 1
            while right not in cs and right <= common[-1]:
                right += 1
        if left not in cs or right not in cs:
            return None
        return left, right

    # ---------------------------------------------------------------- decide
    def _span(self, a, locus, lpos, rpos):
        key = (a, locus, lpos, rpos)
        if key in self._reads:
            return self._reads[key]
        wc = self.cfg["window"]
        bam = self.W / "maps" / f"{self.spec}.seq{a}.bam"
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
                elif op in "IS":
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
            low = sum(1 for c in qual[qs:qe + 1] if ord(c) - 33 < wc["base_quality"])
            if low > wc["low_quality_bases_allowed"]:
                continue
            out.setdefault(name, seq[qs:qe + 1].upper())
        self._reads[key] = out
        return out

    def decide(self, win):
        locus, c0, c1, anc = win
        wc, dc = self.cfg["window"], self.cfg["decide"]
        rec = {"locus": locus, "c0": c0, "c1": c1}
        if not anc:
            rec["decision"] = "no_anchor"
            return rec
        left, right = anc
        rec["win"] = [left, right]
        if right - left + 1 > wc["max_columns"]:
            rec["decision"] = "too_long"
            return rec
        cm1, cm2 = self.cm[(locus, "1")], self.cm[(locus, "2")]
        o1 = "".join(cm1[c][1] for c in range(left, right + 1) if c in cm1)
        o2 = "".join(cm2[c][1] for c in range(left, right + 1) if c in cm2)
        frags = {}
        for a, cm in (("1", cm1), ("2", cm2)):
            for nm, s in self._span(a, locus, cm[left][0], cm[right][0]).items():
                frags.setdefault(nm, s)
        counts = Counter(frags.values())
        if wc["cluster_noise"]:
            merged = Counter()
            for h, c in counts.most_common():
                tgt = next((m for m in merged if merged[m] * dc["noise"] >= c and lev(m, h, 1) <= 1), None)
                merged[tgt or h] += c
            counts = merged
        ranked = counts.most_common()
        n = sum(counts.values())
        c1n = ranked[0][1] if ranked else 0
        c2n = ranked[1][1] if len(ranked) > 1 else 0
        f2 = c2n / (c1n + c2n) if c1n + c2n else 0
        rec.update(orig1=o1, orig2=o2, n=n, f2=round(f2, 3), haps=ranked[:3])
        if n < dc["min_spanning"]:
            rec["decision"] = "insufficient"
        elif c1n + c2n < dc["top_two_share"] * n:
            rec["decision"] = "mixed"
        elif f2 < dc["noise"] or c2n < 2:
            if binom_le(c2n, c1n + c2n, dc["hom_test_minor"]) >= dc["alpha"]:
                rec["decision"] = "uncertain"
            else:
                rec.update(decision="homozygous", new1=ranked[0][0], new2=ranked[0][0])
        elif f2 >= dc["het_floor"] and c2n >= 3:
            if 1 - binom_le(c2n - 1, c1n + c2n, dc["noise"]) >= dc["alpha"]:
                rec["decision"] = "uncertain"
            else:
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
            if not (rec["edit1"] or rec["edit2"]):
                rec["decision"] += "_confirmed"
            rec["type"] = edit_type(rec)
        return rec

    # ---------------------------------------------------------------- phase
    def frag_bases(self, locus):
        """read name -> {seq1 position: base} at quality >= window.base_quality."""
        if locus in self._frags:
            return self._frags[locus]
        bq = self.cfg["window"]["base_quality"]
        res = subprocess.run(["samtools", "view", str(self.W / "maps" / f"{self.spec}.seq1.bam"), locus],
                             capture_output=True, text=True, check=True)
        out = defaultdict(dict)
        for line in res.stdout.splitlines():
            f = line.split("\t")
            name, start, cigar, seq, qual = f[0], int(f[3]), f[5], f[9], f[10]
            r, q = start, 0
            for n, op in CIG.findall(cigar):
                n = int(n)
                if op in "M=X":
                    for k in range(n):
                        if ord(qual[q + k]) - 33 >= bq:
                            out[name][r + k] = seq[q + k]
                    r += n
                    q += n
                elif op in "IS":
                    q += n
                elif op in "DN":
                    r += n
        self._frags[locus] = out
        return out

    def read_hets(self, locus):
        """Columns where the originals differ by a SNP and the reads support both bases."""
        floor = self.cfg["decide"]["het_floor"]
        cm1, cm2 = self.cm.get((locus, "1"), {}), self.cm.get((locus, "2"), {})
        out = []
        for c in sorted(cm1):
            if c in cm2 and cm1[c][1] in "ACGT" and cm2[c][1] in "ACGT" and cm1[c][1] != cm2[c][1]:
                b1, b2 = cm1[c][1], cm2[c][1]
                r1, r2 = self.ev["1"].get((locus, c)), self.ev["2"].get((locus, c))
                if r1 and r2:
                    x = r1[2][b1] + r2[2][b1]
                    y = r1[2][b2] + r2[2][b2]
                    if x + y >= 6 and min(x, y) >= floor * (x + y):
                        out.append(c)
        return out

    @staticmethod
    def _link(fb, p1, a1, a2, p2, b1, b2):
        t = Counter()
        for bases in fb.values():
            x, y = bases.get(p1), bases.get(p2)
            if x in (a1, a2) and y in (b1, b2):
                t["cis" if (x == a1) == (y == b1) else "trans"] += 1
        return t

    def conflict(self, locus):
        """First pair of adjacent read-supported heterozygotes whose fragments pair them
        in more than two ways, or None."""
        pc = self.cfg["paralog"]
        hets = self.read_hets(locus)
        if len(hets) < 2:
            return None
        cm1, cm2 = self.cm[(locus, "1")], self.cm[(locus, "2")]
        fb = self.frag_bases(locus)
        for h1, h2 in zip(hets, hets[1:]):
            p1, p2 = cm1[h1][0], cm1[h2][0]
            if p2 - p1 > pc["link_max_bp"]:
                continue
            t = self._link(fb, p1, cm1[h1][1], cm2[h1][1], p2, cm1[h2][1], cm2[h2][1])
            tot = sum(t.values())
            if min(t["cis"], t["trans"]) >= max(pc["conflict_min_fragments"], pc["conflict_minor_share"] * tot):
                return {"cols": [h1, h2], "cis": t["cis"], "trans": t["trans"]}
        return None

    def phase(self, rec):
        """Orientation for an added heterozygote: no_other_het, cis, trans, conflict or unphased."""
        ac = self.cfg["add_het"]
        locus = rec["locus"]
        left, right = rec["win"]
        cm1, cm2 = self.cm[(locus, "1")], self.cm[(locus, "2")]
        others = [c for c in self.read_hets(locus) if not (left <= c <= right)]
        if not others:
            return {"verdict": "no_other_het"}
        n1, n2 = rec["new1"], rec["new2"]
        wcols = [c for c in range(left, right + 1) if c in cm1]
        i = next(i for i in range(len(n1)) if n1[i] != n2[i])
        p0 = cm1[wcols[i]][0]
        fb = self.frag_bases(locus)
        for h in sorted(others, key=lambda c: abs(cm1[c][0] - p0)):
            t = self._link(fb, p0, n1[i], n2[i], cm1[h][0], cm1[h][1], cm2[h][1])
            tot = sum(t.values())
            if tot >= ac["min_link_fragments"]:
                if max(t.values()) >= ac["link_agreement"] * tot:
                    return {"verdict": "trans" if t["trans"] > t["cis"] else "cis", "het_col": h, **t}
                return {"verdict": "conflict", "het_col": h, **t}
        return {"verdict": "unphased"}
