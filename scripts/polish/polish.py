"""End-to-end polish for a set of specimens.

1. Screen and decide each window with engine.py (calibrated defaults).
2. Paralog track (blocks edits, changes no sequence):
   * locus score: odd sites per 1,000 tested bases pooled over specimens
     (known heterozygote with minor < 0.30, or homozygous site with >= 20%
     other reads); loci scoring >= LOCUS_CUT are blocked everywhere.
   * conflicting links: in a specimen-locus with proposed edits, adjacent
     existing heterozygous SNPs <= 300 bp apart; if fragments covering both
     show the minority pairing in > 20% (>= 3 fragments), more than two
     haplotypes are present and that specimen-locus is blocked.
3. Missed heterozygotes (add_het) need a second allele >= 0.25 and a clear
   phase: no other heterozygote at the locus, or >= 3 linking fragments with
   >= 80% agreement (placed on the indicated allele). Otherwise skipped.
4. Accepted edits replace the window in the ungapped allele. Windows whose
   padded ranges overlap an already accepted window are skipped.
Writes polish/edits.tsv, polish/blocked.tsv and polish/<spec>.seq<a>.fa
(edited ungapped haplotypes, edited loci only).

Usage: python polish.py <pilot_dir> <spec> [...]
"""
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from engine import DEFAULT, Specimen  # noqa: E402

P = Path(sys.argv[1])
SPECS = sys.argv[2:]
OUT = P / "polish"
OUT.mkdir(exist_ok=True)
for old in OUT.glob("*.seq?.fa"):
    old.unlink()
LOCUS_CUT, ADD_FLOOR, MIN_LINK, LINK_F, CONFLICT_F, LINK_MAX = 2.0, 0.25, 3, 0.80, 0.20, 300
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def frag_bases(spec, locus):
    res = subprocess.run(["samtools", "view", str(P / "maps" / f"{spec}.seq1.bam"), locus],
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
                    if ord(qual[q + k]) - 33 >= 20:
                        out[name][r + k] = seq[q + k]
                r += n
                q += n
            elif op in "IS":
                q += n
            elif op in "DN":
                r += n
    return out


def link(fb, p1, a1, a2, p2, b1, b2):
    """Count fragments pairing a1 with b1 (cis) or with b2 (trans)."""
    t = Counter()
    for bases in fb.values():
        x, y = bases.get(p1), bases.get(p2)
        if x in (a1, a2) and y in (b1, b2):
            t["cis" if (x == a1) == (y == b1) else "trans"] += 1
    return t


def etype(r):
    if not (r.get("edit1") or r.get("edit2")):
        return None
    if r["length_change"]:
        return "indel"
    if r["orig1"] != r["orig2"] and r["new1"] == r["new2"]:
        return "remove_het"
    if r["orig1"] == r["orig2"] and r["new1"] != r["new2"]:
        return "add_het"
    return "other_sub"


specimens = {s: Specimen(P, s) for s in SPECS}

# --- locus score
tested, odd = Counter(), Counter()
for sp in specimens.values():
    e1, e2 = sp.ev["1"], sp.ev["2"]
    for k in set(e1) & set(e2):
        b1, d1, n1 = e1[k]
        b2, d2, n2 = e2[k]
        if b1 not in "ACGT" or b2 not in "ACGT" or d1 < 10:
            continue
        tested[k[0]] += 1
        if b1 != b2 and n1[b1] >= 3 and n2[b2] >= 3 and d2 >= 10:
            mf = min(n1[b1] + n2[b1], n1[b2] + n2[b2]) / (n1[b1] + n1[b2] + n2[b1] + n2[b2])
            odd[k[0]] += mf < 0.30
        elif b1 == b2 and d1 >= 20 and 1 - n1[b1] / d1 >= 0.20:
            odd[k[0]] += 1
score = {l: 1000 * odd[l] / tested[l] for l in tested}
blocked_loci = {l for l, v in score.items() if v >= LOCUS_CUT}
json.dump({"score": score, "blocked": sorted(blocked_loci)}, open(OUT / "locus_score.json", "w"))

edits, blocked = [], []
summary = defaultdict(Counter)
for spec, sp in specimens.items():
    wins = sp.screen(DEFAULT)
    by_locus = defaultdict(list)
    for w in wins:
        by_locus[w[0]].append((w, sp.decide(w, DEFAULT)))
    for locus, items in by_locus.items():
        cm1, cm2 = sp.cm.get((locus, "1"), {}), sp.cm.get((locus, "2"), {})
        proposed = [(w, r) for w, r in items if etype(r)]
        for w, r in items:
            summary[spec]["window:" + r["decision"].replace("_confirmed", "_ok")] += 1
        if not proposed:
            continue
        if locus in blocked_loci:
            for w, r in proposed:
                blocked.append((spec, locus, w[1], w[2], etype(r), "locus_score"))
                summary[spec]["blocked_locus"] += 1
            continue
        # existing heterozygous SNPs that the reads support (pooled minor >= HET_FLOOR);
        # false heterozygotes must not be used as phase anchors.
        hets = []
        for c in sorted(cm1):
            if c in cm2 and cm1[c][1] in "ACGT" and cm2[c][1] in "ACGT" and cm1[c][1] != cm2[c][1]:
                b1, b2 = cm1[c][1], cm2[c][1]
                r1, r2 = sp.ev["1"].get((locus, c)), sp.ev["2"].get((locus, c))
                if r1 and r2:
                    x = r1[2][b1] + r2[2][b1]
                    y = r1[2][b2] + r2[2][b2]
                    if x + y >= 6 and min(x, y) >= DEFAULT["HET_FLOOR"] * (x + y):
                        hets.append(c)
        fb = frag_bases(spec, locus) if hets else {}
        # conflicting links among existing heterozygotes
        conflict = None
        for h1, h2 in zip(hets, hets[1:]):
            p1, p2 = cm1[h1][0], cm1[h2][0]
            if p2 - p1 > LINK_MAX:
                continue
            t = link(fb, p1, cm1[h1][1], cm2[h1][1], p2, cm1[h2][1], cm2[h2][1])
            tot = sum(t.values())
            if tot >= MIN_LINK and min(t["cis"], t["trans"]) >= max(3, CONFLICT_F * tot):
                conflict = (h1, h2, dict(t))
                break
        if conflict:
            for w, r in proposed:
                blocked.append((spec, locus, w[1], w[2], etype(r), f"conflicting_links {conflict}"))
                summary[spec]["blocked_conflict"] += 1
            continue
        taken = []
        for w, r in sorted(proposed, key=lambda x: x[1]["win"][0]):
            et = etype(r)
            left, right = r["win"]
            if any(not (right < a or left > b) for a, b in taken):
                blocked.append((spec, locus, w[1], w[2], et, "overlap"))
                continue
            new1, new2, note = r["new1"], r["new2"], ""
            if et == "add_het":
                if r["f2"] < ADD_FLOOR:
                    blocked.append((spec, locus, w[1], w[2], et, "add_floor"))
                    summary[spec]["skip_add_floor"] += 1
                    continue
                others = [c for c in hets if not (left <= c <= right)]
                if others:
                    wcols = [c for c in range(left, right + 1) if c in cm1]
                    i = next(i for i in range(len(new1)) if new1[i] != new2[i])
                    p0 = cm1[wcols[i]][0]
                    verdict = None
                    for h in sorted(others, key=lambda c: abs(cm1[c][0] - p0)):
                        t = link(fb, p0, new1[i], new2[i], cm1[h][0], cm1[h][1], cm2[h][1])
                        tot = sum(t.values())
                        if tot >= MIN_LINK:
                            if max(t.values()) >= LINK_F * tot:
                                verdict = "trans" if t["trans"] > t["cis"] else "cis"
                                note = f"phased {dict(t)}"
                            else:
                                verdict = "conflict"
                            break
                    if verdict in (None, "conflict"):
                        blocked.append((spec, locus, w[1], w[2], et, "unphased" if verdict is None else "phase_conflict"))
                        summary[spec]["skip_unphased"] += 1
                        continue
                    if verdict == "trans":
                        new1, new2 = new2, new1
                else:
                    note = "no other heterozygote"
            taken.append((left, right))
            edits.append({"spec": spec, "locus": locus, "left": left, "right": right, "type": et,
                          "orig1": r["orig1"], "orig2": r["orig2"], "new1": new1, "new2": new2,
                          "n": r["n"], "f2": r["f2"], "haps": r["haps"], "note": note})
            summary[spec]["edit:" + et] += 1

with open(OUT / "edits.tsv", "w") as o:
    o.write("spec\tlocus\tcol_left\tcol_right\ttype\tspanning\tsecond_frac\torig1\tnew1\torig2\tnew2\tnote\n")
    for e in edits:
        o.write(f"{e['spec']}\t{e['locus']}\t{e['left']}\t{e['right']}\t{e['type']}\t{e['n']}\t{e['f2']}\t"
                f"{e['orig1']}\t{e['new1']}\t{e['orig2']}\t{e['new2']}\t{e['note']}\n")
with open(OUT / "blocked.tsv", "w") as o:
    o.write("spec\tlocus\tcol_start\tcol_end\ttype\treason\n")
    for b in blocked:
        o.write("\t".join(map(str, b)) + "\n")
json.dump(edits, open(OUT / "edits.json", "w"))

# --- apply edits to ungapped haplotypes
touched = defaultdict(list)
for e in edits:
    touched[e["spec"], e["locus"]].append(e)
bad = 0
for (spec, locus), es in touched.items():
    sp = specimens[spec]
    for a in "12":
        cm = sp.cm[(locus, a)]
        cols = sorted(cm)
        seq = [cm[c][1] for c in cols]
        pos_of = {c: i for i, c in enumerate(cols)}
        for e in sorted(es, key=lambda x: -x["left"]):
            i0, i1 = pos_of[e["left"]], pos_of[e["right"]]
            old = "".join(seq[i0:i1 + 1])
            if old != e["orig" + a]:
                bad += 1
                continue
            seq[i0:i1 + 1] = list(e["new" + a])
        with open(OUT / f"{spec}.seq{a}.fa", "a") as fa:
            fa.write(f">{locus}\n{''.join(seq)}\n")
json.dump({k: dict(v) for k, v in summary.items()}, open(OUT / "summary.json", "w"), indent=1)
print(f"edits {len(edits)} in {len(touched)} specimen-loci; blocked/skipped {len(blocked)}; mismatched windows {bad}")
print("edit types:", dict(Counter(e["type"] for e in edits)))
print("blocked reasons:", dict(Counter(b[5].split()[0] for b in blocked)))
print(f"loci blocked by score: {len(blocked_loci)}")
