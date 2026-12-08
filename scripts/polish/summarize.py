"""Collect pilot summary numbers for the report page: polish/report.json."""
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

P = Path(sys.argv[1])
specs = open(P / "polish_specimens.txt").read().split()
edits = json.load(open(P / "polish" / "edits.json"))
blocked = [l.rstrip("\n").split("\t") for l in open(P / "polish" / "blocked.tsv")][1:]
ls = json.load(open(P / "polish" / "locus_score.json"))
IU = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
      "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}

batch = {}
for l in open(Path(__file__).resolve().parents[2] / "data" / "read-sources.tsv"):
    v = l.rstrip("\n").split("\t")
    batch[v[0]] = (v[3], v[6], int(v[7]) if v[7].isdigit() else 0)

rows = []
for s in specs:
    tot = conf = unv = 0
    for a in "12":
        with gzip.open(P / "evidence" / f"{s}.seq{a}.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                v = line.split("\t")
                b, d = v[4], int(v[5])
                if b == "N":
                    continue
                tot += 1
                if d < 3:
                    unv += 1
                else:
                    n = dict(zip("ACGT", map(int, v[6:10])))
                    sup = sum(n[x] for x in IU.get(b, ""))
                    if sup >= 3 and sup >= 0.2 * d:
                        conf += 1
    es = [e for e in edits if e["spec"] == s]
    eb = 0
    for e in es:
        for a in "12":
            o, nw = e["orig" + a], e["new" + a]
            if o != nw:
                eb += sum(1 for x, y in zip(o, nw) if x != y) if len(o) == len(nw) else max(len(o), len(nw))
    bl = Counter(b[5].split()[0] for b in blocked if b[0] == s)
    rows.append({"spec": s, "bioproject": batch[s][0], "layout": batch[s][1], "mb": round(batch[s][2] / 1e6),
                 "bases": tot, "confirmed": round(100 * conf / tot, 2), "unverified": round(100 * unv / tot, 2),
                 "edits": dict(Counter(e["type"] for e in es)), "edited_bases": eb,
                 "edited_pct": round(100 * eb / tot, 4), "blocked": dict(bl)})

conf_n = defaultdict(list)
for e in edits:
    conf_n[e["type"]].append(e["n"])
f2 = defaultdict(list)
for e in edits:
    if e["type"] in ("add_het", "indel") and e["f2"] >= 0.1:
        f2[e["type"]].append(e["f2"])

# shared stretches in carriers
shared = []
for locus, lo, hi, carriers in (("L141", 785, 808, ["I8456", "I8478", "I8462", "I8484"]),
                                ("L130", 1690, 1790, ["I26884", "I26940", "I8495"])):
    for s in carriers:
        hit = [e for e in edits if e["spec"] == s and e["locus"] == locus and not (e["right"] < lo or e["left"] > hi)]
        bk = [b for b in blocked if b[0] == s and b[1] == locus and not (int(b[3]) < lo or int(b[2]) > hi)]
        shared.append({"locus": locus, "spec": s,
                       "result": (hit[0]["type"] + f" ({hit[0]['n']} fragments)") if hit else
                       ("blocked: " + bk[0][5].split()[0]) if bk else "no edit proposed"})

per_locus = Counter(e["locus"] for e in edits)
rep = {"specimens": rows, "edit_types": dict(Counter(e["type"] for e in edits)), "n_edits": len(edits),
       "spanning": {k: sorted(v) for k, v in conf_n.items()}, "second_frac": {k: sorted(v) for k, v in f2.items()},
       "blocked": dict(Counter(b[5].split()[0] for b in blocked)),
       "blocked_by_type": {r: dict(Counter(b[4] for b in blocked if b[5].split()[0] == r)) for r in {b[5].split()[0] for b in blocked}},
       "loci_blocked": ls["blocked"], "top_scores": sorted(ls["score"].items(), key=lambda kv: -kv[1])[:15],
       "loci_edited": len(per_locus), "edits_per_locus": sorted(per_locus.values(), reverse=True),
       "shared": shared,
       "phase_notes": [e["note"] for e in edits if e["type"] == "add_het"]}
json.dump(rep, open(P / "polish" / "report.json", "w"), indent=1)
tb = sum(r["bases"] for r in rows)
teb = sum(r["edited_bases"] for r in rows)
print(f"{len(specs)} specimens, {tb:,} allele bases, {len(edits)} edits, {teb} edited bases ({100*teb/tb:.3f}%)")
for r in rows:
    print(f"  {r['spec']:7s} {r['bioproject']} {r['layout']:6s} {r['mb']:5d}MB conf {r['confirmed']:6.2f}% unv {r['unverified']:5.2f}%  "
          f"edits {sum(r['edits'].values()):3d} {r['edits']} bases {r['edited_bases']}  blocked {sum(r['blocked'].values())}")
print("spanning fragments per edit (median):", {k: v[len(v)//2] for k, v in conf_n.items()},
      " edits with <10 fragments:", sum(1 for v in conf_n.values() for x in v if x < 10))
print("shared stretches:", shared)
print("loci blocked:", ls["blocked"])
print("blocked by type:", rep["blocked_by_type"])
