"""Check 4: run the screen and fix engine at the default parameters, then vary
one parameter at a time and count how decisions and edits change.

Fix-stage parameters are compared on the same windows (the default screen).
Screen parameters change the windows, so they are compared by counts.
Windows in loci with a paralog score >= 2 (calib/locus_score.json) are
reported separately.

Usage: python sweep.py <pilot_dir> <spec> [...]
"""
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from engine import DEFAULT, Specimen  # noqa: E402

P = Path(sys.argv[1])
specs = [Specimen(P, s) for s in sys.argv[2:]]
para = set(json.load(open(P / "calib" / "locus_score.json"))["para"])


def run(p, wins=None):
    out = {}
    for sp in specs:
        ws = wins[sp.spec] if wins else sp.screen(p)
        for w in ws:
            out[(sp.spec,) + w] = sp.decide(w, p)
    return out


def edits(r):
    return r.get("edit1", 0) + r.get("edit2", 0)


def etype(r):
    """Window-size-independent label for what the proposal does."""
    if not edits(r):
        return r["decision"].replace("_confirmed", "") + (":ok" if "_confirmed" in r["decision"] else "")
    if r["length_change"]:
        return "indel"
    if r["orig1"] != r["orig2"] and r["new1"] == r["new2"]:
        return "remove_het"
    if r["orig1"] == r["orig2"] and r["new1"] != r["new2"]:
        return "add_het"
    return "other_sub"


def summary(res, label):
    clean = {k: v for k, v in res.items() if k[1] not in para}
    dec = Counter(etype(v) for v in clean.values())
    ed = sum(edits(v) for v in clean.values())
    nwin = sum(1 for v in clean.values() if edits(v))
    pl = Counter(v["decision"] for k, v in res.items() if k[1] in para)
    return dec, ed, nwin, pl


base = run(DEFAULT)
wins = {sp.spec: [k[1:] for k in base if k[0] == sp.spec] for sp in specs}
dec, ed, nwin, pl = summary(base, "default")
json.dump({"|".join(map(str, k)): v for k, v in base.items()}, open(P / "calib" / "default_run.json", "w"))
print(f"DEFAULT: {len(base)} windows ({sum(1 for k in base if k[1] in para)} in paralog-flagged loci)")
print("  clean-locus decisions:", dict(dec.most_common()))
print(f"  clean-locus windows with an edit: {nwin}, edited bases: {ed}")
print("  paralog-locus decisions:", dict(pl.most_common()))

fix_grid = [("PAD", [3, 10, 15]), ("MIN_SPAN", [4, 10]), ("BQ_MODE", ["one", "none"]),
            ("PAIR_F", [0.7, 0.9]), ("CLUSTER", [False]), ("NOISE", [0.05, 0.15]),
            ("HET_FLOOR", [0.15, 0.25, 0.30])]
print("\nFIX-STAGE SWEEP (same windows; clean loci). changed = edit type differs from default")
print(f"  {'parameter':10s} {'value':>6s}  {'changed':>7s}  {'edit windows':>12s}  {'edited bases':>12s}  decisions")
for name, vals in fix_grid:
    for v in vals:
        p = dict(DEFAULT, **{name: v})
        res = run(p, wins)
        ch = sum(1 for k in res if k[1] not in para and etype(res[k]) != etype(base[k]))
        d, e, nw, _ = summary(res, "")
        short = dict(d.most_common())
        print(f"  {name:10s} {str(v):>6s}  {ch:7d}  {nw:12d}  {e:12d}  {short}")

print("\nSCREEN SWEEP (windows change; clean loci)")
for name, vals in (("SCREEN_F", [0.2, 0.4]), ("SCREEN_D", [4, 10]), ("MERGE", [5, 20])):
    for v in vals:
        p = dict(DEFAULT, **{name: v})
        res = run(p)
        d, e, nw, _ = summary(res, "")
        nclean = sum(1 for k in res if k[1] not in para)
        print(f"  {name:10s} {str(v):>6s}  windows {nclean:5d}  edit windows {nw:4d}  edited bases {e:5d}  "
              f"{dict(d.most_common())}")
