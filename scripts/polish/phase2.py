"""Phase 2: decisions that need all specimens, then the edited haplotypes.

Reads proposals/*.json (all must share the current config hash) and writes,
under polish/ in the work directory:
  locus_table.tsv   per locus: tested and odd sites, paralog score, specimens
                    with conflicting links, whether edits are blocked, edits
                    accepted, and whether any edit changes length (needs
                    realignment). This is the annotation table for later
                    paralog work.
  edits.tsv         every accepted edit with its evidence
  blocked.tsv       every proposed edit not accepted, with the reason
  haplotypes/<spec>.seq<a>.fa   edited ungapped haplotypes (edited loci only)
  run.json          config, hash, specimens and counts
Rules (config.json): no edits in loci with paralog score >=
paralog.locus_score_cut, or in a specimen-locus with conflicting links;
an added heterozygote needs a second allele >= add_het.min_second and a
phase verdict of no_other_het, cis or trans (trans swaps the alleles).

Usage: python phase2.py <work_dir> [<spec> ...]   (default: every proposals file)
"""
import gzip
import json
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from engine import load_config  # noqa: E402


def main():
    work = Path(sys.argv[1])
    cfg = load_config()
    files = sorted((work / "proposals").glob("*.json"))
    if len(sys.argv) > 2:
        want = set(sys.argv[2:])
        files = [f for f in files if f.stem in want]
    props = [json.loads(f.read_text()) for f in files]
    stale = [p["spec"] for p in props if p["config_hash"] != cfg["hash"]]
    if stale:
        sys.exit(f"proposals made with another config, rerun phase 1: {', '.join(stale)}")
    out = work / "polish"
    out.mkdir(exist_ok=True)
    hap_dir = out / "haplotypes"
    shutil.rmtree(hap_dir, ignore_errors=True)
    hap_dir.mkdir()

    # paralog score across specimens
    tested, odd, conf_specs = Counter(), Counter(), defaultdict(list)
    for p in props:
        for locus, (t, o) in p["locus_stats"].items():
            tested[locus] += t
            odd[locus] += o
        for locus in p["conflicts"]:
            conf_specs[locus].append(p["spec"])
    score = {l: 1000 * odd[l] / tested[l] for l in tested if tested[l]}
    cut = cfg["paralog"]["locus_score_cut"]
    blocked_loci = {l for l, v in score.items() if v >= cut}

    edits, blocked = [], []
    for p in props:
        spec = p["spec"]
        cm_refs = {}
        for w in p["windows"]:
            t = w.get("type")
            if not t:
                continue
            row = {"spec": spec, "locus": w["locus"], "left": w["win"][0], "right": w["win"][1], "type": t,
                   "n": w["n"], "f2": w["f2"], "orig1": w["orig1"], "orig2": w["orig2"],
                   "new1": w["new1"], "new2": w["new2"], "note": ""}
            if w["locus"] in blocked_loci:
                blocked.append(dict(row, reason="paralog_locus"))
                continue
            if w["locus"] in p["conflicts"]:
                blocked.append(dict(row, reason="conflicting_links"))
                continue
            if t == "add_het":
                if w["f2"] < cfg["add_het"]["min_second"]:
                    blocked.append(dict(row, reason="add_below_floor"))
                    continue
                ph = w.get("phase", {})
                v = ph.get("verdict")
                if v not in ("no_other_het", "cis", "trans"):
                    blocked.append(dict(row, reason=f"add_{v or 'unphased'}"))
                    continue
                if v == "trans":
                    row["new1"], row["new2"] = row["new2"], row["new1"]
                row["note"] = json.dumps(ph)
            edits.append(row)

    # apply to ungapped haplotypes, using each specimen's column map
    bad = 0
    by_sl = defaultdict(list)
    for e in edits:
        by_sl[e["spec"], e["locus"]].append(e)
    cms = {}
    for (spec, locus), es in sorted(by_sl.items()):
        if spec not in cms:  # one specimen's column map in memory at a time
            cm = {}
            with gzip.open(work / "refs" / f"{spec}.colmap.tsv.gz", "rt") as fh:
                next(fh)
                for line in fh:
                    l, a, pos, col, base = line.rstrip("\n").split("\t")
                    cm.setdefault((l, a), {})[int(col)] = base
            cms = {spec: cm}
        cm = cms[spec]
        for a in "12":
            cols = sorted(cm[(locus, a)])
            seq = [cm[(locus, a)][c] for c in cols]
            idx = {c: i for i, c in enumerate(cols)}
            for e in sorted(es, key=lambda x: -x["left"]):
                i0, i1 = idx[e["left"]], idx[e["right"]]
                if "".join(seq[i0:i1 + 1]) != e["orig" + a]:
                    bad += 1
                    continue
                seq[i0:i1 + 1] = list(e["new" + a])
            with open(hap_dir / f"{spec}.seq{a}.fa", "a") as fa:
                fa.write(f">{locus}\n{''.join(seq)}\n")
    if bad:
        sys.exit(f"{bad} edit windows did not match the original haplotype; nothing should be trusted")

    cols = ["spec", "locus", "left", "right", "type", "n", "f2", "orig1", "new1", "orig2", "new2", "note"]
    with open(out / "edits.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for e in edits:
            o.write("\t".join(str(e[c]) for c in cols) + "\n")
    with open(out / "blocked.tsv", "w") as o:
        o.write("\t".join(cols + ["reason"]) + "\n")
        for b in blocked:
            o.write("\t".join(str(b[c]) for c in cols + ["reason"]) + "\n")
    n_ed = Counter(e["locus"] for e in edits)
    lenchg = {e["locus"] for e in edits if e["type"] == "indel"}
    with open(out / "locus_table.tsv", "w") as o:
        o.write("locus\ttested_sites\todd_sites\tparalog_score\tconflict_specimens\tedits_blocked\tedits\tneeds_realignment\n")
        for l in sorted(tested, key=lambda x: int(x[1:])):
            o.write(f"{l}\t{tested[l]}\t{odd[l]}\t{score.get(l, 0):.2f}\t{','.join(conf_specs[l])}\t"
                    f"{'yes' if l in blocked_loci else 'no'}\t{n_ed[l]}\t{'yes' if l in lenchg else 'no'}\n")
    run = {"config": cfg, "specimens": [p["spec"] for p in props], "edits": len(edits),
           "edit_types": dict(Counter(e["type"] for e in edits)), "blocked": dict(Counter(b["reason"] for b in blocked)),
           "paralog_loci": sorted(blocked_loci, key=lambda x: int(x[1:])), "loci_edited": len(n_ed),
           "loci_needing_realignment": sorted(lenchg, key=lambda x: int(x[1:]))}
    (out / "run.json").write_text(json.dumps(run, indent=1))
    print(f"{len(props)} specimens: {len(edits)} edits {run['edit_types']}; held back {run['blocked']}; "
          f"{len(blocked_loci)} paralog loci; {len(lenchg)} loci need realignment")


if __name__ == "__main__":
    main()
