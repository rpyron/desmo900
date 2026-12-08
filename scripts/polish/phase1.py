"""Phase 1: everything that needs one specimen's reads, written to one file.

For each specimen, reads refs/, evidence/ and maps/ in the work directory and
writes proposals/<spec>.json with:
  config_hash   hash of config.json; a file with another hash is redone
  stats         allele bases, confirmed, unverified
  locus_stats   per locus [tested sites, odd sites] for the paralog score
  conflicts     per locus, conflicting links between read-supported heterozygotes
  windows       every screened window with its decision, original and proposed
                window sequences, spanning counts, and for an added
                heterozygote its phase verdict
Phase 1 never changes sequence and needs nothing from other specimens, so
specimens can run in any order or in parallel, and the reads can be deleted
afterwards (the small target BAMs in maps/ are kept).

Usage: python phase1.py <work_dir> <spec> [<spec> ...] [--force]
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from engine import Specimen, load_config  # noqa: E402


def run(work, spec, cfg):
    sp = Specimen(work, spec, cfg)
    windows = []
    for w in sp.screen():
        rec = sp.decide(w)
        if rec.get("type") == "add_het":
            rec["phase"] = sp.phase(rec)
        windows.append(rec)
    loci = sorted({l for (l, _) in sp.cm})
    conflicts = {}
    for locus in loci:
        c = sp.conflict(locus)
        if c:
            conflicts[locus] = c
    return {"spec": spec, "config_hash": cfg["hash"], "created": time.strftime("%Y-%m-%d %H:%M"),
            "stats": sp.stats(), "locus_stats": sp.locus_stats(), "conflicts": conflicts,
            "windows": windows}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    force = "--force" in sys.argv
    work, specs = Path(args[0]), args[1:]
    cfg = load_config()
    (work / "proposals").mkdir(exist_ok=True)
    for spec in specs:
        out = work / "proposals" / f"{spec}.json"
        if out.exists() and not force:
            try:
                if json.loads(out.read_text()).get("config_hash") == cfg["hash"]:
                    print(f"{spec}: up to date")
                    continue
            except json.JSONDecodeError:
                pass
        res = run(work, spec, cfg)
        tmp = out.with_suffix(".tmp")
        tmp.write_text(json.dumps(res))
        tmp.replace(out)
        n = sum(1 for w in res["windows"] if w.get("type"))
        print(f"{spec}: {len(res['windows'])} windows, {n} proposed edits, {len(res['conflicts'])} conflict loci")


if __name__ == "__main__":
    main()
