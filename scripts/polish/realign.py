"""Write version-2 alignments for every locus phase 2 edited.

A locus whose edits are all same-length gets the edited bases written into
its existing columns. A locus with any length change is realigned:
  --method add   (default) remove the edited records and re-add them to the
                 rest of the original alignment with `mafft --add`
  --method full  realign every record of the locus from scratch (`mafft --auto`)
Every output record is checked: degapped, it equals the edited haplotype or,
for untouched records, the original. Finished loci are skipped on rerun.
Writes polish/aln_v2/<locus>.fasta.gz and polish/aln_v2/checksums.tsv
(SHA-256 of each decompressed FASTA). The frozen merge is never modified.

Usage: python realign.py <work_dir> <alignments_dir> [--method add|full] [--threads N] [locus ...]
"""
import gzip
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def read_fa(path):
    d, n = {}, None
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                n = line[1:].split()[0]
                d[n] = []
            elif n:
                d[n].append(line)
    return {k: "".join(v) for k, v in d.items()}


def fa_text(d):
    return "".join(f">{k}\n{v}\n" for k, v in d.items())


def mafft(args, stdin_files):
    res = subprocess.run(["mafft", "--quiet"] + args + stdin_files, capture_output=True, text=True, check=True)
    d, n = {}, None
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            n = line[1:].strip()
            d[n] = []
        else:
            d[n].append(line.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


def main():
    args = sys.argv[1:]
    method = args[args.index("--method") + 1] if "--method" in args else "add"
    threads = args[args.index("--threads") + 1] if "--threads" in args else "2"
    pos = [a for i, a in enumerate(args) if not a.startswith("--") and (i == 0 or args[i - 1] not in ("--method", "--threads"))]
    work, aln = Path(pos[0]), Path(pos[1])
    run = json.loads((work / "polish" / "run.json").read_text())
    lenchg = set(run["loci_needing_realignment"])
    new = {}
    for f in (work / "polish" / "haplotypes").glob("*.fa"):
        spec, a = f.name.split(".")[0], f.name.split(".")[1][-1]
        for locus, s in read_fa(f).items():
            new.setdefault(locus, {})[f"{spec}_seq{a}"] = s
    loci = pos[2:] or sorted(new, key=lambda l: int(l[1:]))
    v2 = work / "polish" / "aln_v2"
    tmp = v2 / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)

    def one(locus):
        dst = v2 / f"{locus}.fasta.gz"
        if dst.exists():
            return locus, "done", True
        orig = read_fa(aln / f"{locus}.fasta.gz")
        recs = new[locus]
        if locus not in lenchg:
            out = dict(orig)
            for n, s in recs.items():
                row, it = list(orig[n]), iter(s)
                for i, c in enumerate(row):
                    if c not in "-?":
                        row[i] = next(it)
                out[n] = "".join(row)
            how = "columns"
        elif method == "add":
            base, add = tmp / f"{locus}.base.fa", tmp / f"{locus}.add.fa"
            base.write_text(fa_text({k: v for k, v in orig.items() if k not in recs}))
            add.write_text(fa_text(recs))
            got = mafft(["--add", str(add), "--thread", threads], [str(base)])
            out = {k: got[k] for k in orig}
            how = "mafft_add"
        else:
            raw = tmp / f"{locus}.raw.fa"
            raw.write_text(fa_text({k: recs.get(k, v.replace("-", "").replace("?", "")) for k, v in orig.items()
                                    if recs.get(k, v.replace("-", "").replace("?", ""))}))
            got = mafft(["--auto", "--thread", threads], [str(raw)])
            width = len(next(iter(got.values())))
            out = {k: got.get(k, "-" * width) for k in orig}
            how = "mafft_full"
        ok = all(v.replace("-", "").replace("?", "").upper() ==
                 recs.get(k, orig[k].replace("-", "").replace("?", "")).upper() for k, v in out.items())
        if ok:
            with gzip.open(dst, "wt") as o:
                o.write(fa_text(out))
        return locus, how, ok

    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(one, loci))
    bad = [r for r in res if not r[2]]
    with open(v2 / "checksums.tsv", "w") as o:
        o.write("locus\tmethod\tfasta_sha256\n")
        for f in sorted(v2.glob("*.fasta.gz"), key=lambda p: int(p.name.split(".")[0][1:])):
            h = hashlib.sha256(gzip.open(f).read()).hexdigest()
            m = next((r[1] for r in res if r[0] == f.name.split(".")[0]), "earlier run")
            o.write(f"{f.name.split('.')[0]}\t{m}\t{h}\n")
    print(f"{len(res)} loci; failed checks: {len(bad)} {[r[0] for r in bad][:10]}")


if __name__ == "__main__":
    main()
