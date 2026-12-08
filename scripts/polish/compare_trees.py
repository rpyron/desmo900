"""Compare gene trees before and after polishing.

For each locus given: FastTree -nt -gtr on the original alignment, on the
original with rows shuffled (control for FastTree's input-order noise) and on
the version-2 alignment from realign.py. Reports normalised Robinson-Foulds
distances and, for each specimen edited at the locus, the seq1-seq2 patristic
distance and whether the two alleles are sisters. Writes polish/trees/ and
polish/trees.json.

Usage: python compare_trees.py <work_dir> <alignments_dir> <locus> [<locus> ...]
"""
import gzip
import json
import random
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

W, A = Path(sys.argv[1]), Path(sys.argv[2])
top = sys.argv[3:]
OUT = W / "polish"
TR = OUT / "trees"
TR.mkdir(parents=True, exist_ok=True)
edits = []
with open(OUT / "edits.tsv") as fh:
    cols = next(fh).rstrip("\n").split("\t")
    for line in fh:
        edits.append(dict(zip(cols, line.rstrip("\n").split("\t"))))


def read_fa(path):
    d, n = {}, None
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                n = line[1:].split()[0]
                d[n] = []
            elif n:
                d[n].append(line)
    return {k: "".join(v) for k, v in d.items()}


def write_fa(d, path):
    with open(path, "w") as o:
        for k, v in d.items():
            o.write(f">{k}\n{v}\n")


def fasttree(src, dst):
    with open(dst, "w") as o:
        subprocess.run(["FastTree", "-nt", "-gtr", "-quiet", "-nopr", src], stdout=o,
                       stderr=subprocess.DEVNULL, check=True)


jobs = []
for l in top:
    orig = read_fa(A / f"{l}.fasta.gz")
    keep = [k for k, v in orig.items() if v.strip("-N?")]
    write_fa({k: orig[k] for k in keep}, TR / f"{l}.orig.fa")
    sh = keep[:]
    random.Random(1).shuffle(sh)
    write_fa({k: orig[k] for k in sh}, TR / f"{l}.shuf.fa")
    v2 = read_fa(OUT / "aln_v2" / f"{l}.fasta.gz")
    write_fa({k: v2[k] for k in keep}, TR / f"{l}.v2.fa")
    for t in ("orig", "shuf", "v2"):
        jobs.append((str(TR / f"{l}.{t}.fa"), str(TR / f"{l}.{t}.tre")))
with ThreadPoolExecutor(9) as ex:
    list(ex.map(lambda j: fasttree(*j), jobs))


def parse(nwk):
    """Return (parent, branch length, leaf names) for a Newick string."""
    parent, blen, name = {}, {}, {}
    stack, cur, nid = [], 0, 1
    i = 0
    tok = ""
    root = 0
    cur = root
    while i < len(nwk):
        c = nwk[i]
        if c == "(":
            parent[nid] = cur
            stack.append(cur)
            cur = nid
            nid += 1
            i += 1
        elif c in ",)":
            if c == ",":
                cur = stack[-1]
                parent[nid] = cur
                cur = nid
                nid += 1
            else:
                cur = stack.pop()
            i += 1
        elif c == ";":
            break
        else:
            j = i
            while j < len(nwk) and nwk[j] not in ",();":
                j += 1
            tok = nwk[i:j]
            if ":" in tok:
                nm, bl = tok.rsplit(":", 1)
                blen[cur] = float(bl)
            else:
                nm = tok
            if nm and not nm.replace(".", "").isdigit():
                name[cur] = nm
            i = j
    return parent, blen, name


def splits(tree):
    parent, _, name = tree
    kids = defaultdict(list)
    for k, p in parent.items():
        kids[p].append(k)
    leaves = sorted(name.values())
    idx = {n: i for i, n in enumerate(leaves)}
    out = set()

    def rec(n):
        if n in name:
            return 1 << idx[name[n]]
        m = 0
        for k in kids[n]:
            m |= rec(k)
        out.add(m)
        return m

    sys.setrecursionlimit(100000)
    full = rec(0)
    norm = {min(s, full ^ s) for s in out if bin(s).count("1") > 1 and bin(full ^ s).count("1") > 1}
    return norm


def rf(t1, t2):
    s1, s2 = splits(t1), splits(t2)
    return len(s1 ^ s2) / max(1, len(s1) + len(s2))


def pair_info(tree, a, b):
    parent, blen, name = tree
    leaf = {v: k for k, v in name.items()}
    if a not in leaf or b not in leaf:
        return None

    def path(n):
        p = [n]
        while n in parent:
            n = parent[n]
            p.append(n)
        return p

    pa, pb = path(leaf[a]), path(leaf[b])
    sb = set(pb)
    lca = next(n for n in pa if n in sb)
    d = sum(blen.get(n, 0) for n in pa[:pa.index(lca)]) + sum(blen.get(n, 0) for n in pb[:pb.index(lca)])
    sister = parent.get(leaf[a]) == parent.get(leaf[b])
    return d, sister


report = []
for l in top:
    T = {t: parse(open(TR / f"{l}.{t}.tre").read().strip()) for t in ("orig", "shuf", "v2")}
    specs = sorted({e["spec"] for e in edits if e["locus"] == l})
    pairs = []
    for s in specs:
        b = pair_info(T["orig"], f"{s}_seq1", f"{s}_seq2")
        c = pair_info(T["shuf"], f"{s}_seq1", f"{s}_seq2")
        a = pair_info(T["v2"], f"{s}_seq1", f"{s}_seq2")
        types = sorted({e["type"] for e in edits if e["locus"] == l and e["spec"] == s})
        pairs.append({"spec": s, "types": types, "before": b, "control": c, "after": a})
    report.append({"locus": l, "n_edits": sum(1 for e in edits if e["locus"] == l),
                   "rf_control": round(rf(T["orig"], T["shuf"]), 4),
                   "rf_edit": round(rf(T["orig"], T["v2"]), 4), "pairs": pairs})
    print(f"{l}: {report[-1]['n_edits']} edits  RF orig-vs-shuffled {report[-1]['rf_control']:.3f}  "
          f"RF orig-vs-v2 {report[-1]['rf_edit']:.3f}")
    for p in pairs:
        f = lambda x: f"{x[0]:.4f}{' sis' if x[1] else ''}" if x else "-"
        print(f"   {p['spec']:7s} {','.join(p['types']):22s} seq1-seq2 distance: before {f(p['before'])}  "
              f"shuffled {f(p['control'])}  after {f(p['after'])}")
json.dump(report, open(OUT / "trees.json", "w"), indent=1)
