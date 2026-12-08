"""Write version-2 alignments for touched loci and compare gene trees.

Realignment (pilot shortcut): a locus whose edits are all same-length gets
the edited bases written into its existing columns. A locus with any length
change has its edited records removed and re-added with `mafft --add`
(profile realignment; production plans a full realignment). Every v2 record
is checked: degapped, it equals the edited (or untouched) haplotype.

Trees: FastTree -nt -gtr on the original, on the original with rows shuffled
(control for FastTree's own input-order noise), and on v2, for the TOP loci
with most edits. Reports normalised Robinson-Foulds distances and, for each
edited specimen, the seq1-seq2 patristic distance and whether they are
sisters, before and after.

Usage: python realign_trees.py <pilot_dir> <alignments_dir> <top_n> [--top-only]
With --top-only, loci needing mafft are realigned only if they are among the
top_n tree loci (same-length loci are always written).
"""
import gzip
import json
import random
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

P, A, TOP = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
TOP_ONLY = "--top-only" in sys.argv
OUT = P / "polish"
V2 = OUT / "aln_v2"
TR = OUT / "trees"
V2.mkdir(exist_ok=True)
TR.mkdir(exist_ok=True)
edits = json.load(open(OUT / "edits.json"))


def read_fa(path, gz=False):
    d, n = {}, None
    with (gzip.open(path, "rt") if gz else open(path)) as fh:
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


# edited ungapped haplotypes
new = {}
for f in OUT.glob("*.seq?.fa"):
    spec, a = f.name.split(".")[0], f.name.split(".")[1][-1]
    for locus, s in read_fa(f).items():
        new[locus, f"{spec}_seq{a}"] = s

by_locus = defaultdict(list)
for e in edits:
    by_locus[e["locus"]].append(e)


def realign(locus):
    orig = read_fa(A / f"{locus}.fasta.gz", gz=True)
    recs = {n: s for (l, n), s in new.items() if l == locus}
    lenchg = any(e["type"] == "indel" for e in by_locus[locus])
    if not lenchg:
        out = dict(orig)
        for n, s in recs.items():
            row, it = list(orig[n]), iter(s)
            for i, c in enumerate(row):
                if c not in "-?":
                    row[i] = next(it)
            out[n] = "".join(row)
        method = "columns"
    else:
        base = {k: v for k, v in orig.items() if k not in recs}
        bp, ap = TR / f"{locus}.base.fa", TR / f"{locus}.add.fa"
        write_fa(base, bp)
        write_fa(recs, ap)
        res = subprocess.run(["mafft", "--add", str(ap), "--thread", "2", "--quiet", str(bp)],
                             capture_output=True, text=True, check=True)
        got = {}
        n = None
        for line in res.stdout.splitlines():
            if line.startswith(">"):
                n = line[1:].strip()
                got[n] = []
            else:
                got[n].append(line.strip().upper())
        got = {k: "".join(v) for k, v in got.items()}
        out = {k: got[k] for k in orig}  # original order
        method = "mafft_add"
    # check every record
    ok = True
    for k, v in out.items():
        want = recs.get(k, orig[k].replace("-", "").replace("?", "").upper())
        if v.replace("-", "").replace("?", "").upper() != want.upper():
            ok = False
    write_fa(out, V2 / f"{locus}.fasta")
    return locus, method, ok, len(next(iter(orig.values()))), len(next(iter(out.values())))


top = [l for l, _ in Counter(e["locus"] for e in edits).most_common(TOP)]
todo = sorted(by_locus, key=lambda l: int(l[1:]))
if TOP_ONLY:
    todo = [l for l in todo if l in top or not any(e["type"] == "indel" for e in by_locus[l])]
    print(f"--top-only: {len(by_locus) - len(todo)} loci with length changes left for the full run")
with ThreadPoolExecutor(8) as ex:
    rows = list(ex.map(realign, todo))
bad = [r for r in rows if not r[2]]
print(f"v2 alignments: {len(rows)} loci ({Counter(r[1] for r in rows)}); failed checks: {len(bad)} {bad[:5]}")
print(f"columns added by realignment: {sum(r[4] - r[3] for r in rows)} across {sum(1 for r in rows if r[4] != r[3])} loci")
json.dump(rows, open(OUT / "realign.json", "w"))

# --- trees


def fasttree(src, dst):
    with open(dst, "w") as o:
        subprocess.run(["FastTree", "-nt", "-gtr", "-quiet", "-nopr", src], stdout=o,
                       stderr=subprocess.DEVNULL, check=True)


jobs = []
for l in top:
    orig = read_fa(A / f"{l}.fasta.gz", gz=True)
    keep = [k for k, v in orig.items() if v.strip("-N?")]
    write_fa({k: orig[k] for k in keep}, TR / f"{l}.orig.fa")
    sh = keep[:]
    random.Random(1).shuffle(sh)
    write_fa({k: orig[k] for k in sh}, TR / f"{l}.shuf.fa")
    v2 = read_fa(V2 / f"{l}.fasta")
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
