"""Screen the original merged loci and write undecided, original-coordinate intervals."""
import argparse
import csv
import gzip
import hashlib
import os
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from openpyxl import load_workbook
from profiles import records

DNA = np.frombuffer(b"ACGT", dtype="u1")
GAP = ord("-")
WINDOW = 20
FIELDS = (
    "locus specimen start end record_1 record_2 signal rare_calls_1 rare_calls_2 "
    "comparable_core pair_differences one_copy_gap_columns left_flank_called "
    "right_flank_called flank_differences nearby_repeat_1 nearby_repeat_2 "
    "review_status outcome_1 outcome_2 biosample"
).split()


def seed_intervals(sites, minimum):
    """Merge overlapping seeds containing the minimum number of events in 20 columns."""
    if len(sites) < minimum:
        return []
    last = minimum - 1
    starts = np.flatnonzero(sites[last:] - sites[:len(sites) - last] < WINDOW)
    intervals = []
    for index in starts:
        lo, hi = int(sites[index]), int(sites[index + last]) + 1
        if intervals and lo < intervals[-1][1]:
            intervals[-1] = (intervals[-1][0], hi)
        else:
            intervals.append((lo, hi))
    return intervals


def nearby_repeat(sequence, lo, hi):
    """Look for a full, callable 10–20 bp word in the adjacent 50 ungapped bases."""
    word = sequence[lo:hi].tobytes().replace(b"-", b"")
    if not 10 <= len(word) <= 20 or set(word) - set(b"ACGT"):
        return "."
    left = sequence[:lo].tobytes().replace(b"-", b"")[-50:]
    right = sequence[hi:].tobytes().replace(b"-", b"")[:50]
    hits = [side for side, flank in (("left", left), ("right", right)) if word in flank]
    return "+".join(hits) if hits else "none"


def specimen_rows(locus, specimen, names, seqs, called, rare, biosample):
    paired = len(names) == 2
    columns = np.flatnonzero(np.any(seqs != GAP, axis=0))
    if not len(columns):
        return []
    rare = rare[:, columns]
    seeds = []
    for i in range(len(names)):
        seeds.extend((lo, hi, "rare_" + str(i + 1)) for lo, hi in
                     seed_intervals(np.flatnonzero(rare[i]), 4))
    common = called[0, columns]
    if paired:
        common = common & called[1, columns]
        differences = common & (seqs[0, columns] != seqs[1, columns])
        for lo, hi in seed_intervals(np.flatnonzero(differences), 6):
            left = slice(max(0, lo - WINDOW), lo)
            right = slice(hi, hi + WINDOW)
            if (common[left].sum() >= 10 and common[right].sum() >= 10 and
                    differences[left].sum() + differences[right].sum() <= 2):
                seeds.append((lo, hi, "pair_burst"))
    regions = []
    for lo, hi, signal in sorted(seeds):
        if regions and lo < regions[-1][1]:
            regions[-1][1] = max(regions[-1][1], hi)
            regions[-1][2].add(signal)
        else:
            regions.append([lo, hi, {signal}])

    rows = []
    for lo, hi, signals in regions:
        first, stop = int(columns[lo]), int(columns[hi - 1]) + 1
        left = slice(max(0, lo - WINDOW), lo)
        right = slice(hi, hi + WINDOW)
        core = columns[lo:hi]
        gap_count = int(((seqs[0, core] == GAP) ^ (seqs[1, core] == GAP)).sum()) if paired else "."
        rows.append([
            locus, specimen, first + 1, stop, names[0], names[1] if paired else ".",
            "+".join(sorted(signals)), int(rare[0, lo:hi].sum()),
            int(rare[1, lo:hi].sum()) if paired else ".",
            int(common[lo:hi].sum()) if paired else ".",
            int(differences[lo:hi].sum()) if paired else ".", gap_count,
            int(common[left].sum()), int(common[right].sum()),
            int(differences[left].sum() + differences[right].sum()) if paired else ".",
            nearby_repeat(seqs[0], first, stop),
            nearby_repeat(seqs[1], first, stop) if paired else ".",
            "pending", "", "" if paired else ".", biosample,
        ])
    return rows


def scan_locus(row, folder, accessions):
    locus = row["locus"]
    raw = gzip.decompress((folder / (locus + ".fasta.gz")).read_bytes())
    if hashlib.sha256(raw).hexdigest() != row["fasta_sha256"]:
        raise ValueError(f"Original FASTA checksum mismatch at {locus}")
    names, matrix = records(raw)
    seqs = matrix.view("u1")
    batch = int(row["batch_allele_records"])
    expected_extra = ["GSM24116"] if int(row["GSM24116_called"]) else []
    if (batch % 2 or seqs.shape[1] != int(row["alignment_columns"]) or
            names[batch:] != expected_extra):
        raise ValueError(f"Unexpected locus dimensions or additional specimen at {locus}")
    for first, second in zip(names[:batch:2], names[1:batch:2]):
        if not first.endswith("_seq1") or second != first[:-1] + "2":
            raise ValueError(f"Unexpected allele pair at {locus}: {first}, {second}")

    called = np.isin(seqs, DNA)
    covered = (called[:batch:2] | called[1:batch:2]).sum(axis=0) >= 20
    rare = np.zeros_like(called)
    for base in DNA:
        present = seqs == base
        carriers = (present[:batch:2] | present[1:batch:2]).sum(axis=0)
        rare |= present & (carriers <= 2) & covered

    rows = []
    for i in range(0, len(names), 2):
        specimen = names[i].removesuffix("_seq1")
        rows.extend(specimen_rows(locus, specimen, names[i:i+2], seqs[i:i+2], called[i:i+2],
                                  rare[i:i+2], accessions.get(specimen, ".")))
    return rows


def biosamples(path):
    samples = defaultdict(set)
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        values = iter(workbook.active.values)
        header = next(values)
        specimen_col, accession_col = header.index("FSU"), header.index("Accession")
        for row in values:
            accession = str(row[accession_col] or "").strip()
            if row[specimen_col] and accession.startswith("SAM"):
                samples[str(row[specimen_col]).strip()].add(accession)
    finally:
        workbook.close()
    return {specimen: ",".join(sorted(ids)) for specimen, ids in samples.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path, help="Project cache containing alignments/ and source/")
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    project = Path(__file__).resolve().parents[1]
    with (project / "data/loci.tsv").open() as stream:
        loci = list(csv.DictReader(stream, delimiter="\t"))
    folder = args.cache / "alignments"
    if {p.name for p in folder.glob("*.fasta.gz")} != {r["locus"] + ".fasta.gz" for r in loci}:
        raise ValueError("Input locus set differs from the original locus inventory")
    scan = partial(scan_locus, folder=folder, accessions=biosamples(args.cache / "source/accessions.xlsx"))
    counts = Counter()
    with NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                for candidates in pool.map(scan, loci):
                    writer.writerows(candidates)
                    counts.update(r[6] for r in candidates)
            stream.flush()
            os.replace(tmp, args.output)
        finally:
            tmp.unlink(missing_ok=True)
    print(f"Screened {len(loci)} loci. Wrote {sum(counts.values())} candidate intervals.")


if __name__ == "__main__":
    main()
