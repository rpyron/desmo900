"""Build a versioned set of alignments from the reviewed, original-coordinate manifest."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from profiles import records


DATA = Path(__file__).resolve().parents[1] / "data"


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def realign(window):
    sequences = [row.tobytes().replace(b"-", b"") for row in window]
    unique = list(dict.fromkeys(s for s in sequences if s))
    fasta = b"".join(b">s%d\n%s\n" % (i, s) for i, s in enumerate(unique))
    result = subprocess.run(
        ["mafft", "--quiet", "--nuc", "--retree", "2", "--maxiterate", "0",
         "--thread", "1", "-"], input=fasta, stdout=subprocess.PIPE, check=True,
    )
    ids, matrix = records(result.stdout)
    aligned = {unique[int(i[1:])]: row.tobytes() for i, row in zip(ids, matrix)}
    if len(aligned) != len(unique) or any(row.replace(b"-", b"") != s for s, row in aligned.items()):
        raise ValueError("Local alignment changed a nucleotide sequence")
    aligned[b""] = b"-" * matrix.shape[1]
    return np.frombuffer(b"".join(aligned[s] for s in sequences), dtype="S1").reshape(len(sequences), -1)


def clean_fasta(source, edits):
    names, matrix = records(source)
    matrix = matrix.copy()
    width = matrix.shape[1]
    windows = []
    for edit in edits:
        start, end = int(edit["edit_start"]) - 1, int(edit["edit_end"])
        if not 0 <= start < end <= width:
            raise ValueError(f"Invalid coordinates in {edit}")
        if edit["action"] == "realign":
            windows.append((start, end))
            continue
        tip = edit["specimen"] + "_" + edit["allele"]
        segment = matrix[names.index(tip), start:end]
        before, after = edit["original_bases"].encode(), edit["cleaned_bases"].encode()
        if segment.tobytes() != before or len(before) != len(after):
            raise ValueError(f"Edit disagrees with the original sequence of {tip}")
        if edit["action"] == "mask" and after != b"N" * len(before):
            raise ValueError(f"Invalid mask for {tip}")
        if edit["action"] == "repair" and set(after) - set(b"ACGT"):
            raise ValueError(f"Invalid replacement for {tip}")
        segment[:] = np.frombuffer(after, dtype="S1")

    # Working right to left keeps every interval in the original coordinates.
    boundary = width
    for start, end in sorted(windows, reverse=True):
        if end > boundary:
            raise ValueError("Overlapping realignment windows")
        local = realign(matrix[:, start:end])
        matrix = np.concatenate((matrix[:, :start], local, matrix[:, end:]), axis=1)
        boundary = start
    return b"".join(b">" + name.encode() + b"\n" + row.tobytes() + b"\n"
                    for name, row in zip(names, matrix))


def build(alignments, target):
    if target.exists():
        raise FileExistsError(f"Choose a new output directory: {target}")
    loci = read_table(DATA / "loci.tsv")
    actions = {row["locus"]: [] for row in loci}
    expected = {locus + ".fasta.gz" for locus in actions}
    if {p.name for p in alignments.glob("*.fasta.gz")} != expected:
        raise ValueError("Input locus set differs from data/loci.tsv")
    for edit in read_table(DATA / "cleaning-manifest.tsv"):
        if edit["action"] in {"realign", "mask", "repair"}:
            actions[edit["locus"]].append(edit)
        elif edit["action"] not in {"keep", "keep_flagged"}:
            raise ValueError(f"Unknown action in {edit}")

    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as scratch:
        output = Path(scratch) / "release"
        output.mkdir()
        with (output / "checksums.tsv").open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["locus", "original_fasta_sha256", "cleaned_fasta_sha256"])
            for row in loci:
                locus = row["locus"]
                path = alignments / (locus + ".fasta.gz")
                dest = output / path.name
                source = gzip.decompress(path.read_bytes())
                digest = hashlib.sha256(source).hexdigest()
                if digest != row["fasta_sha256"]:
                    raise ValueError(f"Input checksum mismatch at {locus}")
                if actions[locus]:
                    cleaned = clean_fasta(source, actions[locus])
                    dest.write_bytes(gzip.compress(cleaned, compresslevel=6, mtime=0))
                    new_digest = hashlib.sha256(cleaned).hexdigest()
                else:
                    shutil.copyfile(path, dest)
                    new_digest = digest
                if hashlib.sha256(gzip.decompress(dest.read_bytes())).hexdigest() != new_digest:
                    raise ValueError(f"Output checksum mismatch at {locus}")
                writer.writerow([locus, digest, new_digest])
        output.rename(target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignments", type=Path, help="Original merged FASTAs")
    parser.add_argument("output", type=Path, help="New directory for cleaned FASTAs and checksums")
    args = parser.parse_args()
    build(args.alignments, args.output)
