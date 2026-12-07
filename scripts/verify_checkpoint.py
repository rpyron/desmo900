"""Verify the portable merge checkpoint against a local Dropbox cache."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / "data"


def table(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def verify_reads():
    specimens = {row["specimen"] for row in table(DATA / "sequence-ids.tsv")}
    sources = table(DATA / "read-sources.tsv")
    if len(sources) != len(specimens) or {row["specimen"] for row in sources} != specimens:
        raise ValueError("Read sources must list each retained specimen exactly once")
    originals = [row for row in sources if row["input"] == "original"]
    runs = [row for row in sources if row["input"] == "sra"]
    if [row["specimen"] for row in originals] != ["I8457"] or len(runs) + 1 != len(sources):
        raise ValueError("I8457 must be the sole original-record carry-forward")
    if len({row["run"] for row in runs}) != len(runs):
        raise ValueError("An SRA run was assigned more than once")
    for row in runs:
        if not all(row[key] for key in ("run", "biosample", "bioproject")) or int(row["sra_bytes"]) <= 0:
            raise ValueError(f"Incomplete SRA assignment for {row['specimen']}")
    return len(runs)


def verify_cache(cache):
    source = cache / "source"
    for name in ("accessions.xlsx", "desmo900.xlsx"):
        if not (source / name).is_file():
            raise FileNotFoundError(source / name)
    if (source / "desmo900_loci.csv").read_bytes() != (DATA / "desmo900_loci.csv").read_bytes():
        raise ValueError("Dropbox locus key differs from the tracked copy")

    loci = table(DATA / "loci.tsv")
    verified = set()
    for row in loci:
        for batch in ("T582", "T613"):
            path = source / batch / "TrimmedAlignments" / (row[batch] + ".fasta")
            expected = row["sha256_" + batch]
            if (path, expected) not in verified:
                with path.open("rb") as fasta:
                    if hashlib.file_digest(fasta, "sha256").hexdigest() != expected:
                        raise ValueError(f"Source checksum mismatch: {path}")
                verified.add((path, expected))
        path = cache / "alignments" / (row["locus"] + ".fasta.gz")
        with gzip.open(path, "rb") as fasta:
            if hashlib.file_digest(fasta, "sha256").hexdigest() != row["fasta_sha256"]:
                raise ValueError(f"Merged checksum mismatch: {path}")
    return len(verified), len(loci)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="Directory containing source/ and alignments/")
    args = parser.parse_args()
    try:
        runs = verify_reads()
        sources, loci = verify_cache(args.cache)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    print(f"Verified {sources} source FASTAs, {loci} merged FASTAs, and {runs} SRA assignments plus I8457.")
