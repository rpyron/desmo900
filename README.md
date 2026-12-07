# desmo900

Locus alignments for reconstructing gene trees in *Desmognathus*. The merge joins the two AHE sequencing batches (T582 and T613) from [Pyron et al. (2022)](https://doi.org/10.1002/ece3.8574). The [original Dryad release](https://doi.org/10.5061/dryad.f4qrfj6x8) contains the published trees and alignments.

## Using a locus

- Look up a locus such as **L1** in the [locus table](data/loci.tsv). Each row identifies its two source files, allele records, alignment width, join method and sequence checksums. Locus IDs follow the original key, with gaps at L16 and L202.
- Each compressed FASTA has one row per source allele. For example, `I8455_seq1` and `I8455_seq2` are the two allele records for specimen I8455. [The ID table](data/sequence-ids.tsv) gives the original header. Allele numbers are local to a specimen and locus. Species names and terminal-group assignments can be associated with these IDs independently.

## How the loci were merged

1. Use the [supplied key](data/desmo900_loci.csv) to identify groups shared by T582 and T613. Compare the batch consensus sequences with BLASTN, taking the highest-scoring cross-batch pair in each keyed group. L1 pairs T582 L23 with T613 L25. L2 pairs T582 L87 with T613 L102. Both retain the longer overlapping sequence. Groups 16 and 202 have entries only from T613. [The match table](data/matches.tsv) includes the alternate hits and seven additional pairs outside the key with at least 90% identity and 70% coverage of each sequence in one alignment. The primary set contains the 233 keyed groups. Identity in the best local match is at least 98.02% for every selected pair.
2. Join the two original alignments with MAFFT `mafft-profile`, retaining each batch's internal alignment. Check each resulting allele against its ungapped source sequence. The merge retains every original allele record, including empty ones.
3. L151 is the exception. T582 L109 and T613 L129 share only a short exact overlap, so the last 127 columns of the first are joined directly to the first 127 of the second. The majority-base consensuses match exactly and the overlap occurs once in each profile. All source columns and both within-batch alignments are kept.
4. Drop the 8 specimens listed in the [exclusion table](data/excluded.tsv): two marked REMOVE and six marked FAILED in the specimen workbook (`source/desmo900.xlsx`). This leaves 896 specimens (1,792 allele records per locus), including specimens omitted from the publication's primary analyses. Columns left with only gaps would be dropped; none were.
5. Write the 233 alignments as gzip FASTAs, 560,050 columns in total. The SHA-256 column in the locus table covers each **decompressed** FASTA.

These are unfiltered alignments and the input for quality checks.

## Reproducing the data

The merge used Python 3.11.18, NumPy 2.4.6, MAFFT 7.526 and NCBI BLAST+ 2.17.0. The project cache holds the two original batch directories and the original key under `source/`, and the merged FASTAs under `alignments/`. The source directory also holds the specimen and accession workbooks. Any directory containing the inputs can serve as the working cache. The Zenodo archive is pending.

On a new machine, install MAFFT and BLAST+ and Python 3.11 or later (e.g. `brew install mafft blast python@3.11`) and create a Python environment with NumPy:

```sh
python3.11 -m venv .venv
.venv/bin/pip install numpy==2.4.6
```

To confirm that a Dropbox copy of the alignments matches this repository:

```sh
CACHE="$HOME/Dropbox/Projects/desmo900"
tail -n +2 data/loci.tsv | while IFS=$'\t' read -r locus _ _ _ _ _ _ _ _ sha; do
  [ "$(gzip -dc "$CACHE/alignments/$locus.fasta.gz" | shasum -a 256 | cut -d' ' -f1)" = "$sha" ] || echo "mismatch $locus"
done
```

To rebuild, set the input cache and a fresh output directory from the repository root, then run:

```sh
CACHE="$HOME/Dropbox/Projects/desmo900"
OUT="$PWD/cache/rebuild"
mkdir -p "$OUT"
.venv/bin/python scripts/match.py "$CACHE/source" "$OUT/matches.tsv"
.venv/bin/python scripts/merge.py "$CACHE/source" "$OUT/matches.tsv" "$OUT" \
  --exclude data/excluded.tsv
```

The merge writes the alignments, the locus table and the specimen/allele IDs to the output directory.

## GSM24116 mapped reads

The [BAM](data/gsm24116/GSM24116.ahe.bam) and its [CSI index](data/gsm24116/GSM24116.ahe.bam.csi) preserve the reads available for rebuilding GSM24116 (*Desmognathus lutra*) at the AHE loci. Pegasus job 138861432 mapped the May and August 2025 Illumina reads to the *D. fuscus* reference `aDesFus1-2.1.fasta` and retained alignments overlapping padded AHE targets. The BAM contains both read groups and duplicate flags. Its coordinates refer to the genome. GSM24116 is outside the current merged locus FASTAs.

```sh
samtools quickcheck -v data/gsm24116/GSM24116.ahe.bam
samtools idxstats data/gsm24116/GSM24116.ahe.bam
```
