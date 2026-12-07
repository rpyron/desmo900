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

## Set up the checkpoint on another machine

Clone this repository and make the Dropbox project cache available locally. The cache contains the two original batch directories, locus key and specimen workbooks under `source/`, and the 233 merged FASTAs under `alignments/`. Set `CACHE` to the machine's local path to that directory.

```sh
git clone https://github.com/rpyron/desmo900.git
cd desmo900
CACHE="$HOME/Dropbox/Projects/desmo900"
python3.11 scripts/verify_checkpoint.py "$CACHE"
```

The verifier uses only the Python 3.11 standard library. It checks the source inputs named in the locus table, the decompressed merged FASTAs and the correspondence between retained specimen IDs and the read manifest.

## Reproducing the merged baseline

The merge used Python 3.11.18, NumPy 2.4.6, MAFFT 7.526 and NCBI BLAST+ 2.17.0. On a new machine, install Python 3.11, MAFFT and BLAST+ (for example, `brew install python@3.11 mafft blast` on macOS) and create the environment:

```sh
python3.11 -m venv .venv
.venv/bin/pip install numpy==2.4.6
```

From the repository root, rebuild into a fresh output directory:

```sh
CACHE="$HOME/Dropbox/Projects/desmo900"
OUT="$PWD/cache/rebuild"
mkdir -p "$OUT"
.venv/bin/python scripts/match.py "$CACHE/source" "$OUT/matches.tsv"
.venv/bin/python scripts/merge.py "$CACHE/source" "$OUT/matches.tsv" "$OUT" \
  --exclude data/excluded.tsv
```

The merge writes the alignments, the locus table and the specimen/allele IDs to the output directory.

## Read sources and rebuild pilots

The [verified read manifest](data/read-sources.tsv) has one row per retained specimen. It records 895 public SRA run assignments and I8457's original-record carry-forward. The main 893 runs were matched by workbook BioSample within the five AHE BioProjects listed in the 2022 paper. The two museum specimens share a BioSample, and their vouchers identify separate runs in PRJNA743148. The public SRA endpoints returned the recorded `sra_bytes` on 2026-12-07. The 20 calibration runs were downloaded and decoded. Treat `declared_layout` as archive metadata and preserve both mates and singleton reads when decoding with `fasterq-dump --split-3`.

The recorded pilot tools were SRA Toolkit 3.4.1, minimap2 2.31-r1302, samtools 1.25 and WhatsHap 2.8 under Python 3.11.18. The pilots mapped reads to the two specimen-specific locus reference panels, counted deduplicated fragments with mapping and base quality of at least 20, and phased SNPs and simple non-overlapping indels with WhatsHap.

- The [calibration cohort](data/pilot/cohort.tsv) had three controls, 12 calibration specimens and five held-out specimens. All 4,660 specimen–locus pairs yielded calls, covering 97.51% of the chosen mapping-reference positions. The [threshold comparison](data/pilot/calling-thresholds.tsv) uses `baseline` for minimum depth 6, minor count 3 and minor fraction 20%. Each alternative changes one of those thresholds. `both` and `conflict` count joint calls and disagreements across the two mappings. Read-half checks cover L1, L11, L27 and L151.
- [Original genotype agreement](data/pilot/original-agreement.tsv) was 99.92% at comparable A/C/G/T positions, ignoring allele order. Of 7,852 disagreements, 6,229 reproduced on the alternate reference and 828 reverted to the original. The comparison excludes ambiguous bases, alignment gaps, indels and phase.
- The [phase support summary](data/pilot/phase-support.tsv) counts cuts between adjacent markers within each WhatsHap phase set. The proposed audit requires three supporting fragments and 80% agreement among informative fragments. The WhatsHap, Lemmon phaser and local assembly pilots left the main blocks at I21966 L11 and I30899 L151 disconnected. The [three exploratory tree comparisons](data/pilot/tree-sensitivity.tsv) kept the same nearest background allele sets under both tested joins.

This checkpoint reproduces the merged baseline and records the pilot results. Production rebuild code and the export rule for unresolved phase and missing genotypes are still pending.

## GSM24116 mapped reads

The [BAM](data/gsm24116/GSM24116.ahe.bam) and its [CSI index](data/gsm24116/GSM24116.ahe.bam.csi) preserve the reads available for rebuilding GSM24116 (*Desmognathus lutra*) at the AHE loci. Pegasus job 138861432 mapped the May and August 2025 Illumina reads to the *D. fuscus* reference `aDesFus1-2.1.fasta` and retained alignments overlapping padded AHE targets. The BAM contains both read groups and duplicate flags. Its coordinates refer to the genome. GSM24116 is outside the current merged locus FASTAs.

In the [direct locus-remapping pilot](data/pilot/gsm24116-coverage.tsv), reads retained in the BAM yielded genotype calls over at least half of the consensus reference in 223 of 233 loci, including 219 at 80% or more. Overall, 490,494 of 523,476 reference positions were callable. The pilot assessed genotype callability before phasing or alignment export.

```sh
samtools quickcheck -v data/gsm24116/GSM24116.ahe.bam
samtools idxstats data/gsm24116/GSM24116.ahe.bam
```
