# Short-tract quality assessment

The [review queue](data/qc/review-queue.tsv) identifies 469 short intervals in 323 specimens across 159 loci. These are allele-specific candidates for read review. The original merged FASTAs remain the coordinate reference. The results below apply to these candidates. The masking thresholds are proposed for production use.

## What the scan covers

One pass over all 233 alignments took 3.8 seconds on the project machine with four workers. It screened both AHE allele records of all 904 batch specimens. The separately projected, unphased GSM24116 sequence has a different source and is outside this assembler-error screen.

- The [rare-base inventory](data/qc/tracts.tsv.gz) contains 16,408 intervals; 8,973 have fewer than five callable bases in at least one 20-column flank. Its [focused subset](data/qc/focused.tsv) contains 279 internal, discordant intervals. See the [scan criteria](README.md#short-tracts-in-individual-ahe-alleles).
- A second screen compares the two alleles directly, independently of population base frequencies. It finds 259 intervals of 10–20 columns with at least six differences, both copies fully callable through the interval, and at least 15 comparable bases in each 20-column flank with at most two flanking differences combined. The entire focal tract recurs within 50 columns on either side, and the partner tract does not recur in its own flanks. Clusters longer than 20 columns after joining overlapping seeds are outside this second screen. The queue records how many other specimens carry the focal word at the same aligned positions.
- Merging intersecting intervals on the same specimen, allele and locus gives 16,548 broad candidates in 832 specimens across 232 loci. For read review, combining the **focused** rare-base subset with the copy screen gives 210 focused-only, 190 copy-only and 69 overlapping intervals. This prioritizes local defects. The screens can miss isolated errors, shared errors, and errors in sparsely covered sequence. A flag is insufficient evidence for editing.

To regenerate both source inventories, run the existing scan with `--copies` as well as `--focused`:

```sh
python3 scripts/scan_tracts.py "$CACHE/alignments" "$OUT/tracts.tsv" \
  --focused "$OUT/focused.tsv" --copies "$OUT/copies.tsv" --threads 4
```

## Focused check

Local realignment left **396 of 469** short stretches on the review list. Another 20 showed only the broader rare-base signal, and 53 met neither rule. The 396 stretches occur in 287 specimens at 144 loci. They include all 64 flags clustered at L30 columns 1647–1661. A first count made this cluster appear to disappear because realignment inserted columns where *both* copies had a gap. Removing those shared gaps before measuring the distance between differences shows that the original discrepancies persist. A persistent discrepancy alone does not establish an assembly error. [Per-allele results](data/qc/focused-check/regions.tsv)

**Effect on the gene trees.** We tested two loci in specimens with existing raw reads. At L85, 52 fragments from I30899 carried the same 15-base sequence, different from both assembled copies. Only one fragment also carried a marker identifying which copy it came from. We masked those 15 bases in both copies. Both terminal branches shortened, and the nearest reference remained in the published conanti_BCD group. [L85 edits](data/qc/focused-check/L85/edits.tsv)

At L220, 57 fragments linked the replacement to the first copy in I30899. Restoring its 18-base stretch shortened that copy’s terminal branch from 0.0548 substitutions per site in the original to 0.0404. Masking alone shortened it to 0.0423. Its nearest reference remained in monticola_B. Support for the smallest local split joining I30899 to a reference was zero under both treatments. In I31923 at the same locus, reads supported an intact sequence and a deletion, but did not link the deletion confidently to a copy. We retained the intact partner and masked the suspect duplicate in both comparisons. [Read linkage](data/qc/focused-check/phase.tsv) · [L220 edits](data/qc/focused-check/L220/edits.tsv) · [Branch lengths, neighbors and support](data/qc/focused-check/placements.tsv)

For production, we recommend retaining unconfirmed variants, masking only the smallest read-contradicted stretch when its replacement is uncertain, and restoring bases where reads identify both the sequence and its copy. Only L220 allowed a direct comparison of repair against masking. The result supports deferring a bulk read-repair run. These two selected loci cannot establish how often repair would change a tree elsewhere.

### Reproducing the focused check

For each queued interval we padded the original coordinates by 30 alignment columns on each side, joined overlapping windows, and locally aligned the distinct ungapped sequences with MAFFT. Every allele retains its original ungapped sequence. We traced each flagged allele’s original bases into the new alignment and required overlap of at least four of those bases to match a new flag. In the results table, use `pair_status_after` for the counts above. The paired screen ignores columns where both copies have gaps when measuring intervals and flanks. Population base rarity is calculated across all batch specimens in the corresponding alignment. The `all_column` fields retain the unadjusted comparison for inspection. Coordinates are 1-based and inclusive.

The diagnostic trees include 63 allele sequences at L85 and 75 at L220. We sampled references from published nuclear groups and added nearby alleles chosen using bases outside the test intervals and their 30-column flanks. IQ-TREE 3.1.4 used HKY+G4, one common starting tree per locus, seed 8574 and 1,000 SH-aLRT replicates. The tips, starting tree and search settings were identical across treatments within a locus. The original treatment uses the local alignment. The masked treatment changes the read-contradicted stretches to N. The repaired treatment restores bases where the same read pair carries a marker for a particular copy. At L85 its input is identical to the masked treatment. These small trees serve the quality comparison. [L85 trees and reference panel](data/qc/focused-check/L85) · [L220 trees and reference panel](data/qc/focused-check/L220)

From the repository root, set `CACHE` to the project cache, `OUT` to a scratch directory, `READS` to the directory containing the two pairs of uncompressed pilot FASTQs, and `IQTREE` to the IQ-TREE executable path. The scripts use Python with NumPy and openpyxl, MAFFT, ripgrep, and R with ape.

```sh
mkdir -p "$OUT"
python3 scripts/focused_realign.py "$CACHE/alignments" data/qc/review-queue.tsv \
  "$OUT/realigned" "$OUT/regions.tsv"
python3 scripts/focused_phase.py "$CACHE/alignments" data/qc/read-evidence.tsv \
  I30899 "$OUT/I30899.tsv" "$READS/SRR16784122_1.fastq" "$READS/SRR16784122_2.fastq"
python3 scripts/focused_phase.py "$CACHE/alignments" data/qc/read-evidence.tsv \
  I31923 "$OUT/I31923.tsv" "$READS/SRR16762507_1.fastq" "$READS/SRR16762507_2.fastq"
awk 'FNR > 1 || NR == 1' "$OUT/I30899.tsv" "$OUT/I31923.tsv" > "$OUT/phase.tsv"
python3 scripts/focused_trees.py "$CACHE/alignments" "$OUT/realigned" \
  "$CACHE/source/desmo900.xlsx" data/qc/read-evidence.tsv "$OUT/phase.tsv" "$IQTREE" "$OUT/trees"
Rscript scripts/focused_placements.R "$OUT/trees" "$OUT/placements.tsv"
```

## Estimated cost of a wider read check

The 396 intervals still on the focused list link to 286 available runs totaling about 121 GB. A measured parallel end-to-end time for this set remains open. If a particular specimen’s placement warrants read review, its run can cover all of its flagged loci in one pass.

The budgets below are **pre-triage, serial scenarios**. Parallel jobs may shorten elapsed time. If measured effective end-to-end speedup were 2× or 4×, 15–18 serial hours would correspond to about 7.5–9 or 3.75–4.5 elapsed hours, respectively. Worker count alone does not establish either speedup. Re-estimate the smaller queue from its actual run sizes and measured throughput before any production decision.

| Nested scope | Specimens with runs | Queued intervals covered | Compressed download | Obtain, unpack and map | Including independent FASTQ check |
|---|---:|---:|---:|---:|---:|
| Both screens flag a tract in the specimen | 65 | 114 | ~27 GB | 1.3–1.5 h | 3.0–3.4 h |
| Entire queue | 321 of 323 | 467 of 469 | ~140 GB | 6.9–8.1 h | 15–18 h |

These are cumulative serial machine-time estimates, not additive stages. They scale the two pilots by compressed run size, counting each accession once. Mapping alone took 30–37 seconds per pilot. The last column includes downloading, unpacking, mapping and the independent full-read search. It excludes analyst review, production code changes, difficult phasing and any local reassembly. Network speed and target count per specimen will affect elapsed time. The fraction that can be repaired is unknown; the two pilot specimens were chosen for their flags. Retrieve and discard disposable FASTQs one specimen at a time to bound disk use.

The supplied accession workbook lists the BioSamples (SAMN). The queue joins them to the published projects' run accessions (SRR) and archive size estimates. Reported GB are approximate decimal GB, converting NCBI's binary-megabyte-sized RunInfo values; the two pilot downloads were 0.312 and 0.286 GB. One unlinked specimen (I31003) is already marked REMOVE and I8457 has a dash in the accession column. Keep their sample-inclusion decisions explicit.

## Proposed masking and repair rules

| Evidence at the affected allele | Proposed primary action |
|---|---|
| Reads support the stored nucleotide sequence, or an unusual tract lacks independent evidence of error | Retain the sequence. Record unresolved flags and the evidence available. Shared ancestry or taxonomic assignment alone cannot decide the call. |
| An alternate gap placement explains the mismatch cluster while preserving the read-supported nucleotide strings | Correct the local alignment and retain the nucleotides. Record a verified biological deletion as a gap. |
| Reads span both flanks and consistently support a different local sequence, with enough evidence to assign it to the relevant allele | Replace only the supported interval. Recheck using wider or alternative anchors so a damaged assembly flank cannot determine the result. |
| The reads contradict the assembly, but the replacement, its phase, or an indel boundary remains ambiguous | Mask the smallest demonstrably unreliable interval with `N` on the affected allele. Preserve a supported partner; if both records are contradicted and phase is unresolved, mask both only over the unresolved tract and retain the genotype evidence. |
| Reads are missing or uninformative | Keep a flag. For a sensitivity comparison, mask unresolved tracts with independent technical indicators such as a nearby copy and persistent discordance with clean flanks. No blanket masking of rare bases, terminal groups, or all sequence near gaps. |

As a draft read threshold, require Q20 or better through both anchors and the interval, at least 10 spanning fragments total, and at least three distinct strand/start-offset combinations. For a heterozygous repair, require at least four fragments from at least two offsets per proposed allele and linkage to an informative flanking difference before assigning phase. Count overlapping mates once. Offset diversity is a proxy for template diversity. Excess alternative support, possible paralogy, severe coverage imbalance or anchor-dependent calls go to review. These thresholds are proposed starting points, not calibrated error probabilities. A single observed allele, even at high depth, does not by itself establish the sequence of both haplotypes.

The deliverable from repair would be a versioned alignment set and one edit ledger. Report the numbers retained, realigned, repaired, masked and unresolved before proceeding to gene trees.
