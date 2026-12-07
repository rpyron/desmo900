# Short-tract quality assessment

The [review queue](data/qc/review-queue.tsv) identifies 469 short intervals in 323 specimens across 159 loci. These are allele-specific candidates for read review. The original merged FASTAs remain the coordinate reference. Thresholds and actions below are proposals.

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

## Proposed order and budget

1. **Keep current coordinates through assessment.** Use local realignment where gap placement could explain a tract. The [completed comparison](data/qc/realignment.tsv) found seven indel-compatible flags among 279; for 154, at least four substitutions persisted. Reuse those results. For newly flagged copy intervals, carry both the original and deletion/indel hypotheses into read review. A second local alignment is useful if it would change a decision.
2. **Work once per specimen.** Confirm inclusion from the specimen metadata. Start with the 65 specimens for which both screens identify the same tract and examine all 114 queued intervals in those specimens. This batch includes the T613 read-pilot specimen. Reuse both [completed pilots](data/qc/read-evidence.tsv). If the first batch yields usable judgments, process the remaining linked specimens. Use the queue's explicit intervals for each run; the original pilot script selects only the first screen's focused flags and needs a queue-input option before a production run. Include both assembled alleles and population flanks when mapping, and check independently against the original reads before accepting a change.
3. **Finalize alignments once.** Record every accepted change in original coordinates with the original sequence, evidence, action and resulting sequence. Realign affected loci when an insertion, deletion or revised homology changes column placement. A base mask alone preserves coordinates. Remap and verify annotation/partition columns for any realigned locus, then infer trees on the versioned final alignments.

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
