# Project handoff

**State.** The frozen merge has 233 loci and 896 specimens (1,792 allele records per locus). Dropbox holds the source batches and merged FASTAs under `source/` and `alignments/`. Git keeps the merge code, checksums, verified read manifest and compact pilot results. See [README.md](README.md) to set up and verify the checkpoint on another machine.

**Decisions.**

- Keep the rebuild locus-based. Map competitively against both specimen-specific locus panels and use a cohort consensus for short or absent references. Count deduplicated fragments and retain the calibrated thresholds of depth ≥6, minor count ≥3 and minor fraction ≥20%. Flag calls near 20–25%, reference-dependent calls and dense disagreement tracts. Use WhatsHap and audit joins with ≥3 supporting fragments and ≥80% agreement. Keep disconnected phase blocks separate.
- Rebuild from the 895 runs in [the manifest](data/read-sources.tsv). Carry both original records for I8457 forward with original provenance. Match the two museum runs by voucher because they share a BioSample. I32037 is USNM 468095, although its original FASTA header says 468096. Keep the original source header intact.
- Preserve the original merge, allele IDs and exclusions. The L151 source profiles join at a unique exact 127-base overlap. Keep cleaned versions separate and add shared columns for supported insertions only in the rebuilt version.
- GSM24116 is outside the current merge. Its tracked BAM preserves target-filtered reads from Pegasus job 138861432. Direct locus remapping yielded calls across at least half the reference in 223 of 233 loci. Phasing and export for GSM24116 remain to be tested. The full whole-genome SRA run was hold-until-public when checked on 2026-12-07.

**Open questions.**

- Decide how a tree-ready FASTA should represent uncovered bases, conflicting calls and heterozygotes outside the largest supported phase block. Keep the smaller phased blocks in the evidence, and wait for the owner's decision before using N in the alignments.
- The 2020 MPE tree shares 158 specimens with the merge. The 157 with public runs have higher archive yields than the rest (median 2.38 vs. 0.68 Gb). No second public AHE run was identified. Compare any recovered 2020 FASTQs with the public runs before adding evidence.
- The published Phaeognathus I4359 (P-82) sequence has called bases in 332 of 381 old partitions. No public read run was found. Confirm sequence homology to the current loci before using it as an outgroup.
- Workbook label swaps (I31025↔I31074, I31027↔I31075, I31050↔I31082) and identity notes (I30994, I31544) affect terminal-group assignment. Review L151, L130 and L108 for divergent rows or possible copy mixtures. Rebuild protein annotation only when codon partitions are needed.

**Next.** Agree on the FASTA export rule. Implement and test the complete export on the 20 calibration specimens, the two museum specimens and I8457 before the full rebuild. The calibration took 9m43s through phasing with concurrent workers. The planned full run is 8–12 hours before review, based on that pilot.
