# Project handoff

## Current state

The Dropbox cache contains the source batches, specimen and accession workbooks, CadesCove input, axolotl reference, and 233 original merged loci. All merged FASTAs and their 466 selected source files match the checksums in `data/loci.tsv`. Each locus has two allele records for each of 904 AHE specimens. GSM24116 (*D. lutra*) adds one sequence at 223 loci. The protein map assigns 106,253 complete codons across 223 loci. Ten loci lack accepted codons, and 11 of 18 predicted introns have flagged boundaries.

## Quality assessment

Local realignment left 396 of 469 flagged stretches in 287 specimens at 144 loci. Flags describe candidates for review. Two alignment checks agreed on gap fixes at L23, L103, and L115. Raw reads were checked only for I30899 (SRR16784122) and I31923 (SRR16762507). Pilot trees tested one 18-base replacement in I30899 at L220 and four short masks at L85/L220. The replacement recovered sequence without improving local placement support over masking. All five edits were confined to pilot alignments.

Commit `0746197` preserves the pilot methods, the per-allele flag table, and the exact edits under `data/qc/focused-check/`. Its edit coordinates refer to locally realigned pilot FASTAs.

## Next decision

The proposed primary analysis would apply supported gap fixes and the five reviewed edits, retain unconfirmed bases, and use masking to test disputed placements. Production cleaning, partition files, gene trees, and a public alignment archive are pending. Keep published clade labels available for later network groupings, particularly for admixed specimens. Terminal assignments remain open.
