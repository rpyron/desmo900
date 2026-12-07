# Project handoff

## Current state

The Dropbox cache contains the source batches, specimen and accession workbooks, CadesCove input, axolotl reference, and 233 original merged loci. All merged FASTAs and their 466 selected source files match the checksums in `data/loci.tsv`. Each locus has two allele records for each of 904 AHE specimens. GSM24116 (*D. lutra*) adds one sequence at 223 loci. The protein map assigns 106,253 complete codons across 223 loci. Ten loci lack accepted codons, and 11 of 18 predicted introns have flagged boundaries.

## Quality assessment

Local realignment left 396 of 469 flagged stretches in 287 specimens at 144 loci. Flags describe candidates for review. Two alignment checks agreed on gap fixes at L23, L103, and L115. Raw reads were checked only for I30899 (SRR16784122) and I31923 (SRR16762507). Pilot trees tested one 18-base replacement in I30899 at L220 and four short masks at L85/L220. The replacement recovered sequence without improving local placement support over masking. All five edits were confined to pilot alignments.

The working table is [the cleaning manifest](data/cleaning-manifest.tsv). It contains all 469 original flags and two partner copies implicated by the reads. Proposed actions are 403 keep, three realign, four mask, and one repair. Another 60 are open for masking review. Of these, 56 meet both alignment signals and carry a unique local repeat. Four flagged records at L4, L159 and L224 already have contradicting reads. Commit `0746197` retains the full supporting evidence.

## Next decision

Use the manifest to settle the outstanding masks and make one separately versioned set of cleaned alignments. All manifest coordinates refer to the original merged FASTAs. The five exact mask and replacement sequences were checked against those inputs. Production cleaning, partition files, gene trees, and a public alignment archive are pending. Keep published clade labels available for later network groupings, particularly for admixed specimens. Terminal assignments remain open.
