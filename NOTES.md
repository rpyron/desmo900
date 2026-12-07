# Project handoff

## Current state

The Dropbox cache contains the source batches, specimen and accession workbooks, CadesCove input, axolotl reference, and 233 original merged loci. All merged FASTAs and their 466 selected source files match the checksums in `data/loci.tsv`. Each locus has two allele records for each of 904 AHE specimens. GSM24116 (*D. lutra*) adds one sequence at 223 loci. The protein map assigns 106,253 complete codons across 223 loci. Ten loci lack accepted codons, and 11 of 18 predicted introns have flagged boundaries.

## Cleaning and remaining decisions

The first cleaned set is in `~/Dropbox/Projects/desmo900/alignments-cleaned-v1/`. Its checksum table covers all 233 loci. The [manifest](data/cleaning-manifest.tsv) documents each original flag and three additional partner copies. Eight loci changed. L23, L103, and L115 received local gap corrections. Nine read-backed masks cover 138 bases, and an 18-base replacement at I30899 L220 changes seven bases. All original records are retained. Read evidence is limited to I30899 (SRR16784122) and I31923 (SRR16762507). Commit `0746197` preserves the pilot evidence. Unverified variants were retained, including the 56 marked `keep_flagged`.

Version 1 is a baseline. Of 396 persistent flags, 389 still lack a read check. The next cleaning task is to evaluate those tracts and consider other short discordant stretches before partitioning. The manifest distinguishes available runs from runs actually checked. There are 284 linked runs for 388 tracts; I31003 at L207 lacks a run. The 52 specimens with the strongest repeat signal cover 85 outstanding tracts across their loci. Coordinate changes are confined to and downstream of the three realigned windows. Gene trees and a public alignment archive are pending. Keep specimen IDs stable while terminal assignments and treatment of admixture are decided.
