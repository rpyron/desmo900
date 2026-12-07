# Project handoff

**State.** The repository contains only the merge: 233 loci from T582 and T613, with 896 specimens (1,792 allele records per locus). The FASTAs are in `~/Dropbox/Projects/desmo900/alignments/` and all 233 match the checksums in `data/loci.tsv` (checked 2026-12-07). No alignments have been filtered or edited beyond dropping excluded specimens. The cache holds only `source/` and `alignments/`; the previous merge, CadesCove archive and axolotl reference were deleted from it on 2026-12-07.

**Decisions.**
- AHE only. GSM24116 (CadesCove) is no longer projected into the merge. It can be added later from read-backed evidence; its source archive is in the CadesCove repository.
- L151 is joined directly at its unique exact 127-base overlap. A from-scratch realignment missed the overlap and inflated the alignment.
- Eight specimens are excluded (`data/excluded.tsv`): two marked REMOVE and six marked FAILED in `source/desmo900.xlsx`. They are dropped after the merge, so the other rows are unchanged. Running `merge.py` without `--exclude` reproduces the 904-specimen merge exactly (checked).
- The two USNM *auriculatus* marked ISOLATE (I32036, I32037) are kept despite sparse data (118 and 196 allele records with data).
- Protein annotation was removed because its coordinates belonged to the earlier merge. It remains in git history (commit 832c63b). Rebuild it on the current merge when codon partitions are needed, downloading the axolotl proteome (GCF_040938575.1) again.

**Open questions.**
- The workbook notes apparent label swaps (I31025↔I31074, I31027↔I31075, I31050↔I31082) and identity notes for I30994 ("FSU: quadramaculatus_C") and I31544 ("FSU: DAB14889"). These affect species and terminal-group assignment, not the alignments.
- An earlier exploratory scan flagged loci to review: divergent T582 rows at L151; possible copy mixture at L130 and L108; unusually divergent alleles at L18 (I31073), L48 (I30965) and L31 (I31037).

**Next.** Choose the first quality check: TAPER at low sensitivity plus local gap shifting, or a custom closest-match scan; mask remaining noise to N; read repair only for chosen cases; TreeShrink after the first trees. Pilot on about 10 loci before running all 233.
