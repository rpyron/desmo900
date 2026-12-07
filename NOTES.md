# Project handoff

**State.** The repository contains only the merge: 233 loci from T582 and T613, with 1,808 allele records per locus from 904 specimens. The FASTAs are in `~/Dropbox/Projects/desmo900/ahe-only/alignments/` and all 233 match the checksums in `data/loci.tsv` (checked 2026-12-07). No alignments have been filtered or edited.

**Decisions.**
- AHE only. GSM24116 (CadesCove) is no longer projected into the merge. It can be added later from read-backed evidence. Its source archive is in the cache under `legacy-inputs/`.
- L151 is joined directly at its unique exact 127-base overlap. A from-scratch realignment missed the overlap and inflated the alignment.
- Protein annotation was removed because its coordinates belonged to the earlier merge. That merge, its tables and `annotate.py` remain in git history (commit 832c63b), and its FASTAs remain in the cache under `alignments/`. Rebuild annotation on the current merge when codon partitions are needed.

**Open questions.** An exploratory scan (no script retained) flagged loci to review before any filtering: divergent T582 rows at L151; possible copy mixture at L130 and L108; unusually divergent alleles at L18 (I31073), L48 (I30965) and L31 (I31037).

**Next.** Agree on the first quality check and its decision rule before running anything.
