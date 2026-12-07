# Project handoff

**State.** The repository holds only the merge: 233 loci from T582 and T613, 896 specimens (1,792 allele records per locus). The FASTAs are in the Dropbox cache under `alignments/` and all 233 match the checksums in `data/loci.tsv` (checked 2026-12-07). Nothing has been filtered, masked or edited beyond dropping excluded specimens. The cache holds only `source/` and `alignments/`.

**Decisions.**
- AHE only. GSM24116 (CadesCove) is not in the merge; it can be added later from read-backed evidence (archive in the CadesCove repository).
- L151 is joined directly at its unique exact 127-base overlap. A from-scratch realignment missed the overlap.
- Eight specimens are excluded (`data/excluded.tsv`): REMOVE or FAILED in `source/desmo900.xlsx`. They are dropped after the merge; without `--exclude` the script reproduces the 904-specimen merge exactly (checked).
- The ISOLATE pair (I32036, I32037, USNM *auriculatus*) is kept. They have sparse data and no BioSample accession, so they cannot be read-checked.
- Protein annotation was removed (its coordinates belonged to an earlier merge; see git history at 832c63b). Rebuild it on the current merge only when codon partitions are needed.
- Quality work uses our own code, not TAPER/Spruceup/HmmCleaner. Nothing is masked to N until the owner decides.

**Proposed next phase: read-based rebuild on the merge scaffold** (not started; code from the pilot was deliberately not kept).
- Idea: keep loci, columns, specimen/allele IDs and exclusions fixed; rebuild each specimen's two haplotypes from its own reads and place them back in the scaffold as a separate alignment version, with a per-allele provenance table.
- Per specimen: map reads (minimap2 `-x sr`) to the specimen's own better allele per locus, gaps removed, with N and ambiguity codes filled from the partner allele or the column majority (unfilled Ns caused false deletions); remove duplicates (about 60% of mapped reads); summarise sites as bases plus the gaps between bases so indels are handled like substitutions; call homozygous/heterozygous sites; phase heterozygous sites along read pairs. Bases and deletions map straight to columns; insertions need new columns, added once across specimens.
- Reads: `source/accessions.xlsx` gives BioSamples for 894 of 896 specimens. NCBI `prefetch` + `fasterq-dump` (sra-tools) was fast (about 20 s per run); the ENA mirror was far too slow. Use `--split-3` (some runs include unpaired reads). Delete reads after each specimen. Estimate 3–4 min per specimen.
- Pilot (I30899, I21966, I31540; about 99% of bases at depth ≥ 6): reads resolved most ambiguity codes (I21966: 2,752 of 3,010 phased), revealed many heterozygous sites and indels collapsed in the merged alleles, replaced unsupported bases mostly with bases common in other specimens (93% seen in ≥ 10 others), and filled many Ns.
- Decisions needed before running it: calling thresholds (pilot used depth 6, minor allele ≥ 20% and ≥ 3 reads; calibrate on about 20 specimens across batches and lineages); phase between unlinked blocks within a locus (arbitrary phase, N the minority block, or keep only the largest block heterozygous); what to do at positions with too few reads (keep merged base and flag, or N); alleles with no read support at all (I21966 L11 seq1, I30899 L151 seq1).
- Open puzzle: unanimous single-base insertions in reads relative to most assemblies (e.g. L1 column 360: five Ts in reads of both T582 pilot specimens, four in 1,351 merged alleles). A full rebuild would show whether this is assembly or read error.
- Order agreed in discussion: review concrete examples first, then a 20-specimen calibration, then the full run, then compare against the merge (including gene trees for a few loci).

**Other open questions.**
- Workbook label swaps (I31025↔I31074, I31027↔I31075, I31050↔I31082) and identity notes (I30994, I31544) affect species/terminal-group assignment, not alignments.
- An earlier exploratory scan flagged L151 (divergent T582 rows), L130 and L108 (possible copy mixture), and divergent alleles at L18 (I31073), L48 (I30965), L31 (I31037).

**Next.** Build an example sheet from a few pilot cases (noise stretch, resolved ambiguity, missed heterozygous SNP and indel, the L1 insertion, I21966 L11) and decide the open points above before writing rebuild code.
