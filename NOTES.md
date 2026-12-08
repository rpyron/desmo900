# Project handoff

**Baseline.** The frozen merge is 233 loci and 896 specimens (1,792 allele records per locus). Dropbox holds the original batches in `source/` and the merged FASTAs in `alignments/`. Git tracks the merge code, checksums, verified read manifest and GSM24116 BAM/CSI. See [README.md](README.md) for setup and verification. Keep stable IDs and the original checksums. L151 uses the unique exact 127-base source overlap.

**Plan: polish, not rebuild (decided 2026-12-08).** The originals are trusted (~95%+ by the owner's estimate) and errors are rare and clustered. Comparing against a full read rebuild flagged nearly everything because it also counted convention differences (IUPAC versus phased alleles, N at low depth, ends, reference choice). Instead, each original haplotype is tested against its own reads and changed only where the fragments spanning a window clearly support a specific alternative. Code and usage are in [scripts/polish/](scripts/polish/README.md). All thresholds are in `scripts/polish/config.json`.

**Pipeline state (2026-12-08).** After the pilot, the code was restructured into two phases but has **not been run yet**. Phase 1 (`phase1.py`) runs per specimen: it screens, decides, checks phase and conflicting links, and writes `proposals/<spec>.json`, after which the reads can be deleted. Phase 2 (`phase2.py`) runs across all specimens: the paralog score, the gates, the edited haplotypes, and `locus_table.tsv` for annotation. `realign.py` and `compare_trees.py` follow. New in the code and untested:
- a screen for insertions relative to the allele
- adaptive, homopolymer-aware window padding (3–12 columns) with a 120-column cap
- merging of windows whose padded ranges overlap, which replaces dropping overlaps
- one `config.json` whose hash forces phase 1 to rerun when thresholds change

The pilot numbers below came from the old single script (`polish.py`, commit `13250ac`).

**Rule set as run in the 14-specimen pilot.**
- Mapping: each specimen's reads go separately to its own ungapped seq1 and seq2 (minimap2 `-x sr`), with duplicates removed and MAPQ and base quality ≥20.
- Screen (for recall): flag an allele base carried by <30% of fragments at depth ≥6, or a homozygous site with ≥20% another base. Merge flags within 10 bp into windows.
- Decision (for precision): count fragments spanning the window ±6 columns (all window bases quality ≥20, near-duplicate haplotypes merged).
  - Homozygous: the second haplotype is <10%, and the counts reject a heterozygote at minor fraction 0.30 (binomial p < 0.01). Both alleles take the top haplotype.
  - Heterozygous: the second haplotype is ≥20% with ≥3 fragments, and the counts reject 10% noise (p < 0.01). Each allele takes the closer haplotype.
  - Everything else (imbalanced, mixed, uncertain) gets no edit.
- Added heterozygotes: only with the second allele ≥0.25 and a clear phase. Either there is no other heterozygote at the locus, or ≥3 fragments link it to a read-supported heterozygote with ≥80% agreement.
- Paralog gate (provisional): no edits in loci scoring ≥2 odd sites per 1,000 tested bases across specimens, or in a specimen–locus whose read-supported heterozygotes link in more than two ways. The gate changes no sequence; it blocks edits and keeps evidence for a later decision on each locus.
- Write: same-length edits go into existing columns. Length changes are realigned. The pilot re-added edited records with `mafft --add` for the 4 tree loci only; production should realign touched loci in full as a separate alignment version. N bases filled by reads count as repairs.

**Calibration (first four specimens).**
- Heterozygote floor 0.20: the 1% quantile of minor fraction at known heterozygotes on clean loci is 0.17–0.22 at all depths (median 0.44). A 50:50 binomial was too strict.
- Noise ceiling 0.10: 99% of homozygous sites have <2% other reads, and 99.9% have under about 10%.
- Screen 0.30: fewer than 0.1% of known heterozygotes fall below it in their own mapping.
- Indels: only 39 known indel heterozygotes, too few to calibrate. Those ≥2 bp behave like SNPs, so the same floor applies. 8 of 14 one-base indel differences have no read support (possible homopolymer-length errors in the originals).
- Paralog signal: imbalance clusters in the same loci in every specimen (L30, L145, L207 and L130 score 17–23 versus <1 for most loci). Conflicting phase links (I27168 L59, L68, I8495 L185) catch further loci that score under 2.
- Sensitivity sweep (365 windows): insensitive to top-two coverage, clustering, noise 0.05–0.15, floor 0.15, screen fraction and depth. Sensitive to window padding and merge distance, which are still provisional. The first run's removals rested on a median of only 6 fragments, which led to the binomial depth tests above.

**Pilot results (14 specimens: the 4 testable originals plus 10 chosen ones, I8456, I8478, I8462, I26884, I26940, I31991, I31996, I8521, I27057 and I27036).**
- 439 edits change 3,084 of 12.8 million allele bases (0.024%) in 291 specimen–loci: 170 removed false heterozygotes, 141 indels, 99 added heterozygotes and 29 other substitutions. Median spanning fragments per edit: 60 for removals, 24 for additions, 14 for indels. 13 edits have fewer than 10.
- 645 proposals were held back: 497 in the 11 paralog-flagged loci (L27, L30, L65, L112, L116, L130, L145, L169, L207, L209, L233; 362 of them would-be added heterozygotes), 79 for conflicting links, 50 additions without a clear phase or below 0.25, and 19 overlapping windows.
- The shared L141 false stretch (35 records) was repaired from reads in 3 of its 4 sampled carriers (34–96 fragments each). The fourth, I8484, was held back by conflicting links. L130 carriers get no edit (locus flagged).
- Confirmed bases are 96.9–99.9% in most specimens. Low-coverage single-end I8456 and I8462 are about 27% untested.
- Gene trees (FastTree GTR, four most-edited loci L122, L141, L34, L111): normalised RF before versus after is 0.15–0.26, against 0.05–0.11 for the same alignment with rows shuffled. Part of that is reshuffling among weakly supported splits. The direct effect is that removing false heterozygotes pulls a specimen's two alleles back together (I8462 L141: 0.0216 apart to identical sisters; I8521 L111: 0.026 to 0.004).
- [Results page](https://claude.ai/artifact/EguhiGSDLiHnXHNjYProTi) with graphics, and the earlier [stretch review page](https://claude.ai/artifact/VfwfZaa9eGo34DTcEjNwVa).
- Blind spot: self-mapping cannot see correct sequence in the wrong alignment columns. Realignment of touched loci is the only alignment-side step so far.

**Reusable from the shelved rebuild plan.**
- Reads: the [verified AHE run manifest](data/read-sources.tsv) covers 893 specimens. `fasterq-dump --split-3` keeps pairs and singletons. Some runs declared SINGLE also contain pairs (I8495).
- Exceptions: I8457 has no reads and carries forward its original records. The museum specimens I32036 and I32037 are excluded from read testing because they have too little coverage (I32036 mapped 191 reads), so they stay as original. Their separate voucher runs are SRR15018743 (USNM 468094) and SRR15059307 (USNM 468095) under [PRJNA743148](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA743148). They share a BioSample. The original I32037 FASTA header says 468096.
- GSM24116 can enter through the target-filtered BAM in Git. Direct locus remapping recovered calls across at least half the reference in 223 of 233 loci. Its whole-genome run, SRR35156889, was still hold-until-public on 2026-12-07.

**Other inputs.** Of 158 specimens shared with the 2020 MPE dataset, 157 have a public run in the manifest. No second public AHE run was found. The 2020 *Phaeognathus* outgroup I4359 (P-82) has sequence in 332 of 381 published partitions. We do not have reads for this specimen. Pull its sequences from the 2020 alignments later and match them to our loci by sequence. The baseline retains the original specimen labels and published IDs.

**Open questions.**
- Paralog gate: the score cutoff, whether blocking at both levels is right, and whether to exclude flagged loci, decided after scoring all specimens.
- Window geometry: adaptive padding is now in code. Check that it reproduces the pilot edits and doesn't shrink spanning counts too much.
- Full realignment cost: `mafft --add` took about a minute per locus against 1,792 records. Plan a full or batched realignment for each touched locus.
- Is much of the perceived ~5% error alignment placement rather than base error?

**Next.**
1. Validate without new downloads, using the pilot work directory `~/Desktop/desmo900-polish-pilot/`:
   - rerun the 14 pilot specimens through `phase1.py` and `phase2.py`, and explain any difference from the pilot's 439 edits
   - plant known errors in haplotypes and check that they are recovered
   - downsample reads to check behaviour at low depth
2. Full phase 1 on all 893 read-backed specimens (about 2 minutes each, about 0.4 TB of SRA data streamed with `DELETE_READS=1`).
3. Phase 2 across all specimens: set the paralog cutoff from the locus table, then realign touched loci (version-2 alignments and checksums) and compare gene trees.
4. Paralog and annotation work built on `locus_table.tsv`.
5. Delete the pilot reads in `~/Desktop/desmo900-polish-pilot/reads/` (about 34 GB) once validation no longer needs them.
