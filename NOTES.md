# Project handoff

**Baseline.** The frozen merge is 233 loci and 896 specimens (1,792 allele records per locus). Dropbox holds the original batches in `source/` and the merged FASTAs in `alignments/`. Git tracks the merge code, checksums, verified read manifest and GSM24116 BAM/CSI. See [README.md](README.md) for setup and verification. Keep stable IDs and the original checksums. L151 uses the unique exact 127-base source overlap.

**Decision (2026-12-08): polish, not rebuild.** The originals are trusted (~95%+ by the owner's estimate) and errors are rare and clustered. Earlier attempts kept swinging between flagging everything and fixing only obvious errors. Comparing against a full read rebuild flagged nearly everything because it also counted convention differences (IUPAC versus phased alleles, N at low depth, ends, reference choice). The fix is to test each original against its own reads instead of comparing two calls. Map each specimen's reads separately to its own ungapped seq1 and to its own ungapped seq2. Use minimap2 `-x sr`, remove duplicates, require MAPQ and base quality ≥20, and count overlapping mates once. A correct heterozygous base then gets about half the support and an error gets almost none. Classify every base as follows:
- confirmed: at least 3 fragments and 20% of fragments carry the original base
- unverified: depth below 3
- minority: under 30% carry the original base, at depth ≥10
- contradicted: under 10% carry the original base, at depth ≥6
- repairable: contradicted, and one alternative (a base or a deletion) holds at least 80% of fragments

Merge flags within 10 bp into stretches. These thresholds are provisional.

**Polish pilot (2026-12-08).** The pilot is exploratory and sits outside the repo at `~/Desktop/desmo900-polish-pilot/` (`scripts/`, `evidence/`, `review.json`). It has a [review page](https://claude.ai/artifact/VfwfZaa9eGo34DTcEjNwVa) with per-stretch verdicts. It covered five specimens: I32036, I27168, I31094, I8495 and I8484.
- Coverage: in the four testable specimens, 96.8–99.8% of allele bases are confirmed and 0.1–3% are unverified. Reads reject or barely carry 0.012–0.021% of bases, about 1 in 6,000. Museum I32036 mapped only 191 reads, and 95.8% of its bases are unverified. Without other data it stays as original.
- Suspect stretches: 40 have at least 3 flagged bases. Read site by site, they fall into three patterns:
  1. False heterozygous stretch (24). The reads are homozygous and match the other allele, but this allele carries a run of differences. Examples: I8484 L105 seq2 has 9 such sites, and L122, L141, L235 recur at the same columns across specimens. In some, such as L30 and L130 shared by 56–125 records, about 10–25% of fragments carry the stretch. That may be a paralog or contaminant that the original assembly took for the second allele. In others no read carries it. Either way the fix is the same: this allele should equal the other allele there.
  2. Indel in the reads that the original lacks (14), often a heterozygous deletion in a homopolymer or repeat (I8484 L112: 74 fragments delete 8 bp and 25 do not; I27168 L172). These need an edit taken from reads that span the whole window, followed by realignment.
  3. Mixed, with more than two read haplotypes (2: I31094 L40, I8484 L145). Review by hand.
  The labels on the review page (repairable, minority, unresolved) predate this reading and are cruder.
- First fix engine (`scripts/local_haps.py`, superseded by `engine.py` below): for each stretch, take fragments that span the flagged columns plus 6 columns each side, pooled across both mappings, with all window bases at quality ≥20. Count their distinct window sequences.
  - homozygous: the second haplotype is under 10% of the top two (or under 3 fragments). Both alleles take the top haplotype.
  - heterozygous: the top two are at least 80% of fragments and consistent with 50:50 (binomial p ≥ 0.001), or the second differs in length and is at least 20%, because indel reads map less well. Each allele takes the closer haplotype.
  - imbalanced: the second haplotype is 10–35% at high depth. No edit.
  - mixed: the top two are under 80%. No edit.
  On the 40 stretches this gives 10 homozygous, 14 heterozygous, 11 imbalanced and 5 mixed.
  - Homozygous fixes remove false heterozygous stretches; for example, all 36 spanning fragments at I8484 L105 match seq1, which erases seq2's 9 differences.
  - Heterozygous fixes are mostly missed indels. I27168 L172 splits 13:12 and one haplotype carries 11 bases that are a gap block in many records. Length-changing fixes need realignment.
  - Imbalanced cases cluster at I8495 L30 and L130, where a second substitution haplotype sits at 14–24% in every window. That is a locus-level paralog or contaminant signal.
  Proposals are in `proposals.json` and on the review page. No sequence has been edited.
- Clip piles: these are mostly at locus ends, where reads run past the reference. Interior clip piles over confirmed bases (I31094 L64) are not errors.
- Blind spot: self-mapping cannot see correct sequence placed in the wrong alignment columns.

**Reusable from the shelved rebuild plan.**
- Reads: the [verified AHE run manifest](data/read-sources.tsv) covers 893 specimens. `fasterq-dump --split-3` keeps pairs and singletons. Some runs declared SINGLE also contain pairs (I8495).
- Exceptions: I8457 has no reads and carries forward its original records. The museum specimens I32036 and I32037 have separate voucher runs, SRR15018743 (USNM 468094) and SRR15059307 (USNM 468095), under [PRJNA743148](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA743148). They share a BioSample. The original I32037 FASTA header says 468096.
- Low-depth calibration from the earlier 20-specimen pilot: requiring 3 rather than 2 unanimous fragments gave about 1.21 versus 1.83 disagreements per 10,000 confirmations. That supports the unverified cutoff above.
- GSM24116 can enter through the target-filtered BAM in Git. Direct locus remapping recovered calls across at least half the reference in 223 of 233 loci. Its whole-genome run, SRR35156889, was still hold-until-public on 2026-12-07.

**Other inputs.** Of 158 specimens shared with the 2020 MPE dataset, 157 have a public run in the manifest. No second public AHE run was found. The 2020 *Phaeognathus* outgroup I4359 (P-82) has sequence in 332 of 381 published partitions. We do not have reads for this specimen. Pull its sequences from the 2020 alignments later and match them to our loci by sequence. The baseline retains the original specimen labels and published IDs.

**Calibration (2026-12-08, four testable pilot specimens; `calib/` and `scripts/engine.py`, `calib_sites.py`, `locus_score.py`, `sweep.py` in the pilot folder).**
- Locus paralog score: odd sites per 1,000 tested bases, pooled across specimens. An odd site is a known heterozygote with minor fraction <0.30, or a homozygous site with ≥20% other reads. L30, L145, L207 and L130 score 17–23, compared with <1 for most loci. 20 loci score ≥2 (cutoff not yet justified). They hold 484 of 849 screened windows, so this rule matters more than any per-base threshold.
- Heterozygote floor 0.20: the 1% quantile of pooled minor fraction at known heterozygotes on clean loci is 0.17–0.22 at all depths (median 0.44). A 50:50 binomial is too strict, so it is dropped. The 39 internal indel heterozygotes are too few to calibrate. Those ≥2 bp look like SNPs, so the same floor applies and there is no separate indel exception. 8 of 14 one-base indel differences between a specimen's alleles have no read support (possible homopolymer-length errors).
- Noise ceiling 0.10: 99% of homozygous sites have <2% other reads, and 99.9% have <~10% at depth ≥20.
- Screen 0.30: at known heterozygotes, the own-allele fraction falls below 0.30 in fewer than 0.1% of sites. The screen also flags possible missed heterozygotes (homozygous originals with ≥20% other reads). It runs on single bases as well as stretches.
- Sensitivity on clean loci (365 windows; changes in edit type from the default):
  - Insensitive, keep: top-two coverage 0.7–0.9 (≤6 changes), haplotype clustering on or off (1), noise 0.05–0.15 (≤7), heterozygote floor 0.15 (5), minimum spanning fragments 4 (3), base quality "one low base allowed" (11), screen depth 4–10, and screen fraction 0.2–0.4 (edits unchanged).
  - Sensitive: window padding (37 changes at PAD 3 up to 86 at PAD 15) and merge distance (226–302 edit windows across 20–5 bp). Longer windows have fewer spanning reads. Minimum spanning fragments 10 (41 changes, which needs downsampling to set). No base-quality filter (51 changes; it halves the false-heterozygote removals, so keep the filter). Heterozygote floor 0.25–0.30 (25–86), above the calibrated 0.20.
- Default run on clean loci: 264 windows with edits (654 bases, ~0.02% of allele bases): 120 add a missed heterozygote, 74 remove a false heterozygote, 59 change length, and 11 are other substitutions. 37 are imbalanced and 13 mixed.

**Decisions (2026-12-08, owner).**
- Missed heterozygotes: add one only when its phase is clear. Either the specimen has no other heterozygous site at the locus, so the allele labels are interchangeable, or at least 3 fragments connect it to an existing heterozygote with ≥80% agreement. Skip the rest. Additions need a stronger floor than removals; provisionally a second allele ≥0.25.
  Applied to the 120 clean-locus candidates (`scripts/phase_adds.py`):
  - 61 are added: 52 phased by connecting fragments (median 9 fragments over a median 88 bp; 51 of 52 with no discordant fragment) and 9 with no other heterozygote.
  - 59 are skipped: 34 unphased, 16 below 0.25, and 9 with conflicting links. The conflicting links cluster in I27168 L59 (4 windows), L68 (2 specimens) and I8495 L185 (2 windows), which suggests more than two haplotypes. Conflicting phase is therefore a second paralog signal, for loci that score under 2.
- Paralog-flagged loci: no edits, flagged in the locus table. Set the cutoff and decide on exclusion once all specimens are scored.
- N bases filled by spanning reads count as read-supported repairs.
- Loci with length-changing edits are realigned in full in a second alignment version. IDs stay stable and the frozen merge keeps its checksums.

**Open questions.**
- Paralog score cutoff and whether to exclude flagged loci (after scoring all specimens).
- Window geometry: replace the fixed padding and merge distance with an adaptive rule, such as the largest padding that keeps ≥ minimum spanning fragments and capped windows.
- Minimum spanning fragments: set it by downsampling.
- Is much of the perceived ~5% error alignment placement? The per-locus realignment after polishing should address that. Content edits then realignment produce a separately versioned alignment.

**Next.**
1. Add conflicting phase links to the locus paralog score.
2. Make the window rule adaptive and run downsampling for minimum spanning fragments.
3. Expand the pilot by 5 chosen specimens to test the rules.
4. Plan the write step: apply edits to ungapped haplotypes, realign touched loci, write a versioned alignment.
5. Delete the ~13 GB of pilot reads in `~/Desktop/desmo900-polish-pilot/reads/` when the pilot ends.
