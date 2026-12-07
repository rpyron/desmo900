# desmo900

Locus alignments and protein-guided annotations for reconstructing gene trees in *Desmognathus*. The collection joins the two AHE sequencing batches from [Pyron et al. (2022)](https://doi.org/10.1002/ece3.8574) and adds whole-genome calls for GSM24116 (*D. lutra*) from [CadesCove](https://github.com/rpyron/CadesCove). The new gene trees and public alignment deposit are in preparation. The [original Dryad release](https://doi.org/10.5061/dryad.f4qrfj6x8) contains the published trees and alignments.

The [focused quality check](QC.md#focused-check) reports the local realignment results and includes diagnostic gene trees comparing masking and read-backed repair at L85 and L220.

## Using a locus

- Look up a locus such as **L1** in [the locus table](data/loci.tsv). Each row identifies its two source files, alignment width, number of called GSM24116 bases and sequence checksums. Locus IDs follow the original key, with gaps at L16 and L202.
- Each compressed FASTA has one row per source allele. For example, `I8455_seq1` and `I8455_seq2` are the two allele records for specimen I8455. [The ID table](data/sequence-ids.tsv) gives the original header. Allele numbers are local to a specimen and locus. GSM24116 appears once, with IUPAC codes at heterozygous calls, wherever it has data. Species names and terminal-group assignments can be associated with these IDs independently.
- Find the best matching axolotl protein and mapping status in [proteins.tsv](data/annotation/proteins.tsv). [features.tsv](data/annotation/features.tsv) gives candidate coding-exon and intron intervals on the representative allele and in the alignment. Coordinates are **1-based and inclusive**. The [codon table](data/annotation/codons.tsv.gz) lists the three alignment columns of each supported codon in translation order, including on the reverse strand.

## How the loci were merged

1. Use the [supplied key](data/desmo900_loci.csv) to identify groups shared by T582 and T613. Compare the batch consensus sequences with BLASTN, taking the highest-scoring cross-batch pair in each keyed group. L1 pairs T582 L23 with T613 L25. L2 pairs T582 L87 with T613 L102. Both retain the longer overlapping sequence. Groups 16 and 202 have entries only from T613. [The match table](data/matches.tsv) includes the alternate hits and seven additional pairs outside the key with at least 90% identity and 70% coverage of each sequence in one alignment. The primary set contains the 233 keyed groups. Identity in the best local match is at least 98.02% for every selected pair. L151 has a short exact overlap (127 bases) with the 337-column T613 alignment.
2. Join the two original alignments with MAFFT `mafft-profile`, retaining each batch's internal alignment. Check each resulting allele against its ungapped source sequence. The merge retains all 904 original batch specimens, including empty allele records and specimens omitted from the publication's primary analyses. This is the input for subsequent quality filtering.
3. Place GSM24116 using the [versioned Nantahala alignments](https://github.com/rpyron/CadesCove/blob/03a48210ffbe5940b499d768fbd294a16606e266/data/nantahala-alignments.tar.gz). Align majority-base profiles of shared AHE alleles with MAFFT, project GSM24116 into those coordinates, and retain insertions where it has observed bases. Compare unambiguous calls of the shared alleles across the two alignments. Every locus exceeds 99.86% agreement. The locus table reports the denominator and agreement for each locus.
4. Preserve the 233 pre-filter alignments as individual gzip FASTAs. They span 560,939 alignment columns in total. GSM24116 has 502,431 called bases across 223 loci. The SHA-256 column in the locus table covers each **decompressed** output FASTA.

## How to interpret the annotations

For each locus, select an observed AHE allele with good coverage and agreement with common bases. Search its ungapped sequence with BLASTX against the complete [NCBI axolotl proteome, GCF_040938575.1](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/040/938/575/GCF_040938575.1_UKY_AmexF1_1/GCF_040938575.1_UKY_AmexF1_1_protein.faa.gz). Keep the top scoring protein at E ≤ 10⁻⁵ (accession breaks ties) and align it to the allele with Exonerate's protein2genome model.

All 233 loci had a protein hit. The map assigns 106,253 complete codons across 223 loci. Eight representatives contain a translated stop in a match block, one model contains a frameshift, and one has no block passing the codon criteria.

The feature table describes the coding region covered by this model. An outer boundary can be the edge of the captured coding fragment. A complete transcript, untranslated exon boundaries and the identity of unaligned flanks require additional evidence. Introns are called only where the model aligns coding sequence across a splice. The reported alignment interval spans any insertions relative to the representative. For each predicted intron, the table gives its splice motif on the transcribed strand and flags unusual motifs or intervals of 30 bases or less for boundary review. Of 18 predicted introns, 11 carry at least one boundary flag. A typical motif alone does not verify splicing.

For codon positions, retain complete translated triplets in match blocks of at least 20 amino acids and 60% amino acid identity. Omit ambiguous codons, split codons and target insertions. A model with a frameshift, an internal translated stop or a strand disagreement is marked for review and contributes no codons to the codon table. The map describes one allele per locus. Assembly errors or indels in other specimens still require sequence-level QC.

## Reproducing the data

These results used Python 3.12.16 with NumPy 2.3.5, MAFFT 7.526, NCBI BLAST+ 2.17.0 and Exonerate 2.4.0. The project cache holds the two original batch directories, the original key and the CadesCove archive under `source/`, the compressed axolotl protein FASTA under `reference/`, and the merged FASTAs under `alignments/`. The private working cache can be replaced with any directory containing those inputs. The Zenodo archive is pending.

From the repository root, set the input cache and a fresh output directory, then run:

```sh
CACHE="$HOME/Dropbox/Projects/desmo900"
OUT="$PWD/cache/rebuild"
mkdir -p "$OUT"
python3 scripts/match.py "$CACHE/source" "$OUT/matches.tsv"
python3 scripts/merge.py "$CACHE/source" "$OUT/matches.tsv" \
  "$CACHE/source/nantahala-alignments.tar.gz" "$OUT"
gzip -dc "$CACHE/reference/axolotl.faa.gz" > "$OUT/axolotl.faa"
python3 scripts/annotate.py "$OUT/alignments" "$OUT/axolotl.faa" \
  "$OUT/annotation" "$OUT/protein-work"
```

The merge writes the locus inventory and specimen/allele IDs alongside the alignments. The annotation writes protein, feature and codon tables. Its working directory holds the BLAST hits and Exonerate alignments for inspection.

## Short tracts in individual AHE alleles

See the [current QC plan and proposed masking rules](QC.md) and the [combined read-review queue](data/qc/review-queue.tsv).

[The full scan](data/qc/tracts.tsv.gz) records candidate intervals in the original merged coordinates. It covers the 904 AHE specimens, preserving both allele records and keeping the unphased GSM24116 projection outside the screen. The deposited alignments are unchanged.

A call is rare here when its base occurs in at most two AHE specimens at that column, counting the two copies of one specimen together. At least 20 specimens must span the column between their first and last called bases. The screen finds four or more rare A/C/G/T calls within 20 alignment columns, then joins windows sharing a rare call and reports the first and last rare positions. Joined intervals can exceed 20 columns. A span can contain gaps or missing data. Counts near sparse coverage are particularly tentative.

The broad screen found 16,408 candidate allele intervals across 823 specimens and 232 loci. Of these, 8,973 have fewer than five callable bases in at least one adjacent 20-column flank. Two specimens already marked for removal in the original metadata (I31003 and I30941) account for 2,936 flags. Rare sequence and shared ancestry can both produce flags. The screen can also miss an error made up of otherwise common bases.

[The focused set](data/qc/focused.tsv) contains 279 intervals in 218 specimens and 145 loci. Each spans 10–20 columns with at least six rare calls, at least 15 callable bases in each adjacent 20-column flank, and no rare call at a column with gaps in at least 80% of spanning AHE allele records. The partner allele must be callable at all but at most one rare position and agree at at most one. These rules select internal, discordant allele pairs for inspection. They do not estimate an error rate.

In 78 of 253 focused intervals with a fully callable focal sequence of at least ten bases, the entire sequence recurs in the preceding or following 50 alignment columns (gaps removed). The same check found zero repeats among 277 callable partner intervals. [Twenty example alignments](data/qc/excerpts.tsv) show the focal allele, its partner and another specimen selected by calls in the flanks. Four excerpts are nearby unflagged controls. For example, the 12-base tract at L111 columns 1787–1798 in I27172 seq2 is also present in its left flank.

### Can local realignment explain the flag?

[Local MAFFT comparisons](data/qc/realignment.tsv) cover all 279 focused intervals. Extract a short window around the tract and select complete A/C/G/T allele sequences anchored on both sides, allowing one substitution per seven-base anchor. At least ten other specimens must qualify. Realign the unique ungapped sequences with MAFFT L-INS-i and count substitutions at the same focal nucleotides before and after. The table displays both alignments and identifies the comparison allele. Run `python3 scripts/realign_tracts.py "$CACHE/alignments" data/qc/focused.tsv "$OUT/realignment.tsv"` to reproduce it.

In seven intervals, a simple indel alignment reduced at least four apparent core substitutions to at most one, with at most three substitutions in the window and either one gap run of at most 20 bases or at most two gap runs of three bases each. No case met the stricter test of two identical whole-window nucleotide strings with at least four apparent core substitutions explained solely by gap placement. At 154 intervals at least four core substitutions persisted. Another 35 were identical or close to an allele on the original alignment; 83 were unresolved or lacked comparable sequence. These are alignment outcomes. Reads determine whether the focal specimen actually carries a proposed sequence. I31923 L220 illustrates the difference: another allele record contained an identical local sequence, yet this specimen's reads supported a deletion and its partner allele.

### Checking a specimen against its reads

[The run table](data/qc/runs.tsv) links the focused candidates to the NCBI run records by BioSample, using the original specimen accession table and the five BioProjects in the [source paper](https://doi.org/10.1002/ece3.8574). The 216 identified runs total approximately 99 GB of compressed SRA data. Each run can be scanned once for all of that specimen's candidate loci.

For the read checks, minimap2 2.30 maps paired reads against the two available assembly alleles and the protein-annotation representative for each of the 233 loci, collapsing identical reference copies within a locus. To count support, identify high-quality molecules spanning two 12-base anchors in a single read. Try the flanks of both assembled alleles and the most frequent observed population flank at each anchor when present in at least five allele records. Count an intervening sequence with any length up to 30 bases longer than the longer assembled interval if every anchor and intervening base has Phred Q ≥ 20. Count each paired fragment once and report disagreements between overlapping mates separately. Independently search both strands of the original FASTQs with the same anchors. The table reports mapped and direct FASTQ support, along with the number of distinct read-strand and anchor-offset combinations. These are fragment counts without molecular deduplication. Divergent flanks, paralogy, allele dropout and missing phase can still limit interpretation.

[Spanning-read evidence](data/qc/read-evidence.tsv) covers two intentionally selected specimens. I30899 (T582, [SRR16784122](https://www.ncbi.nlm.nih.gov/sra/SRR16784122)) had the most focused flags. At L4, L85, L159 and L220, all 142, 52, 32 and 57 supporting fragments, respectively, carried a replacement sequence absent from both assembled alleles. Each replacement also occurs among other AHE specimens. At L224 all 83 fragments supported the partner allele. L177 had two closely related read sequences with five and four fragments. The independent FASTQ counts agreed at every flagged interval. The L85 control also contained a one-base length discrepancy for one allele, illustrating that the scan can miss errors.

I31923 (T613, [SRR16762507](https://www.ncbi.nlm.nih.gov/sra/SRR16762507)) provided a test of a nearby repeat at L220 columns 1257–1267. Its seq1 contains a copy of the 11 bases in its right flank. Ten fragments joined the flanks with an empty interval and nine carried the partner allele. Zero carried the assembled repeat. Moving the anchors at least 12 columns outward gave the same two alleles (seven and five fragments, respectively). The unflagged control supported both expected alleles (28 and 26 fragments). In the evidence table an empty intervening sequence denotes a deletion between the anchors. A dot with zero counts denotes no observed sequence. An alternative sequence observed between both flanks provides a local repair candidate. Haplotype-specific replacement still requires linkage to informative flanking bases.

For these two specimens, SRA downloads from the US public mirror took 17–22 seconds, paired FASTQ extraction took 4–5 seconds, and mapping to all loci took 30–37 seconds per specimen. Mapping plus the independent full FASTQ search took 93–113 seconds per specimen. Times depend on run size, number of candidate intervals, CPU and network path. The read evidence and alignment excerpts can be inspected without downloading the reads.

To reproduce the screen and a read check, set `CACHE` and `OUT` as above. Supply paired FASTQs from the listed public run. The read check requires minimap2, ripgrep, awk and paste. NCBI SRA Toolkit 3.4.1 was used to extract the paired FASTQs.

```sh
python3 scripts/scan_tracts.py "$CACHE/alignments" "$OUT/tracts.tsv" \
  --focused "$OUT/focused.tsv" --examples "$OUT/excerpts.tsv"
python3 scripts/read_tracts.py "$CACHE/alignments" "$OUT/tracts.tsv" \
  data/annotation/proteins.tsv I30899 "$OUT/I30899-reads.tsv" \
  "$OUT/SRR16784122_1.fastq" "$OUT/SRR16784122_2.fastq"
```
