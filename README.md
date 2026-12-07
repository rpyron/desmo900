# desmo900

Locus alignments and protein-guided annotations for reconstructing gene trees in *Desmognathus*. The collection joins the two AHE sequencing batches from [Pyron et al. (2022)](https://doi.org/10.1002/ece3.8574) and adds whole-genome calls for GSM24116 (*D. lutra*) from [CadesCove](https://github.com/rpyron/CadesCove). The new gene trees and public alignment deposit are in preparation. The [original Dryad release](https://doi.org/10.5061/dryad.f4qrfj6x8) contains the published trees and alignments.

## Using a locus

- Look up a locus such as **L1** in [the locus table](data/loci.tsv). Each row identifies its two source files, alignment width, number of called GSM24116 bases and sequence checksums. Locus IDs follow the original key, with gaps at L16 and L202.
- Each compressed FASTA has one row per source allele. For example, `I8455_seq1` and `I8455_seq2` are the two allele records for specimen I8455. [The ID table](data/sequence-ids.tsv) gives the original header. Allele numbers are local to a specimen and locus. GSM24116 appears once, with IUPAC codes at heterozygous calls, wherever it has data. Species names and terminal-group assignments can be associated with these IDs independently.
- Find the best matching axolotl protein and mapping status in [proteins.tsv](data/annotation/proteins.tsv). [features.tsv](data/annotation/features.tsv) gives candidate coding-exon and intron intervals on the representative allele and in the alignment. Coordinates are **1-based and inclusive**. The [codon table](data/annotation/codons.tsv.gz) lists the three alignment columns of each supported codon in translation order, including on the reverse strand.

Use `alignments-cleaned-v1/` in the project cache for the cleaned FASTAs. The [cleaning manifest](data/cleaning-manifest.tsv) gives the action taken for each of the 469 flagged stretches and three additional partner copies implicated by reads. All its coordinates are 1-based and inclusive on the original merged FASTAs. The `action` column describes the edit applied in v1. Compare `available_run` with `checked_run` to see which tracts have read evidence. Of 396 persistent flags, 389 remained untested against reads in v1.

## How the loci were merged

1. Use the [supplied key](data/desmo900_loci.csv) to identify groups shared by T582 and T613. Compare the batch consensus sequences with BLASTN, taking the highest-scoring cross-batch pair in each keyed group. L1 pairs T582 L23 with T613 L25. L2 pairs T582 L87 with T613 L102. Both retain the longer overlapping sequence. Groups 16 and 202 have entries only from T613. [The match table](data/matches.tsv) includes the alternate hits and seven additional pairs outside the key with at least 90% identity and 70% coverage of each sequence in one alignment. The primary set contains the 233 keyed groups. Identity in the best local match is at least 98.02% for every selected pair. L151 has a short exact overlap (127 bases) with the 337-column T613 alignment.
2. Join the two original alignments with MAFFT `mafft-profile`, retaining each batch's internal alignment. Check each resulting allele against its ungapped source sequence. The merge retains all 904 original batch specimens, including empty allele records and specimens omitted from the publication's primary analyses. This is the input for subsequent quality filtering.
3. Place GSM24116 using the [versioned Nantahala alignments](https://github.com/rpyron/CadesCove/blob/03a48210ffbe5940b499d768fbd294a16606e266/data/nantahala-alignments.tar.gz). Align majority-base profiles of shared AHE alleles with MAFFT, project GSM24116 into those coordinates, and retain insertions where it has observed bases. Compare unambiguous calls of the shared alleles across the two alignments. Every locus exceeds 99.86% agreement. The locus table reports the denominator and agreement for each locus.
4. Preserve the 233 pre-filter alignments as individual gzip FASTAs. They span 560,939 alignment columns in total. GSM24116 has 502,431 called bases across 223 loci. The SHA-256 column in the locus table covers each **decompressed** output FASTA.

## Cleaning short stretches in individual alleles

Version 1 retains every original sequence record. At L23, L103, and L115, two local alignment checks supported moving gaps. For these three loci, realign the indicated window, extending 30 columns on each side of the flag, across all alleles with MAFFT 7.526. Align each distinct ungapped sequence once, restore its copies, and preserve the flanks and every allele’s ungapped sequence. The windows gain five, one, and two alignment columns, respectively. Annotation coordinates in this repository still refer to the original merge.

Read evidence was available for I30899 (SRR16784122) and I31923 (SRR16762507). Mask a read-contradicted tract with `N` when its correct sequence cannot be assigned to that copy. At L4, L159 and L224, the masked interval runs from the first through the last difference between the assembled copy and the sequence observed between the read anchors. At L220, 57 fragments linked the replacement to copy 1 of I30899. The 18-base replacement changes seven nucleotide calls. Across both specimens, nine masks cover 138 bases. Sequence-only flags retain their bases. The manifest marks 56 unverified tracts with persistent rarity and nearby repeats as `keep_flagged` for possible follow-up.

## How to interpret the annotations

For each locus, select an observed AHE allele with good coverage and agreement with common bases. Search its ungapped sequence with BLASTX against the complete [NCBI axolotl proteome, GCF_040938575.1](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/040/938/575/GCF_040938575.1_UKY_AmexF1_1/GCF_040938575.1_UKY_AmexF1_1_protein.faa.gz). Keep the top scoring protein at E ≤ 10⁻⁵ (accession breaks ties) and align it to the allele with Exonerate's protein2genome model.

All 233 loci had a protein hit. The map assigns 106,253 complete codons across 223 loci. Eight representatives contain a translated stop in a match block, one model contains a frameshift, and one has no block passing the codon criteria.

The feature table describes the coding region covered by this model. An outer boundary can be the edge of the captured coding fragment. A complete transcript, untranslated exon boundaries and the identity of unaligned flanks require additional evidence. Introns are called only where the model aligns coding sequence across a splice. The reported alignment interval spans any insertions relative to the representative. For each predicted intron, the table gives its splice motif on the transcribed strand and flags unusual motifs or intervals of 30 bases or less for boundary review. Of 18 predicted introns, 11 carry at least one boundary flag. A typical motif alone does not verify splicing.

For codon positions, retain complete translated triplets in match blocks of at least 20 amino acids and 60% amino acid identity. Omit ambiguous codons, split codons and target insertions. A model with a frameshift, an internal translated stop or a strand disagreement is marked for review and contributes no codons to the codon table. The map describes one allele per locus. Assembly errors or indels in other specimens still require sequence-level QC.

## Reproducing the data

These results used Python 3.12.16 with NumPy 2.3.5, MAFFT 7.526, NCBI BLAST+ 2.17.0 and Exonerate 2.4.0. The project cache holds the two original batch directories, the original key and the CadesCove archive under `source/`, the compressed axolotl protein FASTA under `reference/`, and the merged FASTAs under `alignments/`. The source directory also holds the specimen and accession workbooks. The reference directory includes the protein alignment evidence in `protein-evidence.tar.gz`. Any directory containing the inputs can serve as the working cache. The Zenodo archive is pending.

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

To rebuild the cleaned set from the verified original FASTAs, run `python3 scripts/clean.py "$CACHE/alignments" "$OUT/alignments-cleaned-v1"`. The output includes `checksums.tsv` with SHA-256 digests of the decompressed original and cleaned FASTAs.

The merge writes the locus inventory and specimen/allele IDs alongside the alignments. The annotation writes protein, feature and codon tables. Its working directory holds the BLAST hits and Exonerate alignments for inspection.
