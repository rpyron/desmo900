# Project handoff

## Current state

The working baseline is the 233 original merged FASTAs in `~/Dropbox/Projects/desmo900/alignments/`. All match the SHA-256 values in `data/loci.tsv`. They contain 904 AHE specimens with two allele records per locus and the single unphased GSM24116 record at 223 loci. Protein-guided annotation assigns 106,253 complete codons across 223 loci.

## Fresh screen

[The manifest](data/tract-manifest.tsv) contains 13,585 specimen-by-locus intervals across 232 loci and 862 specimens. There are 9,904 rare-base-only intervals, 2,511 pair-disagreement-only intervals, and 1,170 with both signals. Four intervals belong to GSM24116. In 5,892 intervals, at least ten bases on each flank are callable in the single record or comparable between both copies. All outcomes are open. The screening script reads only the original FASTAs, locus inventory, and accession workbook.

## Plan to discuss

1. Review intervals in batches by locus. Align each overlapping region once, using callable flanks to choose comparison alleles. Keep separate track of both-signal, single-signal, sparsely covered, and unphased cases. Inspect matched unflagged windows across these groups to check what discovery misses.
2. Decide which evidence justifies keeping an observed variant or moving gaps while preserving its nucleotides. For the remaining cases, group intervals by specimen so one read run covers its outstanding loci. Use GSM24116’s original genome calls and alignment projection for its four intervals.
3. Agree on the minimum evidence for replacing an allele’s sequence, masking a short unreliable stretch, and handling unavailable or inconclusive reads. Record the evidence and outcome per copy. A later cleaned set should account for every change against this manifest.

The present deliverables end at candidate discovery. The gene trees, final partitions, and archive follow sequence adjudication.
