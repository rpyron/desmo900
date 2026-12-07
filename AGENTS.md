# Working on desmo900

- Keep the public methods and instructions in `README.md`. Keep current state, decisions, open questions, and the next step in `NOTES.md`. Rewrite stale entries after a meaningful change and include the updated notes in each commit.
- Keep the repository focused on reproducible methods, small tables, and final gene trees. Large source files and alignments belong in the Dropbox cache (`~/Dropbox/Projects/desmo900/`: `source/` and `alignments/` only). Use scratch space for exploratory runs and reads, and delete reads when done.
- Preserve the merged FASTAs and their checksums in `data/loci.tsv`. Write any cleaned or rebuilt alignments as a separate version. Keep specimen and allele IDs stable so terminal groups can be assigned in a translation table.
- Discuss new analyses before running them, and keep each step small: agree on the question and decision rule, pilot on a few loci or specimens, show concrete examples, then scale. Do not expand scope or keep exploratory code without agreement. Push only when the owner asks.
- Assume the data are generally good and be lenient. Use our own code for quality work. Do not mask anything to N until the owner has decided how.
- Prefer read-supported fixes: the planned next phase is a read-based rebuild of each specimen's haplotypes on the merge scaffold (see `NOTES.md`). Phased haplotypes should not contain ambiguity codes.
