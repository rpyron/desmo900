# Read-tested polish

Scripts for the read-tested polish described in `NOTES.md`. Each specimen's reads are mapped separately to its own ungapped seq1 and seq2 haplotypes. Windows the reads dispute are settled by the fragments that span them. Only clear, phase-safe edits outside paralog-flagged loci are kept.

**Status:** restructured into two phases after the 14-specimen pilot. The new layout has been syntax-checked but not yet run. The pilot numbers in `NOTES.md` came from the earlier single-script version (`polish.py`, commit `13250ac`). Before scaling, rerun the 14 pilot specimens through phases 1 and 2 and confirm the results match.

**Requirements:** Python 3.11 (standard library only), samtools, minimap2, sra-tools (`prefetch`, `fasterq-dump`), MAFFT and FastTree.

**Thresholds:** every threshold lives in [`config.json`](config.json). Phase 1 stores a hash of that file in each proposals file. If you change any value, phase 1 redoes every specimen, and phase 2 refuses to mix proposals made under different hashes. The mapping filters (MAPQ and base quality ≥20) are fixed in `map.sh` and `evidence.py`.

## Running it

All scripts use one work directory, set by `POLISH_WORK` for the shell scripts and given as the first argument to the Python scripts. Keep it outside the repository.

```sh
export POLISH_WORK=~/polish-work PYTHON=.venv/bin/python
mkdir -p $POLISH_WORK/{refs,reads,maps,evidence,logs}
# specimens.tsv: specimen<TAB>SRA run, from data/read-sources.tsv
$PYTHON scripts/polish/build_refs.py ~/Dropbox/Projects/desmo900/alignments specimens.tsv $POLISH_WORK/refs

# Phase 1, per specimen: download, map, evidence, proposals (resumable)
DELETE_READS=1 JOBS=2 scripts/polish/do_batch.sh specimens.tsv

# Phase 2, all specimens together: paralog gate, phase rule, edits, locus table
$PYTHON scripts/polish/phase2.py $POLISH_WORK

# Version-2 alignments, then a before/after tree check on chosen loci
$PYTHON scripts/polish/realign.py $POLISH_WORK ~/Dropbox/Projects/desmo900/alignments --method add --threads 4
$PYTHON scripts/polish/compare_trees.py $POLISH_WORK ~/Dropbox/Projects/desmo900/alignments L122 L141
```

- **Phase 1** (`run_specimen.sh` → `phase1.py`) needs only one specimen's reads and changes no sequence, so specimens can run in any order and their reads can be deleted afterwards. A specimen whose evidence and proposals are current is skipped.
- **Phase 2** reruns in seconds whenever specimens are added, so the paralog score and gates always reflect every specimen scored so far.

## Outputs (in the work directory)

| Path | Contents |
|---|---|
| `proposals/<spec>.json` | Phase 1 per specimen: stats, per-locus tested and odd sites, conflicting links, every screened window with its decision and phase verdict |
| `polish/locus_table.tsv` | Per locus: tested and odd sites, paralog score, specimens with conflicting links, whether edits are blocked, edits, needs realignment. This is the annotation table for the later paralog work. |
| `polish/edits.tsv` | Accepted edits with their evidence |
| `polish/blocked.tsv` | Proposals held back, with the reason |
| `polish/haplotypes/` | Edited ungapped haplotypes for each edited specimen and allele |
| `polish/run.json` | Config, specimens, counts, paralog loci, loci needing realignment |
| `polish/aln_v2/` | Version-2 alignments of edited loci, plus `checksums.tsv`. The frozen merge is never modified. |
| `polish/trees.json` | Tree comparison: original, row-shuffled control and v2 |

## Scripts

| Script | Role |
|---|---|
| `config.json` | All polish thresholds |
| `build_refs.py` | Per-allele ungapped references and column maps from the merged alignments |
| `do_batch.sh`, `run_specimen.sh`, `map.sh` | Download, map to each allele set, deduplicate and filter, then evidence and phase 1 for one specimen |
| `evidence.py` | Per-position read counts keyed to alignment columns |
| `engine.py` | Screen (including insertions), adaptive homopolymer-aware windows, the decision, phase links and conflicting links |
| `phase1.py`, `phase2.py` | The two phases above |
| `realign.py` | Version-2 alignments: column writes for same-length edits, `mafft --add` or full `mafft --auto` for length changes. Every record is checked against its edited haplotype. |
| `compare_trees.py` | FastTree before and after, with a row-shuffled control |
| `calib_sites.py`, `locus_score.py` | Calibration of allele balance, the noise ceiling and the locus paralog score |
| `show.py` | Text view of one window |
