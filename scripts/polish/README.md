# Read-tested polish (pilot code)

Scripts for the read-tested polish described in `NOTES.md`. Each specimen's reads are mapped separately to its own ungapped seq1 and seq2 haplotypes. Windows the reads dispute are settled by the fragments that span them, and only clear, phase-safe edits outside paralog-flagged loci are kept. These scripts ran the 14-specimen pilot. They are not yet a production pipeline.

Requirements: Python 3.11 (standard library only), samtools, minimap2, sra-tools (`prefetch`, `fasterq-dump`), MAFFT and FastTree.

All scripts work in one work directory (`POLISH_WORK` for the shell scripts, first argument for the Python scripts). It holds `refs/`, `reads/`, `maps/`, `evidence/`, `calib/` and `polish/`. Keep it outside the repository.

```sh
export POLISH_WORK=~/polish-work PYTHON=.venv/bin/python
mkdir -p $POLISH_WORK/{refs,reads,maps,evidence,calib,logs}
# specimens.tsv: specimen<TAB>SRA run, from data/read-sources.tsv
$PYTHON scripts/polish/build_refs.py ~/Dropbox/Projects/desmo900/alignments specimens.tsv $POLISH_WORK/refs
scripts/polish/do_batch.sh specimens.tsv                 # download, map, per-base evidence
$PYTHON scripts/polish/polish.py $POLISH_WORK I27168 ...  # screen, decide, gate, apply
$PYTHON scripts/polish/realign_trees.py $POLISH_WORK ~/Dropbox/Projects/desmo900/alignments 4
$PYTHON scripts/polish/summarize.py $POLISH_WORK          # needs polish_specimens.txt in the work dir
```

| Script | Role |
|---|---|
| `build_refs.py` | Per-allele ungapped references and column maps from the merged alignments |
| `map.sh`, `run_one.sh`, `do_specimen.sh`, `do_batch.sh` | Download, map to each allele set, deduplicate, filter, write evidence |
| `evidence.py` | Per-position read counts (base quality and MAPQ ≥ 20) keyed to alignment columns |
| `engine.py` | Screen and decision rules, with all thresholds in `DEFAULT` |
| `polish.py` | End-to-end run: screen, decide, paralog gate, phase rule, apply edits |
| `realign_trees.py` | Version-2 alignments of touched loci and before/after FastTree comparison |
| `calib_sites.py`, `locus_score.py`, `sweep.py` | Calibration: allele balance, noise ceiling, locus paralog score, sensitivity sweep |
| `summarize.py`, `show.py` | Report numbers and a text view of one window |
