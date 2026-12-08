#!/bin/zsh
# Phase 1 for one specimen: download reads, map to its own seq1 and seq2,
# per-base evidence, then proposals/<spec>.json. Resumable: finished steps are
# skipped. With DELETE_READS=1 the FASTQs are removed once evidence exists
# (the small target BAMs in maps/ are kept for phase-1 reruns).
# Usage: run_specimen.sh <spec> <sra_run>   (needs POLISH_WORK; PYTHON optional)
set -eu
P=${POLISH_WORK:?set POLISH_WORK to the work directory}
H=${0:A:h}; PY=${PYTHON:-python3}; spec=$1; run=$2
mkdir -p $P/reads $P/maps $P/evidence $P/proposals
if [[ ! -s $P/evidence/$spec.seq2.tsv.gz ]]; then
  if [[ ! -e $P/reads/$spec.done ]]; then
    cd $P/reads
    prefetch --max-size 20G -O sra_$spec $run >/dev/null
    fasterq-dump --split-3 -e 4 -t tmp_$spec -O $spec sra_$spec/$run >/dev/null 2>&1
    rm -rf sra_$spec tmp_$spec && touch $spec.done
  fi
  THREADS=${THREADS:-4} $H/map.sh $spec
  for a in 1 2; do $PY $H/evidence.py $P $spec $a; done
fi
[[ ${DELETE_READS:-0} == 1 ]] && rm -rf $P/reads/$spec
$PY $H/phase1.py $P $spec
echo "$spec phase 1 finished $(date +%T)"
