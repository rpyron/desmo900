#!/bin/zsh
# Download, map and compute evidence for one specimen: do_specimen.sh <spec> <run>
set -eu
P=${POLISH_WORK:?set POLISH_WORK to the work directory}; spec=$1; run=$2
cd $P/reads
if [[ ! -e $spec.done ]]; then
  prefetch --max-size 20G -O sra_$spec $run >/dev/null && \
  fasterq-dump --split-3 -e 4 -t tmp_$spec -O $spec sra_$spec/$run >/dev/null 2>&1 && \
  rm -rf sra_$spec tmp_$spec && touch $spec.done
fi
THREADS=4 ${0:A:h}/run_one.sh $spec
echo "$spec finished $(date +%T)"
