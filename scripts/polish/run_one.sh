#!/bin/zsh
# Map and compute evidence for one specimen.
set -eu
P=${POLISH_WORK:?set POLISH_WORK to the work directory}
${0:A:h}/map.sh $1
for a in 1 2; do ${PYTHON:-python3} ${0:A:h}/evidence.py $P $1 $a; done
