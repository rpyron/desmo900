#!/bin/zsh
# Run phase 1 over a specimen list (specimen<TAB>SRA run), JOBS at a time (default 2).
# Usage: do_batch.sh specimens.tsv   (needs POLISH_WORK)
: ${POLISH_WORK:?set POLISH_WORK to the work directory}
cat $1 | xargs -P ${JOBS:-2} -L 1 zsh -c '"$0/run_specimen.sh" "$1" "$2"' ${0:A:h}
echo BATCH DONE
