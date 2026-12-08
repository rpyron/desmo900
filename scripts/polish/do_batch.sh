#!/bin/zsh
# Run do_specimen.sh over a specimen list, two at a time.
P=${POLISH_WORK:?set POLISH_WORK to the work directory}
cat $1 | xargs -P 2 -L 1 zsh -c '"$0/do_specimen.sh" "$1" "$2"' ${0:A:h}
echo BATCH DONE
