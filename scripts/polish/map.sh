#!/bin/zsh
# Map one specimen's reads separately to its seq1 and seq2 references.
# Deduplicates, keeps MAPQ>=20 primary alignments, writes maps/<spec>.seq<a>.bam
set -eu
P=${POLISH_WORK:?set POLISH_WORK to the work directory}
spec=$1
T=${THREADS:-8}
R=$P/reads/$spec
cd $P/maps
for a in 1 2; do
  ref=$P/refs/$spec.seq$a.fa
  out=$spec.seq$a.bam
  [[ -s $out ]] && continue
  parts=()
  pairs=($R/*_1.fastq(N))
  if (( ${#pairs} )); then
    r1=$pairs[1]; r2=${r1/_1.fastq/_2.fastq}
    minimap2 -ax sr -t $T $ref $r1 $r2 2>/dev/null \
      | samtools fixmate -m -u - - | samtools sort -u -@4 -o $spec.$a.pe.bam -
    parts+=$spec.$a.pe.bam
  fi
  singles=($R/*.fastq(N))
  singles=(${singles:#*_[12].fastq})
  if (( ${#singles} )); then
    minimap2 -ax sr -t $T $ref $singles[1] 2>/dev/null \
      | samtools fixmate -m -u - - | samtools sort -u -@4 -o $spec.$a.se.bam -
    parts+=$spec.$a.se.bam
  fi
  samtools merge -f -u - $parts \
    | samtools markdup -r -u - - 2>/dev/null \
    | samtools view -b -q 20 -F 0x904 -o $out -
  samtools index $out
  rm -f $parts
  echo "$spec seq$a: $(samtools view -c $out) reads kept"
done
