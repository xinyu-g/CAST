#!/bin/bash
# Make ~400 Mbp genome skims for the Columbicola runs (Boyd et al. 2017, PRJNA296666) by streaming the start of
# each ENA fastq: skip the first SKIP read pairs (edge tiles, N-heavy), keep the next KEEP pairs of R1 and of R2,
# write them to <out>/<run>.fq.gz. Only the needed prefix of each gzip file is downloaded.
#   fetch_skims.sh <ena runs tsv> <out dir> [parallel jobs]
RUNS="$1"; OUT="$2"; J="${3:-4}"; SKIP=200000; KEEP=1250000
one() {
  run="$1"; urls="$2"; out="$3"
  [ -s "$out/$run.done" ] && return 0
  : > "$out/$run.fq.gz.part"
  for u in ${urls//;/ }; do
    curl -s --retry 5 --retry-delay 10 "https://$u" | gzip -dc 2>/dev/null \
      | tail -n +$((4 * SKIP + 1)) | head -n $((4 * KEEP)) | gzip -1 >> "$out/$run.fq.gz.part"
  done
  n=$(gzip -dc "$out/$run.fq.gz.part" | wc -l)
  if [ "$n" -eq $((8 * KEEP)) ]; then mv "$out/$run.fq.gz.part" "$out/$run.fq.gz"; echo "$n" > "$out/$run.done"; echo "OK $run";
  else echo "SHORT $run $n lines"; fi
}
export -f one; export SKIP KEEP
tail -n +2 "$RUNS" | awk -F'\t' '{print $1 "\t" $8}' | \
  xargs -P "$J" -L 1 bash -c 'one "$0" "$1" "'"$OUT"'"'
echo FETCH_DONE
