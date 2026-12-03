#!/bin/bash
# Skmer distances for the Columbicola skims. Skmer 3.3 reads only uncompressed .fq, so each <run>.fq.gz is
# decompressed into <work>/fq, `skmer reference` builds the library and distance matrix, and the .fq copies are
# deleted afterwards. Writes <work>/skmer-dist.txt (raw) and <work>/skmer-dist-jc.txt (-t, Jukes-Cantor).
#   run_skmer.sh <skims dir> <work dir> [threads]
SK="$1"; W="$2"; P="${3:-8}"; B=~/miniconda3/envs/skmer/bin
export PATH="$B:$PATH"
mkdir -p "$W/fq"
for f in "$SK"/*.fq.gz; do
  r=$(basename "$f" .fq.gz); [ -s "$SK/$r.done" ] || { echo "skip unfinished $r"; continue; }
  [ -s "$W/fq/$r.fq" ] || gzip -dc "$f" > "$W/fq/$r.fq"
done
echo "inputs: $(ls "$W/fq" | wc -l)"
cd "$W" && date && skmer reference fq -l library -o skmer-dist -p "$P" && date && \
  skmer distance library -o skmer-dist-jc -t -p "$P" && date && rm -rf "$W/fq" && echo SKMER_DONE
