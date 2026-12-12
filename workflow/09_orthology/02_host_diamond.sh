#!/usr/bin/env bash
# Host similarity search independent of orthogroup inference (task 3).
# DIAMOND --ultra-sensitive, all T. solium (tsol_wbps) proteins vs human and vs pig,
# plus the reverse searches (host -> T. solium) for reciprocal-best-hit calls.
# Usage: bash workflow/09_orthology/02_host_diamond.sh [threads]   (from repo root, env activated)
set -euo pipefail
T=${1:-8}
IN=data/orthology/of_input
OUT=data/orthology/host_diamond
mkdir -p "$OUT"
for s in tsol_wbps hsap sscr; do
  [ -s "$OUT/$s.dmnd" ] || nice -n 10 diamond makedb --in "$IN/$s.fa" -d "$OUT/$s" --quiet
done
FWD="qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovhsp scovhsp qseq_gapped sseq_gapped"
REV="qseqid sseqid pident length evalue bitscore qlen slen qcovhsp scovhsp"
for h in hsap sscr; do
  if [ ! -s "$OUT/tsol_vs_$h.tsv.gz" ]; then
    /usr/bin/time -v -o "$OUT/tsol_vs_$h.time" nice -n 10 diamond blastp --ultra-sensitive \
      -q "$IN/tsol_wbps.fa" -d "$OUT/$h" -e 1e-3 -k 50 -p "$T" --quiet \
      --outfmt 6 $FWD -o "$OUT/tsol_vs_$h.tsv"
    gzip -f "$OUT/tsol_vs_$h.tsv"
  fi
  if [ ! -s "$OUT/${h}_vs_tsol.tsv.gz" ]; then
    /usr/bin/time -v -o "$OUT/${h}_vs_tsol.time" nice -n 10 diamond blastp --ultra-sensitive \
      -q "$IN/$h.fa" -d "$OUT/tsol_wbps" -e 1e-3 -k 5 -p "$T" --quiet \
      --outfmt 6 $REV -o "$OUT/${h}_vs_tsol.tsv"
    gzip -f "$OUT/${h}_vs_tsol.tsv"
  fi
done
echo done
