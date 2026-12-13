#!/usr/bin/env bash
# 71: count the target 25-mers of one species (made by 70) in each of its Illumina runs, streamed from the .sra.
#
# Per run:  fastq-dump -Z --split-spot <RUN>.sra            (both mates, one FASTQ record per mate, to stdout)
#             | tee >(awk: reads and bases streamed)          (QC: must equal spots x 2 and bases of the manifest)
#             | jellyfish count -m 25 -C -t 1 --if targets.fa /dev/stdin
#           jellyfish dump -c -L 1 | gzip  ->  <RUN>.counts.gz   (k-mers absent from the dump have count 0)
# No FASTQ is written to disk. One jellyfish thread; fastq-dump and awk are single processes (the pipeline uses
# about 1.3 cores in practice: jellyfish is the bottleneck, ~10 Mbp/s on this machine).
# Inputs : data/reads_xspecies/sra/<RUN>.sra; data/reads_xspecies/<sp>/kmer/targets.fa
# Outputs: data/reads_xspecies/<sp>/kmer/<RUN>.counts.gz, <RUN>.stream_stats.tsv (run, reads, bases, seconds),
#          data/reads_xspecies/logs/71_<RUN>.log
# Command (repo root): bash workflow/12_reads/71_xsp_kmer_count.sh <sp> [RUN ...]    (default: all runs of <sp>)
#          T. multiceps SRR3103080 ~21 min; T. saginata ~11-12 min per run; T. asiatica ~10 min per run.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
. "$HERE/_env.sh"
SP="$1"; shift || true
case "$SP" in
  tmul) RUNS_DEFAULT="SRR3103080" ;;
  tsag) RUNS_DEFAULT="SRR2890401 SRR2890402" ;;
  tasi) RUNS_DEFAULT="SRR2890209 SRR2890205" ;;
  *) echo "species must be tmul, tsag or tasi" >&2; exit 1 ;;
esac
RUNS="${*:-$RUNS_DEFAULT}"
KD="$REPO/data/reads_xspecies/$SP/kmer"
LOGD="$REPO/data/reads_xspecies/logs"
mkdir -p "$LOGD"
NT=$(grep -c '^>' "$KD/targets.fa")
HASH=$(( NT * 2 ))
for RUN in $RUNS; do
  if [ -s "$KD/$RUN.counts.gz" ] && [ -s "$KD/$RUN.stream_stats.tsv" ]; then
    echo "[71] $RUN: counts exist, skipped" >&2; continue
  fi
  T0=$(date +%s)
  echo "[71] $RUN start $(date -Is) targets=$NT hash=$HASH" | tee "$LOGD/71_$RUN.log" >&2
  nice -n 10 "$ENVBIN/fastq-dump" -Z --split-spot "$REPO/data/reads_xspecies/sra/$RUN.sra" 2>>"$LOGD/71_$RUN.log" \
    | tee >(nice -n 10 awk 'NR%4==2{n++; b+=length($0)} END{printf "%d\t%d\n", n, b}' > "$KD/$RUN.stream.tmp") \
    | nice -n 10 "$ENVBIN/jellyfish" count -m 25 -C -s "$HASH" -t 1 --if "$KD/targets.fa" -o "$KD/$RUN.jf" /dev/stdin
  sleep 2   # let the awk process substitution flush
  nice -n 10 "$ENVBIN/jellyfish" dump -c -L 1 "$KD/$RUN.jf" | nice -n 10 gzip -c > "$KD/$RUN.counts.gz.tmp"
  mv "$KD/$RUN.counts.gz.tmp" "$KD/$RUN.counts.gz"
  SZ=$(stat -c %s "$KD/$RUN.jf")   # binary hash, regenerable; the dump is kept; deletion logged
  [ -s "$LOGD/deleted_files.tsv" ] || printf "path\tbytes\tmd5_or_n_reads\tdate\treason\n" > "$LOGD/deleted_files.tsv"
  printf "%s\t%s\t%s\t%s\t%s\n" "data/reads_xspecies/$SP/kmer/$RUN.jf" "$SZ" "not recorded" "$(date -Is)" \
    "jellyfish binary hash (regenerable by 71); the dump $RUN.counts.gz is kept" >> "$LOGD/deleted_files.tsv"
  rm -f "$KD/$RUN.jf"
  T1=$(date +%s)
  printf "run\treads\tbases\tseconds\n%s\t%s\t%s\n" "$RUN" "$(cat "$KD/$RUN.stream.tmp")" "$((T1 - T0))" \
    > "$KD/$RUN.stream_stats.tsv"
  rm -f "$KD/$RUN.stream.tmp"
  echo "[71] $RUN done $(date -Is): $(tail -1 "$KD/$RUN.stream_stats.tsv")" | tee -a "$LOGD/71_$RUN.log" >&2
done
