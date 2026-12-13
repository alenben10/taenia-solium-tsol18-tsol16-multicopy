#!/usr/bin/env bash
# 78_thyd_kmer_count.sh: count the T. hydatigena target 25-mers (made by `78_thyd_kmer.py targets`) in SRR13396652,
# streamed from the verified .sra (no FASTQ on disk). Same pipeline as 71_xsp_kmer_count.sh (which is not modified):
#   fastq-dump -Z --split-spot | tee >(awk: reads, bases) | jellyfish count -m 25 -C -t 1 --if targets.fa /dev/stdin
#   jellyfish dump -c -L 1 | gzip -> SRR13396652.counts.gz ; stream_stats.tsv (QC Q1 of script 72: reads = 2 x spots,
#   bases = manifest bases). Before streaming: size and md5 of the .sra against manifests/reads_xspecies_runs.tsv
#   (refuses to run on a mismatch). Re-runnable: skipped when counts.gz and stream_stats.tsv exist. RAM: the jellyfish
#   hash holds only the target k-mers (~2 x n targets entries); run under the shared RAM token anyway.
# Inputs : data/reads_xspecies/sra/SRR13396652.sra; data/reads_xspecies/thyd/kmer/targets.fa
# Outputs: data/reads_xspecies/thyd/kmer/SRR13396652.{counts.gz, stream_stats.tsv}; logs/78_SRR13396652.log
# Command (repo root; detached, as run):
#   systemd-run --user --unit=adhesome-reads-thyd-kmer --working-directory=$PWD -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 \
#     -p StandardOutput=append:$PWD/data/reads_xspecies/logs/78_SRR13396652.log \
#     -p StandardError=append:$PWD/data/reads_xspecies/logs/78_SRR13396652.log -- bash workflow/12_reads/78_thyd_kmer_count.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
. "$HERE/_env.sh"
RUN=SRR13396652
SRA="$REPO/data/reads_xspecies/sra/$RUN.sra"
KD="$REPO/data/reads_xspecies/thyd/kmer"
LOGD="$REPO/data/reads_xspecies/logs"
LOCK="$REPO/data/reads/ram_token.lock"
if [ -s "$KD/$RUN.counts.gz" ] && [ -s "$KD/$RUN.stream_stats.tsv" ]; then echo "[78] counts exist, skipped" >&2; exit 0; fi
read -r SIZE MD5 < <(awk -F'\t' -v r=$RUN 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $1==r{print $h["size_downloaded"], $h["md5_downloaded"]}' \
  "$REPO/manifests/reads_xspecies_runs.tsv")
[ "$(stat -c %s "$SRA")" = "$SIZE" ] || { echo "[78] size mismatch" >&2; exit 1; }
[ "$(nice -n 10 md5sum "$SRA" | cut -c1-32)" = "$MD5" ] || { echo "[78] md5 mismatch" >&2; exit 1; }
echo "[78] $RUN size/md5 = manifest ($SIZE, $MD5) $(date -Is)" >&2
NT=$(grep -c '^>' "$KD/targets.fa"); HASH=$(( NT * 2 ))
T0=$(date +%s)
echo "[78] $RUN start $(date -Is) targets=$NT hash=$HASH" >&2
flock "$LOCK" bash -c "set -o pipefail; nice -n 10 '$ENVBIN/fastq-dump' -Z --split-spot '$SRA' 2>>'$LOGD/78_${RUN}.fastq-dump.log' \
  | tee >(nice -n 10 awk 'NR%4==2{n++; b+=length(\$0)} END{printf \"%d\t%d\n\", n, b}' > '$KD/$RUN.stream.tmp') \
  | nice -n 10 '$ENVBIN/jellyfish' count -m 25 -C -s $HASH -t 1 --if '$KD/targets.fa' -o '$KD/$RUN.jf' /dev/stdin"
sleep 5
nice -n 10 "$ENVBIN/jellyfish" dump -c -L 1 "$KD/$RUN.jf" | nice -n 10 gzip -c > "$KD/$RUN.counts.gz.tmp"
mv "$KD/$RUN.counts.gz.tmp" "$KD/$RUN.counts.gz"
SZ=$(stat -c %s "$KD/$RUN.jf")
printf "%s\t%s\t%s\t%s\t%s\n" "data/reads_xspecies/thyd/kmer/$RUN.jf" "$SZ" "not recorded" "$(date -Is)" \
  "jellyfish binary hash (regenerable by 78_thyd_kmer_count.sh); the dump $RUN.counts.gz is kept" >> "$LOGD/deleted_files.tsv"
rm -f "$KD/$RUN.jf"
printf "run\treads\tbases\tseconds\n%s\t%s\t%s\n" "$RUN" "$(cat "$KD/$RUN.stream.tmp")" "$(( $(date +%s) - T0 ))" > "$KD/$RUN.stream_stats.tsv"
rm -f "$KD/$RUN.stream.tmp"
echo "[78] $RUN done $(date -Is): $(tail -1 "$KD/$RUN.stream_stats.tsv")" >&2
