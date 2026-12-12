#!/usr/bin/env bash
# 03_qc_map.sh <run> <threads>
#
# QC (fastp) + mapping (bwa-mem2) + fixmate/sort/markdup for one run. Idempotent: each step is skipped
# when its output + marker exist. Input: data/reads/raw/<run>_{1,2}.fastq (paired) or <run>.fastq
# (single-end) from 02_download.sh. Logs: data/reads/logs/03_qc_map_<run>.log
#
# Thread budget: <threads> is the TOTAL for this job. fastp uses <threads>; bwa-mem2 uses <threads>-1
# because samtools fixmate + sort run in the same pipe (together < 1 core). Everything under nice -n 10.
#
# Parameters (reasons in README_mapping.md):
#   fastp  : PE adapter auto-detection (--detect_adapter_for_pe), 3' sliding-window quality trim
#            (--cut_tail, window 4, mean Q20), --length_required 36, default fastp quality/N filters,
#            NO deduplication, poly-G trimming off (not 2-colour chemistry; MiSeq/HiSeq/GAIIx).
#            Pairs where one mate fails are not mapped; orphan mates kept in trimmed/<run>_unpaired.fastq.gz.
#   bwa-mem2 mem: default scoring, read group ID=SM=LB=<run>, PL=ILLUMINA (LS454 for 454 runs);
#            all reads kept (unmapped included); no MAPQ filtering.
#   samtools fixmate -m ; sort ; markdup (mark only, not removed; -s stats).
# After the BAM passes quickcheck and the primary read count equals the fastp output, flagstat /
# stats / idxstats are written and data/reads/bam/<run>.done is touched; then the transient raw FASTQ
# is deleted (recorded in data/reads/logs/deleted_files.tsv).
set -euo pipefail
RUN=$1; T=${2:-3}
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"
export PATH="$ENVB:$PATH"
D="$REPO/data/reads"; RAW="$D/raw"; TRIM="$D/trimmed"; FP="$D/fastp"; BAM="$D/bam"; ST="$D/bam/stats"; LOG="$D/logs"
REF="$D/ref/tsol_wbps_mt.fa"
mkdir -p "$TRIM" "$FP" "$BAM" "$ST" "$LOG" "$D/tmp"
exec >> "$LOG/03_qc_map_${RUN}.log" 2>&1
echo "=== $(date -Is) 03_qc_map.sh $RUN threads=$T host=$(hostname -s)"
[[ -f "$D/ref/BWA_INDEX.done" ]] || { echo "bwa-mem2 index missing"; exit 1; }
BT=$(( T > 1 ? T - 1 : 1 ))

if [[ -f "$RAW/${RUN}_1.fastq" || -f "$TRIM/${RUN}_1.fastq.gz" ]]; then LAYOUT=PE; else LAYOUT=SE; fi
PL=ILLUMINA
if grep -qw "$RUN" <<< "SRR644531 SRR522868 SRR522869"; then PL=LS454; fi
echo "layout=$LAYOUT platform=$PL"

# ---------------- fastp ----------------
if [[ ! -f "$FP/$RUN.fastp.done" ]]; then
  t0=$(date +%s)
  if [[ $LAYOUT == PE ]]; then
    nice -n 10 fastp -w "$T" -i "$RAW/${RUN}_1.fastq" -I "$RAW/${RUN}_2.fastq" \
      -o "$TRIM/${RUN}_1.fastq.gz" -O "$TRIM/${RUN}_2.fastq.gz" \
      --unpaired1 "$TRIM/${RUN}_unpaired.fastq.gz" --unpaired2 "$TRIM/${RUN}_unpaired.fastq.gz" \
      --detect_adapter_for_pe --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
      --length_required 36 --disable_trim_poly_g -z 4 \
      -j "$FP/$RUN.fastp.json" -h "$FP/$RUN.fastp.html" -R "fastp $RUN"
  else
    nice -n 10 fastp -w "$T" -i "$RAW/${RUN}.fastq" -o "$TRIM/${RUN}.fastq.gz" \
      --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
      --length_required 36 --disable_trim_poly_g -z 4 \
      -j "$FP/$RUN.fastp.json" -h "$FP/$RUN.fastp.html" -R "fastp $RUN"
  fi
  echo "fastp seconds=$(( $(date +%s) - t0 ))"
  touch "$FP/$RUN.fastp.done"
fi
# raw FASTQ is transient: delete as soon as fastp has read every extracted read (saves disk during mapping)
NIN=$("$ENVB/python" -I -c "import json,sys;print(json.load(open(sys.argv[1]))['summary']['before_filtering']['total_reads'])" "$FP/$RUN.fastp.json")
NEX=$("$ENVB/python" -I -c "import json,sys;j=json.load(open(sys.argv[1]));print(sum(v['reads'] for k,v in j.items() if k.startswith('file')))" "$RAW/$RUN.extract.json")
echo "fastp input reads=$NIN extracted reads=$NEX"
[[ "$NIN" == "$NEX" ]] || { echo "FASTP INPUT COUNT MISMATCH"; exit 6; }
for f in "$RAW/${RUN}_1.fastq" "$RAW/${RUN}_2.fastq" "$RAW/${RUN}.fastq"; do
  if [[ -f "$f" ]]; then
    printf "%s\t%s\t%s\t%s\n" "$(date -Is)" "${f#$REPO/}" "$(stat -c %s "$f")" "raw FASTQ extracted from verified .sra; fastp input read count = extracted count" >> "$LOG/deleted_files.tsv"
    rm -f "$f"
  fi
done

# ---------------- bwa-mem2 + fixmate + sort + markdup ----------------
if [[ ! -f "$BAM/$RUN.bam.ok" ]]; then
  t0=$(date +%s)
  RG="@RG\tID:$RUN\tSM:$RUN\tLB:$RUN\tPL:$PL"
  if [[ $LAYOUT == PE ]]; then IN=("$TRIM/${RUN}_1.fastq.gz" "$TRIM/${RUN}_2.fastq.gz"); else IN=("$TRIM/${RUN}.fastq.gz"); fi
  rm -f "$BAM/$RUN.bam" "$BAM/$RUN.bam.bai" "$D/tmp/$RUN.sort."*
  nice -n 10 bwa-mem2 mem -t "$BT" -R "$RG" "$REF" "${IN[@]}" 2> "$LOG/03_bwamem2_${RUN}.log" \
    | nice -n 10 samtools fixmate -m -u - - \
    | nice -n 10 samtools sort -u -m 1500M -T "$D/tmp/$RUN.sort" - \
    | nice -n 10 samtools markdup -s -f "$ST/$RUN.markdup.txt" --write-index - "$BAM/$RUN.bam##idx##$BAM/$RUN.bam.bai"
  echo "map+sort+markdup seconds=$(( $(date +%s) - t0 ))"
  nice -n 10 samtools quickcheck -v "$BAM/$RUN.bam"
  touch "$BAM/$RUN.bam.ok"
fi

# ---------------- stats + verification ----------------
nice -n 10 samtools flagstat -O tsv "$BAM/$RUN.bam" > "$ST/$RUN.flagstat.tsv"
nice -n 10 samtools idxstats "$BAM/$RUN.bam" > "$ST/$RUN.idxstats.tsv"
[[ -s "$ST/$RUN.stats.txt" ]] || nice -n 10 samtools stats -r "$REF" "$BAM/$RUN.bam" > "$ST/$RUN.stats.txt"
PRIMARY=$(awk -F'\t' '$3=="primary"{print $1+$2}' "$ST/$RUN.flagstat.tsv")
FASTP_OUT=$("$ENVB/python" -I -c "import json,sys;print(json.load(open(sys.argv[1]))['summary']['after_filtering']['total_reads'])" "$FP/$RUN.fastp.json")
echo "primary reads in BAM=$PRIMARY fastp passed reads=$FASTP_OUT"
if [[ "$PRIMARY" != "$FASTP_OUT" ]]; then
  # fastp after_filtering counts include orphan mates written to --unpaired; compare with the paired files
  if [[ $LAYOUT == PE ]]; then F="$TRIM/${RUN}_1.fastq.gz"; K=2; else F="$TRIM/${RUN}.fastq.gz"; K=1; fi
  NPAIRED=$(( $(zcat "$F" | wc -l) / 4 * K ))
  echo "reads in trimmed paired files=$NPAIRED"
  [[ "$PRIMARY" == "$NPAIRED" ]] || { echo "READ COUNT MISMATCH"; exit 5; }
fi
nice -n 10 samtools quickcheck -v "$BAM/$RUN.bam"
touch "$BAM/$RUN.done"
echo "DONE marker written $(date -Is)"

# ---------------- delete transient raw FASTQ ----------------
for f in "$RAW/${RUN}_1.fastq" "$RAW/${RUN}_2.fastq" "$RAW/${RUN}.fastq"; do
  if [[ -f "$f" ]]; then
    printf "%s\t%s\t%s\t%s\n" "$(date -Is)" "${f#$REPO/}" "$(stat -c %s "$f")" "raw FASTQ extracted from verified .sra; BAM complete and primary read count verified" >> "$LOG/deleted_files.tsv"
    rm -f "$f"
  fi
done
echo "=== $(date -Is) finished"
