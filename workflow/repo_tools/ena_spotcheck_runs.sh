#!/usr/bin/env bash
# ENA spot check for selected RNA-seq runs (R3-33). Same method as workflow/06_expression/02c_spotcheck_vs_ena.sh
# (first N reads of each ENA FASTQ mate streamed over https and compared, sequence by sequence, with the first N
# reads of the local FASTQ produced by the NCBI fallback), but it writes only to OUTDIR (never into data/ or
# workflow/06_expression/).
#
#   bash workflow/repo_tools/ena_spotcheck_runs.sh OUTDIR RUN [RUN ...]       (N=100000, TIMEOUT=180 s per mate)
# Output: OUTDIR/ena_spotcheck_runs.tsv  run, mate, n_reads_compared, identical_sequences, ena_url, seconds
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUTDIR="${1:?OUTDIR}"; shift
FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"; FQ="$ROOT/data/rnaseq/fastq"
N="${N:-100000}"; TIMEOUT="${TIMEOUT:-180}"
mkdir -p "$OUTDIR"; OUT="$OUTDIR/ena_spotcheck_runs.tsv"; TMP="$OUTDIR/tmp"; mkdir -p "$TMP"
[[ -s "$OUT" ]] || echo -e "run\tmate\tn_reads_compared\tidentical_sequences\tena_url\tseconds\tdate_utc" > "$OUT"
for run in "$@"; do
  urls=$(awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["run_accession"]==r{print $h["fastq_ftp"]}' "$FR")
  [[ -n "$urls" ]] || { echo -e "$run\t-\t0\tnot_in_filereport\t-\t0\t$(date -u +%FT%TZ)" >> "$OUT"; continue; }
  m=0
  for u in ${urls//;/ }; do
    m=$((m + 1)); t0=$(date +%s)
    timeout "$TIMEOUT" curl -sS -A generic-client/1.0 --retry 3 "https://$u" 2>"$TMP/curl.$run.$m.err" |
      zcat 2>/dev/null | head -n $((4 * N)) | awk 'NR%4==2' > "$TMP/e"
    zcat "$FQ/$run/${run}_${m}.fastq.gz" 2>/dev/null | head -n $((4 * N)) | awk 'NR%4==2' > "$TMP/l"
    n=$(wc -l < "$TMP/e")
    if [[ $n -eq 0 ]]; then same="not_compared_ENA_unreachable"
    elif [[ $n -lt $N ]]; then
      if cmp -s <(head -n "$n" "$TMP/l") "$TMP/e"; then same="yes_partial"; else same="NO_MISMATCH"; fi
    elif cmp -s "$TMP/l" "$TMP/e"; then same="yes"; else same="NO_MISMATCH"; fi
    echo -e "$run\t$m\t$n\t$same\thttps://$u\t$(( $(date +%s) - t0 ))\t$(date -u +%FT%TZ)" >> "$OUT"
  done
done
rm -f "$TMP/e" "$TMP/l"
cat "$OUT"
