#!/usr/bin/env bash
# Per run: fastp (adapter + quality trimming, JSON/HTML kept) -> salmon quant on the
# WBPS19 decoy-aware index (--validateMappings --gcBias --seqBias, -l A) ->
# contamination screen of a 2M-pair subsample against the host+parasite screen index.
# Trimmed FASTQs are temporary (deleted after salmon) unless KEEP_TRIMMED=1.
# Idempotent: steps with a .done marker are skipped. Runs whose downloads are not
# md5-verified yet are skipped (re-run later, or use WAIT=1 to poll until all done).
# Usage: 03_trim_quant.sh [RUN ...]     (default: all TRANSCRIPTOMIC runs)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"
D="$ROOT/data/rnaseq"; FQ="$D/fastq"; TR="$D/trimmed"; Q="$D/salmon"; SC="$D/screen"; FPR="$D/fastp"; LOG="$D/logs"
IDX="$D/index/salmon_wbps19_decoy"; SIDX="$D/index/salmon_screen"
mkdir -p "$TR" "$Q" "$SC" "$FPR" "$LOG"
T="${THREADS:-16}"; NSUB="${NSUB:-2000000}"; WAIT="${WAIT:-0}"

if [[ $# -gt 0 ]]; then RUNS=("$@"); else
  mapfile -t RUNS < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["library_source"]=="TRANSCRIPTOMIC"{print $h["run_accession"]}' "$FR"); fi

ready() { [[ -f "$FQ/$1/.ready" ]]; }   # set by 02 (ENA md5) or 02b (NCBI md5 + spot count)

screen() {  # competitive salmon of the 2M-pair subsample vs parasite + host references
  local r="$1"
  [[ -f "$SC/$r/.done" ]] && return 0
  [[ -f "$SIDX/versionInfo.json" ]] || { echo "[$r] screen deferred (index not built yet)"; return 0; }
  echo "[$r] screen $(date +%T)"; rm -rf "$SC/$r/quant"
  salmon quant -i "$SIDX" -l A -1 "$SC/$r/sub_1.fq.gz" -2 "$SC/$r/sub_2.fq.gz" --validateMappings \
    -p "$T" -o "$SC/$r/quant" > "$LOG/$r.screen.log" 2>&1
  touch "$SC/$r/.done"
}

process() {
  local r="$1" r1="$FQ/$1/${1}_1.fastq.gz" r2="$FQ/$1/${1}_2.fastq.gz"
  local t1="$TR/${r}_1.trim.fastq.gz" t2="$TR/${r}_2.trim.fastq.gz"
  if [[ -f "$Q/$r/.done" && -f "$SC/$r/sub.done" ]]; then screen "$r"; [[ "${KEEP_TRIMMED:-0}" == 1 ]] || rm -f "$t1" "$t2"; return 0; fi
  if [[ ! -f "$FPR/$r.done" ]]; then
    echo "[$r] fastp $(date +%T)"
    fastp -i "$r1" -I "$r2" -o "$t1.part.gz" -O "$t2.part.gz" --detect_adapter_for_pe --trim_poly_g \
      --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --length_required 31 \
      -w 8 -z 1 -j "$FPR/$r.fastp.json" -h "$FPR/$r.fastp.html" -R "$r" > "$LOG/$r.fastp.log" 2>&1
    mv "$t1.part.gz" "$t1"; mv "$t2.part.gz" "$t2"; touch "$FPR/$r.done"
  fi
  [[ -f "$t1" && -f "$t2" ]] || { echo "[$r] trimmed files missing but quant not done: remove $FPR/$r.done and re-run" >&2; return 1; }
  if [[ ! -f "$Q/$r/.done" ]]; then
    echo "[$r] salmon $(date +%T)"; rm -rf "$Q/$r"
    salmon quant -i "$IDX" -l A -1 "$t1" -2 "$t2" --validateMappings --gcBias --seqBias \
      -p "$T" -o "$Q/$r" > "$LOG/$r.salmon.log" 2>&1
    touch "$Q/$r/.done"
  fi
  # contamination-screen subsample (kept; small) - taken from the trimmed reads
  if [[ ! -f "$SC/$r/sub.done" ]]; then
    mkdir -p "$SC/$r"
    local n; n=$(python3 -I -c "import json,sys;print(json.load(open(sys.argv[1]))['summary']['after_filtering']['total_reads']//2)" "$FPR/$r.fastp.json")
    local p; p=$(python3 -I -c "import sys;print(min(1.0,float(sys.argv[1])/max(1,int(sys.argv[2]))*1.02))" "$NSUB" "$n")
    { seqkit sample -s 11 -p "$p" -j 4 "$t1" 2>/dev/null || true; } | seqkit head -n "$NSUB" -o "$SC/$r/sub_1.fq.gz"
    { seqkit sample -s 11 -p "$p" -j 4 "$t2" 2>/dev/null || true; } | seqkit head -n "$NSUB" -o "$SC/$r/sub_2.fq.gz"
    touch "$SC/$r/sub.done"
  fi
  screen "$r"
  if [[ "${KEEP_TRIMMED:-0}" != 1 ]]; then rm -f "$t1" "$t2"; fi
  echo "[$r] done $(date +%T)"
}

while :; do
  pending=0
  for r in "${RUNS[@]}"; do
    if [[ -f "$Q/$r/.done" && -f "$SC/$r/.done" ]]; then continue; fi
    if [[ -f "$Q/$r/.done" && -f "$SC/$r/sub.done" && ! -f "$SIDX/versionInfo.json" ]]; then pending=$((pending+1)); continue; fi
    if ready "$r"; then process "$r"; else pending=$((pending+1)); fi
  done
  [[ $pending -eq 0 ]] && { echo "all ${#RUNS[@]} runs quantified"; break; }
  [[ "$WAIT" == 1 ]] || { echo "$pending runs not yet downloaded; re-run when downloads finish" >&2; exit 2; }
  echo "waiting for $pending downloads $(date +%T)"; sleep 120
done
