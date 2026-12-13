#!/usr/bin/env bash
# Module 13, step 3: per run fastp -> salmon quant against the species' own WBPS19 decoy-aware index,
# with the parameters of workflow/06_expression/03_trim_quant.sh:
#   fastp --detect_adapter_for_pe --trim_poly_g --cut_tail --cut_tail_window_size 4
#         --cut_tail_mean_quality 20 --length_required 31
#   salmon quant -l A --validateMappings --gcBias --seqBias
# Threads: 2 per tool (slots.py 2). Trimmed FASTQs are temporary.
# Afterwards the kept raw FASTQ is reduced to its first KEEP_PAIRS pairs (default 10,000,000; needed
# by step 4; KEEP_PAIRS=0 keeps all pairs used) to respect the 45 GB end-of-task disk budget.
# Idempotent (.done markers). Usage: 03_trim_quant.sh RUN [RUN ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/xspecies_expression"; FQ="$D/fastq"; TR="$D/trimmed"; Q="$D/salmon"; FPR="$D/fastp"; LOG="$D/logs"
mkdir -p "$TR" "$Q" "$FPR" "$LOG"
T=2; KEEP_PAIRS="${KEEP_PAIRS:-10000000}"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
RUNS_TXT="$ROOT/workflow/13_xspecies_expression/runs.txt"

process() {
  local r="$1" tag; tag=$(awk -v r="$r" '$1==r{print $2}' "$RUNS_TXT")
  local IDX="$D/index/salmon_$tag" r1="$FQ/$r/${r}_1.fastq.gz" r2="$FQ/$r/${r}_2.fastq.gz"
  local t1="$TR/${r}_1.trim.fastq.gz" t2="$TR/${r}_2.trim.fastq.gz"
  [[ -f "$FQ/$r/.ready" ]] || { echo "[$r] not downloaded" >&2; return 1; }
  [[ -f "$IDX/versionInfo.json" ]] || { echo "[$r] salmon index $tag missing" >&2; return 1; }
  if [[ ! -f "$Q/$r/.done" ]]; then
    if [[ ! -f "$FPR/$r.done" ]]; then
      echo "[$r] fastp $(date +%T)"
      $SLOTS $T --tag "fastp_$r" -- fastp -i "$r1" -I "$r2" -o "$t1.part.gz" -O "$t2.part.gz" --detect_adapter_for_pe --trim_poly_g \
        --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --length_required 31 \
        -w $T -z 1 -j "$FPR/$r.fastp.json" -h "$FPR/$r.fastp.html" -R "$r" > "$LOG/$r.fastp.log" 2>&1
      mv "$t1.part.gz" "$t1"; mv "$t2.part.gz" "$t2"; touch "$FPR/$r.done"
    fi
    [[ -f "$t1" && -f "$t2" ]] || { echo "[$r] trimmed files missing: remove $FPR/$r.done and re-run" >&2; return 1; }
    echo "[$r] salmon ($tag) $(date +%T)"; rm -rf "$Q/$r"
    $SLOTS $T --tag "salmon_$r" -- salmon quant -i "$IDX" -l A -1 "$t1" -2 "$t2" --validateMappings --gcBias --seqBias \
      -p $T -o "$Q/$r" > "$LOG/$r.salmon.log" 2>&1
    touch "$Q/$r/.done"
  fi
  rm -f "$t1" "$t2"
  # keep only the first KEEP_PAIRS raw pairs
  if [[ "$KEEP_PAIRS" -gt 0 && ! -f "$FQ/$r/.kept_${KEEP_PAIRS}" ]]; then
    local used; used=$(awk -F'\t' '$1=="pairs_used"{print $2}' "$FQ/$r/.provenance.tsv")
    if [[ "$used" -gt "$KEEP_PAIRS" ]]; then
      echo "[$r] truncating kept FASTQ to first $KEEP_PAIRS pairs $(date +%T)"
      for m in 1 2; do
        $SLOTS 1 --tag "keep_$r" -- seqkit head -j 1 -n "$KEEP_PAIRS" "$FQ/$r/${r}_$m.fastq.gz" -o "$FQ/$r/${r}_$m.fastq.gz.keep.gz"
        local nk; nk=$(zcat "$FQ/$r/${r}_$m.fastq.gz.keep.gz" | awk 'END{print NR/4}')
        [[ "$nk" == "$KEEP_PAIRS" ]] || { echo "[$r] kept file has $nk reads" >&2; return 1; }
        mv "$FQ/$r/${r}_$m.fastq.gz.keep.gz" "$FQ/$r/${r}_$m.fastq.gz"
      done
      ( cd "$FQ/$r" && md5sum "${r}"_*.fastq.gz > "${r}.kept_fastq.md5" )
      printf "pairs_kept_on_disk\t%s\n" "$KEEP_PAIRS" >> "$FQ/$r/.provenance.tsv"
    else
      printf "pairs_kept_on_disk\t%s\n" "$used" >> "$FQ/$r/.provenance.tsv"
    fi
    touch "$FQ/$r/.kept_${KEEP_PAIRS}"
  fi
  echo "[$r] quant done $(date +%T)"
}
for r in "$@"; do process "$r" || echo "[$r] trim/quant failed" >&2; done
