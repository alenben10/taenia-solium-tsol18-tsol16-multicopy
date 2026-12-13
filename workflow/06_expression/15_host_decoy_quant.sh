#!/usr/bin/env bash
# R3-21: re-quantification with the host-augmented index (14_host_decoy_index.sh).
#  (1) full depth, the nine cyst-type runs (study Orrego2024_cysttypes): fastp is re-run with exactly the
#      parameters of 03_trim_quant.sh into data/rnaseq/trimmed/ (one run at a time, <= ~6 GB, deleted after
#      salmon); salmon settings as in 03 (-l A --validateMappings --gcBias --seqBias). Streaming fastp into
#      salmon through named pipes was tried and deadlocks (fastp writes the mates in blocks, salmon reads them
#      in lockstep), so the trimmed reads go to disk as in 03.
#      -> data/rnaseq/host_decoy/salmon/<run>/  (+ fastp.json; the fastp read count is checked against the
#         original data/rnaseq/fastp/<run>.fastp.json and against salmon's num_processed)
#  (2) noise floor: one run (VERIFY_RUN) is also re-trimmed and re-quantified the same way with the ORIGINAL index
#      -> data/rnaseq/host_decoy/salmon_origidx_rerun/<run>/   (re-run vs original = salmon run-to-run noise)
#  (3) the other 24 included runs: the existing 2 M-pair trimmed subsamples data/rnaseq/screen/<run>/sub_{1,2}
#      quantified with both indices (salmon -l A --validateMappings, no bias models) -> data/rnaseq/host_decoy/sub_{orig,host}/<run>/
# Threads: every job goes through slots.py with N=2 (fastp -w 2, salmon -p 2).
# Idempotent: .done markers; a failed job leaves <dir>.failed and the driver continues.
# Usage: 15_host_decoy_quant.sh [full|verify|sub|all]   (default all)
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$(cd "$HERE/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/rnaseq"; HD="$D/host_decoy"; LOG="$HD/logs"; mkdir -p "$HD/salmon" "$LOG"
TR="$D/trimmed"; IDX_H="$D/index/salmon_wbps19_hostdecoy"; IDX_O="$D/index/salmon_wbps19_decoy"
SLOTS="python3 $HERE/slots.py"; MAN="$ROOT/manifests/rnaseq_samples.tsv"
VERIFY_RUN="${VERIFY_RUN:-SRR28957005}"; WHAT="${1:-all}"
FASTP_OPTS="--detect_adapter_for_pe --trim_poly_g --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 --length_required 31"
SALMON_OPTS="-l A --validateMappings --gcBias --seqBias"
# subsample comparison (both indices): without --gcBias/--seqBias. The GC-bias model over the ~740k targets of the
# host-augmented index takes ~5 min per run and 2 M pairs are too few to fit it well; both indices use the same
# settings, so the comparison stays like-for-like.
SUB_SALMON_OPTS="-l A --validateMappings"

runs_where() { python3 -I - "$MAN" "$1" <<'PY'
import csv,sys
rows=list(csv.DictReader(open(sys.argv[1]),delimiter='\t'))
cyst=sys.argv[2]=='cyst'
for r in rows:
    if r['included']!='yes': continue
    if (r['study']=='Orrego2024_cysttypes')==cyst: print(r['run'])
PY
}

trim_quant() {  # run index outdir
  local r="$1" idx="$2" out="$3"
  [[ -f "$out/.done" ]] && return 0
  rm -rf "$out" "$out.failed"; mkdir -p "$out" "$TR"
  local t1="$TR/${r}_1.hd.fastq.gz" t2="$TR/${r}_2.hd.fastq.gz"
  echo "[$r] fastp -> salmon -> $out $(date +%T)"
  $SLOTS 2 --tag "hostdecoy_fastp_$r" -- fastp -i "$D/fastq/$r/${r}_1.fastq.gz" -I "$D/fastq/$r/${r}_2.fastq.gz" \
      -o "$t1" -O "$t2" $FASTP_OPTS -w 2 -z 1 -j "$out/fastp.json" -h "$out/fastp.html" -R "$r" > "$out/fastp.log" 2>&1 \
   && $SLOTS 2 --tag "hostdecoy_salmon_$r" -- salmon quant -i "$idx" $SALMON_OPTS -1 "$t1" -2 "$t2" -p 2 -o "$out" \
      > "$out/salmon.log" 2>&1
  local rc=$?; rm -f "$t1" "$t2"
  # verification: fastp pairs (re-trim) == original fastp pairs == salmon num_processed
  if [[ $rc -eq 0 ]] && python3 -I - "$out" "$D/fastp/$r.fastp.json" > "$out/verify.tsv" <<'PY'
import json,sys
out,orig=sys.argv[1:3]
new=json.load(open(f'{out}/fastp.json'))['summary']['after_filtering']['total_reads']//2
old=json.load(open(orig))['summary']['after_filtering']['total_reads']//2
proc=json.load(open(f'{out}/aux_info/meta_info.json'))['num_processed']
print('pairs_after_fastp_rerun\tpairs_after_fastp_original\tsalmon_num_processed\tidentical')
print(f'{new}\t{old}\t{proc}\t{new==old==proc}')
sys.exit(0 if new==old==proc else 1)
PY
  then touch "$out/.done"; echo "[$r] ok $(tail -1 "$out/verify.tsv")"
  else touch "$out.failed"; echo "[$r] FAILED (rc=$rc) $(cat "$out/verify.tsv" 2>/dev/null | tail -1)" >&2; fi
}

sub_quant() {  # run index outdir
  local r="$1" idx="$2" out="$3" s="$D/screen/$1"
  [[ -f "$out/.done" ]] && return 0
  rm -rf "$out" "$out.failed"
  if $SLOTS 2 --tag "hostdecoy_sub_$r" -- salmon quant -i "$idx" $SUB_SALMON_OPTS -1 "$s/sub_1.fq.gz" -2 "$s/sub_2.fq.gz" \
        -p 2 -o "$out" > "$LOG/$r.$(basename "$(dirname "$out")").log" 2>&1
  then touch "$out/.done"; echo "[$r] sub ok -> $out"; else touch "$out.failed"; echo "[$r] sub FAILED" >&2; fi
}

[[ -f "$IDX_H/versionInfo.json" ]] || { echo "host-decoy index missing: run 14_host_decoy_index.sh" >&2; exit 1; }
if [[ "$WHAT" == full || "$WHAT" == all ]]; then
  for r in $(runs_where cyst); do trim_quant "$r" "$IDX_H" "$HD/salmon/$r"; done; fi
if [[ "$WHAT" == verify || "$WHAT" == all ]]; then
  trim_quant "$VERIFY_RUN" "$IDX_O" "$HD/salmon_origidx_rerun/$VERIFY_RUN"; fi
if [[ "$WHAT" == sub || "$WHAT" == all ]]; then
  for r in $(runs_where other); do
    sub_quant "$r" "$IDX_O" "$HD/sub_orig/$r"; sub_quant "$r" "$IDX_H" "$HD/sub_host/$r"; done; fi
n_fail=$(find "$HD" -maxdepth 3 -name '*.failed' | wc -l)
echo "15_host_decoy_quant finished $(date +%T); failed jobs: $n_fail"
[[ $n_fail -eq 0 ]]
