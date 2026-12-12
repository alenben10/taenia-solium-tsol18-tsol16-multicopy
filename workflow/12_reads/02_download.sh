#!/usr/bin/env bash
# 02_download.sh <run> [fetch|extract|all] [nblocks] [block_spots]
#
# Download one SRA run from the NCBI SRA public cloud bucket (AWS ODP, the location returned by the
# NCBI SRA Data Locator 'sdl/2/retrieve'), verify size + md5 against the locator record and run
# vdb-validate; then extract FASTQ to data/reads/raw/.
#
#   fetch   : download + verify only (network-bound; may run alongside a mapping job)
#   extract : FASTQ extraction from the verified .sra (CPU: 1-2 threads)
#   all     : both (default)
#
# Subsampling (when nblocks > 0): nblocks evenly spaced, contiguous blocks of block_spots spots each,
# block i (0-based) starting at spot floor(i*N/nblocks)+1, N = total spots in the run (from the .sra).
# The exact spot ranges are written to data/reads/raw/<run>.subsample_blocks.tsv.
# Without subsampling, all spots are extracted with fasterq-dump --split-3.
#
# Outputs: data/reads/sra/<run>/<run>.sra (transient), data/reads/raw/<run>_{1,2}.fastq (transient,
#          or <run>.fastq for single-end), data/reads/raw/<run>.extract.json (counts), markers *.done
set -euo pipefail
RUN=$1; MODE=${2:-all}; NBLOCKS=${3:-0}; BLOCK=${4:-0}
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"
export PATH="$ENVB:$PATH"
D="$REPO/data/reads"; SRA="$D/sra/$RUN"; RAW="$D/raw"; LOG="$D/logs"; META="$D/meta"
mkdir -p "$SRA" "$RAW" "$LOG" "$META"
exec >> "$LOG/02_download_${RUN}.log" 2>&1
echo "=== $(date -Is) 02_download.sh $*"

fetch() {
  [[ -f "$SRA/$RUN.verified" ]] && { echo "already verified"; return 0; }
  local sdl="$META/sdl_${RUN}_s3.json"
  curl -sS --retry 5 -o "$sdl" "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$RUN&location=s3.us-east-1&filetype=run"
  read -r URL SIZE MD5 < <("$ENVB/python" -I -c "
import json,sys
d=json.load(open(sys.argv[1]))
f=[f for r in d['result'] for f in r['files'] if f['type']=='sra'][0]
print(f['locations'][0]['link'], f['size'], f['md5'])" "$sdl")
  echo "URL=$URL SIZE=$SIZE MD5=$MD5"
  local t0=$(date +%s)
  nice -n 10 curl -sS -C - --retry 10 --retry-delay 30 -o "$SRA/$RUN.sra" "$URL"
  local t1=$(date +%s)
  local gsize=$(stat -c %s "$SRA/$RUN.sra")
  local gmd5=$(nice -n 10 md5sum "$SRA/$RUN.sra" | cut -d' ' -f1)
  echo "downloaded size=$gsize md5=$gmd5 seconds=$((t1-t0))"
  [[ "$gsize" == "$SIZE" && "$gmd5" == "$MD5" ]] || { echo "SIZE/MD5 MISMATCH"; exit 2; }
  nice -n 10 vdb-validate "$SRA/$RUN.sra" > "$LOG/02_vdbvalidate_${RUN}.log" 2>&1 || { echo "vdb-validate FAILED"; cat "$LOG/02_vdbvalidate_${RUN}.log"; exit 3; }
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$RUN" "$URL" "$SIZE" "$MD5" "$gsize" "$gmd5" "$((t1-t0))" "$(date -Is)" > "$SRA/$RUN.verified"
  echo "verified"
}

extract() {
  [[ -f "$RAW/$RUN.extract.done" ]] && { echo "already extracted"; return 0; }
  [[ -f "$SRA/$RUN.verified" ]] || { echo "not verified"; exit 4; }
  cd "$RAW"
  local N; N=$(sra-stat --quick --xml "$SRA/$RUN.sra" | grep -o 'spot_count="[0-9]*"' | head -1 | grep -o '[0-9]*' || true)
  if [[ -z "$N" ]]; then N=$(vdb-dump --info "$SRA/$RUN.sra" | awk '/^count/{gsub(",","",$3);print $3}'); fi
  echo "total spots in .sra: $N"
  rm -f "${RUN}_1.fastq" "${RUN}_2.fastq" "${RUN}.fastq"
  if (( NBLOCKS > 0 )); then
    printf "run\tblock\tfirst_spot\tlast_spot\tn_spots\ttotal_spots_in_run\n" > "$RUN.subsample_blocks.tsv"
    for ((i=0;i<NBLOCKS;i++)); do
      local s=$(( i*N/NBLOCKS + 1 )); local e=$(( s + BLOCK - 1 )); (( e > N )) && e=$N
      printf "%s\t%d\t%d\t%d\t%d\t%d\n" "$RUN" "$i" "$s" "$e" "$((e-s+1))" "$N" >> "$RUN.subsample_blocks.tsv"
      # --split-files on a paired run writes RUN_1.fastq / RUN_2.fastq; per block into tmp then appended
      nice -n 10 fastq-dump --split-files --skip-technical -N "$s" -X "$e" \
        --defline-seq '@$ac.$si' --defline-qual '+' -O "$RAW/tmp_$RUN" "$SRA/$RUN.sra"
      for m in 1 2; do cat "$RAW/tmp_$RUN/${RUN}_$m.fastq" >> "${RUN}_$m.fastq"; done
      rm -rf "$RAW/tmp_$RUN"
      echo "block $i $s-$e done $(date -Is)"
    done
  else
    nice -n 10 fasterq-dump --split-3 --skip-technical -e 2 -t "$D/tmp" \
      --seq-defline '@$ac.$si' --qual-defline '+' -O "$RAW" "$SRA/$RUN.sra"
  fi
  # count records per file
  "$ENVB/python" -I - "$RUN" "$RAW" "$N" "$NBLOCKS" "$BLOCK" <<'PY'
import sys, os, json
run, raw, N, nb, blk = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
out = {"run": run, "total_spots_in_sra": N, "nblocks": nb, "block_spots": blk}
for suf in ("_1", "_2", ""):
    p = os.path.join(raw, f"{run}{suf}.fastq")
    if not os.path.exists(p):
        continue
    n = b = 0; mn = 10**9; mx = 0
    with open(p, "rb") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                L = len(line) - 1; n += 1; b += L; mn = min(mn, L); mx = max(mx, L)
    out[f"file{suf or '_SE'}"] = {"reads": n, "bases": b, "min_len": mn, "max_len": mx, "mean_len": b / n if n else 0}
json.dump(out, open(os.path.join(raw, f"{run}.extract.json"), "w"), indent=1)
print(json.dumps(out))
PY
  touch "$RAW/$RUN.extract.done"
}

case "$MODE" in
  fetch) fetch ;;
  extract) extract ;;
  all) fetch; extract ;;
  *) echo "unknown mode $MODE"; exit 1 ;;
esac
echo "=== $(date -Is) finished $RUN $MODE"
