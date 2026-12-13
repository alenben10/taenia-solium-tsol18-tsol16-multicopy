#!/usr/bin/env bash
# Fallback download path, used when ENA (ftp.sra.ebi.ac.uk) is unreliable.
# For each run without verified ENA FASTQs:
#   1. ask NCBI SDL (locate.ncbi.nlm.nih.gov) for the public SRA object URL + md5
#   2. download the .sra object from the NCBI Open Data mirror (S3, HTTPS) with aria2c
#   3. verify md5 of the .sra object against SDL
#   4. fasterq-dump --split-3 -> pigz; verify spots == ENA read_count
#   5. record provenance (source, .sra md5, spot count, md5 of produced FASTQs)
# The ENA FASTQ URLs/md5s remain recorded in manifests/rnaseq_samples.tsv; FASTQ
# content from either route is the same set of reads (spot count checked).
# Idempotent: runs with $FQ/<run>/.ready are skipped.
# Usage: 02b_download_ncbi_fallback.sh [N_PARALLEL=3] [RUN ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"; FQ="$ROOT/data/rnaseq/fastq"; TMPD="$ROOT/data/rnaseq/tmp_sra"
mkdir -p "$FQ" "$TMPD"; NPAR="${1:-3}"; shift || true
export UA="generic-client/1.0" FQ TMPD

ncbi_one() {
  local run="$1" expect="$2" d="$FQ/$1" t="$TMPD/$1"
  [[ -f "$d/.ready" ]] && { echo "skip $run"; return 0; }
  mkdir -p "$d" "$t"
  local url="" md5="" i
  for i in 1 2 3 4 5 6; do   # SDL occasionally returns an error page: retry until it parses
    curl -sS -A "$UA" --retry 5 -o "$t/sdl.json" "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$run&location=s3.us-east-1" || true
    read -r url md5 < <(python3 -I -c 'import json,sys
try:
    f=json.load(open(sys.argv[1]))["result"][0]["files"][0]; print(f["locations"][0]["link"],f["md5"])
except Exception: print("", "")' "$t/sdl.json") || true
    [[ "$url" == https://* && ${#md5} -eq 32 ]] && break; sleep $((i*15))
  done
  [[ "$url" == https://* ]] || { echo "[$run] SDL lookup failed" >&2; return 1; }
  local ok=0
  for attempt in $(seq 1 6); do
    aria2c -q -c -x 8 -s 8 -k 20M --max-tries=5 --retry-wait=20 --timeout=120 --user-agent="$UA" \
      --auto-file-renaming=false --allow-overwrite=true -d "$t" -o "$run.sra" "$url" || true
    if [[ -f "$t/$run.sra" && ! -f "$t/$run.sra.aria2" ]] && [[ "$(md5sum "$t/$run.sra" | cut -d' ' -f1)" == "$md5" ]]; then ok=1; break; fi
    echo "[$run] .sra md5 mismatch/incomplete, attempt $attempt" >&2; rm -f "$t/$run.sra" "$t/$run.sra.aria2"; sleep $((attempt*20))
  done
  [[ $ok == 1 ]] || { echo "FAILED $run" >&2; return 1; }
  rm -f "$d/${run}"_*.fastq "$d/${run}"_*.fastq.gz
  local spots
  if [[ "$expect" -gt "${STREAM_MIN_SPOTS:-50000000}" ]]; then
    # large runs: stream interleaved spots straight into two pigz pipes (no uncompressed
    # intermediate on disk); mate names are checked pairwise and spots counted.
    fasterq-dump --split-spot --stdout -e 6 -t "$t" "$t/$run.sra" 2> "$t/fqd.log" | paste - - - - - - - - |
      awk -F'\t' -v o1="$d/${run}_1.fastq.gz" -v o2="$d/${run}_2.fastq.gz" -v cnt="$t/stream_spots" '
        BEGIN{c1="pigz -p 4 > \"" o1 "\""; c2="pigz -p 4 > \"" o2 "\""}
        {split($1,a," "); split($5,b," "); sub(/\/[12]$/,"",a[1]); sub(/\/[12]$/,"",b[1]); if(a[1]!=b[1]) bad++
         print $1"\n"$2"\n"$3"\n"$4 | c1; print $5"\n"$6"\n"$7"\n"$8 | c2; n++}
        END{close(c1); close(c2); print n, bad+0 > cnt; exit (bad>0)}'
    local bad; read -r spots bad < "$t/stream_spots"
    [[ "$bad" == 0 ]] || { echo "[$run] $bad unpaired mate names in stream" >&2; return 1; }
    echo "streamed spots: $spots (mate names checked pairwise)" >> "$t/fqd.log"
  else
    fasterq-dump --split-3 -e 6 -t "$t" -O "$d" "$t/$run.sra" > "$t/fqd.log" 2>&1
    spots=$(grep -oE 'spots read\s*: [0-9,]+' "$t/fqd.log" | grep -oE '[0-9,]+$' | tr -d ,)
  fi
  if [[ "$spots" != "$expect" ]]; then echo "[$run] spot count $spots != ENA read_count $expect" >&2; return 1; fi
  rm -f "$t/$run.sra"
  ls "$d/${run}"_*.fastq >/dev/null 2>&1 && pigz -p 6 "$d/${run}"_*.fastq
  ( cd "$d" && md5sum "${run}"_*.fastq.gz > "${run}.produced_fastq.md5" )
  printf "source\tNCBI SRA Open Data (S3) via SDL + fasterq-dump %s\nsra_url\t%s\nsra_md5\t%s\tverified\nspots\t%s\tequals ENA read_count\ndate\t%s\n" \
     "$(fasterq-dump --version 2>/dev/null | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)" "$url" "$md5" "$spots" "$(date -u +%FT%TZ)" > "$d/.provenance.tsv"
  cat "$t/fqd.log" >> "$d/.provenance.tsv"; rm -rf "$t"; touch "$d/.ready"; echo "ok $run ($spots spots)"
}
export -f ncbi_one

python3 -I - "$FR" "$@" <<'PY' | xargs -P "$NPAR" -L 1 bash -c 'ncbi_one "$0" "$1"'
import csv,sys
want=set(sys.argv[2:])
rows=[r for r in csv.DictReader(open(sys.argv[1]),delimiter='\t') if r['library_source']=='TRANSCRIPTOMIC' and (not want or r['run_accession'] in want)]
rows.sort(key=lambda r:int(r['base_count']))          # smallest first
for r in rows: print(r['run_accession'], r['read_count'])
PY
echo "NCBI fallback finished"
