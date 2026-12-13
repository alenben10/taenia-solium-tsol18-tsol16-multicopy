#!/usr/bin/env bash
# Module 13, step 2: download one comparator run from the NCBI SRA public bucket and write the
# first CAP read pairs (default 30,000,000; runs with fewer pairs are used in full) as gzipped
# paired FASTQ. Mirrors workflow/06_expression/02b_download_ncbi_fallback.sh:
#   1. NCBI SDL (locate.ncbi.nlm.nih.gov, location s3.us-east-1) -> public .sra URL + md5
#   2. aria2c download of the .sra object; md5 must equal SDL md5
#   3. spot count of the .sra object (vdb-dump --info) must equal ENA read_count
#   4. fastq-dump --split-spot -Z -X CAP streams spots; mates are checked pairwise by name and (pigz -1)
#      written straight into two pigz pipes (no uncompressed intermediate on disk)
#   5. the .sra object is deleted; provenance -> data/xspecies_expression/fastq/<run>/.provenance.tsv
# Idempotent: runs with fastq/<run>/.ready are skipped.
# Threads: fastq-dump (1) + awk + 2 x pigz -p 1 -> start through slots.py with N=2.
# Usage: 02_download_cap.sh RUN [RUN ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/xspecies_expression"; FQ="$D/fastq"; TMPD="$D/tmp_sra"; mkdir -p "$FQ" "$TMPD"
FR="$ROOT/manifests/xspecies_ena_filereport.tsv"
CAP="${CAP:-30000000}"; UA="Mozilla/5.0"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"

one() {
  local run="$1" d="$FQ/$1" t="$TMPD/$1"
  [[ -f "$d/.ready" ]] && { echo "skip $run"; return 0; }
  mkdir -p "$d" "$t"
  local expect; expect=$(awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["run_accession"]==r{print $h["read_count"]}' "$FR")
  [[ "$expect" =~ ^[0-9]+$ ]] || { echo "[$run] no ENA read_count in $FR" >&2; return 1; }
  local url="" md5="" size="" i
  for i in 1 2 3 4 5 6; do
    curl -sS -A "$UA" --retry 5 -o "$t/sdl.json" "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$run&location=s3.us-east-1" || true
    read -r url md5 size < <(python3 -I -c 'import json,sys
try:
    f=json.load(open(sys.argv[1]))["result"][0]["files"][0]; print(f["locations"][0]["link"],f["md5"],f["size"])
except Exception: print("", "", "")' "$t/sdl.json") || true
    [[ "$url" == https://* && ${#md5} -eq 32 ]] && break; sleep $((i*15))
  done
  [[ "$url" == https://* ]] || { echo "[$run] SDL lookup failed" >&2; return 1; }
  local ok=0 obs=""
  for attempt in 1 2 3 4 5 6; do
    aria2c -q -c -x 8 -s 8 -k 20M --max-tries=5 --retry-wait=20 --timeout=120 --user-agent="$UA" \
      --auto-file-renaming=false --allow-overwrite=true -d "$t" -o "$run.sra" "$url" || true
    if [[ -f "$t/$run.sra" && ! -f "$t/$run.sra.aria2" ]]; then
      obs=$(md5sum "$t/$run.sra" | cut -d' ' -f1); [[ "$obs" == "$md5" ]] && { ok=1; break; }; fi
    echo "[$run] .sra md5 mismatch/incomplete, attempt $attempt" >&2; rm -f "$t/$run.sra" "$t/$run.sra.aria2"; sleep $((attempt*20))
  done
  [[ $ok == 1 ]] || { echo "FAILED $run" >&2; return 1; }
  local spots; spots=$(vdb-dump --info "$t/$run.sra" | awk -F: '$1~/^ *SEQ/{gsub(/[ ,]/,"",$2); print $2}')
  [[ "$spots" == "$expect" ]] || { echo "[$run] .sra spot count $spots != ENA read_count $expect" >&2; return 1; }
  local want=$(( spots < CAP ? spots : CAP ))
  rm -f "$d/${run}"_*.fastq.gz
  $SLOTS 2 --tag "dump_$run" -- bash -c '
    set -o pipefail
    fastq-dump --split-spot -Z -X "$1" "$2" 2> "$3/fqd.log" | paste - - - - - - - - |
      awk -F"\t" -v o1="$4/$5_1.fastq.gz" -v o2="$4/$5_2.fastq.gz" -v cnt="$3/stream_spots" '"'"'
        BEGIN{c1="pigz -1 -p 1 > \"" o1 "\""; c2="pigz -1 -p 1 > \"" o2 "\""}
        {split($1,a," "); split($5,b," "); sub(/\/[12]$/,"",a[1]); sub(/\/[12]$/,"",b[1]); if(a[1]!=b[1]) bad++
         if(n<20000){ql=ql $4 $8}
         print $1"\n"$2"\n"$3"\n"$4 | c1; print $5"\n"$6"\n"$7"\n"$8 | c2; n++}
        END{close(c1); close(c2); for(i=1;i<=length(ql);i++) q[substr(ql,i,1)]=1; nq=0; for(k in q) nq++;
            print n, bad+0, nq > cnt; exit (bad>0)}'"'"'
  ' _ "$want" "$t/$run.sra" "$t" "$d" "$run"
  local got bad nq; read -r got bad nq < "$t/stream_spots"
  [[ "$bad" == 0 ]] || { echo "[$run] $bad unpaired mate names in stream" >&2; return 1; }
  [[ "$got" == "$want" ]] || { echo "[$run] streamed $got pairs, expected $want" >&2; return 1; }
  ( cd "$d" && md5sum "${run}"_*.fastq.gz > "${run}.produced_fastq.md5" )
  printf "run\t%s\nsource\tNCBI SRA Open Data (S3) via SDL + fastq-dump %s --split-spot -Z -X %s\nsra_url\t%s\nsra_md5_expected\t%s\nsra_md5_observed\t%s\nsra_bytes\t%s\nspots_expected_ena\t%s\nspots_observed_sra\t%s\npairs_available\t%s\npairs_used\t%s\ncap\t%s\ndistinct_quality_chars_first20k\t%s\ndate\t%s\n" \
     "$run" "$(fastq-dump --version 2>/dev/null | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)" "$want" "$url" "$md5" "$obs" "$size" "$expect" "$spots" "$spots" "$got" "$CAP" "$nq" "$(date -u +%FT%TZ)" > "$d/.provenance.tsv"
  rm -rf "$t"; touch "$d/.ready"; echo "ok $run ($got of $spots pairs)"
}

for r in "$@"; do one "$r" || echo "[$r] download step failed" >&2; done
