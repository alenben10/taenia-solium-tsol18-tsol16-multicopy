#!/usr/bin/env bash
# Download ENA FASTQs (HTTPS) for every TRANSCRIPTOMIC run in
# manifests/rnaseq_ena_filereport.tsv, verify md5 against ENA, resume partials.
# Idempotent: a file is skipped when <file>.md5ok exists and matches.
# Usage: 02_download_fastq.sh [N_PARALLEL=3] [RUN ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"; OUT="$ROOT/data/rnaseq/fastq"; mkdir -p "$OUT"
NPAR="${1:-3}"; shift || true
UA="generic-client/1.0"

dl_one() {  # url md5 dest
  local url="$1" md5="$2" dest="$3"
  if [[ -f "$(dirname "$dest")/.ready" ]]; then echo "skip (ready) $dest"; return 0; fi
  if [[ -f "$dest.md5ok" ]] && [[ "$(cat "$dest.md5ok")" == "$md5" ]] && [[ -f "$dest" ]]; then echo "skip $dest"; return 0; fi
  for attempt in $(seq 1 "${MAX_ENA_ATTEMPTS:-10}"); do
    if command -v aria2c >/dev/null; then
      aria2c -q -c -x 16 -s 16 -k 20M --max-tries=5 --retry-wait=30 --timeout=120 --user-agent="$UA" \
        --auto-file-renaming=false --allow-overwrite=true -d "$(dirname "$dest")" -o "$(basename "$dest")" "https://$url" || true
    else
      curl -sS -A "$UA" -fL -C - --retry 5 --retry-delay 30 -o "$dest" "https://$url" || true
    fi
    if [[ -f "$dest" ]] && [[ ! -f "$dest.aria2" ]]; then
      local got; got=$(md5sum "$dest" | cut -d' ' -f1)
      if [[ "$got" == "$md5" ]]; then echo "$md5" > "$dest.md5ok"; echo "ok $dest"; return 0; fi
      echo "md5 mismatch $dest ($got != $md5), attempt $attempt; re-downloading" >&2; rm -f "$dest" "$dest.aria2"
    fi
    sleep $((attempt*20))
  done
  echo "FAILED $url" >&2; return 1
}
export -f dl_one; export UA

python3 -I - "$FR" "$@" <<'PY' > "$OUT/.download_jobs.tsv"
import csv,sys
fr=sys.argv[1]; want=set(sys.argv[2:])
for r in csv.DictReader(open(fr),delimiter='\t'):
    if r['library_source']!='TRANSCRIPTOMIC': continue
    if want and r['run_accession'] not in want: continue
    for u,m in zip(r['fastq_ftp'].split(';'),r['fastq_md5'].split(';')):
        print(u,m,r['run_accession'],u.rsplit('/',1)[1],sep='\t')
PY
echo "$(wc -l < "$OUT/.download_jobs.tsv") files to fetch/verify"
# smallest first so early failures show quickly
fail=0
while IFS=$'\t' read -r url md5 run fn; do mkdir -p "$OUT/$run"; echo -e "$url\t$md5\t$OUT/$run/$fn"; done < "$OUT/.download_jobs.tsv" \
 | xargs -P "$NPAR" -L 1 bash -c 'dl_one "$0" "$1" "$2"' || fail=1
# a run is ready when every mate is md5-verified
for d in "$OUT"/*/; do r=$(basename "$d"); n=$(awk -v r="$r" '$3==r' "$OUT/.download_jobs.tsv" | wc -l)
  [[ $n -gt 0 ]] && [[ $(ls "$d"/*.md5ok 2>/dev/null | wc -l) -eq $n ]] && { echo "ENA FASTQ, md5 verified against ENA filereport" > "$d/.provenance.tsv"; touch "$d/.ready"; }; done
[[ $fail -eq 0 ]] && echo "ALL DOWNLOADS VERIFIED" || { echo "SOME DOWNLOADS FAILED (use 02b_download_ncbi_fallback.sh for the rest)" >&2; exit 1; }
