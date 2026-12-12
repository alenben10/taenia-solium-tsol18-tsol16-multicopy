#!/usr/bin/env bash
# Provenance check for FASTQs produced by the NCBI fallback (02b): stream the first
# N reads of each ENA FASTQ (both mates) and compare the read sequences with the local
# files. Writes data/rnaseq/meta/ena_spotcheck.tsv. Cheap (a few MB per run).
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"; FQ="$ROOT/data/rnaseq/fastq"; N="${N:-100000}"
OUT="$ROOT/data/rnaseq/meta/ena_spotcheck.tsv"; TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
echo -e "run\tmate\tn_reads_compared\tidentical_sequences\tlocal_source" > "$OUT"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["library_source"]=="TRANSCRIPTOMIC"{print $h["run_accession"]"\t"$h["fastq_ftp"]}' "$FR" |
while IFS=$'\t' read -r run urls; do
  src=$(head -1 "$FQ/$run/.provenance.tsv" 2>/dev/null | cut -f2- | cut -c1-40)
  m=0; for u in ${urls//;/ }; do m=$((m+1))
    timeout 120 curl -sS -A generic-client/1.0 --retry 3 "https://$u" 2>/dev/null | zcat 2>/dev/null | head -n $((4*N)) | awk 'NR%4==2' > "$TMP/e"
    zcat "$FQ/$run/${run}_${m}.fastq.gz" 2>/dev/null | head -n $((4*N)) | awk 'NR%4==2' > "$TMP/l"
    n=$(wc -l < "$TMP/e"); if [[ $n -eq 0 ]]; then same="not_compared_ENA_unreachable"; elif cmp -s <(head -n "$n" "$TMP/l") "$TMP/e"; then same=yes; else same=NO_MISMATCH; fi
    echo -e "$run\t$m\t$n\t$same\t$src" >> "$OUT"
  done
done
column -t "$OUT" | head -80
