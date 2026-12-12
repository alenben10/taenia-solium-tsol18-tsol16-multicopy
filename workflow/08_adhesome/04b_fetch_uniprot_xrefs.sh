#!/usr/bin/env bash
# R3-23 (a): signature-level UniProt cross-references (InterPro, Pfam, SMART, PROSITE, CDD, PANTHER, Gene3D) of the
# human and pig reference proteomes, used as the truth set for the InterProScan-prefilter recall
# (55_ips_ascertainment.py). Public UniProt REST, generic user agent, nothing about the project is sent.
# Skips files already on disk; always (re)writes the manifest (URL, release, date, bytes, sha256).
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
D=$R/data/interpro/ascertainment/uniprot; mkdir -p "$D"
F="accession,xref_interpro,xref_pfam,xref_smart,xref_prosite,xref_cdd,xref_panther,xref_gene3d"
M=$D/manifest.tsv
printf "file\turl\tuniprot_release\trelease_date\tdownload_date_utc\tbytes\tsha256\n" > "$M"
for p in UP000005640:hsap UP000008227:sscr; do
  up=${p%%:*}; tag=${p##*:}
  URL="https://rest.uniprot.org/uniprotkb/stream?query=proteome:$up&fields=$F&format=tsv"
  O=$D/$tag.$up.xrefs.tsv
  [[ -s $O ]] || curl -s --max-time 900 -D "$D/$tag.$up.xrefs.headers" -A "Mozilla/5.0" -o "$O" "$URL"
  rel=$(grep -i '^x-uniprot-release:' "$D/$tag.$up.xrefs.headers" | awk '{print $2}' | tr -d '\r')
  rd=$(grep -i '^x-uniprot-release-date:' "$D/$tag.$up.xrefs.headers" | cut -d' ' -f2- | tr -d '\r')
  dd=$(grep -i '^date:' "$D/$tag.$up.xrefs.headers" | cut -d' ' -f2- | tr -d '\r')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "data/interpro/ascertainment/uniprot/$(basename "$O")" "$URL" "$rel" "$rd" "$dd" \
    "$(stat -c %s "$O")" "$(sha256sum "$O" | cut -d' ' -f1)" >> "$M"
done
cat "$M"
