#!/usr/bin/env bash
# Fetch comparator genomes (WBPS19, FTP) for annotation-independent searches of the
# oncosphere-antigen family. md5 checked against the WBPS19 CHECKSUMS file already
# stored by module 01; results logged to manifests/antigen_genome_fetch.tsv.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT="$ROOT/data/antigen_family/genomes"; mkdir -p "$OUT"
CK="$ROOT/data/genomes/checksums/ftp.ebi.ac.uk_pub_databases_wormbase_parasite_releases_WBPS19_CHECKSUMS"
LOG="$ROOT/manifests/antigen_genome_fetch.tsv"
BASE="ftp://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species"
# tag  species  bioproject   (same BioProjects as the proteomes, manifests/data_bioproject_choice.tsv)
LIST="tsag taenia_saginata PRJNA71493
tasi taenia_asiatica PRJNA299871
tmul taenia_multiceps PRJNA307624
htae hydatigera_taeniaeformis PRJEB534
emul echinococcus_multilocularis PRJEB122
egra echinococcus_granulosus PRJNA754835
hmic hymenolepis_microstoma PRJEB124
mcor mesocestoides_corti PRJEB510
ssol schistocephalus_solidus PRJEB527"
[[ -f "$LOG" ]] || printf "tag\tspecies\tbioproject\tlocal_path\turl\tmd5\tpublished_md5\tmd5_ok\tbytes\tretrieved_utc\n" > "$LOG"
while read -r tag sp bp; do
  f="$sp.$bp.WBPS19.genomic.fa.gz"; dst="$OUT/$tag.$f"; url="$BASE/$sp/$bp/$f"
  pub=$(awk -v p="species/$sp/$bp/$f" '$2==p{print $1}' "$CK")
  if [[ -s "$dst" ]] && [[ "$(md5sum "$dst" | cut -d' ' -f1)" == "$pub" ]]; then echo "ok $tag"; continue; fi
  for try in 1 2 3 4 5; do
    curl -s -S --retry 5 --retry-delay 10 -A "generic-bioinformatics-client" -o "$dst.part" "$url" && break || sleep 20
  done
  md5=$(md5sum "$dst.part" | cut -d' ' -f1)
  ok=$([[ "$md5" == "$pub" ]] && echo yes || echo NO)
  [[ $ok == yes ]] && mv "$dst.part" "$dst"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$tag" "$sp" "$bp" "data/antigen_family/genomes/$tag.$f" "$url" "$md5" "$pub" "$ok" "$(stat -c %s "$dst" 2>/dev/null || echo 0)" "$(date -u +%FT%TZ)" >> "$LOG"
  echo "$tag $ok"
done <<< "$LIST"
