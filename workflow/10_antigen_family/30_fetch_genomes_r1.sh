#!/usr/bin/env bash
# Round-1 (R2-22 / R1-23 / R1-12): fetch extra cestode genomes (+ proteins + GFF where annotated)
# for the annotation-independent OAF search (31_genome_search_r1.sh).
#
#  * NCBI GenBank assemblies: files from the NCBI genomes FTP (https), md5 verified against the
#    assembly's own md5checksums.txt; assembly metadata from `datasets summary genome accession`.
#  * WormBase ParaSite 19: files from the WBPS19 FTP (https), md5 verified against the WBPS19
#    CHECKSUMS file stored by module 01 (data/genomes/checksums/...WBPS19_CHECKSUMS).
#  * Every download goes into its own directory data/antigen_family/genomes_r1/<tag>/ and is
#    treated as untrusted data (only decompressed / parsed, never executed).
#  * Generic user agent; no contact details are sent.
#  * Re-runnable: files whose md5 already matches the source are not downloaded again; the
#    manifest manifests/antigen_genome_fetch_r1.tsv is rewritten on every run.
# Manifest columns meta_* come from NCBI Datasets (NA for WBPS); local_* are computed here (seqkit stats -a)
# on the decompressed genome that is searched (genome rows of hdim_wbps: none, proteins only).
# Usage (repo root, env adhesome):  workflow/10_antigen_family/30_fetch_genomes_r1.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
OUT="$ROOT/data/antigen_family/genomes_r1"; mkdir -p "$OUT"
MAN="$ROOT/manifests/antigen_genome_fetch_r1.tsv"
WBCK="$ROOT/data/genomes/checksums/ftp.ebi.ac.uk_pub_databases_wormbase_parasite_releases_WBPS19_CHECKSUMS"
WB="https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species"
NC="https://ftp.ncbi.nlm.nih.gov/genomes/all"
UA="generic-bioinformatics-client"
TODAY="$(date -u +%F)"
# tag | species | family (order) | accession or WBPS bioproject | source | annotated | role
LIST="dcan|Dipylidium caninum|Dipylidiidae (Cyclophyllidea)|GCA_017562135.1|ncbi|no|genome
mexp|Moniezia expansa|Anoplocephalidae (Cyclophyllidea)|GCA_019097775.1|ncbi|no|genome
tpis|Taenia pisiformis|Taeniidae (Cyclophyllidea)|GCA_023968675.1|ncbi|no|genome
thyd|Taenia hydatigena|Taeniidae (Cyclophyllidea)|GCA_036345935.2|ncbi|no|genome
tcra|Taenia crassiceps|Taeniidae (Cyclophyllidea)|GCA_023375655.1|ncbi|yes|genome+proteome
hdim|Hymenolepis diminuta|Hymenolepididae (Cyclophyllidea)|GCA_056153285.1|ncbi|yes|genome+proteome
hdim_wbps|Hymenolepis diminuta|Hymenolepididae (Cyclophyllidea)|PRJEB30942|wbps|yes|proteome
hnan|Hymenolepis nana (Rodentolepis nana)|Hymenolepididae (Cyclophyllidea)|PRJEB508|wbps|yes|genome+proteome"

printf "tag\tspecies\tfamily_order\taccession\tsource_db\trole\tassembly_name\tassembly_level\tsequencing_tech\trelease_date\tbioproject\tmeta_total_length\tmeta_scaffold_n50\tmeta_contig_n50\tmeta_n_scaffolds\tmeta_protein_coding_genes\tfile_kind\tfile\tsource_url\tbytes\tmd5\tsha256\tsource_md5\tchecksum_verified\tannotated\tdate_checked_utc\n" > "$MAN.tmp"

fetch() {  # url dst expected_md5 -> echo verified status
  local url="$1" dst="$2" exp="$3" md5
  if [[ -s "$dst" ]] && [[ "$(md5sum "$dst" | cut -d' ' -f1)" == "$exp" ]]; then echo yes; return; fi
  for try in 1 2 3 4 5; do
    curl -s -S -L --retry 5 --retry-delay 10 -A "$UA" -o "$dst.part" "$url" && break || sleep 20
  done
  md5=$(md5sum "$dst.part" | cut -d' ' -f1)
  if [[ "$md5" == "$exp" ]]; then mv "$dst.part" "$dst"; echo yes; else echo NO; fi
}

while IFS='|' read -r tag sp fam acc src ann role; do
  d="$OUT/$tag"; mkdir -p "$d"
  meta=( NA NA NA NA NA NA NA NA NA NA )
  if [[ $src == ncbi ]]; then
    datasets summary genome accession "$acc" --as-json-lines > "$d/datasets_summary.jsonl"
    mapfile -t meta < <(python3 -I - "$d/datasets_summary.jsonl" <<'EOF'
import json, sys
d = json.loads(open(sys.argv[1]).readline())
ai, st, an = d.get("assembly_info", {}), d.get("assembly_stats", {}), d.get("annotation_info", {})
v = [ai.get("assembly_name"), ai.get("assembly_level"), ai.get("sequencing_tech"), ai.get("release_date"),
     ai.get("bioproject_accession"), st.get("total_sequence_length"), st.get("scaffold_n50"), st.get("contig_n50"),
     st.get("number_of_scaffolds"), an.get("stats", {}).get("gene_counts", {}).get("protein_coding")]
print("\n".join("NA" if x in (None, "") else str(x) for x in v))
EOF
)
    name="${meta[0]// /_}"
    p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
    base="$NC/$p/${acc}_${name}"
    curl -s -S -L --retry 5 -A "$UA" -o "$d/md5checksums.txt" "$base/md5checksums.txt"
    kinds="genome"; [[ $ann == yes ]] && kinds="genome protein gff"
    for k in $kinds; do
      case $k in genome) suf=genomic.fna.gz;; protein) suf=protein.faa.gz;; gff) suf=genomic.gff.gz;; esac
      f="${acc}_${name}_$suf"
      exp=$(awk -v f="./$f" '$2==f{print $1}' "$d/md5checksums.txt")
      ok=$(fetch "$base/$f" "$d/$f" "$exp")
      printf "%s\t%s\t%s\t%s\tNCBI GenBank\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$tag" "$sp" "$fam" "$acc" "$role" "${meta[0]}" "${meta[1]}" "${meta[2]}" "${meta[3]}" "${meta[4]}" "${meta[5]}" "${meta[6]}" "${meta[7]}" "${meta[8]}" "${meta[9]}" \
        "$k" "data/antigen_family/genomes_r1/$tag/$f" "$base/$f" "$(stat -c %s "$d/$f" 2>/dev/null || echo NA)" \
        "$(md5sum "$d/$f" | cut -d' ' -f1)" "$(sha256sum "$d/$f" | cut -d' ' -f1)" "${exp:-NA}" "$ok" "$ann" "$TODAY" >> "$MAN.tmp"
      echo "$tag $k $ok"
    done
  else
    wsp=$(echo "$sp" | awk '{print tolower($1)"_"tolower($2)}')
    kinds="protein gff"; [[ $role == genome* ]] && kinds="genome protein gff"
    for k in $kinds; do
      case $k in genome) suf=genomic.fa.gz;; protein) suf=protein.fa.gz;; gff) suf=annotations.gff3.gz;; esac
      f="$wsp.$acc.WBPS19.$suf"
      exp=$(awk -v p="species/$wsp/$acc/$f" '$2==p{print $1}' "$WBCK")
      ok=$(fetch "$WB/$wsp/$acc/$f" "$d/$f" "$exp")
      printf "%s\t%s\t%s\t%s\tWormBase ParaSite 19\t%s\tNA\tNA\tNA\tNA\t%s\tNA\tNA\tNA\tNA\tNA\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$tag" "$sp" "$fam" "$acc" "$role" "$acc" \
        "$k" "data/antigen_family/genomes_r1/$tag/$f" "$WB/$wsp/$acc/$f" "$(stat -c %s "$d/$f" 2>/dev/null || echo NA)" \
        "$(md5sum "$d/$f" | cut -d' ' -f1)" "$(sha256sum "$d/$f" | cut -d' ' -f1)" "${exp:-NA}" "$ok" "$ann" "$TODAY" >> "$MAN.tmp"
      echo "$tag $k $ok"
    done
  fi
  # decompressed genome for miniprot / esl-translate (uniform name <tag>.fa) + local assembly stats
  gz=$(ls "$d"/*genomic.fna.gz "$d"/*genomic.fa.gz 2>/dev/null | head -1 || true)
  if [[ -n "$gz" && $role == genome* ]]; then
    [[ -s "$d/$tag.fa" && "$d/$tag.fa" -nt "$gz" ]] || zcat "$gz" | seqkit seq -j 1 -w 60 > "$d/$tag.fa"
    [[ -s "$d/$tag.fa.fai" && "$d/$tag.fa.fai" -nt "$d/$tag.fa" ]] || seqkit faidx -j 1 "$d/$tag.fa"
    seqkit stats -j 1 -a -T "$d/$tag.fa" > "$d/$tag.seqkit_stats.tsv"
  fi
done <<< "$LIST"
# add locally computed assembly statistics of the decompressed genome (seqkit stats -a) to every row
python3 -I - "$MAN.tmp" "$OUT" <<'EOF2'
import csv, sys
from pathlib import Path
man, out = sys.argv[1], Path(sys.argv[2])
rows = list(csv.DictReader(open(man), delimiter="\t"))
for r in rows:
    st = out / r["tag"] / f"{r['tag']}.seqkit_stats.tsv"
    if st.exists():
        d = list(csv.DictReader(open(st), delimiter="\t"))[0]
        r.update(local_n_sequences=d["num_seqs"], local_total_length=d["sum_len"], local_n50=d["N50"], local_gc_or_gap="NA")
    else:
        r.update(local_n_sequences="NA", local_total_length="NA", local_n50="NA", local_gc_or_gap="NA")
    r.pop("local_gc_or_gap")
with open(man, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
EOF2
mv "$MAN.tmp" "$MAN"
echo "manifest: $MAN"
