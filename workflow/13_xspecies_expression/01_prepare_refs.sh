#!/usr/bin/env bash
# Module 13, step 1: references per comparator species (mirrors workflow/06_expression/01_prepare_refs.sh).
#  1. WBPS19 mRNA_transcripts.fa.gz fetched from the WBPS19 FTP; genome (data/antigen_family/genomes/)
#     and GFF3 (data/annotation/raw/wbps/) re-used read-only. md5 of all three checked against the
#     WBPS19 CHECKSUMS file.
#  2. tx2gene from the GFF3 (+ FASTA header fallback), and a check that the gene ids of
#     data/proteomes/<tag>.gene_map.tsv are the tx2gene gene ids.
#  3. salmon decoy-aware index: transcripts + whole genome as decoys, -k 31.
#  4. HISAT2 genome index (no annotation) for the species with OAF loci in family_loci.tsv (tmul, egra, emul).
# Idempotent. CPU steps through slots.py (2 threads). Usage: 01_prepare_refs.sh [TAG ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/xspecies_expression"; UA="Mozilla/5.0"; T=2
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
CK="$ROOT/data/annotation/checksums/ftp.ebi.ac.uk_pub_databases_wormbase_parasite_releases_WBPS19_CHECKSUMS"
[[ -s "$CK" ]] || CK="$D/meta/WBPS19_CHECKSUMS"
WB=https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species
declare -A SP=( [tmul]=taenia_multiceps.PRJNA307624 [egra]=echinococcus_granulosus.PRJNA754835
                [emul]=echinococcus_multilocularis.PRJEB122 [hmic]=hymenolepis_microstoma.PRJEB124 )
TAGS=("$@"); [[ ${#TAGS[@]} -gt 0 ]] || TAGS=(hmic tmul egra emul)

fetch() { local url="$1" dest="$2"; [[ -s "$dest" ]] && return 0
  for i in $(seq 1 10); do
    if curl -sS -A "$UA" -fL --retry 3 -o "$dest.part" "$url" && gzip -t "$dest.part" 2>/dev/null; then mv "$dest.part" "$dest"; return 0; fi
    sleep $((i*20)); done; echo "FAILED $url" >&2; return 1; }
ckmd5() { # file relpath-in-CHECKSUMS
  local exp obs; exp=$(awk -v p="$2" '$2==p{print $1}' "$CK"); obs=$(md5sum "$1" | cut -d' ' -f1)
  printf "%s\t%s\t%s\t%s\n" "$(basename "$1")" "$exp" "$obs" "$([[ "$exp" == "$obs" ]] && echo ok || echo MISMATCH)"
  [[ "$exp" == "$obs" ]]; }

for tag in "${TAGS[@]}"; do
  sp=${SP[$tag]}; genus_sp=${sp%%.*}; bp=${sp#*.}; PFX="$sp.WBPS19"
  R="$D/ref/$tag"; mkdir -p "$R" "$D/index"
  TX="$R/$PFX.mRNA_transcripts.fa.gz"
  GEN=$(ls "$ROOT"/data/antigen_family/genomes/$tag.$PFX.genomic.fa.gz)
  GFF="$ROOT/data/annotation/raw/wbps/$sp/$PFX.annotations.gff3.gz"
  fetch "$WB/$genus_sp/$bp/$PFX.mRNA_transcripts.fa.gz" "$TX"
  { printf "file\tmd5_expected_WBPS19_CHECKSUMS\tmd5_observed\tstatus\n"
    ckmd5 "$TX"  "species/$genus_sp/$bp/$PFX.mRNA_transcripts.fa.gz"
    ckmd5 "$GEN" "species/$genus_sp/$bp/$PFX.genomic.fa.gz"
    ckmd5 "$GFF" "species/$genus_sp/$bp/$PFX.annotations.gff3.gz"; } > "$R/md5_check.tsv" || { cat "$R/md5_check.tsv"; echo "[$tag] md5 mismatch" >&2; exit 1; }
  if [[ ! -s "$R/tx2gene.tsv" ]]; then
    python3 -I "$ROOT/workflow/13_xspecies_expression/tx2gene.py" "$GFF" "$TX" "$ROOT/data/proteomes/$tag.gene_map.tsv" \
      "$R/tx2gene.tsv" "$R/tx2gene_check.tsv" 2> "$R/tx2gene.log"; cat "$R/tx2gene.log"
  fi
  if [[ ! -f "$D/index/salmon_$tag/versionInfo.json" ]]; then
    zcat "$GEN" | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > "$R/decoys.txt"
    cat "$TX" "$GEN" > "$R/gentrome.fa.gz"
    $SLOTS $T --tag "salmon_index_$tag" -- salmon index -t "$R/gentrome.fa.gz" -d "$R/decoys.txt" \
      -i "$D/index/salmon_$tag.tmp" -k 31 -p $T > "$D/index/salmon_$tag.log" 2>&1
    rm -rf "$D/index/salmon_$tag"; mv "$D/index/salmon_$tag.tmp" "$D/index/salmon_$tag"; rm -f "$R/gentrome.fa.gz"
  fi
  if [[ "$tag" != hmic && ! -f "$D/index/hisat2_$tag/.done" ]]; then
    mkdir -p "$D/index/hisat2_$tag"; zcat "$GEN" | cut -d' ' -f1 > "$R/genome.fa"
    $SLOTS $T --tag "hisat2_build_$tag" -- hisat2-build -p $T --seed 11 "$R/genome.fa" "$D/index/hisat2_$tag/genome" \
      > "$D/index/hisat2_$tag.log" 2>&1
    rm -f "$R/genome.fa"; touch "$D/index/hisat2_$tag/.done"
  fi
  echo "[$tag] references ready"
done
