#!/usr/bin/env bash
# Annotation-independent search of genomes for OAF family loci.
#  (a) miniprot spliced protein-to-genome alignment of all family proteins
#      (data/antigen_family/search/family_queries.fa, written by 04b_family_members.py),
#      max intron 10 kb (family genes are 1-5 kb; avoids chaining neighbouring tandem copies),
#      permissive output so that every paralogous copy is reported
#      (--outs 0.3 -p 0.3 -N 100 --outc 0.3), GFF3 + translated proteins.
#  (b) six-frame ORF search: esl-translate (ORFs >= 20 aa between stops, no start needed,
#      so that single exons are searchable) + hmmsearch with the subfamily HMMs and the
#      OAF_FN3 domain HMM (reporting E <= 10; thresholds applied downstream).
# Genomes: 4 T. solium assemblies + 9 WBPS19 comparators (tags in manifests/antigen_genome_fetch.tsv)
# Usage: 05_genome_search.sh [THREADS] [TAG ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
T="${1:-4}"; shift || true
TAGS=("$@"); [[ ${#TAGS[@]} -gt 0 ]] || TAGS=(tsol_wbps tsol_mex tsol_hua tsol_pun tsag tasi tmul htae emul egra hmic mcor ssol)
S="$ROOT/data/antigen_family/search"; O="$ROOT/data/antigen_family/genome_search"; mkdir -p "$O"
Q="$S/family_queries.fa"; H="$S/OAF_all.hmm"
for t in "${TAGS[@]}"; do
  g="$ROOT/data/antigen_family/genomes_tsol/$t.fa"; [[ -f "$g" ]] || g="$ROOT/data/antigen_family/genomes/$t.fa"
  [[ -f "$O/$t.mpi" ]] || miniprot -t "$T" -d "$O/$t.mpi" "$g" 2> "$O/$t.mpi.log"
  # annotation independence: queries derived from the same species' own gene models are excluded
  # (T. solium assemblies: no tsol_wbps~ / tsol_gb~ queries); UniProt cDNA-derived seeds are kept.
  case "$t" in tsol_*) ex='^>(tsol_wbps|tsol_gb)~' ;; *) ex="^>$t~" ;; esac
  awk -v ex="$ex" '/^>/{keep = ($0 !~ ex)} keep' "$Q" > "$O/$t.queries.fa"
  if [[ ! -s "$O/$t.miniprot.gff" || "$Q" -nt "$O/$t.miniprot.gff" ]]; then
    miniprot -t "$T" -G 10k --gff --trans --outs=0.3 -p 0.3 -N 100 --outc=0.3 -P "$t" "$O/$t.mpi" "$O/$t.queries.fa" > "$O/$t.miniprot.gff" 2> "$O/$t.miniprot.log"
  fi
  if [[ ! -s "$O/$t.orf.domtbl" || "$H" -nt "$O/$t.orf.domtbl" ]]; then
    # ORFs >= 20 aa; drop ORFs > 30,000 aa (translated N-runs; hmmsearch limit is 100k)
    esl-translate -W -l 20 "$g" | seqkit seq -M 30000 > "$O/$t.orf.faa"
    hmmsearch --cpu "$T" -E 10 --domE 10 --noali -o /dev/null --domtblout "$O/$t.orf.domtbl" "$H" "$O/$t.orf.faa"
    # keep only ORFs with a hit (the full ORF file is large)
    grep -v "^#" "$O/$t.orf.domtbl" | awk '{print $1}' | sort -u > "$O/$t.orf.hit_ids"
    esl-sfetch --index "$O/$t.orf.faa" > /dev/null; esl-sfetch -f "$O/$t.orf.faa" "$O/$t.orf.hit_ids" > "$O/$t.orf.hits.faa"
    grep ">" "$O/$t.orf.hits.faa" | sed 's/^>//' > "$O/$t.orf.hits.headers"
    rm -f "$O/$t.orf.faa" "$O/$t.orf.faa.ssi"
  fi
  echo "done $t $(date)"
done
