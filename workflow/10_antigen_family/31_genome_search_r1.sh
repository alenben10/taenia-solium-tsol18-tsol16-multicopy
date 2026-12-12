#!/usr/bin/env bash
# Round-1 annotation-independent OAF search of extra genomes (R2-22 / R1-23 / R1-12).
# Parameterised copy of 05_genome_search.sh (05 itself is unchanged):
#  (a) miniprot spliced alignment of data/antigen_family/search/family_queries.fa (524 family +
#      oncA-like proteins; queries from the searched species itself are removed, as in 05),
#      -G 10k --outs=0.3 -p 0.3 -N 100 --outc=0.3, GFF3 + translations. The genome is indexed on
#      the fly (no .mpi file kept).
#  (b) six-frame ORFs >= 20 aa between stops (esl-translate -W -l 20; ORFs > 30,000 aa dropped) +
#      hmmsearch with OAF_all.hmm (7 per-type HMMs incl. the oncA model OAFhtA + the OAF_FN3 unit
#      model) + Pfam fn3 (generic FnIII), FIXED -Z 12000 --domZ 12000 so that E-values are comparable
#      across genomes and with the proteome searches (bit scores are the primary quantity);
#      deliberately permissive reporting: sequence and domain >= 5 bits.
#  (c) optional proteome: the same HMM set on the annotated protein FASTA (same -Z), plus nothing else.
# Raw tables / FASTA are written by 37_extra_species_raw.py from these files.
# Usage: 31_genome_search_r1.sh THREADS OUTDIR TAG=GENOME_FASTA[=PROTEIN_FASTA] ...
#   GENOME_FASTA "-" = proteome only (e.g. hdim_wbps=-=<protein.fa.gz>)
#   e.g. 31_genome_search_r1.sh 1 data/antigen_family/genome_search_r1 dcan=data/antigen_family/genomes_r1/dcan/dcan.fa
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
T="$1"; O="$2"; shift 2; mkdir -p "$O"
HC=$(( T > 1 ? T - 1 : 0 ))   # hmmsearch --cpu N uses N worker threads + 1 master; 0 = single thread
Z=12000
Q="$ROOT/data/antigen_family/search/family_queries.fa"
H="$O/OAF_r1_models.hmm"
cat "$ROOT/data/antigen_family/search/OAF_all.hmm" "$ROOT/data/antigen_family/profiles/pfam_fn3.hmm" > "$H.tmp"
cmp -s "$H.tmp" "$H" 2>/dev/null && rm "$H.tmp" || mv "$H.tmp" "$H"
for spec in "$@"; do
  IFS='=' read -r t g p <<< "$spec"
  start=$(date +%s)
  if [[ "$g" != "-" ]]; then
  [[ -s "$g" ]] || { echo "missing genome $g" >&2; exit 1; }
  awk -v ex="^>$t~" '/^>/{keep = ($0 !~ ex)} keep' "$Q" > "$O/$t.queries.fa"
  if [[ ! -s "$O/$t.miniprot.gff" ]]; then
    nice -n 10 miniprot -t "$T" -G 10k --gff --trans --outs=0.3 -p 0.3 -N 100 --outc=0.3 -P "$t" "$g" "$O/$t.queries.fa" \
      > "$O/$t.miniprot.gff.tmp" 2> "$O/$t.miniprot.log" && mv "$O/$t.miniprot.gff.tmp" "$O/$t.miniprot.gff"
  fi
  if [[ ! -s "$O/$t.orf.hits.faa" ]]; then
    nice -n 10 esl-translate -W -l 20 "$g" | nice -n 10 seqkit seq -j 1 -M 30000 > "$O/$t.orf.faa"
    norf=$(grep -c ">" "$O/$t.orf.faa")
    nice -n 10 hmmsearch --cpu "$HC" -Z $Z --domZ $Z -T 5 --domT 5 --noali -o /dev/null --domtblout "$O/$t.orf.domtbl" "$H" "$O/$t.orf.faa"
    grep -v "^#" "$O/$t.orf.domtbl" | awk '{print $1}' | sort -u > "$O/$t.orf.hit_ids"
    esl-sfetch --index "$O/$t.orf.faa" > /dev/null
    esl-sfetch -f "$O/$t.orf.faa" "$O/$t.orf.hit_ids" > "$O/$t.orf.hits.faa"
    echo -e "tag\tn_orfs_ge20aa" > "$O/$t.orf.count.tsv"; echo -e "$t\t$norf" >> "$O/$t.orf.count.tsv"
    rm -f "$O/$t.orf.faa" "$O/$t.orf.faa.ssi"
  fi
  fi
  if [[ -n "${p:-}" && ! -s "$O/$t.proteome.domtbl" ]]; then
    zcat -f "$p" > "$O/$t.proteins.fa"
    nice -n 10 hmmsearch --cpu "$HC" -Z $Z --domZ $Z -T 5 --domT 5 --noali -o /dev/null --domtblout "$O/$t.proteome.domtbl" "$H" "$O/$t.proteins.fa"
    grep -c ">" "$O/$t.proteins.fa" > "$O/$t.proteins.count"
  fi
  echo -e "$t\t$(( $(date +%s) - start ))\t$(date -u +%FT%TZ)" >> "$O/runtime_seconds.tsv"
  echo "done $t $(date)"
done
