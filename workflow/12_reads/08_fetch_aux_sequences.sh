#!/usr/bin/env bash
# 08_fetch_aux_sequences.sh - fetch the auxiliary sequences that were first downloaded by hand, by accession, with
# plain curl from NCBI E-utilities (efetch; no EDirect, no e-mail / tool / API-key parameters), and check them
# against the md5 recorded in manifests/reads_aux_sequences.tsv (= the files the analyses used).
#
# Usage:
#   bash workflow/12_reads/08_fetch_aux_sequences.sh <outdir>             fetch every file into <outdir> and compare
#   bash workflow/12_reads/08_fetch_aux_sequences.sh <outdir> --install   as above, then copy each file whose md5
#                                                                       matches into its repository location if
#                                                                       that file is MISSING (never overwrites)
#   bash workflow/12_reads/08_fetch_aux_sequences.sh --manifest           (re)write manifests/reads_aux_sequences.tsv
#                                                                       from the files in use (no network)
# Files (repository path <- NCBI nuccore accessions, efetch rettype):
#   data/reads/host/phix/NC_001422.1.fa                   <- NC_001422.1 (PhiX174; 05_classify_host.py), fasta
#   data/reads/variants/mito/published/tsol_mitogenomes.fa <- 13 T. solium mitogenomes (25_mito_analysis.py), fasta
#   data/reads/variants/mito/published/tsol_mitogenomes.gb <- same 13 records, GenBank flat file (metadata)
#   data/reads/variants/mito/published/nakao2002_cox1_cytb.fa <- Nakao et al. 2002 cox1 AB066485-93 + cytb
#                                                              AB066570-79 (25_mito_analysis.py), fasta
#   data/reads/variants/mito/published/nakao2002_cox1_cytb.gb <- same 19 records, GenBank flat file (metadata)
# The 13 mitogenomes are the 13 hits of the original esearch (esearch_mitogenomes.xml in the same directory, UID
# order); they are fetched here by accession.version, in that order, so that the record versions are fixed.
# The esearch/esummary XML and the PubMed text in variants/mito/published/ are search records, not inputs; they
# are not re-fetched (a new search would return the then-current hit list).
# Output in <outdir>: the fetched files and aux_fetch_check.tsv (file, md5 expected, md5 fetched, status).
# Exit status 0 even if a record changed upstream (status CHANGED_UPSTREAM; the file in use is kept).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
MAN="$REPO/manifests/reads_aux_sequences.tsv"
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi

MITO="QB322156.1,LC847180.1,LC847179.1,LC847178.1,LC847177.1,LC847176.1,LC847175.1,BK061219.1,NC_004022.1,OM967033.1,KT591612.2,MW718881.1,AB086256.1"
NAKAO="AB066485.1,AB066486.1,AB066487.1,AB066488.1,AB066489.1,AB066490.1,AB066491.1,AB066492.1,AB066493.1,AB066570.1,AB066571.1,AB066572.1,AB066573.1,AB066574.1,AB066575.1,AB066576.1,AB066577.1,AB066578.1,AB066579.1"
# repository path | accessions | rettype | used by
FILES=(
  "data/reads/host/phix/NC_001422.1.fa|NC_001422.1|fasta|05_classify_host.py (PhiX174 k-mer check of unclassified reads)"
  "data/reads/variants/mito/published/tsol_mitogenomes.fa|$MITO|fasta|25_mito_analysis.py (published mitogenomes projected onto NC_004022.1)"
  "data/reads/variants/mito/published/tsol_mitogenomes.gb|$MITO|gb|GenBank flat file of the same records (metadata; not read by any script)"
  "data/reads/variants/mito/published/nakao2002_cox1_cytb.fa|$NAKAO|fasta|25_mito_analysis.py (Nakao 2002 cox1/cytb genotypes)"
  "data/reads/variants/mito/published/nakao2002_cox1_cytb.gb|$NAKAO|gb|GenBank flat file of the same records (metadata; not read by any script)"
)
url() { echo "$EU?db=nuccore&id=$1&rettype=$2&retmode=text"; }

if [[ "${1:-}" == --manifest ]]; then
  {
    printf "path\taccessions\tn_records\turl\tbytes\tmd5\tused_by\tfetched_by\n"
    for e in "${FILES[@]}"; do
      IFS='|' read -r p acc rt use <<< "$e"
      n=$(awk -F, '{print NF}' <<< "$acc")
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$p" "$acc" "$n" "$(url "$acc" "$rt")" "$(stat -c %s "$REPO/$p")" \
        "$(md5sum "$REPO/$p" | cut -d' ' -f1)" "$use" "workflow/12_reads/08_fetch_aux_sequences.sh (curl, NCBI efetch)"
    done
  } > "$MAN"
  echo "wrote $MAN"; exit 0
fi

OUT=${1:?usage: 08_fetch_aux_sequences.sh <outdir> [--install] | --manifest}
INSTALL=0; [[ "${2:-}" == --install ]] && INSTALL=1
mkdir -p "$OUT"
printf "path\tmd5_expected\tmd5_fetched\tstatus\n" > "$OUT/aux_fetch_check.tsv"
for e in "${FILES[@]}"; do
  IFS='|' read -r p acc rt use <<< "$e"
  f="$OUT/$(basename "$p")"
  curl -sS --fail --retry 3 --retry-delay 5 -o "$f" "$(url "$acc" "$rt")"
  sleep 1   # stay below 3 requests/s (no API key)
  exp=$(awk -F'\t' -v p="$p" '$1==p{print $6}' "$MAN")
  got=$(md5sum "$f" | cut -d' ' -f1)
  if [[ "$exp" == "$got" ]]; then
    st=OK
    if [[ $INSTALL == 1 && ! -e "$REPO/$p" ]]; then mkdir -p "$(dirname "$REPO/$p")"; cp "$f" "$REPO/$p"; st=OK_INSTALLED; fi
  else
    st=CHANGED_UPSTREAM   # the record or NCBI's formatting changed; the file in use is kept
  fi
  printf "%s\t%s\t%s\t%s\n" "$p" "$exp" "$got" "$st" | tee -a "$OUT/aux_fetch_check.tsv"
done
