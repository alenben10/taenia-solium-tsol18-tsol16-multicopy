#!/usr/bin/env bash
# Reduced-sensitivity translated search (CPU, k-mer prefilter) of a genome against the FULL library:
# a LOWER BOUND design for the negative control (design (c) of negctrl_design.md), always to be run
# together with the same pipeline on the forward copy of the contigs (calibration of its sensitivity).
#
#   negctrl_kmer_search.sh <genome.fna> <cpu_target_db> <outdir> [threads=2] [sens=7.5] [max_seqs=300]
#
# createdb + extractorfs (production ORF parameters) -> mmseqs prefilter (k-mer, -s sens, --max-seqs,
# --mask 0, comp-bias-corr 1; NOT the production exhaustive ungapped prefilter) -> align with exactly the
# production ALN_ARGS (-e 1e-3) -> offsetalignment -> convertalis with the production 25 columns
# -> <outdir>/hits.tsv.gz. The target DB is a plain createdb DB of the same FASTA (same residues and
# order of magnitude as the GPU-padded DB; E-values identical, checked on the forward calibration).
set -euo pipefail
export CUDA_VISIBLE_DEVICES="" MMSEQS_FORCE_MERGE=1
G="$1"; TDB="$2"; O="$3"; T="${4:-2}"; S="${5:-7.5}"; K="${6:-300}"
M="${MMSEQS_BIN:-${ADHESOME_TOOL_MMSEQS:-mmseqs}}"
case "$(readlink -m "${O}")/" in */data/search/*|*/data/loci/*) echo "refusing to write there" >&2; exit 5;; esac
mkdir -p "${O}"; LOG="${O}/run.log"
t0=$(date +%s)
[[ -s "${O}/orfs.index" ]] || {
  "${M}" createdb "${G}" "${O}/query" --dbtype 2 --shuffle 0 --createdb-mode 0 --threads "${T}" -v 2 >> "${LOG}" 2>&1
  "${M}" extractorfs "${O}/query" "${O}/orfs" --min-length 30 --max-length 32734 --max-gaps 2147483647 \
      --contig-start-mode 2 --contig-end-mode 2 --orf-start-mode 1 --forward-frames 1,2,3 --reverse-frames 1,2,3 \
      --translation-table 1 --translate 1 --use-all-table-starts 0 --id-offset 0 --create-lookup 0 --threads "${T}" -v 2 >> "${LOG}" 2>&1; }
[[ -s "${O}/pref.index" ]] || nice -n 10 "${M}" prefilter "${O}/orfs" "${TDB}" "${O}/pref" -s "${S}" --max-seqs "${K}" --mask 0 \
    --comp-bias-corr 1 --comp-bias-corr-scale 1 --split-memory-limit 16G --threads "${T}" -v 2 >> "${LOG}" 2>&1
t1=$(date +%s)
[[ -s "${O}/aln.index" ]] || nice -n 10 "${M}" align "${O}/orfs" "${TDB}" "${O}/pref" "${O}/aln" --sub-mat 'aa:blosum62.out,nucl:nucleotide.out' \
    -a 1 --alignment-mode 2 --alignment-output-mode 0 --wrapped-scoring 0 -e 1e-3 --min-seq-id 0 --min-aln-len 0 \
    --seq-id-mode 0 --alt-ali 0 -c 0 --cov-mode 0 --max-seq-len 65535 --comp-bias-corr 1 --comp-bias-corr-scale 1 \
    --max-rejected 2147483647 --max-accept 2147483647 --add-self-matches 0 --score-bias 0 --realign 0 \
    --corr-score-weight 0 --gap-open aa:11,nucl:5 --gap-extend aa:1,nucl:2 --zdrop 40 --threads "${T}" -v 2 >> "${LOG}" 2>&1
t2=$(date +%s)
rm -f "${O}"/res* "${O}/hits.tsv"*
"${M}" offsetalignment "${O}/query" "${O}/orfs" "${TDB}" "${TDB}" "${O}/aln" "${O}/res" --chain-alignments 0 \
    --merge-query 1 --search-type 2 --threads "${T}" -v 2 >> "${LOG}" 2>&1
"${M}" convertalis "${O}/query" "${TDB}" "${O}/res" "${O}/hits.tsv" --format-mode 4 --format-output \
    query,target,evalue,bits,raw,pident,fident,nident,alnlen,mismatch,gapopen,qstart,qend,qframe,qorfstart,qorfend,qlen,tstart,tend,tlen,qcov,tcov,cigar,qheader,theader \
    --search-type 2 --translation-table 1 --threads "${T}" -v 2 >> "${LOG}" 2>&1
gzip -n -f "${O}/hits.tsv"
npref=$(wc -l < "${O}/pref.index" | tr -d ' ')
printf 'step\tseconds\nprefilter\t%s\nalign\t%s\nthreads\t%s\nsensitivity\t%s\nmax_seqs\t%s\norfs\t%s\nhits\t%s\n' \
  "$((t1-t0))" "$((t2-t1))" "${T}" "${S}" "${K}" "${npref}" "$(( $(zcat "${O}/hits.tsv.gz" | wc -l) - 1 ))" > "${O}/timing.tsv"
rm -f "${O}/pref" "${O}/pref.index" "${O}/pref.dbtype"
cat "${O}/timing.tsv"
