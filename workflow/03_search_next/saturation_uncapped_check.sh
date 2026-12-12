#!/usr/bin/env bash
# Uncapped CPU re-search of a stratified random sample of pass-1 ORFs (validation of the two-pass
# saturation rule on the REAL run; reviewer point R3-07 / M4). CPU only (no GPU is ever used).
#
#   saturation_uncapped_check.sh --dataset-dir D --outdir O [options]
#
# D must contain db/orfs, db/query (MMseqs DBs of the run) and aln/pass1_orf (merged pass-1 ORF-level
# alignments); pass-1 stats are read from D/aln/pass1_stats/chunk_*.tsv unless --stats-dir is given.
# Options:
#   --stats-dir S        directory with pass-1 chunk_*.tsv               [D/aln/pass1_stats]
#   --universe F         ORF keys that were searched in pass 1           [all keys of D/db/orfs.index]
#   --exclude F          ORF keys to exclude from sampling (e.g. an earlier sample's keys)
#   --target-db T        target DB used by the run                         [data/search/targetdb/library_c50]
#   --pass2-aln P        production pass-2 ORF-level DB (aln/pass2_orf) to compare the saturated controls
#   --hits H             production hits TSV (for locus-level re-calling with lost HSPs added)
#   --loci L             production loci TSV (<prefix>.loci.tsv) for the locus-level check
#   --n-per-stratum N    default sample size per stratum                   [100]
#   --n SPEC             per-stratum overrides, e.g. hitless=500,nb_acc=all,saturated=10
#   --seed S             [20261211]    --threads T [2]    --batch B ORFs per align call [25]
#   --results-prefix P   also copy the report tables to P{uncapped_check_tsol_wbps,uncapped_lost_hsps,uncapped_sample}.tsv
#   --stage X            all|sample|search|compare|ranks|report            [all]
#
# Method: for every sampled ORF a prefilter DB listing ALL target sequences is constructed
# (make_full_pref.py) and `mmseqs align` is run with exactly the production ALN_ARGS (lib/common.sh,
# -e 1e-3, unlimited --max-accept/--max-rejected, full SW). This is stronger than an uncapped
# ungapped prefilter (no prefilter score threshold at all). Pass-1 records of every sampled ORF must
# re-appear byte-identically (checked; reported as pass1_rows_not_reproduced). HSPs in the uncapped
# result but not in pass 1 = HSPs lost by pass 1. Their prefilter rank is measured afterwards with the
# CPU ungappedprefilter (--gpu 0, production PREF_ARGS, --max-seqs = library size) on those ORFs only.
set -euo pipefail
export CUDA_VISIBLE_DEVICES=""          # never touch the GPU
export MMSEQS_FORCE_MERGE=1
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/../.." && pwd)"
MMSEQS="${MMSEQS_BIN:-${ADHESOME_TOOL_MMSEQS:-mmseqs}}"
PY="${PYTHON_BIN:-python3}"

DS=""; OUT=""; STATS=""; UNIV=""; EXCL=""; TDB="${REPO}/data/search/targetdb/library_c50"; P2=""; HITS=""; LOCI=""
RESPFX=""; NPS=100; NSPEC=""; SEED=20261211; THREADS=2; BATCH=25; STAGE=all
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dataset-dir) DS="$2"; shift 2;;   --outdir) OUT="$2"; shift 2;;
    --stats-dir) STATS="$2"; shift 2;;  --universe) UNIV="$2"; shift 2;;  --exclude) EXCL="$2"; shift 2;;
    --target-db) TDB="$2"; shift 2;;    --pass2-aln) P2="$2"; shift 2;;
    --hits) HITS="$2"; shift 2;;        --loci) LOCI="$2"; shift 2;;
    --results-prefix) RESPFX="$2"; shift 2;;
    --n-per-stratum) NPS="$2"; shift 2;; --n) NSPEC="$2"; shift 2;;
    --seed) SEED="$2"; shift 2;;        --threads) THREADS="$2"; shift 2;;
    --batch) BATCH="$2"; shift 2;;      --stage) STAGE="$2"; shift 2;;
    -h|--help) sed -n '2,30p' "$0" | sed 's/^# \{0,1\}//'; exit 0;;
    *) echo "unknown option $1" >&2; exit 2;;
  esac
done
[[ -n "${DS}" && -n "${OUT}" ]] || { echo "need --dataset-dir and --outdir" >&2; exit 2; }
DS="$(readlink -f "${DS}")"; STATS="${STATS:-${DS}/aln/pass1_stats}"
case "$(readlink -f "${OUT}")/" in
  "${REPO}/data/search/"*|"${REPO}/data/loci/"*) echo "refusing to write under data/search or data/loci" >&2; exit 2;;
esac
mkdir -p "${OUT}"; OUT="$(readlink -f "${OUT}")"; LOG="${OUT}/run.log"
log() { echo "[$(date '+%F %T')] $*" | tee -a "${LOG}" >&2; }
# production alignment parameters (workflow/03_search/lib/common.sh set_search_args, EVALUE=1e-3,
# COMP_BIAS_CORR=1, ALT_ALI=0)
ALN_ARGS=(--sub-mat 'aa:blosum62.out,nucl:nucleotide.out' -a 1 --alignment-mode 2 --alignment-output-mode 0
          --wrapped-scoring 0 -e 1e-3 --min-seq-id 0 --min-aln-len 0 --seq-id-mode 0 --alt-ali 0
          -c 0 --cov-mode 0 --max-seq-len 65535 --comp-bias-corr 1 --comp-bias-corr-scale 1
          --max-rejected 2147483647 --max-accept 2147483647 --add-self-matches 0 --score-bias 0 --realign 0
          --corr-score-weight 0 --gap-open aa:11,nucl:5 --gap-extend aa:1,nucl:2 --zdrop 40
          --threads "${THREADS}" -v 2)
PREF_ARGS=(--sub-mat 'aa:blosum62.out,nucl:nucleotide.out' -c 0 -e 1e-3 --cov-mode 0
           --comp-bias-corr 1 --comp-bias-corr-scale 1 --min-ungapped-score 15
           --mask-n-repeat 0 --prefilter-mode 1 --threads "${THREADS}" -v 2 --gpu 0)
NT="$(wc -l < "${TDB}.index" | tr -d ' ')"

# ---- sample ------------------------------------------------------------------------------------
if [[ "${STAGE}" == all || "${STAGE}" == sample ]]; then
  if [[ ! -s "${OUT}/sample.tsv" ]]; then
    [[ -n "${UNIV}" ]] || { cut -f1 "${DS}/db/orfs.index" > "${OUT}/universe.keys"; UNIV="${OUT}/universe.keys"; }
    "${PY}" -B "${HERE}/sat_sample.py" --stats "${STATS}"/chunk_*.tsv --universe "${UNIV}" \
        --orf-index "${DS}/db/orfs.index" --n-per-stratum "${NPS}" --n "${NSPEC}" --seed "${SEED}" \
        ${EXCL:+--exclude "${EXCL}"} --out "${OUT}/sample.tsv" | tee -a "${LOG}"
  fi
fi

# ---- search: constructed all-target prefilter + production align, in batches (resumable) ---------
if [[ "${STAGE}" == all || "${STAGE}" == search ]]; then
  mkdir -p "${OUT}/batches"
  # strata in priority order, so an interrupted run has the most informative strata first
  tail -n +2 "${OUT}/sample.tsv" | sort -t$'\t' -k3,3n -k1,1n -s | cut -f1 > "${OUT}/sample.ordered.keys"
  rm -f "${OUT}"/batches/b_*.keys
  split -d -a 4 -l "${BATCH}" "${OUT}/sample.ordered.keys" "${OUT}/batches/b_" --additional-suffix=.keys
  for kf in "${OUT}"/batches/b_*.keys; do
    b="${kf%.keys}"
    [[ -f "${b}.ok" ]] && continue
    rm -f "${b}".{q,pref,aln}*
    t0=$(date +%s)
    "${MMSEQS}" createsubdb "${kf}" "${DS}/db/orfs" "${b}.q" --subdb-mode 0 -v 1
    "${PY}" -B "${HERE}/make_full_pref.py" "${kf}" "${TDB}" "${b}.pref" 2>> "${LOG}"
    nice -n 10 "${MMSEQS}" align "${b}.q" "${TDB}" "${b}.pref" "${b}.aln" "${ALN_ARGS[@]}" >> "${LOG}" 2>&1
    rm -f "${b}.pref" "${b}.pref.index" "${b}.pref.dbtype"
    t1=$(date +%s)
    res=$(awk '{s+=$3-2}END{print s}' "${b}.q.index")
    printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "${b}")" "$(wc -l < "${kf}")" "${res}" "$((t1-t0))" "${NT}" >> "${OUT}/batches/timing.tsv"
    touch "${b}.ok"
    log "batch $(basename "${b}"): $(wc -l < "${kf}") ORFs, ${res} aa, $((t1-t0)) s"
  done
fi

# ---- compare with pass 1 -----------------------------------------------------------------------
if [[ "${STAGE}" == all || "${STAGE}" == compare ]]; then
  "${PY}" -B "${HERE}/sat_compare.py" --sample "${OUT}/sample.tsv" --batches "${OUT}/batches" \
      --pass1-aln "${DS}/aln/pass1_orf" ${P2:+--pass2-aln "${P2}"} --lost-db "${OUT}/lost_orf" \
      --out-orf "${OUT}/per_orf.tsv" | tee -a "${LOG}"
  rm -f "${OUT}"/lost_contig* "${OUT}/lost_hsps.raw.tsv"
  if [[ -s "${OUT}/lost_orf" ]]; then
    "${MMSEQS}" offsetalignment "${DS}/db/query" "${DS}/db/orfs" "${TDB}" "${TDB}" "${OUT}/lost_orf" \
        "${OUT}/lost_contig" --chain-alignments 0 --merge-query 1 --search-type 2 --threads 1 -v 2 >> "${LOG}" 2>&1
    "${MMSEQS}" convertalis "${DS}/db/query" "${TDB}" "${OUT}/lost_contig" "${OUT}/lost_hsps.raw.tsv" --format-mode 4 \
        --format-output query,target,evalue,bits,raw,pident,fident,nident,alnlen,mismatch,gapopen,qstart,qend,qframe,qorfstart,qorfend,qlen,tstart,tend,tlen,qcov,tcov,cigar,qheader,theader \
        --search-type 2 --translation-table 1 --threads 1 -v 2 >> "${LOG}" 2>&1
  else
    printf 'query\ttarget\tevalue\tbits\traw\tpident\tfident\tnident\talnlen\tmismatch\tgapopen\tqstart\tqend\tqframe\tqorfstart\tqorfend\tqlen\ttstart\ttend\ttlen\tqcov\ttcov\tcigar\tqheader\ttheader\n' > "${OUT}/lost_hsps.raw.tsv"
  fi
fi

# ---- prefilter ranks of lost HSPs (CPU ungapped prefilter, uncapped, only ORFs with losses) -------
if [[ "${STAGE}" == all || "${STAGE}" == ranks ]]; then
  "${PY}" -B "${HERE}/sat_compare.py" --list-lost-orfs "${OUT}/per_orf.tsv" > "${OUT}/lost_orfs.keys"
  rm -f "${OUT}"/rank_{q,pref}*
  if [[ -s "${OUT}/lost_orfs.keys" ]]; then
    "${MMSEQS}" createsubdb "${OUT}/lost_orfs.keys" "${DS}/db/orfs" "${OUT}/rank_q" --subdb-mode 0 -v 1
    nice -n 10 "${MMSEQS}" ungappedprefilter "${OUT}/rank_q" "${TDB}" "${OUT}/rank_pref" --max-seqs "${NT}" "${PREF_ARGS[@]}" >> "${LOG}" 2>&1
  fi
fi

# ---- report --------------------------------------------------------------------------------------
if [[ "${STAGE}" == all || "${STAGE}" == report ]]; then
  "${PY}" -B "${HERE}/sat_report.py" --outdir "${OUT}" --target-db "${TDB}" ${LOCI:+--loci "${LOCI}"} ${RESPFX:+--results-prefix "${RESPFX}"} | tee -a "${LOG}"
fi
log "stage ${STAGE} done"
