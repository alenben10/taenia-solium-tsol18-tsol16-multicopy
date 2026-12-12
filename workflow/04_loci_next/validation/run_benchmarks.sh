#!/usr/bin/env bash
# Independent benchmarks of the locus caller on a real genome (gene models, curated OAF loci, miniprot).
#
#   workflow/04_loci_next/validation/run_benchmarks.sh <dataset_id> <loci_dir> <prefix> <outdir_tag>
#
# e.g. workflow/04_loci_next/validation/run_benchmarks.sh tsol_wbps data/search_validation/rerun_tsol_wbps/loci_bits tsol_wbps bits
#
# <loci_dir> = a rerun_dataset.sh loci directory (<prefix>.loci_annotated.tsv, .chains.tsv, .params.json,
# validation/<prefix>_loci_final.tsv); the anchor sweep is read from <loci_dir>/../sweep_anchor and the HSP tables
# from <loci_dir>/../input/*.hits.tsv.gz (override with HITS="a.tsv.gz b.tsv.gz").
# Writes results/loci_validation/bench_*_<dataset_id>_<outdir_tag>.tsv (+ bench_sweep_recall_precision_<dataset_id>.tsv)
# and scratch files under data/search_validation/bench/<dataset_id>_<outdir_tag>/. One thread, nice 10.
#
# Environment (optional):
#   COVERED_CONTIGS  restrict truth and loci to these contigs (partial searches; default none)
#   DOMAINS          locus Pfam scan scope: none | novel | novel+sample | all | auto (default: all loci if the 200-locus timing extrapolates to <= 25 min, else novel + 500 random others, else novel)
#   SWEEP            1 (default) also benchmark every <loci_dir>/../sweep_anchor setting; 0 skips
#   N_LOCI, N_GENES  miniprot sample sizes (default 300, 200)
set -euo pipefail
[[ $# -eq 4 ]] || { sed -n '2,8p' "$0"; exit 2; }
DS="$1"; LD="$2"; PFX="$3"; TAG="$4"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "${REPO}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${PY:-python}"
V=workflow/04_loci_next/validation
RES=results/loci_validation
WD=data/search_validation/bench/${DS}_${TAG}
mkdir -p "${WD}" "${RES}"
GENOME=data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz
GFF=data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz
PFAM=results/domains/tsol_wbps.pfam.tsv
PILOT=data/search_validation/pilot/pilot_contigs.txt
MITO=data/search/tsol_wbps.mito_contigs.txt
COV="${COVERED_CONTIGS:-none}"
RERUN="$(dirname "${LD}")"
if [[ -n "${HITS:-}" ]]; then read -r -a HF <<< "${HITS}"; else HF=( "${RERUN}"/input/*.hits.tsv.gz ); fi
HARGS=(); for h in "${HF[@]}"; do [[ -f "${h}" ]] && HARGS+=(--hits "${h}"); done
SW="${RERUN}/sweep_anchor"; [[ "${SWEEP:-1}" == 1 && -d "${SW}" ]] || SW=none
log() { echo "[bench ${DS}/${TAG} $(date +%H:%M:%S)] $*" >&2; }
T() { /usr/bin/time -f "%e s, %M KB" -a -o "${WD}/timing.txt" nice -n 10 "$@"; }

log "gene-model benchmark (hits: ${HF[*]:-none}; sweep: ${SW}; covered: ${COV})"
T "${PY}" -B ${V}/benchmark_gene_models.py --dataset "${DS}" --tag "${TAG}" --loci-dir "${LD}" --prefix "${PFX}" \
  --gff3 "${GFF}" --pfam "${PFAM}" --pilot-contigs "${PILOT}" --mito-contigs "${MITO}" --covered-contigs "${COV}" \
  "${HARGS[@]}" --metadata data/library/library_metadata.tsv.gz --metadata data/library/self_set_metadata.tsv \
  --genome "${GENOME}" --sweep-dir "${SW}" --domains "${DOMAINS:-auto}" --workdir "${WD}" --outdir "${RES}"
log "curated OAF loci"
T "${PY}" -B ${V}/benchmark_curated.py --dataset "${DS}" --tag "${TAG}" --loci-dir "${LD}" --prefix "${PFX}" \
  --pilot-contigs "${PILOT}" --covered-contigs "${COV}" --outdir "${RES}"
log "miniprot"
T "${PY}" -B ${V}/benchmark_miniprot.py --dataset "${DS}" --tag "${TAG}" --loci-dir "${LD}" --prefix "${PFX}" \
  --genome "${GENOME}" --gff3 "${GFF}" --pfam "${PFAM}" --library data/library/clusters/library_c50.fasta.gz \
  --library data/library/self_set.fasta --pilot-contigs "${PILOT}" --covered-contigs "${COV}" \
  --n-loci "${N_LOCI:-300}" --n-genes "${N_GENES:-200}" --workdir "${WD}" --outdir "${RES}"
log "done; outputs ${RES}/bench_*_${DS}_${TAG}.tsv"
