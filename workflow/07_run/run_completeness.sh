#!/usr/bin/env bash
# Assembly completeness (compleasm = miniprot-based BUSCO reimplementation) for the four genomes.
#   nohup setsid nice -n 10 bash workflow/07_run/run_completeness.sh > data/assembly_qc/run.log 2>&1 &
# Lineages: metazoa_odb12 (current OrthoDB release, file 2026-05-22) and metazoa_odb10 (for comparison
# with published BUSCO values). 6 threads. Re-runnable: finished (genome, lineage) pairs are skipped.
# Summary: workflow/07_run/summarize_completeness.py -> results/assembly_qc/completeness.tsv
set -euo pipefail
main() {
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "${REPO}"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
T="${THREADS:-6}"; QC="${REPO}/data/assembly_qc"; L="${QC}/mb_downloads"; mkdir -p "${QC}/tmp"
LINEAGES="${LINEAGES:-metazoa_odb12 metazoa_odb10}"
declare -A G=(
  [tsol_wbps]="data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz"
  [tsol_mex]="data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz"
  [tsol_hua]="data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz"
  [tsol_pun]="data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz" )
echo "[$(date)] compleasm $(compleasm --version 2>&1 | head -1); miniprot $(miniprot --version); $(hmmsearch -h | sed -n 2p)"
for lin in ${LINEAGES}; do
  [[ -f "${L}/${lin}.done" ]] || compleasm download "${lin%%_*}" --odb "${lin##*_}" -L "${L}"
done
for tag in tsol_wbps tsol_mex tsol_hua tsol_pun; do
  for lin in ${LINEAGES}; do
    out="${QC}/${tag}.${lin}"
    if [[ -f "${out}/.done" ]]; then echo "[$(date)] ${tag} ${lin}: done, skip"; continue; fi
    fa="${QC}/tmp/${tag}.fa"
    [[ -s "${fa}" ]] || { zcat "${G[$tag]}" > "${fa}.part"; mv "${fa}.part" "${fa}"; }
    rm -rf "${out}"; t0=$(date +%s)
    echo "[$(date)] ${tag} ${lin}: start"
    # explicit tool paths: compleasm's auto-discovery otherwise picks an HMMER2 hmmsearch bundled with
    # InterProScan under data/interpro/ (fails: "No such option --domtblout")
    # NB: compleasm 0.2.10 ignores an "_odbNN" suffix in -l and uses --odb (default odb12)
    compleasm run -a "${fa}" -o "${out}" -t "${T}" -l "${lin%%_*}" --odb "${lin##*_}" -L "${L}" \
      --hmmsearch_execute_path "$(command -v hmmsearch)" --miniprot_execute_path "$(command -v miniprot)" \
      > "${QC}/${tag}.${lin}.log" 2>&1
    grep -q "lineage: ${lin}" "${out}/summary.txt" || { echo "ERROR: ${out}/summary.txt is not ${lin}"; exit 1; }
    echo "$(( $(date +%s) - t0 ))" > "${out}/wall_seconds"; touch "${out}/.done"
    echo "[$(date)] ${tag} ${lin}: done ($(( $(date +%s) - t0 )) s)"
  done
  rm -f "${QC}/tmp/${tag}.fa"
done
python workflow/07_run/summarize_completeness.py
echo "[$(date)] all done"
}
main "$@"
