#!/usr/bin/env bash
# Pfam scan of the translated loci of every finished dataset (locus_domains.py; 6 CPUs, ~1.5 min each).
# Added after the WBPS validation showed that the family label must be checked against the domains the locus
# actually encodes. Since the round-2 migration, run_all_genomes.sh runs this scan itself (step 6, before
# validate_loci.py) for every dataset it processes; this script remains for datasets whose data/loci/<ds>/ were
# written before the migration. Safe to re-run; skips datasets already done.
#   nice -n 10 bash workflow/07_run/postprocess_domains.sh        (DOMAIN_CPUS or THREADS: hmmer threads, default 6)
set -euo pipefail
main() {
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "${REPO}"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
declare -A G=(
  [tsol_wbps]="data/genomes/raw/wbps/taenia_solium.PRJNA170813.WBPS19.genomic.fa.gz"
  [tsol_mex]="data/genomes/tsol_mex.GCA_001870725.1.fcs_clean.fna.gz"
  [tsol_hua]="data/genomes/tsol_hua.GCA_002082475.1.fcs_clean.fna.gz"
  [tsol_pun]="data/genomes/tsol_pun.GCA_002221735.1.fcs_clean.fna.gz" )
for ds in tsol_wbps tsol_mex tsol_hua tsol_pun; do
  [[ -f "data/search/${ds}.done" ]] || { echo "${ds}: not finished yet"; continue; }
  [[ -s "data/loci/${ds}/${ds}.locus_domains.tsv" ]] && { echo "${ds}: done"; continue; }
  python workflow/07_run/locus_domains.py --dataset "${ds}" --genome "${G[$ds]}" --loci-dir "data/loci/${ds}" \
      --cpus "${DOMAIN_CPUS:-${THREADS:-6}}"
done
}
main "$@"
