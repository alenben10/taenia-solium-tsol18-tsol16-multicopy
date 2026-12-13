#!/usr/bin/env bash
# workflow/09_orthology/regenerate_from_cache.sh - the CHEAP path of module 09 that depends on module 08's per-gene
# table (S3-04 / S3-03; for regenerate_all.sh; run it AFTER workflow/08_adhesome/regenerate_from_cache.sh).
# Adhesion membership = module 08's per-gene table (results/adhesome/tsol_adhesome_genes.tsv; since S3-04 it carries
# the FROZEN OAF membership), no longer the interim "Pfam GA + antigen profile search" set (279 genes, 54 'antigen').
# ~6 s wall, 1 thread (measured 12 Dec 2026, scratch copy). It NEVER re-runs OrthoFinder, DIAMOND, CAFE5, the
# antigen profile searches (06) or the host k-mer scans: if one of their outputs is missing it stops (exit 3).
# Steps: 10 (--adhesome: family view, candidate lists, antigen check), 13 (the pre-specified comparison, current +
# named round-0 baseline, on module 08's table - explicit --adhesome-table, so nothing is read from
# results/integrated/), 11 (figures), 12 (manifest). The round-1 screens (20-26, run_round1_screens.sh) read
# module 11's results/integrated/tsol_adhesome_master.tsv, not module 08's table: they are not part of this path.
# Writes into THIS repository: results/orthology/, data/orthology/tsol_adhesion_membership.tsv,
# manifests/orthology_{outputs,versions}.tsv. Needs conda env `adhesome` active. Usage: bash <this file>
set -euo pipefail
R="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${R}"
D=workflow/09_orthology
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
PY=(nice -n 10 python -B)
M08="${R}/data/interpro/adhesome_work/all_species_adhesome_genes.tsv"   # absolute: 13 records it relative to R

missing=0
need() { [[ -s "$1" ]] || { echo "regenerate_from_cache.sh: MISSING $1 (producer: $2; not recomputed here)" >&2; missing=1; }; }
need results/adhesome/tsol_adhesome_genes.tsv "workflow/08_adhesome/regenerate_from_cache.sh"
need "${M08}" "workflow/08_adhesome/regenerate_from_cache.sh"
for f in tsol_gene_orthology tsol_host_similarity hog_counts orthofinder_qc_per_species; do
  need "results/orthology/${f}.tsv" "${D}/07-09 (OrthoFinder / DIAMOND layer)"
done
need data/orthology/gene2hog.tsv "${D}/07_orthogroup_tables.py"
need data/orthology/antigen_search/phmmer.domtbl "${D}/06_antigen_profile_search.sh"
need data/orthology/antigen_search/familyhmm.domtbl "${D}/06_antigen_profile_search.sh"
ls data/orthology/antigen_search/jackhmmer_*.domtbl >/dev/null 2>&1 || { echo "regenerate_from_cache.sh: MISSING data/orthology/antigen_search/jackhmmer_*.domtbl (producer: ${D}/06_antigen_profile_search.sh)" >&2; missing=1; }
need results/domains/tsol_wbps.pfam.tsv "workflow/05_domains"
need results/orthology/species_tree_inferred.nwk "${D}/04_run_orthofinder.sh"
need data/orthology/orthofinder/run/Results_ultrasens/Gene_Duplication_Events/SpeciesTree_Gene_Duplications_0.5_Support.txt \
     "${D}/04_run_orthofinder.sh"                                   # read by 11 (figure 1)
need data/orthology/cafe/base/Base_clade_results.txt "${D}/09_expansions_and_gene_table.py (CAFE5)"
need data/orthology/cafe/base/Base_asr.tre "${D}/09_expansions_and_gene_table.py (CAFE5)"
need data/orthology/host_kmers_shuffled_null.tsv "${D}/03_host_kmers.py --shuffle"
if [[ ${missing} -ne 0 ]]; then
  echo "regenerate_from_cache.sh: stopping - run the producing step(s) first (expensive; not done here)" >&2
  exit 3
fi
run() { echo "== $*" >&2; "${PY[@]}" "$@"; }
run ${D}/10_family_and_antigen.py --adhesome
run ${D}/13_enrichment_prespecified.py --membership current --adhesome-table "${M08}"
run ${D}/13_enrichment_prespecified.py --membership round0 --out-tag .membership_round0 --adhesome-table "${M08}"
run ${D}/11_figures.py
run ${D}/12_manifest.py
echo "regenerate_from_cache.sh: module 09 adhesion layer re-derived from cache (module-08 table, frozen membership)" >&2
