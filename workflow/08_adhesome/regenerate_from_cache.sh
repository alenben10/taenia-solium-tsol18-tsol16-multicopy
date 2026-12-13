#!/usr/bin/env bash
# workflow/08_adhesome/regenerate_from_cache.sh - the CHEAP path of module 08 (S3-04 / S3-03; for regenerate_all.sh).
# Re-derives, from CACHED tool output, everything that depends on the per-gene family assignment: family assignment
# with the FROZEN OAF membership (config/frozen, workflow/lib/family_membership.py), topology / architecture classes,
# strict / permissive, counts, comparative and stability tables, expression join, deliverables, figures (+ .data.tsv)
# and the module manifest. ~50 s wall, 1 thread (measured 12 Dec 2026, scratch copy).
# It NEVER recomputes a tool result: InterProScan (01, 04), DeepSig (10), compleasm (11), PredGPI (12), TMbed (13),
# the phmmer antigen homology (20), the SMART/PANTHER prefilter (02), mmseqs (05) and downloads (00, 03, 04b) are
# NOT run; if one of their outputs is missing the script stops (exit 3) and names the producing step.
# Not run here because they do not read the per-gene table: 02, 04*, 05, 06, 07, 52, 57, 51 --extra-only
# (pfam_only.*), and 53 (documentation; at present it fails on a column that results/integrated/
# comparative_stats_canonical.tsv no longer has - pre-existing, unrelated to membership).
# Writes into THIS repository (paths derive from the scripts' location; no output-root override): results/adhesome/,
# data/interpro/adhesome_work/, manifests/adhesome_{outputs,method_coverage,tool_versions}.tsv. Test it in a scratch
# copy. Reads nothing under results/integrated/ except 51's regression report (family_counts_v2_regression.tsv,
# against results/integrated/family_counts_by_species_canonical.tsv, a check only).
# Needs: conda env `adhesome` active (python, pandas, numpy, scipy, matplotlib). Usage: bash <this file>
set -euo pipefail
R="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${R}"
D=workflow/08_adhesome
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
PY=(nice -n 10 python -B)
TAGS="tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr"
TMBED_TAGS="tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed"   # 13_run_tmbed.py --tags (run_all.sh)

# ---- 1. caches: refuse to run (exit 3) instead of recomputing
missing=0
need() { [[ -s "$1" ]] || { echo "regenerate_from_cache.sh: MISSING cache $1 (producer: $2; not recomputed here)" >&2; missing=1; }; }
need results/adhesome/onco_antigen_homology.tsv "${D}/20_onco_antigen_homology.py"
need data/interpro/candidates/candidates.tsv "${D}/02_select_ips_candidates.py"
need config/adhesion_families.tsv "workflow/02_library"
need manifests/data_proteome_summary.tsv "workflow/01_data"
need data/topology/uniprot/UP001732900.tsv "${D}/03_fetch_annotations.sh"
need data/topology/uniprot/hsap.UP000005640.tsv "${D}/03_fetch_annotations.sh"
need data/topology/uniprot/sscr.UP000008227.tsv "${D}/03_fetch_annotations.sh"
need data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv "workflow/01_data"
for t in ${TAGS}; do
  need "results/domains/${t}.pfam.tsv" "workflow/05_domains"
  need "results/domains/${t}.pfam.subGA_adhesion.tsv" "workflow/05_domains"
  need "data/interpro/${t}.ips.tsv.gz" "${D}/01_run_interproscan.sh"
  need "data/proteomes/${t}.longest_isoform.faa" "workflow/01_data"
  need "data/proteomes/${t}.gene_map.tsv" "workflow/01_data"
  need "data/topology/deepsig/${t}.deepsig.gff3" "${D}/10_run_deepsig.sh"
  need "data/topology/predgpi_out/${t}.predgpi.gff3" "${D}/12_run_predgpi.sh"
  need "data/interpro/compleasm/${t}/summary.txt" "${D}/11_run_compleasm.sh"
done
for t in ${TMBED_TAGS}; do need "data/topology/tmbed/${t}.tmbed.tsv" "${D}/13_run_tmbed.py"; done
while IFS=$'\t' read -r tag kind _ gff _; do                       # annotation GFF3s read by 50 / 70
  [[ "${kind}" == "gff3" ]] && need "${gff}" "workflow/01_data (download)"
done < <(tail -n +2 workflow/01_data/proteomes.tsv)
need data/orthology/mlig_clusters/mlig_cluster_map.tsv "${D}/05_cluster_mlig.sh"
need results/adhesome/flatworm_core_completeness.tsv "${D}/07_flatworm_core.py"
need results/orthology/species_tree_inferred.nwk "workflow/09_orthology"
need data/interpro/ascertainment/sample/sample_manifest.json "${D}/04_ips_ascertainment_sample.py"
need data/interpro/ascertainment/uniprot/hsap.UP000005640.xrefs.tsv "${D}/04b_fetch_uniprot_xrefs.sh"
need data/interpro/ascertainment/uniprot/sscr.UP000008227.xrefs.tsv "${D}/04b_fetch_uniprot_xrefs.sh"
[[ -d data/interpro/ascertainment/ips_out ]] || { echo "regenerate_from_cache.sh: MISSING cache data/interpro/ascertainment/ips_out/ (producer: ${D}/04_run_ips_ascertainment.sh)" >&2; missing=1; }
need results/adhesome/outgroup_polarity.tsv "${D}/52_outgroup_polarity.py"
need results/adhesome/pfam_only.call_stability.tsv "${D}/51_comparative_effects.py --extra-only (run_all.sh)"
need results/adhesome/outgroups/pfam_only_vs_pipeline_counts.tsv "outgroup layer (results/adhesome/outgroups)"
for f in gene_stage_summary egg_evidence_genes egg_rna_evidence_definitions activation_response de_results; do
  need "results/expression/${f}.tsv" "workflow/06_expression"
done
if [[ ${missing} -ne 0 ]]; then
  echo "regenerate_from_cache.sh: stopping - run the producing step(s) of ${D}/run_all.sh first (expensive; not done here)" >&2
  exit 3
fi
"${PY[@]}" -c "import sys; sys.path.insert(0, 'workflow/lib'); import family_membership as fm; \
print('frozen family membership:', fm.freeze_id(), file=sys.stderr)"          # verifies config/frozen/SHA256SUMS

# ---- 2. the cheap re-summaries (order of run_all.sh; the round-0 baseline of 51 is kept on purpose)
run() { echo "== $*" >&2; "${PY[@]}" "$@"; }
run ${D}/30_assign_families.py                      # family assignment: Pfam / InterPro + FROZEN OAF membership
run ${D}/40_topology_classify.py                    # topology, architecture class, strict / permissive (cached tools)
run ${D}/50_comparative.py                          # counts, completeness, artefact checks, legacy call
run ${D}/51_comparative_effects.py --membership round0 --main-prefix membership_round0.   # named round-0 baseline
run ${D}/51_comparative_effects.py --membership current
run ${D}/55_ips_ascertainment.py                    # prefilter recall + call check (cached InterProScan sample)
run ${D}/51_comparative_effects.py --membership current   # again: picks up ips_ascertainment_call_check.tsv
run ${D}/56_depletion_decision.py
run ${D}/58_r2_cross_species_layers.py
run ${D}/60_expression_join.py
run ${D}/70_build_outputs.py
run ${D}/80_figures.py
run ${D}/82_fig_counts_on_tree.py
run ${D}/90_manifest.py
echo "regenerate_from_cache.sh: module 08 re-derived from cache (frozen membership)" >&2
