#!/usr/bin/env bash
# workflow/08_adhesome end-to-end (resumable; every step skips finished work). See README.md.
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd); R=$(cd "$W/../.." && pwd)
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
PY="conda run -n adhesome --no-capture-output nice -n 10 python -I"
bash "$W/00_install_interproscan.sh"
bash "$W/03_fetch_annotations.sh"
THREADS=4 bash "$W/10_run_deepsig.sh"
THREADS=4 bash "$W/11_run_compleasm.sh"
bash "$W/12_run_predgpi.sh"
$PY "$W/20_onco_antigen_homology.py"
$PY "$W/30_assign_families.py"                 # Pfam + antigen pass (defines prefilter set b)
$PY "$W/02_select_ips_candidates.py"
CPU=6 bash "$W/01_run_interproscan.sh"
$PY "$W/30_assign_families.py"                 # final pass incl. InterProScan evidence
HF_HOME=$R/data/topology/hf_cache conda run -n adhesome-tmbed --no-capture-output nice -n 10 python "$W/13_run_tmbed.py" --tags tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed
$PY "$W/40_topology_classify.py"
$PY "$W/50_comparative.py"                     # counts, completeness, artefact checks, LEGACY call (no tests)
# ---- revision round 1 (R1-24/25/26/27, R3-12..14, R3-23, R1-37): 1 thread, nice 10 ----
# Membership of the OAF / oncA-like group is an INPUT. PRIMARY = the frozen round-1 tables of the antigen team
# (data/orthology/membership_inputs/r1_20261212T0026/, md5 in MD5SUMS); BASELINE = the round-0 snapshot, from which
# the canonical per-gene table was built (its count regression must stay 1,770/1,770). Rules for genes whose
# membership changed: comparative_lib.apply_membership (README "Membership version").
OAF_MEMBERS=${OAF_MEMBERS:-$R/data/orthology/membership_inputs/r1_20261212T0026/proteome_family_members.tsv}
ONCA_LIKE=${ONCA_LIKE:-$R/data/orthology/membership_inputs/r1_20261212T0026/proteome_oncA_like.tsv}
R0=$R/data/antigen_family/round0_snapshot/results_antigen_family
MEM="--oaf-members $OAF_MEMBERS --onca-like $ONCA_LIKE"
MEM0="--oaf-members $R0/proteome_family_members.tsv --onca-like $R0/proteome_oncA_like.tsv"
bash "$W/05_cluster_mlig.sh"                     # M. lignano 95 % clusters (mmseqs, 1 thread)
$PY "$W/06_mlig_policy_summary.py"
$PY "$W/07_flatworm_core.py"                     # leave-one-out flatworm core set (needs proteome_completeness.tsv)
$PY "$W/04_ips_ascertainment_sample.py"         # 2 x 500 random non-candidates (seed 20261211)
bash "$W/04_run_ips_ascertainment.sh"            # InterProScan -cpu 1, one core (taskset); ~1 h; resumable
bash "$W/04b_fetch_uniprot_xrefs.sh"             # UniProt signature cross-references (human, pig)
OMP_NUM_THREADS=1 $PY "$W/51_comparative_effects.py" $MEM0 --main-prefix membership_round0.   # baseline + regression
OMP_NUM_THREADS=1 $PY "$W/51_comparative_effects.py" $MEM   # PRIMARY: counts v2, effects, Dollo/Wagner, stability
$PY "$W/53_withdrawn_statistics.py"             # why p/q/z/delta were withdrawn (documentation only)
$PY "$W/55_ips_ascertainment.py"                # prefilter recall + call check
OMP_NUM_THREADS=1 $PY "$W/51_comparative_effects.py" $MEM   # again: picks up ips_ascertainment_call_check.tsv
# outgroup layer (agent A: results/adhesome/outgroups/*): polarity, 19-tip reconstruction (both topologies),
# the Pfam-only layer through the same stability rules, the decision table, and the host-interface panel
$PY "$W/52_outgroup_polarity.py"
OMP_NUM_THREADS=1 $PY "$W/51_comparative_effects.py" --extra-only \
    --extra-counts "$R/results/adhesome/pfam_only_family_counts_mlig_c95.tsv" \
    --completeness "$R/results/adhesome/outgroups/outgroup_completeness.tsv" \
    --extra-tree "$R/results/adhesome/outgroups/species_tree_20taxa.nwk" --out-prefix pfam_only
$PY "$W/56_depletion_decision.py"
$PY "$W/57_panel_same_rules.py"                 # -> results/host_interface/panel_calls_same_rules.tsv + SUMMARY section 8
$PY "$W/60_expression_join.py"
$PY "$W/70_build_outputs.py"
$PY "$W/80_figures.py"
$PY "$W/82_fig_counts_on_tree.py"
$PY "$W/90_manifest.py"                        # writes manifests/adhesome_*.tsv
