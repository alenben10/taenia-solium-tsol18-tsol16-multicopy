#!/usr/bin/env bash
# Module 06 driver: metadata -> references/indices -> downloads -> fastp/salmon/screen
# -> tximport/DESeq2 -> summaries. Every step is idempotent and resumable.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$(cd "$HERE/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
mkdir -p "$ROOT/data/rnaseq/logs"
"$HERE/00_fetch_metadata.sh"
"$HERE/01_prepare_refs.sh"
# ENA first (md5-verified); anything ENA cannot deliver goes through the NCBI fallback
MAX_ENA_ATTEMPTS="${MAX_ENA_ATTEMPTS:-3}" "$HERE/02_download_fastq.sh" 3 || true
"$HERE/02b_download_ncbi_fallback.sh" 3
"$HERE/02c_spotcheck_vs_ena.sh" || true
"$HERE/03_trim_quant.sh"
python3 -I "$HERE/build_manifest.py" "$ROOT"          # adds salmon-inferred library type
Rscript "$HERE/04_tximport_deseq2.R" "$ROOT"
python3 -I "$HERE/05_summarise.py" "$ROOT"

# ---- revision round 1, brief A (R2-07/R2-08/R3-17/R2-42, R3-18/19/20, R3-21) -----------------------------------
# Every CPU step goes through the shared slot wrapper (max 4 threads for the whole team; N = threads of the step).
# Steps 10-13/17/18 need the HISAT2 BAMs of workflow/10_antigen_family/07_rnaseq_align.sh (read-only inputs).
PY="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin/python3; S="python3 $HERE/slots.py"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B="$ROOT/data/antigen_family/rnaseq"; CAL="$ROOT/data/rnaseq/egg_calibration"
for x in SRR14668032:egg_rep1 SRR14668033:egg_rep2 SRR32203151:cyst_noncultured_rep1 SRR28956998:scolex_rep3 SRR28957002:vesicular_bladderwall_rep1; do
  [[ -f "$CAL/${x##*:}.fragments.npz" ]] || $S 1 -- $PY -I "$HERE/10_egg_extract_fragments.py" "$B/${x%%:*}.tsol_wbps.bam" "${x##*:}" "$CAL"
done
$S 2 -- "$HERE/11_gdna_control_align.sh"                                   # gDNA control SRR14668031 (+ step 10 on it)
[[ -f "$CAL/reference/masks.npz" ]] || $S 1 -- $PY -I "$HERE/12_egg_reference.py"
$S 1 -- $PY -I "$HERE/13_egg_background_null.py"                           # composition, hotspots, null, thresholds, FPR
$S 2 -- env THREADS=2 "$HERE/14_host_decoy_index.sh"                        # host-augmented salmon index
"$HERE/15_host_decoy_quant.sh" all                                         # wraps each job in slots.py 2 itself
$S 1 -- $PY -I "$HERE/16_host_decoy_compare.py"
$S 2 -- $PY -I "$HERE/17_egg_evidence_classes.py"                          # classes, loci, summary counts (+ salmon screen -p 2)
$S 1 -- $PY -I "$HERE/18_egg_detection_power.py"
$S 1 -- Rscript "$HERE/19_de_designs.R" "$ROOT"                             # de_call_comparison, activation, pairing, racemose, prerevision
$S 1 -- $PY -I "$HERE/fig_egg_evidence.py"
# ---- revision round 1, splice / EST evidence at OAF and oncA-like loci (R2-13; README_splice_evidence.md) --------------
# Resumable; finished steps are skipped. HISAT2 loops take their own slots (2 if free, otherwise 1).
$PY -I "$HERE/21_loci_models.py" "$ROOT"                                   # union locus list + models (membership files = options)
bash "$HERE/20_hisat2_pass1.sh"                                            # first 10 M pairs of the 33 libraries, no annotation
bash "$HERE/23_pass1_junctions.sh"                                         # junctions of the 2 full-depth egg BAMs
$PY -I "$HERE/24_collect_pass1.py" "$ROOT"                                 # genome-wide junction table, run manifest
bash "$HERE/25_hisat2_pass2.sh"                                            # pass 2 restricted to the loci
$PY -I "$HERE/26_est_fetch.py" "$ROOT"                                     # 74,730 T. solium ESTs (network)
$S 1 -- $PY -I "$HERE/27_est_align.py" "$ROOT"
$S 1 -- $PY -I "$HERE/28_locus_evidence.py" "$ROOT"
$S 1 -- $PY -I "$HERE/29_summary.py" "$ROOT"                               # results/expression/splice_evidence/SUMMARY.md
$S 2 -- $PY -I "$HERE/17_egg_evidence_classes.py" --loci-only              # cross-check of the egg locus table with splice_evidence/loci.tsv
$PY -I "$HERE/30_summary_md.py"                                              # results/expression/SUMMARY.md from the tables (light)
