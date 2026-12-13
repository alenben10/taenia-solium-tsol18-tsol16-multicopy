#!/usr/bin/env bash
# Module 13 (cross-species stage expression, referee point R2-50): full re-run.
# Long: downloads ~45 GB of .sra objects (one at a time per lane) and runs fastp/salmon/HISAT2 through the WP-D
# CPU-slot wrapper (2 threads per job). Every step is idempotent; re-running skips finished work.
# Start detached, e.g.:  nohup bash workflow/13_xspecies_expression/run_all.sh > data/xspecies_expression/logs/run_all.log 2>&1 &
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; W="$ROOT/workflow/13_xspecies_expression"
D="$ROOT/data/xspecies_expression"; mkdir -p "$D/logs"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"

bash "$W/00_fetch_metadata.sh"                                   # archive + paper metadata
python3 -I "$W/build_samples.py" "$ROOT"                         # manifests/xspecies_samples.tsv (aborts on any archive mismatch)
bash "$W/01_prepare_refs.sh" > "$D/logs/01_prepare_refs.log" 2>&1 &   # references + indices (in parallel with downloads)
bash "$W/lane.sh" A SRR11928949 SRR11928941 SRR11928942 SRR11928950 SRR11928943 SRR11928944 SRR11928945 SRR11928946 \
     SRR11928947 SRR11928948 SRR11928951 SRR11928952 SRR15522578 SRR15522579 DRR030367 >> "$D/logs/lane_A.log" 2>&1 &
bash "$W/lane.sh" B SRR5032914 SRR5032912 SRR5032913 SRR5032915 SRR5032916 SRR5032917 SRR5032918 \
     DRR030365 DRR030368 DRR030369 DRR030366 >> "$D/logs/lane_B.log" 2>&1 &
wait
[[ -f "$D/lane_A.done" && -f "$D/lane_B.done" ]] || echo "WARNING: a quant lane reported failures (see logs/lane_*.log)" >&2
# locus-level step (second priority) from the kept first 10 M pairs
MODE=hisat2 bash "$W/lane.sh" HA SRR5032914 SRR5032912 SRR5032913 SRR5032915 SRR5032916 SRR5032917 SRR5032918 >> "$D/logs/lane_HA.log" 2>&1 &
MODE=hisat2 bash "$W/lane.sh" HB DRR030365 DRR030368 DRR030369 DRR030366 DRR030367 SRR15522578 SRR15522579 >> "$D/logs/lane_HB.log" 2>&1 &
wait
[[ -f "$D/lane_HA.done" && -f "$D/lane_HB.done" ]] || echo "WARNING: a hisat2 lane reported failures" >&2
$SLOTS 1 --tag xs_tximport -- Rscript "$W/05_tximport.R" "$ROOT"
python3 -I "$W/07_qc_fetchlog.py" "$ROOT"                # before 06: locus summary uses exclude_from_calls
# locus files are arguments: family_loci.tsv (round-0 rows + r1 classes) and family_loci_r1_additions.tsv
$SLOTS 1 --tag xs_loci -- python3 -I "$W/06_locus_counts.py" "$ROOT" \
    "$ROOT/results/antigen_family/family_loci.tsv" "$ROOT/results/antigen_family/family_loci_r1_additions.tsv"
$SLOTS 1 --tag xs_stage -- python3 -I "$W/08_stage_analysis.py" "$ROOT"
$SLOTS 2 --tag xs_egra_check -- python3 -I "$W/11_egra_library_composition.py" "$ROOT"
python3 -I "$W/09_figure.py" "$ROOT"
python3 -I "$W/10_summary_tables.py" "$ROOT"          # summary_tables.md + SUMMARY.md
du -sh "$D"
