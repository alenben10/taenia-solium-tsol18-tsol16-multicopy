#!/usr/bin/env bash
# 17_manifest.sh - md5/size manifest of agent B's (and B2's) depth outputs -> manifests/reads_depth_outputs.tsv
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO"
OUT=manifests/reads_depth_outputs.tsv
{
  printf "path\tbytes\tmd5\tproduced_by\tmodified\n"
  for f in results/read_based/{targets,family_pairwise_identity,family_pairwise_identity_hsps,family_multimap_groups,rdna_units,sim_mappability_family,sample_baselines,gc_bias_curves,gc_bias_binned_observed,locus_depth_copy_number,family_dosage,fig_depth_tracks_data,collapsed_regions_genomewide,collapsed_summary,gene_ratio_context,gene_ratio_by_family_size,zero_coverage_blocks,fig_window_ratio_hist_data,spikein_pairs,spikein_results,validation_copy_number,samtools_crosscheck,library_reproducibility,library_offset_checks,read_level_checks,copy_number_cross_library,af_depth_compatibility,fig_read_depth_loci_data,fig_read_depth_loci_null,fig_copy_number_overview_data}.tsv \
           results/read_based/fig_read_depth_loci.{png,pdf} results/read_based/fig_copy_number_overview.{png,pdf} \
           results/read_based/fig_read_depth_captions.md data/reads/depth/family_dosage_per_library.tsv \
           results/read_based/validation_notes.md results/read_based/depth_headlines.md workflow/12_reads/README_depth.md \
           workflow/12_reads/1[0-9]_*; do
    [[ -f "$f" ]] || continue
    case "$f" in
      workflow/*) by=source ;;
      *targets.tsv|*pairwise*|*multimap*|*rdna_units*) by=10_targets.py ;;
      *sim_mappability*) by=15_sim_mappability.py ;;
      *collapsed*|*gene_ratio*|*zero_coverage*|*window_ratio_hist*) by=13_genomewide_scan.py ;;
      *spikein_pairs*) by=14_validation_pairs.py ;;
      *spikein_results*|*validation_copy*) by=14_validation_summary.py ;;
      *samtools_crosscheck*) by=14_validation_samtools_check.py ;;
      *family_dosage_per_library*) by=12_copy_number.py ;;
      *library_reproducibility*|*library_offset*|*read_level_checks*|*cross_library*|*af_depth*|*family_dosage.tsv) by=16_cross_library.py ;;
      *fig_read_depth_loci*) by=18_fig_depth_tracks.py ;;
      *fig_copy_number_overview*) by=18_fig_copy_number_overview.py ;;
      *captions.md) by=hand-written ;;
      results/read_based/*.tsv) by=12_copy_number.py ;;
      workflow/*) by=source ;;
      *) by=hand-written ;;
    esac
    printf "%s\t%s\t%s\t%s\t%s\n" "$f" "$(stat -c %s "$f")" "$(md5sum "$f" | cut -d' ' -f1)" "$by" "$(date -r "$f" -Is)"
  done
} > "$OUT"
echo "wrote $OUT ($(($(wc -l < "$OUT") - 1)) files)"
