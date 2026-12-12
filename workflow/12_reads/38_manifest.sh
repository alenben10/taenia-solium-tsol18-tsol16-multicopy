#!/usr/bin/env bash
# 38: manifest of agent C2's outputs (path, md5, bytes, description) -> manifests/reads_variants_family_outputs.tsv
set -euo pipefail
cd "$(dirname "$0")/../.."
OUT=manifests/reads_variants_family_outputs.tsv
declare -A D=(
 [results/read_based/variants_family_loci.tsv]="site x run (7 runs) allele counts MAPQ>=0/>=20, strand counts, depth context, coding consequence, published carriers, class (README_variants_family.md)"
 [results/read_based/isolate_genotypes.tsv]="locus x run: depth ratio/copy call, site counts by class, syn/nonsyn per class, aa changes by region, fixed Mexico-vs-Peru candidates, verdict"
 [results/read_based/named_antigen_site_matrix.tsv]="named antigens (TSOL18, TSOL16, Tso31/-like, TSO45-type): site x run AF (MAPQ0/20), depth, class"
 [results/read_based/fig_variant_map_data.tsv]="plot-ready variant map of named antigens: locus, CDS/protein position, region, class, AF per run"
 [results/read_based/published_variant_read_support.tsv]="every difference of a T. solium published sequence vs WBPS at named-antigen contigs with read counts per run"
 [results/read_based/tsol16AB_distinguishing_positions.tsv]="positions distinguishing TSOL16A (AY147841/AY147843) from TSOL16B (AY147842) with per-base read counts"
 [results/read_based/published_variant_phasing.tsv]="within-fragment combinations of each published sequence's differences (TSO45, TSOL16B, TSOL16A gene)"
 [results/read_based/assembly_snv_read_check.tsv]="assembly-based isolate_variants_detail rows checked against reads"
 [results/read_based/psv_vs_depth.tsv]="intermediate-AF sites per kb vs CDS depth ratio (bins, Spearman)"
 [results/read_based/fragment_haplotypes.tsv]="locus x run: max distinct allele combinations within single fragments"
 [results/read_based/structural_family_loci.tsv]="zero-coverage blocks / reference junction at family loci: depth, clips, split reads, spanning pairs, other assemblies, classification"
 [results/read_based/tandem_junction_evidence.tsv]="TSOL18 / TSOL16 tandem-junction search (clips, SA, outward pairs, mate partners)"
 [results/read_based/variants_family_headlines.md]="number-first note for the team lead"
 [workflow/12_reads/README_variants_family.md]="methods, commands, parameters, classification rules, runtimes"
 [manifests/reads_family_bams.tsv]="family BAM manifest (from 30)"
 [data/reads/bam_family/family_regions.bed]="family BAM regions"
 [data/reads/variants/family/calling_regions.bed]="calling regions"
 [data/reads/variants/family/illumina_q0.bcftools.vcf.gz]="bcftools joint calls, Illumina, MAPQ>=0"
 [data/reads/variants/family/illumina_q20.bcftools.vcf.gz]="bcftools joint calls, Illumina, MAPQ>=20"
 [data/reads/variants/family/illumina_q0.freebayes.vcf.gz]="freebayes pooled-continuous, Illumina, MAPQ>=0"
 [data/reads/variants/family/illumina_q20.freebayes.vcf.gz]="freebayes pooled-continuous, Illumina, MAPQ>=20"
 [data/reads/variants/family/allruns_q0.mpileup_at_sites.vcf.gz]="bcftools mpileup AD at all sites, 7 runs, MAPQ>=0"
 [data/reads/variants/family/allruns_q20.mpileup_at_sites.vcf.gz]="bcftools mpileup AD at all sites, 7 runs, MAPQ>=20"
 [data/reads/variants/family/model_translation_check.tsv]="gene models used by the annotator and translation checks"
 [data/reads/variants/family/baselines_all_runs_bedcov.tsv]="BUSCO single-copy bedcov baselines, all 7 runs"
 [data/reads/variants/family/published_alignments.tsv]="published sequences aligned to named-antigen contigs"
 [data/reads/variants/family/validation_counts_vs_bcftools.tsv]="validation: own counts vs bcftools AD"
 [data/reads/variants/family/validation_counts_vs_samtools_mpileup.tsv]="validation: own counts vs samtools mpileup"
 [data/reads/variants/family/validation_codon_handcheck.tsv]="validation: hand-checked codons"
 [data/reads/variants/family/validation_freebayes_vs_bcftools.tsv]="validation: freebayes vs bcftools"
 [data/reads/variants/family/fragment_haplotype_windows.tsv.gz]="all fragment-combination windows"
 [data/reads/variants/family/logs/37_headline_tables.md]="number tables behind the headlines"
)
echo -e "path\tbytes\tmd5\tdescription" > $OUT
for p in $(printf '%s\n' "${!D[@]}" | sort); do
  if [ -f "$p" ]; then
    echo -e "$p\t$(stat -c %s "$p")\t$(md5sum "$p" | cut -d' ' -f1)\t${D[$p]}" >> $OUT
  else
    echo -e "$p\tMISSING\t\t${D[$p]}" >> $OUT
  fi
done
for r in SRR524725 SRR646564 SRR650708 SRR522868 SRR522869 SRR644531 SRR14668031; do
  for f in data/reads/bam_family/$r.family.bam data/reads/bam_family/$r.family.bam.bai; do
    echo -e "$f\t$(stat -c %s $f)\t$(md5sum $f | cut -d' ' -f1)\tpermanent family BAM ($r)" >> $OUT
  done
done
for f in workflow/12_reads/3[0-9]_*; do
  echo -e "$f\t$(stat -c %s $f)\t$(md5sum $f | cut -d' ' -f1)\tscript (agent C2)" >> $OUT
done
echo "wrote $OUT ($(($(wc -l < $OUT) - 1)) rows)"
