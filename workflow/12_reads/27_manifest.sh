#!/usr/bin/env bash
# 27_manifest.sh (agent C1) -- md5 manifest of the genome-wide variant / identity / mito outputs
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO"
OUT=manifests/reads_variants_genomewide_outputs.tsv
desc() {
  case "$1" in
    data/reads/variants/genomewide/cs1/*.allsites.bcf) echo "CS1 all-sites joint call (SRR524725, SRR646564, SRR650708), one contig chunk; bcftools mpileup|call -m";;
    data/reads/variants/genomewide/cs1/*.rawalt.bcf) echo "CS1 raw mpileup records with >=2 non-reference reads (allele counts), one chunk";;
    data/reads/variants/genomewide/cs1/*.bed) echo "contig chunk definition (BED) used by 20_call_genomewide.sh";;
    data/reads/variants/genomewide/cs2/cs2.bcf) echo "CS2: 3 Illumina + 3 454 runs genotyped at 11,057 CS1 SNV sites (allele counts; -C alleles)";;
    data/reads/variants/genomewide/cs2/sites.tsv.gz) echo "CS2 site list (CS1 SNVs QUAL>=20 in static mask)";;
    data/reads/variants/genomewide/callable_*.bed.gz) echo "callable mask (BED, 0-based) used for denominators";;
    data/reads/variants/genomewide/masks/*) echo "per-base mask / class array (numpy, concatenated coordinates of data/reads/targets/genome_offsets.tsv); 22_masks.py";;
    data/reads/variants/genomewide/tables/dp_cs1.npy) echo "per-sample mpileup FORMAT/DP at every position (uint16, 3 x G)";;
    data/reads/variants/genomewide/tables/genotypes_snv_all.tsv.gz) echo "all CS1 SNV records with per-sample class and flags";;
    data/reads/variants/genomewide/tables/genotypes_snv_callable.tsv.gz) echo "CS1 SNV records passing site filters with >=1 callable sample";;
    data/reads/variants/genomewide/tables/indels_callable.tsv.gz) echo "CS1 indels QUAL>=30 with per-sample class";;
    data/reads/variants/genomewide/tables/error_rate_estimate.tsv) echo "per-run high-quality mismatch rate (3 contigs)";;
    data/reads/variants/genomewide/tables/*.variants.tsv.gz) echo "CS1 variant records of one chunk (bcftools query)";;
    data/reads/variants/genomewide/tables/*.rawalt.tsv.gz) echo "raw allele counts of one chunk (bcftools query)";;
    data/reads/variants/identity/*.paf.gz) echo "minimap2 asm5 alignment of an assembly to WBPS19 (cs tags)";;
    data/reads/variants/identity/identity_sites.tsv.gz) echo "identity-test sites: run alleles, 454 counts, assembly bases";;
    data/reads/variants/mito/bam/*.bam) echo "mito reads re-mapped to NC_004022.1 alone";;
    data/reads/variants/mito/pileup/*.raw.bcf) echo "raw mpileup allele counts vs NC_004022.1";;
    data/reads/variants/mito/consensus_*.fa) echo "SNV-only mito consensus in NC_004022.1 coordinates";;
    data/reads/variants/mito/published/*) echo "published T. solium mito sequences / records (NCBI E-utilities via curl)";;
    results/read_based/*) echo "result table / note (see README_variants_genomewide.md)";;
    workflow/12_reads/*) echo "script / documentation (agent C1)";;
    *) echo "";;
  esac
}
{
  echo -e "path\tmd5\tbytes\tdescription"
  for f in workflow/12_reads/2[0-7]_* workflow/12_reads/README_variants_genomewide.md \
           results/read_based/{variant_filter_cascade,callable_genome,diversity_genomewide,fig_allele_balance_data,fig_het_vs_depth_data,allele_fraction_replication,sample_identity,mito_variants,mito_pairwise,mito_summary}.tsv \
           results/read_based/{sample_identity_notes,variants_genomewide_headlines}.md \
           data/reads/variants/genomewide/cs1/chunk_* data/reads/variants/genomewide/cs2/{cs2.bcf,sites.tsv.gz} \
           data/reads/variants/genomewide/callable_*.bed.gz data/reads/variants/genomewide/masks/* \
           data/reads/variants/genomewide/tables/* data/reads/variants/identity/*.paf.gz \
           data/reads/variants/identity/identity_sites.tsv.gz data/reads/variants/mito/bam/*.bam \
           data/reads/variants/mito/pileup/*.raw.bcf data/reads/variants/mito/consensus_*.fa data/reads/variants/mito/published/*; do
    [[ -f "$f" ]] || continue
    case "$f" in *.done|*.csi|*.tbi|*.bai|*.fifo) continue;; esac
    echo -e "$f\t$(md5sum "$f" | cut -d' ' -f1)\t$(stat -c %s "$f")\t$(desc "$f")"
  done
} > "$OUT"
wc -l "$OUT"
