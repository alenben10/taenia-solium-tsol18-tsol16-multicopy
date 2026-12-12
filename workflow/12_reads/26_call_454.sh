#!/usr/bin/env bash
# 26_call_454.sh (agent C1) -- second call set (CS2): the three 454 runs as separate low-depth samples, together
# with the three Illumina runs, genotyped ONLY at the SNV sites discovered in CS1 (allele presence; no discovery).
#
# usage: bash workflow/12_reads/26_call_454.sh
# input: data/reads/variants/genomewide/cs2/sites.tsv.gz (+ .tbi): CHROM POS REF,ALT of every CS1 SNV record
#        with QUAL >= 20 inside the static mask (22_masks.py; written by 23_diversity.py --cs2-sites)
# bcftools mpileup -R sites (index jumps to each site) -A -q 20 -Q 20 -d 1000 -I (no indels) partial BAQ,
#   -a FORMAT/AD,ADF,ADR,DP; samples SRR524725 SRR646564 SRR650708 SRR522868 SRR522869 SRR644531
# bcftools call -m -C alleles -T sites (alleles constrained to the CS1 alleles), diploid model, -a GQ.
# The diploid genotypes of 2-10x 454 samples are NOT used; only their allele counts (AD/ADF/ADR).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
E="$ENVBIN"
REF="$REPO/data/reads/ref/tsol_wbps_mt.fa"
O="$REPO/data/reads/variants/genomewide/cs2"
C1="$REPO/data/reads/variants/genomewide/cs1"
LOG="$REPO/data/reads/variants/genomewide/logs"
B="$REPO/data/reads/bam"
BAMS=("$B/SRR524725.bam" "$B/SRR646564.bam" "$B/SRR650708.bam" "$B/SRR522868.bam" "$B/SRR522869.bam" "$B/SRR644531.bam")
mkdir -p "$O"
[[ -e "$O/cs2.done" ]] && { echo "cs2 done"; exit 0; }
t0=$(date +%s)
# 11,057 sites only -> -R (index jumps to each site) instead of streaming the whole genome
nice -n 10 "$E/bcftools" mpileup -f "$REF" -R "$O/sites.tsv.gz" -A -q 20 -Q 20 -d 1000 -I \
    --ns UNMAP,SECONDARY,QCFAIL,DUP -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP -Ou "${BAMS[@]}" 2> "$LOG/cs2.mpileup.log" \
  | nice -n 10 "$E/bcftools" call -m -C alleles -T "$O/sites.tsv.gz" -a GQ -Ob -o "$O/cs2.bcf" 2> "$LOG/cs2.call.log"
"$E/bcftools" index -f "$O/cs2.bcf"
echo -e "$(date -Is)\tcs2\tseconds=$(( $(date +%s) - t0 ))" >> "$LOG/26_call454_runtime.tsv"
touch "$O/cs2.done"
