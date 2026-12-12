#!/usr/bin/env bash
# 31: variant calling at the antigen-family loci (agent C2).  1 thread, nice 10.
#
# Regions (data/reads/variants/family/calling_regions.bed): every tsol_wbps OAF locus (71 rows of
# family_loci.tsv) and oncA-like gene (20 = current list + depth-target list) +- 2 kb (clipped at
# contig ends), plus whole contigs 01408 (TSOL18), 02541 (TSOL16), 00794 (Tso31/TSO45 array) and
# 01377 (TSO45-type L047); written by 31_regions.py.
#
# A. bcftools, joint over the three Illumina runs, twice (MAPQ >= 0 and MAPQ >= 20):
#    mpileup -A (keep non-proper pairs: the reference is fragmented and SRR650708 is a mate-pair library;
#    the default would drop 21-60 % of pairs), -B (no BAQ: raw base qualities), -Q 20, -q 0|20,
#    --ns UNMAP,SECONDARY,QCFAIL,DUP (duplicates excluded), -d 1000000 (no depth cap),
#    -L 1000000 (indel calling not skipped at collapsed loci; default 250 would skip TSOL18),
#    -a FORMAT/AD,ADF,ADR,DP,SP,INFO/AD; overlapping mates counted once (bcftools default).
#    call -m -v -a GQ (multiallelic caller, default prior, diploid model; the diploid GT is NOT used
#    where depth says the locus is collapsed - see 32).  norm -m -any (split multiallelics, left-align).
# B. freebayes 1.3.10, pooled-continuous, over ALL calling regions, joint over the Illumina runs (second
#    caller: cross-check of bcftools AND added sensitivity for low-AF PSVs that the diploid model misses;
#    the site set used downstream is the union of both callers):
#    --pooled-continuous -F 0.10 -C 3 -q 20 -m 0|20 --haplotype-length -1 (no clumping into MNP/complex
#    haplotypes), duplicates excluded (freebayes default), no coverage limit; atomised with bcftools norm.
# C. bcftools mpileup at the union of called sites (-T), all 7 runs, MAPQ 0 and 20, same flags:
#    allele counts for the 454 and Zambian runs (cross-check of the pysam counts made in 32).
set -euo pipefail
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN); before the cd
cd "$(dirname "$0")/../.."
E="$ENVBIN"
REF=data/reads/ref/tsol_wbps_mt.fa
OUT=data/reads/variants/family
FB=data/reads/bam_family
mkdir -p $OUT/logs
LOG=$OUT/logs/31_runtime.tsv
echo -e "step\tseconds" > $LOG
t() { local s=$(date +%s); "$@"; echo -e "${STEP}\t$(( $(date +%s) - s ))" >> $LOG; }

STEP=regions t nice -n 10 $E/python -I workflow/12_reads/31_regions.py

ILL="$FB/SRR524725.family.bam $FB/SRR646564.family.bam $FB/SRR650708.family.bam"
ALL="$ILL $FB/SRR522868.family.bam $FB/SRR522869.family.bam $FB/SRR644531.family.bam $FB/SRR14668031.family.bam"
ANN="FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,INFO/AD"

for Q in 0 20; do
  STEP=bcftools_q$Q t bash -c "nice -n 10 $E/bcftools mpileup -f $REF -R $OUT/calling_regions.bed -A -B -Q 20 -q $Q \
      --ns UNMAP,SECONDARY,QCFAIL,DUP -d 1000000 -L 1000000 -a $ANN -Ou $ILL 2> $OUT/logs/mpileup_q$Q.err \
    | nice -n 10 $E/bcftools call -m -v -a GQ -Ou 2> $OUT/logs/call_q$Q.err \
    | nice -n 10 $E/bcftools norm -f $REF -m -any -Oz -o $OUT/illumina_q$Q.bcftools.vcf.gz 2> $OUT/logs/norm_q$Q.err"
  $E/bcftools index -f -t $OUT/illumina_q$Q.bcftools.vcf.gz
done

# freebayes over all calling regions
for Q in 0 20; do
  STEP=freebayes_q$Q t bash -c "nice -n 10 $E/freebayes -f $REF -t $OUT/calling_regions.bed --pooled-continuous \
      -F 0.10 -C 3 -q 20 -m $Q --haplotype-length -1 $ILL 2> $OUT/logs/freebayes_q$Q.err \
    | $E/bcftools norm -f $REF -a -m -any -Ou 2>> $OUT/logs/freebayes_q$Q.err \
    | $E/bcftools norm -f $REF -m -any -Oz -o $OUT/illumina_q$Q.freebayes.vcf.gz 2>> $OUT/logs/freebayes_q$Q.err"
  $E/bcftools index -f -t $OUT/illumina_q$Q.freebayes.vcf.gz
done

# union of sites (both callers, both MAPQ modes) -> targets for the all-run count pass
( for f in $OUT/illumina_q0.bcftools.vcf.gz $OUT/illumina_q20.bcftools.vcf.gz $OUT/illumina_q0.freebayes.vcf.gz $OUT/illumina_q20.freebayes.vcf.gz; do \
  $E/bcftools query -f '%CHROM\t%POS\n' $f; done ) | sort -k1,1 -k2,2n -u > $OUT/called_sites.tsv
for Q in 0 20; do
  STEP=allruns_counts_q$Q t bash -c "nice -n 10 $E/bcftools mpileup -f $REF -T $OUT/called_sites.tsv -A -B -Q 20 -q $Q \
      --ns UNMAP,SECONDARY,QCFAIL,DUP -d 1000000 -L 1000000 -a $ANN -Oz -o $OUT/allruns_q$Q.mpileup_at_sites.vcf.gz \
      $ALL 2> $OUT/logs/allruns_q$Q.err"
  $E/bcftools index -f -t $OUT/allruns_q$Q.mpileup_at_sites.vcf.gz
done
echo done
