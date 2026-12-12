#!/usr/bin/env bash
# 25_mito.sh  (agent C1) -- mitochondrial reads re-mapped to NC_004022.1 alone, allele counts per position
#
# Why re-map: in agent A's BAMs mtDNA reads are split (MAPQ 0) between NC_004022.1 and the three WBPS contigs that
# are the assembled TsM mitogenome (contig_02247, 03534, 03831). Reads are therefore taken from all four contigs
# and re-mapped to NC_004022.1 ALONE.
#   * extraction: samtools view -F 0xF04 (mapped; not secondary/QC-fail/duplicate/supplementary) on the four mito
#     contigs, name-sorted, samtools fastq -> pairs with both mates present + singletons (mate elsewhere/absent)
#   * reads whose best hit in agent A's mapping was a NUCLEAR contig (incl. the NUMT candidate
#     scaffold_01048:15835-20377) are NOT taken: this removes most NUMT-derived reads; residual NUMT reads are
#     checked in 25_mito_analysis.py by comparing minor alleles with the NUMT sequence.
#   * bwa-mem2 mem (default scoring, 1 thread) to NC_004022.1 alone; pairs and singletons mapped separately, merged
#   * bcftools mpileup -A -q 20 -Q 20 -d 1000000 (partial BAQ on, as nuclear) -a AD,ADF,ADR,DP, no calling:
#     raw allele counts at every position -> 25_mito_analysis.py
# Circularity is ignored (reads spanning the arbitrary start/end are soft-clipped; affects the first/last ~100 bp).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
E="$ENVBIN"
M="$REPO/data/reads/variants/mito"
mkdir -p "$M/ref" "$M/bam" "$M/fq" "$M/pileup" "$M/logs"
REFM="$M/ref/NC_004022.1.fa"
if [[ ! -e "$M/ref/INDEX.done" ]]; then
  cp "$REPO/data/reads/ref/NC_004022.1.fa" "$REFM"
  nice -n 10 "$E/samtools" faidx "$REFM"
  nice -n 10 "$E/bwa-mem2" index "$REFM" > "$M/logs/bwa_index.log" 2>&1
  touch "$M/ref/INDEX.done"
fi
RUNS=${RUNS:-"SRR524725 SRR646564 SRR650708 SRR14668031 SRR522868 SRR522869 SRR644531"}
for RUN in $RUNS; do
  [[ -e "$M/bam/$RUN.done" ]] && { echo "$RUN done"; continue; }
  t0=$(date +%s)
  BAM="$REPO/data/reads/bam/$RUN.bam"
  PL=ILLUMINA; case $RUN in SRR522868|SRR522869|SRR644531) PL=LS454;; esac
  nice -n 10 "$E/samtools" view -u -F 0xF04 "$BAM" NC_004022.1 pathogen_TSM_contig_02247 pathogen_TSM_contig_03534 pathogen_TSM_contig_03831 \
    | nice -n 10 "$E/samtools" sort -n -u -m 1G -T "$M/fq/$RUN.tmp" - \
    | nice -n 10 "$E/samtools" fastq -1 "$M/fq/${RUN}_1.fq" -2 "$M/fq/${RUN}_2.fq" -s "$M/fq/${RUN}_s.fq" -0 "$M/fq/${RUN}_0.fq" - 2> "$M/logs/$RUN.fastq.log"
  cat "$M/fq/${RUN}_s.fq" "$M/fq/${RUN}_0.fq" > "$M/fq/${RUN}_se.fq"
  RG="@RG\tID:$RUN\tSM:$RUN\tLB:$RUN\tPL:$PL"
  parts=()
  if [[ -s "$M/fq/${RUN}_1.fq" ]]; then
    nice -n 10 "$E/bwa-mem2" mem -t 1 -R "$RG" "$REFM" "$M/fq/${RUN}_1.fq" "$M/fq/${RUN}_2.fq" 2> "$M/logs/$RUN.bwa_pe.log" \
      | nice -n 10 "$E/samtools" sort -m 1G -o "$M/bam/$RUN.pe.bam" -
    parts+=("$M/bam/$RUN.pe.bam")
  fi
  if [[ -s "$M/fq/${RUN}_se.fq" ]]; then
    nice -n 10 "$E/bwa-mem2" mem -t 1 -R "$RG" "$REFM" "$M/fq/${RUN}_se.fq" 2> "$M/logs/$RUN.bwa_se.log" \
      | nice -n 10 "$E/samtools" sort -m 1G -o "$M/bam/$RUN.se.bam" -
    parts+=("$M/bam/$RUN.se.bam")
  fi
  nice -n 10 "$E/samtools" merge -f -o "$M/bam/$RUN.bam" "${parts[@]}"
  nice -n 10 "$E/samtools" index "$M/bam/$RUN.bam"
  rm -f "${parts[@]}" "$M/fq/${RUN}"_*.fq
  nice -n 10 "$E/bcftools" mpileup -f "$REFM" -A -q 20 -Q 20 -d 1000000 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP \
      -Ob -o "$M/pileup/$RUN.raw.bcf" "$M/bam/$RUN.bam" 2> "$M/logs/$RUN.mpileup.log"
  nice -n 10 "$E/samtools" flagstat "$M/bam/$RUN.bam" > "$M/logs/$RUN.flagstat.txt"
  echo -e "$(date -Is)\t$RUN\tseconds=$(( $(date +%s) - t0 ))" >> "$M/logs/25_mito_runtime.tsv"
  touch "$M/bam/$RUN.done"
done
