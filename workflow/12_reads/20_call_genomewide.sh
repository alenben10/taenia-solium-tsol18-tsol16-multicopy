#!/usr/bin/env bash
# 20_call_genomewide.sh  (agent C1)  -- joint genome-wide variant calling, three Illumina runs
#
# usage: bash workflow/12_reads/20_call_genomewide.sh make_chunks
#        bash workflow/12_reads/20_call_genomewide.sh run <lane> <nlanes>      # chunks i with i % nlanes == lane
#
# One call set (CS1) = SRR524725 (Mexico TsM, GA IIx 2x74), SRR646564 (Peru, HiSeq PE), SRR650708 (Peru,
# HiSeq mate-pair) jointly, all NUCLEAR contigs of data/reads/ref/tsol_wbps_mt.fa (the three WBPS mito contigs
# and the appended NC_004022.1 are excluded here and handled in 25_mito.sh).
#
# bcftools 1.24 mpileup parameters (all recorded in the VCF header as well):
#   -A            count anomalous pairs (paired but not "proper"). REQUIRED here: only 78.7 % (SRR524725) and
#                 39.9 % (SRR650708, mate-pair library) of reads are "properly paired" because the reference is
#                 fragmented (mates on other contigs) and RF mate pairs are never "proper"; the default would
#                 silently drop most of their reads. MAPQ >= 20 guards against misplaced reads instead.
#   -q 20         min mapping quality
#   -Q 20         min base quality (after BAQ)
#   BAQ           ON, bcftools default "partial" BAQ (applied in problematic regions only; no -B, no -D)
#   -d 1000       max reads per file per position (single-copy depth is 15-32x; 1000 only caps collapsed
#                 repeats at > 30x baseline, i.e. never inside the callable mask)
#   --ns UNMAP,SECONDARY,QCFAIL,DUP   (duplicates were marked by samtools markdup; excluded here)
#   -a FORMAT/AD,ADF,ADR,DP,SP + INFO/AD,ADF,ADR
#   indels        called (bcftools default indel model)
# bcftools call -m (multiallelic caller), default prior -P 1.1e-3, diploid (no ploidy file), -a GQ.
#   ALL SITES are written (no -v) so that per-sample depth is known at every position -> exact denominators.
# In parallel (tee) the RAW mpileup records with >= 2 high-quality non-reference reads summed over the three
# samples (INFO/AD[1] >= 2; covers the most frequent ALT allele) are kept: these carry allele counts at sites
# that the diploid caller calls 0/0 (low-frequency alleles in pooled material), used for the allele-balance
# distribution and allele-count-based pi / d_xy.
#
# Threads: each chunk is one mpileup (1 CPU) + call (~0.2 CPU) + view (~0.05 CPU) pipe, nice 10. Two lanes in
# parallel (agent C1 limit: 3 CPU threads).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
E="$ENVBIN"
REF="$REPO/data/reads/ref/tsol_wbps_mt.fa"
OUT="$REPO/data/reads/variants/genomewide/cs1"
LOG="$REPO/data/reads/variants/genomewide/logs"
mkdir -p "$OUT" "$LOG"
BAMS=("$REPO/data/reads/bam/SRR524725.bam" "$REPO/data/reads/bam/SRR646564.bam" "$REPO/data/reads/bam/SRR650708.bam")
MITO_RE='^(NC_004022\.1|pathogen_TSM_contig_02247|pathogen_TSM_contig_03534|pathogen_TSM_contig_03831)$'
CHUNK_MB=${CHUNK_MB:-8}

case "${1:-}" in
make_chunks)
  # contigs in .fai order, grouped into consecutive chunks of ~CHUNK_MB Mb; BED (0-based) per chunk
  rm -f "$OUT"/chunk_*.bed
  awk -v mb="$CHUNK_MB" -v re="$MITO_RE" -v out="$OUT" 'BEGIN{OFS="\t"; c=0; s=0}
      $1 ~ re {next}
      { f=sprintf("%s/chunk_%02d.bed", out, c); print $1, 0, $2 > f; s+=$2;
        if (s >= mb*1e6) { close(f); c++; s=0 } }' "$REF.fai"
  ls "$OUT"/chunk_*.bed | wc -l
  ;;
run)
  lane=$2; nl=$3
  for bed in "$OUT"/chunk_*.bed; do
    id=$(basename "$bed" .bed); i=$((10#${id#chunk_}))
    (( i % nl == lane )) || continue
    [[ -e "$OUT/$id.done" ]] && { echo "$id done"; continue; }
    t0=$(date +%s)
    fifo="$OUT/$id.fifo"; rm -f "$fifo"; mkfifo "$fifo"
    nice -n 10 "$E/bcftools" view -i 'INFO/AD[1]>=2' -Ob -o "$OUT/$id.rawalt.bcf" "$fifo" 2> "$LOG/$id.rawalt.log" &
    vpid=$!
    nice -n 10 "$E/bcftools" mpileup -f "$REF" -R "$bed" -A -q 20 -Q 20 -d 1000 \
        --ns UNMAP,SECONDARY,QCFAIL,DUP \
        -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,INFO/AD,INFO/ADF,INFO/ADR \
        -Ou "${BAMS[@]}" 2> "$LOG/$id.mpileup.log" \
      | tee "$fifo" \
      | nice -n 10 "$E/bcftools" call -m -a GQ -Ob -o "$OUT/$id.allsites.bcf" 2> "$LOG/$id.call.log"
    wait "$vpid"; rm -f "$fifo"
    "$E/bcftools" index -f "$OUT/$id.allsites.bcf"
    "$E/bcftools" index -f "$OUT/$id.rawalt.bcf"
    echo -e "$(date -Is)\t$id\tbp=$(awk '{s+=$3}END{print s}' "$bed")\tseconds=$(( $(date +%s) - t0 ))" >> "$LOG/20_call_runtime.tsv"
    touch "$OUT/$id.done"
  done
  ;;
*) echo "usage: $0 make_chunks | run <lane> <nlanes>"; exit 1;;
esac
