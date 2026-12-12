#!/usr/bin/env bash
# 14_validation_spikein.sh <RUN> [<RUN> ...]   (agent B)
#
# In-silico collapse spike-in. For each pair in data/reads/targets/spikein/pairs.tsv (14_validation_pairs.py)
# copy B has been replaced by N in ref_masked.fa. Here, for one run:
#   1. names of all non-duplicate reads whose alignment overlaps copy A or copy B (+-1 kb), from the
#      original BAM (samtools view -F 0x400, regions.bed padded);
#   2. every primary record of those read names (both mates, incl. unmapped mates) is pulled from the
#      original BAM (samtools view -N, -F 0x900), collated and written as FASTQ;
#   3. re-mapped to the masked reference with the SAME mapper and parameters as agent A
#      (bwa-mem2 mem default scoring, read group; 03_qc_map.sh), 1 thread; fixmate/sort;
#   4. mosdepth (-F 1796, -Q 0 and -Q 20, overlapping mates counted once) over copy A.
# Unmapped reads of the original BAM are NOT re-mapped: masking copy B only removes sequence, so a
# read that had no acceptable hit before cannot gain one; reads placed elsewhere keep their best hit.
# Depth before masking comes from the genome-wide arrays (11_depth.sh); 14_validation_summary.py
# compares the two.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"
export PATH="$ENVB:$PATH"
SP="$REPO/data/reads/targets/spikein"
[[ -e "$SP/INDEX.done" ]] || { echo "masked reference not indexed (run 14_validation_pairs.py)"; exit 1; }
for RUN in "$@"; do
  BAM="$REPO/data/reads/bam/$RUN.bam"
  [[ -e "$REPO/data/reads/bam/$RUN.done" ]] || { echo "$RUN: BAM not complete"; continue; }
  O="$REPO/data/reads/depth/$RUN/spikein"; mkdir -p "$O"
  [[ -e "$O/DONE" ]] && { echo "$RUN spike-in done"; continue; }
  t0=$(date +%s)
  awk 'BEGIN{OFS="\t"}{s=$2-1000; if(s<0)s=0; print $1,s,$3+1000}' "$SP/regions.bed" > "$O/regions_pad.bed"
  nice -n 10 samtools view -F 0x400 -L "$O/regions_pad.bed" "$BAM" | cut -f1 | sort -u > "$O/names.txt"
  echo "$RUN: $(wc -l < "$O/names.txt") read names"
  nice -n 10 samtools view -u -F 0x900 -N "$O/names.txt" "$BAM" \
    | nice -n 10 samtools collate -u -O -T "$O/collate" - \
    | nice -n 10 samtools fastq -n -1 "$O/r1.fq.gz" -2 "$O/r2.fq.gz" -s "$O/single.fq.gz" -0 "$O/se.fq.gz" - 2> "$O/fastq.log"
  # (B2) single-end 454 runs: their reads carry neither READ1 nor READ2 flags and are written to se.fq.gz
  PL=ILLUMINA; grep -qw "$RUN" <<< "SRR644531 SRR522868 SRR522869" && PL=LS454
  RG="@RG\tID:$RUN\tSM:$RUN\tLB:$RUN\tPL:$PL"
  nonempty() { [[ -s "$1" ]] && [[ $(zcat "$1" | head -c 1 | wc -c) -gt 0 ]]; }
  for REFSET in masked origref; do
    if [[ $REFSET == masked ]]; then REF="$SP/ref_masked.fa"; OUTB="$O/remap.bam"; L="$O/bwa.log"
    else REF="$REPO/data/reads/ref/tsol_wbps_mt.fa"; OUTB="$O/remap_origref.bam"; L="$O/bwa_orig.log"; fi
    parts=()
    if nonempty "$O/r1.fq.gz"; then
      nice -n 10 bwa-mem2 mem -t 1 -R "$RG" "$REF" "$O/r1.fq.gz" "$O/r2.fq.gz" 2> "$L" \
        | nice -n 10 samtools fixmate -m -u - - \
        | nice -n 10 samtools sort -m 1000M -T "$O/sort_pe" -o "$O/part_pe.bam" -
      parts+=("$O/part_pe.bam")
    fi
    for SF in single se; do
      if nonempty "$O/$SF.fq.gz"; then
        nice -n 10 bwa-mem2 mem -t 1 -R "$RG" "$REF" "$O/$SF.fq.gz" 2>> "$L" \
          | nice -n 10 samtools sort -m 1000M -T "$O/sort_$SF" -o "$O/part_$SF.bam" -
        parts+=("$O/part_$SF.bam")
      fi
    done
    if [[ ${#parts[@]} -gt 1 ]]; then nice -n 10 samtools merge -f -o "$OUTB" "${parts[@]}"; else mv "${parts[0]}" "$OUTB"; fi
    nice -n 10 samtools index "$OUTB"
    rm -f "$O"/part_*.bam
  done
  for Q in 0 20; do
    nice -n 10 mosdepth -n -F 1796 -Q $Q --by "$SP/regions.bed" "$O/masked_q$Q" "$O/remap.bam"
    nice -n 10 mosdepth -n -F 1796 -Q $Q --by "$SP/regions.bed" "$O/origref_q$Q" "$O/remap_origref.bam"
  done
  rm -f "$O/r1.fq.gz" "$O/r2.fq.gz" "$O/single.fq.gz" "$O/se.fq.gz" "$O/remap_single.bam"
  touch "$O/DONE"
  echo -e "$(date -Is)\t$RUN\tspikein\tseconds=$(( $(date +%s) - t0 ))" | tee -a "$REPO/data/reads/logs/11_depth_runtime.tsv"
done
