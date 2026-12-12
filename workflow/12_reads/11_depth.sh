#!/usr/bin/env bash
# 11_depth.sh <RUN> [<RUN> ...]   (agent B)
#
# Per-base depth for one BAM of agent A, in three MAPQ modes, with mosdepth (1 thread, nice 10):
#   q0  : all alignments              (-Q 0)   -> "depth_all"
#   q1  : MAPQ >= 1                   (-Q 1)   -> used only for frac_mapq0 = 1 - depth(q1)/depth(q0)
#   q20 : MAPQ >= 20 ("unique-only")  (-Q 20)  -> "depth_unique"
# Read filter (all modes): mosdepth -F 1796 = drop unmapped(4), secondary(256), QC-fail(512) and
# duplicate(1024; marked by samtools markdup in agent A's BAMs). Supplementary alignments (2048) are
# KEPT (they cover the clipped part of a split read, so each read base is counted once).
# bwa-mem2 was run without -a, so there are no secondary alignments; a multi-mapping read has ONE
# primary placement, chosen at random among equally good hits, with MAPQ 0.
# A fourth pass q0dup (-Q 0 -F 772) keeps duplicate-marked reads (added by agent B2; see below).
# Overlapping mates of a pair are counted once (mosdepth default; --fast-mode NOT used).
# Per-base output (bedGraph-like runs) is converted to a uint32 numpy array in the concatenated
# coordinate system of data/reads/targets/genome_offsets.tsv (11_perbase_to_npy.py) and the
# .per-base.bed.gz is then deleted (the .npy holds the same numbers; the sums are checked).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
ENVB="$ENVBIN"
export PATH="$ENVB:$PATH"
LOG="$REPO/data/reads/logs"
for RUN in "$@"; do
  BAM="$REPO/data/reads/bam/$RUN.bam"
  [[ -e "$REPO/data/reads/bam/$RUN.done" ]] || { echo "$RUN: BAM not complete (.done missing)"; continue; }
  OUT="$REPO/data/reads/depth/$RUN"; mkdir -p "$OUT"
  # q0dup (agent B2): all alignments WITH duplicate-marked reads kept (-F 772 = unmapped, secondary,
  # QC-fail only). Used to quantify how much duplicate removal depresses depth in high-copy regions
  # (single-end 454 reads: a "duplicate" = same 5' position and strand, so independent reads from
  # collapsed copies are increasingly marked as duplicates as depth rises).
  for Q in 0 1 20 0dup; do
    P="$OUT/q$Q"
    if [[ -s "$P.depth.npy" && -e "$P.npy.done" ]]; then echo "$RUN q$Q done"; continue; fi
    t0=$(date +%s)
    if [[ ! -e "$P.mosdepth.done" ]]; then
      if [[ $Q == 0dup ]]; then FL=772; QQ=0; else FL=1796; QQ=$Q; fi
      nice -n 10 mosdepth -t 0 -F "$FL" -Q "$QQ" "$P" "$BAM"
      touch "$P.mosdepth.done"
    fi
    nice -n 10 "$ENVB/python" "$REPO/workflow/12_reads/11_perbase_to_npy.py" "$P.per-base.bed.gz" "$P.depth.npy"
    touch "$P.npy.done"
    rm -f "$P.per-base.bed.gz" "$P.per-base.bed.gz.csi"
    echo -e "$(date -Is)\t$RUN\tq$Q\tseconds=$(( $(date +%s) - t0 ))" | tee -a "$LOG/11_depth_runtime.tsv"
  done
done
