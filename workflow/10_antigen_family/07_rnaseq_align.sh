#!/usr/bin/env bash
# Splice-aware alignment of egg (and, as negative contrast, cyst) RNA-seq libraries to the
# WBPS19 T. solium genome with HISAT2 (unstranded; BGISEQ/Illumina PE). Only aligned reads kept.
# Usage: 07_rnaseq_align.sh [THREADS] [RUN ...]
# Default runs: 2 egg libraries (GSE175668, full depth) + 3 cyst libraries (non-cultured cyst,
# scolex, vesicular bladder wall; the module-06 contrast set) subsampled to the first
# CYST_PAIRS (default 8,000,000) read pairs - enough for a negative contrast on a CPU-shared host.
# A lock file prevents two invocations from aligning the same run.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/adhesome-antigen/bin; export PATH="$ENVBIN:$PATH"
T="${1:-4}"; shift || true
RUNS=("$@"); [[ ${#RUNS[@]} -gt 0 ]] || RUNS=(SRR14668032 SRR14668033 SRR32203151 SRR28956998 SRR28957002)
CYST_PAIRS="${CYST_PAIRS:-8000000}"
R="$ROOT/data/antigen_family/rnaseq"; IDX="$R/idx/tsol_wbps"; G="$ROOT/data/antigen_family/genomes_tsol/tsol_wbps.fa"
[[ -f "$IDX.1.ht2" ]] || hisat2-build -p "$T" "$G" "$IDX" > "$R/idx/tsol_wbps.build.log" 2>&1
finalize() {  # index + counts for a finished BAM
  local r=$1 out="$R/$1.tsol_wbps.bam"
  samtools index "$out"; samtools idxstats "$out" > "$R/$r.tsol_wbps.idxstats"
  # parasite-mapped fragments: primary mapped R1 + primary mapped R2 whose mate is unmapped
  local a b; a=$(samtools view -c -F 0x904 -f 0x40 "$out"); b=$(samtools view -c -F 0x904 -f 0x88 "$out")
  echo -e "run\tparasite_mapped_fragments\tinput_pairs_note\n$r\t$((a+b))\t$(cat "$R/$r.input_note" 2>/dev/null || echo full)" > "$R/$r.tsol_wbps.mapped_fragments.tsv"
}
for r in "${RUNS[@]}"; do
  out="$R/$r.tsol_wbps.bam"
  [[ -s "$out.bai" ]] && { echo "done $r"; continue; }
  [[ -e "$R/$r.lock" ]] && { echo "locked $r"; continue; }
  if [[ -s "$out" && -s "$R/$r.tsol_wbps.hisat2.txt" ]]; then finalize "$r"; continue; fi
  touch "$R/$r.lock"
  fq="$ROOT/data/rnaseq/fastq/$r"
  if [[ "$r" == SRR1466803[23] ]]; then
    in1="$fq/${r}_1.fastq.gz"; in2="$fq/${r}_2.fastq.gz"; echo full > "$R/$r.input_note"
  else
    n=$((CYST_PAIRS * 4)); in1="$R/tmp_${r}_1.fq"; in2="$R/tmp_${r}_2.fq"
    (zcat "$fq/${r}_1.fastq.gz" | head -n $n > "$in1") || true; (zcat "$fq/${r}_2.fastq.gz" | head -n $n > "$in2") || true
    echo "first_${CYST_PAIRS}_pairs" > "$R/$r.input_note"
  fi
  hisat2 -p "$T" -x "$IDX" -1 "$in1" -2 "$in2" --no-unal --max-intronlen 20000 \
     --new-summary --summary-file "$R/$r.tsol_wbps.hisat2.txt" 2> "$R/$r.tsol_wbps.hisat2.log" \
   | samtools sort -@ 2 -m 1500M -o "$out" -
  finalize "$r"; rm -f "$R/$r.lock" "$R/tmp_${r}_1.fq" "$R/tmp_${r}_2.fq"
  echo "finished $r $(date)"
done
