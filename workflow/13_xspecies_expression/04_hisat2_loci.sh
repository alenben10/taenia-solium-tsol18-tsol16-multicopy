#!/usr/bin/env bash
# Module 13, step 4 (locus-level evidence, tmul/egra/emul only): HISAT2 alignment of the first
# 10,000,000 read pairs of each run (the FASTQ kept by step 3) to the species' WBPS19 genome
# (index of step 1, no annotation), --max-intronlen 20000 --no-unal, as in
# workflow/10_antigen_family/07_rnaseq_align.sh. Per run it keeps:
#   - hisat2 summary, genome-mapped fragment count (primary mapped R1 + primary mapped R2 whose mate is
#     unmapped; the module-10 denominator), idxstats
#   - the GENOME-WIDE coordinate-sorted BAM + index (<run>.genome.bam), so that any locus (e.g. a revised
#     family-locus list) can be counted by step 6 without re-alignment (fix-back C wave 2; until then only a
#     BAM of the OAF loci +- 2 kb was kept and the genome-wide BAM was deleted).
# The BAM is written to a temporary name and renamed when complete; <run>.genome.done marks completion.
# Threads: hisat2 -p 2 + samtools sort -> slots.py 2. Idempotent. Usage: 04_hisat2_loci.sh RUN [RUN ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
D="$ROOT/data/xspecies_expression"; FQ="$D/fastq"; H="$D/hisat2"; mkdir -p "$H"
NPAIRS="${NPAIRS:-10000000}"; T=2
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
RUNS_TXT="$ROOT/workflow/13_xspecies_expression/runs.txt"

for r in "$@"; do
  tag=$(awk -v r="$r" '$1==r{print $2}' "$RUNS_TXT")
  [[ "$tag" == hmic ]] && { echo "[$r] hmic: no OAF loci, skipped"; continue; }
  [[ -f "$H/$r.genome.done" ]] && { echo "[$r] done"; continue; }
  [[ -f "$FQ/$r/.ready" ]] || { echo "[$r] FASTQ not ready" >&2; continue; }
  idx="$D/index/hisat2_$tag/genome"; out="$H/$r.genome.bam"
  # the kept FASTQ is exactly the first NPAIRS pairs of the run (step 3; checked here via the provenance file)
  kept=$(awk -F'\t' '$1=="pairs_kept_on_disk"{print $2}' "$FQ/$r/.provenance.tsv" | tail -1)
  [[ "$kept" == "$NPAIRS" ]] || { echo "[$r] kept FASTQ holds $kept pairs, not $NPAIRS" >&2; continue; }
  rm -f "$out" "$out.bai" "$out.tmp.bam" "$H/$r".sorttmp*
  $SLOTS $T --tag "hisat2_$r" -- bash -c '
    set -euo pipefail
    idx=$1; fq=$2; pre=$3; out=$4; run=$5; tag=$6; np=$7
    hisat2 -p 2 -x "$idx" -1 "${fq}_1.fastq.gz" -2 "${fq}_2.fastq.gz" \
      --no-unal --max-intronlen 20000 --new-summary --summary-file "$pre.hisat2.txt" 2> "$pre.hisat2.log" \
      | samtools sort -@ 1 -m 1500M -T "$pre.sorttmp" -o "$out.tmp.bam" -
    samtools index -@ 1 "$out.tmp.bam"
    a=$(samtools view -@ 1 -c -F 0x904 -f 0x40 "$out.tmp.bam"); b=$(samtools view -@ 1 -c -F 0x904 -f 0x88 "$out.tmp.bam")
    printf "run\tspecies_tag\tinput_pairs\tgenome_mapped_fragments\n%s\t%s\t%s\t%s\n" "$run" "$tag" "$np" "$((a+b))" > "$pre.mapped_fragments.tsv"
    samtools idxstats "$out.tmp.bam" > "$pre.idxstats"
    mv "$out.tmp.bam" "$out"; mv "$out.tmp.bam.bai" "$out.bai"' \
    _ "$idx" "$FQ/$r/$r" "$H/$r" "$out" "$r" "$tag" "$NPAIRS"
  touch "$H/$r.genome.done"; echo "[$r] hisat2 done $(date +%T)"
done
