#!/usr/bin/env bash
# Brief A, step 11: genomic-DNA control for the egg-background calibration.
# SRR14668031 (GSE175668, same study and same Zambian carrier as the egg libraries) is a genomic-DNA library
# (MiSeq PE251; excluded from RNA-seq). Its (adapter-trimmed) reads are cut to their first 100 nt (= egg read length, BGISEQ PE100)
# and aligned with HISAT2 exactly as the egg/cyst BAMs of workflow/10_antigen_family/07_rnaseq_align.sh
# (same index, --no-unal --max-intronlen 20000, splicing allowed). The result tells what pure genomic DNA looks
# like under the same pipeline: exon/intron/intergenic densities, evenness of window counts and the rate of
# (false) spliced alignments. Input FASTQs are read-only (data/reads/raw, produced by another work package).
# Output: data/rnaseq/egg_calibration/gdna/SRR14668031.tsol_wbps.bam(+.bai), then step 10 on it (label gdna_control).
# Usage: 11_gdna_control_align.sh   (run through slots.py 2)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$(cd "$HERE/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
IN="$ROOT/data/reads/raw"; TRIM="$ROOT/data/reads/trimmed"; O="$ROOT/data/rnaseq/egg_calibration/gdna"; mkdir -p "$O"
IDX="$ROOT/data/antigen_family/rnaseq/idx/tsol_wbps"; r=SRR14668031; T="${THREADS:-2}"
B="$O/$r.tsol_wbps.bam"
if [[ ! -s "$B.bai" ]]; then
  # the raw FASTQs of data/reads/raw are transient (deleted by their owner after trimming); use the adapter-trimmed
  # pairs of data/reads/trimmed (fastp, written by the genome-reads work package) when the raw files are gone
  if [[ -s "$IN/${r}_1.fastq" && -s "$IN/${r}_2.fastq" ]]; then i1="$IN/${r}_1.fastq"; i2="$IN/${r}_2.fastq"; src=raw
  else i1="$TRIM/${r}_1.fastq.gz"; i2="$TRIM/${r}_2.fastq.gz"; src=trimmed; fi
  [[ -s "$i1" && -s "$i2" ]] || { echo "missing gDNA FASTQ for $r"; exit 1; }
  echo "input: $src $i1 $i2" > "$O/input_note.txt"; md5sum "$i1" "$i2" >> "$O/input_note.txt"
  seqkit subseq -r 1:100 "$i1" > "$O/r1.fq"
  seqkit subseq -r 1:100 "$i2" > "$O/r2.fq"
  hisat2 -p "$T" -x "$IDX" -1 "$O/r1.fq" -2 "$O/r2.fq" --no-unal --max-intronlen 20000 \
    --new-summary --summary-file "$O/$r.tsol_wbps.hisat2.txt" 2> "$O/$r.tsol_wbps.hisat2.log" \
    | samtools sort -@ 1 -m 1500M -o "$B" -
  samtools index "$B"; rm -f "$O/r1.fq" "$O/r2.fq"
fi
python3 -I "$HERE/10_egg_extract_fragments.py" "$B" gdna_control "$ROOT/data/rnaseq/egg_calibration"
