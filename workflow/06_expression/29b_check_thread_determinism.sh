#!/usr/bin/env bash
# Fix-back B, item 3: does the HISAT2 thread count change the pass-1 junction counts?
# 29 of the 33 pass-1 libraries ran with `hisat2 -p 1`, 4 with `-p 2` (20_hisat2_pass1.sh chose by free CPU slots;
# column hisat2_threads of manifests/rnaseq_hisat2_runs.tsv).  HISAT2 learns splice sites on the fly while it
# aligns, so the alignment of a read can depend on which reads were aligned before it, i.e. on the order in which
# reads are distributed over threads.  This script re-aligns the first NPAIRS read pairs of one library twice, with
# exactly the pass-1 options and `-p 1` and `-p 2`, counts junctions of both BAMs with 22_junctions.py (the shared
# convention, >= 8-base anchors) and compares alignment records and junctions (29b_compare_thread_runs.py).
# CPU: the -p 1 run under `slots.py 1`, the -p 2 run under `slots.py 2` (each piped into a single-threaded
# `samtools sort`, which only starts writing after hisat2 has finished).
# Output: data/rnaseq/hisat2/thread_check/<run>.p{1,2}.{bam,summary.txt,cmd.txt,junctions.tsv.gz,fragstats.tsv}
#         results/expression/splice_evidence/check_thread_determinism.tsv (+ _junctions.tsv: every differing junction)
# Usage: 29b_check_thread_determinism.sh [RUN [NPAIRS]]      (default SRR28957005 300000)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin; export PATH="$ENVBIN:$PATH"
RUN="${1:-SRR28957005}"; NPAIRS="${2:-300000}"
IDX="$ROOT/data/antigen_family/rnaseq/idx/tsol_wbps"
OUT="$ROOT/data/rnaseq/hisat2/thread_check"; mkdir -p "$OUT"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
MAN="$ROOT/manifests/rnaseq_samples.tsv"
fq="$ROOT/data/rnaseq/fastq/$RUN"
lt=$(python3 -c "import pandas as pd; d=pd.read_csv('$MAN',sep='\t').set_index('run'); print(d.loc['$RUN','salmon_libtype'])")
strand=""; [[ "$lt" == ISR ]] && strand="--rna-strandness RF"
for p in 1 2; do
  b="$OUT/$RUN.p$p"
  [[ -e "$b.done" ]] && { echo "skip p$p (done)"; continue; }
  cmd="hisat2 -p $p -x $IDX -1 $fq/${RUN}_1.fastq.gz -2 $fq/${RUN}_2.fastq.gz -u $NPAIRS --max-intronlen 20000 --no-unal $strand --novel-splicesite-outfile $b.novel_ss.tsv --new-summary --summary-file $b.summary.txt"
  echo "$cmd | samtools sort -m 1000M -T $b.sorttmp -o $b.bam -" | sed "s#$ROOT/##g" > "$b.cmd.txt"
  $SLOTS $p --tag "B_threadcheck_p$p" -- bash -c "set -euo pipefail
    $cmd 2> $b.hisat2.log | samtools sort -m 1000M -T $b.sorttmp -o $b.bam -
    samtools index $b.bam
    $ENVBIN/python3 -I $ROOT/workflow/06_expression/22_junctions.py $b.bam ${RUN}_p$p $b"
  date -Is > "$b.done"
done
$SLOTS 1 --tag B_threadcheck_compare -- "$ENVBIN/python3" -I "$ROOT/workflow/06_expression/29b_compare_thread_runs.py" \
  "$ROOT" "$RUN" "$NPAIRS"
