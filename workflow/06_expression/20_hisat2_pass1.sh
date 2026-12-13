#!/usr/bin/env bash
# Brief B, step 20: splice-aware HISAT2 alignment (pass 1, de novo) of the first 10,000,000 read pairs
# of every included T. solium RNA-seq library (manifests/rnaseq_samples.tsv, included == yes) to the
# WBPS19 genome, followed (in the same CPU allocation) by the genome-wide junction table of the BAM
# (22_junctions.py).  NO annotation and NO known splice sites are given, so WBPS and curated gene models are
# treated symmetrically and the result is comparable with the existing full-depth egg BAMs
# (data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam, HISAT2 2.2.1, same options).
#
# Input rule: `hisat2 -u 10000000` on the raw gzipped FASTQs = the first 10,000,000 records of each mate
#   = exactly the first 40,000,000 FASTQ lines (fasterq-dump output, 4 lines/record); verified afterwards by
#   24_collect_pass1.py (pairs_in == 10,000,000 and max SRA spot number seen in the BAM <= 10,000,000).
# Options: --max-intronlen 20000 --no-unal; --rna-strandness RF for ISR (dUTP) libraries only;
#   --novel-splicesite-outfile per library.  Everything else HISAT2 default (seed 0, deterministic per read).
# Index: the read-only HISAT2 2.2.1 index data/antigen_family/rnaseq/idx/tsol_wbps (genome verified
#   identical in names and sequence to data/rnaseq/ref/...WBPS19.genomic.fa.gz; read by hisat2 2.2.3).
# CPU: each library runs under `slots.py 2` (hisat2 -p 2 | single-threaded samtools sort; then the
#   single-threaded junction extraction).  A PAUSE (default 20 s) between libraries lets queued jobs of the
#   other agents take the slots.
# Resumable: a library with <run>.done is skipped (junction table redone if missing); a finished but not
#   renamed output (<run>.tmp.bam + .bai + complete summary, e.g. after the loop was stopped) is adopted.
# Usage: 20_hisat2_pass1.sh [RUN ...]     (default: all included runs)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin; export PATH="$ENVBIN:$PATH"
NPAIRS="${NPAIRS:-10000000}"; PAUSE="${PAUSE:-20}"
IDX="$ROOT/data/antigen_family/rnaseq/idx/tsol_wbps"
OUT="$ROOT/data/rnaseq/hisat2/pass1"; mkdir -p "$OUT" "$ROOT/data/rnaseq/hisat2/logs"   # loop logs go to hisat2/logs/
J="$ROOT/data/rnaseq/hisat2/junctions"; mkdir -p "$J"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
MAN="$ROOT/manifests/rnaseq_samples.tsv"
JUNC="$ENVBIN/python3 -I $ROOT/workflow/06_expression/22_junctions.py"

if [[ $# -gt 0 ]]; then RUNS=("$@"); else
  mapfile -t RUNS < <(python3 - "$MAN" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t"); d = d[d.included == "yes"]
# order: cyst/scolex (Orrego), China cyst, egg, then activation series (all are aligned)
o = {"Orrego2024_cysttypes": 0, "Wang2021_methylome": 1, "Sadlowski2021_egg": 2}
d = d.assign(k=d.study.map(o).fillna(3)).sort_values(["k"], kind="stable")
print("\n".join(d.run))
EOF
)
fi

libtype() { python3 - "$MAN" "$1" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t").set_index("run"); print(d.loc[sys.argv[2], "salmon_libtype"])
EOF
}

for r in "${RUNS[@]}"; do
  b="$OUT/$r"
  if [[ ! -e "$b.done" && -s "$b.tmp.bam.bai" ]] && grep -q "Overall alignment rate" "$b.summary.txt" 2>/dev/null; then
    mv "$b.tmp.bam" "$b.bam"; mv "$b.tmp.bam.bai" "$b.bam.bai"; date -Is > "$b.done"; echo "[$(date +%T)] adopted $r"
  fi
  if [[ -e "$b.done" ]]; then
    [[ -e "$J/$r.done" ]] && { echo "[$(date +%T)] skip $r (done)"; continue; }
    $SLOTS 1 --tag "B_junc_$r" -- $JUNC "$b.bam" "$r" "$J/$r" && date -Is > "$J/$r.done" || echo "[$(date +%T)] FAILED junctions $r"
    continue
  fi
  fq="$ROOT/data/rnaseq/fastq/$r"
  [[ -e "$fq/.ready" ]] || { echo "[$(date +%T)] MISSING fastq $r" ; touch "$b.failed"; continue; }
  lt=$(libtype "$r"); strand=""
  [[ "$lt" == ISR ]] && strand="--rna-strandness RF"
  rm -f "$b.failed" "$b.bam" "$b.bam.bai" "$b.tmp.bam" "$b.tmp.bam.bai" "$b.unsorted.bam" "$b".sorttmp*
  # adaptive CPU request: a 2-slot all-or-nothing request is starved by the other agents' 1-slot jobs, so when
  # fewer than 2 slots are free the library runs with 1 slot: hisat2 -p 1 -> unsorted BAM, then sort (sequential,
  # never > 1 thread).  HISAT2 alignments are deterministic per read (default seed) and do not depend on -p.
  nfree=$($SLOTS --status | grep -c free || true)
  if [[ "$nfree" -ge 2 ]]; then
    p=2; cmd="hisat2 -p 2 -x $IDX -1 $fq/${r}_1.fastq.gz -2 $fq/${r}_2.fastq.gz -u $NPAIRS --max-intronlen 20000 --no-unal $strand --novel-splicesite-outfile $b.novel_ss.tsv --new-summary --summary-file $b.summary.txt"
    full="set -o pipefail; $cmd 2> $b.hisat2.log | samtools sort -m 1500M -T $b.sorttmp -o $b.tmp.bam -"
    echo "$cmd | samtools sort -m 1500M -T $b.sorttmp -o $b.tmp.bam -" > "$b.cmd.txt"
  else
    p=1; cmd="hisat2 -p 1 -x $IDX -1 $fq/${r}_1.fastq.gz -2 $fq/${r}_2.fastq.gz -u $NPAIRS --max-intronlen 20000 --no-unal $strand --novel-splicesite-outfile $b.novel_ss.tsv --new-summary --summary-file $b.summary.txt"
    full="set -o pipefail; $cmd 2> $b.hisat2.log | samtools view -b -o $b.unsorted.bam - && samtools sort -m 1500M -T $b.sorttmp -o $b.tmp.bam $b.unsorted.bam && rm -f $b.unsorted.bam"
    echo "$cmd | samtools view -b -o $b.unsorted.bam - ; samtools sort -m 1500M -T $b.sorttmp -o $b.tmp.bam $b.unsorted.bam" > "$b.cmd.txt"
  fi
  echo "[$(date +%T)] start $r ($lt, $p slot(s))"
  if $SLOTS $p --tag "B_hisat2_$r" -- bash -c "$full && samtools index $b.tmp.bam && $JUNC $b.tmp.bam $r $J/$r" ; then
    mv "$b.tmp.bam" "$b.bam"; mv "$b.tmp.bam.bai" "$b.bam.bai"
    sed -i "s#\t$b.tmp.bam\t#\t$b.bam\t#" "$J/$r.fragstats.tsv"
    date -Is > "$b.done"; date -Is > "$J/$r.done"; echo "[$(date +%T)] done $r"
  else
    echo "[$(date +%T)] FAILED $r"; touch "$b.failed"
  fi
  sleep "$PAUSE"
done
echo "[$(date +%T)] loop finished"
