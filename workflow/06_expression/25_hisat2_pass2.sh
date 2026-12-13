#!/usr/bin/env bash
# Brief B, step 25: cheap locus-restricted second HISAT2 pass.
#  1. per library (can run while pass 1 is still running; needs that library's pass-1 BAM):
#     names of all read pairs with ANY alignment (primary or secondary) overlapping a locus window +- 5 kb
#     (regions.bed; mate suffixes /1 /2 removed); both mates re-read from the raw FASTQ by 25_extract_pairs.py
#     (pass-1 BAMs lack the unaligned mate of half-aligned pairs because of --no-unal): first 10,000,000 records
#     for the 10 M libraries, all records for the two full-depth egg libraries -> <label>.p2_{1,2}.fq, .extracted
#  2. splice-site files (only once ALL pass-1 libraries are done; HISAT2 format: contig, 0-based last exon base =
#     intron_start-2, 0-based first base of next exon = intron_end, strand):
#       known.ss = every intron of every tested model (WBPS AND curated, results/expression/splice_evidence/
#                  model_introns.tsv; both model sets enter identically, so neither is favoured);
#       novel.ss = pooled pass-1 novel splice sites of all 33 libraries (--novel-splicesite-outfile) plus the
#                  junctions of the two full-depth egg BAMs (22_junctions.py tables, strand from XS; '.' dropped).
#  3. re-alignment of the extracted pairs to the WHOLE genome with the pass-1 options plus
#     --known-splicesite-infile known.ss --novel-splicesite-infile novel.ss (so reads with short overhangs can
#     cross introns), then 22_junctions.py with the identical counting convention.
# CPU: every job under `slots.py 1` (single-threaded Python extraction; hisat2 -p 1 on the few thousand extracted
#      pairs; single-threaded sort and junction table).
# Output: data/rnaseq/hisat2/pass2/<label>.{names.txt,extract.tsv,bam,summary.txt,junctions.tsv.gz,fragstats.tsv,done}
# Usage: STAGE=extract 25_hisat2_pass2.sh   (extract every library whose pass-1 BAM exists; WAIT=1 keeps going
#                                            until all are extracted)
#        25_hisat2_pass2.sh [LABEL ...]     (default stage: extract if needed, then align; all 33 + 2 full egg)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin; export PATH="$ENVBIN:$PATH"
IDX="$ROOT/data/antigen_family/rnaseq/idx/tsol_wbps"
P1="$ROOT/data/rnaseq/hisat2/pass1"; J="$ROOT/data/rnaseq/hisat2/junctions"
P2="$ROOT/data/rnaseq/hisat2/pass2"; mkdir -p "$P2/logs"
SE="$ROOT/results/expression/splice_evidence"
SLOTS="python3 $ROOT/workflow/06_expression/slots.py"
MAN="$ROOT/manifests/rnaseq_samples.tsv"
STAGE="${STAGE:-all}"; WAIT="${WAIT:-0}"

mapfile -t RUNS < <(python3 -c "
import pandas as pd; d = pd.read_csv('$MAN', sep='\t'); print('\n'.join(d[d.included == 'yes'].run))")
LABS=("$@"); [[ ${#LABS[@]} -gt 0 ]] || LABS=(SRR14668032_full SRR14668033_full "${RUNS[@]}")

# pass 2 depends on the locus list (regions.bed) and the model introns (known.ss): the directory is tied to the md5
# of loci.tsv + model_introns.tsv at its creation (inputs.md5).  After step 21 has been re-run with another locus
# list, move the old directory away (fix-back B: data/rnaseq/hisat2/pass2_v1 = pass 2 of the first, pre-revision
# locus list) and run this script again; it refuses to mix pass-2 results of two locus lists.
cur_md5=$(cat "$SE/loci.tsv" "$SE/model_introns.tsv" | md5sum | cut -d' ' -f1)
if [[ -e "$P2/inputs.md5" ]]; then
  [[ "$(cat "$P2/inputs.md5")" == "$cur_md5" ]] || { echo "pass2 dir was built for another locus list (inputs.md5 differs); move $P2 away first"; exit 1; }
else
  [[ -e "$P2/regions.bed" ]] && { echo "pass2 dir has no inputs.md5 (built before the guard); move $P2 away first"; exit 1; }
  echo "$cur_md5" > "$P2/inputs.md5"
fi

[[ -s "$P2/regions.bed" ]] || "$ENVBIN/python3" -I - "$ROOT" <<'EOF'
import sys
from pathlib import Path
import pandas as pd
R = Path(sys.argv[1]); L = pd.read_csv(R / "results/expression/splice_evidence/loci.tsv", sep="\t")
(R / "data/rnaseq/hisat2/pass2/regions.bed").write_text("".join(
    f"{r.contig}\t{max(0, r.window_start - 1 - 5000)}\t{r.window_end + 5000}\t{r.locus_id}\n" for r in L.itertuples()))
EOF

extract() {  # label -> 0 if extracted (or already), 1 if its pass-1 BAM is not ready / failed
  local lab=$1 b="$P2/$1" run="${1%_full}" bam1 nrec
  [[ -e "$b.extracted" ]] && return 0
  if [[ "$lab" == *_full ]]; then bam1="$ROOT/data/antigen_family/rnaseq/$run.tsol_wbps.bam"; nrec=0
  else bam1="$P1/$run.bam"; nrec=10000000; [[ -e "$P1/$run.done" ]] || return 1; fi
  local fq="$ROOT/data/rnaseq/fastq/$run"
  echo "[$(date +%T)] extract $lab"
  if $SLOTS 1 --tag "B_p2extract_$lab" -- bash -c "set -euo pipefail
      samtools view -L $P2/regions.bed $bam1 | cut -f1 | sed -E 's#/[12]\$##' | sort -u > $b.names.txt
      $ENVBIN/python3 -I $ROOT/workflow/06_expression/25_extract_pairs.py $b.names.txt $nrec $fq/${run}_1.fastq.gz $fq/${run}_2.fastq.gz $b.p2_1.fq.tmp $b.p2_2.fq.tmp > $b.extract.tsv
      mv $b.p2_1.fq.tmp $b.p2_1.fq; mv $b.p2_2.fq.tmp $b.p2_2.fq"; then
    date -Is > "$b.extracted"; return 0
  else echo "[$(date +%T)] FAILED extract $lab"; return 1; fi
}

# ---- stage 1: extraction
while :; do
  left=0
  for lab in "${LABS[@]}"; do [[ -e "$P2/$lab.done" ]] || extract "$lab" || left=$((left + 1)); done
  [[ "$STAGE" == extract && "$WAIT" == 1 && $left -gt 0 ]] || break
  sleep 60
done
[[ "$STAGE" == extract ]] && { echo "[$(date +%T)] extraction stage finished ($left not ready)"; exit 0; }

# ---- stage 2: splice-site files (all pass-1 libraries required)
for r in "${RUNS[@]}"; do [[ -e "$P1/$r.done" ]] || { echo "pass 1 not finished for $r"; exit 1; }; done
for e in SRR14668032_full SRR14668033_full; do [[ -e "$J/$e.done" ]] || { echo "junctions missing for $e"; exit 1; }; done
if [[ ! -s "$P2/novel.ss" || ! -s "$P2/known.ss" ]]; then
  "$ENVBIN/python3" -I - "$ROOT" <<'EOF'
import sys, glob
from pathlib import Path
import pandas as pd
R = Path(sys.argv[1]); P2 = R / "data/rnaseq/hisat2/pass2"; SE = R / "results/expression/splice_evidence"
I = pd.read_csv(SE / "model_introns.tsv", sep="\t")
k = {(r.contig, r.intron_start - 2, r.intron_end, r.model_strand) for r in I.itertuples()}
(P2 / "known.ss").write_text("".join(f"{c}\t{a}\t{b}\t{s}\n" for c, a, b, s in sorted(k)))
n = set(); nf = 0
for f in sorted(glob.glob(str(R / "data/rnaseq/hisat2/pass1/*.novel_ss.tsv"))):
    nf += 1
    for l in open(f):
        x = l.split()
        n.add((x[0], int(x[1]), int(x[2]), x[3]))
for lab in ("SRR14668032_full", "SRR14668033_full"):
    d = pd.read_csv(R / f"data/rnaseq/hisat2/junctions/{lab}.junctions.tsv.gz", sep="\t")
    d = d[d.strand.isin(["+", "-"])]
    n |= {(c, s - 2, e, st) for c, s, e, st in zip(d.contig, d.intron_start, d.intron_end, d.strand)}
(P2 / "novel.ss").write_text("".join(f"{c}\t{a}\t{b}\t{s}\n" for c, a, b, s in sorted(n)))
print(f"known.ss {len(k)} sites (model introns); novel.ss {len(n)} sites from {nf} pass-1 files + 2 full egg BAMs")
EOF
fi

# ---- stage 3: alignment
for lab in "${LABS[@]}"; do
  b="$P2/$lab"; [[ -e "$b.done" ]] && { echo "skip $lab"; continue; }
  [[ -e "$b.extracted" ]] || { echo "[$(date +%T)] FAILED $lab (not extracted)"; continue; }
  run="${lab%_full}"
  lt=$(python3 -c "import pandas as pd; d=pd.read_csv('$MAN',sep='\t').set_index('run'); print(d.loc['$run','salmon_libtype'])")
  strand=""; [[ "$lt" == ISR ]] && strand="--rna-strandness RF"
  rm -f "$b".tmp.bam* "$b".sorttmp* "$b.failed"
  cmd="hisat2 -p 1 -x $IDX -1 $b.p2_1.fq -2 $b.p2_2.fq --max-intronlen 20000 --no-unal $strand --known-splicesite-infile $P2/known.ss --novel-splicesite-infile $P2/novel.ss --new-summary --summary-file $b.summary.txt"
  echo "$cmd | samtools sort -m 1500M -o $b.bam -" | sed "s#$ROOT/##g" > "$b.cmd.txt"
  echo "[$(date +%T)] align $lab"
  if $SLOTS 1 --tag "B_pass2_$lab" -- bash -c "set -euo pipefail
      $cmd 2> $b.hisat2.log | samtools sort -m 1500M -T $b.sorttmp -o $b.tmp.bam -
      samtools index $b.tmp.bam
      $ENVBIN/python3 -I $ROOT/workflow/06_expression/22_junctions.py $b.tmp.bam $lab $b
      mv $b.tmp.bam $b.bam; mv $b.tmp.bam.bai $b.bam.bai"; then
    rm -f "$b.p2_1.fq" "$b.p2_2.fq"; date -Is > "$b.done"; echo "[$(date +%T)] done $lab"
  else echo "[$(date +%T)] FAILED $lab"; touch "$b.failed"; fi
done
echo "[$(date +%T)] pass 2 finished"
