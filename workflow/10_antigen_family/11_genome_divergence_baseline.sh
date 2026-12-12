#!/usr/bin/env bash
# Genome-wide baseline for between-assembly differences: minimap2 asm20 alignment of each T. solium
# assembly to the WBPS19 assembly; per-alignment block identity from the cs tag (SNV, indel counts
# over aligned bases, primary alignments >= 10 kb, MAPQ 60). Used to judge whether the antigen-locus
# differences are higher/lower than the genome background.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PATH="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs/adhesome-antigen/bin:$PATH
T="${1:-4}"; G="$ROOT/data/antigen_family/genomes_tsol"; O="$ROOT/data/antigen_family/wga"; mkdir -p "$O"
for q in tsol_mex tsol_hua tsol_pun; do
  [[ -s "$O/$q.vs_wbps.paf" ]] || minimap2 -t "$T" -x asm20 -c --cs "$G/tsol_wbps.fa" "$G/$q.fa" > "$O/$q.vs_wbps.paf" 2> "$O/$q.log"
done
python3 -I - "$O" <<'PY'
import sys, re, glob, os
o = sys.argv[1]
print("query\taligned_bp\tsnv\tsnv_involving_N\tindel_events\tsnv_per_kb\tindel_per_kb\tn_blocks")
for f in sorted(glob.glob(f"{o}/*.vs_wbps.paf")):
    al = sn = snN = ind = nb = 0
    for l in open(f):
        x = l.rstrip("\n").split("\t")
        if int(x[11]) < 60 or int(x[10]) < 10000 or "tp:A:P" not in l:
            continue
        cs = [t for t in x[12:] if t.startswith("cs:Z:")][0][5:]
        subs = re.findall(r"\*([a-z])([a-z])", cs)
        sn += sum(1 for a, b in subs if a in "acgt" and b in "acgt"); snN += sum(1 for a, b in subs if not (a in "acgt" and b in "acgt")); ind += len(re.findall(r"[+-]", cs)); al += sum(int(n) for n in re.findall(r":(\d+)", cs)) + cs.count("*")
        nb += 1
    q = os.path.basename(f).split(".")[0]
    print(f"{q}\t{al}\t{sn}\t{snN}\t{ind}\t{1000*sn/max(al,1):.4f}\t{1000*ind/max(al,1):.4f}\t{nb}")
PY
