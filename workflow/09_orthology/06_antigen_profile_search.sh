#!/usr/bin/env bash
# Sensitive profile search for the taeniid oncosphere-antigen family (task 5), independent
# of OrthoFinder. Queries: the FnIII-type oncosphere-antigen positive controls
# (TSOL18, TSO45 family, TSOL16, Tso31, To45W, To16, To18, TSA-9/18, EG95, EM95, H.
# taeniaeformis A/B) from workflow/02_library/positive_controls.tsv. Tso22 (troponin),
# PF05596 'oncosphere-specific antigen' and TSO1 (zinc finger) are NOT FnIII antigens and
# are excluded.
# Target: the 14 OrthoFinder proteomes + tsol_gb.
#  (1) phmmer of every control (E <= 1e-3 reported; significance judged at 1e-5)
#  (2) jackhmmer, 3 iterations, inclusion E 1e-5 (seq and domain), from 4 seeds
#  (3) a family HMM built from a MAFFT L-INS-i alignment of all controls -> hmmsearch
# Usage (env activated, repo root): bash workflow/09_orthology/06_antigen_profile_search.sh [threads]
set -euo pipefail
T=${1:-8}
OUT=data/orthology/antigen_search
mkdir -p "$OUT"
python -I - <<'PY'
import gzip
from pathlib import Path
pc=[l.rstrip('\n').split('\t') for l in open('workflow/02_library/positive_controls.tsv')][1:]
keep=[r for r in pc if 'NOT an FnIII' not in r[5]]
acc={r[0]:r[1] for r in keep}
seqs={}
def scan(fh):
    name=None
    for line in fh:
        if line.startswith('>'):
            a=line[1:].split()[0]
            name=a if a in acc and a not in seqs else None
            if name: seqs[name]=[]
        elif name: seqs[name].append(line.strip())
scan(open('data/library/self_set.fasta'))
if len(seqs)<len(acc):
    scan(gzip.open('data/library/library_main.fasta.gz','rt'))
missing=set(acc)-set(seqs)
assert not missing, missing
with open('data/orthology/antigen_search/controls_fn3.fa','w') as o:
    for a in acc:
        lab=acc[a].replace(' ','_').replace('(','').replace(')','').replace(',','').replace('/','-')
        o.write(f'>{a}|{lab}\n'+''.join(seqs[a])+'\n')
print(len(seqs),'controls')
PY
cat data/orthology/of_input/*.fa data/proteomes/tsol_gb.longest_isoform.faa \
  | sed -E 's/^>(tsol_gb\|[^|]+)\|.*/>\1/' > "$OUT/target.fa"
nice -n 10 phmmer --cpu "$T" -E 1e-3 --domE 1e-3 --noali --tblout "$OUT/phmmer.tbl" \
  --domtblout "$OUT/phmmer.domtbl" "$OUT/controls_fn3.fa" "$OUT/target.fa" > /dev/null
# jackhmmer seeds: TSOL18, TSO45-1A, TSOL16A, Tso31a
for a in O96346 Q9BH49 Q867R3 Q08EV8; do
  awk -v a="$a" 'BEGIN{RS=">";ORS=""} NR>1 && index($0,a"|")==1 {print ">"$0}' "$OUT/controls_fn3.fa" > "$OUT/seed_$a.fa"
  nice -n 10 jackhmmer --cpu "$T" -N 3 -E 1e-3 --domE 1e-3 --incE 1e-5 --incdomE 1e-5 --noali \
    --tblout "$OUT/jackhmmer_$a.tbl" --domtblout "$OUT/jackhmmer_$a.domtbl" \
    "$OUT/seed_$a.fa" "$OUT/target.fa" > "$OUT/jackhmmer_$a.out"
done
nice -n 10 mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$OUT/controls_fn3.fa" > "$OUT/controls_fn3.mafft.fa"
hmmbuild --cpu "$T" -n taeniid_onco_fn3 "$OUT/controls_fn3.hmm" "$OUT/controls_fn3.mafft.fa" > /dev/null
nice -n 10 hmmsearch --cpu "$T" -E 1e-3 --domE 1e-3 --noali --tblout "$OUT/familyhmm.tbl" \
  --domtblout "$OUT/familyhmm.domtbl" "$OUT/controls_fn3.hmm" "$OUT/target.fa" > /dev/null
echo done
