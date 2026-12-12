#!/usr/bin/env bash
# 24_align_assemblies.sh (agent C1) -- whole-assembly alignments to the WBPS19 reference for the identity test
#
# Queries (read-only inputs): data/antigen_family/genomes_tsol/{tsol_mex,tsol_hua,tsol_pun}.fa
#   tsol_mex = GCA_001870725.1 (Mexico, TsM isolate), tsol_hua = GCA_002082475.1 ("Huancayo", SAMN01840458),
#   tsol_pun = GCA_002221735.1 ("Puno/Huancayo", SAMN03144737)
# Target: data/antigen_family/genomes_tsol/tsol_wbps.fa (WBPS19 PRJNA170813; same contig names/coordinates as
#   data/reads/ref/tsol_wbps_mt.fa without the appended NC_004022.1)
# minimap2 2.31 -x asm5 -c --cs (base-level alignment, short cs tag), --secondary=no (primary chains only),
#   -t ${THREADS:-3} (env var THREADS, default 3 as run by agent C1; use THREADS=1 or 2 under a 2-thread cap).
#   GNU /usr/bin/time -v (peak memory in the log) is used only if present. Uniqueness (1-to-1) is enforced afterwards in 24_identity.py.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
E="$ENVBIN"
O="$REPO/data/reads/variants/identity"
mkdir -p "$O"
REF="$REPO/data/antigen_family/genomes_tsol/tsol_wbps.fa"
for A in ${ASM:-tsol_hua tsol_pun tsol_mex}; do
  [[ -e "$O/$A.vs_wbps.done" ]] && { echo "$A done"; continue; }
  t0=$(date +%s)
  TIMEV=(); [[ -x /usr/bin/time ]] && TIMEV=(/usr/bin/time -v)
  ${TIMEV[@]+"${TIMEV[@]}"} nice -n 10 "$E/minimap2" -x asm5 -c --cs --secondary=no -t "${THREADS:-3}" "$REF" \
      "$REPO/data/antigen_family/genomes_tsol/$A.fa" 2> "$O/$A.vs_wbps.log" | gzip -1 > "$O/$A.vs_wbps.paf.gz"
  echo -e "$(date -Is)\t$A\tseconds=$(( $(date +%s) - t0 ))" >> "$O/24_align_runtime.tsv"
  touch "$O/$A.vs_wbps.done"
done
