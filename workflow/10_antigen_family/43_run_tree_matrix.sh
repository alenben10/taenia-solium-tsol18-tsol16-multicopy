#!/usr/bin/env bash
# R1-16: run the IQ-TREE matrix of 40_phylogeny_r1.py in parallel under a fixed thread budget.
# Usage (repo root, env adhesome): workflow/10_antigen_family/43_run_tree_matrix.sh <run_dir> <max_threads> [job ...]
#   job = <aligner>_<trim>.mfp            ModelFinder (-mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5), 1 thread
#         <aligner>_<trim>.pmsf_C20       PMSF LG+C20+F+G4 with -ft <aligner>_<trim>.mfp.treefile, 2 threads
#         <aligner>_<trim>.pmsf_C10       PMSF LG+C10+F+G4 (fallback), 2 threads
# All runs: -B 1000 -bnni -alrt 1000 -seed 20261211, nice -n 10.  A job starts only when the summed threads of
# running jobs (this script's iqtree3 plus any running muscle aligner) + its own threads <= max_threads; PMSF jobs
# wait for their guide tree.  Commands, exit codes and wall-clock seconds go to <run_dir>/iqtree/matrix.log.
# Same command lines as 40_phylogeny_r1.py --stage trees (which skips runs whose .treefile exists), so
# `40_phylogeny_r1.py --stage summary` collects every completed run (.iqtree present).
set -u
RD=$1; MAXT=$2; shift 2
JOBS=("$@")
T=$RD/iqtree; A=$RD/alignments; mkdir -p "$T"
LOG=$T/matrix.log
busy() {  # threads in use: running iqtree3 processes (2 if started with -T 2) + running muscle processes
  local n=0 p
  for p in $(pgrep -x iqtree3 || true); do
    if tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null | grep -q -- "-T 2 "; then n=$((n+2)); else n=$((n+1)); fi
  done
  n=$((n + $(pgrep -xc muscle || true)))
  echo $n
}
run() {  # job
  local j=$1 aln=${1%%.*} kind=${1#*.} th=1 model
  case $kind in
    mfp) model="-m MFP -mset LG,WAG,JTT,Q.pfam -mrate G,R -cmax 5" ;;
    pmsf_C20) th=2; model="-m LG+C20+F+G4 -ft ${aln}.mfp.treefile" ;;
    pmsf_C10) th=2; model="-m LG+C10+F+G4 -ft ${aln}.mfp.treefile" ;;
  esac
  ( cd "$T" && t0=$(date +%s) && \
    nice -n 10 iqtree3 -s ../alignments/${aln}.afa $model -B 1000 -bnni -alrt 1000 -T $th -seed 20261211 \
      --prefix $j -redo -quiet > $j.stdout 2>&1; rc=$?; \
    echo "$(date '+%F %T') $j exit=$rc wall_s=$(( $(date +%s) - t0 )) cmd: iqtree3 -s ../alignments/${aln}.afa $model -B 1000 -bnni -alrt 1000 -T $th -seed 20261211 --prefix $j" >> matrix.log; \
    echo $(( $(date +%s) - t0 )) > $j.walltime ) &
}
for j in "${JOBS[@]}"; do
  th=1; [[ $j == *pmsf* ]] && th=2
  aln=${j%%.*}
  while :; do
    ok=1
    [ -s "$A/${aln}.afa" ] || ok=0
    [[ $j == *pmsf* ]] && { [ -s "$T/${aln}.mfp.iqtree" ] || ok=0; }
    [ $(( $(busy) + th )) -le "$MAXT" ] || ok=0
    [ $ok = 1 ] && break
    sleep 30
  done
  echo "$(date '+%F %T') start $j" >> "$LOG"
  run "$j"
  sleep 20
done
wait
echo "$(date '+%F %T') matrix done" >> "$LOG"
