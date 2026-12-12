#!/usr/bin/env bash
# 09_run_core.sh - sequential driver for agent A's compute (one compute step at a time, <= 3 CPU threads).
# Environment variables: RUNS (default: the 4 core runs), THREADS (default 3), ADHESOME_READS_BIN (see _env.sh).
# Detach with:
#   setsid nohup bash workflow/12_reads/09_run_core.sh > data/reads/logs/09_run_core.log 2>&1 < /dev/null &
# Downloads (02_download.sh <run> fetch) are network-bound and may run in parallel.
# Order: per core run (SRR14668031, SRR524725, SRR646564, SRR650708): fetch-check -> extract -> 03 qc_map ->
#        06 mapping stats -> 05 host screen (once the host index exists) -> delete transient .sra.
#        The host index is built after SRR524725 (or when first needed).
set -uo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
. "$(dirname "${BASH_SOURCE[0]}")/_env.sh"  # sets ENVBIN (override: ADHESOME_READS_BIN)
W="$REPO/workflow/12_reads"; D="$REPO/data/reads"; PY="$ENVBIN/python"
THREADS=${THREADS:-3}  # threads for 03_qc_map.sh / 05_host_screen.sh; default 3 as run by agent A (use THREADS=2 under a 2-thread cap)
RUNS=${RUNS:-"SRR14668031 SRR524725 SRR646564 SRR650708"}
declare -A NB=( [SRR14668031]=0 [SRR524725]=0 [SRR646564]=20 [SRR650708]=20 [SRR644531]=0 [SRR522868]=0 [SRR522869]=0 [SRR522870]=0 )
declare -A BS=( [SRR14668031]=0 [SRR524725]=0 [SRR646564]=1500000 [SRR650708]=1500000 [SRR644531]=0 [SRR522868]=0 [SRR522869]=0 [SRR522870]=0 )

waitfor() { while pgrep -f "$1" > /dev/null; do sleep 60; done; }

host_index() {
  [[ -f "$D/host/HOST_INDEX.done" ]] && return 0
  while [[ ! -f "$D/host/host_dl.done" ]] && pgrep -f "Homo_sapiens.GRCh38|Sus_scrofa.Sscrofa" > /dev/null; do sleep 60; done
  echo "$(date -Is) building host index"; bash "$W/05_host_screen.sh" index || echo "host index FAILED"
}

for RUN in $RUNS; do
  echo "$(date -Is) start $RUN"
  if [[ ! -f "$D/bam/$RUN.done" ]]; then
    waitfor "03_qc_map.sh $RUN"
    waitfor "02_download.sh $RUN extract"
  fi
  if [[ ! -f "$D/bam/$RUN.done" ]]; then
    until [[ -f "$D/sra/$RUN/$RUN.verified" ]]; do
      pgrep -f "02_download.sh $RUN fetch" > /dev/null || bash "$W/02_download.sh" "$RUN" fetch || { echo "fetch failed $RUN"; break; }
      [[ -f "$D/sra/$RUN/$RUN.verified" ]] || sleep 60
    done
    bash "$W/02_download.sh" "$RUN" extract "${NB[$RUN]}" "${BS[$RUN]}" || { echo "extract failed $RUN"; continue; }
    bash "$W/03_qc_map.sh" "$RUN" "$THREADS" || { echo "qc_map failed $RUN"; continue; }
  fi
  [[ -f "$D/bam/$RUN.done" ]] || continue
  "$PY" -I "$W/06_mapping_stats.py" "$RUN" >> "$D/logs/06_mapping_stats.log" 2>&1 || echo "stats failed $RUN"
  if [[ -f "$D/sra/$RUN/$RUN.sra" ]]; then
    printf "%s\t%s\t%s\t%s\n" "$(date -Is)" "data/reads/sra/$RUN/$RUN.sra" "$(stat -c %s "$D/sra/$RUN/$RUN.sra")" \
      ".sra verified (md5+vdb-validate); FASTQ extracted and counted; BAM complete (quickcheck, primary reads = fastp output)" >> "$D/logs/deleted_files.tsv"
    rm -f "$D/sra/$RUN/$RUN.sra"
  fi
  [[ "$RUN" == SRR524725 ]] && host_index
  if [[ -f "$D/host/HOST_INDEX.done" ]]; then
    for R2 in $RUNS; do
      [[ -f "$D/bam/$R2.done" ]] || continue
      grep -q "^$R2	" "$REPO/results/read_based/host_fraction.tsv" 2>/dev/null && continue
      bash "$W/05_host_screen.sh" "$R2" "$THREADS" || echo "host screen failed $R2"
    done
  fi
  echo "$(date -Is) end $RUN"
done
host_index
for R2 in $RUNS; do
  [[ -f "$D/bam/$R2.done" ]] || continue
  grep -q "^$R2	" "$REPO/results/read_based/host_fraction.tsv" 2>/dev/null && continue
  bash "$W/05_host_screen.sh" "$R2" "$THREADS" || echo "host screen failed $R2"
done
touch "$D/logs/09_run_core.$(echo $RUNS | tr ' ' '_').done"
echo "$(date -Is) driver finished"
