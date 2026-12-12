#!/usr/bin/env bash
# Resume an interrupted OrthoFinder all-vs-all search: re-run (exactly as OrthoFinder wrote
# them in blast_commands.txt) only the DIAMOND jobs whose compressed output is missing or fails
# `gzip -t`, 7 jobs in parallel, then the caller restarts OrthoFinder with -b.
# (The first OrthoFinder run was stopped after 30 min by a wall-clock limit of the job runner,
#  with 56/196 searches written; see README.)
set -euo pipefail
WD=data/orthology/orthofinder/run/Results_ultrasens/WorkingDirectory
todo=$(mktemp)
while IFS= read -r cmd; do
  out=$(sed -E 's/.* -o ([^ ]+) .*/\1/' <<<"$cmd")
  if [ -s "$out.gz" ] && gzip -t "$out.gz" 2>/dev/null; then continue; fi
  rm -f "$out" "$out.gz"
  echo "$cmd" >> "$todo"
done < "$WD/blast_commands.txt"
echo "$(wc -l < "$todo") searches to run" >&2
xargs -P 7 -I{} -d '\n' sh -c 'nice -n 10 {}' < "$todo"
rm -f "$todo"
echo searches done >&2
