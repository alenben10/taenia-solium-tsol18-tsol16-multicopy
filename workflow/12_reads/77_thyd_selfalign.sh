#!/usr/bin/env bash
# 77_thyd_selfalign.sh   T. hydatigena haplotig test, assembly-only compute stages (referee S1-17).
#
# Round 2, sub-team B2-hydatigena+reconciliation. Is the T. hydatigena assembly (GCA_036345935.2, 308.6 Mb,
# 1,921 sequences, no annotation) inflated by haplotigs (both haplotypes of a region assembled separately) at its
# 715 OAF / 318 oncA-like loci? This driver runs the two long compute stages; the analysis of their output is
# 77_thyd_selfalign.py, the read-based part is 78_thyd_kmer.sh / 78_thyd_kmer.py.
#
# Stage `compleasm`: compleasm 0.2.10 GENOME mode (miniprot 0.18 + HMMER 3.4 hmmsearch), lineage metazoa_odb12
#   from the local library data/interpro/compleasm_lib (-L). compleasm always tries to fetch
#   file_versions.tsv.hash from busco-data.ezlab.org; the stage sets http(s)_proxy to a closed local port so that
#   the fetch fails at once and compleasm uses the cached, md5-matching file_versions.tsv (nothing is downloaded;
#   the stage refuses to start if the cached hash and the md5 of file_versions.tsv disagree or a lineage .done
#   marker is missing). Runs from an EMPTY directory with --hmmsearch_execute_path / --miniprot_execute_path (see
#   workflow/08_adhesome/11_run_compleasm.sh for the hmmsearch pitfall). Needs > 8 GB RAM at peak, so it runs under
#   `flock data/reads/ram_token.lock` (shared RAM token). Threads: $THREADS (default 1; the team budget is 2
#   threads in total per agent).
# Stage `selfalign`: minimap2 2.31 self-alignment of the assembly, `-x asm10 -D -P` (the purge_dups recipe with
#   the asm10 preset so that pairs at up to ~3 % divergence still align; -D drops the self diagonal, -P keeps all
#   chains), --cs not needed; PAF gzipped. 1 thread.
#
# Inputs : data/antigen_family/genomes_r1/thyd/thyd.fa
# Outputs: data/reads_xspecies/thyd/compleasm/out/{summary.txt, metazoa_odb12/full_table.tsv,
#            metazoa_odb12/miniprot_output.gff, ...}  + compleasm.done
#          data/reads_xspecies/thyd/selfalign/thyd.self.asm10.paf.gz + selfalign.done
#          logs: data/reads_xspecies/logs/77_thyd.log (stage log), 77_compleasm.log, 77_selfalign.log
# Tools  : compleasm / miniprot / hmmsearch of conda env `adhesome` (read-only use); minimap2 of `adhesome-reads`.
#          Env base from $ADHESOME_CONDA_BASE or `conda info --base`.
# Command (repo root; detached, as run):
#   systemd-run --user --unit=adhesome-reads-thyd-compleasm --working-directory=$PWD -E PATH="$PATH" -E HOME="$HOME" \
#     -p Nice=10 -p StandardOutput=append:$PWD/data/reads_xspecies/logs/77_thyd.log \
#     -p StandardError=append:$PWD/data/reads_xspecies/logs/77_thyd.log -- bash workflow/12_reads/77_thyd_selfalign.sh compleasm
#   (same with --unit=adhesome-reads-thyd-selfalign ... 77_thyd_selfalign.sh selfalign)
# Re-runnable: a stage with its .done marker is skipped; outputs are written to temporary names and renamed.
set -euo pipefail
STAGE="${1:?usage: 77_thyd_selfalign.sh compleasm|selfalign|selfalign_c}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
X="$REPO/data/reads_xspecies"; T="$X/thyd"
GEN="$REPO/data/antigen_family/genomes_r1/thyd/thyd.fa"
LIB="$REPO/data/interpro/compleasm_lib"
LOCK="$REPO/data/reads/ram_token.lock"
CB="${ADHESOME_CONDA_BASE:-$(conda info --base 2>/dev/null || echo "$HOME/anaconda3")}"
ADH="$CB/envs/adhesome/bin"; RD="$CB/envs/adhesome-reads/bin"
THREADS="${THREADS:-1}"
mkdir -p "$T" "$X/logs"
say() { echo "$(date -Is) [$STAGE] $*"; }

case "$STAGE" in
compleasm)
  D="$T/compleasm"
  [ -f "$D/compleasm.done" ] && { say "done before"; exit 0; }
  [[ "$("$ADH/hmmsearch" -h 2>&1)" == *"HMMER 3"* ]] || { say "hmmsearch is not HMMER 3"; exit 1; }
  # library must be complete and the cached version table must match its cached hash (otherwise compleasm would download)
  for f in metazoa_odb12.done eukaryota_odb12.done placement_files.done file_versions.tsv.done; do
    [ -f "$LIB/$f" ] || { say "library incomplete: $f missing"; exit 1; }; done
  [ "$(cut -d' ' -f1 "$LIB/file_versions.tsv.hash" | head -1 | tr -d '[:space:]')" == "$(md5sum "$LIB/file_versions.tsv" | cut -d' ' -f1)" ] \
    || { say "cached file_versions.tsv does not match its hash; refusing (would download)"; exit 1; }
  rm -rf "$D/out.tmp" "$D/.cwd"; mkdir -p "$D/.cwd"
  say "start; waiting for $LOCK; threads $THREADS"
  t0=$(date +%s)
  ( cd "$D/.cwd" && http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9 \
      HTTPS_PROXY=http://127.0.0.1:9 no_proxy= flock "$LOCK" nice -n 10 "$ADH/compleasm" run -a "$GEN" -o "$D/out.tmp" \
      -l metazoa -L "$LIB" -t "$THREADS" --hmmsearch_execute_path "$ADH/hmmsearch" --miniprot_execute_path "$ADH/miniprot" ) \
      > "$X/logs/77_compleasm.log" 2>&1
  [ -s "$D/out.tmp/summary.txt" ] && [ -s "$D/out.tmp/metazoa_odb12/full_table.tsv" ] || { say "compleasm output missing"; exit 1; }
  rm -rf "$D/out"; mv "$D/out.tmp" "$D/out"
  say "end $(( $(date +%s) - t0 )) s"
  touch "$D/compleasm.done" ;;
selfalign)
  D="$T/selfalign"; mkdir -p "$D"
  [ -f "$D/selfalign.done" ] && { say "done before"; exit 0; }
  say "start minimap2 -x asm10 -D -P, 1 thread"
  t0=$(date +%s)
  nice -n 10 "$RD/minimap2" -x asm10 -D -P -t 1 "$GEN" "$GEN" 2> "$X/logs/77_selfalign.log" | gzip -c > "$D/thyd.self.asm10.paf.gz.tmp"
  gzip -t "$D/thyd.self.asm10.paf.gz.tmp"
  mv "$D/thyd.self.asm10.paf.gz.tmp" "$D/thyd.self.asm10.paf.gz"
  say "end $(( $(date +%s) - t0 )) s"
  touch "$D/selfalign.done" ;;
selfalign_c)
  # base-level self-alignment (minimap2 -c): exact matches / columns per alignment. Added after the first analysis
  # showed that the PAF of stage 'selfalign' (no -c) carries only approximate match counts (column 10 = chaining
  # estimate), which understate identity; without -P (default secondaries of the asm10 preset) to keep the base-level
  # alignment tractable: for every query region the primary alignment is its best non-self copy.
  D="$T/selfalign"; mkdir -p "$D"
  [ -f "$D/selfalign_c.done" ] && { say "done before"; exit 0; }
  say "start minimap2 -x asm10 -D -c, 1 thread"
  t0=$(date +%s)
  nice -n 10 "$RD/minimap2" -x asm10 -D -c -t 1 "$GEN" "$GEN" 2> "$X/logs/77_selfalign_c.log" | gzip -c > "$D/thyd.self.asm10.c.paf.gz.tmp"
  gzip -t "$D/thyd.self.asm10.c.paf.gz.tmp"
  mv "$D/thyd.self.asm10.c.paf.gz.tmp" "$D/thyd.self.asm10.c.paf.gz"
  say "end $(( $(date +%s) - t0 )) s"
  touch "$D/selfalign_c.done" ;;
*) echo "unknown stage $STAGE" >&2; exit 1 ;;
esac
