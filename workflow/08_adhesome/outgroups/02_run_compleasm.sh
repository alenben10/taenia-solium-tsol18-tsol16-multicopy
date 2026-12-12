#!/usr/bin/env bash
# Proteome completeness of the outgroup gene sets: compleasm 0.2.10 protein mode, lineage metazoa_odb12,
# exactly as workflow/08_adhesome/11_run_compleasm.sh (same command line, same lineage files), but 1 thread
# and outputs under data/outgroups/compleasm/<name>/.
# Lineage files are reused READ-ONLY from data/interpro/compleasm_lib: compleasm always re-writes
# file_versions.tsv(.hash) inside its library directory, so it is pointed at a private library
# data/outgroups/compleasm_lib that holds COPIES of the small version/marker files and SYMLINKS to the
# downloaded lineage directories (metazoa_odb12, eukaryota_odb12, placement_files; never written).
# Runs on mgig lgig ctel gsal and on both F. hepatica BioProject candidates (fhep__<BioProject>), whose
# completeness is the choice criterion applied in 03_finalize.py. Idempotent (skips a set whose summary exists
# for the same input-proteome md5).
set -euo pipefail
R=$(cd "$(dirname "$0")/../../.." && pwd)
THREADS=${THREADS:-1}
SRC=$R/data/interpro/compleasm_lib
LIB=$R/data/outgroups/compleasm_lib; mkdir -p "$LIB"
for d in metazoa_odb12 eukaryota_odb12 placement_files; do
  [[ -e $LIB/$d ]] || ln -s "$SRC/$d" "$LIB/$d"
  [[ -e $LIB/$d.done ]] || cp -p "$SRC/$d.done" "$LIB/$d.done"
done
for f in file_versions.tsv file_versions.tsv.done file_versions.tsv.hash; do
  [[ -e $LIB/$f ]] || cp -p "$SRC/$f" "$LIB/$f"
done
OUT=$R/data/outgroups/compleasm; mkdir -p "$OUT"
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome
declare -A FAA=(
  [mgig]=$R/data/outgroups/mgig.longest_isoform.faa
  [lgig]=$R/data/outgroups/lgig.longest_isoform.faa
  [ctel]=$R/data/outgroups/ctel.longest_isoform.faa
  [gsal]=$R/data/outgroups/gsal.longest_isoform.faa
  [fhep__PRJEB58756]=$R/data/outgroups/candidates/fasciola_hepatica.PRJEB58756/fhep.longest_isoform.faa
  [fhep__PRJNA179522]=$R/data/outgroups/candidates/fasciola_hepatica.PRJNA179522/fhep.longest_isoform.faa
)
for name in ${NAMES:-gsal fhep__PRJEB58756 fhep__PRJNA179522 lgig ctel mgig}; do
  md5=$(md5sum "${FAA[$name]}" | cut -d' ' -f1)
  if [[ -s $OUT/$name/summary.txt && -s $OUT/$name.input_md5 && "$(cat "$OUT/$name.input_md5")" == "$md5" ]]; then
    echo "skip $name (done for this proteome md5)"; continue
  fi
  t0=$(date +%s)
  # compleasm refuses to write into a non-empty output dir from an interrupted run: start clean
  rm -rf "${OUT:?}/$name"
  # run from an empty directory and name the HMMER 3.4 hmmsearch of the env explicitly: compleasm otherwise
  # searches the CURRENT DIRECTORY TREE for any file called 'hmmsearch' before $PATH (it picked up a
  # non-HMMER3 file inside the repo when started from the repo root)
  mkdir -p "$OUT/.cwd"
  (cd "$OUT/.cwd" && OMP_NUM_THREADS=1 nice -n 10 compleasm protein -p "${FAA[$name]}" -l metazoa -L "$LIB" \
       -o "$OUT/$name" -t "$THREADS" --hmmsearch_execute_path "$(command -v hmmsearch)") > "$OUT/$name.log" 2>&1
  echo -e "$name\t$(( $(date +%s)-t0 ))s\tthreads=$THREADS\t$md5" >> "$OUT/runtimes.tsv"
  echo "$md5" > "$OUT/$name.input_md5"
done
