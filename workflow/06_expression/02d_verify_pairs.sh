#!/usr/bin/env bash
# Verify an existing local paired FASTQ set (used to finalise the two egg runs whose
# streamed conversion completed but whose in-stream mate-name check had a bug that
# compared '/1' vs '/2' suffixes). Checks: mate names identical pairwise (suffix
# stripped), spot count == ENA read_count; then writes provenance and .ready.
# Usage: 02d_verify_pairs.sh RUN
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENVBIN="${ENVBIN:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/${ADHESOME_ENV_ADHESOME_QUANT:-adhesome-quant}/bin}"; export PATH="$ENVBIN:$PATH"
run="$1"; d="$ROOT/data/rnaseq/fastq/$run"; FR="$ROOT/manifests/rnaseq_ena_filereport.tsv"
expect=$(awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==r{print $h["read_count"]}' "$FR")
sdl=$(cat "$ROOT/data/rnaseq/tmp_sra/$run/sdl.json" 2>/dev/null || true)
read -r n bad < <(paste <(pigz -dc -p 4 "$d/${run}_1.fastq.gz" | awk 'NR%4==1{print $1}') \
                        <(pigz -dc -p 4 "$d/${run}_2.fastq.gz" | awk 'NR%4==1{print $1}') |
  awk '{a=$1; b=$2; sub(/\/[12]$/,"",a); sub(/\/[12]$/,"",b); if(a!=b) bad++; n++} END{print n, bad+0}')
echo "$run: pairs=$n mismatched=$bad expected=$expect"
[[ "$bad" == 0 && "$n" == "$expect" ]] || { echo "VERIFICATION FAILED for $run" >&2; exit 1; }
( cd "$d" && md5sum "${run}"_*.fastq.gz > "${run}.produced_fastq.md5" )
printf "source\tNCBI SRA Open Data (S3) via SDL + fasterq-dump --split-spot --stdout (streamed)\nsdl\t%s\nsra_md5\tverified against SDL before conversion\nspots\t%s\tequals ENA read_count; mate names checked pairwise post hoc (02d_verify_pairs.sh)\ndate\t%s\n" \
  "$sdl" "$n" "$(date -u +%FT%TZ)" > "$d/.provenance.tsv"
touch "$d/.ready"
