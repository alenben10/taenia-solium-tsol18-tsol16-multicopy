#!/usr/bin/env bash
# InterProScan 5.78-109.0 on the random NON-candidate samples of 04_ips_ascertainment_sample.py (R3-23 b).
# Same member analyses and options as 01_run_interproscan.sh (-f tsv -iprlookup -dra, local -dp), EXCEPT
# SUPERFAMILY, which is dropped: in all 15 existing InterProScan outputs no SUPERFAMILY match carries an
# InterPro accession of config/adhesion_families.tsv (+ supplement), so it can never assign a family.
# Gene3D is KEPT (168 Gene3D matches in the existing outputs do map to config InterPro entries).
# 1 CPU (-cpu 1), nice -n 10, chunks of 100 proteins interleaved smed/tsag so partial results are balanced,
# pinned to ONE core with taskset (CORE, default the last core): -cpu 1 does not cover the PROSITE-profile step,
# whose pfsearchV3 call has a hard-coded '-t 4' inside InterProScan (observed ~200 % CPU before pinning in the
# round-1 run; the remaining chunks of that run were pinned to core 23 with taskset -a -p),
# private temp dir inside data/interpro/ascertainment/. Resumable: finished chunks (.ok) are skipped.
# Run in the background:  nohup bash workflow/08_adhesome/04_run_ips_ascertainment.sh > data/interpro/ascertainment/ips_run.log 2>&1 &
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
V=5.78-109.0
IPS=$R/data/interpro/interproscan-$V/interproscan.sh
APPL=${APPL:-SMART,ProSiteProfiles,CDD,Gene3D,PANTHER}
CPU=1; CHUNK=${CHUNK:-100}; CORE=${CORE:-$(( $(nproc) - 1 ))}
TAGS=${TAGS:-smed tsag}
A=$R/data/interpro/ascertainment; S=$A/sample; O=$A/ips_out
source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh
conda activate adhesome
mkdir -p "$O"
for tag in $TAGS; do
  if [[ ! -e $O/$tag.chunks.ok ]]; then
    seqkit split2 -s "$CHUNK" -O "$O/fa_$tag" -f "$S/$tag.noncandidate_sample.faa" >/dev/null 2>&1
    touch "$O/$tag.chunks.ok"
  fi
done
conda activate adhesome-ipr
echo "start $(date -Is) appl=$APPL cpu=$CPU"
for i in $(seq -f "%03g" 1 99); do
  any=0
  for tag in $TAGS; do
    fa=$(ls "$O/fa_$tag"/*part_$i.faa 2>/dev/null || true)
    [[ -z $fa ]] && continue
    any=1
    b=$(basename "$fa" .faa)
    [[ -e $O/$b.ok ]] && continue
    t0=$(date +%s)
    mkdir -p "$A/tmp"
    taskset -c "$CORE" nice -n 10 "$IPS" -i "$fa" -appl "$APPL" -f tsv -iprlookup -dra -cpu "$CPU" -dp \
        -T "$A/tmp/$b" -o "$O/$b.tsv" > "$O/$b.log" 2>&1
    rm -rf "$A/tmp/$b"
    echo -e "$tag\t$b\t$(grep -c '>' "$fa")\t$(( $(date +%s)-t0 ))" >> "$A/runtimes.tsv"
    touch "$O/$b.ok"
    echo "done $b $(date -Is)"
  done
  [[ $any == 0 ]] && break
done
for tag in $TAGS; do
  n=$(ls "$O/fa_$tag"/*.faa | wc -l); k=$(ls "$O"/$tag*.ok 2>/dev/null | grep -c part_ || true)
  if [[ $n == "$k" ]]; then cat "$O"/$tag.*part_*.tsv > "$A/$tag.noncandidate_sample.ips.tsv"; fi
done
rm -rf "$A/tmp"
echo "end $(date -Is)"
