#!/usr/bin/env bash
# envs/install_external_tools.sh — tools and data that are NOT in any conda lock file (review point R3-03).
# Documentation, licences and provenance: envs/EXTERNAL_TOOLS.md.
#
#   bash envs/install_external_tools.sh [--check]        # DEFAULT: verify the local installations (version,
#                                                        # commit, checksum) and print a table. Downloads nothing.
#   bash envs/install_external_tools.sh --check --hash-large   # also hash the multi-GB files (InterProScan
#                                                        # tarball 7 GB, ProtT5 weights 2 x 2.4 GB): slow, I/O heavy
#   bash envs/install_external_tools.sh --print-commands # print the exact download/build commands (does not run them)
#
# This script NEVER downloads, builds or installs anything. Locations come from config/paths.yml via
# workflow/lib/adhesome_paths.py (keys tool_mmseqs, interproscan_dir, predgpi_dir, prott5_cache, data_root, conda_base).
# Exit status of --check: 0 = everything verified; 1 = at least one item missing or mismatching.
set -uo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${ADHESOME_PYTHON:-$(command -v python3 || command -v python)}"
MODE=check; HASH_LARGE=0
for a in "$@"; do
  case "$a" in
    --check) MODE=check ;;
    --print-commands) MODE=print ;;
    --hash-large) HASH_LARGE=1 ;;
    -h|--help) sed -n '2,15p' "$0"; exit 0 ;;
    *) echo "unknown option: $a" >&2; exit 2 ;;
  esac
done
export CUDA_VISIBLE_DEVICES=""   # nothing here may touch a GPU

# ---- pinned values (provenance in envs/EXTERNAL_TOOLS.md) --------------------------------------------------
MMSEQS_COMMIT=ae60ef6964f3de689139bcfe290d9fad18f70b06
MMSEQS_RELEASE=20-ae60e
MMSEQS_ASSET=mmseqs-linux-gpu-cuda13.tar.gz
MMSEQS_ASSET_SHA256=42a6db20f9f7218346ed566b584c500c4da69f18edfc0184d0cdcc357d289352   # GitHub release digest (upstream)
MMSEQS_BIN_SHA256=6de66f151f92e2bd7daad07fc3f0a35eec0c58b1f82f8cfc0780d0dadd8bf406     # bin/mmseqs used by the production run
IPS_VERSION=5.78-109.0
IPS_URL=http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${IPS_VERSION}/interproscan-${IPS_VERSION}-64-bit.tar.gz
IPS_MD5=3bb9a0794e9d69a0418a5298cdb04445
PREDGPI_URL=https://github.com/BolognaBiocomp/predgpi.git
PREDGPI_COMMIT=35ac13788771aaf06b7174852476baea9321ae36
PROTT5_REPO=Rostlab/prot_t5_xl_half_uniref50-enc
PROTT5_MAIN=94a6abc029ae13029317b140b7424e012bf8dfbf        # refs/main (pytorch_model.bin)
PROTT5_PR1=d53b8ce63df74def1726cc2ca4582fb0f3f42a9d         # refs/pr/1 (model.safetensors, auto-conversion)
PROTT5_BIN_SHA256=7f51ba885541c7dc569d46b796af57cc7a2ba7945107dced4f19d1b5ec091157
PROTT5_SAFETENSORS_SHA256=50e3e39b8ce0fa9f0cb6e07f0d9a94db415d05187c7127d9fc8c4e30c88e94bc
TMBED_URL=https://github.com/BernhoferM/TMbed.git
TMBED_COMMIT=e87e5dd49738766ad3952fe043c25996827c056d       # tag v1.0.2
PFAM_BASE=https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0
declare -A PFAM_MD5=( [Pfam-A.hmm.gz]=743b20dde4c846dfd67ef30913a4c7b3 [Pfam-A.hmm.dat.gz]=13c095351722642b3c51b56d7ecf9a0a [Pfam-A.clans.tsv.gz]=cad135055940e034bdf5adc9a78c82ad )
declare -A LINEAGE_MD5=( [metazoa_odb12.2026-05-22]=47e9ee7ecece9fc9fd39e0da6d5e855b [eukaryota_odb12.2026-05-22]=08fb6d94a1699643c257653b77e05af5 [metazoa_odb10.2024-01-08]=3372747bddabccabfdc291fcd4114899 )

key() { "$PY" -B "$REPO/workflow/lib/adhesome_paths.py" --print "$1" 2>/dev/null; }

if [[ "$MODE" == print ]]; then
  cat <<EOF
# --- exact commands (NOT executed by this script); run from the repository root -------------------------------
# 1. MMseqs2-GPU, release ${MMSEQS_RELEASE} (commit ${MMSEQS_COMMIT}), precompiled CUDA-13 build (needs NVIDIA
#    driver >= the CUDA 13 minimum; glibc >= 2.29). Install anywhere, then set tool_mmseqs in config/paths.local.yml.
mkdir -p "\$HOME/software" && cd "\$HOME/software"
curl -L -o ${MMSEQS_ASSET} https://github.com/soedinglab/MMseqs2/releases/download/${MMSEQS_RELEASE}/${MMSEQS_ASSET}
echo "${MMSEQS_ASSET_SHA256}  ${MMSEQS_ASSET}" | sha256sum -c -
mkdir -p mmseqs-gpu-cuda13 && tar -xzf ${MMSEQS_ASSET} -C mmseqs-gpu-cuda13 --strip-components=1
mmseqs-gpu-cuda13/bin/mmseqs version      # must print ${MMSEQS_COMMIT}
sha256sum mmseqs-gpu-cuda13/bin/mmseqs     # production binary: ${MMSEQS_BIN_SHA256}
cd -
# 2. InterProScan ${IPS_VERSION} (49 GB unpacked; Java 11+ from env adhesome-ipr). = workflow/08_adhesome/00_install_interproscan.sh
mkdir -p data/interpro/dist && cd data/interpro/dist
curl -O ${IPS_URL}.md5          # expected content: ${IPS_MD5}
curl -O ${IPS_URL}              # or: aria2c -x 8 -s 8 ${IPS_URL}
md5sum -c interproscan-${IPS_VERSION}-64-bit.tar.gz.md5
tar -xzf interproscan-${IPS_VERSION}-64-bit.tar.gz -C ..
cd ../interproscan-${IPS_VERSION} && conda run -n adhesome-ipr python3 setup.py -f interproscan.properties && cd ../../..
# 3. PredGPI (GPL-3; never redistributed): = workflow/08_adhesome/12_run_predgpi.sh lines 7-9
git clone ${PREDGPI_URL} data/topology/predgpi && git -C data/topology/predgpi checkout ${PREDGPI_COMMIT}
# 4. ProtT5 encoder for TMbed (HuggingFace ${PROTT5_REPO}); pinned revisions, into the cache of config key prott5_cache
HF_HOME=data/topology/hf_cache conda run -n adhesome-tmbed python -c "from huggingface_hub import snapshot_download as s; s('${PROTT5_REPO}', revision='${PROTT5_MAIN}'); s('${PROTT5_REPO}', revision='${PROTT5_PR1}')"
# 5. TMbed itself is in the lock of env adhesome-tmbed as a pip VCS install:
conda run -n adhesome-tmbed pip install "git+${TMBED_URL}@${TMBED_COMMIT}"
# 6. Pfam 39.0 (= workflow/01_data/fetch.py; md5 from ${PFAM_BASE}/md5_checksums)
for f in Pfam-A.hmm.gz Pfam-A.hmm.dat.gz Pfam-A.clans.tsv.gz Pfam.version.gz; do curl -o data/pfam/\$f ${PFAM_BASE}/\$f; done
# 7. compleasm / BUSCO lineages (OrthoDB; dated files, md5 from https://busco-data.ezlab.org/v5/data/file_versions.tsv)
conda run -n adhesome compleasm download metazoa --odb odb12 -L data/interpro/compleasm_lib
conda run -n adhesome compleasm download eukaryota --odb odb12 -L data/interpro/compleasm_lib
conda run -n adhesome compleasm download metazoa --odb odb10 -L data/assembly_qc/mb_downloads
EOF
  exit 0
fi

# ---------------------------------------------------------------------------------------------- --check
FAIL=0
row() { printf '%-22s %-10s %-44s %s\n' "$1" "$2" "$3" "$4"; [[ "$2" == ok || "$2" == info ]] || FAIL=1; }
md5of() { nice -n 10 md5sum "$1" | cut -d' ' -f1; }
sha256of() { nice -n 10 sha256sum "$1" | cut -d' ' -f1; }
printf '%-22s %-10s %-44s %s\n' item status value detail

# 1. MMseqs2 GPU
M="$(key tool_mmseqs)"
if [[ -n "$M" && -x "$M" ]]; then
  V="$("$M" version 2>/dev/null | head -1)"; H="$(sha256of "$(readlink -f "$M")")"
  if [[ "$V" == "$MMSEQS_COMMIT" && "$H" == "$MMSEQS_BIN_SHA256" ]]; then
    row mmseqs2-gpu ok "$V" "binary sha256 matches the production run ($M -> $(readlink -f "$M"))"
  elif [[ "$V" == "$MMSEQS_COMMIT" || "$V" == *"${MMSEQS_COMMIT:0:5}"* ]]; then
    row mmseqs2-gpu MISMATCH "$V" "same commit but sha256 $H != production GPU binary (CPU conda build on PATH? set tool_mmseqs)"
  else
    row mmseqs2-gpu MISMATCH "${V:-?}" "expected commit $MMSEQS_COMMIT ($M)"
  fi
else
  row mmseqs2-gpu MISSING "-" "tool_mmseqs unresolved: set ADHESOME_TOOL_MMSEQS or config/paths.local.yml"
fi
if command -v nvidia-smi >/dev/null 2>&1; then
  row nvidia-driver info "$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null | head -1)" \
      "$(nvidia-smi 2>/dev/null | grep -o 'CUDA Version: [0-9.]*' | head -1)"
fi

# 2. InterProScan
IPS="$(key interproscan_dir)"; DIST="$(key data_root)/interpro/dist"
if [[ -x "$IPS/interproscan.sh" ]]; then
  row interproscan ok "$(basename "$IPS")" "$IPS/interproscan.sh present"
else
  row interproscan MISSING "-" "interproscan_dir=$IPS has no interproscan.sh"
fi
if [[ -f "$DIST/interproscan-${IPS_VERSION}-64-bit.tar.gz.md5" ]]; then
  REC="$(cut -d' ' -f1 "$DIST/interproscan-${IPS_VERSION}-64-bit.tar.gz.md5")"
  [[ "$REC" == "$IPS_MD5" ]] && row interproscan-md5 ok "$REC" "EBI .md5 file (data/interpro/dist) == pinned value" \
                             || row interproscan-md5 MISMATCH "$REC" "pinned $IPS_MD5"
  if [[ $HASH_LARGE == 1 && -f "$DIST/interproscan-${IPS_VERSION}-64-bit.tar.gz" ]]; then
    T="$(md5of "$DIST/interproscan-${IPS_VERSION}-64-bit.tar.gz")"
    [[ "$T" == "$IPS_MD5" ]] && row interproscan-tarball ok "$T" "local tarball md5" || row interproscan-tarball MISMATCH "$T" "pinned $IPS_MD5"
  else
    row interproscan-tarball info "not hashed" "7 GB tarball; use --hash-large"
  fi
else
  row interproscan-md5 MISSING "-" "$DIST/interproscan-${IPS_VERSION}-64-bit.tar.gz.md5"
fi

# 3. PredGPI
PG="$(key predgpi_dir)"
if [[ -d "$PG/.git" ]]; then
  C="$(git -C "$PG" rev-parse HEAD 2>/dev/null)"
  [[ "$C" == "$PREDGPI_COMMIT" ]] && row predgpi ok "${C:0:12}" "git HEAD of $PG" || row predgpi MISMATCH "$C" "expected $PREDGPI_COMMIT"
else
  row predgpi MISSING "-" "predgpi_dir=$PG is not a git clone"
fi

# 4. ProtT5 weights (HuggingFace cache)
HC="$(key prott5_cache)/hub/models--${PROTT5_REPO/\//--}"
if [[ -d "$HC" ]]; then
  RM="$(cat "$HC/refs/main" 2>/dev/null)"; RP="$(cat "$HC/refs/refs/pr/1" 2>/dev/null)"
  [[ "$RM" == "$PROTT5_MAIN" ]] && row prott5-main ok "${RM:0:12}" "refs/main ($PROTT5_REPO)" || row prott5-main MISMATCH "${RM:-?}" "expected $PROTT5_MAIN"
  [[ "$RP" == "$PROTT5_PR1" ]] && row prott5-pr1 ok "${RP:0:12}" "refs/pr/1 (model.safetensors)" || row prott5-pr1 MISMATCH "${RP:-?}" "expected $PROTT5_PR1"
  for pair in "$PROTT5_BIN_SHA256:pytorch_model.bin" "$PROTT5_SAFETENSORS_SHA256:model.safetensors"; do
    h="${pair%%:*}"; n="${pair##*:}"
    if [[ ! -f "$HC/blobs/$h" ]]; then row "prott5-$n" MISSING "-" "blob $h"; continue; fi
    if [[ $HASH_LARGE == 1 ]]; then
      t="$(sha256of "$HC/blobs/$h")"; [[ "$t" == "$h" ]] && row "prott5-$n" ok "${t:0:12}" "sha256 recomputed" || row "prott5-$n" MISMATCH "$t" "blob name $h"
    else
      row "prott5-$n" ok "${h:0:12}" "blob present (name = LFS sha256; --hash-large recomputes)"
    fi
  done
else
  row prott5 MISSING "-" "$HC"
fi

# 5. TMbed (pip VCS install in env adhesome-tmbed)
CB="$(key conda_base)"; [[ -z "$CB" ]] && CB="$(conda info --base 2>/dev/null)"
DU="$(ls -d "$CB"/envs/adhesome-tmbed/lib/python3*/site-packages/tmbed-*.dist-info/direct_url.json 2>/dev/null | head -1)"
if [[ -n "$DU" ]]; then
  C="$(grep -o '"commit_id": *"[0-9a-f]*"' "$DU" | grep -o '[0-9a-f]\{40\}')"
  [[ "$C" == "$TMBED_COMMIT" ]] && row tmbed ok "${C:0:12}" "pip direct_url.json (env adhesome-tmbed)" || row tmbed MISMATCH "${C:-?}" "expected $TMBED_COMMIT"
else
  row tmbed MISSING "-" "env adhesome-tmbed / tmbed dist-info not found (conda base: ${CB:-?})"
fi

# 6. Pfam 39.0
PF="$(key data_root)/pfam"
for f in "${!PFAM_MD5[@]}"; do
  if [[ -f "$PF/$f" ]]; then
    t="$(md5of "$PF/$f")"; [[ "$t" == "${PFAM_MD5[$f]}" ]] && row "pfam39-$f" ok "$t" "EBI md5_checksums" || row "pfam39-$f" MISMATCH "$t" "expected ${PFAM_MD5[$f]}"
  else
    row "pfam39-$f" MISSING "-" "$PF/$f"
  fi
done

# 7. compleasm/BUSCO lineages
DR="$(key data_root)"
for l in "${!LINEAGE_MD5[@]}"; do
  f="$(ls "$DR"/interpro/compleasm_lib/"$l".tar.gz "$DR"/assembly_qc/mb_downloads/"$l".tar.gz 2>/dev/null | head -1)"
  if [[ -n "$f" ]]; then
    t="$(md5of "$f")"; [[ "$t" == "${LINEAGE_MD5[$l]}" ]] && row "lineage-$l" ok "$t" "BUSCO file_versions.tsv md5 (${f#$REPO/})" || row "lineage-$l" MISMATCH "$t" "expected ${LINEAGE_MD5[$l]}"
  else
    row "lineage-$l" MISSING "-" "no $l.tar.gz under data/interpro/compleasm_lib or data/assembly_qc/mb_downloads"
  fi
done

echo "# $( [[ $FAIL == 0 ]] && echo 'all items verified' || echo 'some items MISSING/MISMATCH' ) (nothing was downloaded or installed)"
exit $FAIL
