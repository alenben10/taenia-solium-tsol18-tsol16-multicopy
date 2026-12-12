#!/usr/bin/env bash
# Install InterProScan 5.78-109.0 (official EBI distribution; latest IPS5 release, June 2026,
# InterPro 109.0 member-DB data bundled) under data/interpro/ (git-ignored).
# Java: env adhesome-ipr (openjdk 17, python 3.11, perl). Idempotent.
set -euo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd)
V=5.78-109.0
D=$R/data/interpro/dist
URL=http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/$V/interproscan-$V-64-bit.tar.gz
mkdir -p "$D"; cd "$D"
[[ -s interproscan-$V-64-bit.tar.gz.md5 ]] || curl -s -A "Mozilla/5.0 (generic)" -O "$URL.md5"
if ! md5sum -c --status interproscan-$V-64-bit.tar.gz.md5 2>/dev/null; then
  # aria2c from env adhesome-quant (8 connections; https handshake failed on this host -> http + md5)
  "${ADHESOME_TOOL_ARIA2C:-${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/adhesome-quant/bin/aria2c}" -x 8 -s 8 -k 50M --file-allocation=none \
     --max-tries=30 --retry-wait=10 -U "Mozilla/5.0 (generic)" -d "$D" "$URL"
  md5sum -c interproscan-$V-64-bit.tar.gz.md5
fi
if [[ ! -x $R/data/interpro/interproscan-$V/interproscan.sh ]]; then
  tar -xzf interproscan-$V-64-bit.tar.gz -C "$R/data/interpro"
  source "${ADHESOME_CONDA_BASE:-$(conda info --base)}"/etc/profile.d/conda.sh; conda activate adhesome-ipr
  cd "$R/data/interpro/interproscan-$V"
  # index the HMM libraries (official setup step)
  python3 setup.py -f interproscan.properties
fi
