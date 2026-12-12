#!/usr/bin/env bash
# 00_env.sh - create the conda env "adhesome-reads" used by workflow/12_reads (agents A and B).
# Usage: bash workflow/12_reads/00_env.sh [--from-spec | --versions-only]
#   default         : create the env from the pinned spec environment.yml if it does not exist, re-export the lock
#                     files, write the tool-version table, smoke test
#   --from-spec     : as default, but a missing env is solved from the unpinned spec (env_spec_unpinned.yml)
#   --versions-only : only (re)write the tool-version table (no env creation, no lock export, no smoke test);
#                     output path TOOL_VERSIONS_OUT (default manifests/reads_tool_versions.tsv)
# Writes: environment.lock.yml, environment.explicit.txt, manifests/reads_tool_versions.tsv, data/reads/ENV_READY
# The tool-version table has, per package: conda version/build/channel, the version the tool itself reports
# (version_reported_by_tool, reported_by = the query) and a note (`consistent`, or the known mismatch:
# bwa-mem2 package 2.3 reports 2.2.1, barrnap 1.10.6 reports 1.10.5, genomescope2 2.0.1 prints 2.0).
set -euo pipefail
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
CONDA=${CONDA:-$(command -v conda 2>/dev/null || echo "${CONDA_EXE:-conda}")}  # override: CONDA=/path/to/conda
ENV=adhesome-reads
W="$REPO/workflow/12_reads"
mkdir -p "$REPO/data/reads/logs"

MODE=full; [[ "${1:-}" == "--versions-only" ]] && MODE=versions
TV_OUT=${TOOL_VERSIONS_OUT:-$REPO/manifests/reads_tool_versions.tsv}
CL="$REPO/data/reads/logs/00_conda_list.txt"
if [[ $MODE == full ]]; then
  if ! "$CONDA" env list | awk '{print $1}' | grep -qx "$ENV"; then
    spec="$W/environment.yml"; [[ "${1:-}" == "--from-spec" ]] && spec="$W/env_spec_unpinned.yml"
    nice -n 10 "$CONDA" env create --solver libmamba -f "$spec" > "$REPO/data/reads/logs/00_env_create.log" 2>&1
  fi
  "$CONDA" env export -n "$ENV" > "$W/environment.lock.yml"
  "$CONDA" list -n "$ENV" --explicit --md5 > "$W/environment.explicit.txt"
  "$CONDA" list -n "$ENV" > "$CL"
else
  CL="$(mktemp)"; trap 'rm -f "$CL" "$CL.tv"' EXIT
  "$CONDA" list -n "$ENV" > "$CL"
fi
B="$(dirname "$("$CONDA" run -n "$ENV" which samtools)")"

PKGS="python bwa-mem2 samtools bcftools htslib mosdepth fastp sra-tools seqkit bedtools minimap2 freebayes whatshap kmer-jellyfish genomescope2 barrnap blast diamond mafft numpy pandas scipy statsmodels matplotlib pysam biopython pyfaidx entrez-direct pigz"
{
  printf "tool\tversion\tbuild\tchannel\thow_obtained\n"
  for p in $PKGS; do
    awk -v p="$p" '$1==p{printf "%s\t%s\t%s\t%s\tconda env adhesome-reads (bioconda/conda-forge, libmamba solver; see workflow/12_reads/environment.lock.yml)\n",$1,$2,$3,$4}' "$CL"
  done
} > "$CL.tv"
# add the version each tool reports itself (env bin first on PATH: barrnap needs the env's perl)
PATH="$B:$PATH" "$B/python" -I - "$CL.tv" "$TV_OUT" <<'PY'
import re, subprocess, sys
# package -> (query shown in the table, command run, regex capturing the reported version)
Q = {
    "python": ("python --version", "python --version", r"Python (\S+)"),
    "bwa-mem2": ("bwa-mem2 version", "bwa-mem2 version", r"(?m)^(\d\S*)$"),
    "samtools": ("samtools --version", "samtools --version", r"(?m)^samtools (\S+)"),
    "bcftools": ("bcftools --version", "bcftools --version", r"(?m)^bcftools (\S+)"),
    "htslib": ("bcftools --version (htslib line)", "bcftools --version", r"Using htslib (\S+)"),
    "mosdepth": ("mosdepth --version", "mosdepth --version", r"mosdepth (\S+)"),
    "fastp": ("fastp --version", "fastp --version", r"fastp (\S+)"),
    "sra-tools": ("fasterq-dump --version", "fasterq-dump --version", r"fasterq-dump : (\S+)"),
    "seqkit": ("seqkit version", "seqkit version", r"seqkit (\S+)"),
    "bedtools": ("bedtools --version", "bedtools --version", r"bedtools (\S+)"),
    "minimap2": ("minimap2 --version", "minimap2 --version", r"(?m)^(\S+)$"),
    "freebayes": ("freebayes --version", "freebayes --version", r"version:\s+(\S+)"),
    "whatshap": ("whatshap --version", "whatshap --version", r"(?m)^(\S+)$"),
    "kmer-jellyfish": ("jellyfish --version", "jellyfish --version", r"jellyfish (\S+)"),
    "genomescope2": ("genomescope2 --version", "genomescope2 --version", r"GenomeScope (\S+)"),
    "barrnap": ("barrnap --version (env bin on PATH; needs the env's perl)", "barrnap --version", r"barrnap (\S+)"),
    "blast": ("blastn -version", "blastn -version", r"blastn: (\S+)"),
    "diamond": ("diamond version", "diamond version", r"diamond version (\S+)"),
    "mafft": ("mafft --version", "mafft --version", r"(?m)^(v\S+)"),
    "entrez-direct": ("efetch -version", "efetch -version", r"(?m)^(\S+)$"),
    "pigz": ("pigz --version", "pigz --version", r"pigz (\S+)"),
}
for mod, pkg in [("numpy", "numpy"), ("pandas", "pandas"), ("scipy", "scipy"), ("statsmodels", "statsmodels"),
                 ("matplotlib", "matplotlib"), ("pysam", "pysam"), ("Bio", "biopython"), ("pyfaidx", "pyfaidx")]:
    Q[pkg] = (f"python -c 'import {mod}; print(__version__)'", f"python -c 'import {mod}; print({mod}.__version__)'",
              r"(?m)^(\S+)$")
# known, documented differences between the package version and the version string the tool prints
KNOWN = {
    ("bwa-mem2", "2.3", "2.2.1"): "MISMATCH: bioconda package 2.3 installs a binary that reports 2.2.1; BAM @PG headers "
                                  "record VN:2.2.1. Cite as 'bwa-mem2 2.2.1 (bioconda package 2.3, build he70b90d_0)'.",
    ("genomescope2", "2.0.1", "2.0"): "package 2.0.1; the script prints 2.0 (no patch level). Not used in any result.",
    ("barrnap", "1.10.6", "1.10.5"): "MISMATCH: bioconda package 1.10.6; the barrnap script reports 1.10.5. barrnap was "
                                     "not run by default (README_depth.md).",
}
def norm(v):
    return re.sub(r"(-r\d+|\+)$", "", v.lstrip("v"))
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
out = ["\t".join(rows[0] + ["version_reported_by_tool", "reported_by", "note"])]
for r in rows[1:]:
    pkg, ver = r[0], r[1]
    label, cmd, rx = Q[pkg]
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=300)
    m = re.search(rx, p.stdout + "\n" + p.stderr)
    rep = m.group(1) if m else "NOT_REPORTED"
    if norm(rep) == ver:
        note = "consistent"
    else:
        note = KNOWN.get((pkg, ver, rep), f"MISMATCH: package {ver}; the tool reports {rep}")
    out.append("\t".join(r + [rep, label, note]))
with open(sys.argv[2], "w") as fh:
    fh.write("\n".join(out) + "\n")
PY
[[ $MODE == full ]] && rm -f "$CL.tv"
[[ $MODE == versions ]] && { echo "wrote $TV_OUT"; exit 0; }

# smoke test
for t in bwa-mem2 samtools bcftools mosdepth fastp prefetch fasterq-dump vdb-validate seqkit bedtools minimap2 freebayes whatshap jellyfish genomescope2 barrnap blastn diamond mafft efetch pigz; do
  [[ -x "$B/$t" ]] || { echo "missing $t" >&2; exit 1; }
done
"$B/python" -c "import numpy,pandas,scipy,statsmodels,matplotlib,pysam,Bio,pyfaidx"
touch "$REPO/data/reads/ENV_READY"
echo "env $ENV ready at $(dirname "$B")"
