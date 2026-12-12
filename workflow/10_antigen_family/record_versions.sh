#!/usr/bin/env bash
# Regenerate workflow/10_antigen_family/VERSIONS.txt by calling every binary that module 10 (scripts 01-15, 20-49,
# figures) uses.  Read-only: installs nothing.  Run from the repository root:
#   bash workflow/10_antigen_family/record_versions.sh > workflow/10_antigen_family/VERSIONS.txt
set -uo pipefail
C="${ADHESOME_CONDA_BASE:-$(conda info --base)}"/envs
A=$C/adhesome/bin; X=$C/adhesome-antigen/bin; S=$C/adhesome-deepsig/bin
first() { "$@" 2>&1 | sed -n '1p'; }          # whole output captured first: no SIGPIPE from head
grepv() { local p=$1; shift; "$@" 2>&1 | grep -m1 -E "$p"; }
row() { printf '%-16s %-18s %s\n' "$1" "$2" "$3"; }
echo "## module 10 tool versions, recorded $(date -u +%Y-%m-%dT%H:%MZ) by record_versions.sh (binaries called directly)"
echo "## tool            env                version string"
row HMMER            adhesome         "$(grepv '^# HMMER' $A/hmmsearch -h)"
row Easel            adhesome         "$(grepv 'Easel' $A/esl-translate -h)"
row MMseqs2          adhesome         "$($A/mmseqs version 2>&1)"
row mcl              adhesome         "$(first $A/mcl --version)"
row MAFFT            adhesome         "$($A/mafft --version 2>&1 | tr -d '\n')"
row MUSCLE5          adhesome-antigen "$(grepv 'muscle' $X/muscle -version)"
row MUSCLE3          adhesome         "$(grepv 'MUSCLE' $A/muscle -version) (not used by 40_; MUSCLE 5 is)"
row FAMSA            adhesome         "FAMSA $(grepv 'version' $A/famsa | sed 's/^ *//')"
row trimAl           adhesome         "$(grepv 'trimAl' $A/trimal --version)"
row IQ-TREE          adhesome         "$(grepv 'IQ-TREE' $A/iqtree3 --version)"
row miniprot         adhesome         "$($A/miniprot --version 2>&1)"
row BLAST+           adhesome         "$(first $A/blastp -version)"
row hhsuite          adhesome-antigen "$(grepv '^HHalign' $X/hhalign -h)"
row seqkit           adhesome         "$($A/seqkit version 2>&1)"
row NCBI-datasets    adhesome         "$($A/datasets --version 2>&1)"
row minimap2         adhesome-antigen "$($X/minimap2 --version 2>&1)"
row samtools         adhesome-antigen "$(first $X/samtools --version)"
row HISAT2           adhesome-antigen "$(first $X/hisat2 --version | sed 's#.*/##')"
row StringTie        adhesome-antigen "$($X/stringtie --version 2>&1)"
row EMBOSS           adhesome-antigen "EMBOSS $(PATH=$X:$PATH embossversion -auto 2>/dev/null) (sigcleave)"
row PAML             adhesome-antigen "$($C/../bin/conda list -n adhesome-antigen '^paml$' 2>/dev/null | awk '!/^#/{print $1, $2}') (only dat/lg.dat used)"
row bedtools         adhesome-antigen "$($X/bedtools --version 2>&1)"
row DeepSig          adhesome-deepsig "$($C/../bin/conda list -n adhesome-deepsig '^deepsig$' 2>/dev/null | awk '!/^#/{print $1, $2}') (module 08 env, read-only)"
echo "## python (env adhesome)"
$A/python3 -I -c 'import sys, importlib
mods = ["pandas", "numpy", "scipy", "sklearn", "matplotlib", "Bio", "pytest"]
out = ["python " + sys.version.split()[0]]
for m in mods:
    try:
        out.append(f"{m} {importlib.import_module(m).__version__}")
    except Exception as e:
        out.append(f"{m} NA")
print("  ".join(out))'
