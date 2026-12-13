#!/usr/bin/env bash
# Round 2 (S2-03 / S2-04), EVIDENCE COLLECTION layer: needs network (NCBI E-utilities), the EST FASTA / PAF, the 35
# RNA-seq BAMs and the four assemblies (r2a_05: whole-contig colinearity, minimap2 -x asm10, env adhesome-quant; r2a_06: S1-14
# mixed-architecture models, also the module-13 tmul / emul genome BAMs); writes working files to data/gene_models_r2/ (< 1 GB) and freezes the
# family-relevant evidence into workflow/11_integration/gene_models/inputs_round2/ (the bundle; MANIFEST.tsv).
# The grading layer (e10-e14, called by run_all.sh) reads only the bundle and the round-1 tables.
# Usage: bash workflow/11_integration/gene_models/run_r2_evidence.sh [--no-fetch]
#   --no-fetch  re-use the GenBank flatfiles already in data/gene_models_r2/genbank/ (no network)
# One CPU thread (minimap2 -t 1, blastn -num_threads 1, pysam single process), nice -n 10, CUDA_VISIBLE_DEVICES="".
set -euo pipefail
W=$(cd "$(dirname "$0")" && pwd)
R=$(cd "$W/../../.." && pwd)
if [[ -n "${CONDA_EXE:-}" ]]; then CB=$(cd "$(dirname "$CONDA_EXE")/.." && pwd); else CB=$(conda info --base); fi
source "$CB/etc/profile.d/conda.sh"
conda activate "${ADHESOME_ENV_READS:-adhesome-reads}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
cd "$R"
mkdir -p data/gene_models_r2
echo "== r2a_01_genbank" >&2; nice -n 10 python3 "$W/r2a_01_genbank.py" "$@"
echo "== r2a_02_align" >&2;   nice -n 10 python3 "$W/r2a_02_align.py"
echo "== r2a_03_rnaseq" >&2;  nice -n 10 python3 "$W/r2a_03_rnaseq.py"
echo "== r2a_04_bundle" >&2;  nice -n 10 python3 "$W/r2a_04_bundle.py"
echo "== r2a_05_colinearity" >&2; nice -n 10 python3 "$W/r2a_05_colinearity.py"
# triage S1-14: read evidence at the 24 gene models that combine OAF and oncA-like units (T. solium 35 BAMs, module-13
# tmul / emul genome BAMs; ~10 s); needs data/gene_models_r2/uniprot/A0ACN2YQD6.json and data/gene_models_r2/mixed/ena/ (fetched once)
echo "== r2a_06_mixed_architecture" >&2; nice -n 10 python3 "$W/r2a_06_mixed_architecture.py"
