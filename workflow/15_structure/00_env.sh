# Source this file (bash) before any step of module 15. No HF token is ever sent.
R="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome-structure
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HF_HOME="$R/data/structure/hf_cache" HF_HUB_DISABLE_IMPLICIT_TOKEN=1 HF_HUB_DISABLE_TELEMETRY=1
unset HF_TOKEN HUGGING_FACE_HUB_TOKEN
export W="$R/workflow/15_structure" N="nice -n 10"
