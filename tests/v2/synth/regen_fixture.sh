#!/usr/bin/env bash
# Regenerate the frozen MMseqs2-GPU hit tables used by the fast tests (needs mmseqs + GPU).
#   tests/v2/synth/regen_fixture.sh [workdir]
# Then update SYNTH_GENOME_SHA256 / SYNTH_DB_SHA256 in tests/v2/conftest.py (printed at the end).
set -euo pipefail
main() {
V2="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO="$(cd "${V2}/../.." && pwd)"
W="${1:-$(mktemp -d)}"
PY="${PYTHON_BIN:-python3}"
"${PY}" "${V2}/synth/make_synth_v2.py" "${W}/synth"
bash "${REPO}/workflow/03_search/build_target_db.sh" "${W}/synth/db.faa" "${W}/db/synth"
bash "${REPO}/workflow/03_search/build_target_db.sh" "${W}/synth/self.faa" "${W}/db/self"
MAX_SEQS=100 bash "${REPO}/workflow/03_search/run_translated_search.sh" synth_main "${W}/synth/genome.fna" "${W}/db/synth" "${W}/runs"
bash "${REPO}/workflow/03_search/run_translated_search.sh" synth_self "${W}/synth/genome.fna" "${W}/db/self" "${W}/runs"
cp "${W}/runs/synth_main/synth_main.hits.tsv.gz" "${V2}/data/synth_main.hits.tsv.gz"
cp "${W}/runs/synth_self/synth_self.hits.tsv.gz" "${V2}/data/synth_self.hits.tsv.gz"
echo "SYNTH_GENOME_SHA256 = \"$(sha256sum "${W}/synth/genome.fna" | cut -d' ' -f1)\""
echo "SYNTH_DB_SHA256 = \"$(sha256sum "${W}/synth/db.faa" | cut -d' ' -f1)\""
}
main "$@"
