#!/usr/bin/env bash
# Locus calling of a NEGATIVE-CONTROL search under the FIXED rule, by running the UNMODIFIED
# rederive_fixed_rule.sh (the code path of the unannotated Peruvian assemblies) inside a "control view" of the
# repository -- no line of the fixed-rule pipeline is duplicated or edited.
#
#   workflow/04_loci_next/negctrl_fixed_rule.sh <view_root> <ctrl_id> <c50_search_dir> <self_search_dir> <genome.fa.gz> "<label>"
#   DRY_RUN=1 ...   print what would be done (the view is not built, nothing is run)
#
# <view_root> (e.g. data/search_validation/negctrl_r2/view) receives
#   workflow/, config/       byte-identical COPIES of this repository's code (sha256-verified after the run against
#                            fixed_rule.json, see below). Copies, not symlinks: every script resolves REPO from its own
#                            location, so all outputs (data/loci_next/<ctrl>/, results/loci_next/<ctrl>/,
#                            results/loci_next/assembly_summary.tsv, r2_key_numbers.tsv) land inside the view and never
#                            in the real results/loci_next/.
#   workflow/04_loci_next/assemblies_r2.tsv = the real registry + one row per control (gff none, gene_pfam none,
#                            controls none, pilot none: exactly like tsol_hua / tsol_pun) -- the ONLY file that differs.
#   data/search/<ctrl>_{c50,self}/  copies of the control hit tables (+ .sha256, saturation.tsv, run.params, timing)
#   data/search/<ctrl>.done, <ctrl>.mito_contigs.txt (empty: mitochondrial contigs were excluded when the control
#                            genome was drawn)
#   data/negctrl_genomes/<ctrl>.fa.gz -> the control genome; read-only symlinks to the frozen reference data the
#                            rule reads (library metadata, Pfam, module-10 detectors/references, support clusters,
#                            results/antigen_family/family_loci.tsv).
# Then runs <view_root>/workflow/04_loci_next/rederive_fixed_rule.sh <ctrl> (bits anchors 63/43, support clusters v1,
# locus Pfam scan, module-10 units, locus_family.py, hc v1 with no gene models, TE/repeat filter, export, RULE.json)
# and `negctrl_r2_summary.py rule-identity`, which FAILS unless every rule file in the view equals fixed_rule.json
# except assemblies_r2.tsv, whose first lines must equal the real registry byte for byte.
# Known, documented difference to tsol_hua/tsol_pun: the module-10 classifier excludes same-species (T. solium)
# reference units by --tag; a control tag is unknown to it, so nothing is excluded (expected to be conservative:
# more reference units can only make an FnIII-like unit easier to label OAF/oncA-like).
# Refuses unless `rule_manifest.py check` is green in the real repository (NEGCTRL_ALLOW_RULE_MISMATCH=1 overrides,
# for smoke tests only; the override is written to <view>/data/loci_next/<ctrl>/negctrl_view.json).
# CPU only, one thread, nice 10 (inherits rederive_fixed_rule.sh). Never writes under data/search or data/loci.
set -euo pipefail
[[ $# -eq 6 ]] || { sed -n '2,8p' "$0"; exit 2; }
VIEW="$1"; CTRL="$2"; C50="$3"; SELF="$4"; GENOME="$5"; LABEL="$6"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO}"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=""
PY="${PY:-python}"
NEXT=workflow/04_loci_next
[[ "${CTRL}" =~ ^negctrl_[A-Za-z0-9_]+$ ]] || { echo "control id must match negctrl_[A-Za-z0-9_]+" >&2; exit 2; }
[[ "${GENOME}" == *.gz ]] || { echo "genome must be gzip-compressed (rederive_fixed_rule.sh gunzips it)" >&2; exit 2; }
for f in "${C50}/$(basename "${C50}").hits.tsv.gz" "${SELF}/$(basename "${SELF}").hits.tsv.gz" "${GENOME}"; do
  [[ -s "${f}" ]] || { echo "missing ${f}" >&2; exit 3; }
done
VIEW_ABS="$(readlink -m "${VIEW}")"
case "${VIEW_ABS}/" in
  "${REPO}/data/search/"*|"${REPO}/data/loci/"*|"${REPO}/results/"*|"${REPO}/workflow/"*) echo "bad view root ${VIEW}" >&2; exit 4;;
esac
log() { echo "[negctrl_fixed_rule ${CTRL} $(date +%H:%M:%S)] $*" >&2; }
MANIFEST_OK=1
"${PY}" -B ${NEXT}/rule_manifest.py check > /dev/null 2>&1 || MANIFEST_OK=0
if [[ "${MANIFEST_OK}" != 1 && "${NEGCTRL_ALLOW_RULE_MISMATCH:-0}" != 1 ]]; then
  echo "REFUSING: rule_manifest.py check is not green in ${REPO} (run it to see which rule file changed)" >&2; exit 5
fi
C50_ID="$(basename "${C50}")"; SELF_ID="$(basename "${SELF}")"
[[ "${C50_ID}" == "${CTRL}_c50" && "${SELF_ID}" == "${CTRL}_self" ]] || {
  echo "search dirs must be named ${CTRL}_c50 and ${CTRL}_self (got ${C50_ID}, ${SELF_ID})" >&2; exit 2; }

if [[ "${DRY_RUN:-0}" == 1 ]]; then
  echo "[view] copy workflow/ config/ -> ${VIEW}/ ; registry row ${CTRL}; copy hit tables of ${C50} ${SELF}; link genome ${GENOME}"
  echo "[rederive] ${VIEW}/workflow/04_loci_next/rederive_fixed_rule.sh ${CTRL}"
  echo "[identity] ${PY} -B ${NEXT}/negctrl_r2_summary.py rule-identity --view ${VIEW} --dataset ${CTRL}"
  exit 0
fi

# ---- 1. code copy (fresh every time: guarantees byte identity with the current tree) ----
mkdir -p "${VIEW}"
rm -rf "${VIEW}/workflow" "${VIEW}/config"
tar --exclude=__pycache__ --exclude='*.pyc' -C "${REPO}" -cf - workflow config | tar -C "${VIEW}" -xf -
ROWS="${VIEW}/negctrl_registry_rows.tsv"
touch "${ROWS}"
awk -F'\t' -v d="${CTRL}" '$1!=d' "${ROWS}" > "${ROWS}.tmp"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${CTRL}" "${CTRL#negctrl_}" "negative control (not an assembly)" "${LABEL}" \
  "data/negctrl_genomes/${CTRL}.fa.gz" none none none none >> "${ROWS}.tmp"
mv "${ROWS}.tmp" "${ROWS}"
cat "${REPO}/${NEXT}/assemblies_r2.tsv" "${ROWS}" > "${VIEW}/${NEXT}/assemblies_r2.tsv"

# ---- 2. read-only reference data (symlinks to files/dirs that the rule only reads) ----
lnk() { mkdir -p "$(dirname "${VIEW}/$1")"; ln -sfn "${REPO}/$1" "${VIEW}/$1"; }
for f in data/library/library_metadata.tsv.gz data/library/self_set_metadata.tsv \
         data/pfam/Pfam-A.hmm data/pfam/Pfam-A.hmm.gz data/pfam/Pfam.version.gz data/pfam/Pfam-A.hmm.dat.gz \
         data/pfam/Pfam-A.clans.tsv.gz data/search_validation/support_clusters/support_clusters.tsv.gz \
         data/antigen_family results/antigen_family/family_loci.tsv; do
  [[ -e "${REPO}/${f}" ]] || { echo "missing reference input ${f}" >&2; exit 3; }
  lnk "${f}"
done
# the decompression stamp of workflow/05_domains/pfam_scan.py is COPIED (33 bytes), never linked: with it the linked
# Pfam-A.hmm is accepted as is (no 3.6 GB re-decompression into the view), and if pfam_scan ever rewrote the stamp it
# would write into the view, not through a link into data/pfam/
rm -f "${VIEW}/data/pfam/Pfam-A.hmm.source_md5"
cp "${REPO}/data/pfam/Pfam-A.hmm.source_md5" "${VIEW}/data/pfam/Pfam-A.hmm.source_md5"

# ---- 3. control search results (copies; the .sha256 is the search script's own when present) ----
mkdir -p "${VIEW}/data/search" "${VIEW}/data/negctrl_genomes"
for SD in "${C50}" "${SELF}"; do
  ID="$(basename "${SD}")"; DST="${VIEW}/data/search/${ID}"; mkdir -p "${DST}/logs"
  H="${SD}/${ID}.hits.tsv.gz"
  if [[ ! -f "${DST}/${ID}.hits.tsv.gz" ]] || ! cmp -s "${H}" "${DST}/${ID}.hits.tsv.gz"; then
    cp "${H}" "${DST}/${ID}.hits.tsv.gz.tmp" && mv "${DST}/${ID}.hits.tsv.gz.tmp" "${DST}/${ID}.hits.tsv.gz"
  fi
  if [[ -f "${H}.sha256" ]]; then
    want="$(awk '{print $1}' "${H}.sha256")"; got="$(sha256sum "${DST}/${ID}.hits.tsv.gz" | awk '{print $1}')"
    [[ "${want}" == "${got}" ]] || { echo "sha256 mismatch for ${H}" >&2; exit 6; }
    cp "${H}.sha256" "${DST}/${ID}.hits.tsv.gz.sha256"
  else  # e.g. a round-1 smoke-test table: no search-written checksum, record one (flagged in negctrl_view.json)
    (cd "${DST}" && sha256sum "${ID}.hits.tsv.gz" > "${ID}.hits.tsv.gz.sha256")
  fi
  for f in "${ID}.saturation.tsv" run.params run.params.sha256 MANIFEST.tsv logs/timing.tsv logs/versions.txt; do
    if [[ -f "${SD}/${f}" ]]; then cp "${SD}/${f}" "${DST}/${f}"; else rm -f "${DST}/${f}"; fi
  done
done
: > "${VIEW}/data/search/${CTRL}.mito_contigs.txt"
touch "${VIEW}/data/search/${CTRL}.done"
ln -sfn "$(readlink -f "${GENOME}")" "${VIEW}/data/negctrl_genomes/${CTRL}.fa.gz"
# fresh locus calling every time (2026-12-13): the step markers of rederive_fixed_rule.sh / rerun_dataset.sh key on
# the command line, not on the code, so outputs of an earlier (e.g. failed or pre-amendment) run would be reused.
# Only this control's directories INSIDE the view are removed (a few MB; ~2 min to recompute).
rm -rf "${VIEW:?}/data/loci_next/${CTRL}" "${VIEW:?}/results/loci_next/${CTRL}"
mkdir -p "${VIEW}/data/loci_next/${CTRL}"
"${PY}" -B - "${VIEW}/data/loci_next/${CTRL}/negctrl_view.json" <<EOF
import json, sys, datetime
json.dump(dict(control="${CTRL}", label="""${LABEL}""", c50_search="$(readlink -f "${C50}")",
               self_search="$(readlink -f "${SELF}")", genome="$(readlink -f "${GENOME}")",
               c50_sha256_written_by_search=$( [[ -f "${C50}/${C50_ID}.hits.tsv.gz.sha256" ]] && echo True || echo False ),
               self_sha256_written_by_search=$( [[ -f "${SELF}/${SELF_ID}.hits.tsv.gz.sha256" ]] && echo True || echo False ),
               rule_manifest_green_in_repo=bool(${MANIFEST_OK}),
               rule_mismatch_override=bool(${NEGCTRL_ALLOW_RULE_MISMATCH:-0}),
               built_at=datetime.datetime.now().astimezone().isoformat(timespec="seconds")),
          open(sys.argv[1], "w"), indent=1)
EOF

# ---- 4. the fixed-rule pipeline itself, unmodified ----
log "rederive_fixed_rule.sh ${CTRL} in ${VIEW}"
PY="${PY}" bash "${VIEW}/${NEXT}/rederive_fixed_rule.sh" "${CTRL}"

# ---- 5. proof that the view ran the fixed-rule code ----
"${PY}" -B ${NEXT}/negctrl_r2_summary.py rule-identity --view "${VIEW}" --dataset "${CTRL}" \
    --out "${VIEW}/data/loci_next/${CTRL}/negctrl_rule_identity.tsv"
log "done: ${VIEW}/results/loci_next/${CTRL}/${CTRL}.loci_final.tsv"
