# Reproducing the v2 study from a clean clone (review points R3-02, R3-03, R3-32)

Status 2026-12-12 (round-1 integration): the entry point, the path configuration, the environment locks and the
deposit plan exist; the machine-path rewrite has been applied to every module except the production-driver directories
(`workflow/03_search`, `04_loci`, `07_run`) and `workflow/11_integration` (commands below; inventory:
`manifests/repo_abs_paths_inventory.tsv`). Overview of the stages (18 rows incl. 08b, 09b, 11a, 12, 13, 14):
`workflow/README.md`.

## Clean-clone steps

1. **Clone** the repository at the release tag (code DOI: `docs/METHODS_STATEMENTS.md`, placeholder until upload).
2. **Conda environments** (linux-64), exact from the locks (`envs/README.md`):
   ```bash
   for e in adhesome adhesome-quant adhesome-ipr adhesome-deepsig adhesome-tmbed adhesome-ortho adhesome-antigen adhesome-reads; do
     conda create -y -n "$e" --file "envs/$e.explicit.txt"
   done
   conda run -n adhesome-tmbed pip install -r envs/adhesome-tmbed.pip.txt
   python workflow/repo_tools/sync_envs.py --check          # 0 drift findings expected
   ```
3. **Tools and data outside conda**: `bash envs/install_external_tools.sh --print-commands` and run the printed
   commands you need (MMseqs2-GPU only for stages 03/07; InterProScan, PredGPI, ProtT5 for stage 08); then
   `bash envs/install_external_tools.sh --check`.
4. **Machine paths**: `cp config/paths.local.yml.example config/paths.local.yml`, edit (at least `conda_base`,
   `tool_mmseqs`, `scratch_dir`), then `python workflow/lib/adhesome_paths.py --check` (`config/paths.README.md`).
5. **Smoke test, no data, no GPU (≈ 1 min)**: `make demo` (= `pytest tests/v2 -q -k synth`: the synthetic truth set
   through the CPU search and locus code) and `pytest` (default safe collection).
6. **Plan**: `bash workflow/run_all.sh --list` and `bash workflow/run_all.sh --dry-run` (inputs present/missing per
   stage, tools resolved; runs nothing).
7. **Inputs**: either download the deposit (Zenodo records Z1–Z3, `docs/DEPOSIT_PLAN.md`) into the same paths and
   verify with `manifests/repo_deposit_manifest.tsv` (`sha256sum -c`), or regenerate: stage 01
   (`bash workflow/run_all.sh --execute --stage 01_data`).
8. **Run** stage by stage in the order of `workflow/stages.tsv`, e.g.
   `bash workflow/run_all.sh --execute --stage 05_domains`, `--execute --from 08_adhesome --to 09_orthology --gpu`.
   Rows of `workflow/stages.tsv` are in execution order. Stages 00, 04 and 10 have no single command (README of the
   module). Step-level cycles that the row order cannot express (06 <-> 10, 08 <-> 14, 08b <- 08's compleasm lineage
   files, 11 -> 14, 09b after 14) are listed under the stage table in `workflow/README.md`. Stage 07 (≈ 10–13 h per
   assembly on one RTX 5090) can be skipped by using the deposited hit tables (Z2) and re-deriving loci on a CPU with
   `workflow/04_loci[_next]`. Stage 11a (gene models, `workflow/11_integration/gene_models/run_all.sh`) runs before 11.
9. **Check** against the deposited key numbers: `results/integrated/key_numbers.tsv` (module 11 re-run ≈ 2 min).

## What cannot be reproduced without the deposit

* **The library (stage 02)**: UniProt REST queries return release 2026_04 only until the next UniProt release;
  afterwards `workflow/02_library/run_all.sh` builds a different library. Use Z1.
* **The production search (stages 03/07)** without an NVIDIA GPU and the MMseqs2 GPU build (CPU mode `GPU=0`
  exists but is much slower). The deposited hits/alnseq tables (Z2) and, if deposited, the resultDBs make every
  downstream step CPU-only.
* **InterProScan-based calls (stage 08)** need the 49 GB InterProScan 5.78-109.0 installation (EBI keeps old
  versions on its FTP; md5 pinned); the deposited `.ips.tsv.gz` (Z3) avoid it.
* Analyses quoted without a recorded command (R3-41 checklist in `docs/METHODS_STATEMENTS.md`).
* Raw reads are not deposited (SRA/ENA; run accessions with md5 in `manifests/{rnaseq,xspecies,reads}_*`).

## Rewrite of absolute paths (R3-02) — applied 2026-12-12 except module 11 and the driver directories

**State 2026-12-12 (round-1 integration).** Re-tested on a fresh scratch copy of the code tree (`workflow/`, `tests/`,
`config/`, `envs/`, `src/`, `Makefile`, `pytest.ini`, `conftest.py`): all non-driver groups incl. module 11 applied =
92 files / 108 lines; 33 changed `.py` compile, 44 changed `.sh` pass `bash -n`; a second run changes nothing;
`pytest tests/v2` 131 passed / 4 skipped before and after. Applied for real to modules 00, 01, 02, 05, 06, 08 (incl.
08b), 09, 10, 12, 13, 14, `workflow/repo_tools/write_search_code_manifest.py` and `tests/`: 89 files / 105 lines
(31 `.py` compile, 44 `.sh` pass `bash -n`; module tests + `tests/v2`: 274 passed, 3 skipped). Hand corrections
after the tool: `write_search_code_manifest.py` resolves `tool_mmseqs` / `conda_base` through
`workflow/lib/adhesome_paths.py` (the generic rule would have fingerprinted the CPU `mmseqs` on PATH) and no longer
fingerprints the git-ignored `config/paths.local.yml`; the skip reason of `tests/test_mmseqs_gpu.py`; the wording of
`workflow/12_reads/AUDIT_rerun.md` item 2. `config/paths.local.yml` was created from the example on the study machine
(git-ignored) so that `python workflow/lib/adhesome_paths.py --check` resolves every key and
`write_search_code_manifest.py --check` reports 0 differences. Behaviour of the rewritten scripts: shell scripts take
conda from `ADHESOME_CONDA_BASE` or `conda info --base` (so `conda` must be on PATH, e.g. its `condabin`, or
`ADHESOME_CONDA_BASE` set); Python scripts from `ADHESOME_CONDA_BASE` or `$CONDA_EXE` (set by any `conda activate`);
tools from `ADHESOME_TOOL_<NAME>` first.

Still to do (exact commands):
```bash
# module 11, after the integration agents have finished editing it (0 occurrences left on 2026-12-12 09:20;
# the dry run below must stay empty -- apply only if it is not):
python workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/11_integration/*' --list-out /tmp/m11.txt   # review
python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --only 'workflow/11_integration/*'
# driver directories, only after the production driver has finished all four assemblies (group 3 below)
```

Original staging notes (kept for the record):

Tool: `workflow/repo_tools/rewrite_abs_paths.py` (dry run by default; idempotent; refuses
`workflow/03_search|04_loci|07_run` unless `--allow-driver-dirs` and the driver lock is free; never touches
keep-as-record lines). Plan per file: `manifests/repo_abs_paths_rewrite_plan.tsv`; every occurrence with kind,
owner and proposed replacement: `manifests/repo_abs_paths_inventory.tsv`. The rules keep behaviour on the study
machine unchanged (same binaries of the same environments, resolved from `ADHESOME_CONDA_BASE` or
`conda info --base`/`CONDA_EXE`, overridable per tool with `ADHESOME_TOOL_<NAME>`).

Tested 2026-12-12 on a scratch copy (code only; log:
`/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/repoB/work/scratch_test.log`):
112 files / 128 lines rewritten + 15 `import os` lines added; all 36 changed `.py` compile, all 59 changed `.sh` pass
`bash -n`; second run changes nothing; residual absolute paths only in 3 keep-as-record lines; identical result
with Python 3.11 (conda) and 3.13 (system). `pytest tests/v2` on the same fresh copy: 129 passed / 4 skipped before
and after the rewrite (real repository: 130 passed / 3 skipped; the extra skip in the copy is `test_next_te`, which
needs `data/pfam/`, absent from a code-only copy).

Always look at the dry-run diff first, from the repository root:

```bash
python workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/06_expression/*' | less     # example: one module
```

**Group 1 — `_next` copies (5 files, 5 lines; the owner of `03_search_next`/`04_loci_next` applies them):**
`workflow/03_search_next/{negative_control_gpu.sh,negctrl_kmer_search.sh,saturation_uncapped_check.sh,lib/common.sh}`,
`workflow/04_loci_next/build_support_clusters.py`.
```bash
python workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/03_search_next/*' --only 'workflow/04_loci_next/*'
python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --only 'workflow/03_search_next/*' --only 'workflow/04_loci_next/*'
```

**Group 2 — after the other teams have finished (101 files, 115 lines: modules 00, 01, 02, 05, 06, 08–14,
`workflow/repo_tools/write_search_code_manifest.py`, `tests/v2/conftest.py`, legacy `tests/test_mmseqs_gpu.py`):**
```bash
G2=(--only 'workflow/00_env/*' --only 'workflow/01_data/*' --only 'workflow/02_library/*' --only 'workflow/05_domains/*'
    --only 'workflow/06_expression/*' --only 'workflow/08_adhesome/*' --only 'workflow/09_orthology/*'
    --only 'workflow/10_antigen_family/*' --only 'workflow/11_integration/*' --only 'workflow/12_reads/*'
    --only 'workflow/13_xspecies_expression/*' --only 'workflow/14_host_interface/*'
    --only 'workflow/repo_tools/write_search_code_manifest.py' --only 'tests/*')
python workflow/repo_tools/rewrite_abs_paths.py "${G2[@]}" > /tmp/g2.diff          # review
python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet "${G2[@]}"
```
Note: `write_search_code_manifest.py` records the sha256 of the production binary; after its rewrite run it with
`ADHESOME_TOOL_MMSEQS` set to the GPU build.

**Group 3 — after the production driver has finished (6 files, 8 lines):** `workflow/03_search/{README.md,lib/common.sh}`,
`workflow/07_run/{README.md,postprocess_domains.sh,run_all_genomes.sh,run_completeness.sh}` (`workflow/04_loci` has
none). Commit the tree first (`docs/COMMIT_PLAN.md`): these files are fingerprinted in
`manifests/search_code_manifest.tsv` and the run records; regenerate the manifest afterwards.
```bash
python workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/03_search/*' --only 'workflow/07_run/*'
python workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --allow-driver-dirs --only 'workflow/03_search/*' --only 'workflow/07_run/*'
python -B workflow/repo_tools/write_search_code_manifest.py      # refresh the code fingerprint (teammate's tool)
```

**After any group:**
```bash
python workflow/repo_tools/rewrite_abs_paths.py --inventory manifests/repo_abs_paths_inventory.tsv \
    --plan manifests/repo_abs_paths_rewrite_plan.tsv --quiet       # remaining occurrences
git diff --stat; for f in $(git diff --name-only -- '*.py'); do python -m py_compile "$f"; done
for f in $(git diff --name-only -- '*.sh'); do bash -n "$f"; done
pytest tests/v2 -q
```

Keep-as-record (never rewritten): `prefix:` lines of `workflow/{06_expression,12_reads}/environment.lock.yml`, the
header of `workflow/00_env/VERSIONS.txt`, `config/paths.local.yml.example`, `envs/*`, `docs/DEPOSIT_PLAN.md`.
