# Reproducing the *Taenia solium* multi-copy antigen and OAF analysis from a clean clone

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
   through the CPU search and locus code) and `pytest` (default safe collection). With the smoke bundle (deposit
   item): `make smoke` runs the integration itself from frozen inputs (section "Smoke test of the integration").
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

## Smoke test of the integration (S3-26, reduced form)

`make smoke` (= `bash tests/smoke/run_smoke.sh`; env `adhesome` active: python, pandas, numpy, scipy, statsmodels;
no minimap2, DeepSig/TMbed, GPU or network; about 1 min on one core) runs workflow/11_integration from a frozen
bundle of its inputs and checks the result. Stages, each printed as PASS/FAIL, the first FAIL stops the run:

1. **bundle**: `data/smoke/adhesome_smoke_bundle.tar.xz` (or `ADHESOME_SMOKE_BUNDLE=<archive or extracted dir>`)
   must have the sha256 of `tests/smoke/BUNDLE.tsv`. Missing archive: exit 2 with instructions (nothing is fetched).
2. **manifest**: a new temporary run root = a copy of the clone's `workflow/` (code only; documents such as
   `README*.md` are scanned by module 11 as inputs and come from the bundle) + the extracted bundle; every one of the
   388 bundle files must match `tests/smoke/MANIFEST.sha256`. Code that differs from `tests/smoke/CODE.sha256` is
   listed as a warning only.
3. **run**: `bash workflow/11_integration/run_all.sh --outdir <empty temp dir> --skip-mapping` in the run root,
   without any `ADHESOME_*` override: every input is read from the verified bundle, never from the live `results/` or
   `data/` of the clone (checked: the smoke run passes with the clone's `results/` and `data/` removed). Exit status
   and last step must equal `tests/smoke/expected/outcome.tsv`.
4. **values**: every key value equals `tests/smoke/expected/key_numbers.tsv` (1,029 keys).
5. **outputs**: sha256 of 11 outputs (`tests/smoke/expected/outputs.sha256`: family counts by species, adhesome
   classes, master table and data dictionary, comparative statistics, antigen-family counts, consistency issues,
   figure/table plan, numbers-lint report and summary, SYNTHESIS.md).

Exit 0 PASS, 1 FAIL, 2 not run. Wall time measured on the study machine: about 40 s (31-38 s of it module 11).

**The bundle.** Cut by `workflow/repo_tools/build_smoke_bundle.py`: module 11 is run once under a Python
file-access tracer; every file it opens, stats or matches with a glob below the repository root (also through the
shadow roots of the module-08/09 scripts) forms the read closure: 72 code files under `workflow/` (from the clone)
and 388 input files, 512 MB uncompressed (results tables of modules 05-15, proteomes and topology predictions of
the comparator species, the WBPS genome and annotation, the DIAMOND/minimap2 caches of module 11, `config/frozen/`,
manifests, documents) = 139 MB as tar.xz, too large for git (> 25 MB): the archive is a deposit item (row
`data/smoke/*.tar.xz` in `workflow/repo_tools/deposit_blocks.tsv`, record Z5). Inputs are not reduced to extracts:
module 11 aggregates over whole proteomes and tables, and its code paths are not changed for the smoke test.
`tests/smoke/CLOSURE.tsv` lists every closure file with bytes, sha256, class (input/code), git status at the cut
(tracked / commit candidate / ignored) and the kind of access. Current cut (`tests/smoke/BUNDLE.tsv`): inputs of the
T0 snapshot of 2026-12-12 13:24 (results/, manifests/, reviews/, docs/; data/ files verified unchanged since T0 by
mtime) with the current code and `config/frozen` (freeze1). In that consistent state step 11 (numbers lint) stops
with exit 1 on three stale claim anchors (C092, C094, C096 on `results/antigen_family/SUMMARY.md`); this is recorded
as the expected outcome (`expected/outcome.tsv`, with the reason), so steps 12 and 9b and the module tests are not
reached by this cut. The figure-data check of `workflow/18_figures` (`check_numbers.py`) is not part of the smoke
run: it compares the lint records under `figures/` and `tables/` with the live key-number tables at fixed repository
paths (no output-root override), and those records did not exist at the cut.

**Re-cut (final-integration lead, at the tag):** `make smoke-bundle` (= `build_smoke_bundle.py` on the working tree:
traced run into a temp dir, new `MANIFEST.sha256`/`CODE.sha256`/`CLOSURE.tsv`/`BUNDLE.tsv`/`expected/`, new
archive, verification run; `tests/smoke/` is replaced only if the verification passes; about 5 min, of which 3-4 min
are xz compression). Until it is re-cut, `make smoke` fails legitimately when (i) module-11 code, or a script it runs
(module 08 `51_comparative_effects.py`, module 09 `13_enrichment_prespecified.py`), changes a key value or one of the
11 listed outputs, (ii) the lint outcome changes (e.g. after the three claims are re-anchored: step 11 then passes
and the run goes further than the recorded last step), or (iii) the bundle is replaced. `make smoke-local` re-packs
the archive from the working tree, but only while every input still matches `MANIFEST.sha256` (it names the
changed files otherwise). `make smoke-check` checks the internal consistency of `tests/smoke/` (also a default test:
`tests/v2/test_smoke_bundle.py`; the full run: `ADHESOME_RUN_SLOW=1 pytest tests/v2/test_smoke_bundle.py`).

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
`<session scratchpad>/repoB/work/scratch_test.log`, not kept):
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
