# Environments (`envs/`) — review point R3-03

One directory with every conda environment of the v2 study: a byte copy of the spec file each module ships, its
explicit lock, and checks that the copies, the module files and the live environments agree. Accepted scope (triage
R3-03): "envs/*.yml with explicit lock files and an install script with commit and checksum for the three external
tools; no container" (Docker/Singularity are not installed on the study machine).

Index with sources, sha256, Python, key tool versions, stages and the lock-vs-live comparison:
**`envs/environments.tsv`** (written by `python workflow/repo_tools/sync_envs.py --write`, 2026-12-12).

| env | spec | lock (`conda list --explicit`) | md5 lock | pip | module source | stages |
|---|---|---|---|---|---|---|
| `adhesome` | `adhesome.yml` | `adhesome.explicit.txt` (md5) | — | — | `workflow/00_env/` | 01–05, 07, 08, 08b, 09, 10, 11, 14 |
| `adhesome-quant` | `adhesome-quant.yml` | `adhesome-quant.explicit.txt` (md5) | — | — | `workflow/06_expression/` | 06, 13 |
| `adhesome-ipr` | `adhesome-ipr.yml` | `adhesome-ipr.explicit.txt` | `adhesome-ipr.explicit_md5.txt` | — | `workflow/08_adhesome/` | 08 (InterProScan) |
| `adhesome-deepsig` | `adhesome-deepsig.yml` | `adhesome-deepsig.explicit.txt` | `adhesome-deepsig.explicit_md5.txt` | — | `workflow/08_adhesome/` | 08 (DeepSig, PredGPI), 10 |
| `adhesome-tmbed` | `adhesome-tmbed.yml` | `adhesome-tmbed.explicit.txt` | `adhesome-tmbed.explicit_md5.txt` | `adhesome-tmbed.pip.txt` | `workflow/08_adhesome/` | 08 (TMbed, GPU) |
| `adhesome-ortho` | `adhesome-ortho.yml` | `adhesome-ortho.explicit.txt` (**generated tonight**, md5; no module lock existed) | — | — | `workflow/09_orthology/` | 09 (CAFE5) |
| `adhesome-antigen` | `adhesome-antigen.yml` | `adhesome-antigen.explicit.txt` | `adhesome-antigen.explicit_md5.txt` | — | `workflow/10_antigen_family/` | 10 (+ leaks into 11, 14) |
| `adhesome-reads` | `adhesome-reads.yml` | `adhesome-reads.explicit.txt` (md5) | — | — | `workflow/12_reads/` | 12 (provisional; an 8th env added in round 1) |

`*.lock.yml` are copies of the modules' `conda env export` files where they exist (their `prefix:` line records the
study machine and is not used by `conda create`). `*.explicit_md5.txt` were generated read-only
(`conda list -n ENV --explicit --md5`) because the module lock has no md5 sums; the URL sets are identical.

**State 2026-12-12:** for all 8 environments the lock equals the live environment (identical package URL sets; the
TMbed pip set equals the live pip packages, with TMbed itself a VCS install at `e87e5dd`), and every copy in `envs/`
is byte-identical to its module source (`sync_envs.py --check`: 0 drift findings).

## Re-create an environment

```bash
conda create -n adhesome-quant --file envs/adhesome-quant.explicit.txt        # exact, linux-64 (preferred)
conda create -n adhesome-ipr   --file envs/adhesome-ipr.explicit_md5.txt       # same packages, with md5 verification
conda create -n adhesome-tmbed --file envs/adhesome-tmbed.explicit.txt && \
  conda run -n adhesome-tmbed pip install -r envs/adhesome-tmbed.pip.txt       # pip part (includes TMbed git@e87e5dd)
conda env create -n adhesome -f envs/adhesome.yml                               # from the spec (re-solves; not exact)
```

Then the tools outside conda: `bash envs/install_external_tools.sh --print-commands` (MMseqs2-GPU, InterProScan,
PredGPI, ProtT5 weights, Pfam 39.0, BUSCO lineages; `envs/EXTERNAL_TOOLS.md`), and the machine paths:
`cp config/paths.local.yml.example config/paths.local.yml` + edit (`config/paths.README.md`).

## Drift checks

```bash
python workflow/repo_tools/sync_envs.py --check            # exit 1 on drift: copy != module file, or lock != live env
python workflow/repo_tools/sync_envs.py --check --no-live  # copies only (machines without the envs)
python workflow/repo_tools/sync_envs.py --write            # after a module changes its env files: refresh envs/ + index
```

## Cross-environment leaks (tool used by a stage but declared in another stage's environment)

Found by `grep` of `workflow/` (2026-12-12; also listed with replacements in `manifests/repo_abs_paths_inventory.tsv`)
and confirmed by `bash workflow/run_all.sh --dry-run` (stage 11: `tool_minimap2` unset in env `adhesome`; stage 14:
`tool_samtools` unset).

| tool | declared in | used by (file:line) | proposed fix |
|---|---|---|---|
| minimap2 2.28 | `adhesome-antigen` | module 11 (runs in `adhesome`): `workflow/11_integration/join_loci.py:55`, `01_validate_crosswalk.py:53`, `09_inventory_manifest.py:105` | declare `minimap2` in `adhesome` (`envs/proposed/adhesome.yml.diff`); call it via `tool_minimap2` / PATH |
| minimap2 | (nowhere for this code) | new locus code `workflow/04_loci_next/cross_assembly.py:484-498` (`MINIMAP2_BIN`, default `minimap2` on PATH) for cross-assembly placement; runs in `adhesome`, which has no minimap2 | same: declare in `adhesome` |
| minimap2 | `adhesome-antigen` | module 10 scripts run in `adhesome`: `42_synteny.py:56`, `37_extra_species_raw.py:129` | same |
| aria2c 1.37.0 | `adhesome-quant` (also present undeclared in `adhesome`) | module 08: `workflow/08_adhesome/00_install_interproscan.sh:14` | declare `aria2` in `adhesome` (proposed diff) and call `aria2c` from PATH / `tool_aria2c` |
| BLAST+ 2.17.0 | `adhesome` only as an undeclared OrthoFinder dependency | module 10: `04_search_proteomes.py:145-147` (makeblastdb, blastp), `10_isolate_variation.py:71` and `15_compile_tables.py:193` (blastn); module 14 `10_seeded_family_calibration.py` (BLAST+ blastp, docstring l. 12) | declare `blast=2.17.0` in `adhesome` (proposed diff) |
| MMseqs2 20.ae60e (CPU) | `adhesome` only as an undeclared OrthoFinder dependency | `tests/v2` (CPU search tests), `workflow/02_library/05_cluster.py:72`, `workflow/04_loci_next/build_support_clusters.py:72` | declare `mmseqs2=20.ae60e` in `adhesome` (proposed diff); the production search uses the GPU build (`EXTERNAL_TOOLS.md`) |
| samtools 1.21 | `adhesome-antigen` | module 10 (runs in `adhesome`): `13_rnaseq_support.py:20`, `26_named_cases.py:28`, `29_noFnIII_context.py:30`, `06_call_loci.py:49`, `fig_maps.py:20`; module 14: `workflow/14_host_interface/31_egg_bam_evidence.py:32` | declare `samtools` in `adhesome` (proposed diff) or run these steps after `adhesome_activate adhesome-antigen` |
| CAFE 5.1.0 | `adhesome-ortho` | `workflow/09_orthology/09_expansions_and_gene_table.py:57` (absolute `CAFE_BIN`), `12_manifest.py:43` | keep the separate env (CAFE pins its own libstdc++), but resolve via `tool_cafe5` (env var / paths file) instead of an absolute path — staged rewrite |
| MUSCLE 5.3, hhalign 3.3.0, PAML `lg.dat` | `adhesome-antigen` | `workflow/10_antigen_family/40_phylogeny_r1.py:53`, `37b_nontaeniid_bridging.py:50,290`, `39_r1_common.py:118` (scripts run in `adhesome`, which has MUSCLE 3.8.1551) | MUSCLE 5 cannot be co-installed with the OrthoFinder-pinned MUSCLE 3.8 in `adhesome`: run these steps in `adhesome-antigen` (`adhesome_activate`) or via the staged conda-base-relative rewrite (behaviour-preserving) |
| DeepSig, sigcleave | `adhesome-deepsig`, `adhesome-antigen` | `workflow/10_antigen_family/09_protein_features.py:55,63` (`conda activate` inside a shell string) | acceptable (explicit activation of the declaring env); the hard-coded conda prefix goes with the staged rewrite |

None of these leaks changes a result on this machine; they break a clean install that follows the module's own
environment file. **Nothing was changed in any live environment.** The proposals are files only:

* `envs/proposed/adhesome.yml` (+ `.diff`): adds `mmseqs2=20.ae60e`, `blast=2.17.0`, `aria2=1.37.0`,
  `minimap2=2.28`, `samtools=1.21`. Not solved or tested tonight; solve in a scratch env after the production run
  (`conda create -n adhesome-test --dry-run -f envs/proposed/adhesome.yml`), then re-lock with `sync_envs.py --write`.
* **Channel `defaults`** (review minor 12): present in **four** spec files, not two —
  `adhesome-deepsig.yml`, `adhesome-ipr.yml`, `adhesome-tmbed.yml`, `adhesome-ortho.yml`
  (all from `workflow/08_adhesome/env_*.yml` and `workflow/09_orthology/environment.adhesome-ortho.yml`).
  `envs/proposed/<env>.yml.diff` replaces `defaults` by `nodefaults`. Only `adhesome-deepsig` actually contains
  packages from the Anaconda channel (5 `pkgs/main` URLs in its lock); it must be re-solved from conda-forge/bioconda
  (DeepSig pins tensorflow 2.2 / python 3.8, so the re-solve may fail and needs testing).

## Known limits

* The locks are `linux-64` only.
* `adhesome-antigen` resolves `python 3.15.2` (from the round-1 `--freeze-installed` additions); it is used only for
  binaries, not for Python code of the study.
* Upstream channels can remove packages; the deposit (docs/DEPOSIT_PLAN.md) should include `envs/` with the code
  release. A container was not built (not available on the machine; triage R3-03).
