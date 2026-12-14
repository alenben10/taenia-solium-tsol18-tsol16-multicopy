# Environments: study workflow (`envs/`) and superseded 2024 pipeline

**This study does not use the top-level `environment.yml`, `requirements.txt` or `pyproject.toml`.**

## Study workflow (`envs/`)

Every stage runs in one of the conda environments below; each has a specification (`envs/<env>.yml`) and an explicit
lock file (`envs/<env>.explicit.txt`, with md5 per package). Index: [`envs/environments.tsv`](envs/environments.tsv)
(source files, checksums, key tools, stages, whether the lock equals the live environment); how to create them:
[`envs/README.md`](envs/README.md); drift check: `make envs-check`. Tools and reference data outside conda (MMseqs2-GPU,
InterProScan, PredGPI, ProtT5 weights, Pfam, BUSCO lineages): [`envs/EXTERNAL_TOOLS.md`](envs/EXTERNAL_TOOLS.md),
`make external-check`. Which environment a stage uses: column `conda_env` of [`workflow/stages.tsv`](workflow/stages.tsv).

| environment | specification | explicit lock | stages (from `envs/environments.tsv`) |
|---|---|---|---|
| `adhesome` | `envs/adhesome.yml` | `envs/adhesome.explicit.txt` | 01_data 02_library 03_search 04_loci 05_domains 07_run 08_adhesome 08b_outgroups 09_orthology 10_antigen_family 11_integration 14_host_interface |
| `adhesome-quant` | `envs/adhesome-quant.yml` | `envs/adhesome-quant.explicit.txt` | 06_expression 13_xspecies_expression (08_adhesome: aria2c) |
| `adhesome-ipr` | `envs/adhesome-ipr.yml` | `envs/adhesome-ipr.explicit.txt` | 08_adhesome (InterProScan) |
| `adhesome-deepsig` | `envs/adhesome-deepsig.yml` | `envs/adhesome-deepsig.explicit.txt` | 08_adhesome (DeepSig, PredGPI) 10_antigen_family (09_protein_features) |
| `adhesome-tmbed` | `envs/adhesome-tmbed.yml` | `envs/adhesome-tmbed.explicit.txt` | 08_adhesome (TMbed) |
| `adhesome-ortho` | `envs/adhesome-ortho.yml` | `envs/adhesome-ortho.explicit.txt` | 09_orthology (CAFE5) |
| `adhesome-antigen` | `envs/adhesome-antigen.yml` | `envs/adhesome-antigen.explicit.txt` | 10_antigen_family (11_integration, 14_host_interface: minimap2/samtools leaks) |
| `adhesome-reads` | `envs/adhesome-reads.yml` | `envs/adhesome-reads.explicit.txt` | 12_reads (provisional, added in round 1) |

Module 15 (`workflow/15_structure`) adds `adhesome-structure` (`envs/adhesome-structure.yml`,
`envs/adhesome-structure.explicit.txt`), not yet indexed in `envs/environments.tsv`.

## The top-level files (2024 pipeline)

<!-- LEGACY-LOCATION:BEGIN (workflow/repo_tools/relocate_legacy_2024.sh swaps this block) -->
`environment.yml`, `requirements.txt` and `pyproject.toml` at the repository root describe the superseded 2024 BLASTX
pipeline (v1.0.0; `docs/LEGACY.md`). They are kept unchanged for provenance (a header comment says so) and are read
only by the 2024 scripts (`scripts/setup_env.sh`). They move to `legacy/2024/` with
`workflow/repo_tools/relocate_legacy_2024.sh` (after the owner's approval).
<!-- LEGACY-LOCATION:AFTER
The 2024 BLASTX pipeline's `environment.yml`, `requirements.txt` and `pyproject.toml` are in
[`legacy/2024/`](legacy/2024/) (`docs/LEGACY.md`); there is no top-level environment file: use `envs/`.
LEGACY-LOCATION:AFTER-END -->
<!-- LEGACY-LOCATION:END -->
