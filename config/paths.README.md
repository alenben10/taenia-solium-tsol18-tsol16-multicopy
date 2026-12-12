# Path and tool configuration (`config/paths.yml`)

Review point R3-02 asked for "machine paths in one config file or environment variables without defaults" and
"tools resolved from PATH only". This directory provides that convention. It is **in place for new code**
(`workflow/run_all.sh`, `workflow/lib/`, `workflow/repo_tools/{rewrite_abs_paths,deposit_manifest,sync_envs}.py`);
the rewrite of the module scripts was applied on 2026-12-12 except `workflow/03_search`, `04_loci`, `07_run` (after the
production driver) and `workflow/11_integration` (later) (`docs/REPRODUCE.md`, section "Rewrite of absolute paths";
remaining occurrences in `manifests/repo_abs_paths_inventory.tsv`). Rewritten shell scripts read `ADHESOME_CONDA_BASE`
(else `conda info --base`), rewritten Python scripts `ADHESOME_CONDA_BASE` (else `$CONDA_EXE`), and tools
`ADHESOME_TOOL_<NAME>`; they do not read `config/paths.local.yml` themselves (only `workflow/lib/*`, `workflow/run_all.sh`
and `workflow/repo_tools/write_search_code_manifest.py` do).

## Files

| file | tracked | content |
|---|---|---|
| `config/paths.yml` | yes | every key, with a repository-relative default where the thing lives inside the repository tree, `null` where it is machine-specific. No absolute path (checked by `tests/v2/test_repo_paths.py`). |
| `config/paths.local.yml` | **no** (git-ignored) | your machine's values; optional. |
| `config/paths.local.yml.example` | yes | the values of the workstation that ran the study (copy it, then edit). |
| `workflow/lib/adhesome_paths.py` | yes | Python resolver + CLI (stdlib; uses PyYAML only if importable). |
| `workflow/lib/paths.sh` | yes | bash: `source workflow/lib/paths.sh` → `REPO`, `ADHESOME_*` exports, `adhesome_activate`, `adhesome_tool`, `adhesome_require`. |

## Resolution order (for each key `KEY`)

1. environment variable `ADHESOME_<KEY>` (upper case; non-alphanumerics → `_`), e.g. `ADHESOME_TOOL_MMSEQS`;
2. `config/paths.local.yml`;
3. `config/paths.yml`;
4. for `tool_*` keys only: `PATH` lookup of the executable (`mmseqs`, `minimap2`, `samtools`, `cafe5`, `aria2c`,
   `blastp`, `makeblastdb`). A tool value without `/` is also looked up on `PATH`.

Relative values are resolved against the repository root, which is found from the location of
`workflow/lib/adhesome_paths.py` (the first ancestor that has `config/paths.yml` and `workflow/`), so the result does
not depend on the current directory. A key that is still `null` is *missing*; `require()` / `adhesome_require` then
stop with a message naming the key and its environment variable. There is no machine default anywhere.

## Keys

| group | keys | default |
|---|---|---|
| data roots | `data_root`, `results_root`, `manifests_root` | `data`, `results`, `manifests` |
| scratch | `scratch_dir` | null (must be given for steps that use large temporary files) |
| conda | `conda_base` (prefix that contains `etc/profile.d/conda.sh`) | null → `conda info --base` of the `conda` on PATH |
| conda env names | `env_adhesome`, `env_adhesome_quant`, `env_adhesome_ipr`, `env_adhesome_deepsig`, `env_adhesome_tmbed`, `env_adhesome_ortho`, `env_adhesome_antigen`, `env_adhesome_reads` | the env names of `envs/environments.tsv` |
| tools | `tool_mmseqs` (GPU build, see `envs/EXTERNAL_TOOLS.md`), `tool_minimap2`, `tool_samtools`, `tool_cafe5`, `tool_aria2c`, `tool_blastp`, `tool_makeblastdb` | null → PATH |
| external installs | `interproscan_dir`, `predgpi_dir`, `prott5_cache`, `tmbed_model_dir` | repo-relative (`data/interpro/…`, `data/topology/…`; git-ignored, never redistributed) |
| production search | `search_root`, `loci_root`, `driver_lock`, `driver_pid`, `library_metadata`, `self_set_metadata`, `mito_ref`, `targetdb_main`, `targetdb_self`, `genome_tsol_{wbps,mex,hua,pun}`, `gff_tsol_{wbps,mex}` | the paths hard-wired in `workflow/07_run/run_all_genomes.sh` (repo-relative) |

**Important for `tool_mmseqs`:** with env `adhesome` active, `PATH` finds the conda CPU build of MMseqs2
(`20.ae60e`, same release). The production search used the GPU build; set `tool_mmseqs` explicitly
(`config/paths.local.yml.example`) before running stage 03/07.

## Use

```bash
python workflow/lib/adhesome_paths.py --check          # every key: source, exists?, tool version
python workflow/lib/adhesome_paths.py --print tool_samtools
cp config/paths.local.yml.example config/paths.local.yml   # then edit
ADHESOME_SCRATCH_DIR=/scratch/me python workflow/lib/adhesome_paths.py --print scratch_dir
```

Python (in a module script at depth `workflow/NN_x/script.py`):

```python
import sys
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "lib"))
import adhesome_paths as ap
SAMTOOLS = ap.tool("samtools")              # env var > paths.local.yml > paths.yml > PATH, else a clear error
OUT = Path(ap.get("results_root")) / "x"
```

bash:

```bash
source "$(dirname "${BASH_SOURCE[0]}")/../lib/paths.sh"   # sets REPO and ADHESOME_*
adhesome_activate adhesome-quant                          # no hard-coded conda prefix
SAMTOOLS="$(adhesome_tool samtools)"
```
