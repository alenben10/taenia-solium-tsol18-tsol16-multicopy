# *Taenia solium*: the FnIII-like oncosphere-antigen family, the oncA-like FnIII group and an adhesion-domain census (v2)

**Status: revision study, version 2.0.0 UNRELEASED.** Authorship, affiliations, DOIs, funding and acknowledgements
are not part of this README: TODO(owner) (draft citation metadata in [`CITATION.cff`](CITATION.cff)).

## What the study is

A gene- and locus-level study of the pork tapeworm *Taenia solium*, built only from public data (genome assemblies
and annotations, protein databases, RNA-seq and genomic reads, ESTs and published sequences):

* the **FnIII-like oncosphere-antigen family (OAF)** of the Taeniidae, which contains the TSOL18, TSOL16 and
  TSOL45 vaccine antigens: membership, gene models, loci in the assemblies, copy number from read depth, stage
  expression and comparison across cestodes (`workflow/10_antigen_family`, `12_reads`, `06_expression`,
  `13_xspecies_expression`, `15_structure`, `11_integration`);
* the **oncA-like FnIII group**, the second named group of FnIII-like units (membership of both groups: `config/frozen/`);
* an **adhesion-domain census** of the *T. solium* gene set compared with other flatworms and hosts
  (`workflow/05_domains`, `08_adhesome`, `09_orthology`, `14_host_interface`).

The genome-wide translated search of four *T. solium* assemblies against a UniProt-derived adhesion protein library
(`workflow/02_library`, `03_search`, `04_loci`, `07_run`) is a **supplementary resource and methods validation, not a
core result**. What the study concludes, and with which strength, is written in
[`results/integrated/SYNTHESIS.md`](results/integrated/SYNTHESIS.md); every number quoted there is a row of
[`results/integrated/key_numbers.tsv`](results/integrated/key_numbers.tsv). This README quotes no result.

## Repository map

| path | content |
|---|---|
| [`workflow/`](workflow/) | the v2 workflow: one directory per stage (`00_env` … `15_structure`, `17_conservation`, `18_figures`), most with a `README.md`; stage table [`workflow/stages.tsv`](workflow/stages.tsv); single entry point [`workflow/run_all.sh`](workflow/run_all.sh); shared code [`workflow/lib/`](workflow/lib/); repository tools [`workflow/repo_tools/`](workflow/repo_tools/) |
| [`config/`](config/) | study configuration: family definitions (`adhesion_families.tsv`, `host_interface_families.tsv`), machine paths (`paths.yml`, `paths.README.md`), **frozen family membership** ([`config/frozen/`](config/frozen/)) |
| [`results/`](results/) | module results (`results/<module>/`, each with a `SUMMARY.md`); integrated tables and the synthesis in [`results/integrated/`](results/integrated/) |
| [`manifests/`](manifests/) | provenance: checksums of every input, run tables, tool versions, the public-data accession table, the deposit manifest |
| [`envs/`](envs/) | conda environment specifications and explicit locks, external tools ([`ENVIRONMENTS.md`](ENVIRONMENTS.md)) |
| [`tests/`](tests/) | `tests/v2` (search, loci, synthetic truth set, repository checks); module tests live in `workflow/*/tests` ([`tests/README.md`](tests/README.md)) |
| [`docs/`](docs/) | [`REPRODUCE.md`](docs/REPRODUCE.md), [`DEPOSIT_PLAN.md`](docs/DEPOSIT_PLAN.md), [`DATA_LICENCES.md`](docs/DATA_LICENCES.md), [`METHODS_STATEMENTS.md`](docs/METHODS_STATEMENTS.md), [`COMMIT_PLAN.md`](docs/COMMIT_PLAN.md), [`LEGACY.md`](docs/LEGACY.md) |
| `figures/`, `tables/` | manuscript figures and tables (`workflow/18_figures`) |
| `data/` | downloaded and derived data (git-ignored except small provenance files; deposit: `docs/DEPOSIT_PLAN.md`) |
| `reviews/` | review rounds, triage and implementation reports |
<!-- LEGACY-LOCATION:BEGIN (workflow/repo_tools/relocate_legacy_2024.sh swaps this block) -->
| `src/`, `analysis/`, `scripts/`, `notebooks/`, `tests/test_*.py`, `environment.yml`, `requirements.txt`, `pyproject.toml` | **superseded 2024 BLASTX pipeline** (v1.0.0), kept for provenance, not used by v2; to be moved to `legacy/2024/` ([`docs/LEGACY.md`](docs/LEGACY.md)) |
<!-- LEGACY-LOCATION:AFTER
| [`legacy/2024/`](legacy/2024/) | **superseded 2024 BLASTX pipeline** (v1.0.0), kept for provenance, not used by v2 ([`docs/LEGACY.md`](docs/LEGACY.md)) |
LEGACY-LOCATION:AFTER-END -->
<!-- LEGACY-LOCATION:END -->

## Quick start

```bash
make help        # every target
make dry-run     # per stage: environment, command, inputs present/missing, outputs present (runs nothing)
make test        # default test collection: tests/v2 + workflow/*/tests (legacy and GPU tests skipped)
make demo        # synthetic truth set through the CPU search/locus code (no GPU, no data/)
```

Machine-specific locations (conda prefix, MMseqs2-GPU binary, scratch) are keys of `config/paths.yml`, set per machine
in the git-ignored `config/paths.local.yml` or with `ADHESOME_<KEY>` variables (`config/paths.README.md`;
`make paths-check`).

## How to reproduce

### (i) The full workflow, stage by stage

```bash
bash workflow/run_all.sh --list                         # stage table (workflow/stages.tsv)
bash workflow/run_all.sh --dry-run                      # what each stage needs and has
bash workflow/run_all.sh --execute --stage 05_domains   # run one stage inside its conda environment
bash workflow/run_all.sh --execute --from 08_adhesome --to 11_integration --gpu
```

`workflow/stages.tsv` lists, per stage, the command, conda environment(s), whether it needs a GPU or the network, its
declared inputs and outputs and its dependencies; `workflow/README.md` renders it and lists the step-level
dependencies that a stage table cannot express. `--execute` refuses stages without a single command (`00_env`,
`04_loci`, `10_antigen_family`: run them as in their README), GPU stages without `--gpu`, and stages 03/07 while the
production search holds `data/search/driver.lock`.

<!-- WP2D:TWO_PASS -->
**Two-pass order.** Module 11 (integration) depends on every module, and steps of eight stages read its outputs back
(the master table, the antigen-family reconciliation, the canonical counts; column `feedback_inputs` of
`workflow/stages.tsv`, scanned from the scripts into `manifests/stage_graph_edges.tsv` and tested by
`tests/v2/test_stage_graph.py`). Family membership itself is not one of them: it is frozen once (stage
`10f_membership_freeze`, `config/frozen/`) and read by every module through one loader. The quoted numbers are
therefore produced in a documented sequence: **pass 1** (every stage in row order, then module 11), **pass 2** (the
stages marked `2` / `1+2` again, now including the steps that read module-11 outputs, then module 11 and the figures)
and **verify** (a third pass that must change nothing). After a membership freeze the whole sequence is rerun from
caches with one command, which never reruns a search, a mapping or a tool:

```bash
bash workflow/regenerate_all.sh --list                    # the steps; --dry-run (default) runs nothing
bash workflow/regenerate_all.sh --execute --pass 1        # then --pass 2, then --pass verify
```

The procedure, its preconditions, what is never rerun, the expected run time and the troubleshooting are in
[`workflow/REGENERATE.md`](workflow/REGENERATE.md). `bash workflow/run_all.sh --list` prints the pass of every stage.

<!-- WP2D:SMOKE -->
**Smoke test of the integration (`make smoke`, about 1 min, env `adhesome` only: no minimap2, GPU or network).**
It runs module 11 (canonical family counts, adhesome classes, master table, key numbers, figure/table plan,
numbers lint) from a frozen, checksummed bundle of its inputs into an empty temporary directory and compares every
key value with `tests/smoke/expected/key_numbers.tsv` and a short list of outputs by sha256; it prints PASS/FAIL per
stage and never writes into the repository. The bundle (`data/smoke/adhesome_smoke_bundle.tar.xz`, 139 MB, 388
files; sha256 in `tests/smoke/BUNDLE.tsv`) is too large for git and is a deposit item: put it at that path (or set
`ADHESOME_SMOKE_BUNDLE`); without it `make smoke` stops with instructions. Checksums of every bundle file:
`tests/smoke/MANIFEST.sha256`. Re-cut at a new tag: `make smoke-bundle`; details in `docs/REPRODUCE.md`.

**Hardware and run time per stage**, copied from the columns `wall_time` and `hardware` of `workflow/stages.tsv`
("not measured" / "not recorded" where the table has no record). (A) = the study machine: shared workstation,
24 cores, one NVIDIA GPU shared with other jobs, load average 15-70 during the runs. The rows of the round-2 stages
(`10f_membership_freeze`, `15_structure`, `03_search_next`, `04_loci_next`, `17_conservation`, `18_figures`) were
declared from the module READMEs and are to be confirmed by their owners; the final regeneration records wall
time, threads and peak memory per step in `manifests/regeneration_timings.tsv` (`workflow/REGENERATE.md`).

| stage | conda env(s) | GPU | network | wall time (as recorded in `stages.tsv`) | hardware / threads (as recorded) |
|---|---|---|---|---|---|
| `00_env` | - | n | y | not measured | not recorded |
| `01_data` | adhesome | n | y | not measured | not recorded |
| `02_library` | adhesome | n | y | not measured | not recorded |
| `03_search` | adhesome | y | n | minutes (not recorded) | (A) |
| `04_loci` | adhesome | n | n | ~4 s per 1e5 HSPs (README) | (A) |
| `05_domains` | adhesome | n | n | not measured (runtimes per species in results/domains/pfam_scan.run.json) | (A) |
| `07_run` | adhesome | y | n | WBPS 10.4 h measured (2026-12-11 15:51 -> 12-12 02:15); Mexico/Huancayo/Puno ~11 h each expected | (A); 12 search threads, nice 10 |
| `10_antigen_family` | adhesome, adhesome-antigen, adhesome-deepsig | n | y | HISAT2 ~3-4 h; round-1 membership 31 min; rest minutes each (README) | (A); 1-4 threads |
| `06_expression` | adhesome-quant | n | y | downloads ~150 GB; steps 10-18 ~20 min each at 1-2 threads (README) | (A) |
| `08b_outgroups` | adhesome | n | y | not measured | not recorded |
| `08_adhesome` | adhesome, adhesome-ipr, adhesome-deepsig, adhesome-tmbed | y | y | InterProScan ~5.5 h for 9,377 candidates; TMbed 8-30 min per species (GPU); DeepSig 1-5 min per proteome (README) | (A); <= 8 threads, nice 10 |
| `09_orthology` | adhesome, adhesome-ortho | n | n | OrthoFinder search 30+44 min, algorithm 25 min; CAFE ~4 min; rest < 10 min (README) | (A); <= 8 threads |
| `14_host_interface` | adhesome | n | y | 20_ ~1-2 min, 10_ ~3 min, 31_ ~2 min at 1 thread (README) | (A); 1 thread |
| `09b_round1_screens` | adhesome, adhesome-antigen | n | n | ~6 min in total, 1 thread (header of run_round1_screens.sh; BAM pass ~2 min only when missing) | (A); 1 thread |
| `12_reads` | adhesome-reads | n | y | per step 1-3 min at 1 thread (README timings); downloads not measured | (A); <= 3 threads |
| `13_xspecies_expression` | adhesome-quant | n | y | downloads ~45 GB; not measured end to end | (A); 2 threads per job |
| `11a_gene_models` | adhesome, adhesome-deepsig, adhesome-tmbed | n | n | not measured | (A) |
| `11_integration` | adhesome, adhesome-antigen | n | n | ~2 min (+ ~3 min first time: DIAMOND + minimap2) (README) | (A) |
| `10f_membership_freeze` | adhesome | n | n | --check 0.5 s; cutting a freeze (--new-freeze ID) seconds (measured 2026-12-12) | (A); 1 thread |
| `15_structure` | adhesome-structure | y | y | ESMFold GPU burst 138 s for 306 sequences (2026-12-12); 05_compare ~4 min; weights download ~80 s; other steps seconds (README) | (A); RTX 5090 (one burst, peak 9.1 GiB reserved); 1 thread (CPU fallback up to 4) |
| `03_search_next` | adhesome | y | n | not measured | (A) |
| `04_loci_next` | adhesome | n | n | ~4 s per 1e5 HSPs (README) | (A) |
| `17_conservation` | adhesome | n | n | ~2 min the first time, 1 thread (README) | (A); 1 thread |
| `18_figures` | adhesome | n | n | not measured | (A); 1 thread |

### (ii) Regenerate every quoted number from the module outputs

```bash
bash workflow/11_integration/run_all.sh                          # module 11 in place: key numbers, master table, lint, synthesis
bash workflow/11_integration/run_all.sh --outdir "$(mktemp -d)" # same, into an EMPTY directory outside the repository
make integration-clean                                           # the clean-state run, compared byte for byte with results/integrated
```

`--outdir DIR` (DIR outside `results/`, `manifests/`, `reviews/`, `data/`, `workflow/`, `config/`) writes nothing into
the repository; `--strict` turns the numbers lint into a gate; details in `workflow/11_integration/README.md`.

## Where the numbers are

| what | file |
|---|---|
| every quoted number, with definition, source table and producing script | [`results/integrated/key_numbers.tsv`](results/integrated/key_numbers.tsv) |
| the integrated results text (rendered from `workflow/11_integration/synthesis_template.md`; do not edit) | [`results/integrated/SYNTHESIS.md`](results/integrated/SYNTHESIS.md) |
| one row per *T. solium* gene, with its data dictionary | [`results/integrated/tsol_adhesome_master.tsv`](results/integrated/tsol_adhesome_master.tsv), [`tsol_adhesome_master.data_dictionary.tsv`](results/integrated/tsol_adhesome_master.data_dictionary.tsv) |
| per-module results and their summaries | `results/<module>/SUMMARY.md` |

## Family membership: one source

The membership of the OAF and of the oncA-like FnIII group, for every gene set and every assembly, is frozen in
[`config/frozen/`](config/frozen/) (`family_membership.tsv`, `family_loci_membership.tsv`, `VERSION`, `SHA256SUMS`;
README there). It is written only by `workflow/lib/freeze_membership.py` and read only through
`workflow/lib/family_membership.py`; modules do not recompute membership.

## Environments

Conda environments, each with a specification and an explicit lock file in [`envs/`](envs/) (eight indexed in
`envs/environments.tsv`; module 15 adds `adhesome-structure`, `envs/adhesome-structure.yml`, not yet indexed): see
[`envs/README.md`](envs/README.md) and the index [`envs/environments.tsv`](envs/environments.tsv) (which stage uses
which environment). Tools and reference data outside conda (MMseqs2-GPU, InterProScan, PredGPI, ProtT5 weights, Pfam,
BUSCO lineages) are pinned in [`envs/EXTERNAL_TOOLS.md`](envs/EXTERNAL_TOOLS.md) (`make external-check`). Drift
check: `make envs-check`. The top-level `environment.yml`, `requirements.txt` and `pyproject.toml` belong to the
superseded 2024 pipeline ([`ENVIRONMENTS.md`](ENVIRONMENTS.md)).

## Data availability

* Every public dataset the study uses (assemblies, annotations, proteomes, database releases, BUSCO lineages, every
  SRA/ENA run, EST libraries, GenBank and UniProt records, AlphaFold DB models), with accession, release or retrieval
  date, checksum, consuming stage and whether it was included: [`manifests/public_data_accessions.tsv`](manifests/public_data_accessions.tsv),
  generated by `workflow/repo_tools/build_public_data_accessions.py` (`make accessions`).
* Data products of the study (reference library, search tables and loci, cleaned genomes and proteomes, read
  alignments of the family loci and variant calls, gene models, results): planned deposit in
  [`docs/DEPOSIT_PLAN.md`](docs/DEPOSIT_PLAN.md), file manifest with sha256 [`manifests/deposit_manifest.tsv`](manifests/deposit_manifest.tsv)
  (`make deposit-manifest`). Nothing is deposited yet; record DOIs: TODO(owner).
* Terms of the third-party data: [`docs/DATA_LICENCES.md`](docs/DATA_LICENCES.md).

## Licence

The code is under the MIT licence ([`LICENSE`](LICENSE)). The licence of the data products is TODO(owner): a proposal
with reasons is in [`LICENSE-DATA.md`](LICENSE-DATA.md) (draft); third-party data keep their own terms
([`docs/DATA_LICENCES.md`](docs/DATA_LICENCES.md)).

## How to cite

TODO(owner): the article and the DOIs of the code release and the data records do not exist yet. Draft metadata:
[`CITATION.cff`](CITATION.cff).

## The 2024 pipeline (legacy)

<!-- LEGACY-LOCATION:BEGIN (workflow/repo_tools/relocate_legacy_2024.sh swaps this block) -->
The superseded 2024 BLASTX pipeline (version 1.0.0; `src/`, `analysis/`, `scripts/`, `notebooks/`, `tests/test_*.py`,
`tests/conftest.py`, `config/parameters.json`, `data/demo/`, `data/datasets.json`, `data/README.md`, the top-level
`environment.yml`, `requirements.txt`, `pyproject.toml`) is kept for provenance and is not used by v2. Its README and
citation metadata are in git history (`git show db8a989:README.md`). It will be moved to `legacy/2024/` by
`workflow/repo_tools/relocate_legacy_2024.sh` after the owner's approval; its tests run with `make test-legacy`.
Details: [`docs/LEGACY.md`](docs/LEGACY.md).
<!-- LEGACY-LOCATION:AFTER
The superseded 2024 BLASTX pipeline (version 1.0.0) is in [`legacy/2024/`](legacy/2024/), with its own README,
citation metadata, environment files and pytest configuration; it is kept for provenance and is not used by v2. Its
tests run with `pytest legacy/2024` (or `make test-legacy`). Details: [`docs/LEGACY.md`](docs/LEGACY.md).
LEGACY-LOCATION:AFTER-END -->
<!-- LEGACY-LOCATION:END -->
