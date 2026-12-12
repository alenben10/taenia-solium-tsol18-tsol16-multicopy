# v2 workflow — *Taenia solium* adhesome (revision study)

**What the study is.** A genome-wide map of adhesion-related genes (the "adhesome") of the pork tapeworm
*Taenia solium*: a UniProt-derived adhesion protein library (UniProtKB 2026_04) is searched against four *T. solium*
genome assemblies with a translated MMseqs2-GPU search; hits are collapsed into non-redundant genomic **loci**;
gene-level evidence (Pfam/InterPro domains, signal peptides, GPI anchors, transmembrane segments), orthology across
14 flatworm/host proteomes, the taeniid oncosphere-antigen family (OAF), stage-resolved RNA-seq and read depth are
integrated into one per-gene table and a set of quoted numbers (`results/integrated/`). The 2024 BLASTX pipeline
(`src/`, `analysis/`, `scripts/`, `notebooks/`, `tests/test_*.py`) is **legacy** and not used by v2
(`docs/LEGACY.md`).

## Stages (rendered from `workflow/stages.tsv`; `bash workflow/run_all.sh --list`)

Rows are in execution order: every `depends_on` entry is an earlier row (checked when the table was rewritten on 2026-12-12). Step-level back edges that a stage table cannot express are listed below the table and in the `notes` column.

| stage | purpose | command | env | GPU | net | depends on | wall time | status |
|---|---|---|---|---|---|---|---|---|
| `00_env` | conda environments + external tools | `(manual) create the 8 conda envs from envs/*.explicit.txt and install…` | - | n | y | - | not measured | no single command |
| `01_data` | genomes, annotations, comparator proteomes, Pfam; md5 verified; FCS-GX cleaning; one-protein-per-gene proteom… | `bash workflow/01_data/run_all.sh` | adhesome | n | y | 00_env | not measured | ok |
| `02_library` | UniProt adhesion reference library (2026_04), self set, c90/c70/c50 clustering | `bash workflow/02_library/run_all.sh` | adhesome | n | y | 00_env | not measured | ok |
| `03_search` | MMseqs2-GPU target DBs (once per library); the per-genome searches are run by stage 07 | `bash workflow/03_search/build_target_db.sh data/library/clusters/libr…` | adhesome | y | n | 02_library | minutes (not recorded) | ok |
| `04_loci` | HSPs -> chains -> loci, locus annotation (library code; run per genome by stage 07) | `(called by 07_run: workflow/04_loci/hsp_to_loci.py, annotate_loci.py;…` | adhesome | n | n | 03_search | ~4 s per 1e5 HSPs (README) | no single command |
| `05_domains` | Pfam-A 39.0 domain annotation of every proteome (+ sub-GA sensitivity tier) | `python -I workflow/05_domains/pfam_scan.py --cpus 8 && python -I work…` | adhesome | n | n | 01_data | not measured (runtimes per species in results/domains/pfam_scan.run.json) | ok |
| `07_run` | production driver: per assembly mito contigs -> search vs c50 library -> search vs self set -> loci -> annota… | `nohup setsid nice -n 10 bash workflow/07_run/run_all_genomes.sh > /de…` | adhesome | y | n | 01_data, 02_library, 03_search, 04_loci, 05_domains | WBPS 10.4 h measured (2026-12-11 15:51 -> 12-12 02:15); Mexico/Huancayo/Puno ~11 h each e… | ok |
| `10_antigen_family` | taeniid oncosphere-antigen family (OAF): profiles, genome loci, curated T. solium models, RNA-seq support, re… | `(README.md 'Re-run from scratch': ~45 commands, no run_all.sh)` | adhesome, adhesome-antigen, adhesome-deepsig | n | y | 01_data, 05_domains | HISAT2 ~3-4 h; round-1 membership 31 min; rest minutes each (README) | no single command |
| `06_expression` | public T. solium RNA-seq: salmon quantification, DESeq2, egg evidence, splice evidence | `bash workflow/06_expression/run_all.sh` | adhesome-quant | n | y | 01_data, 10_antigen_family | downloads ~150 GB; steps 10-18 ~20 min each at 1-2 threads (README) | ok |
| `08b_outgroups` | 5 outgroup proteomes + clan-subset Pfam tables (input of 14) | `bash workflow/08_adhesome/outgroups/run_all.sh` | adhesome | n | y | 01_data, 05_domains | not measured | ok |
| `08_adhesome` | gene-level adhesome: Pfam+InterPro families, OAF homology, topology (DeepSig, PredGPI, TMbed), comparative an… | `bash workflow/08_adhesome/run_all.sh` | adhesome, adhesome-ipr, adhesome-deepsig, adhesome-tmbed | y | y | 01_data, 05_domains, 06_expression, 08b_outgroups, 10_antigen_family | InterProScan ~5.5 h for 9,377 candidates; TMbed 8-30 min per species (GPU); DeepSig 1-5 m… | ok |
| `09_orthology` | OrthoFinder orthogroups/HOGs, host similarity (DIAMOND), phyletic classes, CAFE5 expansions, per-gene table | `bash workflow/09_orthology/run_all.sh` | adhesome, adhesome-ortho | n | n | 01_data, 08_adhesome, 10_antigen_family | OrthoFinder search 30+44 min, algorithm 25 min; CAFE ~4 min; rest < 10 min (README) | ok |
| `14_host_interface` | host-interface comparator panel (20 gene sets, one rule) + egg-specific table | `bash workflow/14_host_interface/run_all.sh` | adhesome | n | y | 05_domains, 06_expression, 08_adhesome, 08b_outgroups, 09_orthology, 10_antigen_family | 20_ ~1-2 min, 10_ ~3 min, 31_ ~2 min at 1 thread (README) | ok |
| `09b_round1_screens` | round-1 genome-wide screens: per-gene annotation table, large-family share, family-agnostic screen, figures, … | `bash workflow/09_orthology/run_round1_screens.sh` | adhesome, adhesome-antigen | n | n | 05_domains, 06_expression, 08_adhesome, 09_orthology, 10_antigen_family, 14_host_interface | ~6 min in total, 1 thread (header of run_round1_screens.sh; BAM pass ~2 min only when mis… | ok |
| `12_reads` | genomic reads: mapping, host screen, depth/copy number of family loci | `bash workflow/12_reads/09_run_core.sh (core runs; further steps in RE…` | adhesome-reads | n | y | 01_data, 10_antigen_family | per step 1-3 min at 1 thread (README timings); downloads not measured | provisional |
| `13_xspecies_expression` | cross-species stage expression of OAF members (4 cestodes) | `bash workflow/13_xspecies_expression/run_all.sh` | adhesome-quant | n | y | 01_data, 06_expression, 09_orthology, 10_antigen_family | downloads ~45 GB; not measured end to end | ok |
| `11a_gene_models` | curated and evidence-checked gene models of the OAF / oncA-like members (sub-step of 11 before the master tab… | `bash workflow/11_integration/gene_models/run_all.sh` | adhesome, adhesome-deepsig, adhesome-tmbed | n | n | 01_data, 06_expression, 08_adhesome, 09_orthology, 10_antigen_family, 12_reads, 13_xspecies_expression | not measured | ok |
| `11_integration` | canonical OAF definition, crosswalk validation, master table, key numbers, numbers lint (template, rendered text, module summaries), synthesis, ma… | `bash workflow/11_integration/run_all.sh` | adhesome, adhesome-antigen | n | n | 05_domains, 06_expression, 07_run, 08_adhesome, 09_orthology, 09b_round1_screens, 10_antigen_family, 11a_gene_models, 12_reads, 13_xspecies_expression, 14_host_interface | ~2 min (+ ~3 min first time: DIAMOND + minimap2) (README) | ok |

**Step-level dependencies (documented order; a plain `--from/--to` over the rows does not reproduce them):**
* **06 <-> 10.** 10's `07_rnaseq_align.sh` writes the HISAT2 BAMs that 06 steps 10-18 read; 10's round-1 scripts 25/26/29 read the WBPS19 GFF3 copy made by 06's `01_prepare_refs.sh`. Order: 06 steps 00-01 -> 10 -> 06 from step 02.
* **08 <-> 14.** 08's `57_panel_same_rules.py` reads 14's panel tables (steps 20-22) and writes section 8 of `results/host_interface/SUMMARY.md`; 14 needs 08's family counts. Order: 08 -> 14 -> 08 step 57 -> 14 step 23.
* **08b <- 08.** 08b's compleasm step reuses the metazoa_odb12 lineage files that 08's `11_run_compleasm.sh` downloads (`data/interpro/compleasm_lib`); 08 steps 51/52 read 08b's outputs.
* **11 -> 14.** 14's `21_panel_tsol_genes.py` reads `results/integrated/tsol_adhesome_master.tsv` and `antigen_family_reconciliation.tsv` of the previous module-11 run.
* **09b** runs 14's egg-specific table (`30_/31_`) and reads 14's panel membership; it is therefore after 14.
* **07** runs `workflow/07_run/locus_domains.py`, which imports `workflow/05_domains/pfam_scan.py` at run time (05's code and `data/pfam`).
* **11a** (`11a_gene_models`, added in round 1 integration) is a sub-step of 11 that must run before the master table (`bash workflow/11_integration/gene_models/run_all.sh`; envs adhesome, adhesome-deepsig, adhesome-tmbed).

Inputs/outputs per stage: columns `inputs` / `outputs` of `stages.tsv`. Wall times were measured on a shared workstation (24 cores, one RTX 5090 shared with other jobs, load 15–70); "not measured" where no record exists. Stages 00, 04 and 10 have no single command (00: manual environment set-up; 04: library code run per assembly by 07; 10: ~45 README commands); `--execute` refuses them.

## Configure paths (once per machine)

Every machine-specific location (conda prefix, MMseqs2-GPU binary, scratch, tools taken from other environments)
is a key of `config/paths.yml` (repository-relative defaults or `null`; no absolute path). Set yours with
environment variables `ADHESOME_<KEY>` or in the git-ignored `config/paths.local.yml`:

```bash
cp config/paths.local.yml.example config/paths.local.yml     # values of the study machine; edit
python workflow/lib/adhesome_paths.py --check                 # every key: source, exists?, tool version
```

Details: `config/paths.README.md`. The staged rewrite of machine paths was applied on 2026-12-12 to every module except
the production-driver directories (`workflow/03_search`, `04_loci`, `07_run`; after the driver ends) and
`workflow/11_integration` (later); rewritten scripts resolve conda from `ADHESOME_CONDA_BASE`, `conda info --base` (shell)
or `$CONDA_EXE` (Python) and tools from `ADHESOME_TOOL_<NAME>` (`docs/REPRODUCE.md`; inventory
`manifests/repo_abs_paths_inventory.tsv`).

## Run / dry-run

```bash
bash workflow/run_all.sh --list                       # stage table
bash workflow/run_all.sh                              # = --dry-run: env, command, inputs present/missing,
                                                      #   outputs already present, tools; runs NOTHING
bash workflow/run_all.sh --dry-run --stage 11_integration
bash workflow/run_all.sh --execute --stage 05_domains  # really run one stage (inside its conda env)
bash workflow/run_all.sh --execute --from 08_adhesome --to 11_integration --gpu
make help                                             # thin Makefile over the same commands
```

`--execute` refuses stages without a single command (00, 04, 10: run them as in their README), GPU stages without
`--gpu`, stages 03/07 while the production driver holds `data/search/driver.lock`, and stages whose required path
keys are unset.

## Environments

Eight conda environments (`adhesome`, `-quant`, `-ipr`, `-deepsig`, `-tmbed`, `-ortho`, `-antigen`, `-reads`):
specs and explicit locks in `envs/` (`envs/README.md`, index `envs/environments.tsv`; drift check
`python workflow/repo_tools/sync_envs.py --check`). Tools outside conda (MMseqs2-GPU, InterProScan, PredGPI,
ProtT5 weights, Pfam, BUSCO lineages): `envs/EXTERNAL_TOOLS.md`, `bash envs/install_external_tools.sh --check`.

## Tests

```bash
pytest                         # default safe collection: tests/v2 + workflow/*/tests (legacy and GPU tests skipped)
pytest tests/v2 -q -k synth    # = make demo: synthetic truth set through the CPU search/locus code (no GPU, no data/)
```

## Where things are

| what | where |
|---|---|
| final tables, figures, summaries | `results/<module>/` (`results/integrated/SYNTHESIS.md`, `key_numbers.tsv`) |
| large intermediates (git-ignored; deposit plan) | `data/` (`docs/DEPOSIT_PLAN.md`) |
| provenance manifests (checksums, versions, run tables) | `manifests/` |
| production search code fingerprint | `manifests/search_code_manifest.tsv` (`make manifest-check`) |
| what is legacy | `docs/LEGACY.md` |
| clean-clone reproduction steps | `docs/REPRODUCE.md` |
