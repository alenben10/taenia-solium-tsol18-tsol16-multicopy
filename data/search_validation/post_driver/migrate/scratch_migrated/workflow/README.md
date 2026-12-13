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

Rows are in execution order: every `depends_on` entry is an earlier row, and the declared graph is acyclic (checked by
`tests/v2/test_stage_graph.py`). Columns `pass` and `feedback_inputs` (added in round 2, S3-03) describe what a stage
table cannot express as an edge: inputs written by a LATER stage. The real cross-module read graph is scanned from the
scripts (`python -B workflow/repo_tools/scan_stage_graph.py` -> `manifests/stage_graph_edges.tsv`: from_stage, to_stage,
via_path, script:line, kind = declared / feedback / undeclared / shared_write / code); the test fails when a script reads
the output of a stage that is neither an ancestor nor a declared feedback input.

| stage | pass | purpose | command | env | GPU | net | depends on | wall time | status |
|---|---|---|---|---|---|---|---|---|---|
| `00_env` | - | conda environments + external tools | `(manual) create the 8 conda envs from envs/*.explicit.txt and install…` | - | n | y | - | not measured | no single command |
| `01_data` | 1 | genomes, annotations, comparator proteomes, Pfam; md5 verified; FCS-GX cleaning; one-protein-per-gene proteom… | `bash workflow/01_data/run_all.sh` | adhesome | n | y | 00_env | not measured | ok |
| `02_library` | 1 | UniProt adhesion reference library (2026_04), self set, c90/c70/c50 clustering | `bash workflow/02_library/run_all.sh` | adhesome | n | y | 00_env | not measured | ok |
| `03_search` | 1 | MMseqs2-GPU target DBs (once per library); the per-genome searches are run by stage 07 | `bash workflow/03_search/build_target_db.sh data/library/clusters/libr…` | adhesome | y | n | 02_library | minutes (not recorded) | ok |
| `04_loci` | 1 | HSPs -> chains -> loci, locus annotation (library code; run per genome by stage 07) | `(called by 07_run: workflow/04_loci/hsp_to_loci.py, annotate_loci.py;…` | adhesome | n | n | 03_search | ~4 s per 1e5 HSPs (README) | no single command |
| `05_domains` | 1 | Pfam-A 39.0 domain annotation of every proteome (+ sub-GA sensitivity tier) | `python -I workflow/05_domains/pfam_scan.py --cpus 8 && python -I work…` | adhesome | n | n | 01_data | not measured (runtimes per species in results/domains/pfam_scan.run.json) | ok |
| `07_run` | 1 | production driver: per assembly mito contigs -> search vs c50 library -> search vs self set -> loci -> annota… | `nohup setsid nice -n 10 bash workflow/07_run/run_all_genomes.sh > /de…` | adhesome | y | n | 01_data, 02_library, 03_search, 04_loci, 05_domains | WBPS 10.4 h measured (2026-12-11 15:51 -> 12-12 02:15); Mexico/Huancayo/Puno ~11 h each e… | ok |
| `10_antigen_family` | 1 | taeniid oncosphere-antigen family (OAF): profiles, genome loci, curated T. solium models, RNA-seq support, re… | `(README.md 'Re-run from scratch': ~45 commands, no run_all.sh)` | adhesome, adhesome-antigen, adhesome-deepsig | n | y | 01_data, 05_domains | HISAT2 ~3-4 h; round-1 membership 31 min; rest minutes each (README) | no single command |
| `10f_membership_freeze` | 1 | membership freeze: the frozen OAF / oncA-like gene and locus membership (config/frozen/) read by every later … | `python -B workflow/lib/freeze_membership.py --check` | adhesome | n | n | 10_antigen_family | --check 0.5 s; cutting a freeze (--new-freeze ID) seconds (measured 2026-12-12) | ok |
| `06_expression` | 1+2 | public T. solium RNA-seq: salmon quantification, DESeq2, egg evidence, splice evidence | `bash workflow/06_expression/run_all.sh` | adhesome-quant | n | y | 01_data, 10_antigen_family, 10f_membership_freeze | downloads ~150 GB; steps 10-18 ~20 min each at 1-2 threads (README); cache-only re-summar… | ok |
| `08b_outgroups` | 1+2 | 5 outgroup proteomes + clan-subset Pfam tables (input of 14) | `bash workflow/08_adhesome/outgroups/run_all.sh` | adhesome | n | y | 01_data, 05_domains | not measured | ok |
| `08_adhesome` | 1+2 | gene-level adhesome: Pfam+InterPro families, OAF homology, topology (DeepSig, PredGPI, TMbed), comparative an… | `bash workflow/08_adhesome/run_all.sh` | adhesome, adhesome-ipr, adhesome-deepsig, adhesome-tmbed | y | y | 01_data, 05_domains, 06_expression, 08b_outgroups, 10_antigen_family, 02_library, 10f_membership_freeze | InterProScan ~5.5 h for 9,377 candidates; TMbed 8-30 min per species (GPU); DeepSig 1-5 m… | ok |
| `09_orthology` | 1+2 | OrthoFinder orthogroups/HOGs, host similarity (DIAMOND), phyletic classes, CAFE5 expansions, per-gene table | `bash workflow/09_orthology/run_all.sh` | adhesome, adhesome-ortho | n | n | 01_data, 08_adhesome, 10_antigen_family, 02_library, 10f_membership_freeze | OrthoFinder search 30+44 min, algorithm 25 min; CAFE ~4 min; rest < 10 min (README); chea… | ok |
| `14_host_interface` | 1+2 | host-interface comparator panel (20 gene sets, one rule) + egg-specific table | `bash workflow/14_host_interface/run_all.sh` | adhesome | n | y | 05_domains, 06_expression, 08_adhesome, 08b_outgroups, 09_orthology, 10_antigen_family, 10f_membership_freeze | 20_ ~1-2 min, 10_ ~3 min, 31_ ~2 min at 1 thread (README); panel steps 20-23 (+08 step 57… | ok |
| `09b_round1_screens` | 1+2 | round-1 genome-wide screens: per-gene annotation table, large-family share, family-agnostic screen, figures, … | `bash workflow/09_orthology/run_round1_screens.sh` | adhesome, adhesome-antigen | n | n | 05_domains, 06_expression, 08_adhesome, 09_orthology, 10_antigen_family, 14_host_interface, 10f_membership_freeze | ~6 min in total, 1 thread (header of run_round1_screens.sh; BAM pass ~2 min only when mis… | ok |
| `12_reads` | 1 | genomic reads: mapping, host screen, depth/copy number of family loci | `bash workflow/12_reads/09_run_core.sh (core runs; further steps in RE…` | adhesome-reads | n | y | 01_data, 10_antigen_family, 07_run, 06_expression, 08_adhesome, 09_orthology | per step 1-3 min at 1 thread (README timings); downloads not measured | provisional |
| `13_xspecies_expression` | 1 | cross-species stage expression of OAF members (4 cestodes) | `bash workflow/13_xspecies_expression/run_all.sh` | adhesome-quant | n | y | 01_data, 06_expression, 09_orthology, 10_antigen_family, 10f_membership_freeze, 12_reads | downloads ~45 GB; not measured end to end; cache-only steps 06-10 ~105 s at 1 thread (08_… | ok |
| `15_structure` | 1 | predicted-structure test of OAF membership (ESMFold v1 + TM-align/Foldseek; M. corti candidates, oncA-like un… | `(README.md 'Re-run': source 00_env.sh, then 01-08 in order; 04 needs …` | adhesome-structure | y | y | 01_data, 05_domains, 10_antigen_family, 10f_membership_freeze | ESMFold GPU burst 138 s for 306 sequences (2026-12-12); 05_compare ~4 min; weights downlo… | declared by WP2-D from the module READM… |
| `03_search_next` | 1 | revision copy of 03: negative-control search, saturation (capped vs uncapped) checks, library sampling (R3-07… | `(no single command: scripts run individually, usage in each header; t…` | adhesome | y | n | 01_data, 02_library, 03_search, 07_run | not measured | declared by WP2-D from the module READM… |
| `04_loci_next` | 1+2 | revision copy of 04: bit-score anchors, support clusters, validation and benchmarks of the locus calls (R3-04… | `(per dataset: bash workflow/04_loci_next/rerun_dataset.sh; validation…` | adhesome | n | n | 01_data, 02_library, 05_domains, 07_run, 10_antigen_family, 03_search_next, 10f_membership_freeze | ~4 s per 1e5 HSPs (README) | declared by WP2-D from the module READM… |
| `11a_gene_models` | 1+2 | curated and evidence-checked gene models of the OAF / oncA-like members (sub-step of 11 before the master tab… | `bash workflow/11_integration/gene_models/run_all.sh` | adhesome, adhesome-deepsig, adhesome-tmbed | n | n | 01_data, 06_expression, 08_adhesome, 09_orthology, 10_antigen_family, 12_reads, 13_xspecies_expression, 14_host_interface | not measured | ok |
| `17_conservation` | 1 | conservation and assembly-integrity checks (round 2): Dipylidium caninum contamination by T. multiceps sequen… | `nice -n 10 python3 workflow/17_conservation/10_dcaninum_contamination…` | adhesome | n | n | 01_data, 08_adhesome, 09_orthology, 10_antigen_family, 11a_gene_models | ~2 min the first time, 1 thread (README) | declared by WP2-D from the module READM… |
| `11_integration` | 1+2 | canonical OAF definition, crosswalk validation, master table, key numbers, numbers lint (template, rendered t… | `bash workflow/11_integration/run_all.sh` | adhesome, adhesome-antigen | n | n | 05_domains, 06_expression, 07_run, 08_adhesome, 09_orthology, 09b_round1_screens, 10_antigen_family, 11a_gene_models, 12_reads, 13_xspecies_expression, 14_host_interface, 10f_membership_freeze, 03_search_next, 04_loci_next | ~2 min (+ ~3 min first time: DIAMOND + minimap2) (README); measured 2026-12-12 into an em… | ok |
| `18_figures` | 2 | figures and tables of the paper from the inputs registry (inputs.tsv), with freshness / freeze checks and the… | `bash workflow/18_figures/build_all.sh` | adhesome | n | n | 10f_membership_freeze, 11a_gene_models, 11_integration, 15_structure, 17_conservation, 04_loci_next | not measured | declared by WP2-D from the module READM… |

**Two-pass order (feedback from stage 11).** Module 11 depends on every module, but steps of eight stages read
module-11 outputs back (`feedback_inputs` with writer `11_integration`): 06 (16, 17, 19 read
`results/integrated/tsol_adhesome_master.tsv`; 17 also the static `superseded_round0/` copies), 08 (53 reads
`comparative_stats_canonical.tsv`; 51's regression check reads `family_counts_by_species_canonical.tsv`), 08b
(`20_pfam_only_counts.py`: canonical counts), 09 (13 defaults to the canonical per-gene table when `--adhesome-table` is
not given), 09b (20 via `screenlib` defaults, 26: master and reconciliation), 14 (21: master and reconciliation), 11a
(round-0 freeze of the master, bundle) and 04_loci_next (gene-model benchmark). Family membership no longer comes from
module 11: it is frozen by stage `10f_membership_freeze` (`config/frozen/`, read through `workflow/lib/family_membership.py`),
which runs after 10 and before every consumer. The results are therefore produced in two passes plus a check:
**pass 1** = every stage in row order (steps that read stage-11 outputs use the previous state), then 11;
**pass 2** = the stages labelled `2` / `1+2` again, now including the feedback steps, then 11, then 18 (figures);
**verify** = a third pass must change nothing. `bash workflow/run_all.sh --list` / `--dry-run` print this order; the
cheap, cache-only regeneration that the final integration runs after a membership freeze is
`bash workflow/regenerate_all.sh` (procedure, preconditions, what is never re-run, troubleshooting:
[`REGENERATE.md`](REGENERATE.md)).

**Step-level dependencies that are resolved by step order inside pass 1** (also in `feedback_inputs`; writer != 11):
* **06 <-> 10.** 10's `07_rnaseq_align.sh` writes the HISAT2 BAMs that 06 steps 10-18 read; 10's round-1 scripts 25/26/29 read the WBPS19 GFF3 copy made by 06's `01_prepare_refs.sh` (and 07 the fastq of 06). Order: 06 steps 00-01 -> 10 -> 06 from step 02.
* **10 <- 08, 08b, 09, 15, 11.** Module 10's round-1/2 scripts read tool caches of later stages: DeepSig (08), outgroup proteomes (08b), OrthoFinder/HOGs (09), structure scores (15, step 55) and module 11's validated crosswalk (step 01; it depends only on the 01 proteomes). Module 10 is not re-run during regeneration: membership changes only through a new freeze.
* **08 <-> 09.** 08 steps 06/07/51/57/82 read 09's OrthoFinder outputs (species tree, HOGs, `id_map.tsv`); 09's adhesion layer (10, 13) reads 08's per-gene table. Order: 09 steps 01-09 (OrthoFinder, DIAMOND, CAFE5) -> 08 -> 09 steps 10-13.
* **08 <-> 14.** 08's `57_panel_same_rules.py` reads 14's panel tables (steps 20-22) and writes section 8 of `results/host_interface/SUMMARY.md`; 14 needs 08's family counts. Order: 08 -> 14 steps 20-22 -> 08 step 57 -> 14 step 23.
* **08b <-> 08.** 08b's compleasm step reuses the metazoa_odb12 lineage files that 08's `11_run_compleasm.sh` downloads (`data/interpro/compleasm_lib`) and reads 08's completeness and lectin tables; 08 steps 51/52 read 08b's outputs.
* **06 <- 08, 09, 12.** 06 step 17 reads 08's InterProScan cache and expression join, 16/17 read 09's host similarity, 11 reads 12's gDNA control reads.
* **09b, 14.** 09b runs 14's egg-specific table (`30_/31_`) and reads 14's panel membership; 14's `23_write_summary.py` reads the hand-maintained `egg_results.fragment.md` next to 09b's outputs.
* **03_search_next <-> 04_loci_next.** The saturation bound and the negative control read locus calls of 04_loci_next.
* **07** runs `workflow/07_run/locus_domains.py`, which imports `workflow/05_domains/pfam_scan.py` at run time (05's code and `data/pfam`); such code imports are listed as kind `code` in `manifests/stage_graph_edges.tsv` (not an order constraint).
* **11a** (`11a_gene_models`) is a sub-step of 11 that runs before the master table (called by `workflow/11_integration/run_all.sh` in place; not in `--outdir` mode).

Inputs/outputs per stage: columns `inputs` / `outputs` of `stages.tsv`. Wall times were measured on a shared workstation (24 cores, one RTX 5090 shared with other jobs, load 15–70); "not measured" where no record exists; the final regeneration records wall time, threads and peak memory of every step in `manifests/regeneration_timings.tsv` (S3-27). Stages 00, 04 and 10 have no single command (00: manual environment set-up; 04: library code run per assembly by 07; 10: ~45 README commands), nor do the round-2 rows 15, 03_search_next and 04_loci_next (their commands are in their READMEs / script headers; rows 15, 17, 18, 03_search_next and 04_loci_next were declared by WP2-D from the module READMEs, owners to confirm); `--execute` refuses commands written in parentheses.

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
