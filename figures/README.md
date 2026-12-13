# Figures and tables of the paper

Every figure (Fig 1–8, Fig S1–S25, the graphical abstract) and table (Table 1–3, Table S1–S28) is made by a script in
`workflow/18_figures/` from registered inputs. Nothing is drawn by hand and no number is typed into a script. This
page says what is here, how to rebuild it, how to tell a final file from a draft, and what the final rebuild on the
integration lead's inputs needs. Paths are relative to the repository root.

## 0. The set: ids, keys and references
The binding map is `figures/FIGURE_SET_FINAL.tsv` (one row per product: `key`, `new_id`, kind, old ids, panels,
message, width, planned and built height, script, work package) with its description `figures/FIGURE_SET_FINAL.md`
(section 0 maps every old id of the reviewed build to its new id; section 4 the order of first mention). A **key**
(`locus`, `copy_number`, `ts_variant_reads` …) names a product for good; the **new id** (`Fig2`, `Fig4`, `TableS6`) is
its current number. Legends, tables and scripts never type a number: they write `{ref:key}` or `{ref:key.C}`
(resolved by `textlib.resolve_refs` from the map; `fs.text.ref` in figures), so a renumbering is one edit of `new_id`.
The review of 2026-12-12 and its tracking: `figures/review/` (`art_editor/`, `science/`, `RESPONSE.tsv` with one row
per issue, `RESPONSE_SUMMARY.md`).

| main | key | | supplementary | key |
|---|---|---|---|---|
| Fig 1 | `design` | | Fig S1–S4 | `s_contigs`, `s_depth_other_loci`, `s_library_gc`, `s_longread` |
| Fig 2 | `locus` | | Fig S5–S10 | `s_copy_number_named_oaf`, `s_copy_number_onca`, `s_family_dosage`, `s_genome_collapse`, `s_read_variants`, `s_xsp_copy_number` |
| Fig 3 | `unit_species` | | Fig S11–S19 | `s_boundary`, `s_boundary_grid`, `s_embedding`, `s_structure`, `s_stable_groups`, `s_recall`, `s_synteny_arrays`, `s_family_screen`, `s_adhesion_census` |
| Fig 4 | `copy_number` | | Fig S20 | `s_other_gene_structures` |
| Fig 5 | `family` | | Fig S21–S23 | `s_egg_calibration`, `s_rnaseq_qc`, `s_adhesion_expression` |
| Fig 6 | `gene_models` | | Fig S24–S25 | `s_comparator_oaf_genes`, `s_comparator_onca_genes` |
| Fig 7 | `stage_tsol` | | Table 1–3 | `t_material`, `t_copy_number`, `t_named_members` |
| Fig 8 | `stage_taeniids` | | Table S1–S28 | `ts_*` (map) |
| graphical abstract | `graphical_abstract` | | | |

## 1. What is here
| path | content |
|---|---|
| `figures/final/` | figures whose inputs are all present and fresh: `<id>.pdf` (master), `.tif` (600 dpi), `.svg`, `.png` (300 dpi preview), `<id>_data.tsv` (every plotted value, with a `panel` column), `<id>.lint.json` (checks, fonts, key numbers, input checksums); greyscale and colour-vision previews in `previews/`; `validate_report.tsv` |
| `figures/draft/` | the same files for products rendered with `FIG_DRAFT=1` from stale or provisional inputs. **Not for submission.** |
| `figures/graphical_abstract/` | the graphical abstract (an extra product, own directory): 170 x 60 mm `GraphicalAbstract.pdf/.svg/.tif/.png`, pixel renderings `GraphicalAbstract_920x300.png` and `GraphicalAbstract_1328x531.png`, plotted data and lint record |
| `figures/data/`, `figures/derived/` | hand-written specification tables of the schematics (`fig1_concept_spec.tsv`, Fig 1A; `ga_concept_spec.tsv`, graphical abstract); tables computed by `workflow/18_figures/derive/*.py` (registered inputs like any other) |
| `figures/legends/<key>.md`, `figures/legends.md` | one legend fragment per figure, named by key (edit these; 34 fragments); all legends assembled in map order by `build_legends.py` (generated; do not edit); `legends/METHODS_NOTES.md`: facts taken out of the legends that the Methods must carry; `legends/retired/` (old fragments by old id), `legends/drafts/` (coders' notes) |
| `figures/status/`, `figures/logs/` | per product of the last run: a JSON record (status, reasons, every input with sha256 and mtime, script, time, freeze id) and a log; `logs/legends_check.tsv`: the legend checks |
| `figures/superseded/` | build archive: earlier files of a product (including every export under a retired id), moved there (never deleted); not a commit candidate (`figures/.gitignore`) |
| `figures/BUILD_STATUS.tsv`, `figures/BUILD_STATUS_draft.tsv` | status of every product of the map from the last strict and the last `--draft` build, each with the other mode's last result in extra columns |
| `figures/QA_LOG.md`, `figures/DEVIATIONS.md`, `figures/STYLE_AMENDMENTS.md` | every render iteration looked at (coders, QA editors, lead); every departure from style guide, module or plan, with its reason; the amended style rules (enforced by the lint) |
| `figures/plan/`, `figures/style/`, `figures/review/art_editor/`, `figures/review/science/` | figure plan, consistency rules, style guide, the two reviews (read-only inputs) |
| `tables/`, `tables/draft/` | final tables `<id>.tsv` (raw values), `.md`, `.docx`, `.lint.json` and `.xlsx` for long tables; the same for tables from stale or provisional inputs (**not for submission**) |

## 2. Rebuilding
One command from the repository root rebuilds everything. It activates the conda environment `adhesome` through
`workflow/lib/paths.sh` (keys `conda_base` / `env_adhesome` of `config/paths.yml`, else `ADHESOME_CONDA_BASE` or the
`conda` on `PATH`), runs under `nice -n 10` on one CPU thread and needs no GPU. Run `all` first, then `draft` (a strict
build moves the draft copy of a PENDING or STALE product to the archive).
```bash
make -C workflow/18_figures all          # strict: derived tables, figures, tables, validation, legends, number check
make -C workflow/18_figures draft        # the same with FIG_DRAFT=1: stale inputs render to figures/draft, tables/draft
make -C workflow/18_figures all ONLY=Fig4,TableS6     # some products (and their derived tables); also draft ONLY=...
workflow/18_figures/build_all.sh --draft --only FigS19,FigS20 --skip FigS20 --no-validate --kind figures
make -C workflow/18_figures validate     # figstyle.validate on final/ and draft/ (also: legends, numbers, status)
make -C workflow/18_figures legends      # figures/legends.md + checks (0 errors expected)
make -C workflow/18_figures test         # pytest of tests/ (infrastructure and figstyle)
```
`--skip` leaves products out and keeps their status rows. One product can be run directly from `workflow/18_figures/`:
`FIG_DRAFT=1 python -B fig4_copy_number.py` (exit 0 rendered, 3 PENDING, 4 STALE, 1 ERROR); tables:
`python -B tables/ts_variant_reads.py`. `build_all.sh` fails only if a product is ERROR or a FINAL figure fails the
validator or the key-number check.

## 3. FINAL, DRAFT, PENDING, STALE
| status | meaning | files |
|---|---|---|
| FINAL | every input present and fresh; no freeze-dependent input, or the current freeze is the final one | `figures/final/`, `tables/` |
| DRAFT | rendered from a provisional state: a stale input loaded under `FIG_DRAFT=1`, a freeze that is not the final one, or a team report not yet written | `figures/draft/`, `tables/draft/` only |
| PENDING | an input is missing (no file or path, missing columns, a `.lock` file, a key number absent or not `ok`, a required team report absent) | none in `final/`; a draft only if the draft build could render it |
| STALE | an input is older than its freshness rule allows | none in `final/`; draft as above |

- **Freeze rule.** Inputs with `depends_on_freeze=1` derive from the family-membership freeze in `config/frozen/`;
  the final freeze is `freeze2` (`final_freeze_id` in `workflow/18_figures/build_config.tsv`), now current. A
  freeze-dependent file older than the current freeze, or carrying another `freeze_id`, is STALE.
- **`not_before`**: a file modified before the time in its registry row is STALE. **Derived tables** are STALE when
  older than their derive script or a `from=` source, or when a source is stale.
- **Report gate** (`workflow/18_figures/reports.tsv`): every script reading a read-based result calls
  `figio.require_report("reads_locus")`; the report `reviews/round2/implementation/team_reads_locus.md` exists.

The honest status of a product is its `figures/status/<id>.json` (last run) and its row in
`figures/BUILD_STATUS.tsv` (last build); section 8 sums them up. **Never use a file from `figures/draft/` or
`tables/draft/` as final, and never copy one into `final/`.**

## 4. Inputs and key numbers
`workflow/18_figures/inputs.tsv` is the only list of inputs (10 columns: `name`, `path`, `kind`, `required_columns`,
`depends_on_freeze`, `not_before`, `producer`, `status`, `used_by`, `note`; see `README_build.md`). Append, never
rewrite. Check from `workflow/18_figures/` with `python -B figio.py --row NAME`, `python -B figio.py --check` (every
registry row and every product of the map, by new id and key, with report gates),
`python -B inventory/check_inputs_tsv.py` and `python -B inventory/script_inputs.py --used-by`. The per-figure data
notes of the old set are in `inventory/retired_old_ids/` (old ids).

Key numbers come from the tables listed in `workflow/18_figures/numbers_tables.tsv` (`results/integrated/key_numbers.tsv`,
`results/antigen_family/r2_key_numbers.tsv`, `results/read_based/r2_key_numbers.tsv`): `fs.numbers.num("key")`,
`fs.numbers.rng` (range-valued keys, status "range") and `fs.numbers.text` (status "text"/"set") in scripts;
`{num:key}`, `{num:key:decimals}`, `{num:key:rng}`, `{num:key:text}` in legends and tables. A key that is absent, not
usable or different in two tables makes the product PENDING. Every key used is recorded in `<id>.lint.json`;
`make … numbers` (`check_numbers.py`) and the validator's `numbers` check report a changed value (STALE NUMBER).

## 5. Style: `figstyle`, the amended rules and the lint
`workflow/18_figures/figstyle/` fixes the look (`figstyle/API.md`, section "Amended rules"); the rules of the revision
are in `figures/STYLE_AMENDMENTS.md` and are enforced by the lint that `fs.save` runs on the live figure (strict:
any error refuses the save). Beyond size, 8/12-pt text, font, line widths, palette, no alpha, no titles, overlaps and
wording, the amended lint checks: marker size by shape (equal ink); rotated heads at ≥ 5.1-mm pitch; depth-row labels
outside the rows; one colour scale and one vertical colour bar per quantity per figure; heads that name and do not
state (warning); process words and internal ids (supplementary exception through
`figstyle/data/supplementary_id_allowlist.tsv`, generated by `python -B -m figstyle.make_id_allowlist`); one name per
class from `figstyle.names` (also used by legends and tables); gene/locus italic, protein roman; the two copy-number
axis titles; "k/n" fractions; log-axis ticks; reference-line names; stage vocabulary; minimum sizes (depth rows 12 mm,
labelled rows 3.6 mm, x–y data area ≥ 35 mm unless declared `fs.compact`); panel letters for every plot with its own
axes; hexagon size; four cell states (0, not detected, not assessed, not applicable). Widths 85, 132 or 170 mm; heights
in 5-mm steps (≤ 215 mm). Panels are separated by gutters of at least 8 mm (the one hard layout rule, an error
for main figures); panel count (≤ 6), words in the artwork and annotation length (≤ 8 words) are reported as warnings. The validator (`python -m figstyle.validate DIR --manifest
workflow/18_figures/figures.tsv`; `extras.tsv` for the graphical abstract) checks lint, page size, fonts, font sizes,
raster, alpha, TIFF, file size, names, wording, numbers, data table and minimum font (14 checks; `names` does not apply
to the graphical abstract). Journal profile: `profile` in `build_config.tsv` (`plos`) or `FIG_PROFILE`.

## 6. Legends and tables
**Legends.** One fragment per figure, `figures/legends/<key>.md`: first line the caption title in bold (≤ 15 words),
then one paragraph per lettered panel in the order of the letters (`(A) …`, `(B, C) …`, `(D–F) …`; a single-panel figure
names no letter), then an optional line of abbreviations. Numbers by `{num:…}` or present in `<id>_data.tsv`;
cross-references only `{ref:key}` / `{ref:key.panel}`; species in full at first mention, then *T.* / *E.* only. No
methods narrative (it goes to `legends/METHODS_NOTES.md` for the Methods), no process words, no build text.
`python -B workflow/18_figures/build_legends.py` writes `figures/legends.md` (34 legends in map order, nothing else) and
`figures/logs/legends_check.tsv`, and exits 1 on any ERROR: missing or stray fragment, unresolved `{num:}` / `{ref:}`,
wording or process-word finding, typed "Fig N" / "Table SN", more than 300 words or a title over 15 words, panel
letters different from the letters drawn (the `panel` column of the plotted data). Warnings: length outside the target
(main 120–250, supplementary 60–180, graphical abstract ≤ 60 words), numbers not found in the plotted data, and
supplementary products first cited out of numbering order.

**Tables.** One script per table, `workflow/18_figures/tables/<key>.py` (`KEY = "<key>"`, `TID =
tablelib.product_id(KEY)`), registered in `tables.tsv`; `tablelib.write_table` writes TSV, Markdown, DOCX (three-rule
template generated by script, open-tested), lint record and, above 60 rows, XLSX; parts with spanner rows, lettered
footnotes, cell states (en dash = not applicable, NA = not assessed, "not detected" in words), number typography,
registry italics, `{ref:}` cross-references and the same wording checks as the legends (`README_build.md`).

## 7. The final rebuild on the integration lead's inputs (done 2026-12-13)
`results/integrated/FIGURE_INPUTS_HANDOVER.md` (written 11:02) was processed and the strict build run on it
(`build_all.sh`, 11:20; all 33 figures and the graphical abstract FINAL, validator pass; 280 tests pass). The
membership is freeze 2 (sets identical to freeze 1). What changed in this layer:

| product | change at the handover |
|---|---|
| Fig 6 (panel C key), its legend | the count column "OAF models" follows the canonical evidence classes (keys `oaf_models_evidence_class_r2__*`: 10, 6, 6, 11, 4 and 5 fragments of 42); tile fill unchanged |
| Fig S23 (panel C), Table S24 | egg RNA evidence class of the 42 OAF models on the selected models (6, 2, 1, 29, 4; keys `egg_class_oaf42_new_*`); the counts on the WBPS19 introns are a superseded basis |
| Table 3 | the column with the egg class on the WBPS19 introns (superseded basis) removed |
| Table S21 | egg class and counts on the selected model; published variant forms as curated in the member table (ruling 12 wording) |
| Table S7 | part E counted on the loci flagged as final by the read team (66 OAF loci, 18 oncA-like genes); now FINAL |
| Table S28 | part D from `manifests/regeneration_timings.tsv` (time and memory per stage); now FINAL |
| `inputs.tsv` | `stage_timing`, `kmer_spectrum`, `fragment_flags_freeze2`, `published_results_columns` registered; `loci_join_summary` column renamed |

Every other printed value named in the handover was compared with its canonical key and is unchanged (joint estimate
4.3, 3.6–5.2 with the k-mer estimates 5.6 and 5.1; Y69 and TSOL16B-type read counts; genome size 245–253 / 190–236 /
122.4 Mb; *T. multiceps* per-locus value 0.79; egg fragments of *TSOL18* 1,200/2,334 coding and 1,139/2,869 3′-UTR).
The source data (`<id>_data.tsv`) of every supplementary figure other than Fig S23 are byte-identical to the build
before the handover. No key with status `pending_phase_B`, `superseded_basis`, `supplement_only` or `not_reported` is
read by name. The `# HANDOVER` comments left in the scripts mark where a value is read from a module table and
asserted against a key; no canonical key is outstanding.

Checks of the handover (section 6): `11_lint_summaries.py --docs figures/legends.md 'tables/*.md'` reports 30
"stale value" matches, all coincidental numbers in table cells (protein counts, read counts), none in a legend;
`check_outputs_consistency.py --strict` fails on 7 items outside this layer's write access: six lines of the read-only
planning files `figures/plan/*` and `figures/style/existing_figures_critique.tsv` (a transcript name used as a gene label; one withdrawn flag name) and
the regeneration stamp of the integration.

**Still pending.** Table S12 (genome-wide search): its key table is locked until the locus layer (phase B) ends; build
it with `./build_all.sh --only TableS12`, then `python -B status_table.py --write`. Table S1 is DRAFT: 387 records of
the accession table carry no citation (upstream). Locus sentences about the two Peruvian assemblies stay out of the
legends until phase B.

## 8. Status of every product
Generated by `python -B workflow/18_figures/status_table.py --markdown --write` from the map, the last-run records
`figures/status/*.json`, the two status files and the manifests (`figures.tsv`, `extras.tsv`, `tables.tsv`).
<!-- STATUS:BEGIN -->
| id | key | content | status (last run) | waiting for | draft rendered | size (mm) |
|---|---|---|---|---|---|---|
| Fig1 | `design` | Study design: collapsed copies in reads, the species examined and the *Taenia solium* material | FINAL | – | final | 170 × 190 |
| Fig2 | `locus` | The *TSOL18* locus of *Taenia solium*: assembled contigs, read depth, junctions and a compatible arrangement | FINAL | – | final | 170 × 185 |
| Fig3 | `unit_species` | The 18K unit across *Taenia* species and the *Taenia multiceps* array in long reads | FINAL | – | final | 170 × 185 |
| Fig4 | `copy_number` | Copy number of the vaccine-antigen loci of *Taenia solium* and the differences between their copies | FINAL | – | final | 170 × 190 |
| Fig5 | `family` | Where the FnIII-like oncosphere-antigen family is found, and the limit of its detection | FINAL | – | final | 170 × 205 |
| Fig6 | `gene_models` | Gene models of the FnIII-like oncosphere-antigen family: spliced-read support, split genes and evidence | FINAL | – | final | 170 × 195 |
| Fig7 | `stage_tsol` | Stage of transcription of the oncosphere-antigen family gene models in *Taenia solium* | FINAL | – | final | 170 × 150 |
| Fig8 | `stage_taeniids` | Stage of transcription of the oncosphere-antigen family types in three other taeniids | FINAL | – | final | 170 × 105 |
| GraphicalAbstract | `graphical_abstract` | Collapsed *TSOL18* copies in *Taenia solium* reads | FINAL | – | final | 170 × 60 |
| FigS1 | `s_contigs` | Contigs carrying *TSOL16*, *Tso31* and the *TSO45* genes in the four *Taenia solium* assemblies | FINAL | – | final | 132 × 85 |
| FigS2 | `s_depth_other_loci` | Read depth along the *TSOL16* contig and the contig of *Tso31* and the *TSO45* genes | FINAL | – | final | 170 × 200 |
| FigS3 | `s_library_gc` | GC response of the *Taenia solium* libraries and agreement between two libraries of one DNA | FINAL | – | final | 170 × 135 |
| FigS4 | `s_longread` | *Taenia multiceps* long reads over the 18K array, and a predicted digest of the unit | FINAL | – | final | 170 × 175 |
| FigS5 | `s_copy_number_named_oaf` | Copy number of the named and OAF-only family loci of *Taenia solium* | FINAL | – | final | 170 × 210 |
| FigS6 | `s_copy_number_onca` | Copy number of the oncA-like loci of *Taenia solium* | FINAL | – | final | 85 × 195 |
| FigS7 | `s_family_dosage` | Sequence dosage of the family loci and of other genes of *Taenia solium* | FINAL | – | final | 132 × 95 |
| FigS8 | `s_genome_collapse` | Collapsed sequence in the *Taenia solium* assembly and the size of the genome | FINAL | – | final | 170 × 170 |
| FigS9 | `s_read_variants` | Shared genotypes and the published TSO45-type differences on the reads of nine *Taenia solium* libraries | FINAL | – | final | 170 × 185 |
| FigS10 | `s_xsp_copy_number` | Read-based copy number in three other *Taenia* species: the 18K unit and every family locus | FINAL | – | final | 170 × 200 |
| FigS11 | `s_boundary` | The edge of the oncosphere-antigen family as a band of join levels | FINAL | – | final | 170 × 170 |
| FigS12 | `s_boundary_grid` | Gene models called by the family rule over its score floor and margin | FINAL | – | final | 170 × 165 |
| FigS13 | `s_embedding` | Embedding of all FnIII-like units | FINAL | – | final | 170 × 125 |
| FigS14 | `s_structure` | Predicted structure of the *Mesocestoides corti* units and of the oncA-like units | FINAL | – | final | 170 × 140 |
| FigS15 | `s_stable_groups` | Stable groups of FnIII-like units in the unit tree | FINAL | – | final | 170 × 190 |
| FigS16 | `s_recall` | Recall of the family rule on held-out and on simulated diverged units | FINAL | – | final | 170 × 210 |
| FigS17 | `s_synteny_arrays` | Gene order around the named arrays of the family in taeniid assemblies | FINAL | – | final | 170 × 175 |
| FigS18 | `s_family_screen` | The oncosphere-antigen family among orthogroups found only in taeniid gene sets | FINAL | – | final | 170 × 165 |
| FigS19 | `s_adhesion_census` | Adhesion-domain families and host-interface comparator families per gene set | FINAL | – | final | 170 × 185 |
| FigS20 | `s_other_gene_structures` | Spliced-read support of the other family gene models of *Taenia solium* with covered exons | FINAL | – | final | 170 × 145 |
| FigS21 | `s_egg_calibration` | Calibration of the egg RNA evidence scale of *Taenia solium* | FINAL | – | final | 170 × 115 |
| FigS22 | `s_rnaseq_qc` | Structure of the *Taenia solium* RNA-seq libraries | FINAL | – | final | 170 × 190 |
| FigS23 | `s_adhesion_expression` | Transcription of the adhesion-domain families of *Taenia solium* per stage group | FINAL | – | final | 170 × 190 |
| FigS24 | `s_comparator_oaf_genes` | Per-gene stage profiles of the oncosphere-antigen family gene models in three other taeniids | FINAL | – | final | 170 × 175 |
| FigS25 | `s_comparator_onca_genes` | Per-gene stage profiles of the oncA-like FnIII group in three other taeniids | FINAL | – | final | 170 × 140 |
| Table1 | `t_material` | *Taenia solium* material: assemblies, genomic libraries and RNA-seq libraries | FINAL | – | final | – |
| Table2 | `t_copy_number` | Copy number of the vaccine-antigen loci of *Taenia solium* by read depth and by k-mers | FINAL | – | final | – |
| Table3 | `t_named_members` | Named members of the family in *Taenia solium* | FINAL | – | final | – |
| TableS1 | `ts_data_sources` | All data used: accessions, releases, checksums | DRAFT | – | yes | – |
| TableS2 | `ts_nomenclature` | Nomenclature: names, synonyms and accessions of the antigens | FINAL | – | final | – |
| TableS3 | `ts_junctions` | Junctions at the TSOL18 locus | FINAL | – | final | – |
| TableS4 | `ts_unit_species` | The 18K unit across species; read-based copy number in other *Taenia* | FINAL | – | final | – |
| TableS5 | `ts_locus_copy_number` | Copy number of every family locus in every library, by depth and by k-mers | FINAL | – | final | – |
| TableS6 | `ts_variant_reads` | Reads at published variant sites per library; the two TSA18 forms in *Taenia saginata* reads | FINAL | – | final | – |
| TableS7 | `ts_genotypes` | Which libraries share a genotype; variation between the sequenced genotypes | FINAL | – | final | – |
| TableS8 | `ts_membership` | Family membership: gene models and loci of all gene sets and assemblies | FINAL | – | final | – |
| TableS9 | `ts_complement` | Family complement per gene set; assembled loci, not copy numbers, per genome | FINAL | – | final | – |
| TableS10 | `ts_boundary` | Boundary of the family: sensitivity band and held-out specificity | FINAL | – | final | – |
| TableS11 | `ts_absence` | Species in which no member was called, with data level and best candidate | FINAL | – | final | – |
| TableS12 | `ts_genome_search` | Genome-wide translated search: one row per assembly, with its validation (map title; not rendered yet) | PENDING | key_numbers_r2_loci (missing) | no | – |
| TableS13 | `ts_structure` | Predicted-structure comparison: sets, quality filter, calibration, verdicts | FINAL | – | final | – |
| TableS14 | `ts_stable_bipartitions` | Stable bipartitions of the unit tree by composition | FINAL | – | final | – |
| TableS15 | `ts_recall` | Predicted recall of a diverged homologue under every rate basis | FINAL | – | final | – |
| TableS16 | `ts_synteny` | Synteny groups with positional evidence and the outgroup intervals | FINAL | – | final | – |
| TableS17 | `ts_screen` | Family-agnostic screen: rank of the family at every level, filter and ordering | FINAL | – | final | – |
| TableS18 | `ts_large_family_share` | Share of family gene models per species against size-matched orthogroups | FINAL | – | final | – |
| TableS19 | `ts_census` | Adhesion-domain census: family definitions, counts per gene set, the one comparison | FINAL | – | final | – |
| TableS20 | `ts_host_panel` | Host-interface comparator panel | FINAL | – | final | – |
| TableS21 | `ts_gene_models` | All family gene models: selected model, evidence, integrity, predictions, stage evidence, copy number | FINAL | – | final | – |
| TableS22 | `ts_mixed_architecture` | Spliced-read check of the mixed-architecture gene models | FINAL | – | final | – |
| TableS23 | `ts_egg_evidence` | Egg RNA evidence per gene | FINAL | – | final | – |
| TableS24 | `ts_adhesion_gene_expression` | Per-gene TPM of the adhesion-domain genes of *Taenia solium* per stage group, with the egg RNA evidence class | FINAL | – | final | – |
| TableS25 | `ts_comparator_calls` | Stage calls of family genes in comparator species, with the library design | FINAL | – | final | – |
| TableS26 | `ts_key_numbers` | Every number quoted in the text, with definition and source | FINAL | – | final | – |
| TableS27 | `ts_claims` | The claims of this study and where their evidence is shown | FINAL | – | final | – |
| TableS28 | `ts_methods` | Differential expression and contrasts; annotation crosswalk; compute resources | FINAL | – | final | – |

Totals (figures: FINAL 34; tables: DRAFT 1, FINAL 29, PENDING 1). Last strict build row written 2026-12-13T11:31:02-05:00.
<!-- STATUS:END -->
