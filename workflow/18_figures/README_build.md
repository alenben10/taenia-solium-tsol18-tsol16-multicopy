# Building the figures and tables

The products are those of the binding map `figures/FIGURE_SET_FINAL.tsv` (Fig 1–8, the graphical abstract, Fig S1–S25,
Table 1–3, Table S1–S28), each named by a key that never changes and a new id that may; what is where, the old-id ->
new-id table and the status of every product are in `figures/README.md`. Everything re-renders with one command once
the final numbers land. A product whose inputs are missing or stale
fails loudly with the reason and is listed as PENDING or STALE. Nothing renders silently from an outdated file.

## Rebuild

```bash
make -C workflow/18_figures all              # derived tables, figures, tables, validation, legends, numbers check
make -C workflow/18_figures draft            # the same with FIG_DRAFT=1: stale inputs render to figures/draft
make -C workflow/18_figures all ONLY=Fig2,Table1
make -C workflow/18_figures status           # READY / STALE / PENDING per input and per product (reads nothing else)
make -C workflow/18_figures figures | tables | legends | validate | numbers | style | test
workflow/18_figures/build_all.sh [--draft] [--only Fig2,FigS5,Table1] [--no-validate] [--kind all|figures|tables]
python workflow/18_figures/figio.py --row NAME   # one registry row: file, mtime, sha256, columns found, freshness
```
`build_all.sh` runs under `nice -n 10` on one thread and activates the conda env `adhesome` through the shared
resolver (`workflow/lib/paths.sh` -> `adhesome_activate adhesome`: `config/paths.yml` keys `conda_base` /
`env_adhesome`, else `ADHESOME_CONDA_BASE`, `conda` on PATH or `$CONDA_EXE`; no machine path in any file here).
Journal profile (plos, elsevier, bmc): `profile` in `build_config.tsv`, overridden by the environment variable
`FIG_PROFILE`; the same value reaches `figstyle.use()` in every script (which call `fs.use()` without argument) and
the validator (`build.py`, `make validate`). A profile changes panel-letter case and the delivered copies only.
`--skip Fig5,FigS7` leaves products out (e.g. a script another coder is still writing); their status rows are kept.
It does five things:

1. It recomputes derived tables whose files are missing or older than their sources or script, in dependency order.
2. It runs each script of `figures.tsv` and `tables.tsv` in its own process.
3. It runs `python -m figstyle.validate` on each output directory that received figures.
4. It runs `build_legends.py` (which writes `figures/legends.md` and `figures/logs/legends_check.tsv`) and
   `check_numbers.py`.
5. It writes `figures/BUILD_STATUS.tsv` and prints a summary.

Logs go to `figures/logs/<id>.log`. The per-product records go to `figures/status/<id>.json`; each lists its status,
the reasons, every input with its sha256 and mtime, the script, the time and the freeze id.

## The registry `inputs.tsv`

The file is tab-separated. Lines starting with `#` are comments. It has one row per logical input:

| column | meaning |
|---|---|
| `name` | logical name (snake_case, unique); the only thing a script names |
| `path` | relative to the repository; a glob only if `kind=glob`; empty while the file name is unknown (PENDING) |
| `kind` | `tsv`, `csv`, `json` (via `figio.load`), `newick`, `fasta`, `text` (via `figio.path`), `glob` (via `figio.paths`) |
| `required_columns` | comma-separated; missing ones make the input PENDING (the message lists missing and found columns) |
| `depends_on_freeze` | `1` if the content derives from the family-membership freeze |
| `not_before` | ISO-8601 time (naive = local time); a file modified earlier is STALE (expected round-2 regeneration) |
| `producer` | module, script or team that writes it; `derive/<script>.py` marks a derived table |
| `status` | `ready` / `draft` / `pending`: informational only (the file system decides) |
| `used_by` | comma-separated figure and table ids (used by `--check` and by `--only` for derived tables) |
| `note` | free text; derived tables name their sources as `from=<name1>,<name2>` |

## Freshness rules (`figio.load` / `path` / `paths`)

These conditions make an input **PENDING** (exception `PendingInput`, exit 3):
- it is not registered;
- it has no path;
- no file exists at the path, or the glob matches nothing;
- the file is unreadable as its kind;
- required columns are missing;
- a derived table's source is pending;
- a `{num:key}` key number is absent or its status is not `ok`.

These conditions make an input **STALE** (exception `StaleInput`, exit 4):
- (a) `not_before` is set and the file's mtime is earlier;
- (b) `depends_on_freeze=1` and the file is older than the `created` time of the current freeze in
  `config/frozen/VERSION`, or it has a `freeze_id` column holding any other id;
- (c) for a derived table: the table is older than its derive script or than any `from=` source, or a source is
  itself stale (checked transitively).

A derived table inherits freeze dependence from its sources. Times are compared as timezone-aware datetimes.
In the real repository the freeze record is read through `workflow/lib/family_membership.py`, which also verifies
`SHA256SUMS`.

## Draft versus final

`figio.outdir()` returns `figures/final` only if two conditions hold. First, every input loaded by the process was
fresh. Second, either no loaded input depends on the freeze, or the current freeze id equals `final_freeze_id` in
`build_config.tsv` (`freeze2`). Otherwise it returns `figures/draft`. The same rule gives `tables` versus
`tables/draft` for `table_outdir()`. While the current freeze is `freeze1`, every freeze-dependent product is
therefore DRAFT, even in strict mode.

`FIG_DRAFT=1` (`--draft`) only lets stale inputs load: it prints a warning to stderr, records the input as stale,
and sends the product to draft. Fresh products still go to final in draft mode.

`figio.report()` moves the other directory's copy of the product to `figures/superseded/<build id>/...`. So does a
PENDING, STALE or ERROR exit. An old final copy therefore never sits next to a newer draft.

## Exit codes and statuses

Exit codes of each script (`figio.main_guard`) are 0 (rendered: FINAL or DRAFT), 3 (`PENDING <id>: <input>:
<reason>`), 4 (`STALE <id>: ...`) and 1 (ERROR, with a traceback).

`build_all.sh` exits 0 only when both of these hold:
- no product or derived table is ERROR;
- every FINAL figure passes `figstyle.validate`, and no final lint record carries a stale key number.

If figstyle cannot validate, a FINAL figure counts as failing. PENDING, STALE and DRAFT products are reported, not
errors.

There are two status files, one per mode. A strict build writes `figures/BUILD_STATUS.tsv` (the honest status);
a `--draft` build writes `figures/BUILD_STATUS_draft.tsv` (what was rendered with `FIG_DRAFT=1`). Both have the
columns `product_id`, `kind` (derived/figure/table), `status`, `reason`, `stale_or_missing_inputs`, `validator`,
`outdir`, `script`, `time` and `freeze_id`, followed by the other mode's last result:
`draft_status`, `draft_rendered` (yes/no), `draft_outdir`, `draft_reason`, `draft_time` in `BUILD_STATUS.tsv`;
`strict_status`, `strict_reason`, `strict_time` in `BUILD_STATUS_draft.tsv`. Each build refreshes these columns in
the other file, so one row of `BUILD_STATUS.tsv` gives the strict status and whether a draft exists. For a PENDING or
STALE product, `stale_or_missing_inputs` lists what the run reported first and then every other input of the script
that is not READY now (static reading, `inventory/script_inputs.py`), e.g. `report:reads_locus,kmer_spectrum(PENDING)`.
Products of the map (`figures/FIGURE_SET_FINAL.tsv`; the old plan files only when the map is absent) without a
manifest row are listed as `NOT SCRIPTED` (not an error), so the table always holds every product of the map.
Derived tables report UPDATED, CURRENT, PENDING, STALE or ERROR. A full build rewrites the file of its mode; an
`--only`, `--skip` or `--kind` build keeps the rows of products it did not run. `figures/legends.md` holds the legends
only (no status); the status of every product is `python -B status_table.py --markdown` (last-run records first, then
the status files), written into `figures/README.md` section 8 by `--write`.

A product whose strict status is PENDING or STALE has no files in `figures/final` or `tables/` (only, after a draft
build, in `figures/draft` / `tables/draft`). Build order for a full refresh: strict first, then `--draft`.

## Team-report gate (`reports.tsv`, `figio.require_report`)

`reports.tsv` (team, path, note) names team reports whose absence makes a team's results provisional
(CONTRIBUTING 6.6). `figio.require_report("reads_locus")` is the first statement of `main()` in every script that reads
a registry row under `results/read_based/` (directly or through a derived table). Strict mode: the product is
PENDING with `report:reads_locus: team report not yet written: reviews/round2/implementation/team_reads_locus.md`
(exit 3; nothing in final/). `FIG_DRAFT=1`: no exception; the reason is recorded (`figio.mark_draft`), the product
goes to draft, never final, and the reason appears in `figures/status/<id>.json` (`reasons`, `report_gates`) and in
`BUILD_STATUS_draft.tsv`. `figio.py --check` shows the gate per product. The gated set is computed, not typed:
`python inventory/script_inputs.py --read-based`; `tests/test_infrastructure.py` fails if a gated script lacks the call.
Gated now (new ids of figures/FIGURE_SET_FINAL.tsv): Fig1–Fig5, FigS2–FigS10, Table1–Table3, TableS3–TableS7,
TableS26. The report exists (`reviews/round2/implementation/team_reads_locus.md`), so the gate is open.

## Changes of the hardening pass (2026-12-12, after the 17:53 host restart; figure and table ids of the old set)

- No machine path in this directory (CONTRIBUTING 6.1): scripts use `HERE = Path(__file__).resolve().parent`;
  `build_all.sh` / `Makefile` activate conda through `workflow/lib/paths.sh`; the validator writes repo-relative
  directories into `validate_report.tsv`; `figures/.gitignore` keeps the build archive `figures/superseded/` out of
  the commit candidates.
- Team-report gate (above); two status files with cross-mode columns; NOT SCRIPTED rows; `--skip`.
- Registry: duplicates merged (`xsp_kmer_qc`), renamed columns fixed (`model_evidence_classes_r2`, `gene_groups_r2`),
  work-around rows `_v2` / `_s16` merged into `model_evidence_classes_r2` (scripts updated), pathless placeholders
  replaced by the delivered rows (`accession_table`, `joint_copy_number_estimate`, `mixed_architecture_check`),
  `kmer_copy_number_all_loci`, `collapsed_by_class`, `xsp_copy_number`, `conservation_columns` point at landed files,
  `used_by` generated (`inventory/script_inputs.py --used-by`; entries of not-yet-scripted products kept), `status`
  = `figio --check`. Backup: `inventory/inputs.tsv.bak_<time>`. A file written in the 17:45-17:54 kill window gets
  `not_before` 17:54 (CONTRIBUTING 6.7).
- Table 1 "read counts at variant sites" from `published_variant_read_support` (as Fig 1C, Table S13; Zambian egg
  libraries included). Table 2: joint estimate with a library term (`joint_copy_number_supported_sets`, as Fig 4A;
  asserted equal to `Fig4_data.tsv`), every range over the four interpretable libraries other than GA IIx.

## Revision phase (2026-12-13)

- **Map and references.** `figures/FIGURE_SET_FINAL.tsv` is binding: scripts carry the new names
  (`fig4_copy_number.py`, `figS_read_variants.py`, `tables/ts_variant_reads.py` …); retired scripts are in
  `retired/` and appear in no manifest, test or document; their old exports are in `figures/superseded/`. Every
  cross-reference is `{ref:key}` / `{ref:key.C}` (`textlib.resolve_refs`; `fs.text.ref` inside figures).
- **Amended style rules** (`figures/STYLE_AMENDMENTS.md`, `figstyle/API.md` "Amended rules") are enforced by the
  strict lint (CONTRIBUTING 7.4); a false positive is reported with its triggering text, never worked around.
- **Legends** by key, checked by `build_legends.py` (word count with a hard maximum of 300, panel letters against the
  plotted data, `{ref:}` / `{num:}` resolution, wording, process words, typed references; `figures/README.md`
  section 6). Facts moved out of the legends: `figures/legends/METHODS_NOTES.md`.
- **Review tracking**: `figures/review/RESPONSE.tsv` (160 rows, every row with a status), `RESPONSE_SUMMARY.md`.
- **Data handover.** Values the science review questioned are read from the tables it names and marked
  `# HANDOVER: <what>` until `results/integrated/FIGURE_INPUTS_HANDOVER.md` names canonical keys; the list of marks
  and the steps of the final rebuild are in `figures/README.md` section 7.
- **Graphical abstract**: `graphical_abstract.py` (row in `extras.tsv`), 170 x 60 mm plus 920 x 300 px and
  1,328 x 531 px renderings in `figures/graphical_abstract/`.

## Adding things

**A figure:**
1. Write `figN_<topic>.py` following CONTRIBUTING.md section 3. Load every input before calling `figio.outdir()`,
   and end with `if __name__ == "__main__": figio.main_guard(main, "FigN")`.
2. Add its row to `figures.tsv`.
3. Register every input in `inputs.tsv` with `used_by`.
4. Add its row to `figures/FIGURE_SET_FINAL.tsv` (key, new_id, kind, …) and write `figures/legends/<key>.md`
   (bold title, one paragraph per lettered panel; numbers as `{num:key}` / `{num:key:decimals}` / `{num:key:rng}`
   or present in `<id>_data.tsv`; references as `{ref:key}`); `python -B build_legends.py` must report 0 errors.

**A table:**
1. Write `tables/<key>.py`, where `<key>` is the table's key in `figures/FIGURE_SET_FINAL.tsv` (`t_material`,
   `ts_variant_reads` ...). The script sets `KEY = "<key>"` and `TID = tablelib.product_id(KEY)`: the product id and
   the printed number ("Table S6") come from the map, so a renumbering is one edit there. It calls
   `tablelib.write_table(TID, df, title=..., notes=..., cell_states=...)` (or `parts=[tablelib.Part(...), ...]`)
   inside `figio.main_guard(main, TID)`. A test fails if a table script types a table number.
2. Add its row to `tables.tsv` (table_id = the map's new_id, script, inputs, note starting with the key).

`write_table` (tablelib) writes `.tsv` (raw values; one TSV per part when the parts have different columns),
`.md`, `.docx`, `.lint.json` and, for a long table, `.xlsx`:
- **Template.** `tables/template/reference.docx` is generated by script (`python tablelib.py --template`; rebuilt
  when tablelib.py is newer) from pandoc's default reference: Arial 8 pt defaults and theme fonts, styles Table Title
  (9 pt bold), Table Part, Table Header, Table Cell, Table Note (8 pt) and the table style "Three-rule table". Every
  table DOCX is that package with a generated body (python-docx and openpyxl are not in the env `adhesome`; the
  OOXML is written directly, in schema order): top rule, rule under the header, bottom rule, no vertical or inside
  rule, no shading, header row repeated on every page (`tblHeader`), rows not split, column widths per table
  (computed from the text with Arial metrics, or `column_widths` in mm), portrait A4 with 2 cm margins unless the
  columns do not fit or portrait would wrap the cells into many more lines (then landscape, 1.5 cm margins).
- **Parts and spanner rows** (A-099, A-102): `group_column` turns a grouping column into bold spanner rows; one grid
  per `Part` (own columns, own heading). A column named `part` becomes spanner rows in `_tablesA.write` /
  `_suppB.write`.
- **Notes** (A-106): `Note(text, header=<column>)`, `Note(text, key=k)` with `Mark(value, k)` in cells or spanner
  values, `Note(text, title=True)`; letters a, b, c ... in order of appearance, superscript; general notes first,
  then the lettered notes, then one last line with the symbol definitions and the abbreviations.
- **Cell states** (A-101): not applicable prints an en dash, not assessed prints "NA" (both defined in that one
  line); not detected stays in words. An empty cell without a state is an error.
- **Numbers** (A-103, A-105): thousands separators, U+2212 minus, en-dash ranges, unspaced per cent, "×", "±",
  coordinates "contig:1,843–2,986" (`textlib.typography`), formatters `textlib.frac`, `mb`, `kb_or_mb`, `pct`,
  `interval`, `value_range`; numeric columns are decimal-aligned (a decimal tab per cell line in the DOCX, right
  alignment in the Markdown); an interval goes on the second line of its cell.
- **Italics** (A-100): species and genera everywhere (titles, cells, notes), gene / locus / transcript names
  everywhere, protein spellings only in `gene_columns`; from the name registry (`textlib.names()`: species of
  `figstyle.names`, gene and protein names of `nomenclature_synonyms.tsv`; a thin adapter if figstyle.names cannot
  be imported).
- **Cross-references** (CONTRIBUTING 7.3): `{ref:key}` / `{ref:key.C}` / `{ref:key.B,C}` in titles, notes and cells
  are resolved from `figures/FIGURE_SET_FINAL.tsv` (`textlib.resolve_refs`, shared with the legends); an unknown key
  fails the table; without the map the key is printed and the table goes to draft. A typed "Fig 4" / "Table S13" in
  authored text is a wording error.
- **Wording**: every printed text (all rows, also those only in the XLSX) passes `figstyle.wording`, the class-name
  check of `figstyle.names`, the process-word check (`textlib.process_word_findings`: round-N, freeze, frozen,
  module N, registry, read team, plotted-data, test, draft, pending, snake_case identifiers, typed references) and
  the state-word check. `identifier_columns` exempts identifier columns from the process-word and class-name checks;
  `allow_words` exempts exact quotations. Violations raise WordingError (strict) or send the table to draft.
- **Long tables** (A-104): above `LONG_ROWS` (60) rows the journal rendering is the XLSX (sheet per part, header
  frozen, numbers as numbers; an About sheet with the title, column dictionary and notes) plus the TSV; the DOCX and
  Markdown carry the title, the column dictionary (`column_notes`) and, with `printed=<n>` or a DataFrame subset,
  the first rows. `printed="all"` prints a long table in full.
- **Open-test**: after writing, `open_test()` re-opens the DOCX (zip and XML parse; Arial 8 pt defaults, 9 pt bold
  title style; per table top, header and bottom rules, no vertical rule, repeated header; no shading; no run with
  another font; no forbidden string; `pandoc -f docx` reads it) and `open_test_xlsx()` the XLSX; a failure fails
  the table (ERROR). LibreOffice on this machine has Calc only (no Writer): XLSX files are also checked by Calc in
  the tests; DOCX files cannot be rendered here.
- An unresolved `{num:…}` placeholder makes the table PENDING.

**A derived table:**
1. Write `derive/<name>.py`. It reads through `figio.load` and writes the registered path, under
   `figures/derived/` (`results/` is read-only for this module).
2. Register the output with `producer=derive/<name>.py` and `note=... from=<source names>`.

The build re-runs it when needed. A figure that loads it is STALE while the table is older than its sources or
script.

**An extra product** (outside Fig<n>/FigS<n>/Table<n>, e.g. the graphical abstract):
1. Row in `extras.tsv` (same columns as `figures.tsv`, so it doubles as the validator manifest); id in CamelCase letters
   (`GraphicalAbstract`).
2. The script writes into its own directory under `figures/` (not `final/` or `draft/`, whose names are journal file
   names), calls `fs.save(..., extra_product=True)` (linted as a main figure; no journal copy name) and
   `figio.report_extra(id, outdir)` instead of `figio.report` (FINAL and DRAFT renders share the directory; the status
   record says which).
3. `build.py` runs it with the figures (`--kind all|figures`, `--only <id>`), lists it with kind `extra` in the status
   files and runs `figstyle.validate` on its directory with `extras.tsv` as manifest; the `names` check (journal file
   names) does not apply and is not counted. `build_legends.py` takes its fragment `figures/legends/<key>.md` at its
   place in the map (after the main figures).

Fallbacks: `textlib.py` uses `figstyle.numbers` and `figstyle.wording` when they can be imported. Otherwise it
falls back to a built-in reader of the tables in `numbers_tables.tsv` (or `results/integrated/key_numbers.tsv`)
and to a minimal forbidden-word list. The fallback is stated in every table `.md` and `.lint.json`.
Test-only environment variables: `FIG_REPO` (another repository root), `FIGIO_NO_FIGSTYLE=1`, `FIG_BUILD_ID`,
`FIG_TIMEOUT` (seconds per script, default 1800).
