# Rules for everyone who writes code in `workflow/18_figures/`

Written by the figure production lead. Binding for every coding agent and every later contributor.
REPO = the repository root (two levels above this directory; `figio.REPO` in code). Use absolute paths in shell commands;
never write the machine path into a file (section 6.1).

## 0. Hard constraints
- A production search is running (PID in `data/search/driver.pid`). `data/search/` and `data/loci/` are READ-ONLY. No GPU.
- Never `git commit`, `git push`, `git stash`, switch branch, or touch the sibling repository `.../taenia-solium-adhesome` (without `-v2`).
- Shared machine: prefix every compute command with `nice -n 10`; use ONE CPU thread
  (`export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`).
- Writable: `workflow/18_figures/`, `figures/` (but NOT `figures/plan/` and NOT `figures/style/`: read-only inputs), `tables/`.
  Everything else in the repository is read-only. If a module's data look wrong, report it; do not fix science here.
- Environment: `source REPO/workflow/lib/paths.sh && adhesome_activate adhesome` (conda prefix from `config/paths.yml`)
  (matplotlib 3.11, pandas 3.1, numpy 2.4, Pillow, biopython; poppler tools `pdffonts`, `pdfimages`, `pdfinfo`; pandoc). Do not
  install system packages or fonts. Trees: Bio.Phylo + matplotlib primitives.
- Do not start further agents. Do not write report `.md` files other than those named in your brief.
- If the Write tool refuses a path, use a Bash heredoc.
- Scientific robustness is never traded for speed: never drop or simplify a panel's content to finish sooner; if something cannot
  be drawn honestly, say so in your report.

## 1. Binding inputs (read the parts that concern your task)
- WHAT: `figures/plan/FIGURE_PLAN.md`, `figures/plan/figure_plan.tsv` (one row per panel), `figures/plan/tables_plan.tsv`,
  `figures/plan/existing_figures_verdict.tsv`, `figures/plan/consistency_rules.md`.
- HOW: `figures/style/STYLE_GUIDE.md`, `figures/style/palette.tsv`, `figures/style/module_spec.md`,
  `figures/style/existing_figures_critique.tsv`, `figures/style/samples/*.png` (LOOK at them with the Read tool: they define the
  target look) and `figures/style/samples/make_samples.py`.
- Wording: `reviews/round2/triage/triage_value.md`, `reviews/round2/triage/orchestrator_rulings.md`.
- Existing figure scripts live with each module (`workflow/<module>/`, plotted-data TSVs in `results/<module>/`): reuse their DATA
  logic, never their styling.

## 2. Layout
```
workflow/18_figures/
  figstyle/            shared style module (module_spec.md). Figure scripts never set fonts, sizes, colours, line weights.
  figio.py             the ONE inputs registry loader (section 3)
  inputs.tsv           the registry: logical name -> path, required columns, freshness rule
  figures.tsv          manifest: one row per figure (figure_id, script, width_class, height_mm, colour_scale, allow_raster, inputs, status)
  fig1_design.py ... figS20_*.py      one script per figure
  derive/              derived tables computed from module outputs (each registered in inputs.tsv with its producing script)
  tables/              one script per table (table1.py, tableS4.py ...)
  build_all.sh, Makefile, tests/
figures/
  final/   FigN.pdf .svg .tif .png  FigN_data.tsv  FigN.lint.json      (all inputs present and fresh)
  draft/   same files, rendered with FIG_DRAFT=1 from inputs that are flagged stale (never silently)
  data/    hand-written specification tables (fig1_concept_spec.tsv ...)
  BUILD_STATUS.tsv  QA_LOG.md  DEVIATIONS.md  legends.md  README.md
tables/    Table1.tsv .md .docx ... TableS26.*
```

## 3. Contract between figure scripts, `figio` and `figstyle`
```python
import sys; from pathlib import Path
HERE = Path(__file__).resolve().parent          # .parents[1] inside tables/ and derive/
sys.path.insert(0, str(HERE))                   # never a machine path (section 6.1)
import figstyle as fs, figio
fs.use()
df = figio.load("logical_name")        # DataFrame; checks path, required columns, freshness.
                                       # raises figio.PendingInput (missing) or figio.StaleInput (older than its rule allows);
                                       # with env FIG_DRAFT=1 a stale input loads, is recorded, and the figure goes to figures/draft/
p  = figio.path("logical_name")        # same checks, for non-tabular inputs (Newick, FASTA)
fig, axes = fs.figure(fs.W2, 150, rows=..., cols=...)
... drawing with fs.* helpers and plain matplotlib calls WITHOUT style arguments ...
fs.save(fig, "Fig2", data=plotted_df, outdir=figio.outdir(), colour_scale="FAMILY")   # lint, PDF/SVG/PNG/TIFF, data TSV, lint.json
figio.report("Fig2")                   # writes the status row (FINAL / DRAFT + the stale inputs) used by build_all.sh
```
- A script exits with status 3 and one line `PENDING <figure_id>: <input name>: <reason>` when an input is missing
  (`figio.main_guard(main, "Fig2")` does this). It never renders from an outdated file silently and never hard-codes a path or a number.
- Every number printed inside a figure comes from the plotted data frame or from `fs.numbers.num("key")` (key-number tables).
  A number typed into a script is refused by the lint.
- Every script is deterministic (seed `fs.RNG_SEED`) and runs in seconds to a few minutes on one thread.

## 4. Lead's rulings where the style guide and the plan disagree (also logged in `figures/DEVIATIONS.md`)
1. **Display names and orders come from `consistency_rules.md`**, looks from `STYLE_GUIDE.md`.
   - Species: only *Taenia* and *Echinococcus* are abbreviated ("*T. solium*", "*E. granulosus*"); every other genus is written in
     full (*Hydatigera taeniaeformis*, *Hymenolepis microstoma*, *Mesocestoides corti* ...). The style guide's "Hyd.", "Hym.", "Mes."
     forms are NOT used. The registry holds all 28 species of consistency_rules section 1 in that order, with the seven group names.
   - Genotypes: "Mexican reference genotype", "Mexican genotype A", "Mexican pool", "Peruvian genotype 1", "Peruvian genotype 2",
     "Zambian material" (not "Mexico …" / "Peru …"). Colours and markers as in STYLE_GUIDE 4.4 (the pool keeps ink, open ▽).
   - Family types: the 12 levels and names of consistency_rules section 3 (Tso31 type = teal with direct label; oncB type = plum
     with direct label; "divergent, nearest type X" = `tint` of the type colour; mixed, unassigned, undecided as defined by figstyle).
2. **Height**: hard limit 215 mm (lint). Main figures aim at ≤ 180 mm; where the planned content does not fit honestly at 8 pt,
   up to 210 mm (the plan's envelope) is allowed and is reported to the lead.
3. Text is 8 pt (12 pt bold panel letters) everywhere. If labels do not fit: fewer labels, turned matrix, or a table — never smaller text.
4. One categorical scale per figure (FAMILY or GENOTYPE). Zero / not detected / not assessed are three different marks.
5. Forbidden in any figure text: absent/absence, adhesome, p/q/z values, "significant", "tandem array", "fixed difference",
   "isolate", "population", "restricted", "specific to", "TSO45-4B" (except the 152-aa transcript), integer copy numbers for TSOL18,
   internal IDs in main figures (L050, SG001, OG…, snake_case). "not detected", "not seen in", "genotype", "joined head to tail".
6. No reference to the 2024 draft in any figure or legend.

## 5. What "done" means for a figure
- The script runs from a clean shell with one command and writes all export files; `python -m figstyle.validate` passes on them.
- You opened the PNG yourself (Read tool) at least twice and fixed: overlaps, clipped labels, legends on data, misaligned panels,
  cramped or empty areas, text other than 8/12 pt, wrong order of species/types/libraries, any wording of section 4.5.
- A draft legend for the figure is written to `figures/legends/<FigID>.md` (what each panel shows, encodings, n, data source,
  definitions of ranges/intervals, abbreviations; numbers referenced by key, e.g. `{num:oaf_members__tsol_wbps}`, or by the column of
  the plotted-data TSV; no interpretation beyond the panel's message).
- Your final report lists: files written, inputs used (logical names), anything you could not do, anything that deviates from the
  plan or style guide and why, and every doubt about the data.

## 6. Amendments (lead, 2026-12-12 18:00) — these override anything above that conflicts
1. **No machine path in any file of this directory.** The absolute repository path must not appear in scripts, tests, the Makefile or
   shell files (guard test `tests/v2/test_repo_paths.py::test_no_new_machine_paths`). A figure or table script starts with
   `HERE = Path(__file__).resolve().parent` (or `.parents[1]` inside `tables/` and `derive/`), `sys.path.insert(0, str(HERE))`, and takes
   the repository root from `figio.REPO`. The skeleton in section 3 is to be read that way.
2. **Family membership** is read only through `workflow/lib/family_membership.py` (or the registry rows `family_membership` /
   `family_loci_membership`, which point at `config/frozen/`); never from a module-10 member table.
3. **Library markers** (registry change, DEVIATIONS.md): a library is identified by SHAPE + COLOUR (454 Titanium ▲ ink; GA IIx ◆ olive;
   454 GS20 pool ▼ ink; HiSeq paired-end ● plum; HiSeq mate-pair ■ plum; Peruvian genotype 2 ▲ n500; Zambian genomic run ● n500; Zambian
   egg libraries ■ n500). Fill is NOT identity: it is free for method (read depth filled, k-mers open) and for zero reads; default is
   filled for the five interpretable libraries and open for the others. Take markers from `fs.library_style(...)`, never from a local table.
4. **GA IIx**: its values appear only as that library; a range bar across libraries never includes it (name the set in the key).
5. **Genus rule for type colours**: EG95 type applies to *Echinococcus* only, oncB type to *Hydatigera* only; a *Taenia* gene model
   without a rule-based named type is "OAF, unnamed" (blue); "divergent, nearest type" tints only where the type applies to the genus.
6. **Read/locus results are provisional until the team report exists.** Every figure or table that reads a read-based input
   (`results/read_based/`, incl. all `r2_*` tables of that directory) calls `figio.require_report("reads_locus")` (strict mode: PENDING
   until `reviews/round2/implementation/team_reads_locus.md` exists; `FIG_DRAFT=1`: renders to draft with that reason recorded).
7. After the host restart at 17:53 partial outputs are not trusted: a file written between 17:45 and 17:54 is re-generated before use.

## 7. REVISION PHASE (lead, 2026-12-13) — binding; overrides anything above that conflicts
Two independent reviews judged the build of 2026-12-12 22:22: `figures/review/art_editor/` (REVIEW.md, issues.tsv A-001…A-107,
`crops/`) and `figures/review/science/` (REVIEW.md, issues.tsv S-001…S-053). 0 of 27 figures passed. Goal now: every figure and
table can be sent to the journal as it is. Read the review rows of your products yourself (pandas; all columns) and the crops.

### 7.1 Ownership and data
- `workflow/18_figures/`, `figures/` (not `figures/plan/`, `figures/style/`, `figures/review/art_editor/`, `figures/review/science/`:
  read-only) and `tables/` belong to the figure team alone. Nobody else runs this build.
- The final-integration lead is cutting membership freeze 2, regenerating module tables and key numbers and will write
  `results/integrated/FIGURE_INPUTS_HANDOVER.md` (changed inputs, superseded files, canonical keys). Until it exists we design on
  current data. Data questions raised by the science review (ruled joint estimate keys, genome-size keys, splice counts on the
  selected gene models, canonical Y69 counts, the T. multiceps ratio 0.95 vs 0.79, the TSA18 negative result, identifier renames,
  model-evidence composition) are resolved THERE: read such values through the registry / key-number tables under a named key,
  never recompute or type them; where the canonical key does not exist yet, use the table on disk that the review names, mark the
  spot `# HANDOVER: <what>` in the script and report it (RESPONSE status "deferred to data handover").
- The report gate stays; `reviews/round2/implementation/team_reads_locus.md` now exists.

### 7.2 Rulings 10–14 (reviews/round2/triage/orchestrator_rulings.md) — wording on figures, legends, tables
- R10: "4–5 complete units per haploid genome by the joint estimate across five libraries (4.3, 3.6–5.2)" is ALWAYS stated together
  with "the three Illumina libraries taken alone give 5–7 (4–7 without the GC-biased GA IIx library)". No single integer anywhere.
  Arrangement: units joined head to tail, not one array with one flank; the model compatible with the junction counts is two
  inverted arms of head-to-tail units with a flank at each outer end; arm sizes and order unresolved.
- R11: cross-species copy number IS shown (main copy-number figure, last panel; supplementary figure): the T. multiceps positive
  control is accepted — with the caveat on the figure/legend that the assembly's ten units in two arms are not supported by reads
  and that each species rests on few libraries (state the true number per species).
- R12: H69Y and the TSOL16 A/B pair are paralogous variants "in the three T. solium genotypes where they are seen"; never without
  that limit; the T. saginata TSA18 forms are NOT copies within the sample examined (negative result must be shown in an evidential
  table and named in the legend of the variant panels).
- R13: genome size: 21-mer spectrum of the complete Peruvian run (245–253 Mb) beside the depth-implied range (190–236 Mb) and the
  122.4 Mb assembled; no single "true" size.

### 7.3 The new figure set (orchestrator decision; details in `figures/FIGURE_SET_FINAL.md` / `.tsv`, which is the binding map)
Main (≤ 8; each ≤ 180 mm high at 170 mm; no panel below the guide's minimum sizes): 1 design and material; 2 the TSOL18 locus in
T. solium (opened by a strip: the single collapsed locus in each of the four assemblies; depth per library; junction census;
compatible arrangement); 3 the 18K unit across species (T. solium unit vs the T. multiceps array incl. the long-read test); 4 copy
number and differences between copies (ruled joint estimate with its companion statement; depth and k-mer per library; variant
fractions with EVERY material incl. where not seen, and the control "heterozygous-looking sites vs depth" beside them; last panel
cross-species copy number with the caveat); 5 the family: where it is found (species matrix; positional evidence in the bracketed
Hymenolepis intervals; compact detection-limit statement); 6 gene models (inset making the 5-bp TSOL18 acceptor correction visible;
one-line evidence score per model; one scale and one grid in the L084/L060 panel; same fill meaning as the supplement); 7 stage in
T. solium (counts on the SELECTED models; per-library normalisation; TSOL16A labelled correctly); 8 stage in other taeniids
(per-type summaries; n = 1 per stage on the figure). Supplementary ≤ 215 mm, renumbered in order of first mention. Nothing
scientific disappears: content moves between main and supplement or changes form.
Cross-references are symbolic: legends, tables and scripts never type "Fig 4A" or "Table S13"; they write `{ref:<key>}` /
`{ref:<key>.<panel>}` with keys from `figures/FIGURE_SET_FINAL.tsv` (resolved by textlib), so a renumbering is one edit.

### 7.4 Form changes accepted from the art editor (all ten priority fixes and every cross-figure consistency item)
Marker size by shape; minimum pitch 5.1 mm for 45° heads (else bracket heads or turned matrix); overfull figures split;
depth-row labels outside the rows (one depth-track form everywhere); junction panel redrawn with labelled stubs; one colour scale
per quantity per figure and readable cell numerals; the "n ≥ 20" rule visible in a key; stable-groups figure as a presence table;
all-loci copy number split with range + median per row; library-diagnostics panels untangled; the mixed-architecture table moved to
a supplementary table; adhesion expression as a family × stage matrix of medians. ONE spelling per class name everywhere, from one
registry used by figures, legends and tables; one gene glyph convention (supported model filled in FAMILY colour, rivals open with
0.75-pt ink); heads name the object and never state a result; no internal IDs (SG…, L…, HMN_…, N7…) and no process words
("round-2", "freeze", "frozen rule", "module", "registry", "read team", "plotted-data table", "test draft") in figures, legends or
tables; one capitalisation rule; the two fixed axis wordings for copy number; fractions as "k/n"; one tick convention; T. solium
bold italic short form; gene/locus italic, protein roman. The amended style rules are in `figures/STYLE_AMENDMENTS.md` and are
ENFORCED by `figstyle` (lint) — if a rule is not enforced yet, tell the lead instead of working around it.

### 7.5 Acceptance
- `figures/review/RESPONSE.tsv`: one row per review issue id; you fill the rows of your products: `status` (fixed | fixed differently
  | not applicable after redesign | deferred to data handover), `where` (new figure id, panel, script and function), `note` (why, if
  different). Edit only your rows (targeted edits; others edit concurrently).
- Before you report: open every re-rendered PNG at final size AND zoomed crops (2×) of each area a review issue names (make the
  crops with Pillow into `figures/review/recheck/<FigID>_<issue>.png`); compare with the reviewer's crop where one exists.
- Long compute (> ~20 min) is started detached: `systemd-run --user --unit=<name> --nice=10 …`; never in an agent's foreground.

## 8. DECLUTTER WITHDRAWN — LIGHT PASS (lead, 2026-12-13 10:55; owner's decision; overrides `redesign/DECLUTTER.md`)
The declutter rules (≤ 3 panels, ~40 words, content moved to the supplement) are withdrawn: they cut far too much. The set is the
8 main + 25 supplementary figures as they stood before that round (restored from backups; the declutter-only scripts are in
`retired/declutter_withdrawn/`). Wanted now, and nothing else:
(a) SEPARATION — gutters between panels 8–10 mm and uniform (lint `15 budget-gutter`: ERROR below 8 mm in main figures, warning in
    supplementary ones); panels on a clear grid; each panel self-contained (its key and labels do not bleed into a neighbour). A main
    figure may grow to 215 mm for this; splitting is a last resort and keeps every panel.
(b) LESS TEXT where it was excessive — sentence-like annotation blocks and result paragraphs leave the artwork (they go to the
    legend); key entries and row labels are shortened; duplicate keys merged; redundant qualifiers dropped. Informative numbers
    (junction counts, read fractions, copy numbers) STAY unless they physically crowd a panel — then thin them.
No panel, track, library or data series is removed or moved. Budget lint findings other than the gutter are warnings (panels ≤ 6,
annotations ≤ 8 words, words reported). Legends: the pre-declutter legends, ≤ 300 words; lengthen only by what left the artwork.
