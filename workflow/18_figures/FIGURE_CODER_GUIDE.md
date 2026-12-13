# Guide for the coder of one figure (read after CONTRIBUTING.md)

REPO = the repository root (`figio.REPO`); never write its machine path into a file (CONTRIBUTING 6.1)

## Read first (in this order)
1. `workflow/18_figures/CONTRIBUTING.md` — hard constraints, layout, contract, the lead's rulings (binding).
2. `workflow/18_figures/figstyle/API.md` — the style module you MUST use (registries, primitives, lint rules, skeleton script).
   Read the source of the primitives you use (`figstyle/*.py`) before using them; look at `tests/demo_*.py` for working examples and
   at the rendered demos `tests/out/FigS901…FigS910.png` (Read tool) to see what each primitive produces.
3. `workflow/18_figures/README_build.md` — registry (`inputs.tsv`), `figio` loader, draft vs final, exit codes, derived tables.
4. Your figure's rows in `figures/plan/figure_plan.tsv` (ALL columns; print them with pandas) and its section in
   `figures/plan/FIGURE_PLAN.md`; `figures/plan/consistency_rules.md` (orders, names, wording: binding).
5. `workflow/18_figures/inventory/retired_old_ids/<old FigID>.md` — data notes of the old figure set (old ids; mapping in `figures/FIGURE_SET_FINAL.md` section 0): registry names, columns, filters, pitfalls, pending inputs.
   Verify what it says against the files (results keep landing; column names may have changed — `python figio.py --row NAME`).
6. `figures/style/STYLE_GUIDE.md` sections 2–8 and 10 and the section 7.x for your plot types; the style samples in
   `figures/style/samples/*.png`; your figure's rows in `figures/style/existing_figures_critique.tsv` and
   `figures/plan/existing_figures_verdict.tsv` (what was wrong with the old figure and what must change).
7. The old figure script named in the inventory note: reuse its DATA logic only.

## What you write
- `workflow/18_figures/<script>.py` (name given in your brief), following the skeleton in API.md:
  `figio.main_guard(main, "<FigID>")`, data only through `figio.load/path`, `fs.figure(...)` at a legal size, drawing through `fs.*`
  primitives and plain matplotlib calls without style arguments, `fs.save(fig, "<FigID>", data=plotted, outdir=figio.outdir(),
  colour_scale=..., inputs=[...])`, `figio.report("<FigID>")`.
- The plotted-data frame passed to `save` holds EVERY plotted value in tidy form (one row per mark; columns `panel`, the plotted
  quantities, labels) — it is the table readers get and the source of every number printed in the figure.
- One row appended to `workflow/18_figures/figures.tsv` (tab-separated, columns: figure_id, script, width_class, height_mm,
  colour_scale, allow_raster, inputs, plan_status, note) with `printf '…\n' >> figures.tsv` (other coders append concurrently: never
  rewrite the file; if you must correct your own row use one targeted `sed -i` on that line).
- Derived tables: script in `workflow/18_figures/derive/<name>.py`, output under `figures/derived/`, one registry row appended to
  `inputs.tsv` (10 columns: name, path, kind, required_columns, depends_on_freeze, not_before, producer=`derive/<name>.py`, status,
  used_by, note with `from=<input1>,<input2>`) with `printf … >>`. Never rewrite inputs.tsv. If a registry row you need is wrong
  (renamed column, new file), append a corrected row under a new name and report it.
- Hand-written specification tables (schematics only) go to `figures/data/` and are registered like any input.
- `figures/legends/<FigID>.md`: the draft legend. First line `**<Fig N>. <caption title of ≤ 15 words, no result verb overstated>**`,
  then one paragraph per panel `(A) …`: what is shown, axes and units, encodings (colour, marker, fill, hatch, line style), n of every
  group, the library set named for every range ("five interpretable libraries": …), definition of every interval/range by kind,
  window sizes, thresholds with their values, what was left out and why (libraries not usable for depth, excluded runs),
  abbreviations, data source (module + supplementary table). Numbers that live in the key-number tables are written as placeholders
  `{num:key}` / `{num:key:decimals}` (check the key exists: `python -c "import figstyle as fs; fs.use(); print(fs.numbers.value('key'))"`);
  other numbers must be present in the plotted-data TSV — name the column. No interpretation beyond the panel's message, no p-values,
  no reference to the 2024 draft, wording of consistency_rules section 6.
- Append to `figures/QA_LOG.md` (Bash `cat >> … <<'EOF'`) one entry per render iteration you looked at:
  `## <FigID> — coder iteration <n> — <time>` + bullets: what was wrong, what changed.
- Deviations from plan or style guide that you had to make: append to `figures/DEVIATIONS.md` (source, problem, resolution).

## Draft, final, pending
- Develop with `FIG_DRAFT=1` (stale inputs load; output goes to `figures/draft/`). Then run once WITHOUT it and report the honest
  status (FINAL / STALE with the inputs named / PENDING with the input named). Run from `workflow/18_figures`:
  `cd REPO/workflow/18_figures && FIG_DRAFT=1 PYTHONDONTWRITEBYTECODE=1 nice -n 10 python -B <script>.py`
- A panel whose input is pending: write the complete drawing code against the expected schema and test it on the partial / round-1
  file where one exists (`FIG_DRAFT=1`); in strict mode the figure must stay PENDING until the input exists. If the plan says the
  panel is conditional or has a fallback (FIGURE_PLAN section 8.1), implement the fallback as an explicit, logged branch — never
  silently.
- Validate: `PYTHONPATH=REPO/workflow/18_figures python -m figstyle.validate REPO/figures/draft --manifest REPO/workflow/18_figures/figures.tsv`
  (or `figures/final`). Your figure's lines must all be PASS. Lint must pass in strict mode — do not ship with `strict=False`.
  If a lint rule gives a false positive, do not weaken the module: restructure, or report it. You may ADD a missing primitive or
  registry label to `figstyle` only if nothing else works: minimal additive edit, re-read the file immediately before editing
  (others edit concurrently), run `python -B -m pytest -q -p no:cacheprovider tests/test_figstyle.py` afterwards, and report it.

## The quality bar (the lead will open your PNG and judge it as a critical art editor)
Open the PNG with the Read tool after EVERY render and iterate (expect 4–8 iterations) until all of this holds:
1. The panel's one-sentence message is visible within five seconds; the eye lands on the data, not on furniture.
2. Text exactly 8 pt (panel letters 12 pt bold), Liberation Sans; nothing overlaps; nothing is clipped at the canvas edge; no label
   sits on a line, marker, arc or cell edge; no orphan or duplicated legend; keys outside the data.
3. Panels sit on a grid: left edges and top edges aligned, equal gutters, no large empty areas, no squeezed panel. Use sub-figures
   (`fs.subfigures`) when tick-label widths differ between rows. Choose the smallest legal height that is not cramped.
4. Orders, display names and colours are those of the registries (species, types, libraries, stages); species italic, focal species
   bold; gene names italic, proteins roman; sentence case; units in axis titles; en dash for ranges; thousands separators.
5. Honesty: every library/observation is a mark; ranges across libraries are `range_bar`s named with their library set, computed
   intervals are `interval`s named by kind in the legend; "n = 1" is printed where a column is one library; zero / not detected /
   not assessed are three different marks; simulated values are labelled; nothing excluded silently; no p/q/z, no stars; no integer
   copy number for TSOL18; "not detected", never "absent".
6. Nothing decorative; no title; no sentence stating a result; ≤ 12 words per text element; ≤ 6 annotations per panel.
7. Colour is never the only encoding (check `previews/<FigID>.grey.png`).
When the content does not fit at 8 pt, change the design (fewer direct labels, turned matrix, split rows) — and say so in the report.

## Final report (concise, ≤ 60 lines)
Honest status per figure (FINAL / DRAFT + stale inputs / PENDING + missing input); files written; registry rows and figstyle edits
you added; number of render iterations and what the last look showed; every deviation from the plan/style and why; data issues
(disagreements between sources, retired labels translated, missing species/libraries); what you are NOT satisfied with yet.
