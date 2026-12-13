# Rules for every figure work package of the revision (read after CONTRIBUTING.md sections 6–7 and LEAD_RULINGS.md)

## Read first, completely, in this order
1. `workflow/18_figures/CONTRIBUTING.md` (sections 6 and 7 are binding) and `redesign/LEAD_RULINGS.md`.
2. Your brief `redesign/<WP>.md` and `figures/FIGURE_SET_FINAL.md` (+ your rows of `FIGURE_SET_FINAL.tsv`): the binding map.
3. `figures/STYLE_AMENDMENTS.md`, `figstyle/API.md` (section "Amended rules"), `redesign/WP-STYLE_REPORT.md` (API changes; what the new
   lint found in the old versions of your figures). The amended rules are enforced by the lint: use the module's primitives
   (`fs.dots` / `fs.library_style` for markers; `fs.column_heads` / `fs.bracket_heads`; `fs.scale(fig, quantity, …)` with ONE colour
   bar per quantity; `fs.legend(panel, …)`; `fs.direct_line_labels`; `fs.subpanel` so that every plot with its own axes has a letter;
   depth rows with labels outside; `loc.junctions(pairs, heading=)`; exon–intron gene glyphs; `gs.model(style="supported"/"rival",
   evidence=)`; `fs.names.*`; `fs.ref_label`; `fs.frac(k, n)`; `fs.compact(ax, reason)`).
4. `FIGURE_CODER_GUIDE.md` (script contract, registry, draft/final, quality bar) and `README_build.md`.
5. The review rows of your products (pandas, all columns) in `figures/review/art_editor/issues.tsv` and
   `figures/review/science/issues.tsv`; the reviewers' crops named in your brief; the REVIEW.md sections on your figures.
6. The old scripts your brief names (some are already in `workflow/18_figures/retired/`), the PNGs of the old figures
   (`figures/superseded/<latest>/`, `figures/draft/`, `figures/final/`), and the finished figures of this revision for the common
   look: `figures/final/Fig2.png`, `Fig3.png`, `Fig4.png` with their scripts `fig2_tsol18_locus.py`, `fig3_18k_unit_species.py`,
   `fig4_copy_number.py`. `reviews/round2/implementation/team_reads_locus.md` is the read team's final report.

## Rules
- New scripts carry the NEW names of `FIGURE_SET_FINAL.tsv`. Old scripts you replace are moved to `retired/` (plain `mv`; never git),
  their rows removed from `figures.tsv` with one targeted `sed -i '/^<OldId>\t/d'` each — ONLY if that row still points at YOUR old
  script (ids are being re-used: check the script column before deleting) — and new rows appended with `printf … >>`. Old exports of
  ids you retire are moved to `figures/superseded/<timestamp>/` ONLY if they were written by your old script (check the lint json's
  script name or the file time); never touch files or manifest rows of ids that another work package has already re-used. Re-read
  `figures.tsv` and `inputs.tsv` immediately before each edit; never rewrite them wholesale. Old legend fragments go to
  `figures/legends/retired/`.
- Data only through the registry (`figio`); new inputs are appended to `inputs.tsv` (10 columns) after checking them on disk and
  against the read team's superseded-files list. Values the science review questions are read under a named key or from the table
  the brief names and marked `# HANDOVER: …` (CONTRIBUTING 7.1). Never type a number; never recompute a result of an analysis team.
  Where a table script (`tables/<key>.py`, see `tables.tsv`) carries the same values, the figure shows the SAME values: assert
  equality where both exist and REPORT disagreements (do not edit table scripts).
- Legends: `figures/legends/<key>.md` per product: SHORT (main about 120–250 words; supplementary less), self-contained, every
  encoding defined, wording per the rulings, numbers as `{num:key}` or from the plotted-data table, cross-references only as
  `{ref:key}` / `{ref:key.panel}`; no methods narrative, no file names, no process words.
- Fill YOUR rows of `figures/review/RESPONSE.tsv` (your work package): `status` (fixed | fixed differently | not applicable after
  redesign | deferred to data handover), `where` (new id, panel, script:function), `note`. Targeted edits of your rows only: load,
  change your rows, write back immediately (re-read right before writing; others edit concurrently).
- Develop with `FIG_DRAFT=1`; the lint must pass in strict mode (never `strict=False`, never `FIG_LINT_REPORT_ONLY` in a delivered
  script); `python -m figstyle.validate` must pass on your outputs. Main figures ≤ 180 mm, supplementary ≤ 215 mm, heights multiples
  of 5 mm; no panel below the minimum sizes. If the content cannot be held, LEAD_RULINGS 9 applies (move a panel to the supplement
  and report) — try hard first.
- LOOK: open every render at final size with the Read tool and iterate (expect 5–8 rounds per figure). Then make 2× crops with Pillow
  of every area a review issue names into `figures/review/recheck/<NewId>_<issue>.png`, open them, compare with the reviewer's crop.
  An art editor and a scientist will review again: no text on lines or fills, no collisions, no marker pile-ups, heads that name and
  do not state, keys that explain every mark, nothing a reader needs left to the legend, one gene glyph convention (exon–intron
  glyph wherever exons are known and the gene is ≥ 3 mm long at the drawn scale; otherwise a span box — say which in the legend).
- Log each render round in `figures/QA_LOG.md` (append), deviations in `figures/DEVIATIONS.md` (append), details in
  `redesign/<WP>_REPORT.md`.
- One CPU thread, `nice -n 10`; no machine paths; no `__pycache__` left; nothing outside `workflow/18_figures/`, `figures/` (not
  `plan/`, `style/`, `review/art_editor/`, `review/science/`) and `tables/` is written. A lint false positive is reported with the
  triggering text (LEAD_RULINGS 11); do not weaken the module (a minimal additive `figstyle` edit only if nothing else works:
  re-read the file right before editing, run `python -B -m pytest -q -p no:cacheprovider tests/test_figstyle.py`, report it).
- Known module points (do not re-report): the label of `LocusFigure.bracket` sits 1 pt above its line (lift it 1 pt); the capitals
  lint misreads "*Tso31*-like" (wrap inside the mathtext); a key number whose table value has a thousands comma trips the
  stale-number check (read such a value from the plotted data); the required triage sentence "may be absent from, or not represented
  in, some isolates" is refused by the wording check — write "not seen in" / "may be missing from, or not represented in, that
  material".

## Final message (≤ 30 lines)
Status per product (strict status and reason; draft rendered), sizes in mm, RESPONSE rows by status, `# HANDOVER` spots,
disagreements with tables, corrected one-sentence messages where the drawn data differ from the map, what you are not satisfied with.
