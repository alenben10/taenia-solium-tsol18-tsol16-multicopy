# figstyle API reference (for figure authors)

> **Amended 2026-12-13 (WP-STYLE).** The rules of `figures/STYLE_AMENDMENTS.md` are implemented and linted; read the
> section "Amended rules" at the end first. Old calls keep working unless the table there says the call is refused.

Generated from the code of `workflow/18_figures/figstyle/` (2026-12-12). Rules: `figures/style/STYLE_GUIDE.md`;
names and orders: `figures/plan/consistency_rules.md`; lead's rulings: `CONTRIBUTING.md` section 4.
Demonstrations of every primitive: `tests/demo_sample2.py`, `tests/demo_sample3.py`, `tests/demo_misc.py`
(outputs in `tests/out/FigS901-FigS910.png`).

**Golden rule.** `fs.use()` first. Then only `fs.*` helpers and plain matplotlib calls *without* style arguments
(no `fontsize=`, `color="#..."`, `lw=<number>`, `alpha=`). Colours come from the registries; numbers printed in the
figure come from the plotted data, `fs.numbers`, or `fs.declare_number`. `fs.save` lints the finished figure and
refuses it (strict) on any error.

## Skeleton (CONTRIBUTING section 3)

```python
#!/usr/bin/env python3
"""Fig2: TSOL18 locus. Reads the depth windows and gene models; writes Fig2.* via figstyle."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent              # .parents[1] in tables/ and derive/; no machine path
sys.path.insert(0, str(HERE))
import pandas as pd
import figio
import figstyle as fs

FIG = "Fig2"


def main():
    fs.use()
    depth = figio.load("tsol18_depth_windows")          # PENDING / STALE handled by main_guard
    models = figio.load("tsol18_gene_models")
    out = figio.outdir()                                  # after every load: final/ or draft/
    fig, _ = fs.figure(fs.W2, 150, rows=0)
    top, bottom = fs.subfigures(fig, 2, 1, height_ratios=[1.6, 1])
    loc = fs.LocusFigure(top, int(depth.start_bp.min()), int(depth.end_bp.max()))
    for acc in fs.semantics.DEPTH_LIBRARIES:              # registry order; only libraries usable for depth
        d = depth[depth.library == acc]
        loc.depth(acc, d.mid_bp, d.depth_ratio, window_bp=int(d.window_bp.iloc[0]))
    loc.band(int(models.unit_start.iloc[0]), int(models.unit_end.iloc[0]),
             fs.text.kb(int(models.unit_len.iloc[0]), 2).replace(" kb", "-kb") + " unit", colour=fs.tint(fs.ORANGE))
    loc.genes([fs.GeneModel(r.name, r.named_type_call, r.strand, ((r.start, r.end),)) for r in models.itertuples()])
    a = loc.finish()[0]
    ax_b = bottom.subplots()
    n = fs.numbers.num("oaf_members__tsol_wbps")          # key numbers: logged into Fig2.lint.json
    ax_b.text(0.02, 0.9, f"{n} annotated gene models", transform=ax_b.transAxes)
    fs.panel_letters([a, ax_b])                           # last drawing call: freezes the layout
    plotted = pd.concat([depth.assign(panel="A"), models.assign(panel="A")], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)                           # exit 3 PENDING, 4 STALE, 1 ERROR
```

## Constants and set-up

`MM=1/25.4`, `W1/W15/W2` (85/132/170 mm, in inches), `HMAX_MM=215`, `HMAIN_MM=180`, `FS=8`, `FS_PANEL=12`,
`LW_HAIR/AXIS/CTX/DATA/EMPH = 0.35/0.5/0.75/1.0/1.5`, `MS=4`, `MS_DENSE=3`, `MS_OPEN=4.5`, `RNG_SEED=7`.
Colours: `INK N700 N500 N300 N200 N100 WHITE`, `BLUE ORANGE PLUM TEAL OLIVE LAVENDER BRICK`, `MASTER`.

| call | the one thing to know |
|---|---|
| `use(profile=None)` | Agg, rcParams, maps, font check (Arial/Liberation Sans else RuntimeError), reseeds RNG, forgets declared/used numbers; profile = argument, else env `FIG_PROFILE`, else `profile` of `build_config.tsv`, else `"plos"` (`resolve_profile()`); `"bmc"` = lower-case letters. Scripts call `fs.use()` without argument |
| `RNG()` / `rng()` | the seeded generator (seed 7); use it for jitter and synthetic data |
| `figure(width, height_mm, *, rows=1, cols=1, width_ratios, height_ratios, independent_rows=False, sharex, sharey)` | width W1/W15/W2 only, height multiple of 5 in 40-215 else ValueError; `rows=0` = empty figure for sub-figures; returns (fig, 1-D/2-D axes array) |
| `subfigures(fig, rows, cols, *, width_ratios, height_ratios)` | use one sub-figure per row when tick-label lengths differ |
| `panel_letters(targets, start="A", *, letters=None)` | call ONCE, LAST, with every panel (Axes or SubFigure); 12-pt bold at the left of the tight box, 4 pt above the axes (raised to clear a top tick label); freezes the layout |
| `panel_letter(ax, letter)` | single-panel figure only |
| `row_heading(ax, text, *, italic=False)` | bold 8-pt heading above an axes (contig, species block) |
| `legend_outside(parent, handles, *, where="lower center", ncol)` / `legend(...)` | `loc="outside …"`; one key per location per (sub-)figure (a second one raises: merge with `key(..., extra=...)`) |
| `key(parent, scale, *, present=None, where, ncol, title, extra=(), range_label)` | registry order; scales FAMILY, FAMILY_POINTS, GENOTYPE (=LIBRARY), GROUP, STAGE, EVIDENCE, EGG_EVIDENCE, MODEL_EVIDENCE, JUNCTION, READ_TYPE, METHOD, STAGE_CALL, CELL; `present` filters keys (`"divergent_18k"` adds a divergent entry) |
| `key_handles(scale, *, present, range_label)` | the handles of a scale (to merge keys) |
| `synthetic_note(fig)` | "Style sample. All values are synthetic." (demos only) |
| `axes_size_mm(ax)` | after a layout pass |

## Colours (`fs.palette`, re-exported)

| call | note |
|---|---|
| `colour(key)` | any id of palette.tsv (`"fam.18k"`, `"evidence.ev3"`, `"seq_blue.4"`) or short name (`"n300"`, `"blue"`); KeyError otherwise |
| `tint(c, f=0.25)` | opaque mix with white, registered as allowed; the only way to a lighter hue |
| `text_on(fill)` | WHITE or INK for text inside a fill |
| `seq_norm(vmin, vmax)`, `div_norm(limit, reference=0)` | the diverging norm is symmetric by construction |
| `map_colour(cmap, norm, value)` | hex of a value on `seq_blue`, `div_blue_orange` or `seq_grey` (the only maps) |

## Registries (`fs.semantics`; main names re-exported)

| registry | keys / order | what you use |
|---|---|---|
| `SPECIES`, `SPECIES_ORDER` | 28 keys in consistency_rules order: tsol tsag tasi tmul tovi thyd tpis tcra htae emul egra hmic hdim hnan dcan mexp mcor ssol sman fhep gsal smed mlig ctel lgig mgig hsap sscr | `species_entry(tag_or_name)` accepts pipeline tags (tsol_wbps, tsol_gb, hdim_wbps ...), full or short names; `.full`, `.short` (only *Taenia*/*Echinococcus* abbreviated), `.group`, `.focal`, `.heldout`; `OTHER_TWELVE`, `HELDOUT` |
| `GROUP` | taenia, taeniidae_other, cestode_other, trematode, freeliving, outgroup, host | `.label` (fixed wording), `.colour` (ink, ink, n700, n500, n300, n200, white), `.edge` n700 0.35 pt; `group_of(word_or_tag, tag=)` maps data-file words ("Taeniidae" needs `tag=`) |
| `ASSEMBLY` | tsol_wbps, tsol_mex, tsol_hua, tsol_pun | `.label` = "WBPS19 (PRJNA170813)", GCA accessions (never Huancayo/Puno) |
| `FAMILY`, `FAMILY_ORDER` | 18k 16k 45w tso31 eg95 oncb oaf mixed onca generic unassigned undecided | `.label` (display name), `.colour`, `.edge`, `.hatch`, `.marker`, `.needs_direct_label` (Tso31, oncB), `.patch_kw()`, `.marker_kw()`; `family_of(label)` resolves every label of the result tables (KeyError for unknown and null labels; `is_null_label()`); `divergent("18k")` = tint, "divergent, nearest type 18K" (also `family_of("divergent_18k")`) |
| `LIBRARY`, `LIBRARY_ORDER` | SRR522869 SRR524725 SRR522868 SRR646564 SRR650708 SRR644531 SRR14668031 SRR14668032 SRR14668033 | `.label`, `.genotype_label`, `.platform_label`, `.marker`, `.filled`, `.usable_for_depth`, `.in_three_illumina`, `.in_five_interpretable`; lists `DEPTH_LIBRARIES`, `THREE_ILLUMINA`, `FIVE_INTERPRETABLE`; `library_style(acc, filled=None)` (kwargs for `plot`), `library_label(acc, two_lines=)`. Identity = shape + colour (▲ ink 454 Titanium, ◆ olive GA IIx, ▼ ink 454 GS20 pool, ● plum HiSeq paired-end, ■ plum HiSeq mate-pair, ▲ n500 Peruvian genotype 2, ● n500 Zambian genomic run, ■ n500 Zambian egg libraries); fill is free: default filled for the five interpretable libraries, open for the other four; `filled=` overrides (read depth filled / k-mers open; 0 reads open) |
| `GENOTYPE` | mex_ref mex_a mex_pool peru_1 peru_2 zambia | colour per genotype (ink, olive, ink, plum, n500, n500) |
| `TSOL_STAGES`, `COMPARATOR_STAGES` | file values -> word-exact labels | `stages(species)`, `stage_label(value, species)`, `stage_of(value)` -> egg/oncosphere/metacestode/adult; `STAGE` ramp + markers |
| `EGG_EVIDENCE`, `MODEL_EVIDENCE` | file values of family_member_table.tsv / r2 tables | `level(scale, file_value)` -> `.label`, `.patch_kw()`; "contradicted by RNA" = white, ink edge, cross hatch |
| `JUNCTION`, `READ_TYPE`, `METHOD`, `STAGE_CALL`, `CELL_STATES` | head_to_tail unit_to_flank inverted other_contig; reference_type variant; depth kmer; ... ; zero not_detected not_assessed | ink/greys, line style, filled/open only - no hue |
| `EVIDENCE`, `evidence_style(rank)` | 4..1 ramp, 0 = no support (n200), None = not assessable (hatch) | |

## Text and numbers

| call | note |
|---|---|
| `species(tag, *, short=True, qualifier=None, bold=False)` | mathtext italic for mixed strings ("$\mathit{T.\,solium}$ unit (kb)"); the lint refuses roman species names |
| `set_species_labels(axis, tags)` / `set_tick_labels(axis, labels, kind="plain"/"gene"/"protein"/"species")` | italic (focal bold) on both tick sides; gene/protein names checked |
| `gene(name)` / `protein(name)` | checked against `results/integrated/gene_models/nomenclature_synonyms.tsv` when called; KeyError names the table; gene italic, protein roman |
| `num(x, decimals=0)`, `pct(f)`, `rng_text(lo, hi, unit)`, `n_label(n)`, `kb(bp, decimals=1)` | comma thousands, U+2212 minus, en-dash ranges, "n = 26", kb/Mb |
| `text.plain_log_axis(axis, ticks=)`, `text.position_axis(ax, start_bp, end_bp)` | plain numbers on log axes; kb/Mb position axis with the unit on the last tick |
| `numbers.value(key)` / `numbers.num(key, *, decimals=0)` | tables of `numbers_tables.tsv`; `NumberError` (a KeyError -> figio PENDING) if absent, status != ok, or two tables differ; every key used is written to `<id>.lint.json` "numbers" {key: value} |
| `numbers.used()` | {key: raw value} of this process |
| `declare_number(value, *, source="...")` | registers a number you print that is neither data nor key number (scale bar, axis-independent reference); source must be a non-empty sentence |
| `check_text(text, *, context="figure"/"table"/"legend", species=None, main_figure=True)` | forbidden wording (`data/forbidden_words.tsv`: regex, hint, scope); species-specific rules need `species=` |

## Plot primitives

| call | note |
|---|---|
| `dots(ax, x, y, *, colour, marker, filled=True, size)` / `class_dots(ax, x, y, cls)` | filled = white 0.5-pt edge; open = white face 0.75-pt edge; `class_dots` takes a family label (mixed = split marker, undecided = open diamond) |
| `range_bar(ax, pos, lo, hi, *, width, orient, colour=N300, median=None)` | range, never caps |
| `library_points(ax, pos, {acc: value}, *, dodge, depth=True, filled=None)` | registry order and markers + range bar; refuses libraries not usable for depth; `filled` overrides the default fill (k-mers: `filled=False`) |
| `interval(ax, x, y, lo, hi, *, orient)` / `binomial_row(ax, row, k, n, *, accession, scale=1, filled=None)` | computed intervals (2-pt caps); k/n printed right, 0/n open marker + "not seen" |
| `strip(ax, pos, values, *, colour=hex or family label, jitter=0.2, show_n=True, median=True)` | every point, 1.5-pt median, "n = k" above (declared automatically) |
| `nested_bars(ax, labels, outer, inner, *, orient="h")` | narrow ink inside wide n300, <= 4 mm thick, values at the ends (<= 8 bars) |
| `ranked_dots(ax, labels, values, *, open_mask, max_rows=15)` / `dumbbell(ax, pos, a, b, *, labels)` | dumbbell returns its two handles |
| `step_hist(ax, values, bins, *, overflow=None)` / `density(ax, x, y, *, gridsize)` | overflow bin after a marked break ("≥ 40"); density = vector hexbin on seq_grey (colour bar: `cmap=pc.get_cmap(), norm=pc.norm`) |
| `heatmap(ax, values, *, norm, cmap=seq_blue, annotate=None, fmt, missing, not_detected, row_labels, col_labels, row_kind, cell_mm=None)` | 0 / not detected (white, n300 edge, small open circle) / not assessed (hatch) are three marks; `cell_mm` fixes cell shape; `cell_handles()` for the key |
| `colourbar(parent, ax, *, cmap, norm, label, ticks, orient="v", length_mm<=30)` | 64 vector steps, 2.5 mm, <= 6 ticks; ticks outside the norm are dropped |
| `strip_cells(ax, positions, classes, *, orient, width_mm=2.5, heading)` / `family_cell`, `family_handle`, `family_marker_handle` | FAMILY strip beside rows/columns; mixed is a split cell/swatch/marker |
| `ref_line(ax, value, label, *, orient="h", second=False)` / `band(ax, lo, hi, label, *, colour=N100)` / `zero_line(ax)` | dashed / dotted n500, label in words at the end in n700 |
| `axis_break(ax, at, *, axis="y")` / `zero_position(ax, *, axis="x", ticks)` | break marks; separate "0" position on a log axis (returns its coordinate) |
| `direct_label(ax, x, y, text, *, dx_pt, dy_pt, leader=False, secondary=False, italic=False)` / `emphasis_lines(ax, x, series, *, focal, tier2)` | offsets in points; leader 0.35-pt n500 |
| `LocusFigure(parent, start_bp, end_bp)` -> `.depth(acc, pos, ratio, window_bp=)`, `.gc(...)`, `.band(a, b, label, colour=tint)`, `.genes(models, colour_by_family=)`, `.junctions([(from, to, reads, kind)])`, `.lollipops([VariantSite])`, `.enlarge(a, b, height_mm=) -> GeneStructure`, `.finish()` | rows in call order; junction arcs below the axis with counts; lollipop heads = library markers, 0/n open; `finish()` last, before `panel_letters` |
| `GeneStructure(ax, start_bp, end_bp)` -> `.model(GeneModel, row, style="filled"/"open", row_label=)`, `.splice_arcs([(donor, acceptor, n)], row, side="above"/"below", library_label=)`, `.coverage(...)`, `.scale_bar(bp)` | 0 reads = dashed arc with "0"; minus strand flipped "(− strand)" |
| `protein_row(ax, row, length_aa, domains, *, signal_peptide, tm, gpi)` | domains in FAMILY colours |
| `collapsed_tree(ax, tree, *, clades=[CladeSpec], stable_splits, tip_group, tip_species, scale=0.5)` | Bio.Phylo tree or Newick path, midpoint rooted; a clade not in `stable_splits` raises; wedges 2-7 mm, dots on stable splits, strips, scale bar; `tree_key_handles()`, `clades_from_table`, `stable_splits_from_table`, `tip_pages` |
| `species_matrix(parent, counts, *, species_as="columns"/"rows", denominators, labels, note, cell_mm, vmax, cb_ticks)` | registry order, "0" in n700 on white, NaN = not assessed, group strip + brackets (`group_brackets`), FAMILY blocks, colour bar; `tree=`/`completeness=` raise NotImplementedError |
| `expression_blocks(parent, {tag: df}, *, row_family, row_names, n_libraries, vmax, cell_mm=(7, 5))` | equal cells, stage heads at 45° with "n = k" beneath (n must be data), missing/excluded = hatch, one colour bar |
| `array_plot(ax, [ArrayRow], links, *, scale_bar_bp, interval=(row, a, b, label))` | <= 6 rows; reversed rows "←"; 'no candidate' band in tint(blue) |
| `dot_plot(ax, matches, *, x_label, y_label, x_features, y_features)` / `kmer_rows(parent, spectra, unit_multiplicities, single_copy, *, copies=(1,2,4,5))` | forward ink, reverse n500 dashed; one k-mer row per library |
| `flow(ax, [Box], [(from, to)])` | boxes <= 3 lines; source n100, claim bold; orthogonal arrows only |

## Export and checks

`save(fig, figure_id, *, data, outdir, colour_scale=None, allow_raster=False, strict=True, inputs=None)` -
`figure_id` Fig<n>/FigS<n>; `outdir` required (`figio.outdir()`); `data` = the plotted DataFrame (or a TSV path).
Writes `<id>.pdf` (Type 42, no dates), `.svg` (text as text), `.png` 300 dpi, `.tif` 600 dpi RGB LZW (450/300 above
10 MB), `<id>_data.tsv`, `<id>.lint.json` (findings, fonts, sizes, `numbers`, declared numbers, input sha256 from
`figio.used()`), previews in `<outdir>/previews/`. Strict: any lint error raises `LintError` before anything is
written; `strict=False` writes and records. `lint(fig, *, colour_scale, allow_raster, data)` returns the findings.

Lint rules (STYLE_GUIDE 9.3): 1 size (85/132/170 mm, height multiple of 5, <= 215; warning > 180 for main figures);
2 only 8 pt (12-pt bold letters), no sub/superscript; 3 Arial/Liberation Sans; 4 widths 0 or 0.35-1.5 pt, markers
>= 2.5 pt; 5 colours from palette.tsv, the three maps or `tint()`, text ink/n700/white; 6 no alpha; 7 no titles;
8 not FAMILY and GENOTYPE hues together (and as declared), <= 6 hues per axes; 9 no text-text overlap (rotated text as
rotated boxes), no text on a marker, no text off the page or within 0.5 mm of its edge; 10 forbidden wording,
snake_case, internal IDs (main figures), italic species, <= 12 words per text, **no typed numeric literal**;
11 letters consecutive and placed by `panel_letters`; 12 no bar on a log axis, no second y axis; raster only with
`allow_raster`.

**Typed-literal rule.** Every number in a text artist (tick labels and panel letters excepted) must be (i) a value
of the `data` frame (matched after rounding to 0-3 decimals, as per cent ×100, as kb ÷1e3 or Mb ÷1e6, sign ignored),
(ii) a value from `fs.numbers.value/num` in this process, (iii) declared with `fs.declare_number(v, source="...")`,
or (iv) part of an allowed pattern of `data/allowed_number_patterns.tsv` (TSOL18, 18K, 45W, EG95, Tso31, FnIII, GA
IIx, 454, GS20, HiSeq 2000, BGISEQ-500, SRR…, GCA_…, TsM_…, contig_…, AF017788.1, log2/log10, H69Y, WBPS19, stage
vocabulary such as "6 h in culture"). So: put the counts you print into the plotted data; never type them.

Validator: `python -m figstyle.validate DIR [--manifest figures.tsv] [--profile plos]` prints
`<FigID>\t<check>\t<PASS|FAIL|SKIP>\t<detail>` per figure and check (lint, page-size, fonts, font-sizes, raster,
alpha, tiff, file-size, names, wording, numbers [STALE NUMBER], data-table, min-font), a summary line without a
figure id, writes `DIR/validate_report.tsv`, exits 1 on any FAIL. A manifest row without files is
`<FigID>\trendered\tSKIP\tnot rendered ...`; an empty DIR exits 0.


## Amended rules (WP-STYLE, 2026-12-13; `figures/STYLE_AMENDMENTS.md`)

New and changed calls:

| call | the one thing to know |
|---|---|
| `fs.names` (`figstyle/names.py`) | THE name registry, pure Python (imports without matplotlib: `textlib`, tables, legends). `FAMILY[k].label/.short/.long/.key_label`, `key_label("tso31")` = "45W/Tso31 type", `GENOTYPES`, `LIBRARIES`, `TSOL_STAGES`, `COMPARATOR_STAGES`, `ADHESION_FAMILIES` + `adhesion_family(id)`, `REFERENCE_LINES`, `COPY_AXES`, `frac(k, n)`, `check(text, context=)` (non-registry spellings; used by the wording check of figures, legends and tables). `semantics` takes every word from it |
| `fs.shape_size(marker, size, filled=True)` | nominal (circle) size -> size of equal ink: filled ^ v x1.30, D s x0.90; open D s x0.80. Applied once inside `library_style`, `dots`, `strip`, class `marker_kw`, every key handle. Pass NOMINAL sizes to the module |
| `fs.column_heads(ax, positions, labels, *, top=True, rotate=None)` | horizontal if every head fits its column, else +45 deg anchored at the start; raises `FigstyleError` below a 5.1-mm pitch |
| `fs.bracket_heads(ax, [(first, last, label)], *, top=True)` | bracket over a run of columns with ONE horizontal head (columns below 5.1 mm) |
| `fs.text_on(fill)` | WCAG: white only where contrast >= 4.2 : 1 (seq_blue anchors 5-9, blue, plum, olive, brick, n700, ink); ink elsewhere (orange, teal, lavender, n500 ...). `palette.contrast(a, b)` |
| `LocusFigure.depth(...)` | label OUTSIDE right, centred, two lines; ticks `LocusFigure.depth_ticks(ymax)` (0 2 4 6 up to 7; 0 4 8 above); one ymax per figure; rows >= 12 mm (lint) |
| `LocusFigure.genes(models)` | always exon-intron glyphs (`show_exons` ignored); `loc.gene_handles` = key handles of the classes drawn (needed for a divergent tint); last label left of its glyph near the row end |
| `LocusFigure.junctions(pairs, *, heading=)` | pairs (from, to, value, kind); value = count or a string from the data; arcs at fixed depths 6 / 10 / 14 mm by class; `kind="other_contig"` or `to=None` = vertical stub with the label directly below; `heading` names the quantity (lint if missing) |
| `LocusFigure.bracket(a, b, label)` | feature bracket (flank) above the top depth row |
| `GeneStructure.model(m, row, style="supported" / "rival", evidence=None)` | supported = filled FAMILY colour; rival = open 0.75-pt ink ("filled"/"open" still accepted); `evidence` = MODEL_EVIDENCE value -> separate 2-mm mark right of the row, never the box fill |
| `GeneStructure.splice_arcs(js, row, side=, library_label=)` | arc height by nesting level 3 / 6.2 / 9 mm (never > 9 mm); 0 reads = flat dashed bracket 1.5 mm with "0"; `height_pt` > 9 mm refused |
| `array_plot(...)`, `fs.reversed_handle()` | loci 3-mm boxes over the anchors, never narrower than 0.75 pt; "←" in one fixed slot left of the track; key entry "row drawn reversed" |
| `fs.scale(fig, quantity, vmin, vmax, *, cmap="seq_blue", log=False, diverging_reference=None)` -> `Scale` | ONE norm per quantity per figure (second call with other limits raises); pass it as `norm=` to `heatmap` / `colourbar`; `Scale.colourbar(parent, ax, ticks=)` draws the one bar |
| `colourbar(...)` | vertical only (`orient="h"` refused), title horizontal ABOVE the bar (two lines at most), one bar per quantity |
| `heatmap(..., quantity=, wrap=k, not_applicable=mask)` | cells >= 2 mm wide, labelled rows >= 3.6 mm (lint); `wrap` stacks blocks of k columns; numerals by `text_on`; `not_applicable` = white cell with a short n500 rule (fourth mark; `key_handles("CELL", present=[..., "not_applicable"])`) |
| `density(ax, x, y)` | hexagon 2.2 mm (`HEX_MM`) in every figure; `gridsize=` refused |
| `fs.key(...)`, `fs.legend(...)`, `legend_outside(panel_axes, ...)` | an Axes attaches the key to its sub-figure; positions below or right only; FAMILY key = one entry per colour; entries must show marks that are drawn (lint) |
| `fs.direct_line_labels(ax, x_end, {label: y_end})` | up to five line-end labels, spread >= 3.4 mm, leaders when moved |
| `fs.ref_label(key)` | "collapse threshold", "1 in 5", "1 in 4", "chosen k", "rule floor", "single-copy depth" |
| `fs.frac(k, n, upper=None, note=None)`, `fs.text.compact_num(v)`, `fs.text.ref("key.C")` | "8/30", "0/122 (at most 3.1%)"; cell numerals <= 4 characters (1.2k); "Fig 4C" from FIGURE_SET_FINAL.tsv |
| `fs.compact(ax, reason)` / `fs.subpanel(ax, of=)` / `fs.allow_on_ink(text, reason)` | x-y area < 35 mm allowed with a reason (lint json `compact`); axes that belong to a lettered panel; one text exempted from the raster test (warning) |
| `group_brackets(...)`, `fs.group_key_handles(tags)` | group names that do not fit are never turned: they go into a key (species_matrix draws it) |
| `strip(...)` | n >= 50: open box + outliers; n <= 20: rank-ordered even spread (coincident values side by side) |
| `kmer_rows(...)`, `dot_plot(...)` | library labels outside right; feature strips 0.8 mm outside the axes |
| `fs.use()` | also: Text line spacing 1.05 by default, `figure.dpi` 300 and `text.hinting` off (layout = PDF metrics), page pad 1.3 mm |
| `save(...)` | `FIG_LINT_REPORT_ONLY=1` (survey only): records, never raises; `FIG_LINT_REPORT_DIR` redirects the files. lint json gains `report_only`, `compact`; data-table values get warnings `10 data-wording` |

New lint rules (figure; `figstyle/rules.py`, `figstyle/raster.py`): `1 size` main Fig1-Fig8 > 180 mm = ERROR;
`2 line-spacing`; `4 marker-shape`; `8 colour-scale`; `8 key-inside`; `8 key-handles`; `8 key-missing`; `8 key-position`;
`9 rotated-heads` (only +45 deg, pitch >= 5.1 mm); `9 raster-ink`, `9 raster-text`, `9 text-contrast`, `9 margin`
(raster test at 300 dpi: glyphs within 1 pt of non-uniform non-text ink, text on a fill below 4.2 : 1 (white) / 3 : 1,
glyphs of two texts within 0.5 pt, text < 1 mm / ink < 0.5 mm from the page edge); `10 names`; `10 focal-species`;
`10 copy-axis`; `10 capitals` (`data/proper_nouns.tsv`); `10 head-statement` (warning); `10 log-ticks`;
`10 gene-protein`; `10 junction-heading`; `11 letters` (warning); `13 min-size`; `14 hexagon`. Wording: process words
(round-2, freeze, frozen rule, module, registry, read team, plotted-data table, test draft), internal IDs in every figure
(supplementary: only `data/supplementary_id_allowlist.tsv` entries whose table prints them), fractions "k of n" / "k / n".
Validator check 13 `collisions`: Ghostscript renders the saved PDF with and without text (`-dFILTERTEXT`); words within
0.5 pt of non-uniform ink, text < 1 mm / ink < 0.5 mm from the edge (cached in `previews/<id>.raster.json`).

Follow-up (coders' reports): `fs.numbers.rng(key, decimals=None, unit="")` (status "range": "0.497–0.503") and
`fs.numbers.text(key)` (status "text" / "set"), both logged to lint.json; `numbers.stale` normalises commas, thin spaces,
U+2212 and en dashes. `fs.declare_species(text_or_axes, tag)` gives the species context of species-specific wording rules
(otherwise only the text itself counts). `LocusFigure.bracket(a, b, label, *, label_pt=5.5)`. `fs.group_strip_top(ax, tags)`
(species_matrix with species as columns uses it and draws the group key). `python -B -m figstyle.make_id_allowlist
[--check]` regenerates `data/supplementary_id_allowlist.tsv` from the key columns of tables/TableS<n>*.tsv. Lint: row pitch
from tick anchors; italic species/genus names are not genes (`10 gene-protein`); italic registered names may open a label
(`10 capitals`); `9 raster-text` also reports touching lines within one text; wording "amplified" only with gene, locus,
family, copy, unit, region, array.

Follow-up 2: GROUP colours are seven distinct steps (ink, n700, n500, n300, n200, n100, white); JUNCTION level
"unassembled" ("to unassembled sequence", ink dash-dot, a stub in `LocusFigure.junctions`, its own key entry);
`fs.names.study(code)` / `fs.names.studies()` (from `data/studies.tsv`; "Author YEAR" without "et al." is a `names.check`
finding); `make_id_allowlist` pairs a figure with its companion table (FIGURE_SET_FINAL.tsv `companion_table`).

## Declutter budgets (DECLUTTER.md; `figstyle/budget.py`)
| call | the one thing to know |
|---|---|
| `fs.figure(..., gutter_mm=8)` / `fs.subfigures(..., gutter_mm=8)` | wspace / hspace for >= 8-mm gutters between panels |
| `fs.small_panel(ax, shares_axis_with=other)` | the permitted 4th panel of a main figure |
| `fs.category_label(text)` | a category / row / column name that the word budget does not count |
| `fs.compact(ax, "schematic" / "strip" / "track" / "inset" / "key")` | a main-figure axes below 60 x 45 mm |
| `fs.key(..., short=True)` / `library_handles(short=True)` | platform labels ("GA IIx", "454 GS20") for <= 3-word key entries |
| `binomial_row(..., show_counts=False)` | point and interval without "k/n" (main figures) |
| `python -m figstyle.budget figures/final/*.lint.json` | one line per figure: panels, words, max annotation, key entries, smallest area, gutter, PASS/FAIL |
Lint `15 budget-panels / -gutter / -area / -words / -annotation / -key / -sentence / -numbers`; `budget` in lint json
(with `counted_texts`). Main-figure height rule: Fig1–Fig9. Ids: every script sets `FIG_KEY = "<key>"`,
`FIG_ID = figio.product_id(FIG_KEY)` (`figio.product_key(id)` the reverse); `python -B renumber.py [--check]` keeps
figures.tsv, scripts and exports in line with `figures/FIGURE_SET_FINAL.tsv`.
