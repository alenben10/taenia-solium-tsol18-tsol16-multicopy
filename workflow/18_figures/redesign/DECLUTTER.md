# DECLUTTER — owner's top priority (lead, 2026-12-13 10:15). Binding; overrides CONTRIBUTING 7.3/7.4 budgets, FIGURE_SET_FINAL sizes
# and every earlier brief where they conflict. Style, palette, fonts, registries, data logic and assertions stay.

The owner's verdict: informative, style liked, but OVERLOADED — too many panels, far too much text inside figures, not clear at a
glance. Nothing scientific is deleted: content MOVES to a named supplementary figure/table or to the legend.

## Hard rules (the lint enforces them: rule ids `15 budget-*`)
1. Panels: main figure ≤ 3 panels (a 4th only if small and sharing an axis with its neighbour). One message per figure, one idea per
   panel. Supplementary figure ≤ 4 panels.
2. Space: gutters between panels ≥ 8 mm; in a main figure no data area smaller than 60 × 45 mm (declared exceptions: schematics and
   strips/tracks: `fs.compact(ax, reason)`); generous margins inside axes. Whitespace is welcome.
3. In-figure text: NO sentences or explanatory phrases. Excluding axis titles, tick labels and category/row/column names, a main
   figure carries ≤ 40 words in total (annotations + key entries + panel heads), a supplementary figure ≤ 60. An annotation is ≤ 4
   words. No text block stating a result, definition, caveat or method note: those go to the legend.
4. Numbers: do not print values the axis conveys. Per-row counts/fractions (k/n, "at most x%") leave the figure: the point with its
   interval stays, counts are in the supplementary table the legend cites. Main-figure matrices ≤ about 12 rows × 6 columns: pool
   rows where honest; the full matrix is a supplementary figure.
5. Keys: one key per figure where possible, ≤ 5 entries, labels of 1–3 words; shared encodings keyed ONCE per figure; anything that
   needs a long explanation is explained in the legend.
6. Tracks and repeated rows: the minimum that carries the message in the main figure; all of them in the supplement.
7. Legends: main ≤ 150 words, supplementary ≤ 120; define encodings and n; cite the supplementary table for counts
   (`{ref:key}`); ruling sentences (R10 with its companion range, R11 caveat, R12 limit, R13, "not detected", "compatible, not
   resolved") live in the LEGEND; the artwork only must not contradict them.

## The set (keys are stable; numbers come from `figures/FIGURE_SET_FINAL.tsv` via `figio.product_id(key)`)
Main figures (170 mm wide unless a narrower class is calmer; ≤ 180 mm high; aim well below):
| id | key | panels (after declutter) | moves out → where |
|---|---|---|---|
| Fig1 | design | ONE panel: the collapse schematic, larger and calmer (genome copies → one assembled locus → read depth step + minority variant + head-to-tail read); ≤ 6 short labels | species × evidence matrix and the library / RNA-seq listing → new `s_material` (A matrix, B libraries); Table 1 |
| Fig2 | locus | A depth in TWO representative libraries (Mexican reference genotype 454 Titanium; Peruvian genotype 1 HiSeq paired-end) with unit band and gene row; B junction classes as clean arcs, one number per class at most, no intervals; C the compatible arrangement, ONE schematic | four-assembly strip, the other three libraries, GC row, full junction census with intervals, the excluded arrangement → new `s_locus_detail` (the present Fig 2, trimmed to the supplementary budgets) |
| Fig3 | unit_species | A the T. solium unit against the T. multiceps array, ONE clean alignment view (assembled second arm drawn light, "as assembled"); B long reads carrying consecutive units; C copies of the 18K unit across species (the old Fig 4E, simplified: one row per species, one mark per run, T. solium joint estimate; caveat in the legend) | all-species rows, reads per junction, J typing, spanning reads → new `s_unit_species_detail`; `s_longread` stays |
| Fig4 | copy_number | A copies per locus: library points (depth filled, k-mers open) and ONE joint-estimate mark with interval (the ruled one), no annotation text; B reads with Y69 (%) per material: point + interval, "not seen" = open mark at zero, no counts; C the same for ONE TSOL16B site (T37M), rows shared with B | the other joint estimates, range bars, GA IIx note → new `s_copy_number_estimates` (old 4A in full); Y38H, the synonymous site and the control "heterozygous-looking sites vs depth" → new `s_variant_sites` (A all sites, B control); counts → the variant-reads table; cross-species panel → Fig 3C |
| Fig5 | family | A compact species × type matrix (≤ 12 rows × 6 columns; pooled rows where honest, e.g. "other cestodes, 6 species"; *Mesocestoides corti* keeps its own row with the undecided mark); B ONE positional example (the 45W/Tso31 array against the bracketed *Hymenolepis microstoma* interval); C (optional) the detection limit as one small recall curve | full matrix with completeness, mixed, oncA-like → new `s_family_matrix`; held-out specificity, dosage ratios → legend + tables; the other intervals are in `s_synteny_arrays` |
| Fig6 | gene_models | A the TSOL18 models with splice support and the acceptor inset, uncluttered (scores as ≤ 4-word labels or in the legend); B ONE summary of evidence classes over the family gene models | the split gene (TsM_000085200 / TsM_000120000) and TsM_000334200 → new `s_split_gene` |
| Fig7 | stage_tsol | A egg libraries scatter (gene-name labels only); B stage group × type summary (≤ 9 rows × 6 columns, colour only) | per-gene heat map → new `s_stage_tsol_genes`; spliced-share plot → `s_egg_calibration` (4th panel) |
| Fig8 | stage_taeniids | ONE calm matrix: stage libraries (rows, grouped by species) × type groups (≤ 6 columns), colour only, n per row | numeric per-type matrix (the present Fig 8) → new `s_stage_taeniids_types` |
| extra | graphical_abstract | the Fig 1 schematic + ONE real depth step; almost no text (gene, species, ≤ 3 short labels) | result statement → legend |

Supplementary figures in order of first mention (S1…S34):
Fig1: s_material · Fig2: s_locus_detail, s_contigs, s_depth_other_loci, s_library_gc · Fig3: s_unit_species_detail, s_longread,
s_xsp_copy_number · Fig4: s_copy_number_estimates, s_copy_number_named_oaf, s_copy_number_onca, s_family_dosage, s_genome_collapse,
s_variant_sites, s_read_variants · Fig5: s_family_matrix, s_boundary, s_boundary_grid, s_embedding, s_structure, s_stable_groups,
s_recall, s_synteny_arrays, s_family_screen, s_adhesion_census · Fig6: s_split_gene, s_other_gene_structures · Fig7:
s_stage_tsol_genes, s_egg_calibration, s_rnaseq_qc, s_adhesion_expression · Fig8: s_stage_taeniids_types, s_comparator_oaf_genes,
s_comparator_onca_genes.

## How coders work in this round (quota is tight: be efficient, do it properly)
- Every script has `FIG_KEY = "<key>"` and takes its id from `figio.product_id(FIG_KEY)`; never a typed "FigS9". A new supplementary
  figure made from a retired main panel REUSES that panel's drawing code and data assertions (move the function, do not rewrite it).
- Every element removed from a main figure lands in the named supplementary figure/table or the legend; say where, per element, in
  `redesign/DECLUTTER_MOVES.tsv` (append: element, from, to). Where an earlier review fix is superseded by the move, update the row
  of `figures/review/RESPONSE.tsv` (`where`, `note`).
- Legends: `figures/legends/<key>.md`, main ≤ 150 words, supplementary ≤ 120; ruling sentences word-exact (CONTRIBUTING 7.2), values
  by key; counts cited from the table (`{ref:…}`).
- Lint strict + validator must pass, including the budget rules. LOOK at each render at final size once or twice and ask: can a
  reader say what it shows within five seconds, and is there air around everything? No polish beyond that.
- One CPU thread, `nice -n 10`; no machine paths; registry-only data; no typed numbers; nothing outside `workflow/18_figures/`,
  `figures/`, `tables/`. Final message ≤ 20 lines: per figure panels, in-figure word count (from the lint json), size, what moved
  where, lint/validator status.
