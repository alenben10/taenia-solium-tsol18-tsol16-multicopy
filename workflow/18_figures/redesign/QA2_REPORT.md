# QA2 report — QA editor pass on Fig 5–8, the graphical abstract and Fig S20–S25

2026-12-13, 08:45–09:25. Verdicts: 5 = send as is, 4 = polish left, 3 = corrections left. Every product was re-rendered
in strict mode from the current inputs (after the module-06/-13 regeneration and the lead's pass 2) and is FINAL with
0 lint findings; `python -m figstyle.validate` passes 14/14 on the ten numbered figures (GraphicalAbstract 13/14: the
file-name check does not apply to an extra product). Crops: `figures/review/recheck2/`. Plotted-data tables before and
after the regenerated inputs are identical for all eleven products: the module regeneration changed no figure.

| id | size (mm) | verdict |
|---|---|---|
| Fig5 | 170 x 180 | 5 |
| Fig6 | 170 x 180 | 4 |
| Fig7 | 170 x 150 (was 180) | 4 |
| Fig8 | 170 x 105 (was 110), no panel letter | 5 |
| GraphicalAbstract | 170 x 60 | 4 |
| FigS20 | 170 x 145 (was 125) | 5 |
| FigS21 | 170 x 115 | 5 |
| FigS22 | 170 x 190 | 5 |
| FigS23 | 170 x 185 | 5 |
| FigS24 | 170 x 175 | 5 |
| FigS25 | 170 x 140 | 4 |

## Fig5 `family` — 5
- Five seconds: OAF gene models in every taeniid gene set, zeros everywhere else; recall falls with divergence;
  the Hymenolepis intervals at three array positions hold no candidate. As planned.
- Changed: genome-search marks into A's key; the group-strip key titled "Species-group strip in A" and set level with
  A's key (it read as B's); row pitch 3.8 -> 3.6 mm (the minimum) to make room; 0.8-pt white margin around the 18K-type
  box of C (touched a blue locus); C on ONE scale with one scale bar (three "500 kb" bars of different length before);
  letter C 2 mm lower (touched A's key). Legend: "the three pairs on one scale".
- Science: head "annotated gene models (not a family size)" plus the reads/assembled line; "0 = not detected"; the third
  strip is "Array of unnamed OAF loci / Taenia and Echinococcus" with the single 18K-type locus labelled on the
  T. multiceps row; held-out specificity k/n with bounds and the two split lines in B.
- Spot-checked: 42, 59, 71, 86 (all OAF); 15, 64, 41, 84 (oncA-like); 0/2,509 (0.12%), 0/1,537, 0/1,265; split ticks 2.99 /
  3.36; reads/assembled 3.6–3.8, 1.6–1.7, 2.1–2.2, 1.1 (science review, team report result 8).

## Fig6 `gene_models` — 4
- Five seconds: the curated TSOL18 model is the one the egg reads support; the inset shows the 5-bp acceptor shift;
  two family models are fragments joined by transcripts; RNA support varies across the 92 tiles. As planned.
- Changed: score head "Introns with RNA-seq support" (EST support not counted; legend says so); C: the marks key on one
  line under the last row (it stood among the 45-degree names and read as column heads), count heads "all tiles" /
  "OAF models" (a floating "OAF" read as "OAF tiles models"); `gene_model_draw.layout_junctions`: when no arc level
  clears a nested count (which then stands beside the arc), the arc stays at the lowest level its nesting allows
  (egg row of A 3 mm lower; same rule in Fig S20). 175 -> 180 mm.
- Residual: in B, "no RNA-seq read spans the join" (grey) and "probable fragments of the same gene" (ink) stand on
  one line either side of the small bracket; correct, not elegant.
- Fill: selected model filled in family colour, others open — same in Fig S20 (now with a key there).
- Spot-checked against model_intron_evidence: 271 = 26 + 245; 3,264 = 1,175 + 2,089; 4,008 = 1,139 + 2,869; inset
  pooled 3,265 and 4,010; 0 at the WBPS19 acceptor 2,956; scores 2/2, 2/3, 1/5; C 11/10/6/11/4 of 42.

## Fig7 `stage_tsol` — 4
- Five seconds: TSOL18 is by far the most spliced family gene in the egg libraries; egg libraries are mostly genomic
  DNA (B); family models are spliced in cysticerci, few of them in eggs (C). As planned.
- Changed (main open point): C redrawn as ONE block of the 23 models at 5.15-mm head pitch; stage groups as rows under
  bold study head rows ("Sadlowski 2021, egg", "Castaneda-Carpio 2025, cysticercus", "Orrego 2024", "Wang 2021,
  cysticercus"; a word shared by all stage labels of a study moves into its head, the rest of the registered label stays);
  zero cells light grey with no mark (key "0: no spliced fragment") instead of 135 rings; the ramp starts at 0.001 so the
  smallest values (about 0.02, one fragment in six libraries) are a visible blue, distinct from the grey zero; colour bar
  under the n column. A: labels for the strong-class models and TSOL16A only (map: "four strong-class models and TSOL16A
  labelled"); the two weaker models (TsM_000955400, TsM_000794200) keep their type mark and are named in C; the two low
  labels (TsM_000621200, TSOL16A) reach their marks through the empty band between the zero row and the first decade
  (no leader crosses the hexagons); "29 OAF gene models without a spliced fragment" is a key entry. 180 -> 165 mm.
  Legend updated (labels, grey zero, study grouping) and trimmed to 274 words (WP-LEGENDS to reach 250).
- Science: counts on the selected models (coding filled, 3'-UTR open on a line); TSOL16A labelled at (1, 0) with its
  3'-UTR mark at (2, 183); per-library normalisation named on the bar ("Spliced fragments per million"); n per stage group.
- Residual: bracket head "16K" raised one line on a hairline (the "45W/Tso31" head is wider than its two columns).
- Doubt (HANDOVER: splice counts on the selected models): A shows TSOL18 coding-intron fragments 1,200 / 2,334 (module-06
  selected-model table, one count per fragment and gene); C's egg cell sums 3,535 = 1,201 + 2,334 (per-library counts
  on the coding introns, as in model_intron_evidence). One fragment spanning both introns is the likely cause; the
  canonical key should say which count is quoted.
- Spot-checked: TSOL18 1,200 / 2,334; TSOL16A 1/0 and 2/183; egg spliced share 0.79% and 0.84%, metacestode 33.1, 48.3,
  51.0%; C TSOL18 egg 80.7 per million (n = 2, dot), TsM_001169900 120 h 37.3 (n = 6), TsM_001033600 scolex 212 fragments
  (= Fig S20).

## Fig8 `stage_taeniids` — 5
- Five seconds: in all three species the summed TPM of every type is highest in an oncosphere library; one library per
  stage. As planned.
- Changed: panel letter at the top-left corner (it stood mid-margin); one baseline for the three species names;
  110 -> 105 mm; key "measured zero (TPM 0)". Legend corrected: the split/disrupted flag is assessed in all three
  species (module-13 model_flag) and flagged models occur in T. multiceps only; the legend said "assessed in
  T. multiceps only", which made the Echinococcus "0/7" look like a missing assessment.
- Science: n = 1 under every single library, n = 2 for non-activated E. multilocularis oncospheres, n = 0 for the
  excluded run (hatched); "hatched oncospheres" (T. multiceps), "activated oncospheres" (Echinococcus); no "enriched";
  the split/disrupted k/n column is on the figure.
- Spot-checked against fig8_type_sums: 18K hatched oncospheres 155k (154,649); 16K 3.8k; EG95 activated 18k (emul) and
  29k (egra); 16K split 4/4; 18K 0/3.
- Residual: the empty triangle above the row labels (45-degree heads up to 56 mm long), inherent to the head form.

## GraphicalAbstract — 4
- Five seconds: copies collapse into one assembled locus; in T. solium the TSOL18 unit stands at about four times
  single-copy depth, its flank at two; 4–5 units with the Illumina-only companion. As ruled (lead's ruling 3).
- Changed: ";" closes line 1 so the two lines read as one ruling-10 statement.
- Checked: gene and species in the head (T. solium bold italic), the real depth step of contig_01408 (one Peruvian
  genotype 1 library), Y69 22/78, both halves of ruling 10 from the key numbers, copies drawn on separate stretches
  (no single array), TSOL18 as an exon-intron glyph as in Fig 2.
- Residual: at 920 x 300 px the 8-pt text is about 6 px high.

## FigS20 `s_other_gene_structures` — 5
- Five seconds: TSOL16A is spliced in eggs on its 3'-UTR intron (185), TsM_001033600 is spliced in every cysticercus
  group, TsM_000794200 barely in eggs.
- Changed: a key on the figure (selected model filled in type colour / other model open / arcs / zero bracket / true
  stop; stage groups without a fragment not drawn; egg libraries and subsampling depth read from the data); one row
  pitch per block (rows were 13.6 and 7.6 mm in one block); 125 -> 145 mm. RESPONSE rows say "FigS20" (one panel, no
  letter). Spot-checked: 185, 90/351/499/297, 72/212/28/20 (pooled == model_intron_evidence, asserted in the script).

## FigS21 `s_egg_calibration` — 5
- Changed: the hexagon bar's labels stood 3 mm from letter C; B and C 2 mm right, bar 1.5 mm left.
- Residual (cross-figure): the strong-class points are navy here and n700 grey in Fig 7A (A-050 there); each is
  explained by its own key.

## FigS22 `s_rnaseq_qc` — 5
- No change; identical pixels and data after re-render. Study labels "Castaneda-Carpio 2025" etc. (WP-9 brief).

## FigS23 `s_adhesion_expression` — 5
- Changed: letter C stood 30 mm above A; A and C now on one line at the top, B under A.
- Spot-checked: galectins 149, 85, 64, 96, 98, 43 (medians in the plotted data; WP-9 asserts them against
  ts_adhesion_gene_expression).

## FigS24 `s_comparator_oaf_genes` — 5
- Changed (stage_draw.comparator_block, shared with S25): "split or disrupted model" is an ink cross with its own key
  entry (the hatch also meant "excluded run"); bracket heads at least 2 mm apart ("EG95" and "nearest type" ran into one
  phrase); the four E. granulosus EG95 copies as one label "EG95-1, -6, -5, -4" over a bracket spanning their columns.
- Spot-checked: all 625 drawn mean TPM values equal fig_family_stage_data (max difference 0).

## FigS25 `s_comparator_onca_genes` — 4
- No visible change. Residual: the colour bar stands between the E. multilocularis and E. granulosus blocks, not level
  with the T. multiceps blocks it also serves.

## Cross-figure
- Study display names: Fig 1C writes "Sadlowski et al. 2021", Fig 7/S22/S23 "Sadlowski 2021" (WP-9 brief). Not in a
  registry; Fig 1 is outside this group — the lead should pick one form (names registry).
- Group-strip key: Fig 5 has one entry per colour ("Taenia; other Taeniidae", rule 25); Fig 1B has two black entries.
- Gene glyphs: TSOL18 in the graphical abstract = Fig 2 form; gene models Fig 6 = Fig S20 (selected filled, others open).

## Module points
- 08:49–08:53 a figstyle edit made the capitals lint refuse heads starting with a bold-italic species
  ("$\mathbfit{T.\,multiceps}$, named types"): `_species_word` stripped the period of "T.". It blocked Fig S24
  (and removed its final files) until the style package fixed it at 08:53; no workaround was used.
- gene_model_draw.py (not figstyle) changed as described under Fig 6.

## Lead's follow-up (09:50)
- Fig7: colour bar of C at the lower left beside its key lines; 150 mm. A's two band leaders checked at 2x: no contact
  with any other mark.
- Fig8: panel letter removed (single panel; the legend must drop "(A)"). Two-line horizontal heads do not fit a 7.5-mm
  column (single words up to 15 mm): 45-degree heads kept.
