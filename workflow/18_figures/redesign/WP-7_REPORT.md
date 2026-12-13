# WP-7 report — s_stable_groups, s_synteny_arrays, s_family_screen, s_adhesion_census

2026-12-13. Scripts: `figS_stable_groups.py` (FigS15), `figS_synteny_arrays.py` (FigS17), `figS_family_screen.py` (FigS18),
`figS_adhesion_census.py` (FigS19). Retired to `retired/`: figS5_collapsed_tree.py, figS6_synteny_arrays.py,
figS18_adhesion_census.py, figS19_family_agnostic_screen.py; legends to `figures/legends/retired/`. Old exports superseded
(`figures/superseded/20261213T_WP7_retire/`): draft FigS18 and FigS19 (my old scripts). FigS5 / FigS6 ids had already been
re-used by WP-5 (nothing touched); old FigS15/FigS17 exports had already been moved by WP-9.

## Status
| product | size (mm) | strict | draft | lint / validator |
|---|---|---|---|---|
| FigS15 s_stable_groups | 170 × 195 | FINAL | – | 0 findings / PASS |
| FigS17 s_synteny_arrays | 170 × 175 | FINAL | – | 0 / PASS |
| FigS18 s_family_screen | 170 × 165 | STALE (module-09 screen tables 01:55, before freeze 2) | rendered | 0 / PASS |
| FigS19 s_adhesion_census | 170 × 185 | STALE (census_counts, host_panel_counts, adhesome_counts_canonical before freeze 2) | rendered | 0 / PASS |

## Build errors in fig_s5_collapsed_*
Cause: module 10 renamed the tip label of AF267124 / TsM_001089500 from 'TSO45-4B' to 'TSO45-4 (AF267124 CDS)'
(`47_phylogeny_r1_units_final.py`); `derive/figS5_collapsed_tree.py` stopped (unknown published label). Fixed: the new
label maps to "TSO45-4 product"; 'TSO45-4B' is no longer mapped. Re-run: 517 → 152 stable splits, 204 root children
(72 stable groups, 132 single tips); node table byte-identical in content to the old one. The derive script and both
registry rows are kept (S15 reads the node table and checks the tree).

## Assertions (values = tables)
- S15: maximal stable bipartitions per composition class and the 18K row (7/7, 6/7, 92) = ts_stable_bipartitions; stable
  groups = maximal splits of stable_bipartitions = root children of the collapsed tree; groups + single units = 518 tips.
- S17: 23 drawn rows: evidence class and anchor count = ts_synteny part A; interval anchors and lengths = part B.
- S18: ranks = ts_screen (expansion_screen_summary), key numbers, old plotted rows (unchanged checks); every open unit is
  open only for "most gene models without a Pfam domain".
- S19: 450 census cells and 90 host cells (counts and rates) = ts_census / ts_host_panel; OAF and oncA-like rows = frozen
  membership loader = registry row = Fig 5 matrix (14 gene sets).

## Disagreements with tables (reported, not edited)
- ts_census prints 0 (= not detected) for selectins, CAM proteins (by name) and other lectins (by name) in every gene set;
  the census could not score them (selectin: IPR002396 is PRINTS-only and PRINTS was not run; the other two are name
  routes). The figure draws them "not assessed" (S-033). WP-TABLES should print "not assessed" there.

## HANDOVER spots
None typed: S18/S19 inputs are the module-09/08/14 tables that the integration re-runs on freeze 2 (STALE until then).

## Messages against the drawn data (ruling 10)
- S15 (map: "Few stable groups …"): "72 stable groups, almost all within one genus (two span all three taeniid genera);
  no split above them is stable; the 18K-type units are recovered together in every run but not stably."
- S18: "Among multi-copy units found only in taeniid gene sets, a unit of mostly OAF gene models ranks 9th (tied), 1st
  and 7th at the three levels." Note: at the orthogroup level the orthogroup holding most OAF gene models (OG0000011) is
  in another ranking class (ts_screen), not in this one.
- S19 (map: "the repertoire is not expanded in Taeniidae"): the drawn rates do not support that sentence for every family:
  FnIII-domain proteins (also without OAF units: 77–133 per 10,000 in T. saginata, T. asiatica, T. multiceps; 57–61 in
  T. solium; 29–61 in the other flatworm gene sets) and GP50 / 8-kDa antigens are higher in taeniid gene sets. Proposed: "Adhesion-domain families per gene set: most taeniid
  rates lie within the flatworm range; FnIII-domain proteins are higher in Taenia gene sets; no comparison is tested here."

## Lint false positive (LEAD_RULINGS 11)
`10 wording eg95_taenia` refused the type name "EG95 type" (an Echinococcus block) because the head "T. solium" stood in
the same axes and the lint takes the axes' only species as the species of every text. Restructured (heads in their own
axes), no wording changed.

## New registry / module data
- inputs.tsv: `ips_ascertainment` (results/adhesome/ips_ascertainment.tsv; module 08).
- figstyle/data/supplementary_id_allowlist.tsv: FigS18 OG0000177, HOG0000869 (TableS17.tsv); allow-list test passes.

## Not satisfied with
- FigS15 at 195 mm and FigS19 at 185 mm exceed their budgets (reasons in DEVIATIONS); S15's right half has empty space
  beside the OAF rows.
- FigS19: the colour bar stands in the label corner, not at the right (no room); the bacterial-adhesin row is two rows high.
- FigS17: the row of T. solium in A–C is the strongest assembly only; other T. solium assemblies are named in ts_synteny.
