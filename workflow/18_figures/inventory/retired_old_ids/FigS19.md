# Fig S19 — Family-agnostic screen

Status: **DRAFT-ON-CURRENT-DATA** (module 09, 01:55; screen tables pre-date freeze1).
(b) `expansion_screen_fig` panels 'A' and 'B' (40 rows each; level root_OG / SF_strict; unit = orthogroup id (tick label); total_taeniid
gene models; category 'mostly OAF' / 'mostly oncA-like' / 'other, secretory majority' / 'other'; flagged = transposon/artefact hatch);
drop panel 'C'. Ranks: `expansion_screen_summary` (membership == current; rank_* columns) for 'first or among the first ten at every level'.
```
panel   level      unit  total_taeniid  n_tsol_wbps                  category  flagged
    A root_OG OG0000028            176            3                     other     True
    A root_OG OG0000050            131            6                     other     True
    A root_OG OG0000088             97            3 other, secretory majority     True
    A root_OG OG0000106             86            2                     other     True
```
(c) Old: `workflow/09_orthology/23_figures_round1_screens.py` fig_screen() lines 99-147.
(e) 'found only in taeniid gene sets', not 'Taeniidae-restricted' (restriction_level column); 'gene models', not 'copies'. Table S21 carries ranks.
