# Fig S2 — Boundary as a sensitivity band

Status: **READY NOW** (round-2 module-10 tables).

## Panel A — OAF gene counts over floor x margin (ready-data)
(b) `boundary_grid` (760 rows = 19 gene sets x 8 floors (25, 28, 30, 32, 35, 40, 45, 50 bits) x 5 margins (0-20 bits)): x floor_bits,
y n_OAF_genes, one line per gene set (species-group colour), line style = margin_bits; frozen_point True marks (32, 10).
```
 tag  floor_bits  margin_bits  frozen_point  core_band  n_OAF_genes  delta_genes_vs_frozen
htae          25           10         False      False           36                      0
htae          28           10         False       True           36                      0
htae          30           10         False       True           36                      0
htae          32           10          True       True           36                      0
htae          35           10         False       True           35                     -1
htae          40           10         False       True           32                     -4
htae          45           10         False      False           27                     -9
htae          50           10         False      False           25                    -11
```
`boundary_member_robustness` (399 genes): robustness_class robust 361 / boundary 10.
(d) Keys (r2_key_numbers): `r2_grid_range_htae` 25-38, `r2_grid_range_egra` 15-23, `r2_grid_taenia_constant_floors_bits` 25-35,
`r2_grid_taenia_max_genes_lost_floor40_50` 2, `r2_grid_frozen_point_reproduces` 'yes (19/19 proteomes)'.
(e) 19 gene sets include tcra, hdim, hdim_wbps, hnan (not in the freeze); many flat lines for Taenia (may become Table S5). The rule is not re-tuned.

## Panel B — leave-one-unit-out (ready-data)
(b) `boundary_leave_one_out` analysis 'successive_removal_step0..5': x step, y L_noncestode_bits (31.8, 29.6, 29.5, 28.5, 28.1, 28.1) and
L_nontaeniid_cestode_bits (29.8 after step 1, M. corti); marker = first_outside_kind; band 28-32 bits.
```
                analysis  L_noncestode_bits  L_nontaeniid_cestode_bits first_outside_kind
successive_removal_step0               31.8                       31.8     tie_same_level
successive_removal_step1               29.6                       29.8 nontaeniid_cestode
successive_removal_step2               29.5                       29.8 nontaeniid_cestode
successive_removal_step3               28.5                       29.8 nontaeniid_cestode
successive_removal_step4               28.1                       29.8 nontaeniid_cestode
successive_removal_step5               28.1                       29.8 nontaeniid_cestode
```
(c) No old figure. (g) none.
