# Change log: `results/antigen_family/SUMMARY.md`, revision round 2

Edits made on 2026-12-12 to bring the module summary to the round-2 results (boundary band, held-out specificity,
recall with uncertainty: `docs/r2_boundary_specificity_recall.md`; predicted-structure test: module 15,
`results/structure/SUMMARY.md`). Rulings: `reviews/round2/triage/orchestrator_rulings.md` (6) and
`triage_final.tsv` rows S1-08, S1-09, S1-10, S1-13, S1-19, S3-15. Sections 6 and 7 and the headline rows
"Synteny groups shared across genera" and "Stable clades of the 7-run tree matrix" were not touched; neither were
items 7 and 8 of "What the data support" nor the phylogeny / synteny bullets of "What the data do NOT allow one to
claim". No membership table was changed. Every number in the new text was read from the table it names; the keys
are in `results/antigen_family/r2_key_numbers.tsv`.

Below, each change in file order: section, old text (verbatim, line numbers of the round-1 file) and new text
(verbatim, line numbers of the edited file). "(none)" = pure addition.

## Consequences for checks (not edited here)

* `workflow/10_antigen_family/tests/check_summary_numbers.py`: 8 of 184 checks now fail because the text they
  expect was removed on purpose: "false positives" (0 / 2,194 ... shuffled), "predicted recall headline"
  (5.1 % (IQR 0.4-28.7 %)), "predicted recall §5", "by-type recall" (8.8 / 7.1 / 3.5 %), "Mesocestoididae"
  (11.1 %), "Mesocestoididae headline", "reversed+shuffled" (1,736), "generic negatives" (among 2,194 generic).
* `workflow/11_integration/summary_number_claims.tsv`: C092 (`0 / ([\d,]+) generic FnIII units, 0 / 868`), C094
  (`predicted recall (\d+\.\d) % \(IQR`) and C096 (`all non-cestode units\) only at (\d+\.\d) bits`) no longer
  match; the other 53 claims for this file still match.

## Changes

### 1. preamble (replace; old lines 6-6, new lines 6-6)
Old:
```
`workflow/10_antigen_family/docs/r1_*.md`. Data snapshot: UniProt 2026_04, GenBank 2026-12-11, WormBase ParaSite 19,
```
New:
```
`workflow/10_antigen_family/docs/r1_*.md` (round 2: `r2_boundary_specificity_recall.md`). Data snapshot: UniProt 2026_04, GenBank 2026-12-11, WormBase ParaSite 19,
```

### 2. Headline numbers (replace; old lines 16-16, new lines 16-17)
Old:
```
| Family-agnostic clustering | the 8 named OAF types join each other at 55.0-81.0 bits and join anything else (oncA, human FN1/titin, all non-cestode units) only at 31.8 bits; single linkage at 35-50 bits gives one OAF component of 709-752 units with no non-taeniid unit (`fn3_type_bottlenecks.tsv`, `fn3_cluster_summary.tsv`, Fig. E) |
```
New:
```
| Family-agnostic clustering | the 8 named OAF types join each other at 55.0-81.0 bits and join anything else at 28-32 bits: generic FnIII domains and a group of small M. corti proteins approach the family in this band. The first outside unit (human COL14A1) joins at 31.8 bits through a single H. taeniaeformis unit that the rule itself leaves unassigned; without that unit the M. corti group joins first (29.8 bits), before any non-cestode unit (29.6). Single linkage at 35-50 bits gives one OAF component of 709-752 units with no non-taeniid unit (free of non-taeniid units at every threshold in (31.8, 55.0] bits) (`fn3_type_bottlenecks.tsv`, `fn3_cluster_summary.tsv`, `r2_boundary_leave_one_unit_out.tsv`, `r2_boundary_linkage.tsv`, Fig. E) |
| Boundary sensitivity (round 2; rule unchanged) | floor x margin grid (floors 25-50 x margins 0-20 bits): Taenia OAF counts constant for floors 25-35 at every margin, 0-2 genes lost per proteome at floors 40-50; H. taeniaeformis 25-38 and E. granulosus 15-23 genes over the grid. 361 of the 371 members are OAF throughout floors 28-40 x margins 5-15 (10 boundary members: H. taeniaeformis 4, E. granulosus 4, T. multiceps 2). 437 of 449 proteome OAF units score >= 40 bits (14 proteomes). Average linkage puts the 6 M. corti candidate units inside the prototype cluster, MCL does not (`r2_boundary_floor_margin_grid.tsv`, `r2_boundary_member_robustness.tsv`, `r2_boundary_low_scoring_members.tsv`, `r2_boundary_linkage.tsv`) |
```

### 3. Headline numbers (replace; old lines 23-24, new lines 24-27)
Old:
```
| Detection limit of the rule (simulated unit divergence) | 90 % / 50 % recall at 1.5 / 2.195 substitutions per site from a known member (~45 % / ~37 % identity); 0 / 2,194 generic FnIII units, 0 / 868 reversed and 0 / 868 shuffled family units called OAF (`detection_limit.tsv`) |
| Expected OAF orthologue at the Taeniidae-Hymenolepididae split | 3.36 substitutions per site (IQR 2.58-4.81) at the family's own orthologue rate (6.47 x genome-wide); predicted recall 5.1 % (IQR 0.4-28.7 %); Mesocestoididae 11.1 % (`detection_limit.tsv`, `divergence_reference_points.tsv`) |
```
New:
```
| Detection limit of the rule (simulated unit divergence) and held-out specificity | 90 % / 50 % recall at 1.5 / 2.195 substitutions per site from a known member (~45 % / ~37 % identity) (`detection_limit.tsv`). OAF calls among units that are not members by construction: 0 / 2,509 units of non-cestode species each held out of the floor derivation (one-sided 95 % upper bound 0.12 %); 0 calls in 200 random half hold-outs; 0 / 1,537 units of five outgroup gene sets never used to build the rule (0.19 %). Non-taeniid cestode proteomes: 0 / 1,265 units (0.24 %; calls outside Taeniidae, not provably false calls) (`r2_heldout_specificity.tsv`) |
| Expected OAF orthologue at the Taeniidae-Hymenolepididae split | 3.36 substitutions per site (IQR 2.58-4.81) at the family's own orthologue rate (6.47 x genome-wide); median of 20 within-genus unit pairs from 7 species pairs, range 2.39-18.61. Predicted recall 5 % at the median rate (95 % bootstrap interval 1-16 %); 0.4-29 % over the inter-quartile range of pair rates (not a confidence interval); 0-94 % for a homologue evolving like one randomly drawn pair. Mesocestoididae 11 % (95 % bootstrap interval 4-29 %) (`r2_recall_statement.tsv`, `divergence_reference_points.tsv`) |
| M. corti group (6 genes with a unit whose top class is OAF) | undecided by sequence and by predicted structure: MCU_013283 (29.3 bits, margin 12.2) and MCU_000941 (28.4, margin 10.6) pass the margin and miss the 32-bit floor; MCU_005641 (14.3 bits, no other hit) passes the margin only for lack of a competing class, and the other three fail both; by predicted structure 0 of 5 confident units OAF-like, 0 generic-like (`r2_boundary_mcorti_candidates.tsv`, `results/structure/verdict.tsv`) |
| Predicted-structure test (module 15; rule written before any prediction) | ESMFold v1, 306 unit models (confident: OAF 73 / 100, generic FnIII 92 / 100); ESMFold vs AlphaFold DB median TM 0.848 (18 pairs); calibration AUC 1.000 (36 held-out OAF vs 47 held-out generic units; leave-one-type-out 1.000, 28 units). M. corti group: undecided by structure. oncA-like units: 38 of 43 generic-like, 0 OAF-like, i.e. not closer to OAF than to generic FnIII. No membership table changes (`results/structure/SUMMARY.md`) |
```

### 4. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 48-49, new lines 51-54)
Old:
```
    (single-linkage join level) and join every other unit — oncA, human fibronectin and titin, all non-cestode
    units — only at 31.8 bits.
```
New:
```
    (single-linkage join level). Generic FnIII domains and a group of small M. corti proteins approach the family
    at 28-32 bits: every other unit (oncA, human fibronectin and titin, all non-cestode units) joins at 31.8 bits
    through one edge from a single H. taeniaeformis unit that the rule leaves unassigned; without that unit the
    M. corti group joins first, at 29.8 bits (band and tests: "Boundary as a sensitivity band" below).
```

### 5. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 51-51, new lines 56-57)
Old:
```
    unit; at <= 30 bits everything joins one component of > 5,000 units.
```
New:
```
    unit (free of non-taeniid units at every threshold in (31.8, 55.0] bits; `r2_boundary_linkage.tsv`); at
    <= 30 bits everything joins one component of > 5,000 units.
```

### 6. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 53-53, new lines 59-61)
Old:
```
    the 18K type separates (34 units); at 4.0 the types fall into 5 clusters (`fn3_cluster_summary.tsv`).
```
New:
```
    the 18K type separates (34 units); at 4.0 the types fall into 5 clusters (`fn3_cluster_summary.tsv`). The
    non-cestode unit in the prototype clusters at every inflation is M. lignano BOX15_Mlig008391g2 1336-1429
    (at 1.4 also human Q8TB73 265-329); no M. corti unit is in them (`r2_boundary_linkage.tsv`).
```

### 7. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 57-57, new lines 65-67)
Old:
```
  which the first non-cestode unit joins) is measured, not chosen (`fn3_group_discreteness.tsv`):
```
New:
```
  which the first non-cestode unit joins) is measured, not chosen (`fn3_group_discreteness.tsv`); for the OAF it
  is set by a single bridging unit (29.6 bits for the first non-cestode unit, 29.8 for M. corti without it;
  `r2_boundary_leave_one_unit_out.tsv`):
```

### 8. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 60-60, new lines 70-71)
Old:
```
    COL14A1.
```
New:
```
    COL14A1. That unit (TTAC_0001142401 3-93, 103-aa protein) is itself `unassigned` under the rule (OAF 41.1,
    generic 31.7 bits, margin 9.4; `r2_boundary_leave_one_unit_out.tsv`).
```

### 9. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (replace; old lines 86-86, new lines 97-99)
Old:
```
    per-class floor. Taeniid OAF counts are identical at 25, 30 bits and the per-class floor.
```
New:
```
    per-class floor. Taenia OAF counts are identical at every OAF floor from 25 to 35 bits and every margin
    from 0 to 20 bits; floors of 40-50 bits remove 0-2 genes per Taenia proteome (`r2_boundary_floor_margin_grid.tsv`;
    below).
```

### 10. 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E) (insert; old lines 96-95, new lines 109-152)
Old:
```
(none)
```
New:
```

### Boundary as a sensitivity band (round 2; rule unchanged)

Methods and per-unit detail: `workflow/10_antigen_family/docs/r2_boundary_specificity_recall.md`. **The rule
(OAF floor 32 bits = ceil(L_OAF 31.8), margin > 10 bits; `r1_family_rule.tsv`) is unchanged, and all membership
tables are byte-identical to round 1**; every floor or margin variation below is a sensitivity analysis on stored
scores, not a new membership. Grid point (32, 10) reproduces the gene sets of all 19 proteomes exactly.

* **One edge sets the 31.8-bit level** (`r2_boundary_leave_one_unit_out.tsv`): H. taeniaeformis TTAC_0001142401
  3-93 -- human COL14A1 Q05707 536-621. The H. taeniaeformis unit is `unassigned` under the rule (OAF 41.1, generic
  31.7 bits, margin 9.4).
* **Leave-one-unit-out** over all 59 boundary units (edges >= 25 bits across the frozen component) and, exhaustively,
  all 3,731 possible separators: only the two ends of that edge change a join level. Without either, the first
  outside unit to join is M. corti MCU_013283 39-130 at 29.8 bits (via T. solium TsM_000383800 32-128), before any
  non-cestode unit (29.6 bits); the floor would be 30, and the component would hold 761-762 units including the
  6 M. corti candidate units. Successive removal (6 steps): non-cestode join 31.8, 29.6, 29.5, 28.5, 28.1, 28.1 bits;
  M. corti 29.8 from step 1 on. Under every fixed-point variant (component units without an OAF call removed, or only
  OAF-called units as bridges) the M. corti group joins first (`r2_boundary_leave_one_unit_out.tsv`).
* **Other linkage criteria** (bit scores, missing pair = 0; `r2_boundary_linkage.tsv`): average linkage gives one
  prototype cluster with 755 of the 756 frozen reference units plus the 6 M. corti candidate units and no
  non-cestode unit; complete linkage gives 7 prototype clusters covering 405 of the 756; MCL (inflation 1.4 / 2.0 /
  4.0) puts the M. lignano unit BOX15_Mlig008391g2 1336-1429 (and at 1.4 one human unit) into a prototype cluster,
  never an M. corti unit. Single linkage: all 16 prototypes are in one component free of non-taeniid units for
  every threshold in (31.8, 55.0] bits; 752 / 750 / 709 / 653 units at 35 / 40 / 50 / 55 bits.
* **Floor x margin grid** (OAF floors 25, 28, 30, 32, 35, 40, 45, 50 x margins 0, 5, 10, 15, 20 bits;
  `r2_boundary_floor_margin_grid.tsv`): Taenia OAF counts do not move with the margin at any floor and are
  constant for floors 25-35; at floors 40-50 they lose 0-2 genes per proteome (margin 10: T. multiceps 86 -> 84
  and T. crassiceps 19 -> 18 at 40; T. solium WBPS 42 -> 41 and GenBank 38 -> 37 at 45; T. asiatica 71 -> 70 at
  50; T. saginata 59 throughout). Over the full grid H. taeniaeformis has 25-38 OAF genes, E. granulosus 15-23,
  E. multilocularis 15-16. M. corti has 2 OAF genes (MCU_013283, MCU_000941) at floors 25 and 28 and none from 30;
  M. lignano 0-1; every other non-taeniid proteome 0.
* **Member robustness** (core band floors 28-40 x margins 5-15; `r2_boundary_member_robustness.tsv`): of the 371
  members of the 15 proteomes, 361 are OAF at every core point and 10 are boundary members (H. taeniaeformis 4,
  E. granulosus 4, T. multiceps 2, all `divergent_unnamed`); T. crassiceps 18 robust, 1 boundary (KAL5103846.1).
  All 11 boundary members are lost at floor 40 (2 also at 35, 1 also at margin 15); 5 of the 11 carry an integrity
  flag (all unit_truncated with a possible split or merged model, one also a fragment). Non-members that are OAF
  somewhere in the core band (`outside_gained`): M. corti 2 (MCU_013283, MCU_000941, only at floor 28), M. lignano 1 (BOX15_Mlig008391g2, floor
  28, margin 5), H. taeniaeformis 1 (TTAC_0001142401, the bridge gene, at margin 5).
* **Lower edge** (`r2_boundary_low_scoring_members.tsv`): 437 of 449 proteome OAF units score >= 40 bits (12 below
  40, 29 below 50) when the GenBank T. solium annotation is excluded; with both T. solium annotations 481 of 493
  (12 below 40, 30 below 50). Below 40 bits: H. taeniaeformis 6, E. granulosus 4, T. multiceps 2 units; below 50:
  H. taeniaeformis 16, E. granulosus 8, T. multiceps 2, T. solium WBPS 1, GenBank 1, T. asiatica 1,
  E. multilocularis 1. All 30 units below 50 bits are in `divergent_unnamed` genes; the lower edge is formed by
  fragments and divergent unnamed paralogues, not by the named types.
```

### 11. 3. Membership, counts and copy number (replace; old lines 188-188, new lines 245-246)
Old:
```
    only at 31.8 bits, the level at which human fibronectin and titin units join as well, and joins those
```
New:
```
    only at 31.8 bits, the level at which human fibronectin and titin units join as well (the level set by the
    single unassigned H. taeniaeformis bridging unit, §1), and joins those
```

### 12. 3. Membership, counts and copy number (insert; old lines 190-189, new lines 248-249)
Old:
```
(none)
```
New:
```
  * By predicted structure, oncA-like units are not closer to OAF units than to generic FnIII units (38 of 43
    confident units generic-like, 0 OAF-like; §8).
```

### 13. 5. Outside Taeniidae: searches, detection limit and what absence means (insert; old lines 401-400, new lines 461-477)
Old:
```
(none)
```
New:
```
* **Held-out specificity** (round 2; `r2_heldout_specificity.tsv`, `r2_heldout_specificity_units.tsv`; no unit
  in these sets is a member by construction; bounds are one-sided 95 % Clopper-Pearson):
  * (i) each non-cestode species (S. mansoni, S. mediterranea, M. lignano, human, pig) held out of the reference
    in turn, floor re-derived: 0 / 2,509 units called OAF (upper bound 0.12 %). Only removing human moves the
    floor (to 30 bits; the rebuilt component then contains the 6 M. corti candidate units); 0 / 803 human units
    are called even then.
  * (ii) 200 random half hold-outs of the non-cestode and H. microstoma / M. corti generic reference units: 0 calls
    in every split (floor re-derived at 30 bits in 111 splits, 32 in 89; no single bound, the splits overlap).
  * (iii) five outgroup gene sets never used to build the rule (C. teleta, L. gigantea, M. gigas, G. salaris,
    F. hepatica; frozen rule): 0 / 1,537 units (upper bound 0.19 %); highest OAF score 31.3 bits (M. gigas), a
    unit that scores higher against generic FnIII.
  * (iv) non-taeniid cestode proteomes under the frozen rule (H. microstoma, M. corti, H. diminuta in two
    annotations, H. nana): 0 / 1,265 units (upper bound 0.24 %). These are calls outside Taeniidae, an
    observation, not provably false calls.
  * The 2,194 non-cestode generic FnIII units of round 1 set the floor, so that none of them is called OAF holds
    by construction and is not a specificity estimate; the reversed and shuffled family units (0 called of 868
    each, `detection_limit.tsv`) are composition controls only.
```

### 14. 5. Outside Taeniidae: searches, detection limit and what absence means (delete; old lines 402-403, new lines 479-478)
Old:
```
  * False positives: 0 / 2,194 non-cestode generic FnIII units, 0 / 868 reversed and 0 / 868 shuffled family
    reference units called OAF.
```
New:
```
(removed)
```

### 15. 5. Outside Taeniidae: searches, detection limit and what absence means (replace; old lines 413-413, new lines 488-489)
Old:
```
* **Expected distance of an outgroup orthologue** (`divergence_reference_points.tsv`, `detection_limit.tsv`):
```
New:
```
* **Expected distance of an outgroup orthologue** (`divergence_reference_points.tsv`, `detection_limit.tsv`;
  recall with uncertainty from round 2: `r2_recall_statement.tsv`, `r2_recall_pairs.tsv`, `r2_recall_curve.tsv`):
```

### 16. 5. Outside Taeniidae: searches, detection limit and what absence means (replace; old lines 415-415, new lines 491-493)
Old:
```
    species pair (FnIII units, median of 20 pairs, IQR 4.96-9.26); the 18-kDa type 14.88 x (2 pairs only).
```
New:
```
    species pair (FnIII units, median of 20 pairs, IQR 4.96-9.26; 7 species pairs, range 2.39-18.61); the 18-kDa
    type 14.88 x (2 pairs only). The pooled median equals the Tso31 median because the two central pooled pairs
    are the two central Tso31 pairs ((6.463 + 6.480) / 2 = 6.471); it is not a copying error.
```

### 17. 5. Outside Taeniidae: searches, detection limit and what absence means (replace; old lines 418-425, new lines 496-519)
Old:
```
    the 50 % detection point; predicted recall 5.1 % (0.4-28.7 % over the IQR); by type 16K 8.8 %, EG95+oncB
    7.1 %, 45W_d2+Tso31 3.5 %, 18K 0. Taeniidae-Mesocestoididae: 2.99 substitutions per site, predicted recall
    11.1 %.
* **Conclusion.** No OAF gene or locus was detected outside Taeniidae in 12 non-taeniid proteomes/genomes. The
  search would recover only a small fraction of orthologues that diverged at the family's own rate, so the data
  do not distinguish absence from divergence beyond recognition; for the 18-kDa type they carry no information.
  What stands is that the recognisable family — the outgroup-free reference component — contains taeniid
  sequences only.
```
New:
```
    the 50 % detection point. Predicted recall: 5 % at the median rate, 95 % bootstrap interval 1-16 % (species
    pairs resampled as clusters, genome-wide distance bootstrapped, binomial simulation error); 0.4-29 % over the
    inter-quartile range of single-pair rates (not a confidence interval); 0-94 % (95 % prediction interval) for a
    homologue evolving like one randomly drawn within-genus pair, with recall >= 30 % in about a quarter of draws
    (`p_recall_ge_0_30` 0.25). So the searches would recover fewer than about 16 % at the median rate and fewer
    than about 30 % over the inter-quartile range of the rates; a homologue as slow as the slowest within-genus
    pairs would usually be found. By type-specific rate (point, 95 % bootstrap interval): 16K 9 % (1-34 %),
    EG95 (within Echinococcus, one species pair) 7 % (0-18 %), Tso31 3 % (0-30 %), 18K 0 % (2 pairs).
    Taeniidae-Mesocestoididae: 2.99 substitutions per site, predicted recall 11 % (95 % bootstrap interval 4-29 %).
  * Assumptions: (1) orthology within the named types (reciprocal-best-hit sets; positional orthology not
    tested); (2) a constant relative rate extrapolated from within-genus pairs at genome-wide distances of
    0.02-0.12 to 0.52 substitutions per site (4.3- to 26-fold; 3.2- to 3.5-fold relative to the
    Taenia-Echinococcus split at 0.150-0.164); (3) LG + G4 with alpha fixed at 1, site rate categories assigned at
    random, indels at 0.03 per site per unit t (`34_simulate_divergence.py`); (4) rate ratios taken at
    genome-wide distances as low as 0.02 (T. asiatica - T. multiceps). The simulation may be pessimistic because
    real units keep conserved core positions: frozen-rule leave-one-genus-out recall of held-out family units
    is 0.97 for Echinococcus and Hydatigera and 0.82 for Taenia (incl. oncA-like units; named OAF types
    0.875-1.000) at a genome-wide Taenia-Echinococcus distance of 0.150-0.164 (`detection_limit.tsv`, above).
* **Conclusion.** No OAF gene or locus was called outside Taeniidae in 12 non-taeniid species. The searches
  would recover about 5 % (95 % bootstrap interval 1-16 %) of orthologues diverged at the family's median rate
  to the Taeniidae-Hymenolepididae split, so the data do not distinguish absence from divergence beyond
  recognition; for the 18-kDa type they carry no information. The frozen reference component contains taeniid
  units only, but its edge is a band (§1), and membership of the M. corti group is undecided by sequence and by
  predicted structure (below; §8).
```

### 18. 5. Outside Taeniidae: searches, detection limit and what absence means (replace; old lines 432-433, new lines 526-534)
Old:
```
    through homologues and HMM-HMM comparison rank generic FnIII at or above the OAF for this group; its
    relation to the OAF is unresolved by sequence (a structure comparison is planned).
```
New:
```
    through homologues and HMM-HMM comparison rank generic FnIII at or above the OAF for this group.
    **Membership of the group is undecided by sequence and by predicted structure.** By sequence
    (`r2_boundary_mcorti_candidates.tsv`, status `undecided_by_sequence`): MCU_013283 (29.3 bits, margin 12.2) and
    MCU_000941 (28.4, margin 10.6) pass the margin and miss the 32-bit floor; MCU_005641 (14.3 bits, no other
    hit) passes the margin only for lack of a competing class, and the other three fail both; the group joins
    the prototypes at 29.8 bits once the bridging H. taeniaeformis unit is removed, falls inside the prototype
    cluster under average linkage but not under MCL (§1). By predicted structure (§8;
    `results/structure/verdict.tsv`): 5 of the 6 units have a confident model, none OAF-like and none
    generic-like (Delta -0.029 to +0.023), so undecided by structure.
```

### 19. 8. Predicted-structure test (module 15; details and file list: `results/structure/SUMMARY.md`) (insert; old lines 546-545, new lines 647-672)
Old:
```
(none)
```
New:
```
## 8. Predicted-structure test (module 15; details and file list: `results/structure/SUMMARY.md`)

* **Question and rule fixed before any prediction** (`workflow/15_structure/DECISION_RULE.md`, sha256 unchanged;
  departures in `workflow/15_structure/DEVIATIONS.md`, none changes a verdict): are the six M. corti candidate
  units (§5), and the oncA-like units, closer by predicted structure to OAF units than to generic FnIII units? All
  FnIII domains share one fold, so the test is relative, as in the sequence rule: Delta = mean of the 5 best
  TM-scores to OAF reference units minus the same to generic FnIII reference units.
* **Models:** ESMFold v1, 306 unit models in one GPU burst of 138 s. Confident (pLDDT >= 70): OAF 73 / 100,
  generic FnIII 92 / 100, oncA-like 43 / 50, M. corti candidates 5 / 6, context 35 / 50
  (`results/structure/plddt_filter_counts.tsv`). ESMFold vs AlphaFold DB v6: median TM 0.848 over 18 pairs
  (adequate; `results/structure/calibration.tsv`).
* **Calibration:** AUC 1.000 (36 held-out OAF vs 47 held-out generic units); leave-one-type-out AUC 1.000
  (28 units); t_hi = 0.078, t_lo = -0.0731 (`results/structure/calibration.tsv`).
* **M. corti group: undecided by structure.** The 5 confident candidate units have Delta -0.029 to +0.023, above
  46 of the 47 held-out generic units and below every OAF positive (minimum 0.0505): 0 OAF-like, 0 generic-like,
  5 undecided, 1 without a confident model (`results/structure/verdict.tsv`, `candidate_units.tsv`). With §5:
  **undecided by sequence and by predicted structure**.
* **oncA-like units are not closer to OAF than to generic FnIII:** 38 of 43 confident units generic-like (Wilson
  95 % 75.5-94.9 %), 0 OAF-like (`results/structure/verdict.tsv`).
* Context (counts only): the OAF unit of TsM_000955400 is OAF-like; 16 of 17 confident mixed-architecture OAF
  units are OAF-like; the 3 other units of the candidate genes are generic-like.
* **Limits:** single-sequence models; one shared fold, so the differences are small and relative; the
  calibration positives are closer in sequence to the reference than the candidates, so AUC 1.000 overstates
  the power at the candidates' distance; leave-one-type-out rests mostly on the 45W types (18 of 28 units). The
  verdict changes no membership table.

```

### 20. What the data support (replace; old lines 548-550, new lines 675-681)
Old:
```
1. **A discrete taeniid FnIII unit family.** In a clustering that does not use family labels, the named OAF
   types join each other at 55-81 bits and everything else only at 31.8 bits; the outgroup-free OAF component
   contains taeniid units only (§1).
```
New:
```
1. **A discrete FnIII unit family, found in every taeniid gene set examined, with a boundary band.** In a
   clustering that does not use family labels, the named OAF types join each other at 55-81 bits; OAF units form
   one single-linkage cluster without non-taeniid units at every threshold in (31.8, 55.0] bits; generic FnIII
   domains and a group of small M. corti proteins approach the family at 28-32 bits (the 31.8-bit level is set by
   one H. taeniaeformis unit that the rule leaves unassigned). Taenia counts do not move with the floor (25-35
   bits) or the margin (0-20 bits); 361 of 371 members are OAF throughout floors 28-40 x margins 5-15; 437 of 449
   proteome OAF units score >= 40 bits (§1).
```

### 21. What the data support (replace; old lines 567-568, new lines 698-702)
Old:
```
6. **The rule is specific and, near known members, sensitive:** no false positives among 2,194 generic and
   1,736 reversed or shuffled units; 50 % recall down to ~37 % identity (§5).
```
New:
```
6. **The rule calls no held-out non-member and is sensitive near known members:** 0 / 2,509 units of non-cestode
   species each held out of the floor derivation (one-sided 95 % upper bound 0.12 %), 0 calls in 200 random half
   hold-outs, 0 / 1,537 units of five outgroup gene sets never used (0.19 %); 0 / 1,265 units of non-taeniid
   cestode proteomes (0.24 %; calls outside Taeniidae, not provably false calls); 50 % recall down to ~37 %
   identity (§5).
```

### 22. What the data do NOT allow one to claim (replace; old lines 579-579, new lines 713-717)
Old:
```
  diverged at the family's own rate would be found with ~5 % probability (§5).
```
New:
```
  diverged at the family's median rate to the Taeniidae-Hymenolepididae split would be found with a predicted
  probability of 5 % (95 % bootstrap interval 1-16 %; 0.4-29 % over the inter-quartile range of rates; 0-94 % for
  a single homologue), under four stated assumptions (§5).
* **That the OAF is "taeniid-specific" or "of the Taeniidae" as a statement of absence.** Membership of the
  M. corti group is undecided by sequence and by predicted structure (§5, §8).
```

### 23. What the data do NOT allow one to claim (replace; old lines 581-581, new lines 719-721)
Old:
```
* **That the OAF and oncA-like groups form one super-family**, or that they are unrelated (§3).
```
New:
```
* **That the OAF and oncA-like groups form one super-family**, or that they are unrelated (§3). By predicted
  structure, oncA-like units are not closer to OAF units than to generic FnIII units (38 of 43 confident units
  generic-like, 0 OAF-like; §8).
```

### 24. Failed or substituted steps (replace; old lines 653-653, new lines 793-793)
Old:
```
* **Not done:** structure comparison of the M. corti candidates; haplotig / read-depth tests in T. hydatigena
```
New:
```
* **Not done:** haplotig / read-depth tests in T. hydatigena
```

### 25. Failed or substituted steps (insert; old lines 674-673, new lines 814-827)
Old:
```
(none)
```
New:
```
* **Round 2, boundary / specificity / recall** (scripts 50-54; `workflow/10_antigen_family/docs/r2_boundary_specificity_recall.md`):
  * run in env `adhesome` (the brief named `adhesome-antigen`, which has no HMMER, MMseqs2 or pandas);
  * held-out specificity re-labels and re-reads the production phmmer tables of every unit against all
    reference units instead of the brief's edge-derived shortcut (it reproduces 3,039 / 3,039 production calls
    of the 7 non-taeniid proteomes); the five outgroup gene sets were run through the production detectors, the
    MMseqs2 homology sweep (run, not skipped) and the frozen classifier (53);
  * not done: resampling of the family distance of each orthologue pair, calibration of the simulator against
    real pairs (ruled out), re-testing of pair orthology, a single upper bound across the 200 random splits
    (they overlap); the outgroup gene sets have no signal-peptide column.
* **Round 2, structure (module 15):** departures from the pre-registered rule are listed in
  `workflow/15_structure/DEVIATIONS.md` (17 entries, none changes a verdict), among them: ESMFold run through the
  `transformers` port with the language-model trunk in fp16 (GPU memory cap); AlphaFold DB files fetched with a
  generic browser user agent because AFDB refuses curl-style agents; 12 H. microstoma interval genes instead of
  up to 60 (all that pass the filter).
```

### 26. For other analyses (hand-over) (replace; old lines 684-685, new lines 838-840)
Old:
```
| presence/absence outside Taeniidae | `absence_statement_by_species.tsv` | with detection limit and predicted recall per species |
| detection limit | `detection_limit.tsv`, rows `rule = frozen_rule_r1_family_rule` | other rows are the raw-HMM calibration |
```
New:
```
| presence/absence outside Taeniidae | `absence_statement_by_species.tsv` | with detection limit and predicted recall per species (round-1 point values; quote recall from `r2_recall_statement.tsv` with its interval) |
| detection limit | `detection_limit.tsv`, rows `rule = frozen_rule_r1_family_rule` | other rows are the raw-HMM calibration; held-out specificity in `r2_heldout_specificity.tsv` |
| round-2 numbers | `r2_key_numbers.tsv` | name, value, definition, source table of every round-2 number quoted here and in `results/structure/SUMMARY.md` |
```

### 27. Files (insert; old lines 733-732, new lines 888-905)
Old:
```
(none)
```
New:
```
* **Round 2, boundary band** (methods: `workflow/10_antigen_family/docs/r2_boundary_specificity_recall.md`):
  * `r2_boundary_leave_one_unit_out.tsv` - join levels, leave-one-unit-out, successive removal and fixed-point
    variants (one row per analysis);
  * `r2_boundary_linkage.tsv` - single / average / complete linkage, MCL and normalised UPGMA partitions against
    the frozen 756-unit class;
  * `r2_boundary_floor_margin_grid.tsv` - OAF genes and units per proteome at every floor x margin grid point;
  * `r2_boundary_member_robustness.tsv` - per gene OAF anywhere in the grid: grid points called, robustness
    class, integrity flags;
  * `r2_boundary_low_scoring_members.tsv` - OAF units below 40 / 50 bits per species and per unit;
  * `r2_boundary_mcorti_candidates.tsv` - every unit of the six M. corti candidate genes with scores and status.
* **Round 2, specificity and recall:**
  * `r2_heldout_specificity.tsv` - per held-out set: units, calls, upper bounds, re-derived floor, best scores;
  * `r2_heldout_specificity_units.tsv` - held-out units with a best OAF score >= 20 bits;
  * `r2_recall_statement.tsv` - predicted recall per split, rate basis and level, with each interval and its kind;
  * `r2_recall_pairs.tsv` - orthologue pairs with recomputed rate ratios and the bases they enter;
  * `r2_recall_curve.tsv` - frozen-rule simulated recall per type and distance, isotonic and logistic fits.
* **Round 2, key numbers:** `r2_key_numbers.tsv` (name, value, definition, source_file).
* **Predicted structure (module 15):** `results/structure/` (summary and file list: `results/structure/SUMMARY.md`).
```


# Round 2, second pass: synteny and phylogeny (2026-12-12)

Edits of the sections left untouched above (headline rows "Synteny groups shared across genera" and "Stable clades
of the 7-run tree matrix"; §6; §7; items 7 and 8 of "What the data support"; the synteny / phylogeny / positional
bullets of "What the data do NOT allow one to claim"), plus the §5 Conclusion, "Failed or substituted steps", the
hand-over table and "Files". Source: `docs/r2_synteny_phylogeny.md` (sections 4-8) and its tables
`r2_synteny_*.tsv`, `r2_phylogeny_*.tsv`, `figH_positional_absence.*`; referee points S1-28, S1-11, S1-12
(`reviews/round2/triage/triage_final.tsv`). Every number was re-read from the table it names; the keys were appended
to `results/antigen_family/r2_key_numbers.tsv` (231 rows, one value per row). Superseded statements were removed, not
kept beside the new ones; "monophyletic in 4 of 7" / "the OAF as a whole versus the context units (4 of 7)" no
longer appears (the fact is kept only as the foreign tips of the sentence that the tree does not resolve the
position of the family among FnIII domains). Everything outside the edited blocks is byte-identical to the file as
left by the first pass. The twelve replacements of `docs/r2_synteny_phylogeny.md` §6 were checked against the tables
and applied; departures from their wording: (1) headline synteny row also names the evidence classes and adds the
H. microstoma clause; (8) the clade-E text keeps the tip count ("26 tips of unnamed OAF units") and names the
Echinococcus groups (SG077 block-edge only, SG078 projection only); (9) the 45W d2 clade is stated as "the d2
reference clade includes the four Tso31 second units; the 45W second units alone form a stable clade (35 tips)",
because S001 holds 33 of the 37 reference anchor tips (the 33 45W d2 tips) plus 2 further 45W-labelled units.

## Consequences for checks and lint (second pass)

* `workflow/10_antigen_family/tests/check_summary_numbers.py` updated: 270 checks, 0 failing (previously 184 checks,
  8 failing after the first pass, 13 after this pass before the update).
* `workflow/11_integration/summary_number_claims.tsv` (read-only here): C097 (`coordinates, (\d+) contain OAF loci of
  >= 2 genera`, key `synteny_groups_OAF_in_ge2_genera_positional`) no longer matches; new sentence "of 149 groups
  placed on T. multiceps coordinates, 2 carry OAF loci at a positionally supported site (evidence reference /
  strong / moderate) in two genera"; proposed regex `coordinates, (\d+) carry OAF loci at a positionally supported
  site`, same key, whose value in `results/integrated/key_numbers.tsv` must become 2 (it is 3 there, computed from
  all rows of `synteny_groups.tsv`). C092, C094, C096 (first pass) still do not match; the other 52 claims match
  with unchanged values.

## Changes (second pass)

### S1. Headline numbers, row "Synteny groups shared across genera" (replace; old lines 30-30 of the first-pass file, new lines 30-30)
Old:
```
| Synteny groups shared across genera | of 149 groups placed on T. multiceps coordinates, 3 contain OAF loci of >= 2 genera (45W/Tso31 array, Taenia + Hydatigera, weak; an unnamed OAF array, Taenia + Echinococcus, 12-14 anchors; the T. multiceps solitary-18K region, Taenia + Echinococcus, Hydatigera weak) and 1 contains oncA-like loci of 2 genera (`synteny_groups.tsv`) |
```
New:
```
| Synteny groups shared across genera | of 149 groups placed on T. multiceps coordinates, 2 carry OAF loci at a positionally supported site (evidence reference / strong / moderate) in two genera, Taenia + Echinococcus (an unnamed OAF array, 12-14 anchors; the T. multiceps solitary-18K region, 14 anchors, E. granulosus only); no group has positional evidence in Hydatigera; the 45W/Tso31 array is shared among Taenia species (T. multiceps, T. saginata, T. solium); 1 group carries oncA-like loci in Taenia and E. granulosus. At these three positions the bracketed H. microstoma interval (10-15 anchors, 140-604 kb) contains no family locus and no gene with an FnIII-like signal (`r2_synteny_groups_positional.tsv`, `r2_synteny_positional_absence.tsv`) |
```

### S2. Headline numbers, row "Stable clades of the 7-run tree matrix" (replace; old lines 31-31 of the first-pass file, new lines 31-31)
Old:
```
| Stable clades of the 7-run tree matrix | 16-kDa orthogroup; clade E (26 tips of Echinococcus, Hydatigera and Taenia; not the EG95/EM95 vaccine genes); a T. solium-only clade of partial models. 18-kDa and oncB clades recovered in every run below the support threshold; 45W/Tso31 not recovered in every run; backbone unresolved (`phylogeny_r1_clade_stability.tsv`) |
```
New:
```
| Stable clades of the 7-run tree matrix | 152 of 932 splits stable (140 OAF-only: 33 one species, 98 >= 2 Taenia species only, 3 Taenia + Hydatigera, 2 Taenia + Echinococcus + Hydatigera, 4 E. granulosus + E. multilocularis only); no stable clade unites members of two genera that lie in one synteny group. Stable named-type clades: 16-kDa, 45W second units, Tso31 first and second units; 18-kDa recovered in 7 of 7 runs (minimum UFBoot 92, below the pre-set criterion); EG95/EM95 in no stable clade; clade E (26 tips of Echinococcus, Hydatigera and Taenia) contains neither EG95 nor EM95. Position of the family among FnIII domains unresolved (`r2_phylogeny_stable_bipartitions.tsv`, `r2_phylogeny_stable_bipartition_counts.tsv`, `r2_phylogeny_reference_clade_checks.tsv`) |
```

### S3. §5, Conclusion (replace; old lines 516-517 of the first-pass file, new lines 516-522)
Old:
```
  to the Taeniidae-Hymenolepididae split, so the data do not distinguish absence from divergence beyond
  recognition; for the 18-kDa type they carry no information. The frozen reference component contains taeniid
```
New:
```
  to the Taeniidae-Hymenolepididae split, so the data do not distinguish absence from divergence beyond
  recognition; for the 18-kDa type they carry no information. Independent of sequence recall, at the three array
  positions tested - two shared by Taenia and Echinococcus (SG023, SG129) and the 45W/Tso31 array shared among
  Taenia species (SG001) - the bracketed H. microstoma interval (10-15 anchors; 140-604 kb; 13-60 genes) contains
  no family locus, no gene with an FnIII-like signal and no six-frame hit above 11.1 bits: positional evidence for
  absence at these three positions; a dispersed, diverged homologue cannot be excluded (§6;
  `r2_synteny_positional_absence.tsv`). The frozen reference component contains taeniid
```

### S4. §6, 45W/Tso31 bullet (replace; old lines 558-558 of the first-pass file, new lines 563-565)
Old:
```
unnamed OAF locus, 3 anchors); T. asiatica and H. taeniaeformis join only through 2 shared anchors. The
```
New:
```
unnamed OAF locus, 3 anchors); T. asiatica and H. taeniaeformis join only through 2 shared anchors (inherited;
    no positional evidence outside Taenia: the array is shared among T. multiceps, T. saginata and T. solium;
    `r2_synteny_groups_positional.tsv`). The
```

### S5. §6, SG129 bullet (replace; old lines 572-573 of the first-pass file, new lines 579-582)
Old:
```
    elsewhere (E. granulosus chr7 and E. multilocularis scaffold_07, groups SG077/SG078;
    `synteny_type_positions.tsv`).
```
New:
```
    elsewhere (E. granulosus chr7 and E. multilocularis scaffold_07, groups SG077/SG078;
    `synteny_type_positions.tsv`). The H. taeniaeformis row of SG129 is inherited (2 anchors); the bracketed
    E. multilocularis interval (scaffold_08, 141 kb, 18 anchors) contains no family locus (two genes with a Pfam fn3
    domain), so the Echinococcus evidence at SG129 is E. granulosus only (`r2_synteny_positional_absence.tsv`).
```

### S6. §6, cross-genus count (replace; old lines 574-575 of the first-pass file, new lines 583-588)
Old:
```
  * Groups with OAF loci in >= 2 genera: 3 (SG001, SG023, SG129); with oncA-like loci in >= 2 genera: 1 (SG118,
    T. multiceps LG5 4.39-4.74 Mb, Taenia + E. granulosus, 16 shared anchors); both: 0 (`synteny_groups.tsv`).
```
New:
```
  * Groups with OAF loci at positional rows (evidence reference / strong / moderate) of >= 2 genera: 2 (SG023,
    SG129; Taenia + Echinococcus); counted over all rows 3 (SG001 adds H. taeniaeformis, inherited, 2 anchors). No
    group has a positional Hydatigera row (3 of 149 groups have a Hydatigera row at all: SG001 and SG129 inherited,
    SG049 projection only). With oncA-like loci at positional rows of >= 2 genera: 1 (SG118, T. multiceps LG5
    4.39-4.74 Mb, Taenia + E. granulosus, 16 shared anchors), unchanged under the strict rule; both: 0
    (`r2_synteny_groups_positional.tsv`, `synteny_groups.tsv`).
```

### S7. §6, Outgroup intervals (replace; old lines 592-595 of the first-pass file, new lines 605-611)
Old:
```
* **Outgroup intervals** (`synteny_outgroup_intervals.tsv`, `synteny_outgroup_fn3_genes.tsv`): an interval was found
  for 140 of the 149 groups in H. microstoma (63 bracketed by anchors) and for 15 in M. corti (10 bracketed; 130
  predicted beyond a scaffold end). No interval contains a candidate (small secreted gene with an FnIII-like
  signal); 16 H. microstoma intervals have a six-frame hit >= 10 bits. The nearest non-candidates are
```
New:
```
* **Outgroup intervals** (`synteny_outgroup_intervals.tsv`, `synteny_outgroup_fn3_genes.tsv`,
  `r2_synteny_outgroup_summary.tsv`): an interval was found for 140 of the 149 groups in H. microstoma (63 bracketed
  group rows = 27 distinct intervals) and for 15 in M. corti (10 bracketed = 5 distinct intervals, all without
  signal-peptide gene, FnIII-like gene, family locus or hit; 130 predicted beyond a scaffold end). No interval
  contains a candidate (small secreted gene with an FnIII-like signal) or a family locus of any class; 16
  H. microstoma group intervals have a six-frame hit >= 10 bits (bracketed: 12 group rows = 4 distinct intervals,
  maximum 22.1 bits). The nearest non-candidates are
```

### S8. §6, new subsection "Positional evidence for absence in H. microstoma (round 2)" (replace; old lines 599-601 of the first-pass file, new lines 615-657)
Old:
```
  map to positions without a family array (MCU_005639, MCU_005641); MCU_000941 maps within 200 kb of SG129 on
  3 one-sided anchors.

```
New:
```
  map to positions without a family array (MCU_005639, MCU_005641); MCU_000941 maps within 200 kb of SG129 on
  3 one-sided anchors.

### Positional evidence for absence in H. microstoma (round 2)

Methods and per-gene detail: `workflow/10_antigen_family/docs/r2_synteny_phylogeny.md`. Every interval was
re-derived from the anchors and the raw WBPS19 GFF3 and agrees with `synteny_outgroup_intervals.tsv` (10 / 10
intervals, 7 / 7 gene lists) (`r2_synteny_positional_absence.tsv`, `r2_synteny_interval_genes.tsv`, Fig. H).

* **Three array positions tested:** SG023 and SG129 (OAF loci at positional rows in Taenia and Echinococcus) and
  SG001 (the 45W/Tso31 array, positional in T. multiceps, T. saginata and T. solium only). The bracketed
  H. microstoma interval at each:

  | position | H. microstoma interval | length | anchors (left + right) | genes | genes with an FnIII-like signal | family loci of any class | best interval six-frame hit | Pfam-less genes <= 250 aa: predicted / pLDDT >= 70 |
  |---|---|---|---|---|---|---|---|---|
  | SG001 | HMN_02_pilon:7,081,768-7,685,618 | 604 kb | 15 (9 + 6) | 60 | 0 | 0 | none | 10 / 0 |
  | SG023 | HMN_04_pilon:24,241,219-24,381,344 | 140 kb | 12 (9 + 3) | 13 | 0 | 0 | none | 0 / 0 |
  | SG129 | HMN_01_pilon:1,729,952-2,081,668 | 352 kb | 10 (2 + 8) | 30 | 0 | 0 | 11.1 bits (OAFhtA, E = 6.1, intergenic) | 2 / 0 |

  FnIII-like signal = a unit of `fn3_units.tsv`, a Pfam fn3 or E-set (CL0159) domain, or an overlapping six-frame /
  ORF hit >= 10 bits. No interval contains a candidate, a genome-wide ORF hit or a gene named in any family or
  candidate table. Signal-peptide genes: SG001 2 (HmN_003018230, 196 aa, Pfam E1_DerP2_DerF2; HmN_001020800,
  277 aa, no Pfam domain), SG023 and SG129 0.
* **Structure excludes nothing:** the 12 interval genes without a Pfam domain and <= 250 aa are the 12
  `context_hmic_interval` models of module 15; none has mean pLDDT >= 70 (33.6-68.1)
  (`results/structure/plddt_filter_counts.tsv`, `r2_synteny_interval_genes.tsv`).
* **Echinococcus at SG001** (T. multiceps array tmul:A001): the E. granulosus (101 kb, 16 anchors, 6 genes) and
  E. multilocularis (111 kb, 16 anchors, 5 genes) intervals contain no FnIII-like gene, no family locus and no ORF
  or six-frame hit.
* **All groups with positional OAF evidence** (`r2_synteny_outgroup_summary.tsv`): of the 64 groups with positional
  OAF evidence in >= 1 genus, 34 have a bracketed H. microstoma interval (14 distinct intervals); none contains a
  candidate or a family locus; 3 distinct intervals (11 group rows) contain a six-frame hit of 11.1-22.1 bits, two
  of them inside large multi-exon genes without a signal peptide (HmN_000522900, 584 aa; HmN_000202500, 738 aa).
* **M. corti:** the three positions fall beyond scaffold ends (no interval). Of the six sub-threshold M. corti genes
  (§5), three lie on scaffolds without anchor genes (MCU_013283, MCU_013220, MCU_014664) and three map to other
  positions (MCU_005639 and MCU_005641 to T. multiceps LG7 by 1 anchor and E. granulosus chr8 by 3, no family array
  within 200 kb; MCU_000941, weakly, next to SG129 by 3 one-sided anchors); none lies on a scaffold with an M. corti
  synteny interval (`r2_synteny_mcorti_gene_positions.tsv`).
* **Reading:** at three positions where the family has arrays in Taenia (at two of them also in Echinococcus), the
  bracketed H. microstoma interval contains no family locus, no gene with an FnIII-like signal and no six-frame hit
  above 11.1 bits. This is positional evidence for absence at these three positions; a dispersed, diverged
  homologue elsewhere in the genome cannot be excluded. H. diminuta was not tested positionally.

```

### S9. §7, reference clades: Stable (replace; old lines 624-627 of the first-pass file, new lines 680-684)
Old:
```
  * **Stable:** the 16-kDa orthogroup (7 tips); **clade E** (the round-0 "EG95-type" clade; 26 tips of
    E. granulosus, E. multilocularis, H. taeniaeformis and four Taenia species incl. T. solium L064, L076, L077,
    L122; all unnamed). Clade E does **not** contain the EG95/EM95 vaccine genes, and its Taenia and Echinococcus
    members are not syntenic (§6). The T. solium-only clade of partial models (6 tips standing for 15 loci of the
```
New:
```
  * **Stable:** the 16-kDa orthogroup (7 tips); **clade E** (26 tips of unnamed OAF units of E. granulosus,
    E. multilocularis, H. taeniaeformis and four Taenia species incl. T. solium L064, L076, L077, L122). Clade E
    contains neither EG95 nor EM95, and its Taenia and Echinococcus members lie at different genomic positions
    (T. multiceps SG129; Echinococcus SG077 / SG078, placed only by block-edge co-linearity or projection; §6,
    `r2_phylogeny_stable_bipartitions.tsv`). The T. solium-only clade of partial models (6 tips standing for 15 loci of the
```

### S10. §7, reference clades: below the threshold (replace; old lines 631-631 of the first-pass file, new lines 688-690)
Old:
```
    UFBoot 92), the oncB clade (min 63.8 / 78), the 45W/Tso31 second-unit (d2) clade (min 17.5 / 31).
```
New:
```
    UFBoot 92), the oncB clade (min 63.8 / 78), the 45W/Tso31 second-unit (d2) clade (min 17.5 / 31). The d2
    reference clade includes the four Tso31 second units; the 45W second units alone form a stable clade (35 tips,
    min 98.0 / 99), and the Tso31 first and second units each form a stable clade (below).
```

### S11. §7, reference clades: not recovered in every run (replace; old lines 632-634 of the first-pass file, new lines 691-698)
Old:
```
  * **Not recovered in every run:** the 45W/Tso31 two-domain clade (5 of 7), its first-unit (d1) clade (5 of 7),
    Tso31 (5 of 7), the EG95/EM95 vaccine-gene clade (6 of 7), the OAF as a whole versus the context units
    (4 of 7), the oncA N/C and middle-unit subclasses (5 of 7 each).
```
New:
```
  * **Not recovered in every run:** the 45W/Tso31 two-domain clade (5 of 7), its first-unit (d1) clade (5 of 7),
    Tso31 (5 of 7), the EG95/EM95 vaccine-gene clade (6 of 7), the oncA N/C and middle-unit subclasses (5 of 7
    each).
  * **The tree does not resolve the position of the family among FnIII domains:** in three runs the smallest group
    containing all 405 OAF tips also contains context units - 2 in FAMSA gappyout and in FAMSA gt50 (the oncA-like
    units of two OAF + oncA proteins, T. asiatica TASs00209g09139 158-224 and T. multiceps Tm4G010476 335-397) and
    27 in MUSCLE gt50 (25 oncA-like units and 2 human titin (TTN) FnIII units)
    (`r2_phylogeny_reference_clade_checks.tsv`).
```

### S12. §7, new subsection "Stable bipartitions by composition (round 2)" (replace; old lines 644-646 of the first-pass file, new lines 708-747)
Old:
```
  and generic units). No statement is made about the order or timing of duplications, about "independent
  expansion" in any species, or about orthology between named types.

```
New:
```
  and generic units). No statement is made about the order or timing of duplications, about "independent
  expansion" in any species, or about orthology between named types.

### Stable bipartitions by composition (round 2)

Methods: `workflow/10_antigen_family/docs/r2_synteny_phylogeny.md`. All splits were re-derived from the seven tree
files (932 distinct, 152 stable, identical to `phylogeny_r1_splits.tsv`); stable = recovered in all 7 runs with
SH-aLRT >= 80 and UFBoot >= 95 in every run (pre-set rule, unchanged) (`r2_phylogeny_stable_bipartitions.tsv`,
`r2_phylogeny_stable_bipartition_counts.tsv`).

* 152 stable splits (56 with >= 4 tips; 72 not nested in another stable split): 140 contain OAF units only, 10
  oncA-like units only, 2 human generic units only; none mixes roles.

  | composition of the 140 OAF-only stable splits | all | >= 4 tips | not nested |
  |---|---|---|---|
  | one species | 33 (T. solium 16, H. taeniaeformis 12, E. granulosus 4, E. multilocularis 1) | 6 | 17 |
  | >= 2 Taenia species, no other genus | 98 | 42 | 36 |
  | Taenia + Hydatigera | 3 | 3 | 3 |
  | Taenia + Echinococcus (without Hydatigera) | 0 | 0 | 0 |
  | Taenia + Echinococcus + Hydatigera | 2 | 2 | 2 |
  | E. granulosus + E. multilocularis only | 4 | 1 | 2 |
  | total | 140 | 54 | 60 |

* **Cross-genus stable clades** (5: S004 = clade E, 26 tips; S005, 21 tips; S014, S028, S029, Taenia + Hydatigera,
  9 / 5 / 5 tips): in none do members of two genera lie in the same synteny group. Hydatigera members are all
  unplaced (untestable); in clade E the Taenia members are in SG129 (T. multiceps) and the Echinococcus members in
  SG077 (block-edge only) / SG078 (projection only); in S005 Taenia SG103 vs E. multilocularis SG100 (projection
  only). Conversely, the Echinococcus loci of the two positional cross-genus synteny groups (SG023, SG129) are in no
  cross-genus stable clade.
* **Named-type subfamilies supported by stable clades:** the 16-kDa type (S017: all 7 16-kDa tips, 13 genes/loci,
  five Taenia species; min SH-aLRT 99.7 / UFBoot 99), the second units of the 45W type (S001: 35 tips incl. To45W,
  TSA-9, TSO45-1A and TSO45-4B; min 98.0 / 99), the first units of Tso31 (S037: 5 tips, four Taenia species;
  99.9 / 100) and the second units of Tso31 (S049: 4 tips, four Taenia species; 100.0 / 100). Not supported: the
  18-kDa type (recovered in 7 of 7 runs, minimum UFBoot 92, below the pre-set criterion; the only stable split with
  18K tips is a 2-tip pair, T. multiceps + T. pisiformis), the 45W first units (only part of them, 11 tips, form a
  stable clade), EG95/EM95 (no stable split contains any of the 5 EG95/EM95 tips) and oncB (S096: the published oncB
  and one H. taeniaeformis unit, one species). Clade E carries no named type.
* oncA-like-only stable splits: 9 within Taenia, 1 of one species; 8 of the 10 contain tips that stand for units of
  several species (context thinning at 60 %), so their composition partly reflects the thinning.

```

### S13. What the data support, item 7 (replace; old lines 703-706 of the first-pass file, new lines 804-809)
Old:
```
7. **Some OAF arrays predate the Taenia-Echinococcus split.** An array of unnamed OAF genes sits at one
   anchor-defined position in Taenia and Echinococcus (12-14 shared anchors, conserved order), and the 45W/Tso31
   array at one position in T. multiceps and T. saginata; the corresponding H. microstoma intervals contain no
   family locus (§6).
```
New:
```
7. **Some OAF arrays predate the Taenia-Echinococcus split.** Two OAF arrays (SG023, SG129) each sit at one
   anchor-defined position in Taenia and Echinococcus (12-14 shared anchors, conserved order), so part of the arrays
   predates the split of the two genera; the 45W/Tso31 array is shared among T. multiceps, T. saginata and
   T. solium. At these three positions the bracketed H. microstoma interval (10-15 anchors, 140-604 kb) has no family
   locus, no FnIII-like gene and no six-frame hit above 11.1 bits: positional evidence for absence at these
   positions (a dispersed, diverged homologue cannot be excluded). No positional evidence for Hydatigera (§6).
```

### S14. What the data support, item 8 (replace; old lines 707-708 of the first-pass file, new lines 810-813)
Old:
```
8. **Three stable clades** in a 7-run tree matrix: the 16-kDa orthogroup, clade E (Echinococcus, Hydatigera and
   Taenia units) and a T. solium-only clade of partial models (§7).
```
New:
```
8. **Stable bipartitions of a 7-run tree matrix:** 152 of 932 splits are stable (140 OAF-only): 98 span >= 2 Taenia
   species only, 5 span genera (3 Taenia + Hydatigera, 2 with all three genera), 33 are species-specific, 4 contain
   the two Echinococcus species only; stable named-type clades: 16-kDa, 45W second units, Tso31 first and second
   units (§7).
```

### S15. What the data do NOT allow, relationships / duplications bullet (replace; old lines 741-743 of the first-pass file, new lines 846-849)
Old:
```
  type in any species.** The backbone of the tree is unresolved, the 45W/Tso31 clade and its d1 subclade are not
  recovered in every run, and the alignment (91-101 columns) is short and saturated (§7). Species-restricted
  stable clades are not evidence of expansion.
```
New:
```
  type in any species.** The backbone of the tree is unresolved, the tree does not resolve the position of the
  family among FnIII domains, the 45W/Tso31 clade and its d1 subclade are not recovered in every run, and the
  alignment (91-101 columns) is short and saturated (§7). Species-restricted stable clades are not evidence of
  expansion.
```

### S16. What the data do NOT allow, positional orthology bullet (+ two new bullets) (replace; old lines 747-748 of the first-pass file, new lines 853-860)
Old:
```
  the E. granulosus EG95 array: the former have no anchors, the EG95 array lies in an anchor-free block (§6). Clade E is not "the EG95 type": it does not
  contain the vaccine genes, and its Taenia and Echinococcus members are not syntenic (§6, §7).
```
New:
```
  the E. granulosus EG95 array: the former have no anchors, the EG95 array lies in an anchor-free block (§6). Clade E
  is not an EG95/EM95 group: it contains neither EG95 nor EM95, and its Taenia and Echinococcus members lie
  at different genomic positions (§6, §7).
* **Cross-genus orthology of arrays from the tree, or a shared array position in Hydatigera:** no stable
  cross-genus clade has members of two genera at the same synteny position, Hydatigera members cannot be placed,
  and no synteny group has a positional Hydatigera row (§6, §7).
* **Absence from H. microstoma at positions other than the three tested, or from H. diminuta** (not tested
  positionally); a dispersed, diverged homologue is not excluded at the tested positions either (§6).
```

### S17. Failed or substituted steps, round 2 synteny / phylogeny (replace; old lines 826-828 of the first-pass file, new lines 938-947)
Old:
```
  generic browser user agent because AFDB refuses curl-style agents; 12 H. microstoma interval genes instead of
  up to 60 (all that pass the filter).

```
New:
```
  generic browser user agent because AFDB refuses curl-style agents; 12 H. microstoma interval genes instead of
  up to 60 (all that pass the filter).
* **Round 2, synteny and phylogeny** (scripts 55, 56, `fig_r2_positional_absence.py`;
  `workflow/10_antigen_family/docs/r2_synteny_phylogeny.md`): tabulation of existing results only (no new search,
  alignment, tree or structure prediction; stability criterion unchanged). Not done: H. diminuta as a second outgroup
  interval (not in the orthology set, so no anchors); the interval six-frame search of 44 was not re-run (read from
  its output, `data/antigen_family/synteny/interval_contents.tsv`); no new structure predictions (all 12 eligible
  H. microstoma interval genes had been predicted in module 15). Hydatigera members cannot be placed (fragmented
  assembly), so cross-genus synteny of the Taenia + Hydatigera clades is untestable.

```

### S18. For other analyses (hand-over), rows tree and synteny (replace; old lines 841-842 of the first-pass file, new lines 960-962)
Old:
```
| tree | `phylogeny_r1_clade_stability.tsv` | quote only `verdict = stable` clades; trees: `phylogeny_r1_*.treefile` |
| synteny | `synteny_groups.tsv`, `synteny_type_positions.tsv` | SG060 (E. granulosus EG95 array with Taenia oncA-like loci) is block-edge co-linearity, not positional orthology |
```
New:
```
| tree | `phylogeny_r1_clade_stability.tsv`, `r2_phylogeny_stable_bipartitions.tsv` | quote only stable clades (`verdict = stable`; every stable split with composition in `r2_phylogeny_stable_bipartitions.tsv`, counts in `r2_phylogeny_stable_bipartition_counts.tsv`); trees: `phylogeny_r1_*.treefile` |
| synteny | `synteny_groups.tsv`, `synteny_type_positions.tsv`, `r2_synteny_groups_positional.tsv` | count cross-genus groups only from positional rows (evidence reference / strong / moderate): `r2_synteny_groups_positional.tsv`; the `genera_with_OAF` column of `synteny_groups.tsv` counts all rows. SG060 (E. granulosus EG95 array with Taenia oncA-like loci) is block-edge co-linearity, not positional orthology |
| outgroup intervals at the tested positions | `r2_synteny_positional_absence.tsv`, `r2_synteny_interval_genes.tsv` | SG001, SG023, SG129 in H. microstoma and M. corti (+ Echinococcus at SG001, SG129); all groups: `r2_synteny_outgroup_summary.tsv` |
```

### S19. Files, round 2 synteny and phylogeny (replace; old lines 904-904 of the first-pass file, new lines 1024-1044)
Old:
```
* **Round 2, key numbers:** `r2_key_numbers.tsv` (name, value, definition, source_file).
```
New:
```
* **Round 2, synteny and phylogeny** (methods: `workflow/10_antigen_family/docs/r2_synteny_phylogeny.md`):
  * `r2_synteny_groups_positional.tsv` - per placed synteny group: OAF / oncA-like evidence per genus at positional
    rows (reference / strong / moderate) and at all rows, old and new cross-genus counts, Hydatigera rows;
  * `r2_synteny_positional_absence.tsv` - re-derived outgroup intervals at SG001, SG023 and SG129 (H. microstoma,
    M. corti; Echinococcus at SG001 and SG129) with gene content, hits, candidates and structures;
  * `r2_synteny_interval_genes.tsv` - every gene of those intervals: signal peptide, Pfam, FnIII units, hits,
    structure outcome, mentions in family tables;
  * `r2_synteny_outgroup_summary.tsv` - outgroup interval outcomes per scope of groups and target (bracketed,
    distinct, candidates, family loci, six-frame hits);
  * `r2_synteny_mcorti_gene_positions.tsv` - positions of the six sub-threshold M. corti genes (+ MCU_013284)
    relative to anchors, synteny groups and Echinococcus arrays;
  * `figH_positional_absence.*` (+ `figH_positional_absence_data.tsv`) - Fig. H: anchors, T. multiceps array and
    H. microstoma interval at the three positions;
  * `r2_phylogeny_stable_bipartitions.tsv` - every stable split: composition, roles, named types, synteny groups
    with evidence, support, nesting;
  * `r2_phylogeny_stable_bipartition_counts.tsv` - stable splits by subset, role set and composition class;
  * `r2_phylogeny_reference_clade_checks.tsv` - the 13 reference clades in each of the 7 runs with the complete
    list of foreign tips;
  * `r2_synteny_key_numbers.tsv`, `r2_phylogeny_key_numbers.tsv` - machine-written key numbers of 55 / 56 (merged
    into `r2_key_numbers.tsv`).
* **Round 2, key numbers:** `r2_key_numbers.tsv` (name, value, definition, source_file).
```
