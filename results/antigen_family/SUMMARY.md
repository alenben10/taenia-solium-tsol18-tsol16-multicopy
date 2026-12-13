# Taeniid oncosphere-antigen (OAF) family — module 10 summary

Scope: small secreted FnIII oncosphere vaccine antigens TSOL18, TSOL16, TSOL45/TSO45, Tso31 and homologues
(To18, To16, To45W, TSA-18, TSA-9, EG95, EM95, H. taeniaeformis oncB), and the neighbouring oncA-like FnIII
group. Code, re-run order and environments: `workflow/10_antigen_family/README.md`; methods in detail:
`workflow/10_antigen_family/docs/r1_*.md` (round 2: `r2_boundary_specificity_recall.md`, `r2_synteny_phylogeny.md`; key numbers `r2_key_numbers.tsv`). Data snapshot: UniProt 2026_04, GenBank 2026-12-11, WormBase ParaSite 19,
NCBI/ENA queries 2026-12-12. Every number below names the table it comes from (in `results/antigen_family/`
unless a path is given). "Round 0" = the first version of this analysis (pristine copy:
`data/antigen_family/round0_snapshot/`); its numbers appear only in the round 0 → round 1 table of §3.

## Headline numbers

| | value |
|---|---|
| FnIII-like unit catalogue | 6,068 units in 2,347 proteins: 5,758 units in the 15 proteomes + 310 units of reference sequences; 5,326 found by HMM detectors, 742 by one homology sweep (`fn3_units.tsv`) |
| Family-agnostic clustering | the 8 named OAF types join each other at 55.0-81.0 bits and join anything else at 28-32 bits: generic FnIII domains and a group of small M. corti proteins approach the family in this band. The first outside unit (human COL14A1) joins at 31.8 bits through a single H. taeniaeformis unit that the rule itself leaves unassigned; without that unit the M. corti group joins first (29.8 bits), before any non-cestode unit (29.6). Single linkage at 35-50 bits gives one OAF component of 709-752 units with no non-taeniid unit (free of non-taeniid units at every threshold in (31.8, 55.0] bits) (`fn3_type_bottlenecks.tsv`, `fn3_cluster_summary.tsv`, `r2_boundary_leave_one_unit_out.tsv`, `r2_boundary_linkage.tsv`, Fig. E) |
| Boundary sensitivity (round 2; rule unchanged) | floor x margin grid (floors 25-50 x margins 0-20 bits): Taenia OAF counts constant for floors 25-35 at every margin, 0-2 genes lost per proteome at floors 40-50; H. taeniaeformis 25-38 and E. granulosus 15-23 genes over the grid. 361 of the 371 members are OAF throughout floors 28-40 x margins 5-15 (10 boundary members: H. taeniaeformis 4, E. granulosus 4, T. multiceps 2). 437 of 449 proteome OAF units score >= 40 bits (14 proteomes). Average linkage puts the 6 M. corti candidate units inside the prototype cluster, MCL does not (`r2_boundary_floor_margin_grid.tsv`, `r2_boundary_member_robustness.tsv`, `r2_boundary_low_scoring_members.tsv`, `r2_boundary_linkage.tsv`) |
| OAF genes per proteome (total / canonical small antigen) | T. solium WBPS 42 / 33, T. solium GenBank 38 / 29, T. saginata 59 / 35, T. asiatica 71 / 45, T. multiceps 86 / 58, H. taeniaeformis 36 / 29, E. multilocularis 16 / 13, E. granulosus 23 / 22; T. crassiceps 19 / 11; **0** in H. microstoma, H. diminuta, H. nana, M. corti, S. mansoni, S. mediterranea, M. lignano, human, pig (`family_counts_by_species_r1.tsv`, `extra_species_family_counts.tsv`) |
| oncA-like genes | T. solium WBPS 18, T. saginata 70, T. asiatica 47, T. multiceps 89, H. taeniaeformis 19, E. multilocularis 2, E. granulosus 13, M. corti 5, H. microstoma 0 (`family_counts_by_species_r1.tsv`) |
| Genes with OAF and oncA units in one model | 24 (in both member tables; `oaf_oncA_mixed_architecture.tsv`) |
| FnIII-less family-associated genes | 7 (T. solium WBPS 3, GenBank 3, T. multiceps 1; `family_counts_by_species_r1.tsv`) |
| OAF genome loci, miniprot (complete alignment) + ORF-only exon fragments | T. solium 71 (19) + 17 / 81 (23) + 23 / 59 (16) + 13 / 57 (17) + 15 (WBPS / GCA Mexico / Huancayo / pooled Peru); T. saginata 142 (41) + 25, T. asiatica 163 (42) + 24, T. multiceps 198 (51) + 36, E. granulosus 49 (25) + 32, E. multilocularis 15 (12) + 10, H. taeniaeformis 20 (0) + 146; **0** in H. microstoma, M. corti, S. solidus (`family_copy_number.tsv`) |
| Extra cestode genomes (all OAF loci) | T. pisiformis 275, T. hydatigena 715, T. crassiceps 114; **0** in D. caninum (after removing T. multiceps-derived contigs), M. expansa, H. diminuta, H. nana (`extra_species_family_counts.tsv`) |
| Detection limit of the rule (simulated unit divergence) and held-out specificity | 90 % / 50 % recall at 1.5 / 2.195 substitutions per site from a known member (~45 % / ~37 % identity) (`detection_limit.tsv`). OAF calls among units that are not members by construction: 0 / 2,509 units of non-cestode species each held out of the floor derivation (one-sided 95 % upper bound 0.12 %); 0 calls in 200 random half hold-outs; 0 / 1,537 units of five outgroup gene sets never used to build the rule (0.19 %). Non-taeniid cestode proteomes: 0 / 1,265 units (0.24 %; calls outside Taeniidae, not provably false calls) (`r2_heldout_specificity.tsv`) |
| Expected OAF orthologue at the Taeniidae-Hymenolepididae split | 3.36 substitutions per site (IQR 2.58-4.81) at the family's own orthologue rate (6.47 x genome-wide); median of 20 within-genus unit pairs from 7 species pairs, range 2.39-18.61. Predicted recall 5 % at the median rate (95 % bootstrap interval 1-16 %); 0.4-29 % over the inter-quartile range of pair rates (not a confidence interval); 0-94 % for a homologue evolving like one randomly drawn pair. Mesocestoididae 11 % (95 % bootstrap interval 4-29 %) (`r2_recall_statement.tsv`, `divergence_reference_points.tsv`) |
| M. corti group (6 genes with a unit whose top class is OAF) | undecided by sequence and by predicted structure: MCU_013283 (29.3 bits, margin 12.2) and MCU_000941 (28.4, margin 10.6) pass the margin and miss the 32-bit floor; MCU_005641 (14.3 bits, no other hit) passes the margin only for lack of a competing class, and the other three fail both; by predicted structure 0 of 5 confident units OAF-like, 0 generic-like (`r2_boundary_mcorti_candidates.tsv`, `results/structure/verdict.tsv`) |
| Predicted-structure test (module 15; rule written before any prediction) | ESMFold v1, 306 unit models (confident: OAF 73 / 100, generic FnIII 92 / 100); ESMFold vs AlphaFold DB median TM 0.848 (18 pairs); calibration AUC 1.000 (36 held-out OAF vs 47 held-out generic units; leave-one-type-out 1.000, 28 units). M. corti group: undecided by structure. oncA-like units: 38 of 43 generic-like, 0 OAF-like, i.e. not closer to OAF than to generic FnIII. No membership table changes (`results/structure/SUMMARY.md`) |
| TSOL18 / TSOL16 loci per T. solium assembly | 1 / 1 in each of the 4 assemblies, on contigs of 4.7-26.4 kb (`type18_type16_copies_by_species.tsv`); the assemblies collapse the copies: reads give TSOL18 unit 4.3 (3.6-5.2), i.e. 4-5 complete units per haploid genome by the joint estimate across five libraries (the three Illumina libraries taken alone give 5-7, 4-7 without the GC-biased GA IIx library), and TSOL16 contig 3.9 (3.3-4.9) copies per haploid genome (joint estimates of module 12; `results/read_based/r2_key_numbers.tsv`) |
| To18-type (18K) copies in T. multiceps | 12 loci encoding the same protein; 10 of them in one 5 + 5 inverted block bounded by scaffold gaps (possible misjoin): true number 3-12 (`type18_type16_copies_by_species.tsv`, `type18_type16_array_structure.tsv`) |
| Synteny groups shared across genera | of 149 groups placed on T. multiceps coordinates, 2 carry OAF loci at a positionally supported site (evidence reference / strong / moderate) in two genera, Taenia + Echinococcus (an unnamed OAF array, 12-14 anchors; the T. multiceps solitary-18K region, 14 anchors, E. granulosus only); no group has positional evidence in Hydatigera; the 45W/Tso31 array is shared among Taenia species (T. multiceps, T. saginata, T. solium); 1 group carries oncA-like loci in Taenia and E. granulosus. At these three positions the bracketed H. microstoma interval (10-15 anchors, 140-604 kb) contains no family locus and no gene with an FnIII-like signal (`r2_synteny_groups_positional.tsv`, `r2_synteny_positional_absence.tsv`) |
| Stable clades of the 7-run tree matrix | 152 of 932 splits stable (140 OAF-only: 33 one species, 98 >= 2 Taenia species only, 3 Taenia + Hydatigera, 2 Taenia + Echinococcus + Hydatigera, 4 E. granulosus + E. multilocularis only); no stable clade unites members of two genera that lie in one synteny group. Stable named-type clades: 16-kDa, 45W second units, Tso31 first and second units; 18-kDa recovered in 7 of 7 runs (minimum UFBoot 92, below the pre-set criterion); EG95/EM95 in no stable clade; clade E (26 tips of Echinococcus, Hydatigera and Taenia) contains neither EG95 nor EM95. Position of the family among FnIII domains unresolved (`r2_phylogeny_stable_bipartitions.tsv`, `r2_phylogeny_stable_bipartition_counts.tsv`, `r2_phylogeny_reference_clade_checks.tsv`) |
| Existing models at the 15 loci with a complete curated model (round-0 curated set, all OAF under the final rule) | WBPS19: 3 identical to the curated (homology) model, 12 differ; RNA validates the correction at 2 (TSOL18 by spliced reads, ESTs and cDNA; Tso31 by the published cDNAs only), supports the WBPS model against the curated one at 3 (L021, L060, L084), contradicts both at 2 (L034, L076) and part of the WBPS model at 1; 4 differ without RNA evidence either way (`results/integrated/gene_models/wbps_vs_curated_summary.tsv`). Curated models do not overrule WBPS models by default. GenBank TSMEX (19 loci; round-0 homology comparison, no RNA test): 3 / 2 / 11 differ / 3 missing (`family_loci.tsv`) |
| Egg RNA-seq (2 libraries; calibrated: spliced reads only; counted on the SELECTED gene models, review S-006) | TSOL18: 1,798 / 3,856 unique spliced fragments on the coding and 3'-UTR introns of its curated 130-aa model (1,200 / 2,334 on the coding introns; sums over the collapsed copies; `spliced_replicated_strong`; 1,165 / 3,114 on the WBPS19 introns, superseded); the 42 OAF annotated gene models (41 distinct genes): 6 spliced_replicated_strong (5 genes), 2 spliced_replicated, 1 spliced in one library, 29 without a spliced read, 4 single-exon (`results/expression/r2_egg_splice_selected_models_classes.tsv`). Egg exon coverage (RPM) is not evidence of transcription: the parasite signal of these libraries is mostly unevenly amplified genomic DNA (`results/expression/SUMMARY.md` §1) |
| Isolate variation (reads, module 12) | 4 homozygous differences (SNVs) between the Mexican and the Peruvian genotype in the 91 regions of the round-0 family and oncA-like list, 0 in a CDS (about one coding difference is expected by chance), plus one deletion at the Tso31-like locus L013 (4,582-bp zero-coverage block) in Peru genotype 1; the published H69Y (TSOL18) and TSOL16B forms are paralogous sequence variants of collapsed copies, each on a minority of reads (20-33 %) in the genotypes with usable depth; Y69 was not seen in a second Peruvian genotype (`results/read_based/SUMMARY.md` §4, §9). The round-0 assembly comparison (2 SNVs in 14,318 bp CDS (26/28 comparisons identical); same-isolate control 2 SNVs in 8,082 bp; `isolate_variation.tsv`; genome-wide baseline 0.061 / 0.067 SNV/kb (Peru vs WBPS), 0.185 SNV/kb (GCA Mexico vs WBPS, same isolate), `data/antigen_family/wga/baseline.tsv`) is withdrawn as evidence about isolates: the reads confirm none of its SNVs as a homozygous difference between the genotypes (`results/read_based/assembly_snv_read_check.tsv`) |
| Long-read T. solium data | none: 3 assemblies (454/Illumina), 0 PacBio/ONT runs, 28 genomic runs in NCBI SRA and ENA, checked 2026-12-12 (`tsol_longread_check.tsv`) |

## 1. Family definition: one domain-level rule (`r1_family_rule.tsv`; Fig. E)

* **Units, not whole proteins.** Every FnIII-like unit is found and classified on its own, because family
  members, oncA-like proteins and many unrelated proteins carry several FnIII units of different kinds.
  * Detectors: 55 Pfam-A 39.0 FnIII-type models of clan CL0159, the module's OAF_FN3 domain model and 7 unit
    models of the named types (`data/antigen_family/r1/detectors/detector_models.tsv`); domain score >= 15 bits;
    then one MMseqs2 homology sweep (new unit = uncovered region with a hit >= 40 bits).
  * Result: 6,068 units in 2,347 proteins; 5,326 from the detectors, 742 from the sweep (`fn3_units.tsv`).
  * TSOL18 (O96346, unit 22-118) is found by the family's own models (U_OAF18 173.9 bits, OAF_FN3 82.5) but by
    Pfam fn3 only at 17.5 bits, below the Pfam gathering threshold (`fn3_units.tsv`). **Unit detection therefore
    depends on family models; independence from the seeds holds for the clustering step, not for detection.**
* **Family-agnostic clustering** of all units (all-vs-all phmmer; 4,846 distinct unit sequences;
  `fn3_unit_clusters.tsv`, `fn3_cluster_summary.tsv`, `fn3_type_bottlenecks.tsv`):
  * The 8 named OAF types (18K, 16K, 45W d1/d2, Tso31 d1/d2, EG95, oncB) join each other at 55.0-81.0 bits
    (single-linkage join level). Generic FnIII domains and a group of small M. corti proteins approach the family
    at 28-32 bits: every other unit (oncA, human fibronectin and titin, all non-cestode units) joins at 31.8 bits
    through one edge from a single H. taeniaeformis unit that the rule leaves unassigned; without that unit the
    M. corti group joins first, at 29.8 bits (band and tests: "Boundary as a sensitivity band" below).
  * Single linkage at 35, 40 and 50 bits gives one OAF component of 752, 750 and 709 units with no non-taeniid
    unit (free of non-taeniid units at every threshold in (31.8, 55.0] bits; `r2_boundary_linkage.tsv`); at
    <= 30 bits everything joins one component of > 5,000 units.
  * MCL: at inflation 1.4 the named OAF types form one cluster of 759 units (2 of them non-cestode); at 2.0
    the 18K type separates (34 units); at 4.0 the types fall into 5 clusters (`fn3_cluster_summary.tsv`). The
    non-cestode unit in the prototype clusters at every inflation is M. lignano BOX15_Mlig008391g2 1336-1429
    (at 1.4 also human Q8TB73 265-329); no M. corti unit is in them (`r2_boundary_linkage.tsv`).
  * A CLANS-like force layout collapsed into one blob and was replaced by t-SNE (Fig. E, panel A).
* **Reference classes, one definition for every group.** Reference class of a group = the maximal single-
  linkage component that contains its prototype unit(s) and no non-cestode unit; its level L_G (the score at
  which the first non-cestode unit joins) is measured, not chosen (`fn3_group_discreteness.tsv`); for the OAF it
  is set by a single bridging unit (29.6 bits for the first non-cestode unit, 29.8 for M. corti without it;
  `r2_boundary_leave_one_unit_out.tsv`):
  * OAF (16 prototype units): L = 31.8 bits; component 756 units (498 taeniid proteome units + 258 reference
    units), 0 non-taeniid cestode, 0 non-cestode units. Bottleneck edge: an H. taeniaeformis unit to human
    COL14A1. That unit (TTAC_0001142401 3-93, 103-aa protein) is itself `unassigned` under the rule (OAF 41.1,
    generic 31.7 bits, margin 9.4; `r2_boundary_leave_one_unit_out.tsv`).
  * oncA N- and C-terminal unit type (P22080 1-93 and 206-298; one component): L = 53.3 bits, 369 units
    (341 taeniid), bottleneck to human PTPRD.
  * oncA middle unit (P22080 141-204, partial): L = 39.5 bits, 140 units (114 taeniid, 7 M. corti).
  * The OAF and oncA components share no unit.
* **The rule** (`r1_family_rule.tsv`; classifier `22_classify_units.py`):
  * each unit is scored with phmmer against the reference units of the other species (same-species and
    identical sequences excluded); it is assigned to its best class if the score is >= ceil(L) of that class
    (OAF 32, oncA N/C 54, oncA middle 40, generic FnIII 25 bits) and exceeds the next class by > 10 bits,
    otherwise `unassigned`. Bit scores only; no E-value enters any decision.
  * Gene classes from the units: `OAF_member` (>= 1 OAF unit, no oncA unit), `oncA_like`, `OAF_oncA_mixed`,
    `FnIII_ambiguous`, `generic_FnIII`, `family_associated_noFnIII` (no FnIII unit; full-length prototype HMM
    >= 18 bits), `none`. Each gene also gets an `architecture` (unit classes, N to C) and
    `canonical_small_antigen` (all FnIII units OAF, 1-2 units, <= 300 aa).
  * Excluding same-species reference units changes the class of 19 of the 2,091 genome loci with a call and of
    none of the 634 union genes (`locus_membership_r1.tsv`, `family_union_genes.tsv`, column
    `call_depends_on_same_species_exclusion`).
* **Sensitivity to the two parameters** (`membership_margin_sweep.tsv`, `membership_minscore_sweep.tsv`,
  `unit_margin_distribution.tsv`):
  * Margin 0 / 5 / 10 / 20 bits: OAF gene counts of the Taenia proteomes (T. solium WBPS and GenBank,
    T. saginata, T. asiatica, T. multiceps) are identical at every margin. What moves: H. taeniaeformis
    37 / 37 / 36 / 31, E. granulosus 23 / 23 / 23 / 21, T. multiceps oncA-like 89 -> 88 and M. corti oncA-like
    5 -> 0 at 20 bits.
  * Of units whose top class is OAF, 485 taeniid units have a margin >= 20 bits and 13 below; all 8
    non-taeniid ones are below 20 bits.
  * Floor: a flat 25-bit floor would call 2 M. corti OAF genes; they disappear at 30 bits and at the
    per-class floor. Taenia OAF counts are identical at every OAF floor from 25 to 35 bits and every margin
    from 0 to 20 bits; floors of 40-50 bits remove 0-2 genes per Taenia proteome (`r2_boundary_floor_margin_grid.tsv`;
    below).
* **Round-0 calls that depended on proteome size.** The round-0 rule used per-proteome E-values; 24 of its calls
  (9 OAF, 15 oncA-like) fail at a fixed database size (`membership_Z_effect.tsv`). The present rule does not use
  E-values.
* **Kept from round 0:** the seed component (166 UniProt Cestoda entries, 112 labelled into the prototype
  groups; `family_seed_set.tsv`, `uniprot_candidates_excluded.tsv`) supplies the prototype units, and the round-0
  whole-protein rule still nominates the miniprot queries of the genome search
  (`workflow/10_antigen_family/04b_family_members.py`), so genome loci and their ids are those of round 0,
  re-classified by the rule (§3). Iterative jackhmmer remains rejected: from TSOL18 it takes in 35 non-cestode
  proteins (29 human or pig) at iteration 2 (`jackhmmer_drift.tsv`).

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

## 2. Curated T. solium models, comparison with existing annotation, RNA-seq support

This part was not re-analysed. All 52 WBPS miniprot loci it is based on (the round-0 core locus set) are OAF
under the final rule (`family_loci.tsv`, column `in_final_OAF_set`); the 19 further final-OAF miniprot loci of
the WBPS assembly (`family_loci_r1_additions.tsv`) were not curated, compared with the annotation or quantified.
The statements below were brought in line with the round-1 results of the gene-model work package
(`results/integrated/gene_models/`, WP-E), the expression module (`results/expression/`) and the read-depth module
(`results/read_based/`); each corrected statement names the table that now holds the evidence. The curated models
are homology models: they no longer overrule a WBPS19 model by default (selection by RNA evidence:
`results/integrated/gene_models/model_selection.tsv`).

* **Model tiers.** Files: `tsol_curated.gff3/.faa/.cds.fna` and the T. solium rows of `family_loci.tsv`.
  * The curation is annotation-independent: no T. solium gene model was used as a query.
  * `curated_cDNA_supported` (TSOL18, TSOL16A, Tso31a, the TSO45-4 gene record AF267124): the T. solium cDNA aligns at >= 95 %
    identity over its full length, the ORF is complete and the introns are GT-AG.
  * `complete_ORF_homology_model`: 11-15 per assembly.
  * `partial_or_unresolved`: contig edge, frameshift or in-frame stop, or an incomplete alignment from a
    divergent query.
  * Annotation comparisons are interpreted only for the first two tiers.
* **Gene structures (verified against GenBank and the literature):**
  * TSOL18: 3 exons — signal-peptide exon, FnIII exon, short C-terminal exon (KY270461; Gauci & Lightowlers
    2003).
  * TSOL16A: 3 exons (AY147843).
  * Tso31a: 4 exons (DQ861410; Mayta et al. 2007).
  * TSO45-4 (gene record AF267124, GenBank title 'TSO45-4B (TSO45-4) gene'): 4 exons, 2 FnIII units (Gauci et al.
    2001); the 152-aa TSO45-4B transcript (AF267119) skips one FnIII exon.
* **Protein features:**
  * Signal peptides: DeepSig and sigcleave agree for TSOL18 (cleavage after residue 18/16; UniProt SignalP
    1..18), TSOL16A (18/18) and Tso31a (21/21).
  * FnIII domains (OAF_FN3): TSOL18 23-118; TSOL16A 28-124; Tso31a 27-123 and 124-220.
  * N-glycosylation sequons: TSOL18 1 (N73); Tso31a 1; TSO45-4 (AF267124) 4.
* **TSOL18 (WBPS TsM_000390400) is mis-annotated** (`results/integrated/gene_models/WPE_REPORT.md`,
  `model_intron_evidence.tsv`).
  * WBPS shifts the exon-3 acceptor by 5 nt (WBPS intron 2394-2956 vs the curated 2394-2951). The WBPS intron has
    0 unique spliced fragments in 35 libraries; the curated intron has 3,265 (full-depth eggs 1,175 / 2,089).
  * The stop codon of the read-supported 130-aa product lies at 2984-2986; WBPS reads through it and continues
    across the spliced 3'-UTR intron 3007-3084 (4,010 unique fragments; minor donor 3011-3084: 440) into a UTR
    exon. The result is a 151-aa protein instead of 130 aa; the downstream junctions are 3'-UTR introns, not coding
    introns. Selected model: curated (L050), RNA-supported.
  * An egg-rep2 StringTie transcript has 4 exons (3 coding + UTR exon), and its ORF is identical to the
    curated 130-aa protein (`egg_transcript_models.tsv`).
  * GenBank has no correct TSOL18 model: TSMEX_007196 is a 434-aa fusion of TSOL18 exons 1-2 with the downstream
    gene TsM_000955400, not a 3'-UTR extension (`results/integrated/consistency_issues.tsv` C12, C13).
* **Tso31:** TsM_000203200 (244 aa) and TSMEX_005313 differ from the 253-aa cDNA structure. The curated 253-aa model
  (L012) is the selected one, supported by the published cDNAs only: 0 spliced RNA-seq fragments in 35 libraries
  (`results/integrated/gene_models/model_selection.tsv`, `named_model_checks.tsv`).
* **TSOL16:** WBPS TsM_000130200 is RNA-supported (spliced cyst reads, ESTs, cDNA; selected model); GenBank
  TSMEX_010887 differs (181 aa; not RNA-tested).
* **TSO45:**
  * TSO45-4 (gene record AF267124): TSMEX_005314 differs from it; the WBPS model TsM_001089500 — the TSO45-4-type
    two-FnIII product (contig-edge model) — is identical to residues 1-180 of AF267124 and sits at a contig edge
    (`results/integrated/gene_models/label_TsM_001089500.tsv`).
  * TsM_001089600 (TSO45-like, contig_01377) agrees with the homology model; RNA has no evidence either way
    (homology_only).
  * TsM_000794200 (TSO45-like) is a probable pseudogene: it carries a frameshift and in-frame stops in 3
    assemblies from 2 isolates (and lies at a contig edge in the 4th); it fails the integrity check
    (`results/integrated/gene_models/model_integrity.tsv`).
* **Loci without any annotated gene** (22 WBPS, 29 GenBank; round-0 core locus set, all OAF under the final
  rule) are mostly partial or exon-fragment loci (possible pseudogenes). They are not counted as annotation
  errors.
* **Egg RNA-seq re-test of "egg reads do not fit the antigen models".** Module 06 used salmon on CDS-only
  models; this test uses HISAT2:
  Round-1 reading (`results/expression/SUMMARY.md` §1, §5; `egg_evidence_family_loci.tsv`): the parasite signal
  of the egg libraries is mostly unevenly amplified genomic DNA, so only spliced reads count as evidence of
  transcription; exon coverage (RPM) and coverage shape do not.
  * TSOL18: spliced reads in both libraries support the curated structure, not the WBPS one.
  * TSOL16A: 1 / 0 unique spliced fragments on the model's introns; the spliced egg reads lie on a 3'-UTR junction
    outside the CDS model (5801-5879; 2 / 183 unique fragments, rep1 / rep2). The CDS model is RNA-supported by
    cyst reads, ESTs and cDNA (WP-E); salmon misses the egg reads because the model has no UTR.
  * Tso31: 0 fragments on exons, introns and 3' flank in both egg libraries; this is not evidence of absence (a
    300-500-nt transcript below about 100-150 TPM could not be detected: `results/expression/egg_detection_power.tsv`).
    * The module-06 contig_00794 signal is unspliced coverage (rep1 only; StringTie STRG.4259.1, 8.7 kb) next to
      the TSO45-like pseudogene TsM_000794200, not Tso31; unspliced egg coverage is DNA-like background.
  * TSO45-like TsM_001089600: no spliced egg read (its exon RPM, 0 / 64, is not evidence).
* **Expression of family members** (round 1; the `family_loci.tsv` rpm columns are kept, but egg exon-RPM is not
  evidence: "18 egg-expressed loci" is withdrawn):
  * Calibrated egg RNA evidence (`results/expression/egg_evidence_family_loci.tsv`, `egg_evidence_genes.tsv`): of the
    71 round-0 WBPS OAF loci 1 has replicated strong spliced reads (TSOL18) and 3 have spliced reads in one library
    (L014, L079 TSOL16A, L084). Counted on their SELECTED gene models (coding and UTR introns; review S-006,
    `results/expression/r2_egg_splice_selected_models_classes.tsv`), of the 42 OAF annotated gene models 6 are
    spliced_replicated_strong (5 genes: TSOL18, TsM_000406700, TsM_000334200, TsM_000621200, and TsM_000120000 with
    TsM_000085200 - one gene by the joined model), 2 spliced_replicated (TsM_000130200 TSOL16A, TsM_000955400; both
    through a 3'-UTR intron), 1 spliced in one library, 29 without a spliced read and 4 single-exon (on the WBPS19
    introns, superseded: 4 / 1 / 3 / 28 / 6).
  * Cyst expression with spliced reads (`results/integrated/gene_models/family_member_table.tsv`): 23 member-table rows
    (18 of them WBPS genes) have spliced reads in non-egg libraries and none in eggs, e.g. TsM_001033600 (L077; 1,569 unique
    fragments in cyst and scolex libraries). The family is therefore not uniformly oncosphere-restricted.
  * Egg libraries: 20.6 M and 22.6 M fragments mapped, of 121 M pairs each. Cyst libraries: first 8 M pairs only,
    6.7-7.7 M mapped.

## 3. Membership, counts and copy number

* **OAF and oncA-like are two groups by sequence.**
  * No oncA unit shares an MCL or single-linkage (>= 35 bits) cluster with any OAF type. oncA reaches the OAF
    only at 31.8 bits, the level at which human fibronectin and titin units join as well (the level set by the
    single unassigned H. taeniaeformis bridging unit, §1), and joins those
    generic units already at 47.1 bits (`fn3_type_bottlenecks.tsv`, `fn3_cluster_summary.tsv`).
  * By predicted structure, oncA-like units are not closer to OAF units than to generic FnIII units (38 of 43
    confident units generic-like, 0 OAF-like; §8).
  * The oncA-like group is less discrete than the OAF. Its N/C unit type is taeniid-only only above 53.3 bits;
    below that it joins pan-metazoan receptor-type FnIII units (its MCL inflation-2.0 cluster contains human
    PTPRD, PTPRF, PTPRS, INSR, INSRR, IGF1R and DCC units; `fn3_unit_clusters.tsv`). Its middle-unit type is
    cestode-wide (7 M. corti units in its component; `fn3_group_discreteness.tsv`).
  * **But the two are linked by architecture.** 24 gene models carry one or two OAF units N-terminal to 2-7
    oncA units (`OAF_oncA_mixed`): T. solium 3 (WBPS) + their 3 GenBank counterparts, T. saginata 6,
    T. asiatica 6, T. multiceps 5, E. multilocularis 1. All 21 that have an OrthoFinder assignment (the GenBank
    T. solium models have none) are in one orthogroup, OG0000011, which also holds most oncA-like genes
    (`oaf_oncA_mixed_architecture.tsv`, `oaf_orthogroup_OG0000011_r1.tsv`). All 24 are 474-991 aa and flagged
    `possible_merged_model` and/or `possible_split_model`; some may be fused annotations.
  * Counts are therefore given for the OAF, the oncA-like group and their union separately. The data neither
    support calling the two one "super-family" nor treating them as unrelated.
* **Counts per proteome** (`family_counts_by_species_r1.tsv`; genes; "+ generic" = OAF genes that also carry
  generic FnIII units; "mixed" = OAF_oncA_mixed, included in both the OAF and the oncA-like column; "OAF-only
  architecture" = OAF genes with no other unit type, not the count class OAF_only of the counting rule, which is
  OAF minus mixed, e.g. 39 in T. solium WBPS):

  | proteome | OAF | OAF-only architecture | canonical | + generic | mixed | oncA-like | union | OAF per 10k genes | oncA-like per 10k genes |
  |---|---|---|---|---|---|---|---|---|---|
  | T. solium WBPS | 42 | 33 | 33 | 9 | 3 | 18 | 57 | 33.99 | 14.57 |
  | T. solium GenBank | 38 | 29 | 29 | 9 | 3 | 17 | 52 | 32.06 | 14.34 |
  | T. saginata | 59 | 45 | 35 | 12 | 6 | 70 | 123 | 44.83 | 53.19 |
  | T. asiatica | 71 | 55 | 45 | 14 | 6 | 47 | 112 | 53.30 | 35.28 |
  | T. multiceps | 86 | 68 | 58 | 14 | 5 | 89 | 170 | 68.79 | 71.19 |
  | H. taeniaeformis | 36 | 31 | 29 | 5 | 0 | 19 | 55 | 30.90 | 16.31 |
  | E. multilocularis | 16 | 14 | 13 | 1 | 1 | 2 | 17 | 15.01 | 1.88 |
  | E. granulosus | 23 | 22 | 22 | 1 | 0 | 13 | 36 | 23.03 | 13.02 |
  | M. corti | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 0.00 | 3.40 |
  | H. microstoma, S. mansoni, S. mediterranea, M. lignano, human, pig | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 | 0.00 |

  T. crassiceps (GenBank proteins): 19 OAF (11 canonical, 2 mixed), 11 oncA-like; 18.0 OAF per 10k genes
  (`extra_species_family_counts.tsv`). Genes classed `FnIII_ambiguous` (family-like units below the floor or
  margin) are not members: 14 in T. multiceps, 4 in H. taeniaeformis, 7 each in H. microstoma and M. corti, 4 in
  M. lignano, 1 in human (`family_counts_by_species_r1.tsv`).
* **Why the family is larger than in round 0.** 290 of the 294 round-0 OAF proteins remain OAF (the other 4
  have no FnIII unit and are now `family_associated_noFnIII`); 81 genes are added (`proteome_family_members.tsv`,
  column `old_class`; `membership_old_vs_new.tsv`). Most additions come from scoring units individually: 36 are
  multi-FnIII proteins whose OAF unit was hidden by generic units in the whole-protein test (e.g.
  TsM_000955400, 434 aa, 8.3 kb downstream of TSOL18 on the same contig, unit order OAF-generic-generic; and
  TsM_001066600, 240 aa, whose whole protein is closest to usherin), and 24 are the mixed OAF+oncA models
  formerly counted as oncA-like. These carry the flag `possible_merged_model` and are not canonical small
  antigens. The other 21 additions are OAF-only proteins: 19 were below the round-0 profile E-value threshold,
  1 was rejected as closer to generic FnIII, 1 was not in the round-0 table.
* **Artefact checks** (`family_counts_by_species_r1.tsv`; OAF / oncA-like):
  * exact duplicate proteins: T. asiatica 14 / 3, T. multiceps 20 / 12, E. granulosus 6 / 2, E. multilocularis
    2 / 0, T. saginata 0 / 2, all others 0;
  * genes in tandem arrays (<= 1 intervening gene, annotated gene order): T. solium WBPS 12 / 2, T. saginata
    36 / 39, T. asiatica 39 / 29, T. multiceps 58 / 70, E. granulosus 16 / 12, E. multilocularis 9 / 0,
    H. taeniaeformis 0 / 0;
  * possible split / merged models (OAF): T. solium WBPS 2 / 9, T. saginata 5 / 16, T. asiatica 8 / 19,
    T. multiceps 10 / 18, H. taeniaeformis 5 / 5.
* **The oncA-like group is expanded in Taenia as well.** oncA-like genes: T. solium 18, T. saginata 70,
  T. asiatica 47, T. multiceps 89, H. taeniaeformis 19, against 2 and 13 in E. multilocularis and
  E. granulosus, 5 in M. corti (all carrying the cestode-wide middle-unit type) and 0 in H. microstoma
  (`family_counts_by_species_r1.tsv`; M. corti unit subclasses in `data/antigen_family/r1/classify/mcor.units.tsv`).
  The OAF is therefore not the only FnIII group expanded in Taeniidae.
* **WBPS and GenBank annotations of T. solium** (`membership_wbps_gb_concordance.tsv`): 55 of 57 validated
  gene pairs get the same class. The 2 discordant pairs are model-extent differences: the GenBank models
  TSMEX_008174 (109 aa) and TSMEX_011267 (132 aa) cover only a generic FnIII unit of the WBPS genes
  TsM_000085200 (194 aa) and TsM_001169900 (314 aa) and miss their OAF unit.
* **Named-type labels** (`proteome_family_members.tsv` column `named_type_call`; `oaf_unit_named_types.tsv`;
  `workflow/10_antigen_family/r1_named_type_label.tsv`): an OAF gene is labelled with a named type only if its
  best OAF unit scores >= 82 bits to that type's cDNA-derived prototype (just above the highest join level
  between two named types) and > 10 bits above the second type. 300 of the 371 OAF genes are
  `divergent_unnamed`; named: 45W_d2 38, 18K 9, 16K 8, EG95 7, Tso31_d2 6, 45W_d1 1, Tso31_d1 1, oncB 1. These are
  similarity labels, not clades.
* **FnIII-less family-associated genes** (one class, `family_associated_noFnIII`: no FnIII-like unit,
  full-length prototype HMM >= 18 bits; 7 genes in `family_union_genes.tsv`). The 58-aa TsM_000308000 and the
  81-aa TsM_000235800 (signal peptide + 45W-type C-terminal tail, no FnIII) now get the same class. Genomic
  context (`noFnIII_genomic_context.tsv`):
  * TsM_000235800: independent gene; its own introns are spliced in both egg libraries (324 and 471 reads),
    no read links it to an OAF locus, no OAF locus within 20 kb;
  * TsM_000308000: its exons interleave with those of OAF locus tsol_wbps:L071 (a disrupted locus without a
    named-type call whose best miniprot query is a T. multiceps Tso31-type protein; `family_loci_r1_additions.tsv`),
    i.e. part of that locus or a mis-predicted model; no reads;
  * TsM_000501100: likewise part of OAF locus tsol_wbps:L004; GenBank TSMEX_009706: part of tsol_mex:L145;
  * T. multiceps Tm4G010512 and GenBank TSMEX_002970, TSMEX_004919: unresolved (no RNA-seq for those
    assemblies).
* **Genome loci under the final rule** (`family_copy_number.tsv`, `locus_membership_r1.tsv`):
  * The locus set is the round-0 one (same miniprot queries, ids L### / O###), re-classified by the rule.
    `family_loci.tsv` keeps its 954 round-0 rows, of which 906 are OAF (`in_final_OAF_set`) and 48 are not
    (`family_loci_r1_not_OAF.tsv`: 40 FnIII-less, 8 FnIII_ambiguous); 290 further final-OAF loci are not rows
    of it (`family_loci_r1_additions.tsv`; round-0 class generic_FnIII 149, weak_core_like 136, weak 5) and
    have no curated model.
  * OAF miniprot loci (complete alignment) + ORF-only fragments: headline table. OAF_oncA_mixed loci: 0 in
    every genome (the mixed models are > 450 aa and were never miniprot queries).
  * Annotated members without a locus are listed in `members_without_locus.tsv` (mostly no >= 95 %-identity
    self-alignment); 18 supplementary loci were added for members that self-map without a locus
    (`locus_membership_r1_supplement.tsv`; not included in `family_copy_number.tsv`).
  * **T. solium is not interpretable as a contraction.** Its four assemblies are contig-level, 20-28 OAF
    miniprot loci per assembly lie at contig edges (`family_copy_number.tsv`), and known T. solium genes are
    incompletely assembled (TSOL16 below; published TSO45 genes, §4).
* **TSOL18-type and TSOL16-type copies** (`type18_type16_copies_by_species.tsv`,
  `type18_type16_copies_detail.tsv`, `type18_type16_array_structure.tsv`, `phylogeny_tip_loci.tsv`):
  * T. solium: one 18K and one 16K locus in each of the four assemblies, on contigs of 4.7-26.4 kb (18K) and
    5.8-19.6 kb (16K); the 16K locus lies 1.0-5.4 kb from a contig end. Two tsol16 genes differing by 3 nt are
    published (Gauci & Lightowlers 2003); copies that similar would be collapsed by these assemblies. **The assemblies
    cannot give a copy number; reads show collapsed multi-copy loci** (module 12,
    `results/read_based/r2_key_numbers.tsv`, joint estimates per haploid genome with 95 % intervals): TSOL18
    unit 4.3 (3.6-5.2) by read depth and the Y69 read fraction across five libraries (4-5 complete units; the three
    Illumina libraries taken alone give 5-7, 4-7 without the GC-biased GA IIx library), TSOL16 contig 3.9 (3.3-4.9);
    Tso31 1.1 (1.0-1.4). The published TSOL16B and the TSOL18 H69Y forms are paralogous sequence variants in the
    genotypes where they are seen (§4).
  * T. multiceps (chromosome-level): 12 loci labelled 18K (13 by the round-0 seed rule), all encoding the same
    protein. 10 of them lie in one block on LG5 of 5 + 5 copies in opposite orientation (strands +++++-----,
    spacing 5.4 kb); the inverted half is bounded by two 100-N scaffold gaps and is 99.6 % identical over
    30,450 bp to the first half, which suggests a misjoin or haplotig. Without reads the true number lies between
    3 (the block once + the 2 solitary loci) and 12. T. multiceps 16K: 5 loci.
  * T. asiatica: 2 loci labelled 18K (3 by the round-0 seed rule).
  * "One TSOL18-type gene per Taenia genome", read from the round-0 tree, was an artefact of collapsing
    identical units: the tree's 348 tips stood for 422 units, and the single T. multiceps tip in the 18-kDa
    clade stood for 4 genes (`phylogeny_tip_loci.tsv`).
* **T. solium named loci per assembly** (`family_loci.tsv`, column `named_type_call_r1`): 18K 1, 16K 1,
  Tso31 1 and 45W type 5 / 5 / 3 / 4 (WBPS / GCA Mexico / Huancayo / pooled Peru); all other OAF loci are
  `divergent_unnamed`. The Tso31/TSO45 array with final classes: Fig. B (`figB_tracks_data.tsv`).
* **Round 0 → round 1** (old values: `data/antigen_family/round0_snapshot/results_antigen_family/`):

  | quantity | round 0 | round 1 | source of the round-1 value |
  |---|---|---|---|
  | membership rule | whole protein: subfamily HMM E <= 1e-5 (per-proteome database size) and best core seed > generic background | per FnIII unit: nearest outgroup-free reference class, floor L_G, 10-bit margin, bit scores only | `workflow/10_antigen_family/r1_family_rule.tsv` |
  | OAF proteins: T. solium WBPS / GenBank / T. saginata / T. asiatica / T. multiceps / H. taeniaeformis / E. multilocularis / E. granulosus | 34 / 31 / 45 / 51 / 67 / 28 / 15 / 23 | 42 / 38 / 59 / 71 / 86 / 36 / 16 / 23 | `family_counts_by_species_r1.tsv` |
  | oncA-like proteins, same order; M. corti | 18 / 17 / 49 / 40 / 64 / 19 / 2 / 13; 3 | 18 / 17 / 70 / 47 / 89 / 19 / 2 / 13; 5 | `family_counts_by_species_r1.tsv` |
  | overlap of the OAF and oncA-like tables | 0 | 24 mixed genes in both | `oaf_oncA_mixed_architecture.tsv` |
  | OAF miniprot loci: T. solium WBPS / GCA Mexico / Huancayo / pooled Peru | 52 / 57 / 43 / 45 | 71 / 81 / 59 / 57 | `family_copy_number_old_vs_new.tsv` |
  | OAF miniprot loci: T. saginata / T. asiatica / T. multiceps / E. granulosus / E. multilocularis / H. taeniaeformis | 115 / 124 / 152 / 45 / 12 / 16 | 142 / 163 / 198 / 49 / 15 / 20 | `family_copy_number_old_vs_new.tsv` |
  | T. multiceps 18-kDa-type loci | 13 (best seed >= 100 bits) | 12 (named-type label) | `type18_type16_copies_by_species.tsv` |
  | TSOL18-type genes per Taenia genome | one (tree) | not concluded; one tree tip stood for 4 T. multiceps genes | `phylogeny_tip_loci.tsv` |
  | tree | one IQ-TREE run, 348 tips; 45W/Tso31 d1 and d2 subclades "supported"; "EG95 type" shared by Taenia and Echinococcus | 7 runs, 518 de-replicated tips; d1 not recovered in every run, d2 below the support threshold; clade E stable but not the EG95 vaccine genes and not syntenic between genera (§6, §7) | `phylogeny_r1_clade_stability.tsv`, `synteny_type_positions.tsv` |
  | outside Taeniidae | "restricted to Taeniidae" in the genomes searched | not detected in 12 non-taeniid species; absence weakly informative (§5) | `absence_statement_by_species.tsv` |

## 4. Variation between isolates (`isolate_variation.tsv`, `isolate_variants_detail.tsv`, Fig. D)

This part was not re-analysed; all 185 T. solium loci it compares are OAF under the final rule
(`family_loci.tsv`). **Its assembly-based comparison is withdrawn as evidence about isolates:** the read-backed check
of module 12 (`results/read_based/variants_family_headlines.md`, `assembly_snv_read_check.tsv`) finds the assembly
differences to be mostly assembly errors or paralogous sequence variants inside collapsed loci; the statements
below are corrected accordingly and name the read-based tables.

* **Orthology.** Reciprocal best blastn of gene ± 1 kb at >= 95 % identity (`orthogroups`). Six orthogroups
  are flagged paralogue-ambiguous: a second locus scores within 2 % of the best.
* **Complete and cDNA-supported models (assembly comparison, round 0):**
  * Mexico vs Peru: 2 SNVs in 14,318 bp CDS (26/28 comparisons identical).
  * Same-isolate control (WBPS vs GCA Mexico): 13/15 identical; same-isolate control 2 SNVs in 8,082 bp.
  * One SNV, E133D in OG035, is a WBPS-only state: GCA Mexico, Huancayo and pooled Peru all share the
    alternative. The reads confirm a WBPS consensus error (all Illumina reads carry D; `assembly_snv_read_check.tsv`).
  * Read check of the assembly SNVs: of the 50 Peru-vs-WBPS SNVs that can be placed on WBPS, 0 are confirmed as
    homozygous differences between the genotypes (16 Peruvian-assembly errors, 15 paralogous variants / shared, 6 Peru-only intermediate, 11 mixed).
* **Genome-wide baseline** (minimap2, MAPQ-60 blocks >= 10 kb; 89-100 Mb aligned;
  `data/antigen_family/wga/baseline.tsv`):
  * Huancayo vs WBPS: 0.061 SNV/kb.
  * Pooled Peru vs WBPS: 0.067 SNV/kb.
  * GCA Mexico vs WBPS (same isolate): 0.185 SNV/kb.

  The assembly comparison cannot separate isolate differences from assembly error. **The reads can:** across the
  91 regions of the round-0 family and oncA-like list there are 4 homozygous differences (SNVs) between the Mexican and the Peruvian
  genotype, none in a CDS (about one coding difference is expected by chance, so zero has no weight), plus one
  deletion at the Tso31-like locus L013 (4,582-bp zero-coverage block, homozygous in Peru genotype 1); almost all
  other read-backed variation is paralogous sequence variation inside collapsed loci shared by Mexican and Peruvian
  material (`results/read_based/SUMMARY.md` §9).
* **Partial and unresolved models** carry most raw differences: 78 SNVs Mexico vs Peru, 68 in the
  same-isolate control.
  * The differences are clustered (e.g. OG024: 15 SNVs within a 30-aa window).
  * They are concentrated in paralogue-ambiguous orthogroups.
  * This pattern points to paralogue confusion or mis-assembly; the reads agree (paralogous sequence variants
    inside collapsed loci; `results/read_based/SUMMARY.md` §9).
* **Heterozygosity** cannot be called: there is one consensus per assembly, and the pooled assembly mixes two
  worms.
* **Published sequences** (`manifests/antigen_published_sequences.tsv`):
  * **TSOL18:** identical to KY270461 and to Venezuelan HQ318713 and AM774400.
    * The original cDNA AF017788 differs by 1 nt: H69Y, inside the FnIII domain, 4 residues before the N73
      sequon.
    * The genome and three GenBank entries agree, but Y69 is read-supported on 22-28 % of fragments in the three
      genotypes with usable depth (two Mexican, one Peruvian), the fraction expected of one copy in four or five: in
      those genotypes it is a paralogous sequence variant of a collapsed TSOL18 copy, not a cDNA error. It was not seen
      in a second Peruvian genotype (0/13) or in Zambian material, so the Y69 copy may be absent from some isolates
      (`results/read_based/SUMMARY.md` §4; `r2_variant_counts_summary.tsv`).
  * **TSOL16A:** identical to AY147841/3. TSOL16B (AY147842) differs at T37M/Y38H; a copy carrying these two coding
    differences is on 20-33 % of fragments in the five libraries (3/8 in Peru genotype 2), collapsed onto the single
    assembled TSOL16 locus: this confirms the two *tsol16* genes of Gauci & Lightowlers 2003 (the third, synonymous
    difference of AY147842 is in no read; `results/read_based/SUMMARY.md` §4).
  * **Tso31:** all four assemblies are identical to:
    * the Peruvian cDNAs and gene (AY752889-92, DQ861410);
    * 10 Peruvian partial sequences (MK421576-85).
  * **TSO45:** only the TSO45-4 gene record (AF267124, Mexico; GenBank title 'TSO45-4B (TSO45-4) gene') is identical
    (to the TSO45-4-type two-FnIII product TsM_001089500 over residues 1-180).
    * The Mexican and Chinese TSO45-A/B transcripts are 94-99.5 % identical to genomic copies
      (TSO45-1A: 2 nt, E20K/E91K).
    * This is paralogue diversity, not isolate variation at one locus. Of the >= 5 published TSO45 genes
      (Gauci et al. 2001) only TSO45-4 (AF267124) is present at >= 99 % identity; the others are absent or collapsed in
      all four assemblies.
* **Epitopes.**
  * Kyngdon et al. 2006 (PMID 16629704) report one dominant linear epitope on TSOL18 and two on TSOL45-1A. The
    residue ranges are not in the abstract, were **not verified** and are not plotted.
  * Protective pig antibodies to TSOL18 are mainly conformational (PMID 20500670).
  * Phage-display mimotopes do not match the linear TSOL18 sequence (PMID 20177903).
  * Apart from the H69Y paralogous sequence variant (inside the FnIII domain; on a minority of reads, not seen in
    every genotype), the TSOL18 protein shows no read-supported difference; whether H69Y is epitope-relevant cannot be
    said (epitope residues not verified).

## 5. Outside Taeniidae: searches, detection limit and what absence means

* **Species searched** (`absence_statement_by_species.tsv`; data level):
  * Hymenolepididae: H. microstoma (proteome + chromosome-level genome), H. diminuta (two annotations +
    chromosome-level genome), H. nana (proteome + scaffold genome);
  * Dipylidiidae: D. caninum (unannotated contig-level genome); Anoplocephalidae: M. expansa (unannotated
    scaffold genome); Mesocestoididae: M. corti (proteome + genome); Diphyllobothriidea: S. solidus (genome);
  * non-cestodes (proteomes): S. mansoni, S. mediterranea, M. lignano, human, pig.
* **Result: no OAF gene or OAF locus in any of these 12 species** (`absence_statement_by_species.tsv`,
  `extra_species_family_counts.tsv`, `family_counts_by_species_r1.tsv`).
  * D. caninum: the row of the absence table is after removal of 659 contigs (2.50 Mb, 2.3 % of the assembly) of
    T. multiceps sequence (`results/conservation/dcaninum_contamination/dcan_contamination_summary.tsv`; S1-23): they
    are almost identical to T. multiceps over their full length (median identity 0.9992, median aligned fraction 1.0),
    whereas size-matched windows of the remaining D. caninum contigs barely align to T. multiceps (8 of 659 windows);
    their GC (43.7 %) matches T. multiceps (43.8 %), not the rest of the assembly (46.7 %). On all contigs the search
    finds 5 OAF and 4 oncA-like loci, all on those contigs; on the remaining contigs 0
    (`absence_statement_by_species.tsv`, `extra_species_family_counts.tsv`).
  * The oncA-like group does reach outside Taeniidae: M. corti 5 genes and 9 ORF-level loci, S. solidus 3
    disrupted loci (`absence_statement_by_species.tsv`, `family_copy_number.tsv`).
* **New Taenia genomes** (`extra_species_family_counts.tsv`): T. crassiceps proteome 19 OAF / 11 oncA-like
  genes; OAF loci (miniprot and ORF-only) T. pisiformis 275, T. hydatigena 715, T. crassiceps 114, in arrays of
  up to 47, 53 and 22 loci. T. hydatigena (Illumina + Hi-C assembly) has 2-3 times more OAF loci than the other
  Taenia genomes; haplotig duplication was not tested and may inflate this count.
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
* **Calibration of the rule** (`detection_limit.tsv`, rows `rule = frozen_rule_r1_family_rule`; Fig. F):
  * Simulated divergence of known units: 90 % / 50 % recall at 1.5 / 2.195 substitutions per site (45.3 % /
    37.0 % identity); 50 % point per type: 18K 2.2, 16K 2.278, 45W_d1 2.0, 45W_d2+Tso31 2.265, EG95+oncB 2.0. A
    human generic FnIII unit is never called OAF at any simulated distance (0 / 570).
  * Leave one type out (its units removed from the reference): 18K 28 / 29, 16K 12 / 12, 45W_d1 46 / 46,
    45W_d2+Tso31 117 / 125, EG95+oncB 212 / 243 still called OAF. Leave one genus out: Taenia 545 / 666,
    Echinococcus 102 / 105, Hydatigera 87 / 90 family units recovered. Recall is high because the pooled OAF
    reference bridges the types: TSOL18 is still called OAF without any 18K reference unit.
  * A profile of a single type does not bridge that way: with the 18K type removed, TSOL18 scores 15.4 bits
    (E = 0.0064) against the best remaining per-type HMM (`recall_vs_identity.tsv`).
* **Expected distance of an outgroup orthologue** (`divergence_reference_points.tsv`, `detection_limit.tsv`;
  recall with uncertainty from round 2: `r2_recall_statement.tsv`, `r2_recall_pairs.tsv`, `r2_recall_curve.tsv`):
  * Within-genus OAF orthologues evolve 6.47 x faster than genome-wide single-copy orthologues of the same
    species pair (FnIII units, median of 20 pairs, IQR 4.96-9.26; 7 species pairs, range 2.39-18.61); the 18-kDa
    type 14.88 x (2 pairs only). The pooled median equals the Tso31 median because the two central pooled pairs
    are the two central Tso31 pairs ((6.463 + 6.480) / 2 = 6.471); it is not a copying error.
  * Applied to the genome-wide T. solium-H. microstoma distance (0.5193 substitutions per site) this gives 3.36
    substitutions per site (IQR 2.58-4.81) for an OAF orthologue at the Taeniidae-Hymenolepididae split, beyond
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
  recognition; for the 18-kDa type they carry no information. Independent of sequence recall, at the three array
  positions tested - two shared by Taenia and Echinococcus (SG023, SG129) and the 45W/Tso31 array shared among
  Taenia species (SG001) - the bracketed H. microstoma interval (10-15 anchors; 140-604 kb; 13-60 genes) contains
  no family locus, no gene with an FnIII-like signal and no six-frame hit above 11.1 bits: positional evidence for
  absence at these three positions; a dispersed, diverged homologue cannot be excluded (§6;
  `r2_synteny_positional_absence.tsv`). The frozen reference component contains taeniid
  units only, but its edge is a band (§1), and membership of the M. corti group is undecided by sequence and by
  predicted structure (below; §8).
* **Sub-threshold candidates (listed, not called)** (`nontaeniid_OAF_like_candidates.tsv`,
  `nontaeniid_OAF_like_candidates_extra_species.tsv`, `nontaeniid_candidate_bridging.tsv`):
  * M. corti: six paralogues (MCU_013283, MCU_000941, MCU_014664, MCU_005639, MCU_013220, MCU_005641) carry a
    unit whose top class is OAF at 14.3-29.3 bits, below the 32-bit floor; three have a DeepSig signal peptide;
    MCU_005639 and MCU_005641 are neighbours, and MCU_013283 neighbours the oncA-like MCU_013284. MCU_000941 and
    MCU_013220 also carry an oncA middle unit and are counted as oncA-like genes. Group-HMM searches, bridging
    through homologues and HMM-HMM comparison rank generic FnIII at or above the OAF for this group.
    **Membership of the group is undecided by sequence and by predicted structure.** By sequence
    (`r2_boundary_mcorti_candidates.tsv`, status `undecided_by_sequence`): MCU_013283 (29.3 bits, margin 12.2) and
    MCU_000941 (28.4, margin 10.6) pass the margin and miss the 32-bit floor; MCU_005641 (14.3 bits, no other
    hit) passes the margin only for lack of a competing class, and the other three fail both; the group joins
    the prototypes at 29.8 bits once the bridging H. taeniaeformis unit is removed, falls inside the prototype
    cluster under average linkage but not under MCL (§1). By predicted structure (§8;
    `results/structure/verdict.tsv`): 5 of the 6 units have a confident model, none OAF-like and none
    generic-like (Delta -0.029 to +0.023), so undecided by structure.
  * Elsewhere the best OAF scores are 31.8 bits (human COL14A1, the OAF bottleneck unit), 29.5 (M. lignano),
    27.6 (pig), 25.5 (H. diminuta), 24.5 (H. nana), 24.2 (H. microstoma), 21.3 (D. caninum ORF); all except
    the M. lignano unit score higher against generic FnIII (`absence_statement_by_species.tsv`).

## 6. Array synteny (`synteny_arrays.tsv`, `synteny_anchors.tsv`, `synteny_groups.tsv`, `synteny_type_positions.tsv`, Fig. G)

* **Method** (`workflow/10_antigen_family/docs/r1_synteny_phylogeny.md`):
  * Array = family loci (OAF, OAF_oncA_mixed, oncA-like, FnIII-less; final classes) on one contig within 50 kb.
  * Anchors = flanking non-family genes of low-copy orthogroups: <= 2 copies in each of 9 annotated cestode
    genomes and present in >= 4 of them (4,931 orthogroups). A strict single-copy rule (2,929 orthogroups) left
    the gene-poor, paralogue-rich family regions without anchors. Family genes are never anchors; T. solium
    anchors are also located by miniprot.
  * Every array is placed on T. multiceps (chromosome-level) coordinates by projecting its anchors (>= 3 shared
    anchors, k = 3); overlapping placed intervals form a synteny group. Evidence per assembly: strong (>= 5 shared
    anchors with the T. multiceps array), moderate (3-4), weaker (projection only, inherited).
* **Numbers.** 1,102 arrays (T. solium 89-119 per assembly, T. saginata 159, T. asiatica 150, T. multiceps 124,
  H. taeniaeformis 199, E. granulosus 52, E. multilocularis 15); 239 placed on T. multiceps coordinates,
  forming 149 synteny groups, 23 of them with arrays from >= 2 assemblies; the other 863 arrays stay unplaced.
  T. solium: 16 of 403 arrays (18 of 481 loci) placeable (`synteny_arrays.tsv`, `synteny_groups.tsv`).
* **What positional evidence supports:**
  * **The 45W/Tso31 array is at one conserved position** (group SG001, T. multiceps LG1 2.16-2.42 Mb): the
    T. multiceps array (39 loci) and the T. saginata array (38 loci) share 6 anchors in the same order; single
    T. solium loci are placed there in the GCA Mexico (one 45W locus, 5 anchors) and WBPS assemblies (one
    unnamed OAF locus, 3 anchors); T. asiatica and H. taeniaeformis join only through 2 shared anchors (inherited;
    no positional evidence outside Taenia: the array is shared among T. multiceps, T. saginata and T. solium;
    `r2_synteny_groups_positional.tsv`). The
    corresponding intervals of E. granulosus (chr5 13.25-13.35 Mb), E. multilocularis (scaffold_03) and
    H. microstoma (HMN_02 7.08-7.69 Mb) contain no family locus of any class and no ORF hit
    (`synteny_outgroup_intervals.tsv`).
  * **A deep array of unnamed OAF genes shared by Taenia and Echinococcus** (SG023, T. multiceps LG1
    68.6-69.0 Mb): T. multiceps 17 loci, E. granulosus 5 and E. multilocularis 4 loci placed by bracketing
    anchors (12 and 14 shared anchors, order concordance 1.0), plus T. saginata, T. asiatica and T. solium
    arrays. This is the positional evidence that OAF arrays predate the Taenia-Echinococcus split. The
    H. microstoma interval of this group (HMN_04 24.24-24.38 Mb, bracketed) contains no family locus and no ORF
    hit (`synteny_outgroup_intervals.tsv`).
  * **Group SG129** (T. multiceps LG5 14.64-15.52 Mb) holds the T. multiceps arrays with the solitary 18K copy
    (Tm5G011555) and the 4 T. multiceps loci of clade E (§7). It corresponds to E. granulosus chr9
    4.43-4.66 Mb (three arrays, 6 loci, 14 shared anchors, order concordance 1.0, inverted). These E. granulosus
    loci are OAF under the final rule (unnamed); they are **not** the Echinococcus members of clade E, which lie
    elsewhere (E. granulosus chr7 and E. multilocularis scaffold_07, groups SG077/SG078;
    `synteny_type_positions.tsv`). The H. taeniaeformis row of SG129 is inherited (2 anchors); the bracketed
    E. multilocularis interval (scaffold_08, 141 kb, 18 anchors) contains no family locus (two genes with a Pfam fn3
    domain), so the Echinococcus evidence at SG129 is E. granulosus only (`r2_synteny_positional_absence.tsv`).
  * Groups with OAF loci at positional rows (evidence reference / strong / moderate) of >= 2 genera: 2 (SG023,
    SG129; Taenia + Echinococcus); counted over all rows 3 (SG001 adds H. taeniaeformis, inherited, 2 anchors). No
    group has a positional Hydatigera row (3 of 149 groups have a Hydatigera row at all: SG001 and SG129 inherited,
    SG049 projection only). With oncA-like loci at positional rows of >= 2 genera: 1 (SG118, T. multiceps LG5
    4.39-4.74 Mb, Taenia + E. granulosus, 16 shared anchors), unchanged under the strict rule; both: 0
    (`r2_synteny_groups_positional.tsv`, `synteny_groups.tsv`).
* **OAF and oncA-like arrays are mostly at separate positions:** 760 arrays contain only OAF, 320 only oncA-like
  and 22 both; of the 149 placed groups, 85 contain only OAF, 57 only oncA-like and 7 both (`synteny_arrays.tsv`).
* **What cannot be tested:**
  * Positional orthology of the named 18-kDa genes (TSOL18, TSA-18, To18 and the T. asiatica and
    H. taeniaeformis 18K loci) and of the 16-kDa genes: their arrays have no anchor; only the T. multiceps 18K and
    16K arrays are placed (`synteny_type_positions.tsv`).
  * The T. solium positions of TSOL18, TSOL16, the Tso31/TSO45 array and the clade-E loci L064, L076, L077, L122:
    all on arrays with 0 anchors (`synteny_arrays.tsv`).
  * The E. granulosus EG95 array on chr4 (arrays egra:A017-A027, 14.01-17.19 Mb, 7 EG95-labelled and 8 unnamed
    OAF loci) lies in an anchor-free terminal block: the last anchors on chr4 are at 12.10-12.33 Mb and the
    chromosome is 18.68 Mb long (`synteny_anchors.tsv`, `synteny_arrays.tsv`). `synteny_groups.tsv` groups these
    arrays (SG060) with Taenia oncA-like loci through the anchors at the block edge; that is co-linearity of the
    block edge, **not** positional orthology, and no positional statement is made for the EG95 array. Such rows
    carry `evidence_strength = block_edge_only` (no anchor inside the arrays and the nearest anchor more than
    1 Mb away; 7 rows, all E. granulosus). The other
    EG95-labelled E. granulosus loci are placed only by one-sided projections, in groups of E. granulosus alone.
* **Outgroup intervals** (`synteny_outgroup_intervals.tsv`, `synteny_outgroup_fn3_genes.tsv`,
  `r2_synteny_outgroup_summary.tsv`): an interval was found for 140 of the 149 groups in H. microstoma (63 bracketed
  group rows = 27 distinct intervals) and for 15 in M. corti (10 bracketed = 5 distinct intervals, all without
  signal-peptide gene, FnIII-like gene, family locus or hit; 130 predicted beyond a scaffold end). No interval
  contains a candidate (small secreted gene with an FnIII-like signal) or a family locus of any class; 16
  H. microstoma group intervals have a six-frame hit >= 10 bits (bracketed: 12 group rows = 4 distinct intervals,
  maximum 22.1 bits). The nearest non-candidates are
  H. microstoma HmN_003039290 / HmN_003039320 (418 aa each, signal peptide, 6 exons, no Pfam domain at the
  gathering threshold) in the interval of group SG078; they exceed the 300-aa limit of a candidate. The M. corti
  sub-threshold genes of §5 lie on scaffolds without anchors (MCU_013283, MCU_013284, MCU_013220, MCU_014664) or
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

## 7. Phylogeny (`phylogeny_r1_*`; figure `phylogeny_r1_tree_figure.*`)

* **Data** (`phylogeny_r1_tips.tsv`; `data/antigen_family/phylogeny_r1/input_final/`): 1,208 FnIII units (718 OAF
  units incl. published named sequences, 471 oncA-like and 19 human generic FnIII context units) → 518 tips after
  de-replication (98 % identity over >= 90 % of the shorter unit within species and role; oncA-like context
  thinned at 60 %): 405 OAF tips representing 705 genes/loci, 94 oncA-like and 19 generic tips. T. solium is
  represented by one assembly (WBPS): units of the other three assemblies are attached to the WBPS unit of the same
  isolate orthogroup or a >= 98 %-identical unit; 29 tips without a WBPS counterpart are kept and flagged.
  Truncated units (coverage < 0.7) were excluded: 90 OAF and 122 oncA-like units
  (`data/antigen_family/phylogeny_r1/input_final/excluded_units.tsv`).
* **Runs** (`phylogeny_r1_runs.tsv`, `phylogeny_r1_rf.tsv`): MAFFT L-INS-i, MUSCLE 5 and FAMSA × trimAl gappyout /
  gt 0.5 (6 alignments), IQ-TREE ModelFinder + 1000 UFBoot + 1000 SH-aLRT, plus a PMSF LG+C20 mixture run on the
  MAFFT gappyout alignment = 7 runs.
  * 91-101 columns, 0 constant; every ModelFinder run chose JTT+R5 (1,041 free parameters, 10.31-11.44 per
    column); tree length 185.3-200.4 substitutions per site; 48-58 zero-length terminals; 9-12 sequences fail the
    composition test.
  * This is a short, saturated alignment with ~10 parameters per column. The PMSF likelihood is not comparable
    with the ModelFinder runs.
  * Normalised Robinson-Foulds distance between runs 0.146-0.278.
* **Stability rule:** a clade is stable if it is recovered in all 7 runs with SH-aLRT >= 80 and UFBoot >= 95 in
  every run. Of 932 distinct splits, 152 are stable, 56 of them with >= 4 tips (`phylogeny_r1_splits.tsv`).
* **Reference clades, by verdict** (`phylogeny_r1_clade_stability.tsv`):
  * **Stable:** the 16-kDa orthogroup (7 tips); **clade E** (26 tips of unnamed OAF units of E. granulosus,
    E. multilocularis, H. taeniaeformis and four Taenia species incl. T. solium L064, L076, L077, L122). Clade E
    contains neither EG95 nor EM95, and its Taenia and Echinococcus members lie at different genomic positions
    (T. multiceps SG129; Echinococcus SG077 / SG078, placed only by block-edge co-linearity or projection; §6,
    `r2_phylogeny_stable_bipartitions.tsv`). The T. solium-only clade of partial models (6 tips standing for 15 loci of the
    four assemblies) is stable too; it may be a T. solium-specific group or the same few genes counted in several
    assemblies, and is not interpreted as an expansion.
  * **Recovered in all 7 runs, support below the threshold:** the 18-kDa clade (6 tips; min SH-aLRT 93.8 /
    UFBoot 92), the oncB clade (min 63.8 / 78), the 45W/Tso31 second-unit (d2) clade (min 17.5 / 31). The d2
    reference clade includes the four Tso31 second units; the 45W second units alone form a stable clade (35 tips,
    min 98.0 / 99), and the Tso31 first and second units each form a stable clade (below).
  * **Not recovered in every run:** the 45W/Tso31 two-domain clade (5 of 7), its first-unit (d1) clade (5 of 7),
    Tso31 (5 of 7), the EG95/EM95 vaccine-gene clade (6 of 7), the oncA N/C and middle-unit subclasses (5 of 7
    each).
  * **The tree does not resolve the position of the family among FnIII domains:** in three runs the smallest group
    containing all 405 OAF tips also contains context units - 2 in FAMSA gappyout and in FAMSA gt50 (the oncA-like
    units of two OAF + oncA proteins, T. asiatica TASs00209g09139 158-224 and T. multiceps Tm4G010476 335-397) and
    27 in MUSCLE gt50 (25 oncA-like units and 2 human titin (TTN) FnIII units)
    (`r2_phylogeny_reference_clade_checks.tsv`).
* **Species-restricted stable clades** (stable splits of one species with >= 3 tips): T. solium 6 (nested,
  3-6 tips), H. taeniaeformis 2, E. granulosus 1, E. multilocularis 1 (`phylogeny_r1_splits.tsv`). They are listed,
  not interpreted.
* **OAF units of multi-domain proteins** (70 ingroup tips, `phylogeny_r1_flagged_tip_placement.tsv`): none has a
  context unit in its sister group in any run; 34 have a sister split stable in all runs. The OAF unit of
  TsM_000955400 (locus tsol_wbps:O167) has as sister group the OAF units of TASs00375g10204, TASs00723g11229 and
  TSAs00136g09226 in all 7 runs, joined by Tm5G011556 and Tm5G011744 in 5; that of TsM_001066600 (O170) has
  TASs00937g11650, Tm5G011557, TSAs00802g12218 and TSAs01121g12599 in all 7 runs, with a stable split.
* **What the tree does not resolve:** the backbone (relationships among types, and of the OAF to the oncA-like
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
  TSA-9, TSO45-1A and the TSO45-4 gene AF267124; min 98.0 / 99), the first units of Tso31 (S037: 5 tips, four Taenia species;
  99.9 / 100) and the second units of Tso31 (S049: 4 tips, four Taenia species; 100.0 / 100). Not supported: the
  18-kDa type (recovered in 7 of 7 runs, minimum UFBoot 92, below the pre-set criterion; the only stable split with
  18K tips is a 2-tip pair, T. multiceps + T. pisiformis), the 45W first units (only part of them, 11 tips, form a
  stable clade), EG95/EM95 (no stable split contains any of the 5 EG95/EM95 tips) and oncB (S096: the published oncB
  and one H. taeniaeformis unit, one species). Clade E carries no named type.
* oncA-like-only stable splits: 9 within Taenia, 1 of one species; 8 of the 10 contain tips that stand for units of
  several species (context thinning at 60 %), so their composition partly reflects the thinning.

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

## What the data support

1. **A discrete FnIII unit family, found in every taeniid gene set examined, with a boundary band.** In a
   clustering that does not use family labels, the named OAF types join each other at 55-81 bits; OAF units form
   one single-linkage cluster without non-taeniid units at every threshold in (31.8, 55.0] bits; generic FnIII
   domains and a group of small M. corti proteins approach the family at 28-32 bits (the 31.8-bit level is set by
   one H. taeniaeformis unit that the rule leaves unassigned). Taenia counts do not move with the floor (25-35
   bits) or the margin (0-20 bits); 361 of 371 members are OAF throughout floors 28-40 x margins 5-15; 437 of 449
   proteome OAF units score >= 40 bits (§1).
2. **Size.** 16-86 OAF genes per taeniid proteome, most of them `divergent_unnamed`; the named vaccine-antigen
   types are a minority. The oncA-like group is separate by sequence, also expanded in Taenia, and linked to the
   OAF by 24 mixed-architecture gene models (§3).
3. **TSOL18 expression and annotation.** TSOL18 has replicated spliced egg reads (1,798 / 3,856 unique fragments on
   the coding and 3'-UTR introns of the curated model; 1,200 / 2,334 on its coding introns)
   and at most 0.59 TPM in 31 cyst libraries; spliced reads support the curated 130-aa structure. The WBPS19 model
   is contradicted (acceptor shifted by 5 nt; it reads through the stop codon across a 3'-UTR intron: 151 aa), and
   GenBank has no correct model (TSMEX_007196 is a fusion with the downstream gene) (§2).
4. **The published TSOL18 and TSOL16 variants are paralogous sequence variants in the genotypes where they are
   seen:** H69Y (TSOL18) and the two coding differences of TSOL16B are on a minority of reads of collapsed copies;
   Y69 was not seen in a second Peruvian genotype, so copy content may differ between isolates. The reads find no
   homozygous difference between the Mexican and the Peruvian genotype in any family CDS (about one is expected by
   chance) (§4; `results/read_based/SUMMARY.md` §4, §9).
5. **Annotation and curated models disagree often, RNA settles few cases.** Of the 15 loci with a complete curated
   model, 12 WBPS19 models differ from the homology model; RNA validates the correction at 2 (TSOL18; Tso31 by the
   published cDNAs only), supports the WBPS model against the curated one at 3, contradicts both at 2 and part of
   the WBPS model at 1; 4 differ without RNA evidence (`results/integrated/gene_models/wbps_vs_curated_summary.tsv`).
   The earlier "egg reads do not fit the models" observation holds at TSOL18 (WBPS model contradicted); at TSOL16
   the spliced egg reads lie on a 3'-UTR junction outside the CDS model, and Tso31 has no egg read at all (§2).
6. **The rule calls no held-out non-member and is sensitive near known members:** 0 / 2,509 units of non-cestode
   species each held out of the floor derivation (one-sided 95 % upper bound 0.12 %), 0 calls in 200 random half
   hold-outs, 0 / 1,537 units of five outgroup gene sets never used (0.19 %); 0 / 1,265 units of non-taeniid
   cestode proteomes (0.24 %; calls outside Taeniidae, not provably false calls); 50 % recall down to ~37 %
   identity (§5).
7. **Some OAF arrays predate the Taenia-Echinococcus split.** Two OAF arrays (SG023, SG129) each sit at one
   anchor-defined position in Taenia and Echinococcus (12-14 shared anchors, conserved order), so part of the arrays
   predates the split of the two genera; the 45W/Tso31 array is shared among T. multiceps, T. saginata and
   T. solium. At these three positions the bracketed H. microstoma interval (10-15 anchors, 140-604 kb) has no family
   locus, no FnIII-like gene and no six-frame hit above 11.1 bits: positional evidence for absence at these
   positions (a dispersed, diverged homologue cannot be excluded). No positional evidence for Hydatigera (§6).
8. **Stable bipartitions of a 7-run tree matrix:** 152 of 932 splits are stable (140 OAF-only): 98 span >= 2 Taenia
   species only, 5 span genera (3 Taenia + Hydatigera, 2 with all three genera), 33 are species-specific, 4 contain
   the two Echinococcus species only; stable named-type clades: 16-kDa, 45W second units, Tso31 first and second
   units (§7).

## What the data do NOT allow one to claim

* **That the OAF is absent outside Taeniidae or Taeniidae-restricted.** It was not detected, but an orthologue
  diverged at the family's median rate to the Taeniidae-Hymenolepididae split would be found with a predicted
  probability of 5 % (95 % bootstrap interval 1-16 %; 0.4-29 % over the inter-quartile range of rates; 0-94 % for
  a single homologue), under four stated assumptions (§5).
* **That the OAF is "taeniid-specific" or "of the Taeniidae" as a statement of absence.** Membership of the
  M. corti group is undecided by sequence and by predicted structure (§5, §8).
* **That the OAF is the only FnIII group expanded in Taeniidae** — the oncA-like group is expanded as well (§3).
* **That the OAF and oncA-like groups form one super-family**, or that they are unrelated (§3). By predicted
  structure, oncA-like units are not closer to OAF units than to generic FnIII units (38 of 43 confident units
  generic-like, 0 OAF-like; §8).
* **A copy number for any type from the assemblies**, or single-copy status of TSOL18/TSOL16: the T. solium
  assemblies are contig-level and collapse near-identical copies (read depth shows collapsed multi-copy arrays:
  TSOL18 unit 4.5, TSOL16 contig 4.1 copies per haploid genome; §3), and the T. multiceps 18K block may be a
  misjoin (§3). No contraction in T. solium can be inferred.
* **Named-type labels as clades.** `named_type_call` is a similarity label (§3).
* **Copy numbers from the T. hydatigena assembly** before haplotig duplication is excluded (§5).
* **Allelic variation between Mexican and Peruvian parasites from the assemblies:**
  * assembly differences are at or below the same-isolate assembly-error floor; the reads find 4 non-coding
    homozygous differences between the genotypes and one deletion (L013) only (§4);
  * within collapsed loci, "allele of one copy" and "copy gain or loss" cannot be distinguished, even with reads;
  * the two Peruvian assemblies share a worm, and their BioSample labels are inconsistent.
* **Stage specificity or expression levels of any member:**
  * the parasite signal of the 2 × 2 stool-derived egg libraries is mostly unevenly amplified genomic DNA (< 1 % of
    exon fragments spliced), so only spliced reads count, and they show presence in eggs for TSOL18 and a few other
    members, not egg specificity (`results/expression/SUMMARY.md` §1, §5);
  * exon RPM in eggs is not evidence (e.g. TSOL16 0.15 vs 82 RPM, TsM_001089600 0 vs 64 RPM);
  * the cyst libraries were subsampled to 8 M pairs;
  * zero egg reads (e.g. Tso31) is not evidence of no expression in oncospheres.
* **Relationships among the named types, the order or timing of duplications, or "independent expansion" of a
  type in any species.** The backbone of the tree is unresolved, the tree does not resolve the position of the
  family among FnIII domains, the 45W/Tso31 clade and its d1 subclade are not recovered in every run, and the
  alignment (91-101 columns) is short and saturated (§7). Species-restricted stable clades are not evidence of
  expansion.
* **One TSOL18-type orthologue per Taenia species** (an artefact of collapsed identical units; §3) or orthology
  between named types.
* **Positional orthology** of TSOL18, TSA-18, To18 or the 16-kDa genes, of the T. solium Tso31/TSO45 array, or of
  the E. granulosus EG95 array: the former have no anchors, the EG95 array lies in an anchor-free block (§6). Clade E
  is not an EG95/EM95 group: it contains neither EG95 nor EM95, and its Taenia and Echinococcus members lie
  at different genomic positions (§6, §7).
* **Cross-genus orthology of arrays from the tree, or a shared array position in Hydatigera:** no stable
  cross-genus clade has members of two genera at the same synteny position, Hydatigera members cannot be placed,
  and no synteny group has a positional Hydatigera row (§6, §7).
* **Absence from H. microstoma at positions other than the three tested, or from H. diminuta** (not tested
  positionally); a dispersed, diverged homologue is not excluded at the tested positions either (§6).
* **Absence of the OAF from non-cestode or non-taeniid genomes not searched**; S. solidus and M. corti are
  fragmented assemblies (§5).

## Literature relied on

* **Verified** (PubMed abstract and/or GenBank record read):
  * Gauci & Lightowlers 2003, Mol Biochem Parasitol 127:193 (PMID 12672528): tsol16/tsol18 genes;
    conserved modular exon structure; two tsol16 genes.
  * Gauci et al. 2001, Mol Biochem Parasitol 112:173 (PMID 11223124): TSO45 genes have 4 exons; >= 5 genes;
    alternative splicing; signal peptide, GPI-like C-terminus, FnIII.
  * Mayta et al. 2007, Mol Biochem Parasitol 156:154 (PMID 17850901): Tso31 is 253 aa with 2 FnIII
    domains and 4 exons.
  * Vargas-Calla et al. 2019, Parasitol Res (PMID 30627807): Tso31 is identical in 10 Peruvian worms.
  * Waterkeyn et al. 1995 and 1997, Mol Biochem Parasitol (PMIDs 8577320, 9178269): the T. ovis 45W family
    has 4-6 genes with conserved intron/exon structure.
  * Chow et al. 2001, Mol Biochem Parasitol 118:83 (PMID 11704276): the eg95 family has >= 7 genes; EG95 has
    a signal peptide, FnIII and a GPI motif.
  * Korhonen et al. 2022, Commun Biol 5:199 (PMID 35241789): chromosome-scale E. granulosus G1 genome
    localising the Eg95 family. That the WBPS PRJNA754835 assembly used here is this genome is assumed; the
    paper's gene count was not read.
  * Gonzalez et al. 2011, Mol Biochem Parasitol 176:131 (PMID 21232558): 18 kDa/HP6 gene structure is the
    same across taeniids; TSOL18 is conserved among T. solium isolates.
  * Parkhouse et al. 2008, Parasitol Res 102:921 (PMID 18214543): Venezuelan TSOL18/HP6-Tsol.
  * Kyngdon et al. 2006, Parasite Immunol 28:191 (PMID 16629704): linear epitopes exist.
  * Parasite Immunol 2010;32:399 (PMID 20500670): TSOL18 antibodies are conformational.
  * Jabbar et al. 2010, Parasite Immunol (PMID 20691020): TSOL16/18/45 and TSA9/18 localise to
    penetration-gland cells.
  * Gauci et al. 2012, Vaccine 30:3824 (PMID 22521850): TSOL16 is protective.
  * Gonzalez et al. 2007, Parasitol Res (PMID 17048003): T. saginata Ts45W genes have 4 exons in a tandem
    multigene family.
* **Unverified:**
  * the exact linear-epitope residues of TSOL18 and TSOL45-1A (Kyngdon 2006);
  * the TSOL18 isolate panel of Gauci, Ito & Lightowlers 2006 (PMID 16298439): no abstract was available,
    and its TSOL18 sequences appear not to be deposited (only COX1 records are linked);
  * the geographic origin of AF017788, KY270461 and AY14784x, which the GenBank records do not state.

## Failed or substituted steps

* **Clustering layout.** A CLANS-like force-directed layout collapsed into one blob and was replaced by t-SNE
  (perplexity 30, seed 1) for Fig. E.
* **HMM-HMM comparison.** hhalign (HH-suite) does not read HMMER models, so every reference in the M. corti
  comparison was given as a multiple alignment instead of the module's HMMs.
* **Genome searches were not re-run.** The round-0 miniprot query set and loci were kept and re-classified;
  final-OAF loci outside the round-0 core set have no curated model and no RNA-seq summary.
* **Not done:** haplotig / read-depth tests in T. hydatigena
  and T. multiceps; shuffled-genome nulls for the 15-22-bit ORF fragments of non-taeniid genomes; dN/dS (PAML
  is installed in `adhesome-antigen` but was not run).
* **Mixture model.** A full LG+C20 mixture run with ultrafast bootstrap was not completed for time; the PMSF
  approximation (LG+C20 site profiles on a guide tree) was run instead on one alignment.
  MUSCLE 5 was installed into `adhesome-antigen` for the tree matrix (env `adhesome` has MUSCLE 3.8 only).
* **Synteny anchors.** A strict single-copy anchor rule left the family regions without anchors and was replaced
  by the low-copy rule (§6). A DNA-alignment placement was computed as an annotation-free fallback but not used:
  it agreed with the anchors on the T. multiceps chromosome for 5 of 21 arrays
  (`data/antigen_family/synteny/placement_crossvalidation.tsv`).
* **Distance references.** Dipylidiidae and Anoplocephalidae have no genome-wide reference here; the
  Taeniidae-Hymenolepididae value is used as a proxy for their expected orthologue distance.
* **Signal-peptide prediction.** DeepSig could not be installed in `adhesome-antigen` (it needs tensorflow
  2.2) and was used read-only from module 08's `adhesome-deepsig` env; SignalP 6 needs a licence; the second
  method is EMBOSS sigcleave plus an N-terminal hydrophobicity check.
* **jackhmmer** drifts into generic FnIII and was not used.
* **Round-0 candidate nomination** (still used for the miniprot queries) ran blastp on all candidates and
  phmmer only on the 115 ambiguous or no-hit cases, because phmmer on all 1,183 was too slow on the shared host.
* **RNA-seq.** Cyst libraries were aligned using the first 8 M read pairs only, and only to the WBPS assembly.
* **Comparator genome loci** are automated models: "complete" counts mean intact miniprot alignments, not
  curated genes, and several partial alignments inside one gene can inflate the totals slightly.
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
* **Round 2, synteny and phylogeny** (scripts 55, 56, `fig_r2_positional_absence.py`;
  `workflow/10_antigen_family/docs/r2_synteny_phylogeny.md`): tabulation of existing results only (no new search,
  alignment, tree or structure prediction; stability criterion unchanged). Not done: H. diminuta as a second outgroup
  interval (not in the orthology set, so no anchors); the interval six-frame search of 44 was not re-run (read from
  its output, `data/antigen_family/synteny/interval_contents.tsv`); no new structure predictions (all 12 eligible
  H. microstoma interval genes had been predicted in module 15). Hydatigera members cannot be placed (fragmented
  assembly), so cross-genus synteny of the Taenia + Hydatigera clades is untestable.

## For other analyses (hand-over)

| use | file (`results/antigen_family/`) | note |
|---|---|---|
| gene list | `family_union_genes.tsv` | OAF_member, OAF_oncA_mixed, oncA_like, family_associated_noFnIII, all 15 proteomes; filter on `family_class`. The 24 mixed genes are in both `proteome_family_members.tsv` and `proteome_oncA_like.tsv`; do not add those tables' counts |
| per-species counts | `family_counts_by_species_r1.tsv` + `extra_species_family_counts.tsv` | 15 proteomes; extra cestode proteomes and genomes |
| genome loci (final classes) | `locus_membership_r1.tsv` + `locus_membership_r1_supplement.tsv` | all classified loci of the 13 genomes; supplementary S### loci for members without a locus |
| loci with round-0 curation, isolate orthogroups, RNA-seq | `family_loci.tsv` | round-0 rows; use `in_final_OAF_set`; 290 final-OAF loci are only in `family_loci_r1_additions.tsv` |
| copy number per assembly and group | `family_copy_number.tsv` | miniprot loci + ORF fragments; not a gene count |
| presence/absence outside Taeniidae | `absence_statement_by_species.tsv` | with detection limit and predicted recall per species (round-1 point values; quote recall from `r2_recall_statement.tsv` with its interval) |
| detection limit | `detection_limit.tsv`, rows `rule = frozen_rule_r1_family_rule` | other rows are the raw-HMM calibration; held-out specificity in `r2_heldout_specificity.tsv` |
| round-2 numbers | `r2_key_numbers.tsv` | name, value, definition, source table of every round-2 number quoted here and in `results/structure/SUMMARY.md` |
| tree | `phylogeny_r1_clade_stability.tsv`, `r2_phylogeny_stable_bipartitions.tsv` | quote only stable clades (`verdict = stable`; every stable split with composition in `r2_phylogeny_stable_bipartitions.tsv`, counts in `r2_phylogeny_stable_bipartition_counts.tsv`); trees: `phylogeny_r1_*.treefile` |
| synteny | `synteny_groups.tsv`, `synteny_type_positions.tsv`, `r2_synteny_groups_positional.tsv` | count cross-genus groups only from positional rows (evidence reference / strong / moderate): `r2_synteny_groups_positional.tsv`; the `genera_with_OAF` column of `synteny_groups.tsv` counts all rows. SG060 (E. granulosus EG95 array with Taenia oncA-like loci) is block-edge co-linearity, not positional orthology |
| outgroup intervals at the tested positions | `r2_synteny_positional_absence.tsv`, `r2_synteny_interval_genes.tsv` | SG001, SG023, SG129 in H. microstoma and M. corti (+ Echinococcus at SG001, SG129); all groups: `r2_synteny_outgroup_summary.tsv` |
| schema changes for downstream scripts | `r1_schema_changes.tsv` | readers outside module 10 that break or change meaning |

* **Presence calls independent of database size:** `blast_presence_bitscore_rethreshold.tsv` and
  `blast_presence_rethreshold_summary.tsv` re-threshold the module-09 DIAMOND presence calls to one database
  size (module 09 itself unchanged); 4 union-family T. solium genes change from absent to present in one species
  each (TsM_000794200 human, TsM_000742100 M. lignano, TsM_000085200 and TsM_000551900 pig).

## Files

Round-0 files that are unchanged and still valid are marked (r0).

* **Rule and units:** `fn3_units.tsv`, `fn3_unit_clusters.tsv`, `fn3_cluster_summary.tsv`,
  `fn3_type_bottlenecks.tsv`, `seed_graph_bottlenecks.tsv`, `fn3_group_discreteness.tsv`,
  `fn3_reference_vs_clusters.tsv`, `fn3_rule_cluster_concordance.tsv`, `unit_margin_distribution.tsv`,
  `membership_margin_sweep.tsv`, `membership_minscore_sweep.tsv`, `membership_Z_effect.tsv`,
  `figE_fn3_unit_clustering.*` (+ `figE_fn3_unit_clustering_data.tsv`, `figE_panelC_data.tsv`); parameters in
  `workflow/10_antigen_family/r1_family_rule.tsv` and `r1_named_type_label.tsv`.
* **Seeds and profiles (r0):** `family_seed_set.tsv`, `uniprot_candidates_excluded.tsv`, `OAF_subfamilies.hmm`,
  `OAF_FN3.hmm`, `jackhmmer_drift.tsv`.
* **Members (final rule):** `proteome_family_members.tsv`, `proteome_oncA_like.tsv`, `profile_specificity.tsv`,
  `family_union_genes.tsv`, `family_counts_by_species_r1.tsv`, `membership_old_vs_new.tsv`,
  `membership_named_cases.tsv`, `membership_wbps_gb_concordance.tsv`, `oaf_oncA_mixed_architecture.tsv`,
  `oaf_orthogroup_OG0000011_r1.tsv`, `oaf_unit_named_types.tsv`, `noFnIII_genomic_context.tsv`.
* **Loci and copy number:** `locus_membership_r1.tsv`, `locus_membership_r1_supplement.tsv`,
  `members_without_locus.tsv`, `family_loci.tsv` (55 round-0 columns (r0) + 9 final-rule columns),
  `family_loci_r1_additions.tsv`, `family_loci_r1_not_OAF.tsv`, `family_copy_number.tsv`,
  `family_copy_number_old_vs_new.tsv`, `type18_type16_copies_by_species.tsv`, `type18_type16_copies_detail.tsv`,
  `type18_type16_copy_pairs.tsv`, `type18_type16_array_structure.tsv`, `oaf_named_type_counts_by_species.tsv`,
  `phylogeny_tip_loci.tsv` (round-0 tree tips mapped to genes/loci), `figB_tsol_locus_map.*`
  (+ `figB_counts_data.tsv`, `figB_tracks_data.tsv`; drawn from the final classes).
* **Curated T. solium models and RNA-seq (r0; model evidence now in `results/integrated/gene_models/`, egg evidence
  in `results/expression/egg_evidence_family_loci.tsv` — egg exon RPM is not evidence):**
  `tsol_curated.gff3/.faa/.cds.fna`, `rnaseq_locus_support.tsv`,
  `rnaseq_intron_support.tsv`, `egg_transcript_models.tsv`, `figC_gene_structure_rnaseq.*`
  (+ `figC_gene_structures_data.tsv`).
* **Variation (r0; withdrawn as evidence about isolates, see §4 and `results/read_based/`):** `isolate_variation.tsv`, `isolate_variants_detail.tsv`, `figD_variant_map.*`
  (+ `figD_variant_map_data.tsv`).
* **Outside Taeniidae and recall:** `absence_statement_by_species.tsv`, `extra_species_family_calls.tsv`,
  `extra_species_family_counts.tsv`, `genome_search_extra_species_raw.tsv`, `nontaeniid_OAF_like_candidates.tsv`,
  `nontaeniid_OAF_like_candidates_extra_species.tsv`, `nontaeniid_candidate_bridging.tsv`,
  `recall_leave_one_out.tsv`, `recall_vs_identity.tsv`, `recall_simulated_divergence.tsv`,
  `divergence_reference_points.tsv`, `detection_limit.tsv`, `figF_recall_calibration.*`
  (+ `figF_recall_calibration_data.tsv`), `tsol_longread_check.tsv`.
* **Hand-over:** `blast_presence_bitscore_rethreshold.tsv`, `blast_presence_rethreshold_summary.tsv`,
  `r1_schema_changes.tsv`.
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
* **Predicted structure (module 15):** `results/structure/` (summary and file list: `results/structure/SUMMARY.md`).
* **Synteny:** `synteny_arrays.tsv`, `synteny_anchors.tsv`, `synteny_groups.tsv`, `synteny_type_positions.tsv`,
  `synteny_outgroup_intervals.tsv`, `synteny_outgroup_fn3_genes.tsv`, `figG_array_synteny.*`
  (+ `figG_array_synteny_data.tsv`).
* **Phylogeny:** `phylogeny_r1_tips.tsv`, `phylogeny_r1_runs.tsv`, `phylogeny_r1_rf.tsv`,
  `phylogeny_r1_clade_stability.tsv`, `phylogeny_r1_splits.tsv`, `phylogeny_r1_flagged_tip_placement.tsv`,
  `phylogeny_r1_<aligner>_<trim>.afa`, `phylogeny_r1_<run>.treefile` / `.contree`, `phylogeny_r1_tree_figure.*`
  (+ `phylogeny_r1_tree_figure_data.tsv`).
* **Round-0 inputs kept for scripts (not results to quote):** `tree_supported_clades.tsv` (read by
  `41_tip_loci.py`) and `phylogeny_tip_duplicates.tsv` (read by `41_tip_loci.py` and
  `45_phylogeny_r1_units_current.py`).
* **Superseded round-0 results:** moved to `superseded_round0/` (README there; round-0 tree, alignments, figure A,
  figure S); pristine round-0 copies in `data/antigen_family/round0_snapshot/`.
