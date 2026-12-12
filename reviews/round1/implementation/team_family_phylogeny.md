# Round 1 implementation — team "family definition and phylogeny" (WP-A, WP-C)

Scope: every row of `reviews/round1/triage/triage_final.tsv` with `work_package` in {WP-A, WP-C} and
`final_decision == implement_round1` (17 ids). Module revised: `workflow/10_antigen_family/`,
`results/antigen_family/`, `data/antigen_family/`, `manifests/antigen_genome_fetch_r1.tsv`.
Dates: 2026-12-11/12. Nothing was committed. No other module, `data/search/` or the running search was touched.

Where to read: results and limits in `results/antigen_family/SUMMARY.md`; re-run order in
`workflow/10_antigen_family/README.md`; methods and file schemas in `workflow/10_antigen_family/docs/r1_membership.md`,
`r1_recall_absence.md`, `r1_synteny_phylogeny.md`; pre-revision state in `data/antigen_family/round0_snapshot/`.

## 1. Result in brief (numbers first)

- **One membership rule, on FnIII units, without E-values.** 6,068 FnIII-like units were catalogued in 15 proteomes
  and reference sequences. A unit belongs to a group if its best hit among that group's reference units from *other*
  species scores at least the group's floor and beats every other class by more than 10 bits. Reference classes are
  not name-based: each is the largest single-linkage component around the prototype(s) that contains no unit from a
  non-cestode proteome. The level at which a non-cestode unit joins (L) is reported as the group's discreteness:
  OAF 31.8 bits, oncA N/C units 53.3, oncA middle unit 39.5.
- **The OAF is a discrete, taeniid-only cluster at the unit level.** Its eight named types (18K, 16K, 45W d1/d2,
  Tso31 d1/d2, EG95, oncB) join each other at 55–81 bits and join anything else (oncA, human FN1/titin, every
  non-taeniid unit) only at 31.8 bits. Between 35 and 50 bits single linkage gives one component of 709–752 units
  with no non-taeniid unit. This is seed-independent at the clustering step only: TSOL18 is not found by Pfam fn3
  at its gathering threshold, so unit *detection* still needs the family's own models.
- **OAF genes per proteome, round 0 → round 1 (of which canonical small antigens):** T. solium WBPS 34 → 42 (33),
  GenBank 31 → 38 (29); T. saginata 45 → 59 (35); T. asiatica 51 → 71 (45); T. multiceps 67 → 86 (58);
  H. taeniaeformis 28 → 36 (29); E. multilocularis 15 → 16 (13); E. granulosus 23 → 23 (22); 0 in every
  non-taeniid. The family is bigger because units are scored one by one: OAF units inside multi-FnIII proteins now
  count, and they are flagged as non-canonical.
- **oncA-like genes, round 0 → round 1:** T. solium 18 → 18; T. saginata 49 → 70; T. asiatica 40 → 47;
  T. multiceps 64 → 89; H. taeniaeformis 19 → 19; E. multilocularis 2 → 2; E. granulosus 13 → 13; M. corti 3 → 5;
  H. microstoma 0. **"The OAF is the only Taeniidae-specific expansion" is withdrawn.**
- **OAF and oncA-like are two groups by sequence, linked by architecture.** oncA never shares a cluster with an OAF
  type. It is less discrete than the OAF: its N/C unit type is taeniid-only only above 53 bits and below that joins
  receptor-type FnIII of all animals; its middle-unit type is cestode-wide (7 M. corti units). But 24 gene models
  (T. solium 3, T. saginata 6, T. asiatica 6, T. multiceps 5, E. multilocularis 1, plus the 3 GenBank twins) carry
  OAF unit(s) N-terminal to oncA units, and their best hits in other species have the same arrangement.
- **Outside Taeniidae: not detected, and absence cannot be claimed.** No OAF gene or locus passes the rule in 12
  non-taeniid proteomes/genomes, now including D. caninum, M. expansa, H. diminuta and H. nana. The rule has 0 false
  positives in 2,194 generic FnIII units and recovers a simulated diverged unit with 90 % / 50 % probability up to
  1.5 / 2.2 substitutions per site. An orthologue evolving at the family's own rate (6.5 × genome-wide) is expected
  at about 3.4 substitutions per site at the Taeniidae–Hymenolepididae split; predicted recall there is about 5 %
  (IQR 0.4–29 %), about 11 % for Mesocestoides, and about 0 for the 18-kDa type.
- **Contamination found:** the D. caninum assembly GCA_017562135.1 contains 659 contigs (2.5 Mb) that are
  ≥ 90 % identical to T. multiceps. All 5 OAF and 4 oncA-like loci in that assembly lie on them.
- **Copy number statements corrected.** T. multiceps has 12 near-identical To18-type loci, not one; 10 of them lie
  in a 5 + 5 palindromic block whose inverted half is bounded by two scaffold gaps. TSOL18 and TSOL16 are one locus
  per T. solium assembly, on 4.7–26 kb contigs, which cannot show single-copy status.
- **Phylogeny (7 runs: 3 aligners × 2 trimmings + one mixture-model run; 518 de-replicated tips):** only three of
  the predefined clades are stable — the 16-kDa orthogroup, the round-0 "EG95-type" clade of 26 units (which does not
  contain the EG95/EM95 vaccine genes), and a T. solium-only clade of partial models. The 18-kDa and oncB clades are
  recovered in every run but below the support threshold. The 45W/Tso31 clade and its d1/d2 subclades are not
  stable. The backbone is unresolved.
- **Synteny:** 1,102 arrays, 149 synteny groups, only 3 with OAF loci in more than one genus. The 45W/Tso31 array
  is positionally conserved within Taenia. One array of unnamed OAF genes is shared by Taenia and Echinococcus with
  12–14 anchors in conserved order. Positional orthology of the 18-kDa and 16-kDa genes cannot be tested (no
  anchors), and only 18 of 481 T. solium loci can be placed.

## 2. Status by triage id

| id | status | what was done | evidence |
|---|---|---|---|
| R1-04 (+ R3-40, R2-39, R2-06 membership part) | done | Whole-protein tests replaced by one unit-level rule with fixed bit thresholds, one enforced margin (10 bits), same-species references excluded (calls with and without are both stored), cestode FnIII in the background, explicit `architecture`, `canonical_small_antigen` and integrity flags. Applied to 15 proteomes and to the loci of 13 genomes (four T. solium assemblies). TsM_000308000 and TsM_000235800 now share one class (`family_associated_noFnIII`). Both WBPS/GenBank flips (C14) are resolved; 55 of 57 pairs agree, the other two are GenBank models lacking the OAF exon. | `r1_family_rule.tsv`, `22_classify_units.py`, `25_apply_rule.py`; `proteome_family_members.tsv`, `family_union_genes.tsv`, `locus_membership_r1.tsv`, `membership_old_vs_new.tsv`, `membership_wbps_gb_concordance.tsv`, `membership_named_cases.tsv`; tests `tests/test_r1_family_rule.py` (19), `tests/test_r1_tables.py` (9) |
| R3-40 | done | Margin sweep 0 / 5 / 10 / 20 bits and floor sweep 25 / 30 / L / 40 / 50 per species and group. OAF counts in every Taenia proteome do not move across the margin sweep; H. taeniaeformis 37 / 37 / 36 / 31; E. granulosus 23 / 23 / 23 / 21. | `membership_margin_sweep.tsv`, `membership_minscore_sweep.tsv`, `unit_margin_distribution.tsv` |
| R3-06 (+ R1-39 Z part) | done for module 10; hand-over table for module 09 | The rule uses no E-value. Under the round-0 rule 24 calls depended on per-proteome Z (9 OAF, 15 oncA-like). For the DIAMOND presence class of module 09 (not ours to edit) a database-size-independent re-threshold was computed: 1–2 calls per species change present → absent in four cestodes; absent → present 148 (M. lignano), 76 (human), 75 (pig), 30 (planarian). | `membership_Z_effect.tsv`; `blast_presence_bitscore_rethreshold.tsv`, `blast_presence_rethreshold_summary.tsv` (`39b_blast_presence_rethreshold.py`) |
| R1-01 (+ R2-20 boundary) | done; one sub-question unresolved | Bottleneck score linking each named type to every other type and to generic FnIII, at unit level and on the original whole-protein seed graph. The reviewer's figures are reproduced exactly (oncA 1.1e-12, TSOL18 1.8e-14 on the whole-protein graph); at unit level the picture differs (above). TsM_000495600: unit order OAF–generic–oncA–oncA; the same colinear model is in all four assemblies and its orthologues in four other species are also mixed, so there is no evidence of a merged model, but there are 0 spliced reads at the locus, so transcripts cannot confirm it. | `fn3_type_bottlenecks.tsv`, `seed_graph_bottlenecks.tsv`, `fn3_group_discreteness.tsv`, `oaf_oncA_mixed_architecture.tsv`, `membership_named_cases.tsv` |
| R1-02 | done | Family-agnostic clustering of all units: all-vs-all phmmer, MCL at inflation 1.4 / 2 / 4, single linkage at 11 thresholds, average linkage, 2-D embedding. Concordance of final classes with the clusters is tabulated. | `fn3_units.tsv`, `fn3_unit_clusters.tsv`, `fn3_cluster_summary.tsv`, `fn3_reference_vs_clusters.tsv`, `fn3_rule_cluster_concordance.tsv`, `figE_fn3_unit_clustering.*` |
| R1-05, R2-20 | done | oncA-like has its own rows with the same rule, per-10k normalisation and the same artefact checks as the OAF (exact duplicates, tandem arrays, split/merged flags). The union list for other teams is published. Naming of the family is left to the writing stage. | `family_counts_by_species_r1.tsv`, `proteome_oncA_like.tsv`, `family_union_genes.tsv` |
| R1-39, R2-38 | done | 18 vs 17 oncA-like: TsM_000958000 has no Pfam-A domain at the gathering threshold, so it is not in the canonical adhesome, and the master table adds non-adhesome rows only for core OAF loci. Unit count and outgroup description corrected in the new summary. OG0000011 re-described under the final classes (T. solium: 9 OAF, 3 mixed, 16 oncA-like, 2 generic, 1 none). | `membership_named_cases.tsv`, `oaf_orthogroup_OG0000011_r1.tsv` |
| R2-39 | done (classification); tree placement not stable | TsM_000955400 (434 aa, 8.3 kb from TSOL18): unit order OAF–generic–generic; its N-terminal unit is an OAF unit (nearest named type 18K). It is an OAF member flagged non-canonical. In the tree its sister group is recovered in 5 of 7 runs. | `membership_named_cases.tsv`, `phylogeny_r1_flagged_tip_placement.tsv` |
| R2-06 (membership part) | done | Genomic context of the FnIII-less genes: TsM_000235800 is an independent gene (own introns with 324 and 468 spliced egg reads, no OAF locus within 20 kb); TsM_000308000 is part of the unannotated OAF locus L071; TsM_000501100 is part of locus L004; the T. multiceps one is unresolved. | `noFnIII_genomic_context.tsv` (`29_noFnIII_context.py`) |
| R1-03 | done | Leave-one-type-out and leave-one-genus-out recall at proteome and genome level, for the round-0 rule, for raw HMM thresholds and for the frozen rule; simulated divergence; false-positive controls; family rate from one-to-one orthologues; predicted recall at the expected distance. | `recall_leave_one_out.tsv`, `recall_vs_identity.tsv`, `recall_simulated_divergence.tsv`, `divergence_reference_points.tsv`, `detection_limit.tsv`, `figF_recall_calibration.*` |
| R2-22, R1-23 | done in the triaged form (no OrthoFinder re-run) | Seven genomes downloaded with verified checksums: D. caninum, M. expansa, T. pisiformis, T. hydatigena, T. crassiceps, H. diminuta (chromosome-level GCA_056153285.1; second annotation from WBPS), H. nana. Uniform genome search (miniprot + six-frame HMM) and frozen classifier on proteomes and loci. | `manifests/antigen_genome_fetch_r1.tsv`; `extra_species_family_calls.tsv`, `extra_species_family_counts.tsv`, `absence_statement_by_species.tsv`, `nontaeniid_OAF_like_candidates*.tsv`, `nontaeniid_candidate_bridging.tsv` |
| R1-12 (round-1 part) | done | NCBI Assembly, SRA and ENA searched again on 2026-12-12: no long-read T. solium assembly or genomic run. T. pisiformis, T. hydatigena and T. crassiceps were searched at genome level in this round; adding them to the synteny analysis is left for round 2 as triaged. | `tsol_longread_check.tsv`, `extra_species_family_counts.tsv` |
| R1-13 | done | "One TSOL18-type gene per Taenia genome" removed. Every tip of the old tree is mapped to the genes it stood for (348 tips = 422 units). Copies are counted from loci. C27 in `results/integrated/consistency_issues.tsv` must be corrected by the integration team (resolved in the wrong direction). | `phylogeny_tip_loci.tsv`, `type18_type16_copies_by_species.tsv`, `type18_type16_array_structure.tsv`, `oaf_named_type_counts_by_species.tsv` |
| R1-16 (round-1 part) | done; full mixture model substituted | De-replication to one T. solium assembly and 98 % clusters with counts kept per tip; 3 aligners × 2 trimming regimes; ModelFinder; LG+C20 by the PMSF approximation on one alignment; UFBoot + SH-aLRT; clade stability across runs. Felsenstein/TBE bootstrap and the structure-guided alignment are round 2 as triaged. | `40_phylogeny_r1.py`, `43_run_tree_matrix.sh`, `47_phylogeny_r1_units_final.py`; `phylogeny_r1_{tips,runs,rf,clade_stability,splits,flagged_tip_placement}.tsv`, trees, alignments, `phylogeny_r1_tree_figure.*` |
| R1-18 | done; several named types cannot be placed | Arrays, flanking low-copy anchors, synteny groups on T. multiceps coordinates, outgroup intervals in H. microstoma and M. corti with six-frame HMM search. Structure prediction of interval genes is round 2. | `42_synteny.py`, `44_outgroup_intervals.py`, `46_outgroup_fn3_gene_check.py`; `synteny_{arrays,anchors,groups,type_positions,outgroup_intervals,outgroup_fn3_genes}.tsv`, `figG_array_synteny.*` |

## 3. Key numbers, old → new

### Genes per proteome (`family_counts_by_species_r1.tsv`, `extra_species_family_counts.tsv`)

| proteome | OAF old | OAF new | canonical small antigen | with generic FnIII units | OAF + oncA in one model | oncA-like old | oncA-like new | FnIII-less | OAF / oncA-like per 10k genes |
|---|---|---|---|---|---|---|---|---|---|
| T. solium WBPS | 34 | 42 | 33 | 9 | 3 | 18 | 18 | 3 | 34.0 / 14.6 |
| T. solium GenBank | 31 | 38 | 29 | 9 | 3 | 17 | 17 | 3 | 32.1 / 14.3 |
| T. saginata | 45 | 59 | 35 | 12 | 6 | 49 | 70 | 0 | 44.8 / 53.2 |
| T. asiatica | 51 | 71 | 45 | 14 | 6 | 40 | 47 | 0 | 53.3 / 35.3 |
| T. multiceps | 67 | 86 | 58 | 14 | 5 | 64 | 89 | 1 | 68.8 / 71.2 |
| H. taeniaeformis | 28 | 36 | 29 | 5 | 0 | 19 | 19 | 0 | 30.9 / 16.3 |
| E. multilocularis | 15 | 16 | 13 | 1 | 1 | 2 | 2 | 0 | 15.0 / 1.9 |
| E. granulosus | 23 | 23 | 22 | 1 | 0 | 13 | 13 | 0 | 23.0 / 13.0 |
| M. corti | 0 | 0 | – | – | – | 3 | 5 | 0 | 0 / 3.4 |
| H. microstoma, S. mansoni, S. mediterranea, M. lignano, human, pig | 0 | 0 | – | – | – | 0 | 0 | 0 | 0 / 0 |
| T. crassiceps (new) | – | 19 | 11 | 0 | 2 | – | 11 | 0 | 18.0 / 10.4 |
| H. diminuta (two annotations), H. nana (new) | – | 0 | – | – | – | – | 0 | 0 | 0 / 0 |

The 24 mixed genes are in both member tables, so the two columns must not be added.

### Genome loci (`family_copy_number.tsv`, `locus_membership_r1.tsv`, `extra_species_family_counts.tsv`)

| genome | round-0 core loci (complete) | final OAF miniprot loci (complete) | + OAF ORF-only fragments | final oncA-like miniprot loci |
|---|---|---|---|---|
| T. solium WBPS | 52 (15) | 71 (19) | 17 | 33 |
| T. solium GCA Mexico | 57 (19) | 81 (23) | 23 | 40 |
| T. solium Huancayo | 43 (14) | 59 (16) | 13 | 25 |
| T. solium pooled Peru | 45 (16) | 57 (17) | 15 | 28 |
| T. saginata | 115 (39) | 142 (41) | 25 | 126 |
| T. asiatica | 124 (36) | 163 (42) | 24 | 99 |
| T. multiceps | 152 (55) | 198 (51) | 36 | 163 |
| H. taeniaeformis | 16 (0) | 20 (0) | 146 | 28 |
| E. multilocularis | 12 (10) | 15 (12) | 10 | 4 |
| E. granulosus | 45 (24) | 49 (25) | 32 | 15 |
| H. microstoma, M. corti, S. solidus | 0 | 0 | 0 | 0 / 0 (9 ORF-only) / 3 |
| T. pisiformis (new; all loci) | – | 275 | (165 of them ORF-only) | 140 |
| T. hydatigena (new; all loci) | – | 715 | (394) | 318 |
| T. crassiceps (new; all loci) | – | 114 | (64) | 61 |
| D. caninum, M. expansa, H. diminuta, H. nana (new) | – | 0 | 0 | 0 |

The locus set (ids, miniprot queries) is the round-0 one, re-classified. 48 round-0 core rows are no longer OAF
(40 have no FnIII unit, 8 are ambiguous). 290 final-OAF loci have no curated model. 18 supplementary loci
(`<assembly>:S###`) were added for members that had no locus. T. hydatigena has about three times the loci of the
other Taenia genomes; duplicated haplotypes in that 309-Mb assembly were not tested.

### Calibration (`detection_limit.tsv`, `recall_leave_one_out.tsv`, `divergence_reference_points.tsv`)

| quantity | round 0 | round 1 |
|---|---|---|
| False positives of the rule | not measured | 0 / 2,194 generic FnIII units; 0 / 868 reversed; 0 / 868 shuffled |
| Recall of a simulated diverged unit | not measured | 90 % to 1.5 and 50 % to 2.2 substitutions per site (about 45 % and 37 % identity) |
| Leave-one-type-out recall | round-0 rule: 18K 9/26, 16K 22/24, 45W + Tso31 96/115, EG95 107/117, oncB 8/12 | frozen rule: 18K 28/29, 16K 12/12, 45W d1 46/46, 45W d2 + Tso31 117/125, EG95 + oncB 212/243 |
| Leave-one-genus-out recall | round-0 rule: Taenia 334/416, Echinococcus 46/53, Hydatigera 22/47 | frozen rule: Taenia 545/666, Echinococcus 102/105, Hydatigera 87/90 |
| Family rate relative to genome-wide single-copy orthologues | not measured | 6.5 × (IQR 5.2–8.0) from one-to-one orthologues; 18-kDa about 15 × (2 pairs) |
| Expected orthologue at the Taeniidae–Hymenolepididae split | not stated | 3.4 substitutions per site (IQR 2.6–4.8); predicted recall 5.1 % (0.4–28.7 %); Mesocestoides 11.1 % |

The reviewer's observation holds for single-type profiles: with the 18-kDa type held out, the best per-type profile
scores TSOL18 at 15.4 bits (E = 0.0064 at Z = 12,000; reproduced by the lead). Under the frozen rule the pooled unit
reference bridges the types: TSOL18 is still called OAF at 53.7 bits through a Hydatigera unit when every 18-kDa
reference unit is removed. The limiting factor for absence is therefore divergence since the split, not the type.

### Phylogeny (`phylogeny_r1_runs.tsv`, `phylogeny_r1_clade_stability.tsv`, `phylogeny_r1_rf.tsv`)

| | round 0 | round 1 |
|---|---|---|
| Tips | 348 (73 T. solium tips from four assemblies; 74 exact duplicates dropped silently) | 518: 405 OAF tips standing for 705 genes or loci, 94 oncA-like, 19 generic FnIII; one T. solium assembly, 27 flagged tips from loci found only elsewhere |
| Analyses | 1 (MAFFT, trimAl gappyout, JTT+R5) | 7 (MAFFT / MUSCLE 5 / FAMSA × gappyout / gt 0.5, all JTT+R5; LG+C20 PMSF on one alignment) |
| Alignment | 96 columns, 0 constant | 91–101 columns, 0 constant; 10.3–11.4 parameters per column; tree length 187–200 |
| Agreement between runs | – | normalised Robinson–Foulds 0.146–0.278 |
| "Supported" groups | 188 nodes in one tree | 152 of 932 splits stable in all runs (56 with ≥ 4 tips) |
| 18-kDa clade | supported; "one gene per Taenia species" | in 7/7 runs, minimum UFBoot 92: below the threshold; copies counted from loci |
| 16-kDa clade | supported | stable |
| 45W/Tso31 clade, d1, d2, Tso31 | supported; interpreted as ancient duplication and independent expansions | recovered in 5/7, 5/7, 7/7 (UFBoot down to 31), 5/7 runs: not stable; no interpretation |
| "EG95-type" clade (26 units) | supported; "EG95 type present in the common ancestor" | stable, but it does not contain the EG95/EM95 vaccine genes (their own clade: 6/7 runs) and its Taenia and Echinococcus members are not syntenic |
| OAF as a whole against context units | not tested (4 human outgroup units) | monophyletic in 4 of 7 runs |

### Synteny (`synteny_groups.tsv`, `synteny_type_positions.tsv`, `synteny_outgroup_intervals.tsv`)

1,102 arrays (loci within 50 kb); 239 placed on T. multiceps coordinates in 149 groups; 23 groups span more than one
assembly; 3 have OAF loci in at least two genera, 1 has oncA-like loci in at least two genera, none has both.
Only 22 arrays and 7 groups contain both OAF and oncA-like loci. T. solium: 16 of 403 arrays (18 of 481 loci)
placeable. Outgroup intervals found for 140 of 149 groups in H. microstoma and 15 in M. corti; no candidate in any.

## 4. New or changed conclusions

1. **Family identity.** The recognisable family is a discrete cluster of FnIII units that contains taeniid
   sequences only. This rests on clustering that does not use the seeds, but on unit detection that does.
2. **Family size.** 16–86 OAF genes per taeniid proteome, of which 13–58 have the canonical small-antigen
   architecture. Most are not close to any named antigen (300 of 371 genes are `divergent_unnamed` by the
   similarity label). OAF units also occur in multi-FnIII proteins, including TsM_000955400 next to TSOL18.
3. **The oncA-like group is a second FnIII group expanded in Taenia** (47–89 genes in three Taenia species against
   2 and 13 in Echinococcus). It is not Taeniidae-specific in the way the OAF is: one unit type has M. corti members
   and the other grades into receptor-type FnIII of other animals. OAF and oncA units are combined in one conserved
   gene in several species. Whether the paper treats them as two families or as one family with a mixed-architecture
   member is a naming decision; the data give two sequence groups.
4. **"Absent outside Taeniidae" becomes "not detected outside Taeniidae".** With a predicted recall of about 5 %
   for an orthologue diverged at the family's own rate, the searches cannot distinguish absence from divergence
   beyond recognition. Six M. corti paralogues score 14–29 bits to OAF units (below the 32-bit floor); profile
   bridging and profile–profile comparison give no sign that they are closer to the OAF than to generic FnIII. They
   are listed as candidates for structure comparison, not as members.
5. **Copy number.** No statement of "one gene per genome" for any named type. T. multiceps may have 3 to 12 To18
   copies depending on whether the gap-bounded palindrome is real. T. solium copy number of TSOL18 and TSOL16 is
   unknown (short contigs; two tsol16 genes are published).
6. **Phylogeny.** Stable: the 16-kDa orthogroup, clade E (the round-0 "EG95-type" clade) and one T. solium-only
   clade of partial models. Nothing is said about the order or timing of duplications, about independent
   expansions, or about orthology between named types. The round-0 statements on the d1/d2 duplication, on
   species-specific 45W expansions and on an EG95 type in the common ancestor of Taenia and Echinococcus are removed.
7. **Synteny.** Positional evidence that the family predates the Taenia–Echinococcus split comes from one array of
   unnamed OAF genes (12–14 shared anchors). The Echinococcus counterpart of the T. multiceps 18-kDa/clade-E region
   is a group of unnamed OAF loci on E. granulosus chr9, not the Echinococcus members of clade E. The E. granulosus
   chr4 EG95 array lies in a 6.35-Mb anchor-free block, and the other EG95-labelled loci (chr2) are placed only by
   one-sided projections into groups that contain E. granulosus alone, so no positional statement is possible for
   the EG95 genes. Co-linearity of the chr4 block edge with Taenia oncA-like loci is not positional orthology.
8. **A reviewer premise that changed.** "A homologue as diverged as TSOL18 is from EG95 would be missed" is true
   for the round-0 profiles and not for the frozen rule (section 3). The conclusion the reviewers wanted — absence
   needs a stated detection limit and is weak — stands, for a different reason.

## 5. Schema and semantic changes for the integration team

Full list with readers in other modules: `results/antigen_family/r1_schema_changes.tsv`.

- **Same name, new schema and meaning:** `proteome_family_members.tsv`, `proteome_oncA_like.tsv`,
  `profile_specificity.tsv`, `family_copy_number.tsv`. Columns removed include `best_subfamily_hmm`,
  `best_core_bits`, `core_minus_background_bits`, `confidence`, `category`, `subfamily`, `genome_core_loci_*`. New
  columns include `family_class`, `architecture`, `canonical_small_antigen`, `unit_order`, `integrity_flags`,
  `call_depends_on_same_species_exclusion`, `nearest_named_type`, `named_type_call`.
- **Same name, columns added only:** `family_loci.tsv` keeps its 954 rows and 55 columns byte-identical and gains
  nine `_r1` columns. It is still the round-0 locus set; the complete final list is `locus_membership_r1.tsv` plus
  `locus_membership_r1_supplement.tsv`.
- **Will fail on a re-run (missing columns):** `workflow/11_integration/02_antigen_reconcile.py`, `04_build_master.py`,
  `07_consistency_checks.py`, `08_key_numbers.py`; `workflow/12_reads/12_copy_number.py`.
- **Will run but on a different gene set:** readers that use only tag and gene id (modules 06, 08, 09, 11, 12, 14).
  The member table has 371 rows instead of 294.
- **Double membership:** 24 mixed genes are in both member tables.
- **Synteny table:** in `synteny_groups.tsv` only rows with `evidence_strength` = `strong`, `moderate` or `reference`
  are positional evidence. `block_edge_only` (7 rows, all E. granulosus, among them the chr4 EG95 array in SG060)
  and `projection_only` are not.
- **Use these files:** gene list `family_union_genes.tsv`; counts `family_counts_by_species_r1.tsv` and
  `extra_species_family_counts.tsv`; absence `absence_statement_by_species.tsv`; detection limit `detection_limit.tsv`
  (rows with rule = `frozen_rule_r1_family_rule`); tree `phylogeny_r1_clade_stability.tsv`; synteny
  `synteny_groups.tsv`, `synteny_type_positions.tsv`.
- **Round-0 rule kept only as candidate nomination:** `04b_family_members.py` now writes to
  `data/antigen_family/search/round0_rule/` and never to `results/`. Its query file defines the locus ids, so it was
  not changed (md5 identical). `15_compile_tables.py` no longer writes `family_copy_number.tsv`; run
  `28_locus_tables_r1.py` after it.
- **Retired:** `12_phylogeny.py`, `fig_tree.py`, `fig_specificity.py` moved to
  `workflow/10_antigen_family/superseded_round0/`. Twelve result files moved to
  `results/antigen_family/superseded_round0/`: `oaf_fn3.treefile`, `oaf_fn3_tree.iqtree`,
  `oaf_fn3_alignment.{mafft,trim}.fasta`, `phylogeny_tip_metadata.tsv`, `phylogeny_alignment_stats.tsv`,
  `figA_fn3_tree.{pdf,png}`, `figA_tree_tips_data.tsv`, `figS_family_specificity.{pdf,png}`,
  `fig_specificity_data.tsv`. `tree_supported_clades.tsv` and `phylogeny_tip_duplicates.tsv` stay in
  `results/antigen_family/` as round-0 inputs of `41_tip_loci.py`; they are not results any more.
  `workflow/11_integration/09_inventory_manifest.py` still points at the old figA/figS paths.
- **Items the integration team must correct in its own files:** C27 (wrong direction), C14 (resolved), C15 (members
  without loci: now `members_without_locus.tsv`), the heading and claim "only Taeniidae-specific expansion", and
  every count in `antigen_family_counts_by_species.tsv` and `key_numbers.tsv`.
- **Environment:** `adhesome-antigen` gained hhsuite 3.3.0 and muscle 5.3; spec, lock and explicit files re-exported.

## 6. For round 2

- **R1-20 / R2-51 (structures):** candidate list ready — the six M. corti paralogues and their orthogroup relatives,
  two H. microstoma genes, 20 small secreted genes of unknown function in the H. microstoma syntenic intervals, the
  OAF units of multi-FnIII proteins, the mixed OAF + oncA genes. Structure is the only way left to test the
  M. corti candidates and the OAF–oncA relationship.
- **R1-16 final tree, R1-21, R2-23, R2-34:** expect few clades. Clade names must not use "EG95-type" for clade E.
  The R2-23 result ("the three Taenia antigen types are not EG95 orthologues; T. solium has EG95-type genes") does
  not survive in that form: clade E is stable but excludes the EG95 vaccine genes and is not syntenic between genera.
  Three published 45W sequences (45W-4, -6, -5/7) are missing from the reference set and should be added.
- **R1-11 (haplotigs):** first test is the T. multiceps To18 palindrome bounded by scaffold gaps; then T. hydatigena
  (715 loci). T. asiatica 18-kDa copies differ in their flanks and are distinct.
- **R1-17 (duplication timing):** cross-genus polarity exists for two synteny groups only; no timing claims.
- **R1-19 / R2-45 (selection):** one-to-one orthologue sets are ready from the rate analysis (16-kDa in 7 Taenia
  species, 18-kDa in 5, Tso31 in 4). The 18-kDa type evolves about 15 × the genome-wide rate on two pairs.
- **R1-12 / R1-18 extension:** T. pisiformis (chromosome-level) and T. hydatigena loci are called and can enter the
  synteny analysis; T. crassiceps is annotated and can be added to the orthology set.
- **Gene models (WP-E):** 290 final-OAF loci without curated models (`family_loci_r1_additions.tsv`); L071 with
  TsM_000308000; L004 with TsM_000501100.
- **Read-based work (WP-B):** depth at TSOL18, TSOL16 and the collapsed TSO45 copies remains the only way to copy
  number in T. solium.

## 7. Failed, substituted, not verified

- **Genome searches were not re-run.** Loci of the 13 original genomes were re-classified; members without a locus
  were added as supplementary loci. Proteins over 450 aa were never miniprot queries, so no locus is "mixed".
- **Full LG+C20** was too slow (7–8 h at one thread); the PMSF approximation was used. Its likelihood is not
  comparable with the JTT+R5 runs. Felsenstein bootstrap was not run.
- **CLANS** is not installed; the embedding is t-SNE on bit-score distances.
- **Seed independence** holds for clustering, not for unit detection.
- **Same-species exclusion** changes the class of 28 genes; all become "ambiguous" and are flagged.
- **Rate extrapolation** rests on few orthologue pairs at shallow splits and assumes a constant relative rate. The
  per-type simulation curves use 10 ancestors each.
- **Dipylidiidae and Anoplocephalidae** have no genome-wide distance reference; the Hymenolepididae value is used.
- **Not checked by hand:** the 169 + 37 sub-threshold non-taeniid units beyond their scores; the GenBank twin of
  TsM_000308000; read support for any new locus; T. hydatigena haplotigs.
- **TsM_000495600** as one gene: supported by conservation, not testable with the RNA-seq on disk.
- **Sections 2 and 4 of the SUMMARY** (curated models, RNA-seq, isolate variation) were not re-analysed; their
  membership-dependent counts were re-stated by a join.
- **Lead verification.** Re-run by the lead: both test files; the TSOL18 held-out profile scores; the D. caninum
  contamination (BLAST of one contig: 99.9 % to T. multiceps LG5); byte identity of the 55 round-0 columns of
  `family_loci.tsv`; cross-check of unit calls against the single-linkage components; table spot-checks for every
  work item. Reported by agents and not repeated by the lead: the byte-identical clean re-run of scripts 20–27
  (86 files), the positive controls of the genome locus builder, the tree runs themselves.
- **Figures** are generated from scripts and tidy data and were inspected (`figE`, `figF`, `figG`, `figB`, tree).
  They are working figures: tip labels in `phylogeny_r1_tree_figure.png` overlap in dense clades; polishing is
  the round-2 figure item (R2-34).
- **Determinism.** Two sources of run-to-run variation were found and removed during the round: thread-dependent
  MMseqs2 output order with unstable tie sorting (unit catalogue) and set-order tie breaking (synteny
  projections). After the fixes, scripts 20–27 reproduced 86 of 86 files byte-identically from an empty working
  directory, and the synteny tables are identical under different hash seeds (both reported by the agents).
- **Agent documents versus tables.** The integration check found seven places where the synteny/phylogeny method
  document disagreed with its own tables; all were resolved (six document errors, one table label). The SUMMARY is
  checked against the tables by `tests/check_summary_numbers.py` (174 checks pass); 66 lines with integers in the
  sections that were not re-analysed (curated models, RNA-seq, isolate variation, literature) are not covered.
- **Two rule iterations were needed.** The first version used MCL clusters as reference classes and a flat 25-bit
  floor; it called human insulin-receptor-type genes "oncA-like" and two M. corti proteins "OAF". Both were traced
  to the reference definition and the floor and removed by the outgroup-free component definition.

## 8. Resources

Four coding agents (membership; recall and extra genomes; synteny and phylogeny; integration), at most three at a
time, at most 4 threads in total, `nice -n 10`, no GPU. New data under `data/antigen_family/`: about 5.5 GB
(`r1` 1.9, `genomes_r1` 1.6, `r1_recall` 1.1, `genome_search_r1` 0.5, `phylogeny_r1` 0.3). Downloads: seven public
genomes with md5 verified against the source (`manifests/antigen_genome_fetch_r1.tsv`).
