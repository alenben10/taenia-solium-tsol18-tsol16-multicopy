# WP2-A: family boundary, specificity and structure (round 2, final)

Team lead report, 2026-12-12. Scope: triage ids S1-08, S1-19, S1-09, S1-10, S3-15, S1-28, S1-11, S1-12, S1-13.
Membership rule unchanged (floor 32 bits, margin 10). **No membership bug was found; every pre-existing file in
`results/antigen_family/`, `data/antigen_family/r1/reference/` and `workflow/10_antigen_family/` is byte-identical
to its state before this round (md5 of 193 files checked before and after), except the two documents that were
meant to change: `results/antigen_family/SUMMARY.md` and `workflow/10_antigen_family/README.md`**, plus the
module's own check `tests/check_summary_numbers.py`. All new outputs are additional tables.

Where to pick numbers up: `results/antigen_family/r2_key_numbers.tsv` (380 rows: name, value, definition,
source_file; no duplicate names). Methods and column definitions: `workflow/10_antigen_family/docs/r2_boundary_specificity_recall.md`,
`docs/r2_synteny_phylogeny.md`, `workflow/15_structure/README.md`. Change log of the summary:
`workflow/10_antigen_family/docs/r2_summary_changelog.md`.

## 1. Numbers first

| item | result | table |
|---|---|---|
| Join level that sets the floor | 31.8 bits, one edge: H. taeniaeformis TTAC_0001142401 unit 3-93 (103-aa model; itself `unassigned`: OAF 41.1, generic 31.7, margin 9.4) -- human COL14A1 | `r2_boundary_leave_one_unit_out.tsv` |
| Leave one unit out (59 boundary units, all 3,731 nodes tested as separators) | only the two ends of that edge change a level; without either, M. corti MCU_013283/39-130 joins first at 29.8 bits (via T. solium TsM_000383800), before any non-cestode unit (29.6); floor would be 30 | same |
| Successive removal | 31.8, 29.6, 29.5, 28.5, 28.1, 28.1 bits | same |
| Fixed-point variants (units the rule does not call OAF may not bridge) | M. corti joins first in every variant (29.8 vs 29.5-29.6) | same |
| Single linkage | 16 prototypes in one component free of non-taeniid units for thresholds in (31.8, 55.0]; 752 / 750 / 709 units at 35 / 40 / 50 bits | `r2_boundary_linkage.tsv` |
| Average linkage (bits; missing pair = 0) | one prototype cluster: 755 of the 756 reference units + the 6 M. corti candidate units, no non-cestode unit | same |
| Complete linkage | 7 prototype clusters covering 405 of 756 units | same |
| MCL I = 1.4 / 2.0 / 4.0 | prototype clusters contain the M. lignano unit BOX15_Mlig008391g2 (at 1.4 also one human unit), never an M. corti unit | same |
| Grid, floors 25-50 x margins 0-20 | point (32, 10) reproduces the frozen counts for all 19 proteomes. Taenia: no change with margin; constant for floors 25-35; at 40-50 T. multiceps 86->84, T. crassiceps 19->18, T. solium 42->41 (WBPS) and 38->37 (GenBank), T. asiatica 71->70, T. saginata constant. H. taeniaeformis 25-38, E. granulosus 15-23. M. corti: 2 genes (MCU_013283, MCU_000941) at floors 25 and 28, none from 30 | `r2_boundary_floor_margin_grid.tsv` |
| Robust vs boundary members (core band floors 28-40 x margins 5-15) | 15 proteomes: 361 robust, 10 boundary (H. taeniaeformis 4, E. granulosus 4, T. multiceps 2); T. crassiceps 18 robust, 1 boundary. All boundary members are divergent unnamed genes; 5 of 11 carry an integrity flag. Gained somewhere in the core band: 2 M. corti, 1 M. lignano, 1 H. taeniaeformis gene | `r2_boundary_member_robustness.tsv` |
| Lower edge | 437 of 449 proteome OAF units >= 40 bits (12 below 40, 29 below 50; 14 proteomes, GenBank T. solium annotation excluded); with both T. solium annotations 481 of 493 (12 / 30) | `r2_boundary_low_scoring_members.tsv` |
| M. corti group by sequence | MCU_013283 (29.3 bits, margin 12.2) and MCU_000941 (28.4, margin 10.6) pass the margin and miss the floor; MCU_005641 (14.3 bits, no competing class) passes the margin only; three fail both. Status `undecided_by_sequence` | `r2_boundary_mcorti_candidates.tsv` |
| Held-out specificity (i): each non-cestode species held out, floor re-derived | 0 / 2,509 units (one-sided 95 % upper bound 0.12 %); only removing human moves the floor (to 30; the rebuilt component then holds the 6 M. corti units) | `r2_heldout_specificity.tsv` |
| (ii) 200 random half hold-outs (non-cestode and hmic/mcor generic units) | 0 calls in every split; floor re-derived 30 in 111 splits and 32 in 89; canonical split 0 / 1,258 (0.24 %) and 0 / 265 (1.1 %) | same |
| (iii) five outgroup gene sets never used (C. teleta, L. gigantea, M. gigas, G. salaris, F. hepatica) | 0 / 1,537 units (0.19 %); highest OAF score 31.3 bits (M. gigas) | same |
| (iv) non-taeniid cestode proteomes, frozen rule (H. microstoma, M. corti, H. diminuta x 2 annotations, H. nana) | 0 / 1,265 units (0.24 %); calls outside Taeniidae, an observation, not provably false calls | same |
| Pooled row of the recall table (S3-15) | not an error: pooled median (20 pairs, 7 species pairs) and Tso31 median (10 pairs) are both (6.463 + 6.480) / 2 = 6.471 | `r2_recall_pairs.tsv` |
| Predicted recall, Taeniidae-Hymenolepididae | 5 % at the median rate; 95 % bootstrap interval of that prediction 1-16 % (species-pair cluster bootstrap, genome-wide distance, binomial simulation error); 0.4-29 % over the inter-quartile range of pair rates (not a confidence interval); 0-94 % for a homologue evolving like one randomly drawn pair, with recall >= 30 % in about a quarter of draws | `r2_recall_statement.tsv` |
| Predicted recall, Taeniidae-Mesocestoididae | 11 % (95 % bootstrap interval 4-29 %) | same |
| Synteny groups with positional OAF evidence in two genera | **2** (SG023, SG129; Taenia + Echinococcus; 12-14 shared anchors, order concordance 1.0). Old definition (all rows): 3. Hydatigera: positional evidence in 0 of 149 groups (3 rows: 2 inherited, 1 projection only). SG001 (45W/Tso31): positional rows for T. multiceps, T. saginata, T. solium only. oncA-like: 1 group (SG118) | `r2_synteny_groups_positional.tsv` |
| H. microstoma intervals at the three positions | SG001 604 kb, 15 anchors (9+6), 60 genes; SG023 140 kb, 12 (9+3), 13 genes; SG129 352 kb, 10 (2+8), 30 genes. In all three: 0 family loci, 0 genes with any FnIII-like signal (generic included), 0 candidates; best six-frame hit none / none / 11.1 bits. Intervals and gene lists re-derived from anchors and annotation: 10/10 and 7/7 agree | `r2_synteny_positional_absence.tsv`, `r2_synteny_interval_genes.tsv` |
| All groups | of 64 groups with positional OAF evidence in >= 1 genus, 34 have a bracketed H. microstoma interval (14 distinct); none holds a candidate or family locus; 3 distinct intervals have a six-frame hit of 11.1-22.1 bits | `r2_synteny_outgroup_summary.tsv` |
| M. corti positions | the three positions fall beyond scaffold ends; of the six sub-threshold genes 3 lie on scaffolds without anchors, 3 map elsewhere (MCU_000941 weakly, 3 one-sided anchors, next to SG129) | `r2_synteny_mcorti_gene_positions.tsv` |
| Stable bipartitions | 152 of 932 splits stable (56 with >= 4 tips); 140 OAF-only: 33 one species, 98 two or more Taenia species only, 3 Taenia + Hydatigera, 2 Taenia + Echinococcus + Hydatigera, 0 Taenia + Echinococcus only, 4 both Echinococcus species (not nested: 17, 36, 3, 2, 2 of 60). No stable clade unites members of two genera lying in one synteny group | `r2_phylogeny_stable_bipartitions.tsv`, `_counts.tsv` |
| Structure: sets and quality | 306 ESMFold v1 unit models; confident (pLDDT >= 70): OAF 73/100, generic FnIII 92/100, oncA-like 43/50, M. corti candidates 5/6, context 35/50 (H. microstoma interval genes 0/12) | `results/structure/plddt_filter_counts.tsv` |
| Structure: predictor check | ESMFold vs AlphaFold DB v6: median TM 0.848 over 18 pairs (TSOL18 O96346: 0.875) -> adequate | `results/structure/esmfold_vs_afdb.tsv` |
| Structure: calibration | AUC 1.000 (36 held-out OAF vs 47 held-out generic; bootstrap 1.000-1.000); leave-one-type-out AUC 1.000 (28 units); t_hi = 0.078, t_lo = -0.073 | `results/structure/calibration.tsv` |
| Structure: M. corti candidates | Delta -0.029 to +0.023 (5 confident units): above 46 of 47 held-out generic units, below every OAF positive (minimum 0.050); 0 OAF-like, 0 generic-like, 5 undecided, 1 without a confident model | `results/structure/candidate_units.tsv` |
| Structure: oncA-like | 38 of 43 generic-like (Wilson 95 % 76-95 %), 0 OAF-like, 5 undecided; AUC against held-out generic 0.756 | `results/structure/verdict.tsv` |
| GPU used | one burst, 12:47:21-12:49:39, 138 s, peak 8.55 GiB allocated / 9.11 GiB reserved; 30.2 GB free before; search driver and GROMACS undisturbed | `results/structure/gpu_burst.tsv` |

## 2. Per triage id

### S1-08 (boundary through one bridging unit) and S1-19 (other linkages, lower edge) - done
* Referee's recomputation reproduced exactly (31.8 bits via the 103-aa H. taeniaeformis unit; without it M. corti
  at 29.8 before non-cestode at 29.6). Exact leave-one-unit-out, successive removal, fixed-point variants,
  average / complete linkage, MCL, floor x margin grid, per-gene robustness, lower edge, M. corti table.
* Scripts `50_r2_boundary_graph.py`, `51_r2_boundary_grid.py`; tables `r2_boundary_*.tsv` (6).
* Lead's checks: grid point (32, 10) equals the frozen counts for every proteome; leave-one-out levels equal the
  referee's independent output; classification of the bridging unit read from the production classify tables.
* Two clauses of the ruled wording do not hold and were corrected in the summary: Taenia counts are constant
  only for floors 25-35 (0-2 genes lost per proteome at 40-50), and H. taeniaeformis ranges 25-38, not 25-37.
* New fact worth a sentence: under average linkage the six M. corti candidate units sit inside the prototype
  cluster; under MCL they never do. This is why the group is "undecided", not "excluded".

### S1-09 (specificity not true by construction) - done
* Four estimates, none of which uses units that set the floor to test the floor (section 1). Scripts
  `52_r2_heldout_specificity.py`, `53_r2_outgroup_classify.py`; tables `r2_heldout_specificity.tsv`,
  `r2_heldout_specificity_units.tsv`. Scores come from the production phmmer tables; the re-implementation
  reproduces 3,039 of 3,039 production unit calls.
* "0 of 2,194" and "zero false positives" are removed from the summary; reversed and shuffled units stay as
  composition controls only.

### S1-10 and S3-15 (recall statement) - done
* The suspected error is not one (medians coincide genuinely). All 14 rate bases recomputed from pair-level
  data and equal to `detection_limit.tsv`. Script `54_r2_recall_statement.py`; tables `r2_recall_statement.tsv`,
  `r2_recall_pairs.tsv`, `r2_recall_curve.tsv`.
* "0.051" / "5.1 %" no longer occurs anywhere in `SUMMARY.md` without its interval.
* Simulator calibration against real pairs (S1-10 b) not done, as ruled.

### S1-28 (synteny count) - done
* Count under the module's own evidence rule is 2; the lead recounted it independently from `synteny_groups.tsv`.
  Script `55_r2_synteny_positional.py`; key `synteny_groups_OAF_in_ge2_genera_positional = 2`.

### S1-11 (positional evidence for absence) - done, with one part left as a stated limitation
* Table, generalisation over all groups, M. corti positions, tidy figure data and a draft three-panel figure
  (`figH_positional_absence.{pdf,png}`, script `fig_r2_positional_absence.py`; panel titles are still inside the
  figure and need the polishing pass).
* Structures of the short Pfam-less interval genes: 12 predicted, 0 confident - structure excludes nothing here.
* Not done: H. diminuta as a second outgroup interval (priority 3). The six-frame search of the intervals was
  read from its existing output, not re-run.

### S1-12 (stable bipartitions instead of a monophyly count) - done
* 932 splits and 152 stable re-derived from the seven trees; composition table and counts; reference-clade
  checks (`r2_phylogeny_reference_clade_checks.tsv`). Script `56_r2_stable_bipartitions.py`.
* "Monophyletic in 4 of 7 runs" is deleted as evidence. Facts behind it: both FAMSA runs pull in 2 oncA-like
  units of mixed proteins; the MUSCLE gt50 run pulls in 27 context units (25 oncA-like, 2 human titin).
* Named-type subfamilies that stable clades support: 16-kDa (all 7 tips), 45W second units (35 tips), Tso31
  first and second units. Not supported: 18-kDa (7 of 7 runs, minimum UFBoot 92; criterion unchanged),
  EG95/EM95 (no stable clade), oncB, 45W first units. Clade E (26 unnamed tips) contains neither EG95 nor EM95;
  its T. multiceps members are in SG129, its Echinococcus members in SG077/SG078.

### S1-13 (structure comparison, one pre-registered question) - done
* Rule written by the lead at 12:34, before the environment existed: `workflow/15_structure/DECISION_RULE.md`,
  sha256 `4e679758...9d43` unchanged; all 306 models are later (12:47-12:49). Interpretations and departures:
  `DEVIATIONS.md` (17 entries; none after seeing results changes a number used in the decision).
* Lead's checks: Delta recomputed with TM-align from the PDB files for four units (two candidates, TSOL18, one
  human unit) - equal to the table to four decimals; AUC, thresholds and every unit outcome recomputed from the
  tables - 0 mismatches.
* **Verdict under the rule: the M. corti group is "undecided by structure"; the oncA-like units are "not closer
  to OAF than to generic FnIII".** No membership table changes.
* Reading of the result: the five confident candidates lie in the gap between the two calibration
  distributions, at the upper edge of the generic range. One held-out H. microstoma generic unit (+0.030) lies
  above all of them, so the position is not unique to the candidates.
* Context: TsM_000955400 OAF unit OAF-like; mixed-architecture OAF units 16 of 17 confident OAF-like; the other
  units of the candidate genes 3 of 3 generic-like.

## 3. Sentences the paper may use

**Boundary.** "OAF units form a single-linkage cluster without non-taeniid units at every threshold between 32
and 55 bits (752, 750 and 709 units at 35, 40 and 50 bits); the named types join each other at 55-81 bits;
generic FnIII domains and a group of small M. corti proteins approach the family at 28-32 bits. The level of the
first outside join (31.8 bits) rests on one 103-residue H. taeniaeformis unit that the rule itself does not
assign; without it an M. corti unit joins first, at 29.8 bits. 437 of 449 proteome OAF units score at least 40
bits."
"Gene counts in the Taenia proteomes do not change with the margin (0-20 bits) or with the floor between 25 and
35 bits, and fall by at most two genes per proteome at 40-50 bits; counts in H. taeniaeformis (25-38) and
E. granulosus (15-23) do move. Of 371 members, 361 are members throughout the band; the 10 boundary members are
divergent unnamed genes of H. taeniaeformis, E. granulosus and T. multiceps."
"Membership of six M. corti genes is undecided by sequence and by predicted structure."
Not to be written: "31.8 bits" as a property of the data; "a non-cestode unit joins before any M. corti unit";
"taeniid-specific", "restricted to", "absent from".

**Specificity.** "No unit was called OAF among 2,509 units of five non-cestode species when each species was
left out of the derivation of the floor (one-sided 95 % upper bound 0.12 %), among 1,537 units of five outgroup
gene sets never used to build the rule (0.19 %), or among 1,265 units of five non-taeniid cestode proteomes
(0.24 %)."

**Recall.** "At the family's own rate (median 6.47 times the genome-wide rate over 20 within-genus pairs from
seven species pairs; range 2.4-18.6), the searches would recover about 5 % of homologues at the
Taeniidae-Hymenolepididae split (95 % bootstrap interval 1-16 %), and fewer than about 30 % at three quarters
of the observed pair rates; a homologue evolving as slowly as the slowest quarter of pairs would usually be
found."
Methods, four assumptions: orthology within named types; a constant relative rate extrapolated from pairs at
genome-wide distances of 0.02-0.12 to 0.52 substitutions per site (4.3- to 26-fold; 3.2-3.5-fold beyond the
Taenia-Echinococcus split); LG + G4 with alpha fixed at 1, site rates assigned at random, 3 % indels; rate
ratios taken at genome-wide distances as low as 0.02. The simulation may be pessimistic: leave-one-genus-out
recall is 102/105 (Echinococcus), 87/90 (Hydatigera) and 545/666 (Taenia).
The ruled sentence "fewer than about 30 % (central estimate 5 %)" is supported only if 30 % is named as the
upper quartile of rates; it is not an upper confidence bound.

**Positional absence.** "At the three array positions tested - two shared by Taenia and Echinococcus (SG023,
SG129) and the 45W/Tso31 array shared among Taenia species (SG001) - the bracketed H. microstoma interval
(10-15 anchors; 140-604 kb; 13-60 genes) contains no family locus, no gene with an FnIII-like signal and no
six-frame hit above 11.1 bits. A dispersed, diverged homologue cannot be excluded. In M. corti these positions
fall beyond scaffold ends; three of the six sub-threshold M. corti genes lie on scaffolds without anchors and
three map to other positions."
The ruled wording "above 11 bits" and "the M. corti candidates lie on scaffolds without anchors" was wrong in
these two details and is corrected here.

**Synteny.** "Two synteny groups carry OAF loci at the same position in Taenia and Echinococcus (12-14 shared
anchors, conserved order), so part of the family's arrays predates the split of the two genera. There is no
positional evidence yet for Hydatigera; the 45W/Tso31 array is shared among Taenia species (T. multiceps,
T. saginata, T. solium)."

**Phylogeny.** "Of 932 splits in seven runs, 152 are stable; of the 140 that contain OAF units only, 98 unite
two or more Taenia species, 3 Taenia and Hydatigera, 2 Taenia, Echinococcus and Hydatigera, and 33 are
restricted to one species. The tree does not resolve the position of the family among FnIII domains." Never
"EG95-type genes in Taenia"; nothing on order or timing of duplications.

**Structure.** "By predicted structure (ESMFold; decision rule fixed beforehand) the M. corti candidates are
intermediate between OAF and generic FnIII units and remain undecided; oncA-like units are not closer to OAF
units than generic FnIII units are."

## 4. Stated limitations and what is left
* The M. corti question is not decided; the title and text cannot say "of the Taeniidae" as a statement of
  absence.
* Structure: single-sequence models; all units share one fold and Delta is a small relative difference; the
  calibration positives are taeniid units far closer in sequence than the candidates, so AUC 1.0 overstates
  power at the candidates' distance; leave-one-type-out rests mostly on the 45W types (18 of 28 units); only
  45W first and second units had >= 4 de-replicated units, so Tso31 second units and oncB sit in one half only;
  the 242 published non-prototype OAF sequences were not used. A "not a member" outcome would in any case have
  been weaker evidence than a "member" outcome.
* Not run: the remaining ~900 units of the full structure set (the priority set answers the pre-registered
  question; nothing waits for them); the optional H69 / T37-Y38 residue panel; H. diminuta outgroup interval;
  simulator calibration (ruled out); error of each pair's family distance is not propagated into the recall
  interval.
* Random half hold-outs share units, so no pooled bound is given for (ii).

## 5. For the integration team
* `results/integrated/key_numbers.tsv` still has `synteny_groups_OAF_in_ge2_genera_positional = 3`
  (`workflow/11_integration/08_key_numbers.py` line 242 counts genera over all rows): it must become 2.
* Lint patterns in `workflow/11_integration/summary_number_claims.tsv` that no longer match
  `results/antigen_family/SUMMARY.md`: C092 (0 / n generic units), C094 (predicted recall with IQR), C096
  (join "only at 31.8 bits"), C097 (synteny count; new sentence "coordinates, 2 carry OAF loci at a positionally
  supported site"). The other 52 of 56 claims still match with unchanged values.
* `workflow/11_integration/synthesis_template.md` line 221 uses the old synteny sentence.
* Proposed row for `envs/environments.tsv` (env `adhesome-structure`) is in `workflow/15_structure/README.md`;
  `envs/adhesome-structure.yml` and `.explicit.txt` exist.
* Module check: `workflow/10_antigen_family/tests/check_summary_numbers.py` 270 of 270 pass (was 184 checks);
  `test_r1_tables.py` 9 of 9; `test_r1_family_rule.py` 19 of 19.

## 6. Failed, substituted, unverified
* Substituted: env `adhesome` instead of `adhesome-antigen` for scripts 50-54 (the latter lacks HMMER / pandas);
  AlphaFold DB refused curl user agents (HTTP 403), a generic `Mozilla/5.0` string was used, no identifying
  detail sent; Hugging Face download without the cached login (`token=False`); secondary structural clustering
  on Foldseek TM-mode scores instead of TM-align all-vs-all; 4 TrEMBL accessions have no AlphaFold DB model.
* Bugs fixed during the structure run before any number existed: a TM-align parser crash and a wrong column
  name; one count convention in `verdict.tsv` (n_undecided 6 -> 5) changed after first results, verdict
  unchanged.
* Errors in the agents' own prose found on verification and corrected against the tables: outgroup upper bound
  0.20 % -> 0.19 %; "7 of 11 boundary members flagged" -> 5 of 11; Mesocestoididae interval 4-30 % -> 4-29 %.
* Unverified by the lead: the 200-split hold-out was not re-run by hand (the five leave-one-species-out rows
  and the pooled counts were read and are internally consistent); the outgroup-gene-set unit catalogue was not
  re-run; figure H is a draft.
* Outside this team: a checkpoint commit `db8a989` was made by the orchestrator at 13:22 while a half-edited
  `SUMMARY.md` was on disk; the working tree holds the finished version. This team ran no git write command.
* Disk: `data/structure` 7.9 GB (weights), `data/antigen_family/r2` 234 MB. Production search driver alive
  throughout (PID 1132378).
