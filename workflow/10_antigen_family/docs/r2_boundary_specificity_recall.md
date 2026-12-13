# Module 10, revision round 2: family boundary as a sensitivity band, held-out specificity, recall with uncertainty

Referee points: S1-08, S1-09, S1-10, S1-19 (reviewer 1), S3-15 (reviewer 3). Rulings: `reviews/round2/triage/triage_final.tsv`,
`orchestrator_rulings.md` ruling 6 (the membership rule is **not** re-tuned). Scripts 50-54 are new; no existing script,
result table or data file was modified or regenerated (checked with `find -newermt`, see "Checks"). The frozen rule
(`r1_family_rule.tsv`: OAF floor 32 bits = ceil(L_OAF 31.8), margin > 10 bits) is used unchanged everywhere; every
"floor/margin" variation below is a sensitivity analysis on stored scores, never a new membership.

## Re-run (repository root; env `adhesome` - HMMER 3.4, MMseqs2 20.ae60e, Python 3.11, pandas/numpy/scipy; 1 thread)

Note: the brief named env `adhesome-antigen`, but it has no HMMER/MMseqs2/pandas; `adhesome` (the env of scripts 20-29) was used.

```bash
export PATH=$(conda info --base)/envs/adhesome/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=workflow/10_antigen_family
nice -n 10 python3 -I $W/53_r2_outgroup_classify.py     # detectors + sweep + frozen classifier on 5 outgroup gene sets (6 min first run; cached after)
nice -n 10 python3 -I $W/50_r2_boundary_graph.py        # join levels, leave-one-unit-out, fixed point, linkage, MCL    (~100 s)
nice -n 10 python3 -I $W/51_r2_boundary_grid.py         # floor x margin grid, member robustness, low-scoring members, M. corti (~7 s; needs 50)
nice -n 10 python3 -I $W/52_r2_heldout_specificity.py   # held-out specificity (i)-(iv)                                (~35 s; needs 53)
nice -n 10 python3 -I $W/54_r2_recall_statement.py      # recall statement with uncertainty                             (~40 s)
```
Seeds: 20261212 (52: split k uses `numpy.random.default_rng(20261212 + k)`, split 0 = canonical; 54: one
`default_rng(20261212)` stream). Threads: HMMER `--cpu 0` (serial), MMseqs2 `--threads 1`; all Python single-threaded.
The scripts set `sys.dont_write_bytecode` so nothing is written into `workflow/10_antigen_family/__pycache__`.
A second complete run (53 cached) reproduced every result table byte-identically (md5; see "Checks").
Runtime of the outgroup classification (first run, 1 thread): ctel 84 s, lgig 70 s, mgig 117 s, gsal 33 s, fhep 65 s
(`data/antigen_family/r2/outgroups/runtime_seconds.tsv`). The MMseqs2 homology sweep was run (not skipped).
New data: 233 MB under `data/antigen_family/r2/` (mostly cached phmmer tables of the outgroup units).

### Inputs (read only)
`data/antigen_family/r1/cluster/unit_edges.tsv.gz`; `results/antigen_family/fn3_unit_clusters.tsv`, `fn3_units.tsv`,
`proteome_family_members.tsv`, `family_counts_by_species_r1.tsv`, `extra_species_family_counts.tsv`,
`divergence_reference_points.tsv`; `data/antigen_family/r1/reference/{reference_units.tsv,catalogue_unit_classes.tsv,reference_units.faa}`;
`data/antigen_family/r1/classify/<tag>.{units,proteins}.tsv` and `<tag>.work/units_vs_ref.tbl` (production phmmer of
every unit against all reference units); `data/antigen_family/r1/detectors/detectors.hmm`, `r1/units/sweep_queries.faa`;
`data/antigen_family/r1_recall/frozen/{family_units_vs_ref.tbl, sim_calls.tsv}`;
`data/antigen_family/r1_recall/divergence/{orthologue_pair_distances.tsv, sco9_pairs.tsv}`;
`data/antigen_family/genome_search_r1/phase2b/classified/*` (31c tables of T. crassiceps, H. diminuta x2, H. nana,
D. caninum / M. expansa loci); `data/outgroups/{ctel,lgig,mgig,gsal,fhep}.longest_isoform.faa`.
Imported unchanged: `22_classify_units.py` (detection, `class_scores`, `call_units`, `protein_table`).

## Methods

**Graph and join levels (50).** Nodes = the 4,846 distinct unit sequences; edge weight = max of the two directed
phmmer bit scores (as 23/24). A node is *non-cestode* if any catalogue unit with that sequence comes from hsap, sscr,
sman, smed or mlig, *non-taeniid cestode* if any comes from hmic or mcor (24_'s definition); prototypes = the 16 nodes of
the named OAF-type units. Join level L_T = max over paths from a prototype to a node of T of the weakest edge
(= single-linkage join level), computed exactly by bisection over the distinct edge weights >= 20 bits with
connected components (scipy). Component(L) = nodes joined to a prototype by edges > L (24_'s definition). The joining
edge is the edge of weight L that leaves the prototype component of the > L graph on the way to T.
*Leave-one-unit-out*: candidates = (i) every endpoint of an edge >= 25 bits between the frozen OAF component (468
nodes / 756 units) and the rest (59 nodes), and (ii) every node whose removal disconnects the prototypes from T in the
graph of edges >= L_T. (ii) was tested **exhaustively** for every one of the 3,731 nodes of that connected component
(for T = non-cestode and T = non-taeniid cestode). Removing a node can only lower a join level, and a level is lowered
iff the node separates prototypes and T at the current level, so a node outside (ii) cannot change either level -
proof by construction; for those nodes the levels are reported unchanged and only the component size is recomputed.
*Fixed-point variants*: V1 = the frozen-component nodes with no unit called OAF by the frozen rule are removed once;
V1-iterated = repeated on each new component (non-taeniid nodes are never removed: they are the join targets);
V2 = only nodes with >= 1 unit called OAF (and prototypes) may be intermediate nodes, non-cestode and non-taeniid
cestode nodes are path endpoints only. Frozen calls: production classifier tables for proteome units; for UniProt /
GenBank reference units of the OAF/oncA classes the same decision logic on 34b's cached phmmer table
(`unit_calls_all.tsv`, `call_source`); 131 other reference-sequence units have no call (none is in the OAF component).
*Successive removal*: the referee's procedure (remove the cestode-side unit of the non-cestode join edge, 6 steps).
*Linkage*: average (UPGMA) and complete linkage on the bit-score similarity of all 4,846 nodes, **missing pair = 0
bits**, unweighted by copy number; reported per dendrogram: the merge level (in mean / minimum bits) at which a
prototype-containing cluster first merges with a non-cestode / non-taeniid cestode node, the maximal clusters with >= 1
prototype and no non-cestode node, and their overlap with the frozen 756-unit class. Plus the existing MCL (I = 1.4 /
2.0 / 4.0) and UPGMA-on-normalised-distance (d = 0.5-0.95) partitions of 23_.

**Grid (51).** Stored per-unit subclass scores of the production classifier (same-species exclusion) of the 15
proteomes and of the 31c proteomes (T. crassiceps, H. diminuta GCA + WBPS, H. nana); decision = `22.call_units` with
min_bits_OAF = grid floor and margin_bits = grid margin; oncA floors (54/40) and the generic floor (25) unchanged (they
cannot move a unit into or out of OAF). Gene = OAF if >= 1 OAF unit (OAF_member + OAF_oncA_mixed). The script stops
unless grid point (32, 10) reproduces the frozen gene sets: **it reproduces all 19 proteomes exactly** (gene sets equal
to `proteome_family_members.tsv`, counts equal to `family_counts_by_species_r1.tsv` / `extra_species_family_counts.tsv`).
Core band = floors {28, 30, 32, 35, 40} x margins {5, 10, 15}.

**Held-out specificity (52).** Scores are read from the production phmmer tables of each proteome's units against
*all* reference units (`<tag>.work/units_vs_ref.tbl`); a rebuilt reference is only a re-labelling of these reference
units plus removal of held-out ones, so no edge-derived approximation and no new search is needed (the brief's
edge-derived shortcut was not used). Verification: with the frozen labels the re-implementation reproduces
**3,039 / 3,039** production unit calls of the 7 non-taeniid proteomes. Per held-out set: remove its nodes from the
graph, re-derive L_OAF (prototypes to nearest remaining non-cestode node), floor = ceil(L), OAF class = new component
(every other node keeps its frozen class), classify the held-out units with margin 10 and production exclusions plus
every held-out reference unit. Bound: one-sided 95 % Clopper-Pearson; for 0/n also 3/n.

**Recall (54).** Rate ratio of a pair = family ML distance / genome-wide median ML distance of the same species pair
(35_). Expected distance at a split = ratio x genome-wide median (tsol-hmic 0.5193, tsol-mcor 0.4616). Recall curve =
frozen-rule simulation of 34b (`sim_calls.tsv`; FnIII units; per type 10 ancestors x 4 replicates per distance, pooled
`all_OAF_core` 200 units per distance, 50 at t = 0). Monte Carlo, 20,000 draws: (A) median-rate interval = cluster
bootstrap over species pairs (all pairs of a resampled species pair enter together); (B) single-pair prediction
interval = one pair drawn uniformly; genome-wide medians (split pair and every denominator pair) bootstrapped over
orthogroups (4,000 replicates each); simulation error = parametric binomial bootstrap of the counts, curve = isotonic
(non-increasing) regression, linear interpolation (2,000 curve replicates); sensitivity: ancestor-cluster bootstrap of
the simulation. Component rows (rate only; rate + genome-wide) show where the width comes from. The family distance of
each pair is taken as measured (its estimation error is not propagated). The simulator is not calibrated against real
pairs (ruled out).

## Results

### Task 1a - reproduction of the referee's numbers (all reproduced)
* All units: L_OAF = **31.8 bits**, joining edge htae `TTAC_0001142401-mRNA-1/3-93` -- human COL14A1 `Q05707/536-621`
  (E 1.7e-6); the same edge is also the first contact with a non-taeniid cestode node (the outside component reached
  at 31.8 contains both kinds; first hmic node `HmN_000002700/898-990`): tie. Component = 468 nodes / 756 units =
  frozen OAF reference class exactly.
* The bridge unit is itself **not OAF** under the rule (`htae.units.tsv`): best OAF 41.1, best generic 31.7, margin
  9.4 <= 10 -> `unassigned`; gene class FnIII_ambiguous; protein 103 aa (no `fragment` flag: >= 100 aa; detector
  coverage 0.90, not truncated).
* Without it: first non-taeniid unit M. corti `MCU_013283-RA/39-130` at **29.8 bits** (edge to T. solium
  `TsM_000383800/32-128`), first non-cestode at **29.6** (edge tmul `Tm1G000158/19-113` -- tsol_gb
  `TSMEX_007649/29-113`, reaching human `Q9Y6N7/562-652`). The would-be component has 761 units including 6 M. corti
  units (the candidate group) and the would-be floor is 30.

### Task 1b - leave-one-unit-out, fixed point, successive removal (`r2_boundary_leave_one_unit_out.tsv`)
* Of 59 boundary nodes (edges >= 25 bits across the frozen component) and 3,731 nodes tested exhaustively as
  separators, **exactly 2 single units change a join level**: the htae bridge unit and the human COL14A1 unit at the
  other end of the same edge. Each moves L_non-cestode from 31.8 to **29.6** and L_non-taeniid-cestode to **29.8**
  (M. corti MCU_013283 joins first; floor would be 30; component 761 / 762 units with 6 M. corti units). All other 57
  boundary nodes leave both levels at 31.8 (range of single-unit join levels: 29.6-31.8 non-cestode, 29.8-31.8
  non-taeniid cestode; 2 units move L below 30).
* Successive removal (referee's 6 steps), non-cestode join: 31.8 -> 29.6 -> 29.5 -> 28.5 -> 28.1 -> 28.1 bits;
  non-taeniid cestode join: 31.8 -> 29.8 (constant at 29.8 in steps 1-5, always M. corti MCU_013283). Identical to
  the referee's levels; at step 4 two edges tie at 28.1 and the tie is broken differently (here
  ref_uniprot `A0ACN2Z462/125-220` -- human Q9HD43, referee sscr F1RQI0 -- TsM_001163500), which changes the unit
  removed at step 5 but not the levels.
* Fixed point. V1 (4 frozen-component nodes without an OAF call removed: the htae bridge, htae
  `TTAC_0000470501/97-177`, htae `TTAC_0001140801/1-41`, tmul `Tm2G006410/118-173`): non-cestode 29.6,
  non-taeniid cestode 29.8 (M. corti first), component 757 units incl. 6 M. corti; V1 iterated converges in one round
  to the same. V2 (only OAF-called units as bridges; 464 nodes): non-cestode **29.5** (M. lignano
  `BOX15_Mlig008391g2/1336-1429` via htae `TTAC_0000962501/124-220`), non-taeniid cestode **29.8** (M. corti first).
  **Under every fixed-point variant the M. corti group joins before any non-cestode unit**, i.e. the frozen statement
  "a non-cestode unit joins before any M. corti unit" holds only with the unassigned htae unit as a bridge.

### Task 1c - other linkage criteria (`r2_boundary_linkage.tsv`; membership changes in `data/antigen_family/r2/boundary/linkage_membership.tsv`)
| criterion | prototype clusters free of non-cestode units | frozen 756 units inside | entering / leaving | non-taeniid units inside |
|---|---|---|---|---|
| single linkage, > 31.8 (frozen) | 1 (16 prototypes) | 756 | 0 / 0 | 0 |
| single linkage >= 35 / 40 / 50 / 55 bits | 1 each | 752 / 750 / 709 / 653 | 0 / 4, 6, 47, 103 | 0 |
| average linkage (UPGMA) on bits, missing = 0 | 1 (all 16 prototypes; 473 nodes, 761 units) | 755 | +6 M. corti (the 6 candidate units) / -1 htae TTAC_0001053901/5-69 | 6 M. corti |
| complete linkage on bits, missing = 0 | 7 (4, 3, 3, 2, 2, 1, 1 prototypes) | 405 (largest 112) | 0 / 351 | 0 |
| UPGMA on normalised d (23_), d = 0.95 / 0.9 / 0.8 / 0.5 | 1 / 3 / 6 / 9 | 752 / 592 / 408 / 318 | 0 / 4 ... 438 | 0 |
| MCL I = 1.4 | 0 (the single prototype cluster, 759 units, contains human Q8TB73/265-329 and M. lignano BOX15_Mlig008391g2/1336-1429) | 756 | +3 / 0 | 0 |
| MCL I = 2.0 | 1 of 2 (18K cluster, 34 units); main cluster 717 units contains the M. lignano unit | 750 | +1 (M. lignano) / 6 | 0 |
| MCL I = 4.0 | 4 of 5 (union 367); one cluster contains the M. lignano unit | 724 | +1 / 32 | 0 |

Single linkage: all 16 prototypes are in one component for thresholds <= 55.0 bits, and that component contains no
non-taeniid unit for thresholds in (31.8, 55.0]; without the htae bridge the lower end is 29.8 (M. corti).
Average/complete linkage levels are mean/minimum bit scores over all pairs with missing pairs counted as 0, so their
absolute values (UPGMA: first non-cestode merge at 0.12, first M. corti merge at 0.77 mean bits) are not comparable
with single-linkage levels; what matters is the order: **under UPGMA the M. corti group merges into the prototype
cluster before any non-cestode unit**; under MCL the outside unit that enters is the M. lignano unit, never M. corti.

### Task 1d - floor x margin grid (`r2_boundary_floor_margin_grid.tsv`, `r2_boundary_member_robustness.tsv`)
OAF genes per proteome, min-max over the full grid (floors 25-50 x margins 0-20); frozen value in brackets:
T. solium WBPS 41-42 (42), GenBank 37-38 (38), T. saginata 59 (59), T. asiatica 70-71 (71), T. multiceps 84-86 (86),
T. crassiceps 18-19 (19), H. taeniaeformis **25-38** (36), E. multilocularis 15-16 (16), E. granulosus **15-23** (23),
M. corti 0-2 (0), M. lignano 0-1 (0), H. microstoma, H. diminuta (2), H. nana, S. mansoni, S. mediterranea, human, pig 0.
* Taenia counts do not depend on the margin (0-20) at any floor and are constant for floors 25-35; they move only at
  floors >= 40: T. multiceps -2 at 40 (Tm5G011219, Tm5G011472: truncated units in 262-aa possible merged models,
  37.4 bits), T. crassiceps -1 at 40 (KAL5103846.1, 37.6 bits, truncated/merged), T. solium -1 at >= 45
  (TsM_000621200 / TSMEX_007962, 42.1 bits), T. asiatica -1 at 50 (TASs01357g12163, 46.9 bits); T. saginata never.
* Outside the family the grid admits non-taeniid genes only at floors 25-28 with margins <= 10: M. corti MCU_013283
  and MCU_000941 (floors <= 28, margins <= 10) and M. lignano BOX15_Mlig008391g2 (floors <= 28, margins <= 5).
* Robustness of the 371 frozen members of the 15 proteomes (core band floors 28-40 x margins 5-15): **361 robust,
  10 boundary** (H. taeniaeformis 4: TTAC_0000465101, TTAC_0000897901, TTAC_0001093601, TTAC_0001141101;
  E. granulosus 4: ECG_08405, ECG_08406, ECG_08407, ECG_09674; T. multiceps 2: Tm5G011219, Tm5G011472); T. crassiceps
  18 robust + 1 boundary (KAL5103846.1). Every boundary member is a `divergent_unnamed` gene, all are lost only at
  floor 35-40 (1 of them also at margin 15) and 5 of 11 carry an integrity flag (unit_truncated / split / merged /
  fragment) (corrected 2026-12-12 against the table: `r2_boundary_member_robustness.tsv`, robustness_class =
  boundary - lost at margin 15 only TTAC_0000465101; flagged KAL5103846.1, TTAC_0000897901, TTAC_0001093601,
  Tm5G011219, Tm5G011472). Robust per species: T. solium 42 / 38, T. saginata 59, T. asiatica 71, T. multiceps 84, H. taeniaeformis
  32, E. multilocularis 16, E. granulosus 19.
* Not members under the frozen rule but OAF somewhere in the core band (`outside_gained`): htae TTAC_0001142401 (the
  bridge gene; margin 9.4, OAF at margin 5), M. corti MCU_013283 and MCU_000941, M. lignano BOX15_Mlig008391g2 (all
  only at floor 28 and margin 5 / 10); htae TTAC_0000470501 only at floor 25 / margin 0 (`outside_noncore_only`).

### Task 1e - lower edge (`r2_boundary_low_scoring_members.tsv`)
The referee's 449 units are the OAF units of 14 proteomes (the 44 units of the duplicate T. solium GenBank annotation
excluded). With that convention the numbers hold exactly: **437 of 449 proteome OAF units score >= 40 bits; 12 below 40,
29 below 50**; with both T. solium annotations 481 / 493, 12 below 40, 30 below 50. Below 40 bits: H. taeniaeformis 6,
E. granulosus 4, T. multiceps 2 (10 genes); below 50: H. taeniaeformis 16, E. granulosus 8, T. multiceps 2, T. solium
WBPS 1, GenBank 1, T. asiatica 1, E. multilocularis 1. Integrity of the 12 units < 40 bits: 6 truncated units (4
possible split models, 2 possible merged models, 1 fragment < 100 aa), 6 without flag (E. granulosus ECG_08405-08407,
ECG_09674; H. taeniaeformis TTAC_0000465101, TTAC_0001141101). All 30 units < 50 bits are in `divergent_unnamed`
genes: the lower edge is formed by fragments and divergent unnamed paralogues of H. taeniaeformis and
E. granulosus, not by the named types.

### Task 1f - M. corti group (`r2_boundary_mcorti_candidates.tsv`; status `undecided_by_sequence` for all six)
| gene | unit | best OAF | best other | margin | floor 32 | margin 10 | called at floors <= | SL join to prototypes |
|---|---|---|---|---|---|---|---|---|
| MCU_013283 | 39-130 | 29.3 | generic 17.1 | 12.2 | fail | pass | 29 | 29.8 |
| MCU_000941 | 169-256 | 28.4 | generic 17.8 | 10.6 | fail | pass | 28 | 29.8 |
| MCU_014664 | 8-98 | 24.1 | generic 17.9 | 6.2 | fail | fail | never at margin 10 | 29.8 |
| MCU_005639 | 75-167 | 21.7 | generic 15.6 | 6.1 | fail | fail | never at margin 10 | 29.8 |
| MCU_013220 | 110-201 | 21.7 | generic 12.9 | 8.8 | fail | fail | never at margin 10 | 29.8 |
| MCU_005641 | 33-103 (sweep unit, coverage 0.77) | 14.3 | 0 (no other hit) | 14.3 | fail | pass | 14 | 29.8 |
(MCU_000941 and MCU_013220 also carry an oncA-like unit and are oncA_like genes; the single-linkage join level is
29.8 bits with or without the htae bridge.)

### Task 1 - the ruled sentences, checked
"OAF units form a single-linkage cluster without non-taeniid units between 35 and 50 bits" - true but
conservative: exact range (31.8, 55.0] bits (all 16 prototypes in one component from 55.0 bits down; first
non-taeniid unit at 31.8 with all units, at 29.8 without the htae bridge). "the named types join each other at 55-81
bits" - true (`fn3_type_bottlenecks.tsv`; single-linkage all-prototype level 55.0). "generic FnIII domains and a group
of small M. corti proteins approach the family at 28-32 bits" - true: non-cestode joins at 31.8 / 29.6 / 29.5 / 28.5
/ 28.1 under successive removal, M. corti at 29.8; M. corti best OAF scores 28.4-29.3. "437 of 449 proteome OAF units
score >= 40 bits" - true for 14 proteomes (T. solium WBPS only); 481 of 493 with both T. solium annotations.
"counts in Taenia do not move with floor (25-50 bits) or margin (0-20)" - **not exactly**: they do not move with the
margin and not with the floor up to 35 bits; at floors 40-50 T. multiceps loses 2, T. solium 1, T. asiatica 1 (all
divergent unnamed, mostly flagged models). "H. taeniaeformis (25-37)" - **25-38** over the full grid (38 at floor 25 /
margin 0; 25-37 if margin 0 is excluded); "E. granulosus (15-23)" - true.

### Task 2 - held-out specificity (`r2_heldout_specificity.tsv`, `r2_heldout_specificity_units.tsv`)
| analysis | held-out units | OAF calls | one-sided 95 % upper bound (3/n) | floor / L re-derived | max best OAF bits |
|---|---|---|---|---|---|
| (i) hold out S. mansoni | 187 | 0 | 0.016 (0.016) | 32 / 31.8 | 23.7 |
| (i) S. mediterranea | 224 | 0 | 0.013 (0.013) | 32 / 31.8 | 23.1 |
| (i) M. lignano | 643 | 0 | 0.0046 (0.0047) | 32 / 31.8 | 29.5 |
| (i) human | 803 | 0 | 0.0037 (0.0037) | **30 / 29.6** | 31.8 |
| (i) pig | 652 | 0 | 0.0046 (0.0046) | 32 / 31.8 | 27.6 |
| (i) pooled (each unit held out once) | 2,509 | 0 | 0.0012 (0.0012) | | 31.8 |
| (ii) canonical split, non-cestode half | 1,258 | 0 | 0.0024 (0.0024) | 32 / 31.8 | 28.1 |
| (ii) canonical split, hmic/mcor generic half | 265 | 0 | 0.011 (0.011) | 32 / 31.8 | 24.2 |
| (ii) 200 splits | median 1,517 per split | median 0, max 0; 0 distinct units ever called (3,032 units held out at least once) | not computed (splits not independent) | floor 30 in 111, 32 in 89 splits; L 29.6-31.8 | 31.8 |
| (iii) C. teleta | 393 | 0 | 0.0076 | frozen 32 | 24.0 |
| (iii) L. gigantea | 268 | 0 | 0.011 | frozen 32 | 23.9 |
| (iii) M. gigas | 539 | 0 | 0.0055 | frozen 32 | 31.3 |
| (iii) G. salaris | 137 | 0 | 0.022 | frozen 32 | 23.3 |
| (iii) F. hepatica | 200 | 0 | 0.015 | frozen 32 | 21.6 |
| (iii) pooled 5 outgroup gene sets | 1,537 (606 proteins) | 0 | 0.0019 (0.0020) | frozen 32 | 31.3 |
| (iv) H. microstoma proteome | 221 | 0 | 0.013 | frozen | 24.2 |
| (iv) M. corti proteome | 309 | 0 | 0.0096 | frozen | 29.3 |
| (iv) H. diminuta GCA / WBPS proteome | 345 / 196 | 0 / 0 | 0.0086 / 0.015 | frozen | 25.5 |
| (iv) H. nana proteome | 194 | 0 | 0.015 | frozen | 24.5 |
| (iv) pooled 5 non-taeniid cestode proteomes | 1,265 | 0 | 0.0024 (0.0024) | frozen | 29.3 |
| (iv) genome-locus candidate units (mcor 11, ssol 12, dcan 1 non-contaminant, hdim 1) | 25 | 0 | 0.11 | frozen | 28.4 |

* (i): removing human is the only run that moves L (to 29.6; floor 30): the human COL14A1 unit is one end of the
  bottleneck edge. In that run the rebuilt OAF component contains the 6 M. corti candidate units (762 units). Still
  0 of 803 human units are called (COL14A1 unit: OAF 31.8 vs generic 174.5).
* (ii): in 111 of 200 splits L drops to 29.6 (floor 30) because COL14A1 is held out; up to 6 M. corti units then
  enter the reference component. Held-out units closest to the family across splits: human COL14A1 31.8 bits,
  M. lignano BOX15_Mlig008391g2 29.5, M. corti MCU_013283 29.3, human Q9HD43 28.5, M. corti MCU_000941 28.4 - never
  called (floor or margin fails).
* (iii): units whose top class is OAF but which are not called: 4 of 1,537 (largest OAF-minus-other margin 20.8
  bits, G. salaris, at 23.3 bits OAF, below the floor); the closest unit (M. gigas A0A8W8I7P0/2997-3085, 31.3 bits)
  scores higher against generic FnIII (36.9). Median OAF-minus-best-other per species -33 to -104 bits.
* (iv) are calls outside Taeniidae, not provably false calls. For hmic/mcor the count is an observation, not a
  construction: their units were allowed inside the reference component (24_), and none fell inside it. The H.
  diminuta and H. nana proteomes were never in the graph. The locus row covers family-candidate loci, not a random
  FnIII sample.
* Reversed / shuffled controls (0 / 868 each, 34b) remain composition controls only.

### Task 3a - the pooled row is NOT a copy (S3-15)
The medians coincide genuinely. Unit-level ratios, used pairs (genome-wide median >= 0.02), sorted:
pooled n = 20: 2.393, 2.669, 4.014, 4.135, 4.324, 5.172, 5.762, 5.794, 6.060, **6.463, 6.480**, 6.507, 6.522, 7.339,
8.982, 10.098, 11.156, 11.863, 12.948, 18.607 -> median (6.463 + 6.480) / 2 = 6.4714;
Tso31 n = 10: 2.393, 4.014, 4.135, 5.762, **6.463, 6.480**, 7.339, 10.098, 11.863, 12.948 -> median 6.4714.
Ranks 10 and 11 of the pooled list are themselves the two Tso31 pairs at the centre of the Tso31 list (T. multiceps
Tm1G000157 - Q08EV8 unit 1, 6.463; T. saginata TSAs00073g07696 - Q08EV8 unit 1, 6.480), hence identical medians and
expected distances (6.4714 x 0.5193 = 3.361; x 0.4616 = 2.987); the IQRs differ (4.96-9.26 vs 4.54-9.41). The same
happens at protein level (pooled n = 15, rank 8 = Tso31 T. saginata pair 6.530 = Tso31 median of 5). Every rate basis
of `divergence_reference_points.tsv` (14 rows) was recomputed from the pair table and is identical
(`data/antigen_family/r2/recall/rate_basis_check.tsv`). **No bug in 35_ or 36_ / detection_limit.tsv.**
(Pair-table `ml_distance` is stored rounded to 4 decimals; ratios recomputed from it differ by <= 0.002 from the stored
ratio, which used the unrounded distance - not an error.)

### Task 3b - predicted recall with uncertainty (`r2_recall_statement.tsv`, `r2_recall_pairs.tsv`, `r2_recall_curve.tsv`)
Pooled within-genus basis (unit level; 20 pairs from 7 species pairs; median rate 6.47x, IQR 4.96-9.26, range
2.39-18.61), Taeniidae-Hymenolepididae (genome-wide 0.5193, orthogroup-bootstrap 95 % 0.495-0.544):
| quantity | recall |
|---|---|
| point at the median rate (expected 3.36 subs/site) | 0.051 (isotonic curve 0.051) |
| IQR of pair rates pushed through the curve (not a confidence interval) | 0.004-0.288 |
| (A) median rate, bootstrap interval: rate only | 95 %: 0.013-0.108 |
| (A) + genome-wide distance | 95 %: 0.008-0.153 |
| (A) + simulation (all sources; binomial) | median 0.059; 95 %: 0.008-0.162; 90 %: 0.017-0.125 |
| (A) all sources, ancestor-cluster simulation error | 95 %: 0.007-0.157 |
| (B) single-pair rate, prediction interval (all sources) | median 0.059; 95 %: 0.00-0.94; 90 %: 0.00-0.93; P(recall >= 0.30) = 0.25 |
Per pair (point curve): the 5 slowest of 20 pairs (2.4-4.3x) give 0.47-0.94, the other 15 give <= 0.24.
Taeniidae-Mesocestoididae: point 0.111; (A) 95 % 0.037-0.2946, i.e. 4-29 % (corrected 2026-12-12 against the table:
`r2_recall_statement.tsv`, hi = 0.2946, not 30 %); IQR-of-rates 0.001-0.444; (B) 0.00-0.96.
Other bases (Tae-Hym, unit level, point; (A) 95 %): 16K 0.088 (0.014-0.34); Tso31 0.035 (0.00-0.30); EG95 within
Echinococcus 0.071 (0.00-0.18; one species pair, so (A) contains no rate resampling); 18K 0.000 (0.000-0.000);
cross-genus EG95 RBH (upper-side rate 17.5x) 0.005 (0.000-0.008). Protein-level pooled rates (n = 15): point 0.046,
(A) 0.009-0.167. All bases x both splits x both levels: `r2_recall_statement.tsv`.

### Task 3c - wording and assumptions
The ruled sentence "fewer than about 30 % (central estimate 5 %)" is supported **only if "about 30 %" is named as
the upper end of the inter-quartile range of pair rates** (0.4-29 %). The bootstrap interval of the median-rate
prediction is narrower (1-16 %), and the prediction for a single homologue is not bounded below 30 % at all (0-94 %:
one in four randomly drawn within-genus pairs would give >= 30 % recall). Supported form: "below about 16 % at the
median rate (5 %; 95 % bootstrap interval 1-16 %), and below about 30 % over the inter-quartile range of the rates;
a homologue as slowly evolving as the slowest within-genus pairs would usually be found."
Assumptions (verified):
1. Orthology within the named types (unambiguous RBH sets of 35_; positional orthology not tested).
2. Constant relative rate over a deeper split: 0.5193 / 0.150-0.164 (Taenia-Echinococcus genome-wide) = **3.2-3.5-fold**
   deeper than the Taenia-Echinococcus split; but the ratios were measured at genome-wide distances 0.020-0.120
   (median 0.037), so the extrapolation from where the rates were measured is 4.3- to 26-fold (13.9-fold from the
   median pair). The "3.2-fold" therefore understates the extrapolation.
3. LG + G4 with alpha fixed at 1, each site's rate category drawn at random, indels Poisson 0.03 per site per unit t
   (geometric length, mean 2) - verified in `34_simulate_divergence.py` (ALPHA = 1.0, `cats = rng.integers(...)`,
   INDEL = 0.03).
4. Rate ratios taken at genome-wide distances as low as 0.0201 (T. asiatica-T. multiceps) - verified.
Possible pessimism of the simulation: frozen-rule leave-one-genus-out recall of held-out family units is 0.97
(Echinococcus 102/105; Hydatigera 87/90) and 0.82 for Taenia (545/666 incl. oncA-like units; named OAF types
0.87-1.00) (`detection_limit.tsv`, rows frozen_rule_leave_one_genus_out), against a genome-wide Taenia-Echinococcus
distance of 0.150-0.164. The referee's "0.87-0.98" matches the per-type rows (18K 0.875 to EG95+oncB 0.983), not the
genus totals.

## Proposed text for the paper / SUMMARY (the lead integrates)
1. Boundary: "OAF units form one single-linkage cluster without non-taeniid units between 32 and 55 bits (all 16
   prototype units joined at 55 bits; the named types join each other at 55-81 bits). Generic FnIII domains and a
   group of small M. corti proteins approach the family at 28-32 bits: the first outside unit (human COL14A1) joins at
   31.8 bits through a single H. taeniaeformis unit that the rule itself leaves unassigned; without that unit, or when
   only units called OAF may bridge, the M. corti group joins first at 29.8 bits, before any non-cestode unit
   (28.1-29.6 bits). Under average linkage the M. corti group falls inside the prototype cluster; under MCL it does
   not. Membership of the M. corti group is therefore undecided by sequence. 437 of 449 proteome OAF units score
   >= 40 bits (14 proteomes); the 12 below are fragments and divergent unnamed paralogues of H. taeniaeformis,
   E. granulosus and T. multiceps."
2. Parameters: "OAF counts in Taenia do not move with the margin (0-20 bits) or with the floor between 25 and 35 bits;
   floors of 40-50 bits remove 1-2 divergent unnamed models per Taenia proteome. H. taeniaeformis (25-38 genes) and
   E. granulosus (15-23) move. 361 of 371 members are OAF everywhere in the band floors 28-40 x margins 5-15; the 10
   others are divergent unnamed genes of H. taeniaeformis, E. granulosus and T. multiceps."
3. Specificity (replaces "zero false positives"): "No unit was called OAF when its species was excluded from the floor
   derivation (0 of 2,509 units of the five non-cestode proteomes; one-sided 95 % upper bound 0.12 %), in 200 random
   half hold-outs (0 calls; floor re-derived at 30-32 bits), in five gene sets never used to build the rule (0 of
   1,537 units of three lophotrochozoans, G. salaris and F. hepatica; upper bound 0.19 % (corrected 2026-12-12
   against the table: one-sided 95 % Clopper-Pearson 0.001947 in `r2_heldout_specificity.tsv`; 0.20 % is the rule of
   three)), or among FnIII units of
   non-taeniid cestodes (0 of 1,265 units of H. microstoma, M. corti, H. diminuta (two annotations) and H. nana;
   upper bound 0.24 %)."
4. Recall: "At the family's median orthologue rate (6.5 times the genome-wide rate; 20 within-genus unit pairs from 7
   species pairs, range 2.4-18.6) the searches would recover about 5 % of homologues diverged to the
   Taeniidae-Hymenolepididae split (95 % bootstrap interval over species pairs, genome-wide distance and simulation
   error 1-16 %), and fewer than about 30 % over the inter-quartile range of the rates; a homologue evolving like the
   slowest within-genus pairs would usually be found. This rests on four assumptions: orthology within the named
   types, a constant relative rate from splits of 0.02-0.12 to 0.52 substitutions per site, LG + G4 with alpha fixed
   at 1 and random site rates with 3 % indels, and rate ratios taken at genome-wide distances as low as 0.02. The
   simulation may be pessimistic: held-out Echinococcus and Hydatigera family units are recovered at 0.97."

## Key numbers (name / value / definition / source) - for `results/antigen_family/r2_key_numbers.tsv`
```
r2_L_OAF_all_units	31.8	single-linkage join level prototypes -> first non-cestode unit, all units	r2_boundary_leave_one_unit_out.tsv
r2_L_noncestode_without_htae_bridge	29.6	same without htae TTAC_0001142401/3-93	r2_boundary_leave_one_unit_out.tsv
r2_L_mcorti_without_htae_bridge	29.8	join level of M. corti MCU_013283/39-130 (first non-taeniid unit) without the bridge	r2_boundary_leave_one_unit_out.tsv
r2_n_single_units_moving_L	2	single units whose removal changes a join level (htae bridge, human COL14A1 unit); both -> 29.6/29.8	r2_boundary_leave_one_unit_out.tsv
r2_n_separator_nodes_tested	3731	nodes tested exhaustively as separators	data/antigen_family/r2/boundary/50.log
r2_successive_removal_noncestode	31.8;29.6;29.5;28.5;28.1;28.1	referee's 6-step removal	r2_boundary_leave_one_unit_out.tsv
r2_fixed_point_V2_noncestode_vs_mcorti	29.5 vs 29.8	only OAF-called units as bridges: M. corti joins first	r2_boundary_leave_one_unit_out.tsv
r2_SL_prototypes_joined_bits	55.0	highest single-linkage threshold with all 16 prototypes in one component	r2_boundary_linkage.tsv
r2_SL_nontaeniid_free_band	31.8-55.0	thresholds (exclusive-inclusive) with a single prototype component free of non-taeniid units	r2_boundary_linkage.tsv
r2_UPGMA_bits_frozen_units_in_cluster	755/756	UPGMA on bits (missing=0): frozen units in the outgroup-free prototype cluster; +6 M. corti	r2_boundary_linkage.tsv
r2_complete_linkage_clusters	7	outgroup-free prototype clusters under complete linkage (405 of 756 units)	r2_boundary_linkage.tsv
r2_grid_htae_range	25-38	H. taeniaeformis OAF genes, floors 25-50 x margins 0-20	r2_boundary_floor_margin_grid.tsv
r2_grid_egra_range	15-23	E. granulosus OAF genes over the grid	r2_boundary_floor_margin_grid.tsv
r2_members_robust	361/371	frozen members OAF at every core point (floors 28-40 x margins 5-15), 15 proteomes	r2_boundary_member_robustness.tsv
r2_members_boundary	10	frozen members lost somewhere in the core band (htae 4, egra 4, tmul 2)	r2_boundary_member_robustness.tsv
r2_units_ge40_14proteomes	437/449	OAF units >= 40 bits, 14 proteomes (tsol_gb excluded)	r2_boundary_low_scoring_members.tsv
r2_units_lt50_14proteomes	29	OAF units < 50 bits (htae 16, egra 8)	r2_boundary_low_scoring_members.tsv
r2_spec_loso_pooled	0/2509 (upper95 0.0012)	leave-one-non-cestode-species-out, pooled	r2_heldout_specificity.tsv
r2_spec_random_half	0 calls in 200 splits; floor 30 (111) / 32 (89)	random half hold-out	r2_heldout_specificity.tsv
r2_spec_outgroups	0/1537 (upper95 0.0019)	5 never-used outgroup gene sets	r2_heldout_specificity.tsv
r2_spec_cestode_outside_taeniidae	0/1265 (upper95 0.0024)	hmic, mcor, hdim x2, hnan proteome units, frozen rule	r2_heldout_specificity.tsv
r2_pooled_row_check	genuine coincidence	pooled and Tso31 medians both = (6.463+6.480)/2 = 6.4714	data/antigen_family/r2/recall/54.log
r2_recall_TaeHym_point	0.051	median rate, frozen rule, units	r2_recall_statement.tsv
r2_recall_TaeHym_A95	0.008-0.162	median-rate bootstrap interval, all sources (binomial simulation error)	r2_recall_statement.tsv
r2_recall_TaeHym_IQRrates	0.004-0.288	IQR of pair rates through the curve (not a CI)	r2_recall_statement.tsv
r2_recall_TaeHym_B95	0.00-0.94	single-pair prediction interval	r2_recall_statement.tsv
r2_recall_TaeMes_point_A95	0.111 (0.037-0.2946)	Taeniidae-Mesocestoididae; 95 % bootstrap interval 4-29 % (corrected 2026-12-12 against the table)	r2_recall_statement.tsv
r2_extrapolation_fold	3.2-3.5 (vs Taenia-Echinococcus); 4.3-26 (vs pairs used)	depth of the split relative to the rate measurements	r2_recall_pairs.tsv
```

## Statements in `results/antigen_family/SUMMARY.md` now superseded (replacement text above)
* Headline "Family-agnostic clustering" and §1 bullet "join every other unit ... only at 31.8 bits" and "What the data
  support" 1 ("everything else only at 31.8 bits; the outgroup-free OAF component contains taeniid units only") ->
  proposed text 1 (31.8 is set by one unassigned htae unit; band 28-32 bits; M. corti undecided by sequence).
* §1 "Single linkage at 35, 40 and 50 bits ... with no non-taeniid unit" -> exact band (31.8, 55.0]; add UPGMA /
  complete / MCL results (table above).
* §1 "its level L_G ... is measured, not chosen" -> add: "and set by a single bridging unit (29.6/29.8 without it)".
* §1 "Floor: ... Taeniid OAF counts are identical at 25, 30 bits and the per-class floor" -> proposed text 2.
* Headline "Detection limit": "0 / 2,194 generic FnIII units ... called OAF", §5 "False positives: 0 / 2,194 ...",
  and "What the data support" 6 ("no false positives among 2,194 generic ... units") -> proposed text 3 (the 2,194
  units set the floor; reversed/shuffled = composition controls).
* Headline "Expected OAF orthologue" "predicted recall 5.1 % (IQR 0.4-28.7 %)" and §5 "predicted recall 5.1 %
  (0.4-28.7 % over the IQR) ... Mesocestoididae 11.1 %" -> proposed text 4 (never a three-digit point value).
* §3 "oncA reaches the OAF only at 31.8 bits, the level at which human fibronectin and titin units join as well" -> the
  31.8 level is the htae-bridge level (see above).
* §5 sub-threshold candidates "relation to the OAF is unresolved by sequence" -> "undecided by sequence" with
  `r2_boundary_mcorti_candidates.tsv` numbers.

## Output files (results/antigen_family/; TSV, NA = missing)
* `r2_boundary_leave_one_unit_out.tsv` - one row per analysis: `analysis` (baseline_all_units, leave_one_unit_out,
  successive_removal_step0-5, fixed_point_V1_remove_component_units_not_called_OAF, fixed_point_V1_iterated,
  fixed_point_V2_only_OAF_called_units_as_bridges), removed_units, n_removed_nodes, L_noncestode_bits /
  L_nontaeniid_cestode_bits (join levels), join_edge_* (edge of weight L leaving the prototype component),
  first_*_unit (target node reached), join_path_L_edges_* (number of weight-L edges on that path), first_outside_kind
  (non_cestode / nontaeniid_cestode / tie_same_level), floor_ceil_L_noncestode, component_nodes / _units /
  _taeniid_or_reference_units / _nontaeniid_cestode_units / _noncestode_units (would-be reference component, edges > L),
  changes_L_*, note, and for single removals removed_node_kind, removed_in_frozen_OAF_component, removed_is_prototype,
  removed_unit_tags, removed_frozen_call (summary) and removed_frozen_calls_detail (per unit), removed_best_OAF_bits,
  removed_margin (classifier margin of the TOP class over the next), removed_protein_len, removed_hmm_coverage,
  removed_unit_truncated (< 0.7), removed_fragment_lt100aa, removed_detected_by.
* `r2_boundary_linkage.tsv` - method, cluster_set (outgroup_free_prototype_clusters / all_prototype_clusters),
  level_or_partition, first_noncestode_join_bits, first_nontaeniid_cestode_join_bits (dendrogram merge levels; mean /
  min bits for average / complete linkage), all_16_prototypes_in_one_cluster_at_bits, n_clusters_with_prototype,
  prototypes_per_cluster, largest_cluster_nodes/_units/_composition (units per tag)/_n_prototypes, union_units,
  n_frozen_756_in_union, n_entering_vs_frozen, n_leaving_vs_frozen, entering_by_tag, leaving_by_tag,
  union_nontaeniid_cestode_units, union_noncestode_units, union_noncestode_unit_ids, note.
* `r2_boundary_floor_margin_grid.tsv` - tag, species, proteome_kind, floor_bits, margin_bits, frozen_point, core_band,
  n_OAF_genes, n_OAF_units, delta_genes_vs_frozen, n_lost_vs_frozen, n_gained_vs_frozen.
* `r2_boundary_member_robustness.tsv` - every gene OAF at any grid point + the 6 M. corti candidates: species, tag,
  gene_id, protein, protein_len, n_units, best_OAF_unit, best_OAF_bits, best_other_class, best_other_bits, margin (of
  the best-OAF unit: OAF minus best other), top_class_of_best_OAF_unit, frozen_family_class, frozen_OAF_member,
  n_grid_points_OAF (of 40), n_core_points_OAF (of 15), grid_points_OAF (floor/margin list, "all" if 40),
  lowest_grid_floor_lost_at_margin10, lowest_grid_margin_lost_at_floor32 (members only), robustness_class (robust /
  boundary / outside_gained / outside_noncore_only / never_OAF_in_grid), integrity_flags, fragment_lt100aa,
  unit_truncated, possible_merged_model, best_OAF_unit_coverage, named_type_call, nearest_named_type(_bits).
* `r2_boundary_low_scoring_members.tsv` - row_type species_summary / all_15_proteomes (threshold_bits 40 or 50,
  n_OAF_units, n_OAF_units_below, n_genes_with_unit_below, n_genes_all_OAF_units_below, n_OAF_genes, flag counts among
  the units below) and unit_below_50 (unit_id, gene_id, protein_len, best_OAF_bits, margin, unit_coverage,
  unit_truncated, integrity_flags, gene_best_OAF_bits, named_type_call, robustness_class).
* `r2_boundary_mcorti_candidates.tsv` - one row per unit of the six genes: gene_id, protein, protein_len, unit_id,
  unit_coverage, detected_by, best_OAF_bits, best_OAF_ref, best_other_class, best_other_bits, margin, top_class,
  frozen_unit_class, frozen_gene_class, passes_floor_32, passes_margin_10, highest_integer_floor_called_at_margin10,
  largest_margin_called_at_its_score, single_linkage_join_level_to_prototypes_bits, join_level_without_htae_bridge_bits,
  signal_peptide_deepsig, gene_integrity_flags, status (= undecided_by_sequence).
* `r2_heldout_specificity.tsv` - analysis, held_out_set, n_units, n_proteins, n_OAF_calls (units), n_OAF_genes,
  call_rate, upper95 (one-sided Clopper-Pearson), upper95_rule_of_three (3/n for 0/n), floor_used, L_OAF_rederived,
  max_best_OAF_bits, max_margin (max over units of OAF minus best other class), n_top_class_OAF_below_floor (top class
  OAF but not called), n_units_best_OAF_ge20, note.
* `r2_heldout_specificity_units.tsv` - every held-out unit with best OAF >= 20 bits: analysis, held_out_set, unit_id,
  tag, protein, protein_len, best_OAF_bits, best_other_class, best_other_bits, OAF_minus_other, top_class, call,
  floor_used; for the 200 splits aggregated: n_splits_held_out, n_splits_called_OAF, best_OAF_bits_min/_max.
* `r2_recall_statement.tsv` - split, rate_basis, level (fnIII_unit / mature_protein), recall_curve, n_pairs,
  n_species_pairs, rate_ratio_median, rate_ratio_iqr, rate_ratio_range, genome_wide_distance,
  genome_wide_distance_boot95, expected_subs_per_site, predicted_recall_point_linear_raw (34b's method),
  predicted_recall_point_isotonic, interval_kind (what the interval is and which sources it includes),
  expected_subs_per_site_interval (2.5-97.5 % of the drawn distances; IQR rows: IQR), mc_median, lo / hi (2.5 / 97.5 %),
  lo90 / hi90 (5 / 95 %), p_recall_ge_0_30.
* `r2_recall_pairs.tsv` - pair table of 35_ (used rows) + setclass, genome_wide_n_orthogroups,
  genome_median_ml_recomputed, ratio_recomputed, in_bases.
* `r2_recall_curve.tsv` - type, subs_per_site, n, n_called, recall, recall_cp95_lo/hi (two-sided Clopper-Pearson),
  isotonic_fit, logistic_fit, mean_identity_to_ancestor, n_ancestors.
Intermediates: `data/antigen_family/r2/boundary/{unit_calls_all.tsv, node_minimax.tsv, linkage_membership.tsv, 50.log}`,
`r2/specificity/{loso_runs.tsv, random_half_splits.tsv, 52.log}`, `r2/recall/{rate_basis_check.tsv,
mc_draws_summary.tsv, 54.log}`, `r2/outgroups/<tag>.{units,proteins}.tsv, .units.faa, .work/, runtime_seconds.tsv, 53.log`.

## Checks, limitations, not done
* Byte-identity: `find results/antigen_family data/antigen_family workflow/10_antigen_family -newermt "2026-12-12 12:30"`
  lists only the new files (and the parent directories' mtimes). One `__pycache__/50_r2_boundary_graph.cpython-311.pyc`
  written by an early run was deleted; the `__pycache__` directory mtime changed, its pre-existing files did not.
* Not done: the family distance of each orthologue pair is not resampled; the simulator is not calibrated (ruled out);
  orthology of the pairs is not re-tested. (ii) gives no single upper bound across splits because splits overlap.
  The outgroup gene sets have no DeepSig signal-peptide column (no topology files for those tags; not needed).
* MCU_005641's unit (33-103) is a sweep unit absent from the r1 doc's group description ("no unit above thresholds");
  it is in the current catalogue and is reported as such.
* No bug found that changes membership; no bug in 35_/36_ (pooled row = genuine coincidence).
