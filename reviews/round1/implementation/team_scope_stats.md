# Round 1 implementation report — team "scope and statistics" (WP-F + WP-H)

Scope: the 18 triage ids with `work_package` ∈ {WP-F, WP-H} and `final_decision = implement_round1`
(R1-06, R1-10, R1-15, R1-22, R1-24, R1-25, R1-26, R1-27, R1-37, R2-03, R2-04, R2-05, R3-12, R3-13, R3-14, R3-15,
R3-23, R3-38). Round-2 ids of the two packages (R2-36, R2-49, R3-24, R3-39) are listed in section 9.
Work was done by three coding subagents (A: outgroups + host-interface panel; B: cross-species statistics;
C: genome-wide controls, family-agnostic screen, egg table) and checked by the team lead: all tests re-run,
every pipeline re-run from a clean shell, headline numbers recomputed independently from the primary tables
(section 8). Nothing was committed; `data/search/` and the running search were not touched.

Membership of the oncosphere-antigen family (OAF) and of the oncA-like group is an INPUT everywhere. The antigen
team's revised tables landed during the round; the copy used here is frozen at
`data/orthology/membership_inputs/r1_20261212T0026/` (md5 623911b9… / 4b795ba9…). The antigen team re-wrote
`results/antigen_family/proteome_*.tsv` once more at 01:41; the member sets (tag, gene) are identical to the frozen
copy (371 and 280 rows; only unit-score columns differ in 12 rows), so no number here changes. "r1" = that version, "r0" = the pre-revision
tables (`data/antigen_family/round0_snapshot/`). Numbers are given as r1, with r0 in parentheses where they differ.

## 1. Results in numbers

1. **"The one lineage-specific innovation" does not survive outside the 22-family list.**
   - Among the 22 pre-specified adhesion-domain families the OAF is still the only one with a stable
     "expanded in Taeniidae" call (232/232 conditions): present in 7/7 Taeniidae and 0/7 other gene sets, one Dollo
     gain on the Taeniidae stem, no loss. Genes: *T. solium* 42 (34), *T. saginata* 59 (45), *T. asiatica* 71 (51),
     *T. multiceps* 86 (67), *H. taeniaeformis* 36 (28), *E. multilocularis* 16 (15), *E. granulosus* 23.
   - Host-interface panel, same counting and same rules: **GP50 (Pfam PF18997) and the 8-kDa "Taeniidae antigen"
     (PF05596) are two further cestode-restricted families** — GP50 25 / 83 / 75 / 56 / 9 / 24 / 7 in the seven
     Taeniidae and 41 in *H. microstoma*; 8-kDa 11 / 28 / 14 / 37 / 4 / 10 / 9, *H. microstoma* 7, *M. corti* 1;
     neither occurs in any of the 12 non-cestode sets (incl. a monogenean, a second trematode, three
     lophotrochozoans). They are not "expanded in Taeniidae" by the rule (16/232 and 32/232 conditions) because
     *H. microstoma* carries them. Tetraspanins are not expanded (Taeniidae 24–41 vs other flatworms 38–59,
     *M. lignano* aside; 0/232). The oncA-like group is cestode-restricted (5 *M. corti* genes) and
     taeniid-enriched (24–32/232 conditions).
   - Family-agnostic screen over ALL orthogroups: **331 Taeniidae-restricted multi-copy root orthogroups**
     (338 Taeniidae-level HOGs, 351 superfamilies), 20 of them with a majority of predicted-secreted members.
     The OAF superfamily ranks 1/351 by taeniid copies (1/18 among the secretory ones); its largest single
     orthogroup OG0000177 ranks 9/331 (1/331 by *T. solium* copies; 2/20 secretory). Of the 17 non-OAF secretory
     groups 11 have no *T. solium* member and only **three are supported by complete, transcribed *T. solium*
     models: OG0000088** (3/41/28/12/9/1/3 copies; small acidic secreted proteins, two members at > 1,000 TPM in
     eggs), **OG0002748** (cyst, up to 6,700 TPM) and **OG0007978** (*Taenia*-only, GPI, cyst up to 20,714 TPM).
2. **Species differences in family size are a genome-wide property.** Reviewer check reproduced exactly (86 root
   orthogroups ≥ 56 taeniid copies; *T. solium* median share 0.130, other *Taenia* 0.193–0.219, *Echinococcus*
   0.055–0.066). At Taeniidae-level HOGs ≥ 56 copies, TE-derived groups excluded (n = 47), pooled shares are
   *T. solium* 7.6 %, *T. saginata* 27.2 %, *T. asiatica* 25.5 %, *T. multiceps* 32.3 %, *Hydatigera* 1.8 %,
   *Echinococcus* 2.4 / 3.2 %. Against 50 size-matched HOGs the *T. solium* OAF count is 1.60× (1.64×) its expected
   share (74th percentile); other *Taenia* 0.66–0.85×. Neither "*T. solium* has fewer members" nor "*Taenia* >
   *Echinococcus*" is a family result; all panel families show the same profile.
3. **Depletion statements: 1 retained as a call, 3 descriptive, 3 dropped** (rule in section 3).
   - Retained: **C-type lectins** — stable in 224/224 conditions (and 112/112 in the InterProScan-independent
     Pfam-only layer); outgroups polarise it as a loss in the parasites (Pfam-only genes: trematodes + cestodes 2–9,
     *S. mediterranea* 34, *M. lignano* 61 clusters, lophotrochozoans 114–417, vertebrates 83–90). **Not
     Neodermata-wide:** the monogenean *G. salaris* has 24 (lower bound; gene set 48.7 % BUSCO-complete).
   - Descriptive only: complete adhesion GPCRs (GAIN/GPS + 7TM: 0–1 per neodermatan set vs 3 / 9 / 6–34 / 32–35;
     stable for the strict object only); VWA-domain proteins of any architecture (2–4 in all 12 neodermatan sets vs
     14 / 46 / 72–148 / 46–48; stable for the permissive object and Pfam-only); TSR proteins of adhesion-type
     architecture (1–3 per taeniid; fragile, polarity unresolved).
   - Dropped: claudin (222/224; fails with BUSCO adjustment when *S. mediterranea* is left out; polarity ambiguous),
     CUB (113/224; depends on *M. lignano*; *F. hepatica* has 38), LDLa (109/224).
4. **Withdrawn statistics.** All Mann–Whitney p / BH q, z-scores, Cliff's δ and the `tsol_outlier` flag are removed
   from module 08 and its documents. Documented reasons (`results/adhesome/withdrawn_statistics.tsv`): smallest
   exact p 2/792 = 0.00253, smallest attainable BH q 0.0505 with 20 families; the OAF p (0.0042) was asymptotic
   while untied families got exact p (0.0101); z = 0.55 was against 11 flatworm sets, −0.26 against the six other
   Taeniidae. Replacement: *T. solium* OAF rate 34.0 (27.5) per 10k genes, rank 4/7 among Taeniidae and 4/4 among
   *Taenia* (other *Taenia* 44.8–68.8 per 10k under r1; 34.2–53.6 under r0).
5. **Lineage-specificity enrichment, one pre-specified like-for-like comparison** (Pfam-GA genes on both sides,
   OAF and oncA-like removed): 2/223 vs 120/7,438, OR 0.55 (95 % CI 0.07–2.06) [r0: 4/230, OR 1.08 (0.29–2.88)].
   Referee's variant reproduced exactly on r0 (11/272, OR 2.56; 4/258, OR 0.96). The only excess is carried by the
   oncA-like group (excluding OAF only: OR 2.70, 1.24–5.23). Circular and wrong-background tests deleted.
6. **InterProScan candidate-subset ascertainment.** UniProt InterPro truth: prefilter recall ≈ 100 % for proteins
   with a Pfam-GA domain of the family, but **63 % (human), 62 % (pig), 74 % (*T. solium* GenBank set) for
   InterPro-only members** (misses in IgSF, FnIII, EGF, VWA). InterProScan on 2 × 500 random non-candidates: 1/500
   missed in *S. mediterranea* (≈ 34 genes, upper 95 % bound 186), 2/500 in *T. saginata* (≈ 51, upper 183).
   Consequence: counts of promiscuous-domain families are lower bounds; the OAF (no InterPro accession) and the
   Pfam-only layer are unaffected; the C-type-lectin call would need ≈ 11–12 missed genes per taeniid set to
   flip (none observed, not excluded by a 500-protein sample).
7. **Egg-specific genes, genome-wide.** Reviewer rule reproduced (123 genes; 122 in the 12,356-gene proteome; 11
   in the adhesome). Two evidence definitions, swappable by parameter:
   - interim rule of this team (TPM ≥ 10 and ≥ 10 reads per egg library, < 2 TPM in all 31 cyst libraries):
     106 strict / 372 lenient genes; 22 secreted or GPI; OAF 5 of 22 (3 of 7 strict), 26–30 % of their summed TPM;
   - expression team's calibrated classes (`results/expression/egg_evidence_genes.tsv`, frozen copy, landed
     01:19): 64 egg-specific genes, **10 secreted or GPI, 5 of them OAF** (4 under r0), 28–31 % of their TPM
     (26 % under r0).
     74 of the 106 and 333 of the 372 interim genes are "not above background" on that scale: the interim tiers
     over-call.
   - Robust under both: TSOL18 (TsM_000390400) is the only spliced, replicated egg-specific secreted gene; the
     most abundant egg-specific transcript TsM_000027300 (8,897 / 6,161 TPM; 45–55 % of the egg-specific secreted
     TPM) is outside the OAF and outside the adhesome; the OAF is a large part, not the whole, of this set.
     Everything here rests on two poor stool-derived libraries and an egg-vs-cyst contrast only.

## 2. Host-interface comparator panel (R2-03, R2-04, R1-37)

Definition: `config/host_interface_families.tsv` (+ README); every family by Pfam-39 GA signature (clan-resolved,
same scan as the adhesion families), no keywords; 24/24 PMIDs checked against PubMed records. It is context: it is
not merged into any adhesome count and `config/adhesion_families.tsv` is unchanged.

| group | families (signature) |
|---|---|
| host_interface | tetraspanin PF00335; GP50 PF18997 (DUF5727 — GP50 has a Pfam family, so no custom profile was needed); 8-kDa / Taeniidae antigen PF05596; Kunitz PF00014; papain-type C1 peptidases PF00112; trypsin-like S1 PF00089 |
| adhesion_candidate_not_in_config (R2-04, recorded decision: outside the 22-family census in round 1) | fasciclin PF02469; glypican PF01153; syndecan PF01034; CD36 PF01130 |
| junction_context (R1-37) | innexin PF00876; neurexin IV / Caspr architecture (PF00754 AND laminin G) |
| moonlighting_context | enolase; annexin PF00191; 14-3-3 PF00244 |

Counts per gene set (genes with the signature; `results/host_interface/panel_counts_by_species.tsv`; my independent
recount from `results/domains/*.pfam*.tsv` agrees for every Pfam family and species):

| family | Tso | Tsa | Tas | Tmu | Hta | Emu | Egr | Hmi | Mco | Sma | Fhe | Gsa | Sme | Mli | Mgi | Lgi | Cte | Hsa | Ssc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| tetraspanin | 38 | 31 | 31 | 29 | 24 | 41 | 35 | 47 | 38 | 52 | 44 | 19 | 59 | 170 | 68 | 39 | 50 | 33 | 35 |
| GP50 | 25 | 83 | 75 | 56 | 9 | 24 | 7 | 41 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 8-kDa antigen | 11 | 28 | 14 | 37 | 4 | 10 | 9 | 7 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Kunitz | 26 | 22 | 20 | 22 | 20 | 22 | 15 | 21 | 27 | 18 | 18 | 15 | 5 | 13 | 50 | 27 | 36 | 17 | 26 |
| C1 peptidase | 10 | 12 | 12 | 13 | 6 | 10 | 16 | 7 | 8 | 14 | 81 | 13 | 20 | 28 | 18 | 22 | 17 | 13 | 13 |
| trypsin S1 | 5 | 5 | 6 | 5 | 5 | 6 | 6 | 10 | 6 | 33 | 9 | 40 | 27 | 44 | 37 | 57 | 41 | 119 | 136 |
| fasciclin / glypican / syndecan / CD36 (Tso) | 3 / 3 / 2 / 5 | | | | | | | | | | | | | | | | | | |
| innexin | 22 | 19 | 19 | 17 | 20 | 20 | 18 | 21 | 16 | 15 | 23 | 25 | 67 | 112 | 17 | 12 | 29 | 3 | 2 |
| OAF (r1, reference row) | 42 | 59 | 71 | 86 | 36 | 16 | 23 | 0 | 0 | 0 | NA | NA | 0 | 0 | NA | NA | NA | 0 | 0 |
| oncA-like (r1, reference row) | 18 | 70 | 47 | 89 | 19 | 2 | 13 | 0 | 5 | 0 | NA | NA | 0 | 0 | NA | NA | NA | 0 | 0 |

Under the same rules as the adhesion families (`results/host_interface/panel_calls_same_rules.tsv`): expanded in
Taeniidae — OAF only; lineage-restricted — OAF (Taeniidae), GP50 (gain on the *Hymenolepis* + Taeniidae stem),
8-kDa antigen and oncA-like (Cestoda stem); all others widespread and not expanded. Trypsin-like S1 peptidases
are a depletion candidate in cestodes (190/224 conditions; not stable; not pursued). GP50 and PF05596 are
cestode-seeded Pfam models and carry the same ascertainment circularity as the OAF (best non-cestode protein 10.7
and 13.1 bits below the gathering threshold). Reviewer numbers reproduced except syndecan (2, not 1: one weak
26.5-bit hit) and GP50 (25 by Pfam vs 23 by the reviewer's blastp, which is reproduced exactly; 22 shared).
*T. solium* per-gene table with topology, orthology, host similarity and expression: `panel_tsol_genes.tsv`
(174 genes). Not included for lack of a specific signature or a citation that could be verified: paramyosin,
contactin / neuroglian / other septate-junction components, CAP/VAL proteins, serpins, astacins.

## 3. Rules now in force (species policy, denominators, calls)

- **Species policy** (`workflow/08_adhesome/species_policy.tsv`): *M. lignano* enters as 95 %-identity clusters
  (49,013 genes → 25,598 clusters; of 549 orthogroups single-copy in the other 13 species it is single-copy in
  15 raw and 360 collapsed) and every free-living contrast is also computed without it; `tsol_gb` never enters a
  comparison; hosts are a control; the five outgroups enter only the Pfam-only layer.
- **Denominators** in every count table: absolute count, per 10k gene models, BUSCO-adjusted, per 1,000 complete
  BUSCOs, per 1,000 complete flatworm-core genes. The flatworm core is defined leave-one-out from the
  Platyhelminthes-level HOGs (2,201–2,707 HOGs per focal species); complete (single + duplicated) is 82–99 % in
  Taeniidae (*T. solium* 96 %, *T. multiceps* 82 %) against 56–76 % by metazoa_odb12.
- **Call rule:** the legacy thresholds are kept, but a depletion / expansion call is retained only if it holds
  under all four denominators, both *M. lignano* policies, every leave-one-comparator-out variant and both
  strict and permissive definitions (224–232 conditions per family), AND — for depletion — the outgroups polarise
  it as a loss. A call stable under one definition only is kept as descriptive only when the two definitions count
  different biological objects (stated per family in `56_depletion_decision.py`). Strict counts are also given as
  a range with and without architecture-"uncertain" genes (R1-37); no retained statement depends on it.
- **Counts on the tree:** Dollo (presence) and Wagner (counts) parsimony on the 14-species tree and on a 19-tip
  tree with outgroups (two neodermatan topologies; the alternative changes branch placement, no verdict).
- **CAFE** is nomination only: 1,407 of 5,894 families have uncorrected p < 0.05 (≈ 295 expected by chance), one
  λ and one error model, no seed, lineage-specific families (incl. the OAF) untested; no CAFE call is reported.

## 4. Status per triage id

| id | status | what changed | evidence |
|---|---|---|---|
| R2-03 | done | host-interface comparator panel, 15 families, 20 gene sets, same counting and same call rules; OAF ranked beside GP50, 8-kDa, tetraspanins | `config/host_interface_families.tsv`; `results/host_interface/` (`panel_*`, `SUMMARY.md` §1–8); `workflow/14_host_interface/0*–2*` |
| R2-04 | done | fasciclin, glypican, syndecan, CD36 counted as panel rows; decision recorded (not added to the 22-family census while the search library is fixed) | same; `config/host_interface_families.README.md` |
| R1-37 | done, in reduced form | tetraspanins, innexins and a neurexin-IV/Caspr row in the panel; strict counts as a range with / without "uncertain" architectures. Not done: other septate-junction components (no clean signature); gene-by-gene resolution of uncertain architectures; the inclusion-principle sentence is a writing item | `panel_counts_by_species.tsv`; `results/adhesome/family_counts_by_species_v2.tsv` (`n_genes_strict_lower/_upper`) |
| R2-05 | done | genome-wide egg-specific / egg-enriched table with domains, secretion, orthology, lineage, host similarity, memberships; evidence definition is a parameter; run under the interim rule and under the expression team's calibrated classes | `results/host_interface/egg_*` (`.calibrated` variants, cross-tab, named-genes check); `SUMMARY.md` §9; `workflow/14_host_interface/30_*, 31_*` |
| R1-22 | done (light version) | five outgroup gene sets (UniProt 2026_04 UP000005408, UP000030746, UP000014760; WBPS19 *G. salaris* PRJNA244375, *F. hepatica* PRJEB58756), clan-complete Pfam subset proven identical to the full scan (33,731/33,731 domain rows in three existing sets), completeness, Pfam-only counts, polarity, decision table | `manifests/outgroup_*`; `data/outgroups/`; `results/adhesome/outgroups/`; `results/adhesome/outgroup_polarity.tsv`, `depletion_statements_decision.tsv`, `tree_count_reconstruction_20taxa*.tsv` |
| R1-24 | done | one *M. lignano* policy, applied everywhere | `species_policy.tsv`; `data/orthology/mlig_clusters/`; `05_cluster_mlig.sh`, `06_mlig_policy_summary.py` |
| R1-25 | done | leave-one-out flatworm core set; missing / fragmented / duplicated per species | `results/adhesome/flatworm_core_completeness.tsv`; `07_flatworm_core.py` |
| R1-27 | done | absolute counts and four denominators in the main count table | `family_counts_by_species_v2.tsv` |
| R1-26, R3-12 | done | tests removed; counts, ranges, presence patterns and gains / losses on the tree instead; no phylogenetic regression (triage) | `50_comparative.py`, `comparative_lib.py`, `51_comparative_effects.py`; `comparative_effects.tsv`, `tree_count_reconstruction.tsv`, `figures/fig_counts_on_tree.*`, `withdrawn_statistics.tsv` |
| R1-15, R3-13 | done | z-scores replaced by rank and range among Taeniidae and among *Taenia* | `comparative_effects.tsv` (`tsol_rank_*`) |
| R3-14 | done | stability table over denominators, *M. lignano* policy, leave-one-out, definitions; unstable calls dropped | `call_stability.tsv`, `call_stability_conditions.tsv`, `depletion_statements_decision.tsv` |
| R3-15 | done | one pre-specified comparison, two strata side by side, circular test deleted | `workflow/09_orthology/13_enrichment_prespecified.py`; `results/orthology/adhesion_enrichment_prespecified.tsv` |
| R3-38 | done | docstring, README, SUMMARY and figure labels state the CAFE scope; no CAFE redo | `09_expansions_and_gene_table.py` (docstring only), module-09 README / SUMMARY §6 |
| R3-23 | done | UniProt InterPro truth for human, pig and the *T. solium* GenBank set; InterProScan on 2 × 500 random non-candidates (seed 20261211) | `results/adhesome/ips_ascertainment*.tsv`; `04_*`, `55_ips_ascertainment.py`; `data/interpro/ascertainment/` |
| R1-10 | done | large-family share control at Taeniidae-level HOGs with TE flags; focal families against size-matched expectation | `results/orthology/large_family_share_*.tsv`, `figures/fig_large_family_share.*`; `21_large_family_share.py` |
| R1-06 | done | family-agnostic screen at orthogroup, Taeniidae-HOG and superfamily level; ranks of OAF, oncA-like and all panel families; critical assessment of the other secretory restricted families | `results/orthology/taeniid_expansion_screen_*.tsv`, `taeniid_restricted_secretory_families.tsv`, `superfamily_components.tsv`; `22_*, 24_*` |

## 5. Key numbers old → new

| item | before | now |
|---|---|---|
| OAF vs other flatworms | "Cliff's δ = 1.0; q = 0.051" | present in 7/7 Taeniidae, 0/7 other sets; one gain on the Taeniidae stem; no test |
| *T. solium* within Taeniidae | "not an outlier (z = 0.55)" | 34.0 (27.5) per 10k genes; rank 4/7 Taeniidae, 4/4 *Taenia*; 1.6× its size-matched genome-wide share |
| "depleted" families | C-type lectin, claudin, VWA (permissive); adhesion GPCR, TSP1, CUB, LDLa (strict); "parasitic-flatworm-wide" | call: C-type lectin (trematodes + cestodes; not the monogenean); descriptive: complete adhesion GPCR, VWA, adhesion-type TSR; dropped: claudin, CUB, LDLa |
| "only Taeniidae-specific expansion" | OAF | OAF only within the 22 families; GP50 and 8-kDa cestode-restricted; 331 Taeniidae-restricted multi-copy orthogroups genome-wide, OAF superfamily the largest, 3 other secretory groups supported in *T. solium* |
| enrichment of lineage-specific genes | 21 tests incl. OR 9.2 (circular) and OR 0.24 (wrong background) | one comparison: OR 0.55 (0.07–2.06) [r0 1.08] |
| completeness yardstick | metazoa_odb12 complete 56–76 % (Taeniidae) | + flatworm core 82–99 % |
| *M. lignano* | 49,013 genes, in or out ad hoc | 25,598 clusters, and every contrast also without it |
| InterProScan prefilter recall | 9/10 in one run | Pfam stratum ≈ 100 %; InterPro-only stratum 62–74 %; 1/500 and 2/500 random non-candidates missed |
| egg-specific genes | 96/217 "egg-detected" surface candidates (TPM ≥ 1) | 106 / 372 (interim) or 64 (calibrated) genome-wide; 22 or 10 secreted / GPI; OAF 5 of them |
| strict adhesome, *T. solium* (uniform topology) | 155 | 161 with r1 membership (provisional until the per-gene table is rebuilt) |

## 6. Schema and semantic changes for the integration team

1. `results/adhesome/comparative_stats.tsv`: columns `z_tsol_vs_flatworms`, `cliffs_delta_taen_vs_otherflat`,
   `mwu_p_exploratory`, `mwu_bh_q_exploratory`, `tsol_outlier` removed; all other columns unchanged; `call` is the
   LEGACY rule (still read by `03_recompute_adhesome.py:363` and `07_consistency_checks.py:200`).
2. Module 11 still re-implements the withdrawn statistics. To remove: `03_recompute_adhesome.py:334–356`,
   `08_key_numbers.py:179, 185–187` (`adhesome_z_tsol`, `oaf_cliffs_delta`, `oaf_mwu_bh_q`, `oaf_z_tsol`),
   `synthesis_template.md:102, 122, 124`. Replacements: `results/adhesome/comparative_effects.tsv`
   (`presence_pattern`, `dollo_gain_node`, `tsol_rank_*`, ranges), `call_stability.tsv:call_stable`,
   `depletion_statements_decision.tsv:statement_status`. The CLI `51_comparative_effects.py --genes-table …
   --oaf-members … --onca-like …` can be called on the canonical per-gene table directly.
3. `results/orthology/adhesion_enrichment_tests.tsv`: 4 circular and 4 "vs all genes" rows deleted, 12 rows kept
   with a `status = superseded` column (check C21 still runs). `05_orthology_recompute.py:88–104` should read
   `adhesion_enrichment_prespecified.tsv` instead.
4. `results/orthology/adhesion_family_summary.tsv`, `adhesion_phyletic_x_host.tsv`,
   `data/orthology/tsol_adhesion_membership.tsv`, `fig_adhesion_composition.*` changed on re-run because
   `config/adhesion_families.tsv` had gained PF20805/PF20806 (integrin 1 → 5 genes; read by check C08).
5. Primary membership is r1. `all_species_adhesome_canonical.tsv` was built from r0: 19 r1 OAF members are missing
   from it (added as OAF-only strict genes), 62 are relabelled, 10 oncA-like genes are missing (membership-table
   count only), 4 r0 members drop out; 24 `OAF_oncA_mixed` genes count in both rows. List:
   `results/adhesome/membership_changes.tsv`. Rebuild the canonical table, then re-run `51`. r0 outputs carry the
   prefix `membership_round0.` (count regression against the canonical table: 1,770/1,770 rows identical).
6. `manifests/adhesome_*.tsv` are stale: `90_manifest.py` was not run (the directory is outside this team's
   ownership). Re-run it at integration.
7. New files only (no change to existing ones): everything under `results/host_interface/`,
   `results/adhesome/outgroups/`, `results/domains/*.pfam.clansubset*.tsv`, `manifests/outgroup_*`,
   `data/outgroups/`, the `results/orthology/large_family_share*`, `taeniid_expansion_screen*`,
   `tsol_gene_annotation_genomewide.tsv` (12,356 genes × 106 columns) files. Legacy figure PDFs of `80_figures.py`
   and `11_figures.py` now have a fixed creation date (content unchanged).
8. Order of regeneration for `results/host_interface/SUMMARY.md`: `23_write_summary.py` keeps section 8 (written
   by `workflow/08_adhesome/57_panel_same_rules.py`) and rebuilds section 9 from `egg_results.fragment.md`.
9. Tests: `python -m pytest -q -p no:cacheprovider workflow/08_adhesome/tests workflow/08_adhesome/outgroups/tests
   workflow/09_orthology/tests workflow/14_host_interface/tests` (never plain `pytest` at the root).

## 7. Re-run

```bash
bash workflow/08_adhesome/outgroups/run_all.sh      # outgroups (downloads and scans are skipped when present)
bash workflow/14_host_interface/run_all.sh          # panel
bash workflow/08_adhesome/run_all.sh                # module 08 incl. the round-1 block (heavy steps resume)
bash workflow/09_orthology/run_round1_screens.sh    # annotation table, share control, screen, egg tables
```
Membership inputs: `OAF_MEMBERS=… ONCA_LIKE=…` (module 08), `--oaf-members / --onca-like` (all scripts). Egg
evidence: `30_egg_specific_table.py --egg-evidence <tsv>`. Compute used in the round: about 70 min of Pfam subset
scans, 62 min of InterProScan, 14 min of compleasm, the rest seconds to minutes; 1 thread per subagent; 0.9 GB of
disk (0.58 GB is a rebuildable HMM subset).

## 8. Verification by the team lead

- Tests: 105 pass in one call over the four test directories (after the conftest collision was fixed).
- Clean-shell re-runs (`env -i`) of all four drivers: see the last line of this section.
- Recomputed independently from primary tables: all Pfam-defined panel counts in 20 gene sets; the 86-orthogroup
  share check and the N7 pooled shares; the 123 / 122 / 11 egg numbers and the TPMs of TsM_000027300 and TSOL18;
  the Pfam-only depletion counts; minimum p and q arithmetic; the cross-tab of interim tiers against the calibrated
  classes. Opened and read: the stability and decision tables, the screen unit table (sequences and expression
  of the three supported non-OAF secretory families), the tree figure, all four module documents.
- No file outside the team's directories was changed by this team (other teams changed
  `results/antigen_family/`, `results/expression/`, `manifests/rnaseq_samples.tsv` during the round).
- Final check (01:57): two consecutive clean-shell runs of all four drivers gave 233 byte-identical output files;
  the only file that differs is the append-only `manifests/outgroup_fetch_log.tsv`.

## 9. Failed, substituted, not verified; for round 2

Deviations and limits:
- One thread-limit breach: InterProScan's PROSITE step briefly used about 2 cores despite `-cpu 1`; the runner now
  pins the job with `taskset`.
- Outgroups only: proteins with > 50 % of one residue were removed (879 in *F. hepatica*, ≤ 33 elsewhere) because
  they stalled compleasm; the 15 core sets were not refiltered (0–20 such proteins each). The outgroup tree has 19
  tips (no `tsol_gb`). No DeepSig / PredGPI on outgroups (signature counts only).
- The pre-specified superfamily merge rule produced a giant component (2,086 orthogroups); the stricter variant,
  defined beforehand as sensitivity, is the operative level. The TE-suspect heuristic (≥ 80 % of members without
  a Pfam domain, ≥ 56 copies) and the WBPS RepeatMasker track both flag the OAF itself; ranks are therefore given
  under three filters, and only classified TE repeats count as TE evidence.
- Judgement calls to review: which definition-dependent depletions count as "different biological object"
  (adhesion GPCR, VWA, TSR → descriptive); claudin dropped on 2 of 224 conditions.
- Not verified: the *M. lignano* whole-genome-duplication citations (marked in the README); the statements
  attributed to the 24 panel references (bibliographic records only); the expression team's calibrated scale
  (used as delivered; its threshold of ≈ 2,000–2,900 unique exon fragments also excludes TsM_000522700 at
  736 / 816 TPM and TsM_001173000 at 1,712 / 1,315 TPM with a local density ratio of 24.5 — an observation for
  that team, not adjudicated here).
- Found outside this team's ownership, not fixed: `workflow/05_domains/pfam_scan.py` compares Pfam accessions with
  the IDs given in `#=GF NE` lines, so the nested-family exemption never fires in the existing Pfam tables (the
  outgroup scans reproduce the same behaviour by importing it); `workflow/08_adhesome/11_run_compleasm.sh` run
  from the repository root picks up the HMMER2 `hmmsearch` inside the InterProScan directory (the outgroup script
  avoids this; the 15-set script was not re-run). For the antigen team: one *T. asiatica* OAF member sits in the
  HSP70 orthogroup OG0000002; under r1 the mixed orthogroup OG0000011 holds 76 OAF genes beside 183 oncA-like.

For round 2:
1. R2-36: family heat map with the panel rows below the adhesion families (tables are ready).
2. R2-49: targeted miniprot / tblastn of GP50, 8-kDa, tetraspanin and the egg-specific secreted proteins
   (incl. OG0000088 / OG0002748 / OG0007978) against the four assemblies.
3. R3-24: TMbed on the missing species when the GPU is free (the README threshold statement is corrected: 2.2).
4. R3-39 (host-similarity sensitivity) — not started.
5. InterProScan recall of 62–74 % for InterPro-only members: either run InterProScan on whole proteomes when
   CPU is free (≈ 75 h) or restrict cross-species statements on IgSF / FnIII / EGF / VWA to the Pfam-only layer.
6. Final swap of the egg-evidence definition once the expression team's scale is final; orthologue oncosphere
   expression for the egg table (R2-50).
7. Rebuild of the canonical per-gene table with the final membership, then one regeneration of key numbers.
8. Read-depth dosage for the OAF, GP50 and 8-kDa families (the share control shows assembled-copy differences
   are genome-wide; only reads can turn them into copy number).
9. A second free-living flatworm with a usable annotation: the free-living side of every contrast is
   *S. mediterranea* plus *M. lignano* clusters.
