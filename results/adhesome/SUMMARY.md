# T. solium adhesome — gene-level summary (workflow/08_adhesome)

Replaces the HSP-count tables of the 2024 draft (old Tables 2–7). One row per gene; primary gene set =
WormBase ParaSite 19 *T. solium* (`TsM_*`, 12,356 genes); 14 comparator gene sets (GenBank re-annotation of
the same genome, 6 other Taeniidae, 2 other cestodes, *S. mansoni*, 2 free-living flatworms, human, pig).
Methods, versions, rules: `workflow/08_adhesome/README.md`; columns: `data_dictionary.tsv`.

## 1. Headline numbers (T. solium, WBPS)

| definition | genes | per 10k genes |
|---|---|---|
| **permissive** — ≥ 1 non-legacy adhesion family at any evidence level | **356** | 288 |
| **strict** — high-confidence family **and** class ∈ {oncosphere antigen, classical CAM, adhesion GPCR, ECM, lectin, junction-cytoplasmic} | **168** | 136 |

The strict count (168) uses *T. solium*'s own gene-level topology (TMbed); it is a *T. solium*-only number and is
never set beside a cross-species value. Cross-species statements use the permissive, topology-independent layer
(§3; round 2, S3-11).

All counts in this section are the canonical round-1 recount with the oncosphere-antigen family (OAF) defined by module 10's unit-level rule (`results/integrated/tsol_adhesome_master.tsv`, `results/integrated/key_numbers.tsv`). Module 08's own per-gene outputs (`tsol_adhesome_genes.tsv`, `tsol_class_counts.tsv`, `summary_numbers.json`, `figures/fig2_*`) still carry the round-0 OAF homology call (strict 167, OAF class 40) and are to be regenerated.

* **Evidence** (permissive): Pfam-GA 249; InterPro non-Pfam member DB only 86; OAF unit rule of module 10
  (round 1) only 19; Pfam sub-GA only 2. InterProScan adds 86 genes (24 %) that Pfam GA misses
  (FnIII via SMART/PROSITE/CDD, cadherin repeats via SMART/PROSITE, catenins/claudin via PANTHER, ...).
* **Adhesion-family tier** (column `primary_tier`; strict / permissive): core adhesion 148 / 335, ECM 11 / 12, junction-cytoplasmic 9 / 9.
* **Architecture class** (permissive; strict classes in bold): **classical CAM 88** (cadherins 42,
  protocadherins 11, Ig/FnIII CAM-like, integrins 5 = 4 α + 1 β, claudin-like 2); **taeniid oncosphere-antigen
  family 42** (= the 42 OAF unit-bearing genes); **ECM component 22** (fibrillar and type-IV collagens, laminins, perlecan-like); **junction-
  cytoplasmic 9** (vinculin/talin 5, catenins 4); **lectin 6** (2 galectins, 4 C-type-lectin proteins);
  **adhesion GPCR 1** (GAIN + GPS + 7TM). Not strict: receptor with adhesion-type ectodomain 35
  (Notch/Delta, LDLR-like, semaphorin, GPS-single-TM proteins), receptor enzymes with Ig/FnIII ectodomain
  (RTK, receptor-PTP) 9, secreted single-module proteins 43, intracellular proteins with promiscuous modules
  (titin/twitchin-like, VWA of proteasome/Sec23 type) 14, uncertain 87 (76 of them have no SP and no TM but
  no positive intracellular evidence — mostly short, probably incomplete 2013 models).
* **Primary family** (strict): cadherin 42, oncosphere antigen 42, Ig 22, protocadherin 11, collagen 11,
  FnIII 6, vinculin/talin 5, laminin 5, integrin 5, catenin 4, C-type lectin 4, others ≤ 3.
* **Topology** (permissive; WBPS19 models): secreted 92, GPI-anchored 12, type-I single-pass 58, other single-pass 53,
  multi-pass 6, no SP / no TM 123, N-terminus incomplete without TM 12.
* **Adhesion-type domain predicted extracellular** (a topology prediction, not localisation; column `surface_candidate`):
  **217** permissive / **132** strict (conservative SP rule — both local predictors, or one + UniProt SignalP:
  182 / 109); 12 unknown. On the selected gene models (WP-E) 220 / 135. Strict genes with the domain predicted
  extracellular: classical CAM 79, oncosphere-antigen family 29, ECM 19, lectin 4, aGPCR 1
  (`results/integrated/tsol_adhesome_master.tsv`).
  - **egg RNA evidence** (unique spliced fragments on annotated introns in ≥ 1 of the 2 egg libraries;
    `egg_rna_evidence` of `results/expression/egg_evidence_genes.tsv`): 13 / 217 (6 in both libraries); strict
    9 / 132 (4); all genes 7.1 %. Absence of spliced reads is not evidence of absence (detection power:
    `results/expression/SUMMARY.md` §6); descriptive only. The former TPM ≥ 1 flag is withdrawn
    (`results/expression/SUMMARY.md` §7).
  - **activation-responsive** (module-06 round-1 definition: union-BH padj < 0.05 of the |LFC| > 1 test in ≥ 1 of
    the six successive-phase culture contrasts; `results/expression/activation_response.tsv`): 8 / 217 (3.7 %);
    strict 6 / 132 (4.5 %); 276 of 9,986 tested genes (2.8 %). Down on evagination (EV vs PRE, taurocholate arm):
    four collagens and one laminin; up early in culture (PRE vs NC): one EGF-domain gene and the OAF member
    TsM_001033500.
* **Gene-model quality** (permissive): 18 lack an initiator Met (3 strict); 98 have a same-family neighbour
  ≤ 20 kb away on the contig (20 same-family neighbour pairs, summed over families, look like split models); 76 differ from the GenBank model; 10 have no GenBank
  counterpart in the validated crosswalk; for 15 the selected gene model (WP-E) differs from WBPS19.

## 2. Positive controls

| antigen | WBPS gene | strict | evidence | SP: DeepSig / TMbed / UniProt SignalP | topology | egg RNA evidence (`egg_rna_evidence`) |
|---|---|---|---|---|---|---|
| TSOL18 | TsM_000390400 | yes | OAF unit rule only (Pfam fn3 sub-GA 17.8 bits; **no InterPro signature from any member DB, incl. Gene3D/SUPERFAMILY**) | yes / yes / – (no 1:1 GenBank counterpart) | secreted | spliced, replicated, strong |
| TSOL16 | TsM_000130200 | yes | OAF unit rule only | yes / yes / yes | secreted | spliced, one library † |
| TSO45 family | TsM_000794200 | yes | InterPro (SMART FN3) | yes / yes / – | GPI-anchored | spliced, one library |
| TSO45 family | TsM_001089600 | yes | Pfam-GA fn3 + SMART/PROSITE/CDD FN3 | no / yes / no | GPI-anchored | no spliced read |
| TSO45-4-type two-FnIII product (contig-edge model) | TsM_001089500 | yes | OAF unit rule only | yes / yes / no | secreted | no spliced read |
| Tso31 | TsM_000203200 | yes | OAF unit rule only | yes / yes / yes | GPI-anchored | no read of any kind † |

All six are in the strict adhesome (class oncosphere antigen), all with a predicted SP (5/6 by both local
tools) and have their adhesion-type domain predicted extracellular. † TSOL16: its spliced egg reads lie on a
3'-UTR junction outside the CDS model (5801-5879), almost only in one library; Tso31: no egg fragment on exons,
introns or 3' flank in either library, which is not evidence of absence (detection power,
`results/expression/SUMMARY.md` §5-6). TSOL18 is invisible to any Pfam-GA or InterPro definition; only the
family's own unit models find it. Crosswalk caveat for the antigen-family analysis: GenBank TSMEX_007196 (best
TSOL18 match, E = 4e-77) is a 434-aa GenBank fusion of TSOL18 exons 1-2 with the downstream gene TsM_000955400;
the validated crosswalk lists both partners (`results/integrated/consistency_issues.tsv` C12).

## 3. Comparative analysis (revised in round 1: no tests; species policy, four denominators, stability rule)

Counts below use the per-gene table `results/integrated/work/all_species_adhesome_canonical.tsv` with the
family membership of the OAF and the oncA-like group taken from the FROZEN ROUND-1 tables of the antigen team
(`data/orthology/membership_inputs/r1_20261212T0026/`, md5 in `comparative_effects.run.json`); the round-0 numbers
(the membership the canonical table was built from) are given in parentheses where they differ, and the round-0 run
(`membership_round0.*`) reproduces `results/integrated/family_counts_by_species_canonical.tsv` exactly (1,770/1,770
rows, `membership_round0.family_counts_v2_regression.tsv`). Strict counts use the uniform cross-species topology.
Tables: `family_counts_by_species_v2.tsv` (absolute counts + all denominators), `comparative_effects.tsv`
(ranges, medians, log2 ratios, *T. solium* rank, presence pattern, Dollo/Wagner), `call_stability.tsv`,
`tree_count_reconstruction.tsv`, `depletion_statements_decision.tsv`, `outgroup_polarity.tsv`,
`figures/fig_counts_on_tree.*`. Methods: `workflow/08_adhesome/README.md`.

**Species policy.** *M. lignano* enters as 95 % identity clusters (49,013 genes → 25,598 clusters; the residual
duplication is paralogues < 95 % identical, consistent with a reported whole-genome duplication: of 549
orthogroups single-copy in the 13 other species, *M. lignano* is single-copy in 15 raw and 360 collapsed);
every free-living contrast is also run with *S. mediterranea* alone; `tsol_gb` is never a data point; hosts are
a control only.

**Denominators.** Absolute count; per 10k gene models (gene-model number 9,896–49,013 is annotation-driven);
per 10k / BUSCO C (metazoa_odb12; Taeniidae 56–76 %, which mixes true gene loss and annotation gaps); per
1,000 complete BUSCOs; per 1,000 complete flatworm-core HOGs (leave-one-out core of 2,201–2,707 OrthoFinder
HOGs; complete incl. duplicated: Taeniidae 82–99 %, *T. solium* 96 %, other flatworms 82–95 %, *M. lignano*
clusters 87 %; `flatworm_core_completeness.tsv`). The flatworm core is a better yardstick between flatworm
annotations than BUSCO but is defined from the same annotations (caveats in the README).

**Whole adhesome — not expanded (cross-species statement on the permissive, topology-independent layer; round 2,
S3-11).** Permissive adhesion-domain genes per 10,000 gene models: Taeniidae 222–358 (*T. solium* 283, rank 5/7; the
cross-species set of 350 *T. solium* genes leaves out 6 secretome-only InterPro genes for uniformity), other flatworms
220–290 (*H. microstoma*, *M. corti*, *S. mansoni*, *S. mediterranea*, *M. lignano* raw gene set); log2(mean Taeniidae /
mean other flatworms) +0.14 (+0.07 with *M. lignano* as 95 % clusters, +0.17 without it); hosts 617–753 (log2 −1.26).
Recomputed from `family_counts_by_species_v2.tsv` (ALL_ADHESOME) by `workflow/08_adhesome/58_r2_cross_species_layers.py`
→ `r2_cross_species_layers.tsv` (species × layer, column `use`) and `r2_cross_species_layers_summary.tsv`; the log2
values equal `comparative_effects.tsv` (`log2_taeniidae_vs_otherflat__per_10k_genes__mlig_raw` 0.138 /
`__mlig_collapsed` 0.07 / `__mlig_excluded` 0.174).

*Supplementary only — strict cross-species values; topology by a hydrophobicity fallback calibrated on T. solium
(DeepSig + Kyte–Doolittle, `40_topology_classify.py`, column `in_strict_uniform`); not for the main text and not
comparable with the T. solium strict count of 168 on its own topology:* strict log2(Taeniidae / other flatworms) with the
*M. lignano* raw gene set +0.11 (`r2_cross_species_layers_summary.tsv`). Strict genes per 10k: Taeniidae 123–178 (122–164;
*T. solium* 130 (125), rank 6/7, lowest of the 4 *Taenia*), other cestodes 98–131, *S. mansoni* 143, free-living
165–173 (*M. lignano* clusters / *S. mediterranea*), hosts 328–387. log2(Taeniidae / other flatworms), strict:
+0.05 per 10k (−0.02), +0.34 BUSCO-adjusted (+0.26), −0.05 per complete BUSCO (−0.12), −0.41 per complete core HOG
(−0.49) (*M. lignano* collapsed; +0.02 to +0.36 with it excluded); absolute counts −0.36 (−0.44). The adhesome is
≈ 2.4 × smaller than in the hosts (log2 −1.28 per 10k).

**Membership version (round 1 vs round 0).** The frozen round-1 tables list 371 OAF genes and 280 oncA-like genes;
24 genes (`OAF_oncA_mixed`) are in both and are counted in both rows (and in neither `fn3_excl_*` row). Relative
to the per-gene table: 62 round-1 OAF members carried only other labels there (mostly `fn3`) and now get the OAF
label with the OAF architecture class (strict, as every round-0 member is: 294/294), 19 are missing from the table
and are added as OAF-only genes (strict; their other families await the integration rebuild), 4 round-0 members
are no longer members (all *T. solium* WBPS/GenBank genes carrying only the OAF label; they leave the adhesome), and 10
oncA-like members are not in the table (counted in the oncA-like row only). Every such gene is listed in
`membership_changes.tsv`. An intermediate antigen-team version (12 Dec 00:03) had 2 *M. corti* OAF members; the
frozen 00:26 version has none (it lists 5 *M. corti* oncA-like genes instead).

**Expanded in Taeniidae — among the 22 adhesion-domain families of `config/adhesion_families.tsv`, only the oncosphere-antigen
family (OAF) has a call that survives every condition.** OAF genes: *T. solium* 42 (34), *T. saginata* 59 (45),
*T. asiatica* 71 (51), *T. multiceps* 86 (67), *H. taeniaeformis* 36 (28), *E. multilocularis* 16 (15),
*E. granulosus* 23 (23); 0 in every other set (15.0–68.8 per 10k in Taeniidae; 14.1–53.6). Present in 7/7
Taeniidae, 0/2 other cestodes, 0/1 trematode, 0/2 free-living, 0/2 hosts: **one inferred origin (Dollo gain on the
Taeniidae stem, node N7; the same in round 0), no losses** — a single evolutionary event, so no test across species
can add to this description. *T. solium* ranks 4/7 among the Taeniidae and 4/4 among the *Taenia* in both versions
(34.0 per 10k vs 44.8–68.8 in the other *Taenia*; round 0: 27.5 vs 34.2–53.6): it is the lowest *Taenia*, not an
outlier in either direction. Stable under all 232 conditions in both versions (`call_stability.tsv`,
`membership_round0.call_stability.tsv`). Caveat: OAF units are detected with the family's own models; the OAF
was not detected in 12 non-taeniid species (module 10, round 1), but an orthologue diverged at the family's own rate
would be recovered with only about 5 % probability (`results/antigen_family/detection_limit.tsv`), so absence outside
Taeniidae is not shown (the five outgroups of this module were not assessed by the antigen team).
**The oncA-like FnIII group** (not one of the 22 families) is present in 7/7 Taeniidae (2–89 genes; round 0 2–64)
and in *M. corti* (5; 3): Dollo places its gain on the Cestoda stem (N5) with one loss (*H. microstoma*) in both
versions; the legacy expansion rule fails because *E. multilocularis* (2) is not above *M. corti*, so it holds in
only 32/232 conditions — a cestode-level, taeniid-enriched group. FnIII genes outside the OAF and the oncA-like group
are not expanded (permissive Taeniidae 32.8–65.6 per 10k (32.8–94.4) vs other flatworms 37–57; log2 +0.05 (+0.31);
strict, supplementary only (hydrophobicity-fallback topology): −0.42 (−0.24)). The host-interface panel pushed through the same rules
(`results/host_interface/panel_calls_same_rules.tsv`) adds no further Taeniidae expansion: GP50 (PF18997) and the
8-kDa antigen (PF05596) are cestode-restricted but *H. microstoma* carries them too (41 and 7 genes), so they are
cestode-level innovations, not taeniid expansions (16/232 and 32/232 conditions).

**Depletions: decision per statement (`depletion_statements_decision.tsv`).** Rule (team lead): a depletion is
reported as a CALL only if it is stable under every condition and both definitions (above) AND the lophotrochozoan
outgroups (*M. gigas*, *L. gigantea*, *C. teleta*; agent A's Pfam-only layer) place it as a loss in the parasites
rather than a gain in free-living flatworms or vertebrates — in all four variants (BUSCO-adjusted and raw rates,
free-living = *S. mediterranea* + *M. lignano* clusters or *S. mediterranea* alone). Stable within one definition
only is reported as descriptive when the definitions count different biological objects; everything else is dropped.
Pfam-only counts (genes with ≥ 1 GA domain; Taeniidae / hmic / mcor / sman / fhep / gsal | smed / mlig clusters |
mgig / lgig / ctel | hsap / sscr), BUSCO-adjusted means per 10k in brackets:

* **C-type lectins — retained as a call.** 2–4 / 3 / 4 / 6 / 9 / 24 | 34 / 61 | 417 / 114 / 188 | 83 / 90
  [outgroups 88, free-living 25, Neodermata 7, vertebrates 40]. Stable 224/224 (pipeline; also 112/112 in the
  Pfam-only layer, which does not depend on the InterProScan prefilter); polarity = loss in all four variants. But
  the monogenean *G. salaris* is **not** depleted (24 genes; 32 per 10k adjusted, above the free-living mean): 11/12
  neodermatan sets are low, so the loss is not Neodermata-wide. Parsimony (chosen Wagner reconstruction, 19-tip
  tree) puts −22 on the flatworm stem, −27 on the branch to the *S. mediterranea* + Neodermata ancestor, −10 on
  the Neodermata stem and −15 on the trematode +
  cestode stem; under the alternative topology (monogeneans sister to cestodes) the last step becomes two parallel
  losses (trematodes −15, cestodes −20). Wording: depleted in trematodes and cestodes relative to free-living
  flatworms, lophotrochozoans and vertebrates; a loss in the parasitic lineage, not a gain elsewhere; not shared by
  the monogenean.
* **Adhesion GPCRs — descriptive only.** Strict (complete GAIN/GPS + 7TM receptor) 112/112, permissive (any
  GAIN/GPS protein) 2/112 — different objects. Pfam-only architecture (7tm_2 AND GAIN/GPS): 0–1 in every neodermatan
  set | 3 / 9 | 34 / 11 / 6 | 32 / 35; polarity = loss (11/12 neodermatan sets low). Rests on 0–1 genes per parasite
  set and on architecture-uncertain GPS genes not being receptors (with them added: 10/112).
* **VWA — descriptive only.** Any VWA-domain protein: 2 / 3 / 2 / 4 / 3 / 3 | 14 / 46 | 148 / 72 / 78 | 46 / 48;
  12/12 neodermatan sets low; polarity = loss; stable 112/112 in the permissive pipeline definition and in the
  Pfam-only layer; the strict object (adhesion-type VWA proteins) is essentially absent from all flatworms, so the
  strict contrast is empty. The pipeline permissive call would flip at the point estimate of InterProScan-prefilter
  misses (one VWA miss among 500 *T. saginata* non-candidates); the Pfam-only layer is unaffected.
* **TSP1 — descriptive only, fragile.** TSR proteins of adhesion-type architecture (strict) 112/112; all TSR
  proteins (permissive) 58/112 and 98/112 in the Pfam-only layer; polarity ambiguous (only 1 of 4 variants = loss;
  5/12 neodermatan sets low); strict counts are 1–3 per taeniid set (about 1.6 missed genes per set would remove it).
* **Claudin — dropped.** 222/224 (fails only with BUSCO adjustment when *S. mediterranea* is left out) and
  111/112 in the Pfam-only layer; polarity ambiguous (3 of 4 variants = loss); only 6/12 neodermatan sets are low.
  All flatworms have few claudins (1–7 parasites, 14 *S. mediterranea*, 11 *M. lignano* clusters) against 28–56 in
  lophotrochozoans and 45 in vertebrates; flatworms have septate junctions (see the host-interface junction context).
* **CUB — dropped** (113/224; *F. hepatica* 38 genes; polarity ambiguous). **LDLa — dropped** (109/224; strict call
  disappears on the strict upper bound; polarity ambiguous).
* Descriptive candidates supported by the data: **galectins** 1–2 per flatworm gene set (*M. lignano* 4 clusters),
  2–10 in lophotrochozoans, 15–16 in vertebrates — a vertebrate expansion, not a parasite depletion; **all
  lectin-type domains** 10–23 in parasites (*G. salaris* 35) vs 67 / 106 free-living, 142–527 lophotrochozoans,
  155–162 vertebrates (polarity = loss; driven by C-type lectins).
* Never stable, candidate in some conditions only (pipeline): laminin (54/224), galectin (30/224), collagen
  (31/224), IgSF (83/224), EGF (84/224), integrin "expansion" (2/232), FnIII "expansion" (8/232; round 0 4/232).
* Pfam-only counts are 0.35–1.0 × the pipeline permissive counts per family (median; VWA 0.35, LDLa 0.52, TSP1
  0.57, C-type lectin 0.75, claudin / CUB / adhesion GPCR ≈ 1): the outgroup layer is a narrower, InterProScan-free
  definition, used for polarity only.
**Genome-wide context for these family counts (module 09, `results/orthology/SUMMARY.md` §6b).** (i) In Taeniidae-level orthogroups with ≥ 56 copies *T. solium* holds 7.6 % of copies, *T. saginata* / *T. asiatica* / *T. multiceps* 25–32 % each, *Hydatigera* and *Echinococcus* 2–3 % each (assembled gene models). The lower OAF count of *T. solium* follows this genome-wide deficit in large families (1.6 times its expected share against size-matched Taeniidae-level orthogroups); in *Echinococcus* and *Hydatigera* the OAF is larger than size-matched Taeniidae-level orthogroups predict (1.9–6.1 times), but not against root-level orthogroups (*E. multilocularis* 0.71 times) (round 2, S1-15; `results/orthology/r2_large_family_share_oaf_table.tsv`). No statement of relative family size between species is made from assembled gene models. (ii) A family-agnostic screen of all orthogroups finds 331 Taeniidae-restricted multi-copy orthogroups (20 with mostly predicted-secreted members); the OAF superfamily is the largest, and three non-OAF groups are supported by complete, transcribed *T. solium* models. "Only" therefore holds only within the 22 adhesion-domain families of `config/adhesion_families.tsv`. (iii) The host-interface comparator panel (GP50, 8-kDa antigen, tetraspanins, Kunitz, peptidases, ...) is in `results/host_interface/SUMMARY.md`; it is context and is not part of any adhesome count.

**T. solium vs the other Taeniidae.** Reported as rank and range (no z-scores): `comparative_effects.tsv`
columns `tsol_rank_among_taeniidae__*`, `tsol_rank_among_taenia__*`, `others_range_*`. *T. solium* is never
the most extreme taeniid for the OAF; for the whole strict adhesome and for FnIII outside the OAF it is the
lowest *Taenia* (strict FnIII outside the OAF: lowest of all 7 Taeniidae; strict ranks are supplementary only,
hydrophobicity-fallback topology; permissive whole adhesome: rank 5/7), consistent with its fragmented 2013
annotation (flatworm core: 190 of 2,302 core HOGs scored "duplicated" in *T. solium* vs 30–67 in the other
*Taenia*; we have not checked how many of these are split models).

**What was withdrawn and why.** The exploratory Mann–Whitney tests, BH-adjusted values, z-scores and Cliff's
δ are gone from all tables and from this text. With 7 vs 5 gene sets the smallest exact two-sided p is 2/792
and, among 20 families, the smallest adjusted value a single separated family can reach is 20 × 2/792 — the
previously quoted value was this design floor, not evidence; scipy also mixed tie-corrected asymptotic and
exact p-values in one adjustment family; and the earlier T. solium "outlier" statistic used the 11 other
flatworm sets (five of them zero) as reference, not the Taeniidae. A pattern present in all Taeniidae is one
gain on one branch; ranks, ranges and the tree replace these statistics. The arithmetic is recorded in
`withdrawn_statistics.tsv` (documentation only, not results).

**Strict counts as a range (R1-37).** `family_counts_by_species_v2.tsv` gives `n_genes_strict_lower` /
`_upper` (upper = + genes of architecture class `uncertain` that carry the family as high-confidence). Among
the calls, only already-dropped ones depend on it (adhesion GPCR, LDLa); the C-type-lectin and OAF calls do not.

## 4. The three claims of the 2024 abstract

1. **"Secreted FN-III paralogues"** — *supported only in a narrower, specific form.* T. solium has 111
   FnIII-carrying genes (high-confidence FnIII family or OAF unit-bearing; canonical round-1 recount); 39 are
   predicted secreted or GPI-anchored on the WBPS19 models, and 26 of those 39 are OAF unit-bearing genes
   (`results/integrated/tsol_adhesome_master.tsv`). Among the 22 adhesion-domain families of `config/adhesion_families.tsv` the OAF is
   the only one with a stable "expanded in Taeniidae" call (one gain on the Taeniidae stem; tandem arrays in other
   *Taenia*; not detected outside Taeniidae, with the detection limit of §3); the oncA-like FnIII group is
   taeniid-enriched but also present in *M. corti*. Generic FnIII proteins are not expanded. Defensible wording:
   "a family of small FnIII-like oncosphere-antigen paralogues (TSOL18/TSO45/EG95 type), not detected outside
   Taeniidae, most of them predicted secreted or GPI-anchored". Adhesive function is not
   demonstrated by these data.
2. **"Abundant lectins"** — *not supported.* 6 high-confidence lectin genes (2 galectins, 4 C-type-lectin
   proteins; 4 with the lectin domain predicted extracellular). All lectin-type Pfam domains together (C-type, galectin, R-, L-, H-type,
   SUEL, jacalin, discoidin) occur in 13 genes (10.5 per 10k), like other cestodes (8.6–14.8) and 3–7 ×
   fewer than free-living flatworms (33–39) and hosts (71–75). C-type lectins are depleted, not abundant (the
   one depletion that survives the round-1 stability analysis and the outgroup polarity test; shared by
   trematodes and cestodes, not by the monogenean *G. salaris*).
3. **"Adhesion GPCRs as priority targets"** — *not supported.* T. solium has one complete adhesion GPCR
   (TsM_000358200, 2,319 aa, GAIN + GPS + 7TM) plus two GPS-containing fragments without a 7TM module; none
   has spliced egg RNA evidence or is activation-responsive under the round-1 definition (max 4 TPM). The 10–20 GPS genes of other *Taenia* are mostly
   GPS-single-TM proteins, not 7TM receptors (0–1 with 7tm_2 per taeniid vs 32–35 in hosts). One low-expressed
   gene of a family conserved in the hosts is not a priority target on these data.

## 5. Limitations

* **InterProScan coverage.** Run on a candidate set (SMART / PANTHER / Pfam prefilters, antigen homology,
  plus the T. solium secretome; 9,377 proteins) instead of whole proteomes (≈ 75 h on this shared machine).
  Same procedure for all 15 sets incl. human and pig. InterProScan 5.78-109.0 (InterPro 109.0) is the latest
  IPS5 release; InterPro is at 111.0. SUPERFAMILY never assigns a family; Gene3D does for one entry (GAIN domain
  superfamily IPR046338, adhesion GPCR). Six T. solium genes found only via the T. solium-only secretome route
  are excluded from cross-species counts. Prefilter ascertainment (R3-23; `ips_ascertainment.tsv`):
  (a) *UniProt truth* (proteins whose UniProt entry carries a config InterPro accession): proteins with a
  Pfam-GA domain of the family are always candidates (hosts 1,392/1,392 and 1,243/1,243; *T. solium* GenBank
  239/243). For the stratum the prefilter exists for — truth proteins **without** a Pfam-GA domain of the family —
  recall is only **63 % in human (209/330; 95 % CI 58–69 %), 62 % in pig (207/336; 56–67 %) and 74 % in
  *T. solium* GenBank (92/124; 66–82 %)**; restricted to truth proteins whose UniProt cross-references include a
  signature of a member database we run, 64 %, 62 % and 78 %. The misses concentrate in the promiscuous
  families (non-Pfam stratum, all or attainable): IgSF 40–66 %, FnIII 56–95 %, EGF 61–83 %, VWA 50–96 %; the families with calls are small and
  mostly complete (C-type lectin 4/6 in hosts, 1/1 in *T. solium*; claudin 9/9; adhesion GPCR 5/5; TSP1 13/14
  human, 16/16 pig, 7/10 *T. solium*). Caveat: InterPro 111 (UniProt) vs 109 (InterProScan), so these recalls
  are lower bounds. (b) *Full InterProScan on 500 random non-candidates each*: *S. mediterranea* 1/500 missed
  (0.2 %; 0.005–1.1 %; a cadherin found only by the PROSITE profile PS50268) → ≈ 34 genes over its 16,757
  non-candidates (upper bound 186) against 502 permissive adhesome genes; *T. saginata* 2/500 (0.4 %;
  0.05–1.4 %; one VWA — PROSITE PS50234 + SMART SM00327 — and one EGF — SMART SM00181) → ≈ 51 genes (upper
  183) against 389. Two of the three misses carry SMART signatures that the pyhmmer/HMMER3 SMART prefilter did not
  catch, although InterProScan's HMMER2 SMART run did. Per family the sample is too small to give a useful
  upper bound (with zero misses still ≈ 0.7 % of all non-candidates), so `ips_ascertainment_call_check.tsv`
  also gives the break-even miss rate: the **C-type-lectin depletion would need ≈ 0.1 % of all non-candidates to
  be missed C-type lectins (≈ 11–12 extra genes per taeniid gene set, against 2–6 counted)**; none was seen
  among 1,000 random non-candidates. The OAF is not affected (no InterPro accession; homology-defined). The
  already-dropped calls are fragile to this (claudin flips at ≈ 1.4 missed genes per taeniid set; VWA and EGF
  already at the point estimate). Point estimates for EGF and VWA in *T. saginata* (≈ 26 genes each from ONE
  observed miss) would be large relative to the counts (45 and 8): cross-species counts of the promiscuous
  families IgSF, FnIII, EGF and VWA should be read as lower bounds.
* **Topology.** SignalP 6, Phobius, TMHMM, DeepTMHMM and NetGPI need licences and were not used. SP = DeepSig
  + TMbed (TMbed adds 56 SP calls that DeepSig lacks; UniProt SignalP confirms 103 of 164 local SP calls and
  finds 1 the local tools miss). TMbed TM calls agree with UniProt Phobius for 352/356 genes. Cross-species
  counts use a uniform DeepSig + Kyte–Doolittle topology calibrated on T. solium (strict membership agrees
  with the TMbed-based call for 345/356 genes; it misses ~6 % of UniProt TM proteins in hosts, mostly
  N-terminal signal anchors). TMbed (GPU, used only when < 70 % busy) covers T. solium (both annotations)
  and 9 comparator sets, not *S. mediterranea*, *M. lignano* or hosts (hosts: UniProt TM). GPI anchors
  (PredGPI, called only with a predicted SP) are predictions.
* **Gene models.** 2013 CDS-only models, often fragmentary; "no SP" in an N-terminally incomplete model is
  unknown, not intracellular; 87 permissive genes remain `uncertain`.
* **Expression.** Eggs = 2 libraries of 2 stool-derived eggs whose parasite signal is mostly unevenly amplified
  genomic DNA (< 1 % of exon fragments spliced; poor replicate agreement; `results/expression/SUMMARY.md` §1):
  only spliced reads on annotated introns count as egg RNA evidence, the former "genes detected" (TPM ≥ 1) count is
  withdrawn, and the evidence is descriptive only; no oncosphere-only or adult sample exists; at TSOL16 the spliced
  egg reads lie on a 3'-UTR junction outside the CDS model, and Tso31 has no egg read of any kind; cross-study maxima/tau are confounded. Each row carries
  these caveats in `expression_note`.
* **Definitions.** Domain presence ≠ adhesive function (Ig, FnIII, EGF, CUB, LDLa, VWA are promiscuous);
  classes are rule-based, not curated per gene. The config lacked the integrin-α Ig-like 2/3 Pfams that
  flatworm α chains carry; they were added as a documented supplement
  (`workflow/08_adhesome/family_definition_supplement.tsv`) and should be merged into the config.
* **Comparators.** *M. lignano* (79 % duplicated BUSCOs, partly a whole-genome duplication) enters as 95 %
  clusters and every free-living contrast is repeated without it; hosts are reference proteomes, flatworms
  draft annotations of very different completeness (complete BUSCOs 56–86 %); differences < 2-fold should not
  be interpreted, and calls are kept only if they survive all denominators, both *M. lignano* policies, every
  leave-one-out variant and both definitions. With one origin of parasitism (Neodermata) and one origin of the
  OAF in the sample, no across-species test or phylogenetic regression has more than one independent contrast;
  none is reported. Polarity rests on three lophotrochozoan outgroups in a Pfam-only layer (agent A), which is
  narrower than the pipeline definitions (0.35–1.0 × the pipeline counts).

## 6. Files

`tsol_adhesome_genes.tsv` (master, 356 rows) · `all_species_adhesome_genes.tsv` · `family_counts_by_species.tsv`
· `comparative_stats.tsv` (legacy call; tests removed) · `family_counts_by_species_v2.tsv` · `family_counts_v2_regression.tsv`
· `comparative_effects.tsv` (+ `.run.json`) · `call_stability.tsv` · `call_stability_conditions.tsv` ·
`tree_count_reconstruction.tsv` · `flatworm_core_completeness.tsv` · `withdrawn_statistics.tsv` (documentation
only) · `ips_ascertainment.tsv` (+ `_call_check.tsv`, `.run.json`) · `artefact_checks.tsv` · `proteome_completeness.tsv` · `claims_check.tsv` ·
`lectin_domains_by_species.tsv` · `onco_antigen_homology.tsv` · `positive_controls.tsv` · `tsol_class_counts.tsv`
· `topology_method_concordance.tsv` · `summary_numbers.json` · `data_dictionary.tsv` · `r2_cross_species_layers.tsv` and
`r2_cross_species_layers_summary.tsv` (round 2, S3-11: cross-species values by layer with a `use` column) ·
`superseded/r2_SUMMARY.md` (this file before the round-2 edits) · `figures/` (Fig. 1
family × species heatmaps with completeness strip, strict and permissive — the strict heatmap is supplementary only,
topology by a hydrophobicity fallback calibrated on T. solium; Fig. 2 T. solium composition; Fig. 3
architecture schematics; Fig. 4 expression heatmap of the strict adhesome; `fig_counts_on_tree` counts and
Dollo gains/losses on the species tree — PNG, PDF and `.data.tsv` each).
