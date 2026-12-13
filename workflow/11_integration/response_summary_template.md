# Response to the referees, revision round 1: summary for the authors (draft)

Rendered from `workflow/11_integration/response_summary_template.md` by `workflow/11_integration/12_render_response.py`.
Every number below is a key of `results/integrated/key_numbers.tsv` (round-0 values: the `old_value` of
`key_numbers_changes_round0.tsv` / `key_numbers_removed_round0.tsv`) or a count of the point-by-point table
`reviews/round1/response_to_reviewers.tsv`. This is the authors' working summary, not the response letter.
Decisions only the owner can take are in `reviews/round1/owner_decisions.md`.

## 1. What changed in the study

* **Re-framing.** The paper is centred on the FnIII-like oncosphere-antigen family (OAF) of the Taeniidae. The
  adhesion-domain census becomes a compact first section; "adhesome" in the host-attachment sense, "surface
  candidate", "target" and "the only lineage-specific innovation" leave the claims (R2-01, R2-02, R2-27, R1-06, R2-03).
* **Family rule on units.** Membership is decided per FnIII unit with fixed bit floors and a single margin, without
  E-values, in every gene set and genome (R1-01, R1-04, R3-40). Seed-free clustering separates the OAF units from
  other FnIII units, but the rule's floor is set at the level where non-cestode units join, so the absence of false
  positives holds by construction; discreteness is moderate (R1-02). The oncA-like group is a separate, cestode-restricted sequence group that is
  expanded in *Taenia*; it is reported in its own rows and never added to the OAF (R1-05, R2-20). Outside the
  Taeniidae the family is "not detected", with a calibrated detection limit and a search of
  {{oaf_nontaeniid_cyclophyllideans_searched}} other cyclophyllideans (R1-03, R2-22).
* **Calibrated expression evidence.** The parasite signal of the egg libraries is dominated by genomic DNA.
  "Egg-detected" is withdrawn and replaced by spliced-read evidence against an empirical null; activation is defined
  once, with a thresholded test and a single BH correction; stage evidence for members other than TSOL18 comes from
  oncosphere libraries of {{xspecies_species_n}} other cestodes, transferred to single *T. solium* genes only where the
  *T. solium* side of the orthology relation is a single gene (R2-07, R2-08, R3-17, R3-18, R3-19, R2-50).
* **Read-based copy number and variation.** Public genomic reads show TSOL18 and TSOL16 as collapsed multi-copy
  loci and Tso31 as single copy; variation at the family loci is paralogous-copy variation shared by Mexican and
  Peruvian material (R1-08, R2-24). The Peruvian assemblies and Illumina runs share a genotype (R2-29, owner).
* **Evidence-graded gene models.** Every model is graded by RNA-seq, ESTs and published cDNAs; an annotation is
  replaced only when RNA contradicts it. The curated TSOL18 model is RNA-supported; the curated models at L084 and
  L060 are contradicted and replaced by hybrids that are predicted GPI-anchored; an integrity criterion is applied;
  the candidate tiers are replaced by a descriptive member table (R2-11, R2-12, R1-33, R1-34).
* **Statistics policy.** No significance test across species: counts, ranges, rank among Taeniidae and gains and
  losses on the species tree. A depletion or expansion call must hold under every denominator, comparator set and
  definition, and be polarised by outgroups. A single like-for-like comparison, defined in response to review, replaces the
  enrichment tests (R1-26, R3-12, R3-13, R3-14, R3-15, R1-22, R1-25, R1-27).
* **Repository and reproducibility.** Numbers lint and key-based rendering, render-then-manifest order, distinct
  issue counts, named definitions (R3-27, R3-28, R3-30, R3-31); entry point and stage table, environment locks,
  path configuration, safe test defaults, `.gitignore`, deposit and commit plans (R3-02, R3-03, R3-37, R3-35,
  R3-32, R3-01). The locus caller was benchmarked on real genes, with a saturation check and a negative control
  (R1-31, R3-07, R3-09). Nothing has been committed, tagged or uploaded.

## 2. Key numbers, round 0 and round 1

| quantity | round 0 | round 1 | points |
|---|---|---|---|
| OAF genes, *T. solium* WBPS19 | {{old:oaf_members__tsol_wbps}} | {{oaf_members__tsol_wbps}} (OAF-only {{oaf_only__tsol_wbps}}, mixed {{oaf_oncA_mixed__tsol_wbps}}); oncA-like unit-bearing {{oncA_like_unit_bearing__tsol_wbps}}; union {{family_union__tsol_wbps}} | R1-04, R1-05 |
| OAF genes, *T. multiceps* | {{old:oaf_members__tmul}} | {{oaf_members__tmul}}; Taeniidae range {{oaf_members_range__Taeniidae}}; non-taeniid gene sets with a member {{oaf_members_nontaeniid_gene_sets_detected}} | R1-04, R2-22 |
| OAF genome loci, WBPS assembly (complete) | {{old:oaf_genome_loci__tsol_wbps}} ({{old:oaf_genome_loci_complete__tsol_wbps}}) | {{oaf_genome_loci__tsol_wbps}} ({{oaf_genome_loci_complete__tsol_wbps}}) | R1-04 |
| TSOL18 / TSOL16 copies per haploid genome | "single loci" (assembled loci per assembly {{tsol_18K_loci_per_assembly}}) | reads (round 2, joint estimates): TSOL18 {{r2read_headline_tsol18_copy_number}}; TSOL16 {{r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N}} | R1-08, R2-17 |
| Strict adhesome, *T. solium*, gene-level topology | {{old:adhesome_strict}} | {{adhesome_strict}} (permissive {{adhesome_permissive}}, unchanged) | R3-31 |
| Strict adhesome, uniform cross-species topology | {{old:adhesome_strict_uniform}} | {{adhesome_strict_uniform}} (supplement only in round 2) | R3-31 |
| OAF genes with egg evidence | {{removed:oaf_egg_evidence}} (TPM / exon-RPM) | spliced, strong {{oaf_egg_rna_evidence__spliced_replicated_strong}}; replicated {{oaf_egg_rna_evidence__spliced_replicated}}; single library {{oaf_egg_rna_evidence__spliced_one_library}} | R2-08 |
| Extracellular adhesome genes with egg evidence | {{removed:surface_egg_detected}} "detected" | {{surface_egg_rna_evidence}} with spliced reads | R2-07 |
| Egg-specific genes, calibrated (secreted or GPI; OAF among them) | unspliced classes counted (withdrawn) | {{egg_specific_calibrated_genes}} ({{egg_specific_calibrated_secreted_gpi}}; {{egg_specific_calibrated_secreted_gpi_oaf}}) | R2-05 |
| Activation-responsive: genome / adhesome / extracellular adhesome | hard-coded contrasts (withdrawn) | {{activation_responsive_triple}} | R3-18 |
| Lineage-specificity enrichment | circular test (withdrawn) | the comparison defined in response to review, OR {{lineage_comparison_review_or}} | R3-15 |
| *T. solium* among Taeniidae | "not an outlier" (standardised score, withdrawn) | OAF rank {{oaf_tsol_rank_taeniidae}} | R1-15, R3-13 |
| Candidate Tier 1 | {{removed:candidates_Tier1}} genes | withdrawn; member table of {{wpe_member_rows}} units | R1-33 |
| WBPS19 models "with wrong exon boundaries" | {{wpe_15loci__round0_label_wrong_exon_boundaries}} of {{wpe_15loci__loci_compared}} | correction supported by RNA at {{wpe_15loci__correction_of_WBPS_supported_by_RNA}}; WBPS19 supported against the curated model at {{wpe_15loci__RNA_supports_WBPS_against_curated}} | R2-12 |
| Depleted families (strict) | {{removed:depleted_families_strict}} | call: {{depletion_families__retained_as_call}}; descriptive: {{depletion_families__retained_as_descriptive_only}} | R1-22, R3-14 |
| Genome-wide loci, WBPS assembly | not available | {{loci__n_loci__tsol_wbps}} loci, {{loci__n_loci_high_confidence__tsol_wbps}} high-confidence, domain-confirmed set {{loci__n_loci_domain_confirmed_set__tsol_wbps}} (fixed round-2 rule) | R1-31 |
| Locus caller on real genes | synthetic set only | recall {{locval_recall_pfam_genes__clean}}; family-label precision {{locval_family_locus_precision}} (domain on the locus; inherited vote label {{locval_library_vote_label_precision}}) | R1-31, R1-32 |

## 3. What was withdrawn

The same items, in the same order, as section 5 of `results/integrated/SYNTHESIS.md`:

* "The OAF is the only Taeniidae-specific expansion" and "the sole lineage-specific innovation" (R1-05, R1-06, R2-03).
* "Taeniidae-restricted", "absent outside Taeniidae"; it becomes "not detected", with its detection limit (R1-03, R2-22).
* The candidate tiers (first tier {{removed:candidates_Tier1}} genes), the
  prioritisation headline claim and "priority vaccine or drug targets" (R1-33, R2-25, R3-16, R2-27).
* Cross-species rank tests, BH-adjusted values, standardised scores, Cliff's delta and the outlier flag (R1-15, R1-26,
  R3-12, R3-13).
* The lineage-enrichment test battery, including the circular test
  and the wrong-background tests (R3-15).
* "A single TSOL18-type gene per *Taenia* genome"; "TSOL18 and TSOL16 are single-copy / single loci" (R1-13, R1-14, R2-17).
* Assembly-based isolate variation; read-backed differences replace it (R2-18, R2-24).
* "Egg-detected", criterion C5 and every count built on them, including the "no enrichment" statement (R2-07,
  R2-08, R3-17, R2-42).
* "{{wpe_15loci__round0_label_wrong_exon_boundaries}} of {{wpe_15loci__loci_compared}} WBPS19 models have wrong exon
  boundaries" and "curated models replace WBPS19 models", with the curated models at L084 and L060 (R2-11, R2-12).
* Depletion "parasitic-flatworm-wide"; claudin, CUB and LDLa are dropped (R1-22, R3-14).
* The round-0 tree interpretations (ancient d1/d2 duplication, an EG95 type in the common ancestor, independent
  expansions) and "*T. solium* has EG95-type genes" in that form (R1-16, R2-23).
* The earlier activation-responsive counts on hard-coded contrasts (R3-18).
* The wording "surface candidates" and "no host homologue" (R2-02, R2-15, R3-25, R2-28, R1-20).
* The label "4B" for TsM_001089500 (R2-19).
* Egg-specific gene counts under the interim TPM rule and while unspliced coverage counted (R2-05).
* The "top egg-specific transcript" of the interim rule (R2-05).

Also withdrawn at point level: TsM_000308000 as a member (R1-34, R2-06); CAFE expansion calls (R1-07, R3-38); a
host-independent reading of racemose versus vesicular differences (R3-21); writing-stage statements (R2-14, R2-15,
R2-28, R2-41).

Conclusions changed (table column `changed_conclusion` = yes): {{response_conclusion_changed}} points.

## 4. Status over the {{response_status__total}} referee points

Done {{response_status__done}}, partly {{response_status__partly}}, deferred to round 2
{{response_status__deferred_round2}}, writing stage {{response_status__writing_stage}}, owner decision
{{response_status__owner_decision}}, rejected {{response_status__rejected}}. Of the {{response_round1_points}}
points triaged for round 1, {{response_round1_done}} are done and {{response_round1_not_done}} are only partly done
({{response_round1_not_done_ids}}); of the {{response_round2_points}} round-2 points, {{response_round2_partly}}
were already started. A point is "done" only where its evidence file shows it; merged points never claim more than
their canonical point.

{{TABLE:status_by_reviewer}}

{{TABLE:status_by_decision}}

## 5. What remains

**Round 2, by work package.**

* WP-A / WP-C (family, phylogeny): predicted structures and the structure-guided alignment (R2-51, R1-20); final tree
  with transfer bootstrap, clade-based subfamilies, names and tree figure (R1-16, R1-21, R2-34, R2-23); selection
  tests (R2-45, R1-19); haplotig checks (R1-11); *T. crassiceps* in the orthology set and new genomes in the synteny
  analysis (R1-12); the bit-score presence class of the orthology module (R3-06).
* WP-B (reads): assembly-free family dosage across species (R1-09); published isolate sequences and the TSA-18 and
  EG95 contrasts (R2-18); re-join of the read-depth tables to the round-1 locus list (consistency C36).
* WP-D (expression): figures (R2-33, R2-37); transfer of stage calls through supported clades; full depth for
  marginal introns.
* WP-E (gene models): descriptor columns for the member table (R2-26, R2-44); manual review of
  {{wpe_needs_manual_review}} automatic, marginal or unresolved models; curated incumbents without RNA support
  (consistency C42).
* WP-F / WP-H (scope, statistics): heat map with the comparator rows (R2-36); targeted search of the host-interface
  families (R2-49); TMbed on the remaining species (R3-24); host-similarity sensitivity (R3-39).
* WP-G (search, loci): choice and migration of the anchor rule, loci of every assembly, reciprocal presence calls,
  primary family from domains, the GPU negative control and RepeatModeler (R3-04, R1-29, R1-32, R3-09, R1-30, R3-08).
* WP-I (repository): path rewrite of the driver directories, environment diffs, the legacy move, rule tests and
  recorded commands (R3-02, R3-03, R3-34, R3-36, R3-41). Done in this round: the synthesis template under the numbers
  lint (R3-27) and the module summaries corrected at source (R3-29; `manifests/integration_summary_fixes.tsv`:
  {{summary_fixes__fixed}} fixed, {{summary_fixes__not_fixed}} not editable, {{summary_fixes__verified_no_change}}
  unchanged). Summary lint of this run: {{summary_lint__linked_ok}} of {{summary_lint__claims_checked}} registered
  claims agree with the key table, {{summary_lint__linked_mismatch}} disagree, {{summary_lint__linked_mismatch_known}}
  known mismatches sit in read-module notes the integration may not edit.

**Inconsistencies the integration could not remove** (`manifests/integration_round2_observations.tsv`): module 08's
per-gene outputs and figure data keep the round-0 family call and module 09's adhesion tables the interim gene set
(canonical recounts in `results/integrated/`); the read module's dosage tiers use the round-0 locus list (C36) and it
has no summary document; module 13's family gene sets omit the mixed genes (C32); module 14's calibrated egg table is
not its script default, and on the selected gene models its secreted-or-GPI count is
{{egg_specific_calibrated_secreted_gpi__selected_models}}, not {{egg_specific_calibrated_secreted_gpi}}; the Pfam
tables predate the nested-family fix (no adhesion or panel family affected); the withdrawn label of TsM_001089500
remains in notes, code, tables and figure data outside module 11 ({{label_TSO45_4B_wrong_lines__document}} /
{{label_TSO45_4B_wrong_lines__code}} / {{label_TSO45_4B_wrong_lines__table_or_figure_data}} lines; C38).

**Writing stage** ({{response_status__writing_stage}} points, WP-J): vocabulary and framing (R2-01, R2-02,
R3-25), prior work and novelty (R2-21, R2-14, R2-16, R2-46), localisation (R2-15), sample and stage descriptions
(R2-30, R2-31, R2-32), thresholds as bit scores (R3-05), and the statements withdrawn above.

**Owner decisions** (`reviews/round1/owner_decisions.md`): commit and tag; provenance wording for the Peruvian
assemblies; SignalP 6 and NetGPI by hand; letters to the depositors of the cyst RNA-seq and of the EST library;
whether the 2024 draft was ever public; anchor rule and locus-code migration; deposit and licence; family naming;
deletion of regenerable data.

**Pending genomes.** Fixed-rule loci exist for WBPS and GCA_001870725.1 ({{loci__n_loci__tsol_mex}} loci); the Peruvian
assemblies GCA_002082475.1 and GCA_002221735.1, the cross-assembly comparison of all
assemblies and the GPU negative control are phase B ({{loci__n_loci__tsol_hua}} / {{loci__n_loci__tsol_pun}}).
