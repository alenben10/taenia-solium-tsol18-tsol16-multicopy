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
  6 other cyclophyllideans (R1-03, R2-22).
* **Calibrated expression evidence.** The parasite signal of the egg libraries is dominated by genomic DNA.
  "Egg-detected" is withdrawn and replaced by spliced-read evidence against an empirical null; activation is defined
  once, with a thresholded test and a single BH correction; stage evidence for members other than TSOL18 comes from
  oncosphere libraries of 4 other cestodes, transferred to single *T. solium* genes only where the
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
| OAF genes, *T. solium* WBPS19 | 34 | 42 (OAF-only 39, mixed 3); oncA-like unit-bearing 18; union 57 | R1-04, R1-05 |
| OAF genes, *T. multiceps* | 67 | 86; Taeniidae range 16-86; non-taeniid gene sets with a member 0 | R1-04, R2-22 |
| OAF genome loci, WBPS assembly (complete) | 52 (15) | 71 (19) | R1-04 |
| TSOL18 / TSOL16 copies per haploid genome | "single loci" (assembled loci per assembly 1,1,1,1) | reads (round 2, joint estimates): TSOL18 4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5-7 (4-7 without the GC-biased GA IIx library); TSOL16 3.9 [3.3-4.9] | R1-08, R2-17 |
| Strict adhesome, *T. solium*, gene-level topology | 163 | 168 (permissive 356, unchanged) | R3-31 |
| Strict adhesome, uniform cross-species topology | 155 | 161 (supplement only in round 2) | R3-31 |
| OAF genes with egg evidence | 16 / 34 (TPM / exon-RPM) | spliced, strong 5 / 41; replicated 2 / 41; single library 1 / 41 | R2-08 |
| Extracellular adhesome genes with egg evidence | 96 / 217 "detected" | 13 / 217 with spliced reads | R2-07 |
| Egg-specific genes, calibrated (secreted or GPI; OAF among them) | unspliced classes counted (withdrawn) | 18 (8; 5) | R2-05 |
| Activation-responsive: genome / adhesome / extracellular adhesome | hard-coded contrasts (withdrawn) | 276 / 11 / 8 | R3-18 |
| Lineage-specificity enrichment | circular test (withdrawn) | the comparison defined in response to review, OR 0.552 (95 % CI 0.066-2.062) | R3-15 |
| *T. solium* among Taeniidae | "not an outlier" (standardised score, withdrawn) | OAF rank 4/7 | R1-15, R3-13 |
| Candidate Tier 1 | 14 genes | withdrawn; member table of 95 units | R1-33 |
| WBPS19 models "with wrong exon boundaries" | 9 of 15 | correction supported by RNA at 2; WBPS19 supported against the curated model at 3 | R2-12 |
| Depleted families (strict) | adhesion_gpcr, claudin, lectin_ctype, tsp1, cub, ldla | call: lectin_ctype; descriptive: adhesion_gpcr, galectin, lectin_any, tsp1, vwa | R1-22, R3-14 |
| Genome-wide loci, WBPS assembly | not available | 5715 loci, 1450 high-confidence, domain-confirmed set 244 (fixed round-2 rule) | R1-31 |
| Locus caller on real genes | synthetic set only | recall 240/249; family-label precision 96.3 % (155/161) (domain on the locus; inherited vote label 6.3 % (196/3108)) | R1-31, R1-32 |

## 3. What was withdrawn

The same items, in the same order, as section 5 of `results/integrated/SYNTHESIS.md`:

* "The OAF is the only Taeniidae-specific expansion" and "the sole lineage-specific innovation" (R1-05, R1-06, R2-03).
* "Taeniidae-restricted", "absent outside Taeniidae"; it becomes "not detected", with its detection limit (R1-03, R2-22).
* The candidate tiers (first tier 14 genes), the
  prioritisation headline claim and "priority vaccine or drug targets" (R1-33, R2-25, R3-16, R2-27).
* Cross-species rank tests, BH-adjusted values, standardised scores, Cliff's delta and the outlier flag (R1-15, R1-26,
  R3-12, R3-13).
* The lineage-enrichment test battery, including the circular test
  and the wrong-background tests (R3-15).
* "A single TSOL18-type gene per *Taenia* genome"; "TSOL18 and TSOL16 are single-copy / single loci" (R1-13, R1-14, R2-17).
* Assembly-based isolate variation; read-backed differences replace it (R2-18, R2-24).
* "Egg-detected", criterion C5 and every count built on them, including the "no enrichment" statement (R2-07,
  R2-08, R3-17, R2-42).
* "9 of 15 WBPS19 models have wrong exon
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

Conclusions changed (table column `changed_conclusion` = yes): 63 points.

## 4. Status over the 132 referee points

Done 60, partly 25, deferred to round 2
12, writing stage 27, owner decision
4, rejected 4. Of the 68
points triaged for round 1, 60 are done and 8 are only partly done
(R1-12, R1-37, R2-06, R2-19, R2-20, R2-39, R3-06, R3-29); of the 29 round-2 points, 17
were already started. A point is "done" only where its evidence file shows it; merged points never claim more than
their canonical point.

| reviewer | done | partly | deferred_round2 | writing_stage | owner_decision | rejected | total |
|---|---:|---:|---:|---:|---:|---:|---:|
| R1 | 22 | 7 | 3 | 5 | 0 | 2 | 39 |
| R2 | 14 | 7 | 8 | 20 | 2 | 1 | 52 |
| R3 | 24 | 11 | 1 | 2 | 2 | 1 | 41 |
| all | 60 | 25 | 12 | 27 | 4 | 4 | 132 |

*(generated table; source: `reviews/round1/response_to_reviewers.tsv`)*

| final_decision | done | partly | deferred_round2 | writing_stage | owner_decision | rejected | total |
|---|---:|---:|---:|---:|---:|---:|---:|
| implement_round1 | 60 | 8 | 0 | 0 | 0 | 0 | 68 |
| implement_round2 | 0 | 17 | 12 | 0 | 0 | 0 | 29 |
| writing_stage | 0 | 0 | 0 | 27 | 0 | 0 | 27 |
| owner_decision | 0 | 0 | 0 | 0 | 4 | 0 | 4 |
| reject | 0 | 0 | 0 | 0 | 0 | 4 | 4 |
| all | 60 | 25 | 12 | 27 | 4 | 4 | 132 |

*(generated table; source: `reviews/round1/response_to_reviewers.tsv`)*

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
  30 automatic, marginal or unresolved models; curated incumbents without RNA support
  (consistency C42).
* WP-F / WP-H (scope, statistics): heat map with the comparator rows (R2-36); targeted search of the host-interface
  families (R2-49); TMbed on the remaining species (R3-24); host-similarity sensitivity (R3-39).
* WP-G (search, loci): choice and migration of the anchor rule, loci of every assembly, reciprocal presence calls,
  primary family from domains, the GPU negative control and RepeatModeler (R3-04, R1-29, R1-32, R3-09, R1-30, R3-08).
* WP-I (repository): path rewrite of the driver directories, environment diffs, the legacy move, rule tests and
  recorded commands (R3-02, R3-03, R3-34, R3-36, R3-41). Done in this round: the synthesis template under the numbers
  lint (R3-27) and the module summaries corrected at source (R3-29; `manifests/integration_summary_fixes.tsv`:
  152 fixed, 8 not editable, 6
  unchanged). Summary lint of this run: 229 of 229 registered
  claims agree with the key table, 0 disagree, 0
  known mismatches sit in read-module notes the integration may not edit.

**Inconsistencies the integration could not remove** (`manifests/integration_round2_observations.tsv`): module 08's
per-gene outputs and figure data keep the round-0 family call and module 09's adhesion tables the interim gene set
(canonical recounts in `results/integrated/`); the read module's dosage tiers use the round-0 locus list (C36) and it
has no summary document; module 13's family gene sets omit the mixed genes (C32); module 14's calibrated egg table is
not its script default, and on the selected gene models its secreted-or-GPI count is
9, not 8; the Pfam
tables predate the nested-family fix (no adhesion or panel family affected); the withdrawn label of TsM_001089500
remains in notes, code, tables and figure data outside module 11 (2 /
1 / 31 lines; C38).

**Writing stage** (27 points, WP-J): vocabulary and framing (R2-01, R2-02,
R3-25), prior work and novelty (R2-21, R2-14, R2-16, R2-46), localisation (R2-15), sample and stage descriptions
(R2-30, R2-31, R2-32), thresholds as bit scores (R3-05), and the statements withdrawn above.

**Owner decisions** (`reviews/round1/owner_decisions.md`): commit and tag; provenance wording for the Peruvian
assemblies; SignalP 6 and NetGPI by hand; letters to the depositors of the cyst RNA-seq and of the EST library;
whether the 2024 draft was ever public; anchor rule and locus-code migration; deposit and licence; family naming;
deletion of regenerable data.

**Pending genomes.** Fixed-rule loci exist for WBPS and GCA_001870725.1 (6253 loci); the Peruvian
assemblies GCA_002082475.1 and GCA_002221735.1, the cross-assembly comparison of all
assemblies and the GPU negative control are phase B (pending_phase_B / pending_phase_B).
