# Round 1 triage by scientific value

Scope: all 132 reviewer points (R1 39, R2 52, R3 41), judged on whether acting on them changes a conclusion,
removes a serious flaw, closes a hole a referee would attack, or raises the contribution. Feasibility and cost are
the second triager's job. The per-point table is `triage_value.tsv` (same directory).

## Outcome in numbers

| decision | points |
|---|---|
| implement_round1 | 47 (33 at priority 1, which merge into 23 distinct jobs) |
| implement_round2 | 49 |
| writing_stage | 28 |
| owner_decision | 3 |
| reject | 5 |

Points per work package (everything not rejected, owner decisions included): WP-A 15, WP-B 6, WP-C 9, WP-D 10, WP-E 13, WP-F 7, WP-G 11, WP-H 12, WP-I 15,
WP-J 29 (28 writing-stage items and the provenance question for the owner).

The reviewers are mostly right. I checked the claims my decisions hinge on against the files, and every one I
checked held (list at the end). Only five points are rejected outright; a further thirteen are accepted in a
reduced form that drops the expensive half.

## 1. The points that change the paper, ranked

1. **The family definition is inconsistent and whole-protein (R1-04, R1-01, R3-06, R3-40; round 1, WP-A).**
   A 58-aa protein with no FnIII domain (TsM_000308000) is a high-confidence member and sits in Tier 1; the code
   enforces a margin > 0 while the text says > 5 bits; hmmsearch runs without a fixed Z, which makes the rule
   stricter in large non-taeniid gene sets; the same locus is a member in one annotation and not in the other. A
   domain-level test with one criterion and fixed thresholds changes every family count in the paper.
2. **"The only Taeniidae-specific expansion" is contradicted by the study's own tables (R1-05, R2-03, R2-20;
   round 1, WP-A and WP-F).** The oncA-like group has 18/49/40/64/19 genes in *Taenia*/*Hydatigera* against 2 and 13
   in *Echinococcus*. My own count from `results/domains/*.pfam.tsv` adds a second case outside the family list:
   the 8-kDa "Taeniidae antigen" family (PF05596) has 4–37 genes in the Taeniidae (28 in *T. saginata*, 37 in
   *T. multiceps*), 7 in *H. microstoma*, 1 in *M. corti* and none elsewhere, while tetraspanins are not expanded
   (24–41 against 38–59 in the other flatworms, *M. lignano* aside). So the comparator panel will not merely
   decorate the heat map: it removes "only" and "the one innovation" from the headline.
3. **Two curated gene models contradict the RNA-seq, and "9/15 WBPS models wrong" is not shown (R2-11, R2-12;
   round 1, WP-E).** At TsM_000120000 and TsM_000334200 the egg spliced reads support the WBPS intron (436 and 336
   reads) and not the curated introns (1 and 0), yet the master table uses the curated proteins and both genes are
   in Tier 1. The annotation-quality claim shrinks to TSOL18, where it is solid.
4. **The egg libraries cannot carry a stage criterion (R2-07, R2-08, R3-17; round 1, WP-D).** 28 % of genes are
   "detected" per library and 13.9 % in both; spliced reads on curated introns number 5,217 at TSOL18 and at most
   5 at any other family locus. "16/34 members have egg evidence" and criterion C5 go.
5. **The candidate tiers are the family definition restated (R1-33, R2-25, R3-16, R1-34, R2-10; round 1 clean-up,
   round 2 replacement by R2-26; WP-E).** All three reviewers reach this independently. Claim 5 is withdrawn as a
   finding and replaced by a per-member descriptor table.
6. **Copy number and isolate variation from public reads (R2-24, R1-08; start in round 1, WP-B).** Two stated
   limitations become results: depth at *tsol16* (two published genes predict 2×), the TSO45 loci and every family
   locus, plus read-backed variants with isolate labels. This is one of the two additions that lift the paper to
   PLOS NTD / IJP level.
7. **Stage of expression from oncosphere RNA-seq of other taeniids (R2-50; start in round 1, WP-D).** The other
   such addition: the only defensible stage evidence for members other than TSOL18.
8. **Seed-independent evidence and calibrated absence (R1-02, R1-03, R2-22; round 1, WP-A).** Family-agnostic
   clustering of FnIII units, leave-one-clade-out recall, and a search of other cyclophyllidean families
   (*Dipylidium*, *Moniezia*, *H. diminuta*, *R. nana*). These decide whether "Taeniidae-restricted" can be said
   at all, and a hit in *Dipylidium* would move the origin of the family, so the answer is needed before round 2.
9. **The phylogeny and what it is asked to carry (R1-13 now; R1-16, R2-23, R1-18 in round 2; WP-C).** "One
   TSOL18-type gene per *Taenia* species" is a de-duplication artefact (three identical *T. multiceps* units were
   collapsed onto Tm5G011555) and audit item C27 was resolved in the wrong direction. The de-replicated tree,
   synteny, and the result that the *Taenia* vaccine-antigen types are not EG95 orthologues while *T. solium* has
   EG95-type loci form the evolutionary core of the family paper.
10. **The egg-specific secreted repertoire (R2-05; round 1, WP-F).** 123 genes are egg-specific at ≥ 10 TPM in both
    libraries and < 2 TPM in all cyst libraries; 11 are in the adhesome; TSOL18 ranks third and the top gene is
    outside the adhesome. A few hours of work shows what share of that repertoire the family is.
11. **Statistics that cannot inform (R3-12, R1-26, R3-13, R1-15, R1-10; round 1, WP-H).** The smallest attainable
    q is 0.0505, so "q = 0.051" is a design floor; z = 0.55 is against all flatworms, not "among the Taeniidae";
    and in the 86 largest taeniid orthogroups *T. solium* holds a median 13 % of copies against 19–22 % for other
    *Taenia* and 5–7 % for *Echinococcus*, the same profile as the family. Species differences in family size are
    therefore a genome-wide property, not a family result.

If round 1 has to be cut, the order is: items 1–5 and 11 (they correct what is wrong), then the downloads for
items 6 and 7 and the search of item 8, then item 10. R1-06 (unbiased orthogroup screen) and R1-02 can slip to
round 2 without harming the round-2 review.

## 2. Where reviewers disagree with each other or with the evidence, and my ruling

| Issue | Positions | Ruling |
|---|---|---|
| Centre of the paper | R2: family-centred, census as a short first section, scope widened to host-interface families. R1: keep the adhesome frame but fix the circular claims. | With R2 on the centre, with R1 on the limits of each claim (section 4). |
| oncA-like group | R1-05: own row; decide after clustering whether it belongs. R2-20: include it or rename the family. | Carry it through every analysis now; its status (subgroup or sister group) is decided by R1-01/R1-02; name the family by its prototypes (18K/16K/45W/EG95 type), not "oncosphere-antigen family", since oncA is an oncosphere antigen too. |
| *T. multiceps* To18 copies | The study's audit (C27) says one gene per species is supported and the 13 "OAF18-type" loci are an over-interpretation. R1-13 says four identical To18-type genes were collapsed. | R1 is right for the four genes (verified in `phylogeny_tip_duplicates.tsv`). The audit is right that best-HMM labels are not orthology. Count loci per tip. |
| Other cestodes | R1-23: add about ten species and re-run OrthoFinder. R2-22: targeted search of four cyclophyllideans, "run once". | R2. The targeted search answers presence/absence; the OrthoFinder re-run is rejected. |
| Selection analysis | R1-19: major, full design with extra species and branch-site tests. R2-45: low priority, two clades. | R2. Minimal design, round 2, priority 3, power stated. |
| Depletion of lectins and adhesion GPCRs | R1-22: add outgroups, monogenean, trematode, planarian. R2: low novelty; remove host comparisons. R3-14: only four calls are stable. | Short corrective statement: keep the four stable calls, hosts as a control only, Pfam-only counts in two or three lophotrochozoans and one trematode for polarity. Nothing more. |
| Translated search | R1-28: run it on six comparator genomes. R2-48: limit its main-text use. R3: validate before use. | Do not extend. Validate on the real run (R1-31, R3-09, R3-04) and use it as R2-48 prescribes. |
| Locus benchmark | R3-08: 2–3 days, three truth sets, miniprot on 1,000 items. R1-31: half a day, recall per family. | R1-31 plus the curated loci and exon recall by length. |
| Tiers | R1-33 and R3-16: re-run with equal rules and equal expression evidence. R2-25/R2-26: drop, replace by a descriptor table. | R2. Clean and re-label in round 1; descriptor table in round 2. Exon-RPM for all adhesome genes (R3-16) is not adopted, because egg evidence is not a criterion any more. |
| Egg detection | R3-17: count thresholds and "both libraries". R2-07: stop using it as a criterion. | R2 for the criterion; R3's thresholds are reported as sensitivity. |
| Shared-peptide heuristic | R1-36: add phylogenetic nulls. R2-28: move out of the main text. | Remove it entirely. No mimicry statement in either direction. |
| CAFE | R1-07: fit CAFE5 on the taeniid subtree. R3-38: the existing CAFE calls lack error control. | Report no CAFE call. Methods say CAFE only nominated orthogroups for manual checks. |
| The 2024 draft | R1 praises the claim-by-claim table. R2: the draft was never published, so it should not organise the paper. | R2, if the owner confirms the draft was never public: one Methods paragraph and a supplementary table. |
| SignalP 6 / NetGPI | R2-43 asks for them. They are licence-gated here. | Owner decision: about 60 proteins by hand on the web servers, after the models are fixed. |
| TsM_000235800 | R2-06 reports E = 3.5e-7 from their own hmmsearch; the study's table has 2.6e-4. | I did not re-run it. The table value and the expression (1,843 / 2,158 TPM in eggs, 0 in cysts) are as R2 states; the difference in E is what a different Z would produce, which supports R3-06. |

## 3. Rejected as more than the claims need

Rejected outright:

- **R1-17** (gene-tree reconciliation, gene-conversion screens). Units of 96 columns from collapsed tandem arrays
  cannot support dated duplications. The paper makes no timing or "independent expansion" claim instead, and
  orthology of the named types rests on synteny (R1-18).
- **R1-28** (translated search or miniprot census on six comparator genomes). Days of GPU for a census that
  becomes a short first section. The bias that matters, adhesion genes missed by the *T. solium* annotation, is
  measured by the *T. solium* run itself.
- **R2-49** (add host-interface families to the search library). Conditional on a re-run that is not planned.
- **R2-52** (re-search public proteomics). Optional by the reviewer's own account; data availability unverified.
- **R3-22** (interaction tests and leave-one-out for the cyst time course). No claim rests on that model once the
  activation flag is descriptive.

Accepted only in reduced form (the dropped half is in the rationale column): R1-07 (wording yes, CAFE5 fit no),
R1-08 (read mapping for *T. solium* only; comparators by the assembly-free route of R1-09), R1-11, R1-19, R1-22,
R1-23, R1-26 (no phylogenetic regression), R1-30 (RepeatModeler only if novel loci reach the main text), R1-36,
R3-08, R3-16 (no exon-RPM for all adhesome genes), R3-24 (no TMbed re-runs), R3-36 (tests for the rules behind
headline numbers, not a 3–5 day suite).

## 4. Recommended headline and framing

**Position.** R2 is right about the centre of the paper and R1 is right about what may be claimed. I recommend a
family-centred paper, with the adhesion-domain census as a compact first section, and I recommend against
widening the paper into a general host-interface study.

Reasons for moving the centre:

- The census result is a null result (ordinary repertoire, few lectins and adhesion GPCRs) plus the correction of
  a draft that, as far as the reviewers can tell, was never public. It cannot carry a paper at this journal level.
- The question the brief asks (which adhesion proteins are surface-exposed, lineage-specific and expressed in the
  invasive stage) cannot be answered with these data, and a paper that asks it will be judged against it.
- Everything new and checkable sits at the family: the census across seven taeniid genomes, the corrected TSOL18
  model, the clade content, and after rounds 1 and 2 the read-based copy number and variation and the stage of
  expression from orthologues.

Limits I set on R2's proposal:

- The census stays a real section, not background. It is the evidence that, among adhesion-domain families, one
  is confined to Taeniidae, and it replaces "abundant lectins" and "adhesion GPCRs as targets" with gene counts.
- The comparator panel (8-kDa, GP50, tetraspanins, Kunitz, proteases) and the egg-specific secreted table are
  context: one block of the heat map and one supplementary table. They exist to scope and rank the family, not to
  open a second subject.

What R1's objections do to the headline:

- "The one lineage-specific innovation" and "the only expansion" are dropped whatever round 1 shows. The 8-kDa
  family and the oncA-like group already contradict them.
- "Taeniidae-restricted" is kept as a conditional claim, stated with its detection limit, and stands only if the
  family-agnostic clustering (R1-02), the recall calibration (R1-03) and the search of other cyclophyllideans
  (R2-22) support it. If an OAF-type unit turns up outside Taeniidae, the claim becomes "a cyclophyllidean family
  expanded in Taeniidae" and the paper still stands.
- The tiers are not a finding. No ranking, no candidate, no drug target.

**Proposed headline.** The FnIII-like oncosphere antigens of the Taeniidae (18K, 16K, 45W and EG95 types) form a
multi-gene family that was not detected outside the family Taeniidae among the cestodes searched; in *T. solium*
it comprises the TSOL18, TSOL16 and TSO45 vaccine antigens and a larger set of uncharacterised paralogues, some
of them EG95-type. The paper reports its gene complement and clade structure, gene models graded by evidence
(with a corrected TSOL18 model), stage of expression (TSOL18 in eggs; other members from orthologues), and copy
number and variation from sequencing reads. The adhesion-domain repertoire of *T. solium* is otherwise ordinary
for a flatworm, with few lectins and adhesion GPCRs as in other parasitic flatworms.

**Title direction.** "The FnIII-like oncosphere-antigen family of *Taenia solium* and the Taeniidae: gene
complement, corrected gene models, expression and variation". Keep out of title and abstract: adhesome (in the
host-attachment sense), arsenal, adhesin, surface, target, candidate, absent, invariant, single-copy, only.

**Vocabulary for the writers** (R2-01, R2-02, R2-15, R2-28): "adhesion-domain repertoire" for the census;
"extracellular adhesion-domain proteins" for the 217; "secreted penetration-gland products" for TSOL18, TSOL16
and TSOL45; "no host hit at E ≤ 1e-5 (sequence level)"; "not detected" for absence; "assembled loci" for copies.

## 5. What round 2 is reserved for

1. **The evolutionary triad on the re-defined units (WP-C, WP-A):** de-replicated tree with alternative
   alignments (R1-16), synteny of the arrays (R1-18), predicted structures and the structure-guided alignment
   (R2-51, R1-20), then clade-based subfamilies and names (R1-21) and the EG95-clade result (R2-23).
2. **Interpreting the read data (WP-B):** depth and variants from round 1, published isolate sequences (R2-18),
   and the assembly-free family dosage across species (R1-09) if any cross-species size statement is kept.
3. **Stage evidence and the member table (WP-D, WP-E):** transfer of orthologue expression through supported
   clades, isoforms from all 33 libraries and ESTs (R2-13), and the per-member descriptor table (R2-26).
4. **Integration of the translated search (WP-G):** bit-score anchors (R3-04), three-state presence calls
   (R1-29), recall benchmark (R1-31), reversed-genome control (R3-09), then the limited use R2-48 prescribes. No
   file under `workflow/03_search`, `04_loci` or `07_run` should be edited while the production run uses it.
5. **Reproducibility and deposit (WP-I):** entry point, environments, literals into `key_numbers.tsv`, tests for
   the headline rules, deposit bundle and availability statements (R3-32).
6. **Whatever round 1 overturns.** The plan assumes the family stays Taeniidae-restricted and discrete. If
   R1-02 or R2-22 say otherwise, round 2 starts by re-scoping the family.

## 6. For the owner

- **R3-01:** commit and tag the v2 tree (after the `.gitignore` fix of R3-35). The production run currently logs a
  commit that contains none of its code.
- **R2-29:** settle from laboratory records which reads built which Peruvian assembly. Until then the two are
  treated as non-independent and no geographic comparison is made.
- **R2-43:** SignalP 6 and NetGPI by hand for about 60 family proteins, once the models are fixed.
- Not a reviewer point, but it decides how prominent the 2024 correction is: confirm the 2024 draft was never
  posted or circulated.
- Later actions that need approval: the Zenodo upload (R3-32), the repository restructure (R3-34), and an e-mail
  to the depositors if the paired scolex/bladder-wall analysis is to be kept (R3-20).

## 7. What I verified, and what I did not

Verified against the files (all as the reviewers state):
oncA-like counts per species (R1-05); the collapsed *T. multiceps* To18 tips (R1-13); the definition of
`oaf_z_tsol` (R1-15, R3-13); the 58-aa member and the margin > 0 in `04b_family_members.py` (R1-04); hmmsearch
without `-Z` (R3-06); spliced-read counts at L084, L060 and TSOL18 (R2-08, R2-11); 123 egg-specific genes with 11
in the adhesome (R2-05); TPM of TsM_000235800, TsM_000955400, TsM_000580600 and TsM_000027300 (R2-06, R2-39,
R2-20); egg detection rates (R3-17); the five hard-coded activation contrasts (R3-18); Pfam counts of
tetraspanins, PF05596, Kunitz and C1 peptidases in *T. solium* (R2-03); the share of *T. solium* in large
orthogroups (R1-10); the untracked v2 tree (R3-01).

Not verified: every literature statement of R2 (adhesion assays, localisation, published gene numbers, splice
variant names); the SRA accessions and sizes for the read and RNA-seq downloads; R3's recomputed enrichment
odds ratios; R1's tree diagnostics; R2's hmmsearch E-value for TsM_000235800. My PF05596 count is annotation-based
and not normalised; it shows the direction, not the size, of the effect.
