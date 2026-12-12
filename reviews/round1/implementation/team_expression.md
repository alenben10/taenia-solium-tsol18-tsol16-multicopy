# Team expression (WP-D) — round 1 implementation report

Date: 2026-12-12. Scope: every row of `reviews/round1/triage/triage_final.tsv` with `work_package == WP-D`.
Work was done by coding subagents under a team lead (briefs and fix-back briefs: `reviews/round1/implementation/wpD_briefs/`);
the lead re-ran the key steps and spot-checked numbers and single loci (section 9). Nothing was committed.

Summaries with every number traced to a table (all three are rendered by scripts from result TSVs):
`results/expression/SUMMARY.md`, `results/expression/splice_evidence/SUMMARY.md`, `results/xspecies_expression/SUMMARY.md`.
Methods and exact commands: `workflow/06_expression/README.md` (section "Revision round 1"),
`workflow/06_expression/README_splice_evidence.md`, `workflow/13_xspecies_expression/README.md`.

## 1. Status by triage id

| id | triage decision | status | what changed | main evidence files |
|---|---|---|---|---|
| R2-07 (canonical; R3-17, R2-42 merged) | implement_round1 | done | "Egg-detected" replaced by a calibrated scale: composition of the egg libraries, empirical intergenic null with false-positive rates of every rule, spliced-read threshold with a background estimate, contamination screen, two class columns per gene, detection power | `results/expression/egg_evidence_genes.tsv`, `egg_rna_evidence_definitions.tsv`, `egg_evidence_class_definitions.tsv`, `egg_null_fpr.tsv`, `egg_null_thresholds.tsv`, `egg_background_*.tsv`, `egg_spliced_support_ladder.tsv`, `egg_class_observed_vs_null.tsv`, `egg_detection_power.tsv`, `egg_evidence_summary_counts.tsv`, `fig_egg_evidence.*` |
| R3-17 | implement_round1 | done (inside R2-07) | count thresholds 5 / 10 / 20 and "both libraries" evaluated against the null and on the Tier-1 genes; they do not rescue the flag | `egg_null_fpr.tsv`, `egg_class_observed_vs_null.tsv`, `egg_evidence_summary_counts.tsv` |
| R2-42 | writing_stage (WP-J), merged into R2-07 | statement withdrawn in the module's README and SUMMARY; the SYNTHESIS sentence itself is for integration / WP-J | "96 / 217 egg-detected, no enrichment" cannot be re-derived as a result | `results/expression/SUMMARY.md` §7 |
| R2-08 | implement_round1 | done | every OAF / oncA-like locus and WBPS family gene has an evidence class per model (WBPS, curated, locus model), with spliced fragments per intron, intron and 3'-flank coverage, and junctions outside the models on the gene strand; applied to the pre-revision and to the revised (12 Dec, 02:30) family definition | `egg_evidence_family_loci.tsv`, `egg_family_evidence_by_class.tsv`, `egg_family_loci_vs_splice_evidence.tsv` |
| R2-13 | implement_round1 (reduced: first 10 M pairs + ESTs) | done | HISAT2 of the first 10 M pairs of all 33 libraries (+ the 2 full-depth egg BAMs), genome-wide junction table, intron support for WBPS, curated and locus models and novel junctions at 110 loci, exon coverage, 74,730 ESTs aligned with library/stage metadata | `results/expression/splice_evidence/` (section 5), `manifests/rnaseq_hisat2_runs.tsv`, `manifests/rnaseq_est_records.tsv` |
| R2-50 | implement_round1 | done (round-1 part) | 26 verified runs of 4 cestodes quantified with the module-06 settings; per-species stage tables; family, oncA-like and adhesome members by stage against a genome baseline; gene-model-independent locus counts; provisional map-back to *T. solium* through orthogroups | `results/xspecies_expression/`, `manifests/xspecies_samples.tsv`, `manifests/xspecies_fetch_log.tsv` |
| R3-18 | implement_round1 | done | "activation-responsive" defined once in the expression module (six successive-phase contrasts, thresholded test, one BH over the set), taurocholate as a separate flag; old 5-contrast and 15-contrast counts reported next to it | `activation_response.tsv`, `activation_response_definition.tsv`, `activation_response_counts.tsv` |
| R3-19 | implement_round1 | done | every contrast has a test against |LFC| > 1 (`pvalue_lfc1`, `padj_lfc1`) and an ashr s-value; call changes per contrast | `de_results.tsv` (3 new columns), `de_call_comparison.tsv` |
| R3-20 | owner_decision | checked; pairing NOT verifiable; paired analysis kept as sensitivity only | paper, supplement, GEO and BioSample read: none states which scolex and bladder-wall libraries belong together; all 6 possible pairings run | `de_pairing_evidence.tsv`, `de_pairing_sensitivity.tsv`; manifest columns `pairing_unit_verified`, `pairing_evidence` |
| R3-21 | implement_round1 | done | host-augmented salmon index; nine cyst-type runs re-quantified at full depth, the other 24 on 2 M-pair subsamples; racemose contrasts with / without racemose r1 and with / without host targets; confound stated in `inference` | `host_decoy_summary.tsv`, `host_decoy_gene_effect.tsv`, `host_decoy_gene_summary.tsv`, `de_racemose_sensitivity.tsv`, `de_racemose_sensitivity_genes.tsv` |
| R2-33, R2-37 | implement_round2 | not started (inputs now exist) | junction tracks per stage group and locus-level evidence classes are available for the figures | `splice_evidence/intron_support_by_stage.tsv`, `fig_junction_support_by_stage.*` |
| R2-52 | reject | nothing done | — | — |

## 2. Key numbers, old -> new

| quantity | old | new |
|---|---|---|
| genes "egg-detected" (TPM >= 1; either / both libraries) | 5,335 (42.8 %) / 1,728 (13.9 %) | flag withdrawn: on intergenic placements of the same exon structures it fires at 19.6 / 19.5 % per library, 31.1 % either, 8.0 % both |
| genes with egg RNA evidence (unique spliced fragments on annotated introns) | not defined | 886 in >= 1 library; 263 in both; 32 with >= 5 in each library (`spliced_replicated_strong`); 9,521 multi-exon genes without a spliced read (not detected), 1,910 single-exon genes not assessable, 150 not assessable |
| what the egg libraries are | "~1.5 % parasite mRNA reads" | 0.79 / 0.84 % of the fragments on CDS exons are spliced (33–51 % in clean cyst libraries); exon : intron : intergenic density 299 : 116 : 157 per kb; intergenic window counts of the two libraries anti-correlated (rho -0.32): the parasite signal is dominated by unevenly amplified genomic DNA; mRNA-equivalent depth about 76,000 / 90,000 fragments per library |
| count thresholds (R3-17), false-positive rate on the null, either / both | not known | >= 5: 29.0 / 6.8 %; >= 10: 28.0 / 6.3 %; >= 20: 26.9 / 5.9 % |
| exon coverage above the calibrated null (1 % per library by construction) | — | 204 / 290 genes observed vs 123 expected per library: not separable from background, not counted as evidence |
| OAF loci "egg-expressed" | 18 loci > 1 exon-RPM; "16 / 34 with egg evidence" | 71 pre-revision loci, curated / locus models: 1 strong (TSOL18), 3 with spliced reads in one library (L014 4 fragments, L079 TSOL16A 1, L084 curated 1), 67 none or not assessable. Current 42 WBPS OAF genes: 4 strong (TSOL18 TsM_000390400, TsM_000406700, TsM_000120000, TsM_000334200), 1 replicated (TsM_000621200), 3 one library, 28 no spliced read, 6 single-exon. Current 18 oncA-like genes: 1 one library, 16 none, 1 single-exon |
| Tier-1 genes (14) with egg evidence | 12 (old flag, either library) | 7 with spliced reads, 4 at the strong level; 7 without |
| Tso31 (TsM_000203200, L012) | "no egg reads" | 0 fragments on exons, introns and 3' flank in both libraries; locus uniquely mappable; not evidence of absence (next row) |
| detection power | not stated | >= 1 spliced fragment in one library with 95 % probability needs 131–157 TPM (300 nt) to 29–34 TPM (2,000 nt) under Poisson sampling, and 8,400–10,100 TPM (300 nt) with the over-dispersion observed between the two libraries; zero reads bound a 300-nt gene only below 63–76 TPM (Poisson). Thinned clean cyst library at the same depth: spliced evidence for 43 % of genes at 10–20 TPM, 75 % at 50–100 TPM |
| activation-responsive genes (genome 9,986 tested / adhesome 356 / surface 217) | 1,128 / 38 / 29 on 5 hard-coded contrasts; 2,193 / 74 / 51 on all 15 | 276 / 11 / 8 under the fixed definition; taurocholate-responsive (separate flag) 12 / 1 / 0 |
| DE calls under the thresholded test | Wald padj (LFC = 0) and shrunken |LFC| >= 1 | 0–31.5 % of the old calls per contrast keep `padj_lfc1 < 0.05` (e.g. PRE_TApos_vs_NC 655 -> 167; scolex_vs_vesicular 520 -> 40; racemose_vs_vesicular 91 -> 1) |
| scolex / bladder-wall pairing | inferred from replicate numbers | not verifiable; unpaired (primary) 520 / 40 calls (old rule / thresholded); the 6 possible pairings give 899–973 / 160–190 and overlap 493–509 of the 520 with full sign agreement; the assumed pairing is not special |
| host-decoy effect | index without host sequence | 0.21–0.38 % of parasite-mRNA reads move in the nine full-depth runs; racemose r1 sends 4.05 M reads to human targets but loses 0.22 % of its parasite reads; no adhesome / OAF / oncA-like gene loses > 10 % in a full-depth run; the genes losing ~100 % are six rRNA / mtDNA-like gene models |
| racemose vs vesicular (148 genes at padj < 0.05) | reported without sensitivity | 136 survive with host targets, 121 without racemose r1, 119 with both; thresholded test: 1 gene. Host fully confounded: descriptive only |
| spliced-read evidence at family loci | 2 egg + 3 cyst libraries | 35 BAMs; 110 loci; introns supported (>= 2 unique fragments in >= 1 library): WBPS 34 / 133, curated 10 / 65, locus models 3 / 30; contradicted by a competing junction: 16, 13, 1 |
| EST evidence | none | 74,730 ESTs (7 libraries: 5 cysticercus, 2 adult); 72,808 aligned, 51,171 spliced; 229 ESTs at 30 loci, 81 at 9 loci without one library whose stage label conflicts with the RNA-seq (section 5) |
| stage evidence for family members other than TSOL18 | none in *T. solium* | comparators (2-fold rule, expressed members enriched in oncospheres vs genome baseline): *T. multiceps* 35 / 60 vs 5.0 % (11.7x); *E. multilocularis* 11 / 13 vs 22.9 % (3.7x); *E. granulosus* 17 / 19 higher in activated oncospheres vs 13.2 % (no clean comparator). n = 1 per stage except emul non-activated oncospheres (2): descriptive |

## 3. Calibrated egg evidence (R2-07, R3-17, R2-08)

Inputs: the full-depth HISAT2 BAMs of both egg libraries (SRR14668032 / 33; 2 eggs per library), three clean cyst
libraries and a genomic-DNA control (SRR14668031, same study) aligned the same way.

1. **Composition.** Parasite-mapped fragments: CDS exons 22.5 / 22.9 %, introns 18.3 / 18.2 %, intergenic 56.3 / 53.4 %,
   close to the genomic shares. Fewer than 1 % of exon fragments are spliced. 82 % of 1-kb intergenic windows are empty and
   the rest carry high counts; the hotspots are partly shared with the gDNA control, not with cyst RNA. None of 199,791
   random intergenic GT..AG pairs is supported by a spliced egg fragment. Not decidable: the source of the DNA and a minor
   contribution of unspliced RNA or UTRs at single loci.
2. **Null.** The exon structure of every gene placed 20 times in intergenic space (>= 2 kb from genes and OAF loci; seed
   20261211; 249,340 placements). 77 % of placements get no fragment, but the 99th percentile is 3,904 / 3,694 unique
   fragments, so no ordinary gene can exceed the background by coverage. Variants (>= 10 kb, contiguous windows, trimmed)
   move the threshold by < 30 %.
3. **Scale.** Two columns in `egg_evidence_genes.tsv`:
   - `egg_rna_evidence` (recommended): `spliced_replicated_strong` (>= 5 unique spliced fragments in each library; K = 5 is
     the smallest step of the ladder at which the both-library overlap is >= 20 times the overlap expected for independent
     lists), `spliced_replicated` (>= 1 in each), `spliced_one_library`, `no_spliced_read_multiexon`,
     `not_assessable_single_exon`, `not_assessable`. One unique spliced fragment is the threshold because the expected
     number of background genes is < 1 per library; cross-sample contamination is not covered by that estimate.
   - `egg_evidence_class` (nine classes a, b1, b2, c1, c2, d, e1, e, f; kept unchanged because
     `workflow/14_host_interface` already reads it). Classes c1, c2 and d are unspliced coverage above the null: their
     numbers are of the order the null predicts (42 vs 24 expected; 347 vs 180). `recommended_use` in the definitions table
     says which classes count as RNA evidence (a, b1, b2).
4. **Which genes.** The 32 strong genes are TSOL18, four other family or family-associated genes (TsM_000406700,
   TsM_000120000, TsM_000334200; TsM_000381700, oncA-like before the revision, generic FnIII now), ribosomal proteins,
   14-3-3, beta-thymosin, a tetraspanin and other housekeeping genes (`egg_replicated_spliced_genes.tsv`).
5. **Family loci.** TSOL18 is the only locus with replicated spliced reads on a curated model. At L084 (TsM_000120000) and
   L060 (TsM_000334200) the spliced reads are on the WBPS introns (8 / 356 and 5 / 275 unique fragments), not on the curated
   ones (1 and 0). Junctions outside the CDS models on the gene strand: TSOL16A 5801–5879 (2 / 183), TSOL18 3011–3084
   (314 / 126), L084 1810–1901 (11 / 485), O162 next to TsM_000406700 9138–9215 (216 / 3,047), O175 5509–5598 (4 / 103).
6. **Contamination.** Of 3,492,131 exon read pairs of the 1,275 genes in classes a–d re-mapped against parasite + pig +
   human targets, none scored as well on a host target. Mismatch rates (median 0.35 per 100 nt) fit *T. solium* DNA of
   another isolate, not bacterial reads. Flags are descriptive; no gene is reclassified by a flag.

## 4. Differential expression (R3-18, R3-19, R3-20, R3-21)

- **Definition (R3-18).** `activation_responsive = yes` if the union-BH adjusted p of the |LFC| > 1 Wald test is < 0.05 in
  at least one of PRE_TA-/+ vs NC, EV_TA-/+ vs PRE_TA-/+, POST_TA-/+ vs EV_TA-/+ (one model, `~group`, 7 levels; one BH
  over all gene x contrast tests of the set). `taurocholate_responsive` is the same rule on the three TA+ vs TA- contrasts.
  An omnibus LRT is given as a companion column. The flag describes an in-vitro culture series (n = 3 pools of 4 cysts per
  group). The lead recomputed the 276 genes from `de_results.tsv` independently.
- **Thresholded test (R3-19).** `results(lfcThreshold = 1, altHypothesis = "greaterAbs")` for all 19 contrasts.
- **Pairing (R3-20).** Orrego et al. 2024 state that each vesicular cyst was split into scolex and bladder wall; no public
  record links libraries to cysts. Only the authors or the GEO submitters can resolve it.
- **Host decoys (R3-21).** Index = WBPS19 mRNA + pig and human cDNA / ncRNA (Ensembl 116) + human 45S rDNA + *Taenia* rRNA
  + *T. solium* mtDNA as targets, parasite genome as decoys. Re-trimming reproduced the original read counts of all nine
  runs. `de_results.tsv` stays on the original index. The pig-only scolex-vs-vesicular contrast changes as much as the
  racemose contrasts under the new index (1,083 of 1,167 calls survive), so the change is not a host signal. The
  sensitivity table has a control row showing that importing all 33 runs as step 04 does reproduces `de_results.tsv`
  exactly; the 0–6-call differences of the other original-index rows come from importing only the cyst-type runs
  (tximport fills lengths of zero-abundance genes from the other imported runs).

## 5. Tables for the gene-model team (R2-13; evidence for R2-11 / R2-12)

Directory `results/expression/splice_evidence/`. Everything is keyed on WBPS19 coordinates: `locus_key` =
`contig:start-end`; introns = contig, `intron_start`, `intron_end` (1-based, first and last intronic base, the convention
of `results/antigen_family/rnaseq_intron_support.tsv`). `locus_id` (SE###) is a row label of one run only.

Alignment: HISAT2 2.2.3, first 10,000,000 pairs of each of the 33 libraries (`-u 10000000` on the raw FASTQ),
`--max-intronlen 20000 --no-unal`, `--rna-strandness RF` for the 21 stranded libraries, pass 1 without any annotation or
known splice site; pass 2 re-aligns the pairs near the loci with the pooled pass-1 junctions plus the WBPS, curated and
locus-model introns as known sites. Pass 2 changed no support call. A fragment supports an intron when a primary
alignment has an `N` operation with exactly the intron coordinates and >= 8 matched bases on each side; pairs are counted
once; all and unique (`NH:i:1`) fragments are reported, support rests on unique fragments (>= 2 in >= 1 library).

| table | content (columns in `SUMMARY.md` §6) |
|---|---|
| `loci.tsv` (110 loci), `inputs_used.tsv`, `loci_v1.tsv`, `locus_id_map_v1_v2.tsv` | union of `family_loci.tsv` (71), `family_loci_r1_additions.tsv` (22), `family_union_genes.tsv` (60 genes) and the pre-revision lists; sources, revised and pre-revision classes, md5 of the inputs |
| `model_exons.tsv`, `model_introns.tsv` | every tested model: `WBPS:<gene>`, `curated:<locus>`, `locus_model:<locus>`, `ORF:<locus>`; intron index, dinucleotides, sets sharing the intron |
| `junctions_genomewide.tsv.gz` | every junction of every BAM genome-wide (2.8 M rows): library, coordinates, XS strand, dinucleotides, fragments, unique fragments, max anchor; any future locus can be looked up without re-alignment |
| `wbps_introns_genomewide.tsv.gz` | all introns of all WBPS19 models incl. `nontranslating_CDS`, with biotype |
| `candidate_introns.tsv` | one row per model intron or novel junction (>= 2 unique fragments, within the locus +- 2 kb) with pooled counts, best competing junction, `contradicted` (pooled and per stage group) |
| `intron_support_by_library.tsv` | candidate row x library: `p1_fragments`, `p1_unique`, `p2_fragments`, `p2_unique`, stage group, depth |
| `intron_support_by_stage.tsv` | wide: unique / all fragments summed per `stage_group`, number of libraries with >= 2, full-depth egg columns, EST columns |
| `exon_coverage.tsv` | locus x model x library: exon fragments (all, MAPQ >= 10), sense / antisense for stranded libraries, intron and 500-bp flank fragments, per million mapped |
| `est_locus_hits.tsv`, `est_intron_support.tsv`, `est_support_by_library.tsv`, `est_library_locus_share.tsv`, `est_libraries.tsv` | ESTs per locus with accession, library, stage as stated by dbEST, identity, coverage; ESTs splicing each intron exactly, by library and stage; counts with and without the flagged library |
| `locus_evidence_digest.tsv`, `locus_model_support.tsv`, `new_loci_evidence.tsv`, `old_vs_new_counts.tsv` | per locus and model: introns total / supported / contradicted, best library and stage group, EST support; locus category |
| `check_*.tsv` | reproduction of the previous egg table, key loci, 20 housekeeping genes, thread-count check |

Results the gene-model team should see first:
- **L084 / TsM_000120000:** WBPS intron 2005–2222 has 364 unique fragments in the full-depth eggs and 1 EST; curated
  introns 1810–2222 and 2538–4194 have 1 and 0; a junction 1810–1901 (496) shares the curated intron's start; the curated
  "intron" 2538–4194 is covered by reads. No expression outside eggs.
- **L060 / TsM_000334200:** WBPS intron 7351–7569 has 280 unique fragments and 3 ESTs; curated 5228–7035 has 0 fragments
  (1 EST) and curated 7351–7764 has 0 and is contradicted.
- **TSOL18 (L050):** curated intron 2394–2951 3,264 fragments, WBPS 2394–2956 none; the WBPS-only intron 3007–3084 has
  4,008 fragments and is absent from the curated model; alternative donor 3011–3084 (440).
- **TsM_001033600 (L077):** its intron (identical in both models) is supported in every cyst and scolex group (20–499
  unique fragments per group; > 99 % sense in stranded libraries; 5–55 exon RPM); 0 in eggs. This is the demonstration
  that a family member is expressed in cysts. Upstream junctions suggest a 5' exon missing from both models.
- **TsM_000303600:** 250 RPM, both WBPS introns contradicted in every cyst group (competing junctions 2,008 and 319).
- Models with all introns supported: 4 WBPS and 6 curated in the first locus list; categories for the 110 loci in
  `locus_model_support.tsv` (2 both models, 2 WBPS only, 4 curated only, 2 locus model only, 13 partial, 18 other
  junctions only, 39 no spliced read, 16 no intron to test, 14 ORF fragment only).
- **EST caveat.** 132 of the ESTs on family-model exons come from one library, SAMN00168559 (GT889435–GT894161; Lundstrom
  et al. 2010; dbEST stage "Cysticerca"; 2.9 % of its aligned ESTs are on family loci, 19 on TSOL18), whereas TSOL18 is
  at most 0.59 TPM in the 31 cyst RNA-seq libraries. The paper describes the source as cysticerci from pig muscle and
  itself reports TSOL18 / HP6, Tso31d and a 45W-like protein among the most abundant ESTs. The conflict is reported, not
  resolved: these ESTs are evidence for splice structure only, not for stage. Without this library, EST-supported model
  introns fall from 31 to 8 (WBPS), 10 to 1 (curated), 4 to 2 (locus models).

## 6. Cross-species stage evidence (R2-50)

Module `workflow/13_xspecies_expression`. 26 runs, all verified against ENA and NCBI (organism, layout, spot count, md5,
stage text): the 18 named runs plus the 8 cysticercoid / adult runs of the *H. microstoma* BioProject. Cap: first 30 M
pairs for the 7 *Echinococcus* runs; the others in full. fastp + salmon exactly as module 06, against each species'
WBPS19 transcripts with genome decoys.

| species | stages (n libraries) | label source | notes |
|---|---|---|---|
| *T. multiceps* | oncosphere 1, protoscolex 1, cyst wall 1, scolex-neck 1, immature–mature proglottids 1, gravid proglottids 1, whole adult 1 | archive experiment titles | oncospheres "hatched"; activation NOT stated (the referee's "activated" is unverified); gravid proglottids and whole adult contain eggs; libraries from the same worms |
| *E. multilocularis* | non-activated oncospheres 2, activated oncospheres 1, cultured metacestode 1, 4-week in-vivo metacestode 1 | archive | only about 0.5 % of the read pairs of the in-vivo metacestode align to the parasite (mouse tissue; also in the paper); it is excluded; libraries are stranded (ISR) |
| *E. granulosus* | activated oncospheres 1, adult 1 | archive | adult library: 6 % salmon mapping, contains eggs, about 43 % mitochondrial or rRNA reads, a third unclassified; it is not a clean comparator |
| *H. microstoma* | eggs 4, cysticercoid 4, adult 4 | archive (BioSample replicate attribute) | "oncospheres" are eggs from gravid segments; no OAF member; paper link inferred |

Findings (all per-gene calls descriptive; rule: >= 1 TPM in an oncosphere stage and >= 2-fold above every other stage):
- Sanity check: the published *E. multilocularis* pattern is reproduced (EmuJ_000328500 and EmuJ_000710400 at
  5,700–11,500 TPM in all three oncosphere libraries; EmuJ_000368620 26 / 56 -> 9,686 TPM on activation; EmuJ_000368610 0).
- Family against the genome: *T. multiceps* 35 / 60 expressed OAF members enriched vs 5.0 % of 9,247 expressed genes
  (36 / 60 vs 5.5 % without the egg-containing libraries); oncA-like 28 / 38; *E. multilocularis* 11 / 13 vs 22.9 %;
  *E. granulosus* 17 / 19 higher in activated oncospheres vs 13.2 %. The adhesome as a whole is not oncosphere-biased
  in emul (0.9x), egra (1.1x) or hmic (1.05x); 4.6x in tmul.
- Within the family (*T. multiceps*): members at loci of the named types are almost all enriched (13 / 15 genes; 30 / 31
  detected loci), divergent members split (17 / 41 genes enriched, 16 maximal in protoscolex, proglottid or adult
  libraries, 6 silent; 67 / 118 detected divergent loci enriched vs 7.8 % of genes counted the same way). The loci added
  by the revised family definition are mostly not oncosphere-enriched (5 of 28 detected; 36 of 64 without reads).
- *E. granulosus*: only 4 of 18 named EG95-type loci have reads; expression is concentrated on few copies.
- Answer to the referee's question: oncosphere-enriched expression is a property of the family relative to the genome
  in the taeniids tested, of the named antigen types almost throughout, and of about half of the divergent paralogues;
  it is neither the whole family nor a few genes. With n = 1 per stage this describes single libraries.
- Map back (`tsol_orthologue_stage_evidence.tsv`, `tsol_stage_evidence_digest.tsv`; 43,759 gene x orthologue rows;
  HOG level tmul N10, emul / egra N7, hmic N6): of 39 *T. solium* OAF genes, 13 have oncosphere-enriched tmul
  orthologues, 13 have tmul orthologues maximal in another stage, 5 are `unreliable_model`, 7 have none; 23 have
  enriched emul orthologues and 23 egra. TSOL18 transfers through tmul and egra (1:many); it has no emul gene in its
  orthogroup (the emul EG95 / Em95 genes sit with Tso31 and the TSO45 genes), which is a property of the orthogroup
  split. Outside the 18-kDa and 16-kDa groups the relations are many-to-many: a call transfers to a subfamily, not a gene.

## 7. New or changed conclusions

1. The two egg libraries cannot support a genome-wide statement about egg expression. Their parasite signal is mostly
   genomic DNA; salmon TPM and "detected" counts in eggs measure background. Solid statements: TSOL18 is transcribed in
   both libraries; 262 further genes have spliced reads in both, 31 of them at >= 5 fragments each.
2. For the antigen family in *T. solium* eggs: spliced evidence exists for TSOL18, TsM_000406700 (with the O162
   junctions), TsM_000120000, TsM_000334200 (the last two on WBPS, not curated, introns), weakly for TsM_000621200,
   TSOL16A (through a 3'-UTR junction, almost only in one library) and three one-library members. Tso31 and the
   remaining members have none, and the libraries could not have detected a 300–500-nt member below roughly 100–150 TPM
   even under ideal sampling. "16 / 34 members with egg evidence" and "18 egg-expressed loci" are withdrawn.
3. "96 / 217 surface candidates egg-detected, no enrichment" is withdrawn. Criterion C5 as defined has no basis; if a
   stage criterion is kept it should read `egg_rna_evidence` and say that absence is uninformative.
4. Activation: 276 genes (11 adhesome, 8 surface candidates) under a defined error rate, not 1,128 / 38 / 29.
5. Racemose contrasts are descriptive only; host targets in the index do not change the picture and cannot remove the
   host confound. The scolex / bladder-wall contrast is unpaired; pairing is unverified.
6. At least one family member (TsM_001033600) is expressed in cysts and scolices with spliced reads and is absent from
   eggs: the family is not uniformly oncosphere-restricted in *T. solium*; the comparators say the same for divergent
   paralogues.
7. Two curated models (L084, L060) are contradicted by spliced reads and one curated TSOL18 model lacks a strongly
   supported 3' intron; 13 curated and 16 WBPS introns are contradicted by a competing junction.
8. One public "cysticercus" EST library contains oncosphere-antigen transcripts at high frequency, in conflict with 31
   cyst RNA-seq libraries; it should not be cited as evidence of cyst expression of these genes.

## 8. Schema and semantic changes (for the integration team)

- Existing files keep their names; all pre-existing columns are unchanged except as listed here (checked by column-wise
  comparison with the pre-revision copies).
- `results/expression/de_results.tsv`: + `pvalue_lfc1`, `padj_lfc1`, `svalue`. `inference` text changed for the two
  racemose contrasts and the paired contrast. Shrunken `log2FC` / `lfcSE` of one contrast (`POST_vs_EV_adjTA`) differ
  from the pre-revision file by up to 0.047 (old-rule calls 35 -> 36) because the ashr fit was not bit-reproducible
  before a seed and single-threaded BLAS were fixed; p, padj, stat and MLE LFC are identical (`de_results_vs_prerevision.tsv`).
- `results/expression/gene_stage_summary.tsv`: + `egg_evidence_class`, `egg_exon_fragments_unique_rep1/2`,
  `egg_spliced_unique_rep1/2`, `egg_contamination_flag`, `egg_rna_evidence`. The egg TPM columns keep their meaning but
  are not evidence of egg expression.
- `manifests/rnaseq_samples.tsv`: + `pairing_unit_verified` (= no), `pairing_evidence`, `revision_note`.
- New in `results/expression/`: `egg_*` tables, `activation_response*.tsv`, `de_call_comparison.tsv`,
  `de_pairing_*.tsv`, `de_racemose_sensitivity*.tsv`, `de_results_vs_prerevision.tsv`, `host_decoy_*.tsv`,
  `fig_egg_evidence.*`, `SUMMARY.md`, sub-directory `splice_evidence/`.
- Module 08 (`60_expression_join.py`) and module 11 still compute `egg_detected` (TPM >= 1) and `activation_responsive`
  (5 contrasts). They should read `egg_evidence_genes.tsv` (`egg_rna_evidence`, or `egg_evidence_class` with
  `recommended_use` of the definitions table) and `activation_response.tsv` (`activation_responsive`,
  `activation_direction`, `taurocholate_responsive`), keyed on `gene_id`. `workflow/11_integration/08_key_numbers.py`
  (`oaf_egg_evidence`) uses the exon-RPM rule and must be changed likewise.
- `workflow/14_host_interface/30_egg_specific_table.py` treats every class whose `evidence_strength` is not `none`
  (a, b1, b2, c1, c2, d) as egg evidence and a, b1, c1, c2 as replicated. Class names and rules are unchanged, but c1, c2
  and d are not RNA evidence: it should switch to `recommended_use == yes` (a, b1, b2; replicated = a, b1) or to
  `egg_rna_evidence`. Its "64 egg-specific genes (calibrated)" will change.
- `splice_evidence/loci.tsv`: after the revision, `wbps_oaf_genes` / `wbps_oncA_like_genes` hold the current membership
  and the pre-revision lists are in `prerevision_*` columns; source names are file-based; new model prefix
  `locus_model:`; `locus_id` values changed (map provided), `locus_key` is stable for 82 of the 90 first-run loci.
- New module 13 with `results/xspecies_expression/` and `manifests/xspecies_*`. Membership tables are inputs (md5 in
  `inputs_used.tsv`); a revised list needs only steps 06 and 08–10 (genome-wide BAMs are kept).
- `workflow/06_expression/environment.yml`, `environment.lock.yml`, `environment.explicit.txt`, `VERSIONS.txt`: env
  `adhesome-quant` extended with hisat2 2.2.3, samtools 1.23, minimap2 2.31, gffread 0.12.9, pysam 0.23.3, bedtools
  2.31.1, subread 2.1.1 (no existing package changed). `workflow/06_expression/slots.py` is a CPU-slot wrapper used by
  all new steps.

## 9. What the lead verified

- Referee numbers reproduced before work started (28.1 / 28.5 / 42.8 / 13.9 %; median 2.2–2.4 reads; 38 of 356).
- Steps 04, 17, 18, 19, 28, 29 and module-13 steps 08–10 re-run by the lead: outputs byte-identical to the agents' files.
- Junction counts: an independent implementation reproduced the counts at L084, L050 and L077 in egg and cyst BAMs; the
  two agents' independent tables agree at intron level for both egg libraries.
- Spliced fragments per 100 mapped fragments recomputed from the junction table: eggs 0.5–0.7, cyst libraries 14–48.
- Union-BH activation call recomputed from `de_results.tsv`: 276 genes.
- Family-versus-genome counts of the comparators recomputed from the per-gene tables; archive labels and spot counts
  re-queried at ENA; the *E. multilocularis* sanity genes read from the matrix.
- Old columns of every pre-existing table compared with pre-revision copies.
- HISAT2 with 1 vs 2 threads on 300,000 pairs: 0.085 % of records differ (on-the-fly splice-site learning); 13 of 13,528
  junctions differ by 16 fragments in total, none appears or disappears at >= 2 fragments, 7 cross the >= 2
  unique-fragment threshold. Supported introns resting on exactly 2 unique fragments are marginal (7 of 47).

## 10. Failed, substituted, capped, not verified

- The first fix-back agent for the egg scale stopped while its jobs were queued; the lead ran the remaining steps
  (step 19 with a new control row, figure, summary), wrote the control row and two README corrections, and produced the
  before / after comparison.
- gDNA control: raw reads belong to another work package and were gone; its adapter-trimmed reads were used
  (`data/reads/trimmed`, md5 recorded). The control shows more exon than intron coverage and 53 % of its pairs do not
  align to *T. solium*; it is used for evenness, hotspots and the absence of spliced fragments only.
- Bacterial contamination of the egg signal was not screened by sequence; the mismatch rate is the only proxy.
- The spliced threshold does not protect against cross-sample contamination between the two egg libraries.
- Host-decoy comparison of the 24 non-cyst-type libraries ran on 2 M-pair subsamples without salmon's bias models.
- HISAT2: 29 of 33 libraries ran with one thread and 4 with two (slot contention); effect quantified above.
- Cross-species: 7 runs capped at 30 M pairs; only the first 10 M raw pairs of each run are kept, and the salmon
  indices were deleted to stay near the disk budget, so a full re-quantification needs a re-download and an index
  rebuild (scripted). No host-contamination screen. Activation of the *T. multiceps* oncospheres and the
  *H. microstoma* paper link are unverified. What the unclassified third of the *E. granulosus* adult library is could
  not be decided (no dog genome on disk).
- Scolex / bladder-wall pairing: not verifiable (owner decision R3-20 stands: ask the authors or keep unpaired).
- The EST library SAMN00168559: stage label in conflict with the RNA-seq; not resolvable from dbEST or the paper.
- Family membership changed during the round; results are given for the pre-revision and the revised lists. A further
  revision needs steps 17 (`--loci-only`), 21 / 28 / 29, and module-13 steps 06 / 08–10 only.
- New scripts follow the existing module in hard-coding the env bin directory; they do not yet read the repository's
  path configuration.
- Tiers, the master table, `key_numbers.tsv` and SYNTHESIS were not touched (other teams).

## 11. For round 2

1. Transfer of comparator stage calls to *T. solium* through supported tree clades instead of orthogroups (the lists of
   orthogroup co-members of TSOL18, TSOL16 and Tso31 are in `tsol_named_orthogroup_comembers.tsv`).
2. Figures R2-33 (gene structures with spliced-read arcs per stage group) and R2-37 (expression panels per study, locus
   evidence for flagged genes) from the new tables.
3. Full-depth alignment only for loci with 1–4 junction fragments in the 10 M-pair libraries (the 7 marginal introns),
   as the triage proposed.
4. Egg libraries: a sequence-based check of what the DNA-like signal is (bacterial screen; comparison with the WGS
   read sets of WP-B), and UTR-aware models for TSOL16A, O162 / TsM_000406700 and O175 so that spliced UTR reads count.
5. Owner: ask the depositors of GSE266860 for the scolex / bladder-wall pairing; ask the authors of the SAMN00168559
   library (or check the original CDC library description) what material it contained.
6. A clean non-oncosphere comparator for *E. granulosus* (other public libraries of PRJNA754835 or of the G1 genome
   projects), and a host screen for the comparator libraries.
7. Integration: switch modules 08, 11 and 14 to the new columns (section 8) and regenerate tiers and key numbers.

## 12. Re-run, compute, disk

- Module 06 (revision steps): `workflow/06_expression/run_all.sh`, or the block in `README.md` "Revision round 1";
  splice evidence: block in `README_splice_evidence.md`; module 13: `workflow/13_xspecies_expression/run_all.sh`.
  Seeds: 20261211. Every CPU step goes through `workflow/06_expression/slots.py` (at most 4 threads for the team).
- Disk added: `data/rnaseq/` about 25 GB (HISAT2 BAMs 18, indices 3, calibration 2.7, host-decoy output 1.3, ESTs 0.5),
  `data/xspecies_expression/` 48 GB (first 10 M raw pairs of 26 runs 34, genome-wide BAMs 14); total about 73 GB of the
  110 GB budget.
