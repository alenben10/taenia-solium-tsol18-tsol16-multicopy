# Referee report, round 2 — Reviewer 3 (bioinformatics methods, statistics, reproducibility, data and code availability)

Study: *The FnIII-like oncosphere-antigen family of the Taeniidae in the* Taenia solium *genome* (integrated results after
review round 1: `results/integrated/SYNTHESIS.md`, `key_numbers.tsv`, module results, code).
Reviewed: working tree of branch `redesign` (HEAD `d812e27`, new work uncommitted), 2026-12-12, 11:35–12:10 local time.
I did not take part in round 1; I had its three reports, the triage and the authors' responses.
Actionable points: `reviews/round2/reviewer3/points.tsv` (S3-01 … S3-29). Value-by-value scorecard:
`reviews/round2/reviewer3/recomputed_vs_reported.tsv`. Scripts and logs: `reviews/round2/reviewer3/scratch/` (README.txt there).

## 1. Overall assessment

The revision is substantial and, on the points that concerned conclusions, mostly convincing. The uninformative
cross-species statistics, the circular candidate tiers and the uncalibrated egg flag are gone; the family is now defined
by a unit-level rule with a measured detection limit; read depth replaces "one locus = one copy"; gene models are graded
against RNA; and the synthesis states what was withdrawn. The numbers are in good order: I recomputed 167 key numbers
with my own code from upstream module tables and all agree (one differs in a denominator by 3 genes), and the
integration module reproduces its tables byte-for-byte.

It is not yet ready for figures and text, for four reasons that are all fixable without new data:

1. **The integration cannot be run from a clean state, and the stage graph is not the real graph.** `run_all.sh` of
   module 11 stops three times when `results/integrated/` is empty, because one step reads its own previous outputs
   and another checks for a file written after it. Four upstream modules (06, 08, 09, 14) read outputs of module 11.
   The round-0 baseline is read from a referee's git-ignored scratch directory.
2. **Family membership is still not a single source of truth.** Module-level per-gene tables, the read-depth locus
   list and five figures are on older membership calls. The canonical counts are right only because module 11
   recounts. A figure drawn from a module table today would contradict the text.
3. **The locus layer is not final and its controls are incomplete.** The loci in the integrated tables come from the
   production E-value rule, not from the revised code; the negative control bounds false high-confidence loci at 45 per
   genome when 50 such loci without a gene model are reported; three assemblies are pending.
4. **Three statements claim more than the data give**: "5 is the only integer" for TSOL18 copies, the point value
   0.051 for the recall of a diverged orthologue, and p-values that came back in through the read module.

Nothing I found changes a biological conclusion of the synthesis. My recommendation: fix the items marked "before
writing" in §8 (about one to two working weeks, most of it mechanical), then write. The remaining items can be stated
limitations or done before submission.

## 2. What I ran

| # | Check | How | Result |
|---|---|---|---|
| 1 | Entry point | `bash workflow/run_all.sh --dry-run` (`scratch/dryrun.log`) | exit 0; 18 stages; inputs present for all; 3 stages without a command (00, 04, 10); driver lock detected and respected |
| 2 | Declared stage graph | cycle check on `workflow/stages.tsv`; scan of every script for `results/<module>` paths | declared graph acyclic and in execution order; real graph has undeclared feedback edges (M1) |
| 3 | Absolute paths | `grep -rnE "/home/berg\|/media/berg" workflow` | 20 lines in 10 files (round 1: 47 files, 37 scripts); executable code: 4 driver-protected shell scripts |
| 4 | Module 11, state as found | scratch copy of the repository, `bwrap` with everything outside the scratch directory read-only, `run_all.sh --skip-mapping` (`rerun1_inplace.log`) | completes in 56 s; 210 module tests pass; all outputs byte-identical except the two lint tables (a new summary file had appeared, M2) and one path string that reflects my symlinked `data/` |
| 5 | Module 11, clean state | same, `results/integrated/` emptied, tool caches kept (`rerun2`–`rerun5` logs) | **fails** at `08_key_numbers.py:968`, then `:980`, then in `12_render_response.py`; completes only after three files of a previous run are restored; then byte-identical |
| 6 | Key numbers | own code, upstream module tables (`rc1`–`rc5_*.py`) | 167 values: 166 exact, 1 denominator difference (§4) |
| 7 | Tests | default `pytest` in the scratch copy, CPU only, GPU variables unset (`pytest_default.log`) | 484 passed, 3 skipped (minimap2 not in env, pyyaml not in env, GPU gate), 58 s; no GPU process started |
| 8 | Environments | `python workflow/repo_tools/sync_envs.py --check` | 0 drift: all 8 locks equal the live environments |
| 9 | Integer copy number | joint likelihood over libraries with the authors' model (`rc4_misc.py`) | TSOL18: {4, 5}, not {5}; TSOL16: 4 (M5) |
| 10 | Activation flag | own union BH on `de_results.tsv` | 276 / 11 / 8 reproduced |
| 11 | Egg classes | re-derived from spliced-fragment counts | 12,467 of 12,467 genes classified as in the table |

I ran no GPU job, wrote nothing outside `reviews/round2/reviewer3/`, and only read `data/search/` and `data/loci/`.

## 3. Status of Reviewer 3's round-1 points

Statuses are mine, from the evidence; "nv" = the authors' evidence was read but not re-verified by me.

| point | subject | status | evidence / remark |
|---|---|---|---|
| R3-01 | nothing under version control | **not resolved** | HEAD still `d812e27`, 45 tracked files; 2,107 files / 313 MB would be added now (plan says 1,543 / 170 MB); S3-06 |
| R3-02 | entry point, paths | in part | dry run works; absolute paths 47 → 10 files; rewrite broke nothing I ran; real graph has undeclared cycles (S3-03); environment names hard-coded in 46 lines (S3-23) |
| R3-03 | environments, external tools | in part | locks = live (0 drift); proposed environment diffs not applied; minimap2 and pyyaml missing from `adhesome` |
| R3-04 | E-value vs database size (loci) | in part | bit-score rule derived carefully (10.1 bits between databases confirmed) and coded in `04_loci_next`; **not** what produced the joined loci; disclosed in F9 (S3-07) |
| R3-05 | "published thresholds" | in part | wording removed in the revised README; Methods text pending |
| R3-06 | fixed Z / DIAMOND presence | in part | the unit rule uses no E-value; the DIAMOND presence class is unchanged (S3-10) |
| R3-07 | saturation validation | in part | done on the real WBPS run: 0 of 2,099 ORFs lose an anchor, loci unchanged; stratified bound not reported; three assemblies pending (S3-09) |
| R3-08 | locus validation on real data | in part | done for WBPS and reported candidly; recall partly circular; other assemblies pending (S3-09) |
| R3-09 | negative control | in part | CPU lower bound only; GPU control owed (S3-08) |
| R3-10 | thresholds tuned on the pilot | resolved | sweep, pilot/rest split, tests; Methods sentence drafted |
| R3-11 | protected singletons, support | in part | three support rules computed side by side; the choice is open (S3-07) |
| R3-12 | unattainable q-values | resolved | withdrawn; a test guards the key table. New p-values elsewhere: S3-14 |
| R3-13 | mislabelled z-score | resolved | replaced by rank and range |
| R3-14 | depletion calls | resolved | stability table; one call kept |
| R3-15 | enrichment tests | resolved in substance | one comparison, like-for-like; "pre-specified" is not the right word and p columns remain (S3-17) |
| R3-16 | candidate tiers | resolved | withdrawn; descriptive member table |
| R3-17 | egg detection on 1–5 reads | resolved | flag withdrawn; spliced-fragment classes; smaller points in S3-16 |
| R3-18 | activation definition | resolved | one definition, 276 / 11 / 8 reproduced |
| R3-19 | mixed significance criterion | resolved | `lfcThreshold = 1` test, s-values reported |
| R3-20 | inferred pairing | in part (acceptable) | unpaired analysis primary; all six pairings shown; depositors not yet asked |
| R3-21 | host confound, host reads | resolved (nv) | host-augmented index; contrast descriptive |
| R3-22 | interaction, outliers | rejected by authors; acceptable | no claim rests on it once the flag is descriptive; say so in the limitations |
| R3-23 | InterProScan prefilter recall | in part (acceptable) | measured: 62–75 % for InterPro-only members; counts stated as lower bounds; whole-proteome run not done |
| R3-24 | topology fallback across species | **not resolved** | README corrected, nothing else (S3-11) |
| R3-25 | surface counts as ranges | in part | keys exist; wording pending |
| R3-26 | InterPro releases | resolved (nv) | check table in `manifests/` |
| R3-27 | hard-coded numbers | resolved | template lint; `SYNTHESIS.md` regenerates identically; module summaries: S3-29 |
| R3-28 | manifest order | **fix introduced a new problem** | "second run identical" holds, but a first run from a clean state fails (S3-01) |
| R3-29 | stale summaries and figures | in part | summaries corrected; per-gene tables and figures still stale (S3-04) |
| R3-30 | issue counts | resolved | |
| R3-31 | two rates in one paragraph | resolved | definitions named; test |
| R3-32 | deposit | in part | plan with sizes and checksums; nothing uploaded; plan partly stale (S3-24) |
| R3-33 | ENA spot check | resolved (nv) | |
| R3-34 | top-level documentation | **not resolved** | banners only; default tests depend on the legacy package (S3-12) |
| R3-35 | .gitignore | resolved, one gap | `results/integrated/gene_models/work/` not ignored; a module-11 input lies in an ignored path (S3-02) |
| R3-36 | tests of result-defining rules | in part | 484 tests; the family / topology / architecture classifier still has none (S3-22) |
| R3-37 | legacy GPU test | resolved | verified: default `pytest` starts no GPU work |
| R3-38 | CAFE | resolved (nv) | no CAFE call is reported |
| R3-39 | host-similarity cut-offs | **not resolved** | not started (S3-10) |
| R3-40 | 5-bit margin | resolved (nv) | superseded by the unit rule and its sweeps |
| R3-41 | analyses without a command | **not resolved** | inventory only (S3-28) |

Summary: 19 resolved, 15 in part, 5 not resolved, 1 rejected by the authors (acceptable), 1 where the fix introduced a
new problem.

## 4. Reproduced versus reported

All values are in `recomputed_vs_reported.tsv` (key, reported, recomputed, verdict, method).

| group | n | source I used | result |
|---|---|---|---|
| Family counts under the unit rule: OAF only, mixed, oncA-like only, OAF unit-bearing, oncA-like unit-bearing, union, canonical small antigens, for 9 gene sets | 63 | `results/antigen_family/family_union_genes.tsv`; gene class re-derived from the per-unit strings, not from the class column | all match (T. solium 39 / 3 / 15 → 42, 18, 57; T. multiceps 81 / 5 / 84 → 86) |
| Each gene counted once | – | uniqueness of gene ids per gene set; 356 master rows unique | holds; mixed genes are in exactly one class |
| Genes per set; OAF per 10k genes | 10 | `>` counts in the proteome FASTA files | all match (15.0–68.8; T. solium rank 4/7) |
| Adhesion-domain set sizes and rates (356, 168, 161, 136.0, 288.1, 130.3, class 42) | 7 | module-08 per-gene table plus module-10 membership, set arithmetic | all match. Module 08's own table gives 167 / 160 / 40 (stale, M2) |
| Strict architecture classes (88 / 42 / 22 / 9 / 6 / 1); host classes (111 / 196 / 49) | 8 | recount on the master; host classes also from the module-09 table | all match |
| Odds ratio | 3 | Pfam table, config, module-09 phyletic class, module-10 membership; scipy conditional MLE and exact CI | 2/223 vs 120/7438, 0.552 (0.066–2.062); variant 10/236, 2.698 (1.244–5.228): match |
| Egg RNA evidence classes, genome (32 / 231 / 623 / 9,521 / 1,910 / 150) and OAF (4 / 1 / 3 / 28 / 6 of 42); TSOL18 1,165 / 3,114, TSOL16A 1 / 0, Tso31 0 / 0 | 14 | `egg_evidence_genes.tsv`, classes re-derived with K = 5, S = 1 | all match; 32 genes at ≥ 5 in both libraries against 1.31 expected for independent lists |
| Activation-responsive 276 / 11 / 8 | 2 | own BH over gene × 6 contrasts on `pvalue_lfc1` | match; denominator 9,983 genes with a p-value, key says 9,986 |
| Gene-model evidence classes (17 / 9 / 21 / 8 / 5), support strength, source, 21 RNA-supported (16 with RNA-seq), 28 for review, 16 unresolved | 18 | recount on `model_selection.tsv` (a module-11a table; not re-derived from reads) | all match |
| Copy-number ratios: TSOL18 unit 4.5 (4.0–6.5), CDS 4.2 (3.3–8.0), TSOL16 4.1 (3.5–5.1), Tso31 1.1 (1.0–1.2); assembly at ≥ 1.5× 15.0–17.2 %; 190–236 Mb; genes 11–14 %, OAF loci 52–73 %, oncA-like 33–50 %, large orthogroups 38–46 % | 10 | per-library ratios in `results/read_based/` | all match, for the five interpretable libraries |
| "Compatible N in every library": 5 | 1 | intersection of the per-library sets | match as defined; not robust (M5) |
| Loci: 5,912 / 3,779 / 1,467 / 281 / 15 / 50 | 6 | `data/loci/tsol_wbps/tsol_wbps.loci_final.tsv` | all match |
| Locus validation: 240/249; 6.3 % (196/3108); 35.3 % of 133; 56.7 %; 73/213; 6/240; negative control 110 (50–209) / 37 (8–107) / 0 (0–45) | 7 | bench tables; own exact Poisson intervals | all match |
| Host-interface panel: GP50 25, 7–83, *H. microstoma* 41, 0/10; 8-kDa 11, 4–37, 7, 0/10; tetraspanins 38, 24–41, 47 | 11 | `panel_counts_by_species.tsv` | all match |
| Comparator stage calls: 39/64 (61 %) vs 5.0 %; 12/14 vs 22.9 %; 17/19 vs 13.2 % | 3 | `family_calls_by_revised_class.tsv` | all match |
| Data: 33 RNA-seq runs, 26 comparator runs, assembly 122.4 Mb, N50 68 kb, 11,237 sequences | 5 | manifests (33 = rows with `included = yes` of 36); genome FASTA | all match |

Not keys, but checked: `SYNTHESIS.md` and `key_numbers.tsv` regenerate identically. The new
`results/read_based/SUMMARY.md` gives 59–73 %, 41–46 % and 44–50 % where the keys give 52–73 %, 38–46 % and 33–50 %;
the first set is the three Illumina libraries, the second the five interpretable ones (M2).

Scope. Recomputation means counts, classes from stated rules, ratios, tests and intervals from tables one step
upstream of module 11. I did not re-run searches, quantification, read mapping, OrthoFinder, the unit classifier's
HMM searches or the topology tools, and I did not re-implement the topology / architecture classifier. An error inside
those steps would not have been caught.

## 5. Major concerns

### M1. Module 11 does not run from a clean state; the stage table omits real dependencies (S3-01, S3-02, S3-03)

* `08_key_numbers.py` reads `key_numbers_removed.tsv` (line 968) and `key_numbers_changes.tsv` (line 980), which the
  same script writes later; `12_render_response.py` fails because the evidence file of R3-28,
  `manifests/integration_outputs.tsv`, is written by the next step. With `results/integrated/` emptied and the tool
  caches kept, `run_all.sh` stops at each of the three in turn. The acceptance test of R3-28 ("a second run is
  byte-identical") cannot see this.
* `R0_KEYS` and the round-0 consistency table are read from `reviews/round1/reviewer3/scratch/repo/…`, which
  `.gitignore` line 178 excludes. A clone of the planned commit cannot render section 6 of the synthesis.
* Scripts of modules 06 (steps 16, 17, 19), 08 (53, outgroups/20), 09 (`screenlib.py` defaults) and 14 (step 21) read
  `results/integrated/tsol_adhesome_master.tsv`, `antigen_family_reconciliation.tsv` or the canonical count tables,
  i.e. outputs of stage 11, which depends on all of them. Module 08 reads `results/orthology` (09 depends on 08);
  modules 06 and 12 read it without declaring 09. `09_orthology/13_enrichment_prespecified.py` takes the canonical
  module-11 table "if present, else" a module-08 work table, so its result depends silently on whether module 11 has
  run. `workflow/README.md` documents 06↔10, 08↔14 and 11→14 only. From an empty `results/` the stage order cannot
  be executed; the published numbers are the fixed point of an iteration that is not written down.

*Resolve:* remove the three self-reads; move the round-0 baseline to `results/integrated/superseded_round0/`; either
break the cycles with a membership stage that runs before 06/08/09/12/13/14 (M2) or document the pass sequence and
show that a further pass changes nothing; add a test that a module reads only results of declared ancestors, and a CI
job that runs module 11 on an empty output directory.

### M2. Family membership is not a single source of truth; stale files feed figures (S3-04, S3-05)

Measured today:

| file | what it carries | canonical |
|---|---|---|
| `results/adhesome/all_species_adhesome_genes.tsv` (T. solium) | 55 genes with the OAF family label; strict 167; strict-uniform 160 | 42 (18 lose the label, 5 gain it); 168; 161 |
| `results/adhesome/summary_numbers.json`, figure data | classical CAM 89, OAF class 40, fn3 7, uncertain 88 | 88, 42, 6, 87 |
| `results/read_based/targets.tsv` (71 "OAF loci") | round-0 list | 88 round-1 OAF loci; 66 shared, 5 no longer OAF, 22 without a depth tier |
| `results/orthology/adhesion_family_summary.tsv` | interim 275-gene set | 356 |
| `results/xspecies_expression/family_vs_baseline.tsv` | "OAF_all" without the mixed genes | mixed genes included (39/64) |
| `workflow/14_host_interface/30_egg_specific_table.py` | default = withdrawn TPM rule | calibrated classes |
| "TSO45-4B" | mentioned in 78 files (incl. those that record its withdrawal); the authors count 44 tables or figure-data files and 8 code files | withdrawn label |

The synthesis lists these under "inconsistencies the integration could not remove", which is honest. The risk is
concrete: the figure plan takes Fig. 2 (main), S4, S6, S9 and S12 from these directories, and "52–73 % of OAF loci at
≥ 1.5×" in F7 describes a set of which 7 % are not members and which lacks a quarter of the members. The tree is also
still moving: a read-module summary was written four minutes after the last integration run, the synthesis says there
is none, and its ranges differ from the keys without saying that it uses three libraries instead of five.

*Resolve (before any figure is drawn):* one frozen membership table from module 10 (genes and loci, all gene sets,
with checksum), read through one loader by every module; re-run the per-gene tables and figure data of modules 08, 09,
12, 13 and 14; three tests — module tables agree with the frozen sets, every figure data file agrees with
`key_numbers.tsv` where they overlap, no figure input is older than the membership table. Then freeze `results/`.

### M3. The locus layer: rule not final, control incomplete, validation says what it cannot be used for (S3-07, S3-08, S3-09)

* The joined loci (5,912 / 3,779 / 1,467 / 281) come from the production E-value rule. The revised rule (bit-score
  anchors, support clusters) is validated on copies and gives 278 / 277 / 268 with 14 / 13 / 4 loci without a gene
  model, depending on the support rule. The synthesis says this plainly. The choice of rule must be made and written
  down now, before the other three assemblies are seen.
* Negative control: the CPU design finds 4,397 loci per genome on the forward strand where production finds 5,912, so
  it is a lower bound, as stated. Zero high-confidence false loci in 10 Mb is an upper 95 % bound of 45 per genome.
  The run reports 50 high-confidence loci without a gene model and 15 in the adhesion-domain set. Until the
  production-equivalent control on the whole reversed genome has run, loci without a gene model cannot be claimed.
* Validation on the real run is reported without embellishment: family labels confirmed for 6.3 % of clean annotated
  loci, both gene ends within 30 nt for 35.3 %, exons under 90 nt recovered 56.7 %, 34 % of loci on truth genes merged
  (57 of 73 attributed to split gene models), and on the family itself 38 of 50 found loci labelled generic fn3. The
  consequence should be drawn in the text: a locus is evidence that a domain-confirmed coding region exists at a
  position; it carries no family label, no boundaries and no count of genes. Recall (240/249) is measured on genes
  whose own proteins or close orthologues are library targets; a leave-taxon-out recall is missing.
* Saturation: 0 of 2,099, with all 509 near-boundary ORFs checked — a sound design. The sampled strata are small
  relative to their populations (125 of 17,242 in the largest); the sum of stratum bounds is about 2.5 % of ORFs with
  hits. Report that, not only the pooled zero.

### M4. Round-1 points that affect reported values and were not acted on (S3-10, S3-11)

* **Database-size-dependent presence classes (R3-06, R3-39).** "No host hit at E ≤ 1e-5: 111; remote 196; moderate 49"
  is still the per-species E-value rule; the bit-score table that would replace it exists and changes many calls in
  the large proteomes. Either adopt it or keep only the robust statement (no adhesion-domain gene with high identity
  over full length).
* **Topology fallback (R3-24).** Every cross-species strict value rests on a hydrophobicity threshold calibrated on
  *T. solium*. Run TMbed on the four remaining gene sets or report cross-species results on the topology-independent
  layer.

### M5. Integer copy number of TSOL18: "5 is the only integer that fits every library" is not supported (S3-13)

The statement is the intersection of five per-library 95 % sets. Each set uses a within-library sd of 0.20–0.22 log2
units, while the five ratios (6.47, 4.10, 3.97, 4.53, 5.67) have sd 0.31, and the module's own validation says that
the GA IIx library reads about 1.3× high in all collapsed sequence. An intersection of 95 % sets is not a 95 % set.

| analysis (TSOL18 tandem unit; H69Y read fraction) | supported N |
|---|---|
| authors' rule: intersection of per-library sets | 5 |
| same rule, CDS target instead of unit | none (their key `readcn_tsol18_cds_compatible_N_all_libraries`) |
| authors' likelihood, summed over libraries | 4 or 5 (Δ log-lik 1.2 for 4; best 5) |
| same, between-library sd | 4 or 5 (best 4) |
| same, GA IIx ratio divided by 1.3 | 4 or 5 (best 4) |
| depth only, t interval over libraries | 3.7–6.3 |
| pooled H69Y fraction 112/459 = 0.244 (0.205–0.286) | 1/4 inside; 1/5 just outside; 2/7, 2/8, 2/9 inside |

The data say four or five copies, with H69Y on one of them; they cannot choose. The model also assumes the same copy
number in the Mexican and the Peruvian genotype, which for a tandem array should be said, not assumed. TSOL16 = 4 is
stable in every variant. The summary's own §6 ("about 4–6, not an integer") is the right wording; the headline table
of the synthesis and the key should follow it.

### M6. p-values re-entered with the read module (S3-14)

`results/read_based/SUMMARY.md` and the notes give "Fisher p ≤ 4e-22" (elsewhere "≤ 2e-17") for family loci at ≥ 1.5×
against all genes, "Spearman rho 0.72–0.75, p < 1e-14" across 91 loci and per-site Fisher p-values; three result
tables carry p columns. The 71 loci lie on 62 contigs, 24 belong to multi-mapping groups in which only the group sum
is identifiable, tandem copies share one collapse, and five are no longer family members. The fractions (52–73 %
against 11–14 % of genes and 38–46 % of genes in large orthogroups) make the point without a test. Remove the
p-values, or bootstrap contigs and multi-mapping groups if an interval is wanted. `family_vs_baseline.tsv` (module 13)
and `adhesion_enrichment_prespecified.tsv` also still carry p columns.

### M7. Recall of a diverged orthologue: the uncertainty is not carried into the text (S3-15)

"Predicted recall 0.051" appears three times in the synthesis, including the summary, never with the interval that
the table holds (0.004–0.287). That interval is an inter-quartile range of a rate ratio over 20 within-genus pairs. It
omits the binomial error of the simulation (200 sequences per point), the spread of the genome-wide distance, and the
assumption that a relative rate measured at about 0.14 substitutions per site holds out to 3.4. Other rate bases in
the same table give 0.0, 0.035, 0.071 and 0.088. The medians of the pooled row and of the Tso31 row are identical to
four digits (3.361, 2.987) with n = 20 and n = 10; please check that the pooled row is what it says. The conclusion
("absence not resolvable") is right and does not need a three-digit number: write "low — about 5 % at the median rate,
below 30 % over the inter-quartile range of rates", with the assumption named.

### M8. Tests, deposit and repository are still short of the standard the paper will be held to (S3-06, S3-12, S3-22, S3-24, S3-25, S3-26)

* Nothing is committed; the commit plan is already out of date; tool caches under
  `results/integrated/gene_models/work/` would be committed.
* The rules that define the counts — family assignment, topology and architecture class, strict / permissive, phyletic
  and host classes, the egg class rule, depth ratios and integer fitting — have no unit test. Modules 01, 02, 06, 12
  and 13 have no test directory.
* Top-level README, citation file and packaging describe the 2024 pipeline. The default test collection imports the
  legacy package from `tests/conftest.py`; moving the legacy code as planned breaks it.
* Deposit: plan only. It lists 17 comparator salmon runs where 26 exist, omits the family-locus BAMs and the VCFs of
  the read analysis, and treats the cleaned genomes and the one-protein-per-gene sets as regenerable. The library must
  be uploaded before the next UniProt release.
* No single accession table; no small data set that exercises the gene-level logic.

## 6. Minor concerns

1. **Egg calibration (S3-16).** The "observed over-dispersion" (phi 1.985, upper quartile 1.997) is a moment estimate
   from two libraries and sits at its ceiling of 2; "3,404–7,047 TPM" is not an estimate. The exon-coverage null does
   not model copy number, and the family loci are collapsed 2–4.5×; only the local test protects there. The
   genomic-DNA control is 17 times shallower than the egg libraries; the random GT–AG pairs in the egg libraries are
   the real control and should be named as such. K = 5 was chosen after inspection and is depth-blind (8,081 and 25,929
   spliced fragments; TSOL18 alone is 15 % and 13 % of them).
2. **"Pre-specified" odds ratio (S3-17).** It was specified after round 1, where the same comparison had been
   computed. With two events it only says "no excess". Report counts and interval once, in the supplement; do not read
   the variant inferentially (the oncA-like group is lineage-defined like the OAF); move the 21-test table out of
   `results/orthology/`.
3. **Comparator stage calls (S3-18).** Define "oncosphere-enriched" in Methods and in the terms of the synthesis; the
   F6 sentence uses it for *E. granulosus*, for which the module allows only "expressed in activated oncospheres".
4. **Family-agnostic screen (S3-19).** Rank 1/351 is the strict-superfamily cell (56 % of the family); the largest
   family orthogroup ranks 3–4/101 in another class, the N7 unit 7/338 by one ordering, and the strictest filter
   excludes the unit. Show the table.
5. **Read depth (S3-20).** Add a k-mer estimate of genome size and of the TSOL18 unit as an assembly-free check; say
   that the block-bootstrap interval is within-genome sampling error for one pair of genotypes.
6. **Differential expression (S3-21).** State union BH, the denominator (9,983) and that s-values are reported but do
   not define the flag (s < 0.005 in any contrast: 7,077 genes).
7. **Environments and paths (S3-23).** Apply the proposed environment diffs; resolve environment names through the
   path helper; finish the driver directories after the run.
8. **Run-time table (S3-27)**: 7 of 18 stages "not measured"; module 10 has no single command.
9. **Unrecorded analyses (S3-28)** are still only inventoried.
10. **Numbers lint (S3-29).** About 13,000 unlinked tokens in module summaries is not a defect to be driven to zero.
    A proportionate standard: the manuscript and supplement text are rendered from keys and linted; module summaries
    are working notes with their headline claims registered, and a summary with none fails; no key is parsed from
    prose (10 are); the 5 "known" mismatches are fixed.
11. `integration_round2_observations.tsv` is itself partly out of date (the module-06 step-17 item has been fixed);
    several keys are still `ok` although their statements are withdrawn (listed by the integration lead).

## 7. Remaining validation gaps, and what Methods must state per stage

| stage | must be stated in Methods | gap that remains |
|---|---|---|
| 01 data | releases and retrieval dates; isoform rule; internal-stop exclusion; FCS-GX cleaning with counts | no test of `build_proteomes.py` |
| 02 library | UniProt 2026_04, query logs, clustering levels, protected sequences, self set | deposit before the next release |
| 03/07 search | MMseqs2 build and commit, parameters, two-pass rule, per-data-set saturation counts with the stratified bound | saturation check for three assemblies |
| 04 loci | anchor and member thresholds as bit scores with the E-value equivalents; chaining; support rule; that thresholds were set on a pilot slice; what a locus is and is not (no label, no boundaries) | final rule; leave-taxon-out recall; GPU negative control; benchmark on GCA_001870725.1 |
| 05 domains | Pfam 39.0, GA thresholds, clan resolution | comparison with `pfam_scan.pl` on a sample |
| 08 census | family definitions; InterProScan on candidates with measured recall; topology tools per species; fallback and its calibration; strict / permissive; stability rule for calls | classifier tests; uniform topology (R3-24) |
| 09 orthology | OrthoFinder settings; phyletic class rule; presence rule with its database-size treatment; that CAFE only nominated groups | bit-score presence class; cut-off grid |
| 10 family | unit detection profiles, reference units, floors and margin, that the floor was set at the join level; simulation model; rate extrapolation and its assumption | uncertainty of the recall prediction; one command |
| 06 expression | design formulas, six contrasts, threshold test, union BH; pooling and unknown pairing; egg classes with K and S and how they were chosen; the GT–AG null; Poisson bound only | tests for the class rule and the flag |
| 11a gene models | evidence classes, selection rule, marginal support, caveat EST library | 28 units await manual review |
| 12 reads | libraries and genotypes; baseline (678 single-copy BUSCO genes); LOWESS GC model at two scales; matched null; ranges not intervals; identity limit of mapping | joint copy-number model; k-mer check; locus list on round-1 membership; tests |
| 13 comparators | call rule, one library per stage, problem libraries | gene sets with mixed genes |
| 14 panel | family signatures, same-rule calls | default mode of the egg table |
| 11 integration | counting rule; two topologies; that every number is a key | clean-state run; frozen input bundle |

## 8. Ordered checklist

**A. Before figures and text (changes numbers, definitions or what may be claimed)**

1. Commit and tag the tree as it is (owner; S3-06). Ignore `results/integrated/gene_models/work/`.
2. Make module 11 run from an empty output directory; move the round-0 baseline out of the ignored scratch path (S3-01, S3-02).
3. Freeze membership in one table, re-run the per-gene tables of modules 08, 09, 12, 13, 14 and all figure data on it,
   add the three consistency tests, remove the withdrawn label from figure code and data; freeze `results/` (S3-04, S3-05).
4. Decide the locus anchor and support rule in writing (S3-07). Decide whether loci without a gene model are reported
   at all; if yes, the GPU negative control is a precondition (S3-08).
5. Adopt the bit-score presence class or drop the host-similarity counts; settle the cross-species topology (S3-10, S3-11).
6. Reword the three over-stated quantities: TSOL18 copies "four or five" (S3-13); recall as a range with its
   assumption (S3-15); no p-values in the read module (S3-14).

**B. When the search has finished**

7. Migrate `04_loci_next`, rewrite the driver directories' paths, re-derive loci for all four assemblies with one code
   version, re-run saturation checks and benchmarks, run the GPU negative control on the reversed and the shuffled
   genome, re-join in module 11 (S3-07, S3-08, S3-09).

**C. Before submission**

8. Document or break the stage cycles; give module 10 one command; complete run times (S3-03, S3-27).
9. Unit tests for the classifiers and class rules; frozen mini-bundle and smoke test; CI (S3-22, S3-26).
10. v2 README, CITATION.cff, data licence; legacy pipeline to a v1.0.0 tag; tests independent of `src/` (S3-12).
11. Deposit: library first; then search and loci; then gene-level tables including family BAMs, VCFs, cleaned genomes,
    proteomes and revised models; manifest regenerated at the tag; DOIs into the statements (S3-24).
12. One generated accession table for the data-availability statement and Table 1 (S3-25).
13. Script or delete the unrecorded analyses; apply the environment diffs (S3-28, S3-23).
14. Manuscript text rendered from keys and linted (S3-29).

**D. Acceptable as stated limitations**

Unknown scolex / bladder-wall pairing with the unpaired analysis primary; no interaction or outlier analysis for a flag
that is descriptive; InterProScan on candidates with counts given as lower bounds, provided cross-species statements
for promiscuous-domain families use the Pfam-only layer; single libraries per stage in comparators; one library per
genotype in the read analysis; egg libraries dominated by genomic DNA; the screen's dependence on unit level if the
whole table is shown.

## 9. What I could not check

* Anything for the three assemblies still being searched, and the search itself (GPU). For the WBPS run I read the
  validation tables and reproduced their summary numbers; I did not re-run a search, the uncapped re-search or the
  negative control.
* Read mapping, depth extraction, GC models and variant calling of module 12; I worked from its per-library tables.
* Quantification, DESeq2 fits, HISAT2 junction counting, host-augmented re-quantification; I worked from
  `de_results.tsv` and the fragment-count tables.
* The unit classifier's searches, the simulation of divergence and the phylogeny runs of module 10; OrthoFinder;
  InterProScan; the topology predictors.
* Whether the InterPro release check, the ENA spot check and the margin sweep (R3-26, R3-33, R3-40) are correct beyond
  reading their result tables.
* That accessions in the manifests resolve at ENA / NCBI (no network check).
* The gene-model evidence classes beyond a recount: I did not re-derive intron support from alignments.
* One log is missing from my scratch directory: the first default `pytest` attempt, made before I had copied `src/`
  into the scratch repository, aborted at collection with `ModuleNotFoundError: No module named 'src'` from
  `tests/conftest.py:15`; the log was overwritten by the successful run. The observation is easy to reproduce.
* The working tree changed while I worked (a module summary appeared at 11:37). My comparison refers to the state
  between 11:41 and 11:46 for the module-11 re-runs and up to 12:05 for the tables.
