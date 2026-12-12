# Round 1 implementation report — team "search / loci validation + repository" (WP-G, WP-I)

Written 2026-12-12 (local, -05). Scope: every `triage_final.tsv` row with `work_package` in {WP-G, WP-I}.
Everything quoted here was re-run or opened by the team lead after the coding agents delivered it; where a
number was only reported by an agent and not re-checked, it is marked *(agent-reported)*.

All work on the locus/search code is in COPIES (`workflow/04_loci_next/`, `workflow/03_search_next/`).
Nothing under `workflow/03_search`, `workflow/04_loci`, `workflow/07_run`, `data/search`, `data/loci` was
written by this team (mtime scan at 04:17: the only files changed there since 11 Dec 22:00 are the
production operator's `07_run/validate_loci.py` 02:18, `postprocess_domains.sh` 02:20, `README.md` 02:23).
The driver (PID 1132378) was never touched and is searching `tsol_mex`. No GPU job was started. No commit.

## 0. Numbers first

Dataset: WBPS assembly (`tsol_wbps`), finished by the driver at 02:15 (4,487,312 HSPs vs c50; 27,461 vs the
self set; 5,912 production loci). All tables: `results/loci_validation/` (197 files, 13 MB).

| question | result | evidence |
|---|---|---|
| Does the revised code reproduce production when its new options are off? | yes: 5,912/5,912 loci identical (coordinates, family, flags); `high_confidence`, `hc_fail_reasons`, `adhesome_set` identical for all 5,912 (1,467 hc, 50 novel hc, 281 adhesome set) | `classes_production_equivalence_tsol_wbps.tsv`; re-checked by the lead |
| Bit score equivalent of "E <= 1e-10" | per ORF vs c50: 58.3 / 61.1 / 63.4 / 65.1 / 69.2 / 70.8 bits for ORFs of 50 / 100 / 150 / 200 / 500 / 1000 codons; vs self set 49.6–60.7 bits (10.14 bits cheaper, as the referee said); 2024 per-contig BLASTX ~78.5 bits. Per-ORF E <= 1e-10 is therefore 7.7–20 bits more permissive than the 2024 threshold (the referee's 7–9 bits holds only for long ORFs) | `thresholds_bitscore_derivation_tsol_wbps.md` (fit residual sd 0.34 bits on 4.49 M HSPs) |
| Chosen anchor | bits >= 63 (= E 1e-10 vs c50 for a 150-codon ORF), members >= 43 bits, identity >= 30 %, length >= 50 aa unchanged | same file |
| Effect on locus counts (E rule -> bit rule) | loci 5,912 -> 5,715; clean 3,779 -> 3,771; **self_only 1,717 -> 1,539 (−178, −10 %)**; repeat_like 1,930 -> 1,775; novel 2,148 -> 1,957; clean novel 287 -> 275; 285 loci disappear, 77 appear | `thresholds_effect_tsol_wbps.tsv`, `_loci.tsv` |
| Was the self-only excess a database-size artefact? | only one tenth of it. 1,481 of the 1,539 remaining self-only loci are also repeat_like: >= 63-bit hits of one repeat embedded in the T. solium TrEMBL "Talin-1" model A0ACN2YUG3. Even at >= 90 bits 973 self-only loci remain | `sweep_anchor_tsol_wbps.tsv` |
| Saturation (uncapped CPU re-search, real library) | 1,516 ORFs were re-searched by production. Of the ORFs NOT re-searched, 2,099 were re-searched fully uncapped on CPU (1,099 with hits, including ALL 509 near-boundary ORFs = 45 by count + 464 by rank; 1,000 hit-less): **0 anchor HSPs lost** under the E rule and under the 63-bit rule; 83 ORFs lost 136 weak HSPs (strongest: 70 bits at 28 % identity; 62 bits / E 2.3e-9; prefilter ranks > 4,000), 109 of them in the rank-boundary stratum; hit-less ORFs stayed hit-less (0/1,000; 95 % upper bound 0.30 %); loci re-called on the full genome with all 136 lost HSPs added: **5,912 = 5,912, no locus and no attribute changed**. Stratum-weighted conservative 95 % upper bound for the fraction of ORFs losing an anchor: 0.32 % of all non-re-searched ORFs, 2.4 % of those with hits (limited by the 125 sampled of 17,242 ORFs with 1–9 shallow hits, none of which lost anything) | `saturation_uncapped_check_tsol_wbps_ALL_RUNS_pooled.tsv`, `saturation_*uncapped_lost_hsps*.tsv`, `saturation_uncapped_loci_recheck_full_genome.tsv` |
| Recall vs gene models (249 WBPS genes with a Pfam-GA adhesion domain) | any locus 249/249; clean loci 240/249 = 96.4 % (9 misses = collagen genes whose loci are flagged low_complexity); production high-confidence loci 246/249 = 98.8 % (low complexity is excused there when the family domain is confirmed); right family strict 85.5 %, lenient 93.6 %; canonical adhesome 356 genes: 93.5 % clean (strict set 163: 89.0 %) | `bench_summary_tsol_wbps.md` |
| Exon recall | > 150 nt 93.9 %; 90–150 nt 90.8 %; **< 90 nt 56.7 % (E rule), 47.4 % (bit rule)**; first exons < 90 nt 48.3 % / 36.8 %; last exons < 90 nt 34.9 % / 27.9 % | same |
| Boundaries (133 one-to-one gene–locus pairs) | both gene ends within 30 nt: **35.3 %** (synthetic set: 85 %); 5' end within 30 nt 46 %, 3' end 72 %; splice boundaries within 30 nt ~72 % | same |
| Split / merge vs gene models | split 6/240 genes = 2.5 % (4 probably the caller); **merge 73/213 clean loci on truth genes = 34.3 %** (synthetic: 0) — 57 look like fragmented gene models (one library protein collinear across both models), 11 probably caller merges, 5 ambiguous; attribution is automatic, 2 checked by eye | `bench_merges_*`, `bench_splits_*` |
| Precision vs gene models | 92.4 % of clean loci on an annotated/partially annotated gene; 269 novel + 18 antisense-only | same |
| **Family label precision** | **6.3 %**: 196 of 3,108 annotated clean loci in Pfam-defined families sit on a gene that carries that family's Pfam domain (igsf 51/840, lectin_ctype 3/352, collagen 2/293, fn3 37/285). Same finding as the operator's `results/loci/wbps_validation.md` §4, by independent code | `bench_family_precision_*` |
| Curated oncosphere-antigen loci (71 WBPS rows of module 10) | found 50 (clean 42, production-hc 26); complete models 12/15; cDNA-supported 3/3 (1 split); one locus per curated locus in 47; family label fn3 for 38, taeniid_onco_antigen for 12; exons < 90 nt recovered 8/30; first exon of complete models 5/14 | `bench_curated_*` |
| miniprot (orthogonal) | loci on truth genes: same place 97 %, footprint reciprocal overlap >= 0.8 in 82 %; 300 sampled clean loci: miniprot aligns only 172–175, same place 56 % (hc loci 74 %; non-hc 42 %) — largely miniprot's sensitivity limit below ~40 % identity | `bench_miniprot_*` |
| Pilot contigs vs rest | recall 95.2 % vs 96.5 %; merge rate 47 % vs 33 %; both ends within 30 nt 22 % vs 36 %; novel hc loci 0 vs 50. No sign that tuning on the pilot favoured the pilot | `bench_summary_tsol_wbps.md`, `classes_confidence_tsol_wbps.tsv` |
| Anchor sweep 40 -> 110 bits (clean loci) | recall 0.964 flat to 70 bits, 0.940 at 110; clean loci 6,181 -> 1,664; novel 887 -> 59; on annotated genes 84 % -> 96 %; family precision 4.5 % -> 13.5 % | `bench_sweep_recall_precision_tsol_wbps.tsv`, `sweep_anchor_tsol_wbps.tsv` |
| Negative control (reversed 10.02 Mb, 906 contigs) | CPU lower bound (k-mer prefilter s=7.5 vs full c50 + exhaustive self set): **9 false loci (0.90 / Mb), 3 clean (0.30 / Mb), 0 high-confidence**; bit rule 63: 8 / 3 / 0. Extrapolated per genome: 110 [50–209] / 37 [8–107] / 0 [0–45]. The same reduced search on the forward contigs recovers 294/296 production loci but only 39 % of anchors, so the false counts could be up to 2.6x higher. Production-equivalent GPU control scripted, NOT run | `negctrl_summary.tsv`, `negctrl_design.md`, `workflow/03_search_next/negative_control_gpu.sh` |
| Independent support (cluster level) | 15,269 protected sequences collapse to 8,858 support clusters at 50 % id / 0.8 cov (8,679 no longer singletons). hc loci: production 1,467 (novel 50) -> bits+v0 1,453 (50) -> **bits + >= 3 support clusters (v1) 1,450 (47)** -> bits + taxon rule (v2) 1,427 (24). Adhesome set 281 -> 278 -> 277 -> 268 (novel 15 / 14 / 13 / 4). Cluster-level vote changes the family of 17 loci | `classes_confidence_tsol_wbps.{md,tsv}`, `classes_novel_hc_tsol_wbps.tsv`, `support_cluster_stats.tsv` |
| Cross-assembly (WBPS loci placed in the other three genomes; sequence-placement mode) | no locus is callable `absent` in any assembly. Mexico (same isolate): present 5,676, degraded 23, **absent 0** (95 % upper bound 0.05 %), not_assessable 213; Huancayo 5,266 / 33 / 0 / 613; Puno 5,307 / 35 / 0 / 570. 26 % of loci lie < 2 kb and 48 % < 10 kb from a contig end; 1,155 loci lack a 1-kb flank. Semi-synthetic truth test (652 real loci, 121 perturbed contigs): present 604/604, not_assessable 32/32, absent 8/12 (the 4 misses are repeat loci, never called absent by design), 0 false absent | `crossasm_README.md`, `crossasm_*_summary.tsv`, `crossasm_semisynthetic_confusion.tsv` |
| TE / repeat filter | strong TE Pfam on the translated locus 125 loci (58 clean; 46 of them on annotated gene models), in flanks 80, among supporting targets 153; multicopy (> 3 genomic copies) 2,030. Novel clean loci 287 -> 223 after TE + copy number -> 69 with an intact ORF over a Pfam domain (17 with their family's domain); novel hc 50 -> 22 (10 family-confirmed). Old `repeat_like`: 93 % also TE/multicopy; missed 301; wrongly flags 130 (29 annotated single-copy genes) | `te_filter_README.md`, `te_filter_tsol_wbps_{summary,loci}.tsv` |
| Default test collection | `pytest` at the root: 276 tests collected, legacy GPU test not collected; `tests/v2`: 132 passed, 3 skipped | `pytest.ini`, `conftest.py`, `manifests/repo_test_run.txt` |
| Commit candidates | 1,841 files / 199.7 MB at 04:45 (before the new `.gitignore`: 1,302 files / 485 MB + PredGPI as embedded repo; largest file now 9.4 MB) | `manifests/repo_commit_candidates.tsv`, `docs/COMMIT_PLAN.md` |
| Absolute paths | 133 occurrences in 115 files (referee: 47 files — the tree grew tonight) | `manifests/repo_abs_paths_inventory.tsv` |

The honest headline for WP-G: on real data the locus caller finds the genes (recall 96 %, precision vs gene
models 92 %) but it is clearly worse than the synthetic set suggested on three counts — gene boundaries
(35 % vs 85 % within 30 nt), short terminal exons (about half missed) and merges with neighbouring gene
models (34 %, mostly but not only fragmented models) — and the family label carried by a locus is wrong in
the large majority of cases (6 % confirmed). The search itself (saturation, negative control) holds up.

## 1. Status per triage id

| id | triage decision | status | what was done | evidence |
|---|---|---|---|---|
| R3-04 | round 1 | done (WBPS) | verified (`04_loci/loci_lib.py:29,111`, driver defaults); bit-score derivation from the real tables; `--anchor-mode bits` (63/43 bits) in `_next`; standardised E column; loci re-derived from COPIES of the hit tables; sweep | §2.1 |
| R3-07 | round 1 (WBPS) | done (WBPS; top-up §2.2) | tautology confirmed (`03_search/lib/search_tools.py:140,175-177`; quoted as evidence in `07_run/README.md:36`); real-run saturation statistics; uncapped CPU re-search of a stratified sample against the real c50 library | §2.2 |
| R1-31 | round 1 | done | genome-wide benchmark vs gene models (Pfam-GA genes and the 356/163 canonical adhesome genes), per family, split/merge, Pfam on translated loci, curated OAF loci | §2.3 |
| R3-10 | round 1 | done | hc sweep (E 1e-10..1e-30 x coverage 0.2..0.5 x support 1..5), pilot vs rest everywhere, tests that run `validate_loci` on the synthetic set, provenance statement for Methods (§2.5) | §2.5 |
| R3-11 | round 1 | done | support clusters; cluster-level family vote and support; three hc rules reported side by side | §2.5 |
| R3-08 | round 2 (canonical R1-31) | parts (1)–(3) done for WBPS in round 1 | exon recall by length class, boundary error, split/merge, curated loci, miniprot, pilot/non-pilot split | §2.3 |
| R3-09 | round 2 | CPU lower bound done; definitive GPU job scripted, not run | §2.4 | `negctrl_*`, `workflow/03_search_next/negative_control_gpu.sh` |
| R1-29 | round 2 | method specified, implemented and tested; WBPS placed in the 3 other genomes; reciprocal mode waits for their loci | §2.6 | `workflow/04_loci_next/CROSS_ASSEMBLY.md` |
| R1-30 | round 2 | cheaper alternative implemented and applied to WBPS; RepeatModeler2 not run | §2.7 | `te_filter_*` |
| R1-32 | round 2 | NOT implemented; the evidence for it is now quantified (family precision 6.3 %) | §6 | `bench_family_precision_*` |
| R3-37 | round 1 | done | `pytest.ini`, root `conftest.py`, `legacy` marker, double opt-in for the legacy GPU test (also inside the test file) | §3.1 |
| R3-35 | round 1 | done (no file moved or compressed) | `.gitignore` rewritten with explicit rules; candidates and ignored lists | §3.2 |
| R3-01 | owner decision | prepared, NOT committed | `manifests/search_code_manifest.tsv` (63 rows, 11 match hashes the run recorded itself, 0 mismatches), `docs/COMMIT_PLAN.md` | §3.2–3.3 |
| R3-26 | round 1 | done | all 69 InterPro accessions of the config exist in 109.0 with the same names/types; member signatures identical for 60 of 61 comparable (IPR000742 gains cd00054 in 111.0); IPR048285/IPR048286 present in 109.0 with Pfam members PF20805/PF20806 | `manifests/repo_interpro_release_check.tsv`, `repo_interpro_release_summary.md` *(agent-reported)* |
| R3-33 | round 1 | done | ENA spot check completed: 66/66 mates, first 100 k reads each, 0 mismatches, incl. the 4 runs never compared; spot counts match ENA 33/33; NCBI `.sra` md5 on disk for 32/33 (SRR14668032 not saved) | `manifests/repo_rnaseq_run_integrity.tsv`, `repo_rnaseq_ena_spotcheck_2026-12-12.tsv`, `docs/METHODS_STATEMENTS.md` *(agent-reported)* |
| R3-29 | round 1 | STAGED, not applied | banner tool written and tested on scratch copies; the two SUMMARY files and the adhesome figures were regenerated by their teams at 01:38–01:53 and still show superseded values; applying it is left to the owning teams | `workflow/repo_tools/superseded_banner.py`, `manifests/repo_superseded_banner_status.md` |
| R3-34 | round 2 | banners now, move later | banners on `README.md`, `data/README.md`, `environment.yml`, `requirements.txt`, `pyproject.toml`, `CITATION.cff`, each legacy test; `LEGACY.md` in `src/ analysis/ scripts/ notebooks/`; what the move to `legacy/2024/` would break | `docs/LEGACY.md` |
| R3-02 | round 2 | accepted cheaper alternative built; rewrite staged | `workflow/run_all.sh` + `workflow/stages.tsv` (16 stages, dry-run default), `config/paths.yml` + helpers, `Makefile`, mechanical path rewriter tested on a scratch copy | §3.4 |
| R3-03 | round 2 | index and install notes built; no env changed | `envs/` (8 envs: spec + explicit lock, all equal to the live envs), leaks with file:line, proposed yml diffs, external tools with version/commit/checksum | §3.5 |
| R3-32 | round 2 | plan written; nothing uploaded | `docs/DEPOSIT_PLAN.md`, block definitions and file manifest | §3.6 |
| R3-41 | round 2 | checklist only | list of analyses without recorded command/seed appended to `docs/METHODS_STATEMENTS.md` | — |
| R3-36 | round 2 | not in scope tonight | (tests added tonight cover `validate_loci`, the benchmarks, cross-assembly, TE filter, path helpers, entry point: `tests/v2` 32 -> 132 passed) | — |
| R3-27 | round 1, integration team | SPEC + prototype lint | 66 hard-coded result literals found (referee: >= 30), 3 of them wrong today | `spec_integration_items.md`, §4 |
| R3-28, R3-30, R3-31 | round 1, integration team | SPEC | all three confirmed against the current files | `spec_integration_items.md`, §4 |

## 2. WP-G in detail

### 2.1 Thresholds (R3-04, M3a/b)
* MMseqs2's E-value fits E = N x m_eff x 2^-bits (N = database residues, m_eff = finite-size-corrected ORF
  length). Fitted on c50 and applied to the self-set table with only N changed, the residual is <= 0.07 bits:
  the same alignment is 10.14 bits "cheaper" against the self set.
* `workflow/04_loci_next/hsp_to_loci.py`: `--anchor-mode {bits,evalue}` (default bits), `--min-bits 63`,
  `--member-min-bits 43`; loci carry `best_chain_bits`, the per-ORF/per-database E (`best_chain_evalue_db`)
  and `best_chain_evalue_std` (rescaled to the c50 search space). README wording no longer calls per-ORF
  E-values "the published thresholds"; the search space of every quoted E is stated.
* Re-derivation of WBPS loci from the kept hit tables: `workflow/04_loci_next/rerun_dataset.sh` (25 min
  incl. the 20-min anchor sweep, 1 thread, 7.2 GB peak; inputs copied to
  `data/search_validation/rerun_tsol_wbps/input/`, sha256-checked).
* One oncosphere-antigen locus changes class: L001465 (TSO45-1B fragment at a contig edge) becomes
  `self_only` because its single non-self hit is below 63 bits.
* Trade-off that must be stated in Methods: the bit rule loses short-ORF anchors (58–62 bits), which costs
  short exons (exon recall < 90 nt: 56.7 % -> 47.4 %) and gains long-ORF hits at >= 63 bits with E > 1e-10.
* Caveat: the hc columns inside `sweep_anchor_tsol_wbps.tsv` were computed before the hc definition was
  rebased on the operator's 02:18 version (no per-setting domain scan); use `sweep_hc_tsol_wbps.tsv` and
  `classes_confidence_tsol_wbps.tsv` for hc numbers.

### 2.2 Saturation on the real run (R3-07, M4)
* Run statistics (all 25 chunks): 2,488,792 ORFs, 24,126 with a hit, 2,488,645 with a full prefilter list,
  1,516 saturated (421 by number of accepted hits, 1,095 by rank only); among the 22,610 non-saturated ORFs
  with hits: max 1,492 accepted hits, deepest rank 1,999, 509 in the near-boundary band (45 by count,
  464 by rank). `saturation_stats_tsol_wbps_pass1.tsv`. The script states that "rank < 0.5 K among
  non-re-searched ORFs" is a property of the rule, not evidence.
* Method: each sampled ORF aligned against ALL 444,769 targets with the production `align` parameters through
  a constructed all-target prefilter (stronger than an uncapped ungapped prefilter). Every pass-1 row was
  reproduced byte-identically; for 10 saturated control ORFs the result equals production pass 2 row for row
  (and shows what pass 1 alone would have lost: 14,126 HSPs, 1,341 anchors).
* Result by stratum (chunks 0–18; top-up chunks 19–24 in the second file): hit-less 0/500; near-boundary by
  count 0/42 (+0/3) lost anything; near-boundary by rank 9/130 (+12/60) ORFs lost 21 (+18) weak HSPs;
  other strata 12/380 ORFs lost 17 HSPs. No lost HSP is an anchor under the E rule; weighted one-sided 95 %
  bound for the fraction of non-saturated ORFs losing an anchor 0.62 % in run 1 alone (conservative stratum-wise bound).
  The rank-boundary stratum is where losses concentrate, so it was sampled exhaustively in the top-up below.
* Cost: about 1.6 h at 2 CPU threads per 1,100 ORFs (runs 1–2), 46 min for run 3.

* **Run 3 (final dataset, finished 04:40; run by the lead with the agent's script):** 924 ORFs (274
  rank-boundary = all remaining, 150 others with hits, 500 hit-less), 0 pass-1 rows not reproduced, 45 ORFs
  lost 75 weak HSPs (70 in the rank-boundary stratum), 0 anchors under the E rule or bits >= 60 / 68 / 75
  (strongest lost HSP: 70 bits, E 2.1e-10, but 28.3 % identity over 395 aa), hit-less 0/500.
* **Pooled over the three runs** (`saturation_uncapped_check_tsol_wbps_ALL_RUNS_pooled.tsv`): near-boundary by
  count 0/45 ORFs lost anything (census); near-boundary by rank 62/464 ORFs lost 109 HSPs, none an anchor
  (census; one 62-bit HSP would be an anchor under a 60-bit rule, not under 63); other strata 21/590 ORFs
  lost 27 HSPs, none an anchor; hit-less 0/1,000 gained a hit. This meets the referee's request (1,000 with
  hits + all near-boundary + 1,000 hit-less).
* **Locus level, full genome:** production hits + all 136 lost HSPs -> the same 5,912 loci with identical
  support, family, best target, exon count and flags (`saturation_uncapped_loci_recheck_full_genome.tsv`).
* What this does and does not show: the two-pass rule lost no HSP that passes the anchor thresholds in
  2,099 ORFs, and the weak HSPs it does lose (a few hundred expected genome-wide by the stratum weights,
  almost all from ORFs whose accepted hits reach rank 1,000–2,000) change no locus. It is one assembly; the
  residual uncertainty sits in the large stratum of ORFs with few, shallow hits (125 of 17,242 sampled).

### 2.3 Locus caller vs real gene models, curated loci and miniprot (R1-31, R3-08)
Scripts: `workflow/04_loci_next/validation/` (`run_benchmarks.sh <dataset> <loci_dir> <prefix> <tag>`, about
4 min per rule). Full tables per rule in `bench_summary_tsol_wbps.md`. Points beyond §0:
* Recall against Pfam-defined genes is partly circular (the library was built from proteins with these
  domains); the curated oncosphere-antigen set is the harder test and gives 50/71 found, 12/15 complete
  models, family label `fn3` rather than `taeniid_onco_antigen` for 38 of 50.
* The 5' end is the weak side: in 40 % of one-to-one pairs the locus extends > 30 nt beyond the annotated
  start (alignment over-extension into the ORF) and short first exons are missed half the time. Loci must
  not be used to infer signal peptides or topology (supports R1-32).
* Novel clean loci (287, E rule): TE-derived 38 %, pseudogene/fragment 35 %, low evidence 11.5 %,
  unannotated gene with an intact domain 7.3 % (21 loci), antisense/misannotated strand 6.3 %,
  homology-supported without a Pfam domain 2 %.
* Not verified: merge/split fault attribution is automatic (2 merges checked by eye); the Pfam scan of
  translated loci in the benchmark covers novel loci + 500 random others (the production scan of all loci is
  in `data/loci/tsol_wbps/tsol_wbps.locus_domains.tsv`).

### 2.4 Negative control (R3-09)
* A production-equivalent search on CPU is not affordable (exhaustive ungapped prefilter ~27 GCUPS/thread:
  ~13 h at 2 threads for 10 Mb). Design (a) — production pipeline vs a 0.2 % library sample — was run and
  has no power (0 loci; forward calibration recovers 3.4 % of loci; loci do not scale linearly with the
  sample fraction). Design (c) — k-mer prefilter vs the full library + exhaustive self-set search — is the
  reported lower bound, calibrated on the forward copy of the same contigs (294/296 production loci,
  280/280 clean, 53/53 strict recovered; 39 % of anchor HSPs; identical bits/E for every shared HSP).
* The strongest false locus has 97 bits / E 5.6e-24 and is flagged low_complexity; the 3 clean false loci
  are short contig-edge hits (igsf / egf / adhesion_gpcr, tsp1); the tsp1 one (81 bits, E 1.1e-17, target
  coverage 0.31, 3 non-self targets) misses high confidence only on the E criterion (re-called by the lead:
  9 loci, 6 low-complexity, 3 clean). False/true ratio about 2.4 % of all loci,
  0.8 % of clean loci, 0 of high-confidence loci (upper bound 45 per genome).
* JOB STILL TO RUN after the driver has finished all four assemblies (about 60–70 min GPU):
  `bash workflow/03_search_next/negative_control_gpu.sh` — reversed 10.02 Mb
  (`data/search_validation/negctrl/genome/`) vs `data/search/targetdb/library_c50` and `self_set` with the
  production pipeline copy (GPU=1), output `data/search_validation/negctrl/gpu_full/`, then locus calling and
  `negctrl_summary.py`. The script refuses to start while `data/search/driver.pid` is alive or an mmseqs
  process is on the GPU. The dinucleotide-shuffled genome was built but not searched.

### 2.5 Thresholds provenance, support independence, confidence classes (R3-10, R3-11)
* The `_next` `validate_loci.py` was first copied from the 11 Dec version; the production operator changed
  the original at 02:18 (LC excused when the family domain is confirmed on the translated locus; coverage
  over all targets; novel loci additionally need no TE domain and no antisense gene; `adhesome_set`). The
  copy was rebased on that version and must reproduce production exactly with rule v0 — it does (§0).
* Support rules written side by side for every locus: v0 >= 3 non-self targets (production), v1 >= 3
  support clusters (recommended default: counts 50 %-identity clusters that include the protected
  flatworm sequences), v2 >= 2 taxon groups or >= 1 non-platyhelminth target. Of the production's 50 novel
  hc loci, v1 keeps 45 (4 fail because their 17 supporting targets are protected flatworm singletons that
  collapse to 7 clusters; 1 becomes repeat_like under the bit rule); v2 keeps 23 — all 27 lost have
  flatworm-only support (300 targets, 235 clusters). v2 removes by construction the lineage-specific
  candidates the paper is about, so it is reported, not recommended.
* The referee's concern is real but small in effect on WBPS: redundancy among flatworm targets changes
  4 of 50 novel hc loci and the family of 17 loci. The much larger problem for family assignment is the
  label inheritance documented in §0 (6 % precision), which cluster-level voting does not repair.
* hc sweep (`sweep_hc_tsol_wbps.tsv`, uses `best_tcov` as production): novel hc loci 50 / 47 / 24 at
  E 1e-20, coverage 0.3 for v0 / v1 / v2; all novel hc loci are outside the pilot contigs (pilot: 0).
* Statement for Methods (provenance, R3-10): "The `repeat_like` flag (>= 10 loci sharing a best target,
  < 20 % target coverage) and the high-confidence thresholds (E <= 1e-20, target coverage >= 0.30, >= 3
  supporting targets for unannotated loci) were chosen while inspecting a 15-contig, 5.1-Mb pilot slice of
  the WBPS assembly that is part of the genome reported; validation metrics are given separately for the
  pilot contigs and the remaining genome (Table Sx)."
* Tests: `tests/v2/test_next_{thresholds,support,e2e,bench,crossasm,te}.py`; `validate_loci` now runs
  end-to-end on the synthetic set in the test suite.

### 2.6 Cross-assembly locus correspondence (R1-29) — method and schema
Specification: `workflow/04_loci_next/CROSS_ASSEMBLY.md`; code `cross_assembly.py` (`place`, `matrix`),
semi-synthetic truth experiment `cross_assembly_semisynthetic.py`.
* Placement of every locus of assembly A in assembly B at nucleotide level (footprint + 2-kb flanks,
  minimap2 asm10) and protein level (miniprot with the locus protein / best target); synteny = both flanks
  collinear on one B contig; reciprocity when a locus table of B is given (`--loci-b`): A's locus must
  place onto B's locus and back.
* States (one per locus x assembly): `present` (subtypes reciprocal / sequence_only_no_locus_table /
  locus_in_B_not_reciprocal / multi_copy), `present_degraded` (frameshift/stop or partial placement),
  `absent` (both flanks contiguous and collinear on one B contig, no N in between, interval shorter than
  the A locus, and no placement elsewhere at nucleotide or protein level), `not_assessable` (reasons:
  `a_flank_missing`, flank repetitive, flank(s) unaligned, flanks on different B contigs / at a B contig
  end, N-gap at the site, `repeat_or_low_complexity_locus`, `mito_contig`). Only present/absent are
  biological statements.
* Schema: `<A>__vs__<B>.locus_correspondence.tsv` — locus_id, assembly_a, assembly_b, contig, start, end,
  strand, length_nt, exonic_nt, a_left_avail, a_right_avail, state, subtype, reason, synteny, n_copies,
  nucleotide placement (n, contig, start, end, strand, exon coverage, identity), protein placement (n,
  contig, start, end, qcov, identity, frameshift/stop), best B coordinates, per-flank status and
  coordinates (L/R), site_status / site_contig / site_start / site_end / site_len_b / site_n_bp /
  len_ratio_b_over_a, locus_id_b, n_loci_b, reciprocal. Wide `locus_presence_matrix.tsv`: one row per
  A locus with `state__<B>`, `reason__<B>`, `subtype__<B>`, `locus_id__<B>`. The mapping that replaces the
  planned boolean `locus_present__<ds>` of `workflow/11_integration/join_loci.py` is in the spec.
* Real numbers (bit-rule loci in brackets where re-run): §0. The same-isolate comparison gives 0 absent
  calls, so the method + assembly error rate for false absence is < 0.05 % (upper bound), and the fraction
  not assessable is 3.6 % (Mexico), 10.4 % (Huancayo), 9.6 % (Puno) of all loci but only 0.1–1.6 % of hc loci.
* Limits: reciprocal mode exercised only on synthetic and semi-synthetic data (593/594 lifted loci
  reciprocal); only 12 true deletions in the truth test (8/8 non-repeat ones called absent); needs
  `minimap2`, which is not in the `adhesome` env (pass `MINIMAP2_BIN`; proposed env diff in
  `envs/proposed/`). No real `absent` call exists to inspect by hand.

### 2.7 Repeat / transposon filter for novel loci (R1-30)
`workflow/04_loci_next/te_repeat_filter.py` + `te_pfam_domains.tsv` (TE Pfam families with strength class,
accessions looked up in Pfam 39.0). Evidence per locus: strong/weak TE Pfam on the translated locus and in
the +-2 kb flanks, TE domains/keywords among the top supporting targets, genomic copy number of the exonic
sequence (minimap2 self-alignment, >= 80 % identity over >= 50 % / 80 % of the length), intact ORF over the
Pfam domain, existing flags, and an empty `rnaseq_support` column for the expression team.
Rule: a locus may be called a novel adhesion gene only with no strong TE domain on locus / flank / targets,
copy number <= 3 (95th percentile of 600 random WBPS gene models; fails ~4.5 % of real genes) and an intact
ORF over a Pfam domain. Known weaknesses: oncosphere antigens have no Pfam signature and always fail the
domain requirement (they need `rnaseq_support`); the flank criterion also fires on real genes next to a TE
(13 annotated clean loci); copies at 80–85 % identity may be under-counted; RepeatModeler2 not run.
The 22 surviving novel high-confidence loci are listed with their evidence in `te_filter_README.md`.

### 2.8 MIGRATION note for the `_next` code
Full text: `workflow/04_loci_next/MIGRATION.md`. In short — only after the driver has finished all four
assemblies:
1. `workflow/04_loci_next/{loci_lib,hsp_to_loci,annotate_loci,validate_synth}.py` and `README.md` replace
   the files of the same name in `workflow/04_loci/`; `validate_loci.py` and `locus_domains.py` replace
   `workflow/07_run/` (the copy is already rebased on the operator's 02:18 version; `rerun_dataset.sh`
   step 3b does what `postprocess_domains.sh` does). New tools (`derive_bitscore_thresholds.py`,
   `build_support_clusters.py`, `threshold_sweep.py`, `compare_loci_runs.py`, `support_report.py`,
   `cross_assembly*.py`, `te_repeat_filter.py`, `validation/`) move with them.
2. Driver step 4 (`run_all_genomes.sh`, the `hsp_to_loci.py` call) gets `--anchor-mode bits
   --support-clusters data/search_validation/support_clusters/support_clusters.tsv.gz --db-residues
   main=268904741 --db-residues self=237604`; with `--anchor-mode evalue --output-columns legacy` the new
   code reproduces the old output byte for byte (tested on pilot, partial and full WBPS, synthetic set).
3. Loci of all four assemblies are re-derived from the kept hit tables in minutes
   (`rerun_dataset.sh <ds> <main_hits> <self_hits> <genome> <gff|none> <outdir>`); no re-search.
4. `tests/v2/test_chaining.py::test_normalise_minus_strand_and_thresholds` asserts the E rule with default
   parameters and must be given `anchor_mode="evalue"` after the swap; `tests/v2/test_next_*.py` load the
   modules by path and need their `NEXT` constant changed.
5. `workflow/11_integration/join_loci.py:102-105` recomputes high confidence with the old rule when
   `loci_final.tsv` is missing, and reads `high_confidence` only (not `adhesome_set`): write
   `<ds>.loci_final.tsv` from the rebased validation before the join.
`workflow/03_search_next/` holds validation tools only (no change to the search itself is proposed):
saturation statistics and uncapped check, negative-control scripts, and guarded copies of
`run_translated_search.sh` / `build_target_db.sh` / `lib/` (CPU default, refuses GPU while the driver lives).

## 3. WP-I in detail

### 3.1 Tests (R3-37)
The legacy GPU test checks only that an `mmseqs` binary exists (`tests/test_mmseqs_gpu.py:729-737`), not
`nvidia-smi`, so it ran on this machine whenever `pytest` did. Now: root `pytest.ini` (testpaths `tests`,
`workflow/*/tests`, `workflow/*/*/tests`; no cache provider; markers), root `conftest.py` (no bytecode;
legacy tests skipped at collection unless `ADHESOME_RUN_LEGACY=1` or named explicitly; GPU gate), the
legacy GPU test needs `ADHESOME_RUN_GPU=1` AND `ADHESOME_RUN_LEGACY_GPU=1` (gate also inside the test file),
`[tool.pytest.ini_options]` removed from `pyproject.toml`, `tests/README.md`. Proof run under a fake
`nvidia-smi` shim with `CUDA_VISIBLE_DEVICES=""`: 178 passed, 1 skipped at 02:2x; 276 tests are collected
now because other teams keep adding tests (lead re-check 04:18: 276 collected, 0 from `test_mmseqs_gpu`).

### 3.2 `.gitignore` and what a commit would include (R3-35, R3-01)
* Ignored now: `data/topology/predgpi/` (nested third-party GPL repository), `results/integrated/work/`,
  `reviews/**/scratch/`, every table > 10 MB (`results/expression/de_results.tsv`, salmon matrices, Pfam
  per-domain tables), `data/search_validation/**` except small summaries, `config/paths.local.yml`.
  Nothing was moved or compressed (module 11 still reads `de_results.tsv`).
* Un-ignored (small provenance): UniProt query/accession lists (77 files, 11 MB), `run.params`,
  `MANIFEST.tsv`, saturation tables, `versions.txt`, `timing.tsv`, `driver.log`, mito contig lists,
  locus `params.json` / `qc.tsv` / summaries, RNA-seq metadata, checksums.
* A commit would include (04:45): **1,841 files, 199.7 MB** — results 681 files / 177.5 MB, data 550 / 14.7,
  workflow 425 / 4.3, manifests 65 / 1.8, reviews 18 / 0.6, tests 25 / 0.3, envs 39 / 0.2, config 7, docs 5,
  root 9; largest file 9.4 MB; this team's share: `results/loci_validation/` ~200 files / 13 MB and
  259 small files / 0.3 MB under `data/search_validation/`
  (13 modified tracked files: `.gitignore`, `CITATION.cff`, `README.md`, `data/README.md`,
  `environment.yml`, `pyproject.toml`, `requirements.txt`, `tests/conftest.py`, five legacy tests).
  Exact list with sizes: `manifests/repo_commit_candidates.tsv` (regenerate with
  `python -B workflow/repo_tools/commit_candidates.py` right before committing; other teams are still
  writing). Ignored items and where they go: `manifests/repo_ignored_notable.tsv`. Proposed commit sequence
  (five commits + tag, owner approval required, not run): `docs/COMMIT_PLAN.md`.

### 3.3 Provenance of the running search
`manifests/search_code_manifest.tsv`: sha256/bytes/mtime of every file under `workflow/03_search`,
`04_loci`, `07_run`, `config/`, the driver's library/genome/annotation inputs, target-DB files and the
mmseqs binary. 11 rows match hashes the run recorded itself (script and tools sha256 in `versions.txt`,
genome and library sha256 in `run.params`, target-DB manifests, binary), 0 mismatches. The three locus
scripts were hashed before the driver first executed them (02:13) and were unchanged afterwards, so the
WBPS loci are pinned to exact code. Not hash-verifiable in retrospect: `run_all_genomes.sh`,
`identify_mito_contigs.py`, `lib/common.sh` (current content + mtimes that predate the run). 10 files in
`07_run`/`config` were modified after the driver started; the driver executes none of them.
`python -B workflow/repo_tools/write_search_code_manifest.py --check` (= `make manifest-check`).
The manifest was regenerated by the lead at 04:45 (66 rows: + the three new `config/paths.*` files; the only
content change since the 02:24 version is the operator's edit of `workflow/07_run/README.md`; `--check`: 0
differences; 11 run-recorded hashes match, 0 mismatch).

### 3.4 Entry point and paths (R3-02)
* `config/paths.yml` (+ `paths.README.md`, `paths.local.yml.example` with this machine's values);
  resolution: `ADHESOME_<KEY>` env var > `config/paths.local.yml` (git-ignored) > `config/paths.yml` >
  PATH for tools. Helpers `workflow/lib/adhesome_paths.py` (`--print`, `--check`) and `workflow/lib/paths.sh`.
* `workflow/stages.tsv` (16 stages incl. tonight's 08b/12/13/14 as provisional: command, env, GPU/network,
  inputs, outputs, dependencies, runtime) and `workflow/run_all.sh` (`--list`, `--dry-run` = default,
  `--stage`, `--from/--to`, `--check-tools`, `--execute`; refuses stages 03/07 while the driver lock is
  held and GPU stages without `--gpu`). `Makefile` (help, list, dry-run, test, demo, manifest-check,
  paths-check, envs-check, external-check, rewrite-dry-run, deposit-manifest). `workflow/README.md`,
  `docs/REPRODUCE.md`. Dry-run findings: `tool_minimap2` (stage 11) and `tool_samtools` (stage 14)
  unresolved in the stage env; stages 00, 04, 10 have no single command; 06 and 10 depend on each other
  at step level (documented order).
* Absolute paths: inventory `manifests/repo_abs_paths_inventory.tsv` (133 occurrences / 115 files: conda
  activation 66, tool binaries 33, documentation 30, external data 1, keep-as-record 3).
  `workflow/repo_tools/rewrite_abs_paths.py` (dry-run default) was applied to a scratch copy of the code:
  112 files / 128 lines changed, all 36 `.py` compile, all 59 `.sh` pass `bash -n`, idempotent,
  `tests/v2` 129 passed / 4 skipped before and after, only the 3 keep-as-record lines remain.
  APPLIED in the real repo: only the `_next` copies (5 files, by the lead at 04:44,
  after the last job using them had finished; two generated lines hand-corrected; `bash -n` clean;
  `tests/v2` 132 passed / 3 skipped afterwards; no `/home/berg` or `/media/berg` left in
  `workflow/03_search_next`, `workflow/04_loci_next`). Consequence: the validation scripts now take `mmseqs`
  from `MMSEQS_BIN` / `ADHESOME_TOOL_MMSEQS` / PATH; for byte-identical statistics with production set it to
  the production GPU build (the `adhesome` env has the CPU build of the same release).
  STAGED (commands in `docs/REPRODUCE.md`, groups in `manifests/repo_abs_paths_rewrite_plan.tsv`):
  113 files in other teams' modules and legacy/v2 tests at 04:47 (the number grows while the teams add
  scripts; file list `manifests/repo_abs_paths_dryrun_files.txt`, 119 files / 136 lines in total) — after the
  teams finish; 6 files in the driver's directories — `workflow/03_search/README.md`,
  `workflow/03_search/lib/common.sh`, `workflow/07_run/README.md`, `run_all_genomes.sh`,
  `run_completeness.sh`, `postprocess_domains.sh` — after the driver finishes
  (`--allow-driver-dirs`, refuses while the lock is held), then regenerate the code manifest.

### 3.5 Environments and tools outside conda (R3-03)
`envs/`: spec + explicit lock per environment for 8 environments (`adhesome`, `-quant`, `-ipr`,
`-deepsig`, `-tmbed`, `-ortho`, `-antigen`, and `adhesome-reads` added tonight), `environments.tsv`,
`README.md`; `python -B workflow/repo_tools/sync_envs.py --check`: all copies equal their module sources
and all 8 locks equal the live environments (0 drift; re-run by the lead). Leaks listed with file:line
(minimap2 in modules 10/11 and the new cross-assembly code, samtools in 10/14, aria2c in 08, BLAST+ and
MMseqs2 only as undeclared OrthoFinder dependencies, CAFE, MUSCLE/hhalign) with proposed yml diffs in
`envs/proposed/` (not applied); the `defaults` channel is in 4 spec files (only `adhesome-deepsig` pulls
packages from it). `envs/EXTERNAL_TOOLS.md` + `envs/install_external_tools.sh` (`--check` default, never
downloads): MMseqs2 GPU build 20-ae60e (binary sha256 = the production run's), InterProScan 5.78-109.0,
PredGPI commit, TMbed commit, ProtT5 revisions, Pfam 39.0, compleasm lineage md5s. Not verified: the
MMseqs2 download URL is inferred from the GitHub release; the 7-GB InterProScan tarball was not re-hashed;
ProtT5 / OrthoDB / InterPro member-database licences. Note: `install_external_tools.sh --check` exits 1
inside the `adhesome` env unless `ADHESOME_TOOL_MMSEQS` points to the GPU build (the env's own mmseqs is
the CPU build of the same release).

### 3.6 Deposit plan (R3-32)
`docs/DEPOSIT_PLAN.md`, `manifests/repo_deposit_{blocks,manifest,summary}.tsv`,
`workflow/repo_tools/deposit_manifest.py`. Measured now: library 1.27 GB (+2.35 GB optional: nr100 and
c70/c90 FASTAs), search results WBPS 0.77 GB (+0.84 GB result DBs), loci 0.73 GB, gene-level tables incl.
git-ignored module-11 inputs 0.43 GB, orthology 0.21 GB, antigen family 0.41 GB, expression 0.24 GB;
7.25 GB in total today, about 7.2 GB core / 13 GB with optional blocks once all four assemblies are
searched (their sizes are extrapolated from WBPS). Must be deposited because not re-fetchable: the
UniProt-derived library, metadata and accession lists (release 2026_04, CC BY 4.0, attribution + release
statement); because expensive: search hit tables and run records (10.4 GPU-hours per assembly); because
curated: antigen-family gene models, HMMs, alignments. Regenerable instead: Pfam scans, loci (minutes from
the hit tables), integration tables. Not to be redistributed: the PredGPI clone, InterProScan data. Draft
data- and code-availability statements: `docs/METHODS_STATEMENTS.md`.

## 4. Spec for the integration team (R3-27, R3-28, R3-30, R3-31)
Full spec with file:line, quoted lines, acceptance criteria, pseudo-diffs and tests:
`reviews/round1/implementation/spec_integration_items.md`. Module 11 was byte-identical to the referee's
snapshot when checked (nobody had started on it).
* R3-27 — lint: the prototype (`workflow/repo_tools/numbers_lint_prototype.py`, draft allow-list
  `numbers_lint_allowlist.draft.tsv`, output `manifests/repo_numbers_lint_prototype_output.tsv`) finds
  **66 hard-coded result literals** in `workflow/11_integration/synthesis_template.md` (53 numeric, 13
  number words; the referee's ~22 named ones are all included). 44 are correct today, 16 not cheaply
  checkable, **3 are wrong today** ("four are widespread": 3 are; "Two concrete weaknesses" followed by
  three bullets; "Five existing figures": the plan lists 4). 8 already have a key the template does not
  use. The lint must run inside `10_render_synthesis.py` before rendering, exit non-zero with
  line/column/literal, exempt placeholders, identifiers, file names, versions, dates and declared method
  constants through an allow-list file with a reason column, and must not grandfather p/q/z values.
* R3-28 — reproduced in a scratch copy with the referee's checksums: a stable state needs 3 runs; simply
  swapping steps 09 and 10 crashes a clean run. Working fix: split step 09 into a plan part (before
  rendering) and a manifest part (after); then a clean run and a second run give byte-identical manifests.
* R3-30 — 34 rows but 27 distinct issues, 13 resolved here (not 20); only C14 is cut mid-word at 400 chars.
* R3-31 — F1 mixes 163 strict genes (131.9 per 10k) with 155 (125.4) under the uniform topology; the
  permissive numbers have the same problem (356 vs 350), which the referee did not list; the q-value half
  is overtaken by the removal of p/q/z.
* BLOCKER noticed for that team: `results/antigen_family/family_copy_number.tsv` was rewritten at 02:30
  and no longer has the columns that steps 07 and 08 of module 11 read (inferred from code and header,
  not run).

## 5. Defects found in existing code (not fixed in place)
* `workflow/03_search/lib/search_tools.py:140,175-177` and `workflow/07_run/README.md:36`: tautological
  saturation diagnostic quoted as evidence; `results/loci/wbps_validation.md` §1 repeats it.
* `workflow/04_loci/loci_lib.py:111`: one E-value anchor rule across databases of different size.
* `workflow/04_loci/loci_lib.py` (`repeat_like`): depends on how many loci in the whole dataset share a
  best target, so it changes with threshold and dataset size; misses 301 TE/multicopy loci and flags 29
  annotated single-copy genes.
* `chains.tsv`: `segments` are sorted by genome position but `tsegments` and `frames` are in transcription
  order, so they do not pair index by index on the minus strand (`loci_lib.py:300-304` in the copy);
  nothing reads them pairwise today.
* `workflow/07_run/validate_loci.py`: TE description regex with unbounded `gag` / `DDE` (matches "hidden");
  does not affect `high_confidence` (decided from Pfam), fixed in the copy with a switch; opens the GFF as
  gzip only; writes `loci_final.tsv` into `data/loci/`; requires a self-set search directory.
* `workflow/11_integration/join_loci.py:102-105`: falls back to the old hc rule when `loci_final.tsv` is
  missing.
* The driver runs the locus scripts without `-B` and so may write `workflow/04_loci/__pycache__` itself.

## 6. For round 2
1. Family assignment (R1-32) is the main open problem of the locus stage: make the Pfam domain on the
   translated locus (or a region-aware vote) the primary family; raw per-family locus counts must not be
   reported. Do not derive topology/surface calls from loci (first exons missed half the time).
2. Decide the anchor rule for the paper (bit rule 63/43 recommended for consistency across databases; it
   costs ~9 points of short-exon recall and changes 1 oncosphere-antigen locus) and whether v1 becomes the
   default support rule; then run `rerun_dataset.sh` for all four assemblies and apply MIGRATION.
3. Remove or mask the repeat-containing self-set entry A0ACN2YUG3 (1,521 loci) rather than mopping up
   with `repeat_like`; replace `repeat_like` by the TE/copy-number filter.
4. Run `negative_control_gpu.sh` (+ the dinucleotide-shuffled control) after the driver ends; repeat the
   saturation statistics (`saturation_stats.py`) and a 1,000 + 1,000 uncapped sample for the other three
   assemblies (about 1.6 h CPU at 2 threads each).
5. Cross-assembly: reciprocal mode with the real locus tables of all four assemblies; presence matrix into
   module 11 (three-state columns instead of the boolean); add `minimap2` to the `adhesome` env.
6. Merge/split: hand-check the 11 "caller-probable" merges and 4 splits; exon-length-stratified recall for
   the other annotated assembly (Mexico GenBank models).
7. Repository: owner commit + tag (COMMIT_PLAN); apply the staged path rewrite to the other modules and,
   after the driver, to 03/07; write locus-code sha256 into `<prefix>.params.json`; physical move of the
   2024 pipeline to `legacy/2024/`; superseded banners or regeneration of module summaries (R3-29) by the
   owning teams; Zenodo upload (owner); R3-36 rule tests; R3-41 commands/seeds.

## 7. Failed, deferred, or not verified
* Not run: GPU negative control; RepeatModeler2; reciprocal cross-assembly mode on real loci; anything on
  the other three assemblies' loci (not yet produced).
* Not applied: R3-29 banners (other teams' directories); path rewrite outside the `_next` copies; any
  change to a conda environment; any commit.
* Not re-checked by the lead (agent-reported only): InterPro member-signature comparison (R3-26), the ENA
  spot-check run (R3-33), the scratch-copy test of the path rewriter, external-tool checksums, the
  hand-inspection of individual merge / not_assessable examples.
* hc columns of `sweep_anchor_tsol_wbps.tsv` and `bench_sweep_recall_precision_tsol_wbps.tsv` use the
  pre-rebase hc definition (see §2.1); clean-locus columns are unaffected.
* The semi-synthetic cross-assembly test has only 12 true deletions; "absent" sensitivity is therefore
  poorly estimated (8/8 non-repeat).
