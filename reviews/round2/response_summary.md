# Response to the referees, revision round 2: summary for the authors

Rendered from `workflow/11_integration/keyed_docs/response_summary_r2.src.md` by
`workflow/11_integration/13_render_keyed_docs.py`. Every count below is computed by the renderer from the rendered
point-by-point table `reviews/round2/response_to_reviewers.tsv` (never typed); every result number is a key of
`results/integrated/key_numbers.tsv`. Counts by status are also in `reviews/round2/response_status_counts.tsv`.
This is the authors' working summary, not the response letter. Binding rulings: `reviews/round2/triage/orchestrator_rulings.md`.

## 1. Scope

114 triaged points: 77 raised in round 2 (S1-01 to S3-29) and
37 carried over from round 1. Every id keeps its own row; a point merged into
another says where it is answered. Status vocabulary: `done`, `done_differently` (done in the cheaper or reduced form
the triage chose), `partly`, `not_done_ruled_out`, `writing_stage`, `figure_stage`, `limitation`, `owner_decision`,
`superseded`, `rejected`, `pending_phase_B` (locus-layer work that waits for phase B of the search;
`status_after_phase_B` gives the status to set and its condition).

## 2. Status counts

By round and referee (rows) and status (columns):

| round / reviewer | done | done_differently | partly | not_done_ruled_out | pending_phase_B | owner_decision | writing_stage | figure_stage | limitation | superseded | rejected | total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 / R1 | 17 | 1 | 3 | 0 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 28 |
| 2 / R2 | 8 | 0 | 0 | 0 | 0 | 0 | 10 | 2 | 0 | 0 | 0 | 20 |
| 2 / R3 | 8 | 3 | 10 | 0 | 3 | 1 | 3 | 0 | 0 | 1 | 0 | 29 |
| 1_carried_over / R1 | 0 | 0 | 0 | 0 | 2 | 0 | 1 | 0 | 1 | 5 | 1 | 10 |
| 1_carried_over / R2 | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 4 | 2 | 6 | 1 | 15 |
| 1_carried_over / R3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 | 0 | 12 |
| all | 33 | 4 | 13 | 1 | 5 | 1 | 22 | 6 | 3 | 24 | 2 | 114 |

By triage decision:

| final_decision | done | done_differently | partly | not_done_ruled_out | pending_phase_B | owner_decision | writing_stage | figure_stage | limitation | superseded | rejected | total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| implement_round2 | 33 | 4 | 13 | 1 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 56 |
| writing_stage | 0 | 0 | 0 | 0 | 0 | 0 | 22 | 0 | 0 | 0 | 0 | 22 |
| figure_stage | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 | 0 | 0 | 0 | 6 |
| owner_decision | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 1 |
| superseded | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 24 | 0 | 24 |
| limitation | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 3 |
| reject | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 2 |
| all | 33 | 4 | 13 | 1 | 5 | 1 | 22 | 6 | 3 | 24 | 2 | 114 |

By work package ((none) = no work package: writing, figure, owner and carried-over items):

| work_package | done | done_differently | partly | not_done_ruled_out | pending_phase_B | owner_decision | writing_stage | figure_stage | limitation | superseded | rejected | total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| WP2-B | 13 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 15 |
| (none) | 0 | 0 | 0 | 0 | 0 | 1 | 22 | 6 | 3 | 24 | 2 | 58 |
| WP2-A | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9 |
| WP2-C | 4 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 6 |
| WP2-F | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 |
| WP2-D | 3 | 1 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 14 |
| WP2-E | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 5 |
| all | 33 | 4 | 13 | 1 | 5 | 1 | 22 | 6 | 3 | 24 | 2 | 114 |

Of the 56 points the triage sent to implementation in round 2:
33 done,
4 done differently,
13 partly,
1 not done by ruling,
0 with the owner and
5 pending phase B.

## 3. Where the outcome differs from the referee's expectation

| id | reviewer | outcome_vs_referee |
|---|---|---|
| S1-01 | R1 | The referee's two 'inverted flank-unit junctions' are the two ends of ONE short spacer between two partial unit ends facing each other; the compatible arrangement is two inverted arms, not one array. |
| S1-02 | R1 | The referee's 4-5 is confirmed by the joint estimate, but the mapping-free 25-mer estimate alone supports {5-7} ({4-7} without GA IIx), so ruling 10 requires both statements together. |
| S1-03 | R1 | The k-mer spectrum gives a genome larger than read depth implies (245-253 Mb against the depth-implied range); both are reported (ruling 13). |
| S1-04 | R1 | The TSA18 test is NEGATIVE: only one of the two published TSA18 forms is in the reads of the sequenced T. saginata isolate, so the hypothesis that isolate surveys mistook copies for alleles is not supported for that case (ruling 12). New: a TSO45-3A/5A-type copy is read-supported (14-44 % in four libraries), which round 1 had said was in no read. |
| S1-05 | R1 | Referees expected the T. multiceps two-arm palindrome to be real; reads of the assembled isolate support ONE arm only, and about 5.3-6.0 (long reads) array units against 9.7 (two arms) assembled. |
| S1-08 | R1 | Two clauses of the ruled wording did not hold and were corrected: Taenia counts are constant only for floors 25-35 bits (at most 2 genes lost per proteome at higher floors), and H. taeniaeformis ranges 25-38. |
| S1-11 | R1 | Two details of the ruled wording were wrong and corrected: the best six-frame hit is 11.1 bits (not 'above 11'), and only 3 of the six M. corti genes lie on scaffolds without anchors. |
| S1-12 | R1 | No stable clade contains EG95 or EM95 (0 splits): 'EG95-type genes in Taenia', expected by the round-1 triage, is not a result. |
| S1-13 | R1 | Inconclusive for the M. corti question: the M. corti units lie between the two calibration distributions; membership tables unchanged. |
| S1-15 | R1 | The triage wording fails under the root-level reference: the Echinococcus / Hydatigera excess holds only against Taeniidae-level orthogroups. |
| S1-17 | R1 | No haplotig inflation by the rule set beforehand, but the verdict is close to its threshold (about a quarter of OAF loci at half depth). |
| S2-01 | R2 | The egg-library denominator is 0/122 + 0/12 fragments under the canonical rule (the referee counted more fragments under another rule). |
| S2-06 | R2 | TSA18 result is negative (the two published forms are not copies within the sequenced isolate); the referees' expectation that the T. multiceps palindrome is real is not supported (S1-05). |
| S2-15 | R2 | The egg evidence moved to the selected gene models: the TSOL18 headline counts change and the strong spliced class holds 6 annotated OAF models on coding + UTR introns (5 on coding introns only; TSOL18 included, the joined pair TsM_000085200 / TsM_000120000 is one gene), more than the triage expected; TSOL16A becomes spliced_replicated through a 3'-UTR intron. |
| S2-18 | R2 | Two literature details of the referee were corrected on reading the sources (TSOL45-1A protection in Flisser 2004; control group size in Mayta 2007). |
| S3-09 | R3 | Mexico loses fixed-rule anchors where WBPS loses none (mostly low-complexity collagen-like ORFs); the cause is not established (team_locus_layer.md section 7). |
| S3-15 | R3 | The suspected error in the pooled row is not an error. |

The headline results these rows imply, by key: TSOL18 copy number - 4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone gives 5-7 (4-7 without the GC-biased GA IIx library);
arrangement - units joined head to tail (HT junctions 5.29 per haploid genome, Peru PE); not one array with one flank (unit-to-flank junction 1.91, flank 2.31); two partial unit ends face each other across a ~326-bp spacer; compatible model: two inverted arms of head-to-tail units with a flank at each outer end (50/52 and 53/54 observables); arm sizes and order unresolved; *T. multiceps* control - accepted_as_passed_with_caveat (orchestrator ruling 11, 2026-12-13)
(second (inverted) arm of the assembly not supported by reads); TSA18 - one of the two published TSA18 forms in the reads of the sequenced isolate (form-B fraction of fragment-sites 0.008 and 0.008; form-B-specific 25-mers 0.0 (0.0-0.0) and 0.0 (0.0-0.0) copies); genome size -
245-253 Mb (21-mer spectrum, complete Peruvian run) beside 190-236 Mb (read depth, five libraries) and 122.4 Mb assembled; no single size is claimed; *M. corti* group - undecided by sequence and by predicted structure; synteny groups with
positional OAF evidence in two genera - 2 (previously
3 over all rows).

## 4. Points not done, and why

Not done by ruling, rejected, or left as a stated limitation:

| id | status | decision |
|---|---|---|
| R1-19 | limitation | Limitation (adjudicated): no selection analysis, one Discussion sentence (ruling 7); merged S1-24, R2-45. |
| R1-30 | rejected | Rejected (both agree), merged S3-08: no separate classification of TE-captured fragments; loci without a gene model are given only as an upper bound, after the round-1 filter and subject to the negative control (S3-08). |
| R2-06 | limitation | Limitation (adjudicated), superseded by S2-03: the model grading with cross-contig evidence answers the FnIII-less gene case; what remains is stated as a limitation of the gene complement. |
| R2-44 | not_done_ruled_out | Implement (adjudicated: cheap; superseded by S1-13 for the residue item). Ruled out: no sequon column and no epitope prediction (triage_value section 4; triage guidance S2-19). |
| R2-45 | limitation | Limitation, merged S1-24 and R1-19 (ruling 7). |
| R2-49 | rejected | Rejected (both agree; merged S2-16): no targeted search for host-interface loci in the assemblies (triage_value section 4). |

Done only in part (what remains and who owns it):

| id | remaining |
|---|---|
| S1-07 | Transposon classes are not available (no RepeatMasker; RepeatModeler2 excluded by ruling 7): the excess stays 'unannotated or repeat sequence'. Writers: published sizes (Aguilar-Diaz et al. 2006; Tsai et al. 2013, values quoted from the referee and not yet checked against the papers), the alternative-explanations paragraph and the Limitations sentence (triage guidance S1-07). |
| S1-14 | Untested: the T. saginata and T. asiatica models (public RNA-seq exists and was not downloaded) and models without expression. One T. multiceps model is verified only under a rule added after the tables were first inspected. Writers: 'linked by architecture' only for T. multiceps and E. multilocularis; otherwise the triage wording ('unverified; adjacent genes in arrays may be fused by annotation'). |
| S1-23 | Owner: report the contamination to NCBI (list prepared). Writers: 'the D. caninum row of the absence table is after removal of the T. multiceps contigs', citing the table. |
| S3-01 | Agent R / lead: one green run_all.sh into an EMPTY output directory (make integration-clean) on the final state, after phase B; until then Methods may not say 'regenerated by one command' (triage guidance S3-01). |
| S3-04 | Agent R: in-place regeneration on freeze 2 and the strict consistency pass with an EMPTY known-stale list (data side); figure-team rows of the checker stay with the figure team. No figure is drawn before the three consistency tests pass (triage guidance S3-04). |
| S3-05 | Agent R: verify pass with the strict lint over SYNTHESIS and every module SUMMARY. Lead / owner: tag of the frozen state after phase B (only tag today: round1-closed). Writers and the figure team work only from the tagged state. |
| S3-12 | Owner: approve and run the legacy relocation as a separate commit; authors, affiliations, DOIs, data licence (team_reproducibility.md section 10). |
| S3-22 | Not done: a simulated 2-copy / 4-copy locus test of the module-12 copy-number model (no test file exists under workflow/12_reads). Owner of module 12 / lead. |
| S3-23 | Lead after phase B: machine paths in results/loci_next/search_params_check.tsv (strip or document as an exception); path rewrite in workflow/03_search and workflow/07_run (applied with the migration), add minimap2 and pyyaml to env adhesome, sync_envs.py --check (team_reproducibility.md section 10, item 2). |
| S3-24 | Lead: regenerate the manifest at the tagged final state (after phase B: the Peruvian searches and loci were 'pending' rows). Owner: upload (UniProt library first), DOIs; the data-availability statement is written when DOIs exist (triage guidance S3-24). |
| S3-27 | Module-10 run_all.sh missing (owner of module 10 / lead). Timings table manifests/regeneration_timings.tsv is written by agent R's real run (not on disk at rendering time). Writers: supplementary table of wall time, threads, peak memory and hardware per stage (triage guidance S3-27). |
| S3-28 | Lead after phase B: apply the two driver-directory patches (s328_03, s328_07). Writers: the listed analyses are not quoted (triage guidance S3-28). |
| S3-29 | Writers: manuscript and supplement text rendered from key_numbers.tsv and linted (triage guidance S3-29). Agent R: strict lint clean on the final state. |

Analyses ruled out for the whole round (orchestrator rulings 7 and 2; `triage_value.md` section 4): selection analysis
of any kind; TMbed on further species; bit-score re-thresholding of host similarity; RepeatModeler2; leave-taxon-out
recall of the locus caller and a GenBank benchmark; calibration of the divergence simulator; *E. multilocularis* reads;
a targeted search for host-interface loci; a sequon column and epitope prediction; the full structure set; new screen
rankings; scripting of unrecorded analyses (their sentences are deleted instead).

## 5. What is pending

Locus layer, phase B (`workflow/03_search_next/run_post_driver.sh`, running as the unit `adhesome-postdriver` at the
time of rendering): S3-07, S3-08, S3-09, R1-29, R1-32. After phase B the lead edits the `status` cell of each of
these rows in the SOURCE table to the value of `status_after_phase_B` (when its condition holds), re-runs module 11
without `--loci-allow-pending` and re-renders. Keys that wait for phase B render as `pending (phase B)`.

| id | status_after_phase_B |
|---|---|
| S3-07 | done - when `results/loci_next/assembly_summary.tsv` has the four fixed-rule rows, `data/loci_next/<ds>/RULE.json` says code_matches_fixed_rule for all four, and module 11 was re-run WITHOUT --loci-allow-pending, and the migration was APPLIED (STEPS=migrate MIGRATE=apply ...; ruling 14) with the staged test patches green; otherwise partly (migration not applied: the committed code is not the code that produced the loci). |
| S3-08 | done - when `results/loci_next/negctrl/negctrl_summary.tsv` exists and a reader has checked that it shows no false loci of the domain-confirmed class (the gated keys then carry requires_negctrl_review); partly - if the control shows false loci of that class (then no statement about loci without a gene model). |
| S3-09 | done - when `results/loci_next/assembly_summary.tsv` has the four fixed-rule rows, `data/loci_next/<ds>/RULE.json` says code_matches_fixed_rule for all four, and module 11 was re-run WITHOUT --loci-allow-pending and `results/loci_next/saturation/saturation_production_stats.tsv` has rows for all four assemblies (leave-taxon-out recall and the GenBank benchmark stay ruled out: say so in the cell). |
| R1-29 | done - when `results/loci_next/crossasm/tsol_wbps.locus_presence_matrix.tsv` has the four-way columns from phase B and module 11 was re-run without --loci-allow-pending (the four states are reported as a supplementary placement table only). |
| R1-32 | done - when `results/loci_next/assembly_summary.tsv` has the four fixed-rule rows, `data/loci_next/<ds>/RULE.json` says code_matches_fixed_rule for all four, and module 11 was re-run WITHOUT --loci-allow-pending. |

Figure stage (the figure team is renumbering and rebuilding the figures; data-side state in each row):
S2-13, S2-14, R2-33, R2-34, R2-36, R2-37.

Writing stage (the triage guidance is carried verbatim in `remaining`): S1-06, S1-21, S1-22, S1-24, S1-25, S1-26, S1-27, S2-02, S2-07, S2-08, S2-10, S2-11, S2-12, S2-15, S2-16, S2-17, S2-20, S3-16, S3-19, S3-21, R1-37, R2-20.

Rows that name agent R's in-place regeneration and verify pass as the remaining step (state at rendering time):
S3-01, S3-03, S3-04, S3-05, S3-29, S2-13, R2-36.

## 6. Open owner decisions

* Commit and tag the round-2 frozen state after phase B and the final regeneration (S3-06; the only tag is
  `round1-closed`); approve the legacy relocation as a separate commit (S3-12).
* Which published record keeps the transcript name of TSO45-4 isoform B (S2-09; `REPORT_B.md` open question 1).
* Canonical small antigens: 33 by annotated architecture and
  29 without proven or probable fragments; a third value if
  completed complete proteins count (S2-04).
* Ruling 10 wording: the two halves of the copy-number sentence are different methods; the key sentence names both
  (S1-02; `ruling10_estimate_check.md`). Ruling 11 says "two libraries" per species; the read tables give
  T. saginata 2 short-read runs; T. asiatica 2 short-read runs; T. multiceps 1 short-read run + 3 PacBio runs of the assembled isolate (two data types) (S1-05).
* Egg evidence on coding plus 3'-UTR introns (canonical class) or the conservative coding-only class, beside it in
  every table (S2-15; `REPORT_D.md` open question 4); joined model counted as one gene.
* Which residue 69 the vaccine construct carries is not established from the records (S2-02).
* Report of the *D. caninum* contamination to NCBI (S1-23); deposit upload, DOIs and the data licence (S3-24, S3-12);
  keep or drop the smoke test (S3-26); sign-off of three conservation rules chosen by the agent (S2-19).
