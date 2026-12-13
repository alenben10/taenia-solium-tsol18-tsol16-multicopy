# Response to the referees, revision round 2: summary for the authors

Rendered from `workflow/11_integration/keyed_docs/response_summary_r2.src.md` by
`workflow/11_integration/13_render_keyed_docs.py`. Every count below is computed by the renderer from the rendered
point-by-point table `reviews/round2/response_to_reviewers.tsv` (never typed); every result number is a key of
`results/integrated/key_numbers.tsv`. Counts by status are also in `reviews/round2/response_status_counts.tsv`.
This is the authors' working summary, not the response letter. Binding rulings: `reviews/round2/triage/orchestrator_rulings.md`.

## 1. Scope

{{count:response_r2}} triaged points: {{count:response_r2:round=2}} raised in round 2 (S1-01 to S3-29) and
{{count:response_r2:round=1_carried_over}} carried over from round 1. Every id keeps its own row; a point merged into
another says where it is answered. Status vocabulary: `done`, `done_differently` (done in the cheaper or reduced form
the triage chose), `partly`, `not_done_ruled_out`, `writing_stage`, `figure_stage`, `limitation`, `owner_decision`,
`superseded`, `rejected`, `pending_phase_B` (locus-layer work that waits for phase B of the search;
`status_after_phase_B` gives the status to set and its condition).

## 2. Status counts

By round and referee (rows) and status (columns):

{{TABLE:crosstab:response_r2:round+reviewer:status:done|done_differently|partly|not_done_ruled_out|pending_phase_B|owner_decision|writing_stage|figure_stage|limitation|superseded|rejected}}

By triage decision:

{{TABLE:crosstab:response_r2:final_decision:status:done|done_differently|partly|not_done_ruled_out|pending_phase_B|owner_decision|writing_stage|figure_stage|limitation|superseded|rejected}}

By work package ((none) = no work package: writing, figure, owner and carried-over items):

{{TABLE:crosstab:response_r2:work_package:status:done|done_differently|partly|not_done_ruled_out|pending_phase_B|owner_decision|writing_stage|figure_stage|limitation|superseded|rejected}}

Of the {{count:response_r2:final_decision=implement_round2}} points the triage sent to implementation in round 2:
{{count:response_r2:final_decision=implement_round2,status=done}} done,
{{count:response_r2:final_decision=implement_round2,status=done_differently}} done differently,
{{count:response_r2:final_decision=implement_round2,status=partly}} partly,
{{count:response_r2:final_decision=implement_round2,status=not_done_ruled_out}} not done by ruling,
{{count:response_r2:final_decision=implement_round2,status=owner_decision}} with the owner and
{{count:response_r2:final_decision=implement_round2,status=pending_phase_B}} pending phase B.

## 3. Where the outcome differs from the referee's expectation

{{TABLE:rows:response_r2:id,reviewer,outcome_vs_referee:outcome_vs_referee!=}}

The headline results these rows imply, by key: TSOL18 copy number - {{r2read_headline_tsol18_copy_number}};
arrangement - {{r2read_headline_tsol18_arrangement}}; *T. multiceps* control - {{r2read_positive_control_tmul}}
({{r2read_headline_tmul_second_arm}}); TSA18 - {{r2read_headline_tsa18_forms}}; genome size -
{{r2read_headline_genome_size}}; *M. corti* group - {{struct_verdict_Mcorti_with_sequence}}; synteny groups with
positional OAF evidence in two genera - {{synteny_groups_OAF_in_ge2_genera_positional}} (previously
{{synteny_groups_OAF_in_ge2_genera_all_rows}} over all rows).

## 4. Points not done, and why

Not done by ruling, rejected, or left as a stated limitation:

{{TABLE:rows:response_r2:id,status,decision:status=not_done_ruled_out|rejected|limitation}}

Done only in part (what remains and who owns it):

{{TABLE:rows:response_r2:id,remaining:status=partly}}

Analyses ruled out for the whole round (orchestrator rulings 7 and 2; `triage_value.md` section 4): selection analysis
of any kind; TMbed on further species; bit-score re-thresholding of host similarity; RepeatModeler2; leave-taxon-out
recall of the locus caller and a GenBank benchmark; calibration of the divergence simulator; *E. multilocularis* reads;
a targeted search for host-interface loci; a sequon column and epitope prediction; the full structure set; new screen
rankings; scripting of unrecorded analyses (their sentences are deleted instead).

## 5. What is pending

Locus layer, phase B (`workflow/03_search_next/run_post_driver.sh`, running as the unit `adhesome-postdriver` at the
time of rendering): {{ids:response_r2:status=pending_phase_B}}. After phase B the lead edits the `status` cell of each of
these rows in the SOURCE table to the value of `status_after_phase_B` (when its condition holds), re-runs module 11
without `--loci-allow-pending` and re-renders. Keys that wait for phase B render as `pending (phase B)`.

{{TABLE:rows:response_r2:id,status_after_phase_B:status=pending_phase_B}}

Figure stage (the figure team is renumbering and rebuilding the figures; data-side state in each row):
{{ids:response_r2:status=figure_stage}}.

Writing stage (the triage guidance is carried verbatim in `remaining`): {{ids:response_r2:status=writing_stage}}.

Rows that name agent R's in-place regeneration and verify pass as the remaining step (state at rendering time):
S3-01, S3-03, S3-04, S3-05, S3-29, S2-13, R2-36.

## 6. Open owner decisions

* Commit and tag the round-2 frozen state after phase B and the final regeneration (S3-06; the only tag is
  `round1-closed`); approve the legacy relocation as a separate commit (S3-12).
* Which published record keeps the transcript name of TSO45-4 isoform B (S2-09; `REPORT_B.md` open question 1).
* Canonical small antigens: {{oaf_canonical_small_antigen__tsol_wbps}} by annotated architecture and
  {{oaf_canonical_small_antigen_excl_fragments__tsol_wbps}} without proven or probable fragments; a third value if
  completed complete proteins count (S2-04).
* Ruling 10 wording: the two halves of the copy-number sentence are different methods; the key sentence names both
  (S1-02; `ruling10_estimate_check.md`). Ruling 11 says "two libraries" per species; the read tables give
  {{r2read_headline_xsp_libraries_per_species}} (S1-05).
* Egg evidence on coding plus 3'-UTR introns (canonical class) or the conservative coding-only class, beside it in
  every table (S2-15; `REPORT_D.md` open question 4); joined model counted as one gene.
* Which residue 69 the vaccine construct carries is not established from the records (S2-02).
* Report of the *D. caninum* contamination to NCBI (S1-23); deposit upload, DOIs and the data licence (S3-24, S3-12);
  keep or drop the smoke test (S3-26); sign-off of three conservation rules chosen by the agent (S2-19).
