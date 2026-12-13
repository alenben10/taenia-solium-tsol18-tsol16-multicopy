# Brief E - closing the round: response to reviewers (round 2 + carried-over round 1) and a keyed-document renderer

Read first: `COMMON_RULES.md` (this directory; binding, ALL addenda). Then:
`reviews/round2/triage/triage_final.tsv` (114 rows = 77 round-2 points S1-01..S3-29 + 37 carried-over round-1
points; columns final_decision, work_package, priority, merged_with, guidance_for_writers_or_figures ...),
`triage_value.md`, `triage_feasibility.md`, `orchestrator_rulings.md` (BINDING), the reviewer point files under
`reviews/round2/reviewer{1,2,3}/` (the ids and what was asked), the six team reports
`reviews/round2/implementation/team_*.md` (their per-triage-id status tables) and the part reports of the final
integration in this directory (`REPORT_A1.md`, `REPORT_A2.md`, `REPORT_B.md`, `REPORT_C.md`, `REPORT_C2.md`,
`REPORT_D.md` and their side tables); round 1 for format: `reviews/round1/response_to_reviewers.tsv`,
`response_summary.md`, `response_status_counts.tsv`, `workflow/11_integration/12_render_response.py`,
`response_to_reviewers.src.tsv`, `response_summary_template.md`.

## Your ownership (new files only; another agent, R, is regenerating results in place and edits existing module-11
files - do not edit existing files under `workflow/` or `results/`)
`workflow/11_integration/13_render_keyed_docs.py` (new), `workflow/11_integration/keyed_docs/` (new directory:
registry + sources), `workflow/11_integration/tests/test_keyed_docs.py` (new), `reviews/round2/response_to_reviewers.tsv`,
`reviews/round2/response_summary.md`, `reviews/round2/response_status_counts.tsv`.

## Tasks
1. **Generic keyed-document renderer** `13_render_keyed_docs.py`: renders every document registered in
   `keyed_docs/registry.tsv` (source path, output path, kind md|tsv) by substituting `{{key_name}}` with the value
   from `results/integrated/key_numbers.tsv` (respect `ADHESOME_INTEGRATED_OUT` / the `outroot.py` convention for
   where the key table is read; outputs go to the registered path, or under `--outdir` when given). Unknown key ->
   error listing all unknown keys; a key whose status is pending (`pending_phase_B`) renders as the literal text
   `pending (phase B)`; `--check` mode renders to memory and exits non-zero if an output on disk differs; writes a
   `<output>.keys.tsv` side record (key, value, status) next to nothing in `reviews/` - put side records under
   `results/integrated/work/keyed_docs/`. Reuse the placeholder parser of `10_render_synthesis.py` /
   `12_render_response.py` if one is importable without side effects; otherwise a small own parser with tests
   (unknown key, pending key, tsv cell quoting, idempotence). Another agent will later register
   `results/integrated/WRITERS_BRIEF.md` and `FIGURE_INPUTS_HANDOVER.md` with it: keep it generic. Do not add it to
   `run_all.sh` (R is editing that file): give the lead the one-line call to add.
2. **`reviews/round2/response_to_reviewers.tsv`** - source `keyed_docs/response_to_reviewers_r2.src.tsv`, rendered by
   task 1. One row per id of `triage_final.tsv` (all 114; nothing merged away: a point merged into another keeps its
   row and says where it is answered). Columns: id, round (2 | 1_carried_over), reviewer, short_point (one line, what
   was asked), final_decision (from the triage), work_package, decision (what the editor/owner ruled, incl. the
   ruling number where a ruling applies), what_was_done (specific: analysis, tables, wording; where the result
   differed from what the referee expected, say so - e.g. S1-05/S2-05 T. multiceps second arm NOT supported by reads;
   S3-15 not an error; S1-13 undecided; S2-06 TSA18 negative; the egg evidence moved to the selected models),
   evidence (repository paths of tables/scripts; key names in `{{...}}` for every number quoted), status
   (one of: done | done_differently | partly | not_done_ruled_out | writing_stage | figure_stage | limitation |
   owner_decision | superseded | rejected | pending_phase_B), remaining (what is left and who owns it; empty if
   nothing). Status must be TRUE TO THE TREE: check the evidence file exists and says what you claim (open the
   table; recompute or re-read at least 25 of the quoted numbers); do not copy a team's "done" without looking.
   Locus-layer items (WP2-E: S3-07, S3-08, S3-09, R1-29, R1-32 and what they supersede) are `pending_phase_B` for
   the parts that wait for the Peruvian assemblies / the negative control / the migration - write their
   `what_was_done` so that the lead can flip the status after phase B by editing one cell (keep a column
   `status_after_phase_B` with the status to set and the condition).
   Figure-stage items: the figure build was reassigned to the figure team (they are renumbering and rebuilding
   figures now): status `figure_stage` with the data-side state (inputs ready? which table/key).
   Writing-stage items: carry the triage guidance verbatim in `remaining`.
3. **`reviews/round2/response_summary.md`** - source in `keyed_docs/`, rendered: counts by status x round x reviewer
   (computed by the renderer or a small step from the rendered TSV - never typed), the list of points where the
   outcome differs from the referee's expectation, the points not done and why (rulings), what is pending, the open
   owner decisions. `response_status_counts.tsv` generated from the TSV.
4. Tests green (`workflow/11_integration/tests/test_keyed_docs.py`); run the renderer against the CURRENT key table
   (if R has not yet written `results/integrated/key_numbers.tsv` in place with the 4,091-key set, use the scratch
   table of agent A2 - REPORT_A2 names its path - through the environment override) and report every key you
   reference that is missing there.
Report: counts by status; the ten rows you consider weakest (status generous relative to the evidence) with the
reason; rows whose status depends on phase B; files created; the call line for `run_all.sh`.
