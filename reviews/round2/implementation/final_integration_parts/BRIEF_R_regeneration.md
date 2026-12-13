# Brief R - regeneration operator: last loose ends, then the two-pass regeneration + verify, strict checks

Read first: `COMMON_RULES.md` (this directory; binding, ALL addenda). Then `workflow/REGENERATE.md` (complete),
`REPORT_A2.md` (complete: what is merged, what waits for the in-place run, checker rows that "need action now"),
`REPORT_C2.md` (sections "For A2", 11, 12), `REPORT_D.md` (regeneration rows, open questions 5-6),
`REPORT_B.md` (module-14 panel steps not re-run; run.json freeze stamps), `regenerate_steps_additions_C.tsv`,
`regenerate_steps_additions_D.tsv`, `reviews/round2/implementation/team_reproducibility.md` sections 5 and 9.

You are the only agent allowed to run `workflow/regenerate_all.sh --execute` and to write `results/` in place this
wave. Two other agents work in SCRATCH only (F: synthesis template in a scratch copy; E: round-2 response in new
files `workflow/11_integration/13_render_keyed_docs.py`, `keyed_docs/`, `reviews/round2/response_*`): do not edit
their new files; they do not edit yours. The lead will swap F's final synthesis template in after you finish, so do
not restructure `workflow/11_integration/synthesis_template.md` - make only the minimal key-name fixes it needs to render and
lint.

## Your ownership
Everything needed to make the regeneration pass: `workflow/regenerate_*`, `workflow/stages.tsv`, `workflow/REGENERATE.md`,
module-11 scripts/claims/allow-list/tests (not the new files of agent E), small fixes in the cheap re-summary steps
of modules 06, 08, 09, 10 (documents only), 12, 13, 14, 15, 17 and the gene-model chain when a step fails or a
strict check names them, `workflow/repo_tools/check_outputs_consistency.py`, `tests/v2/data/known_stale_outputs.tsv`,
`tests/v2/*` allow-lists. NOT yours: `workflow/18_figures/`, `figures/`, `tables/` (figure team; never run
`18.build_all` - pass `--skip 18.build_all` and say so), `results/loci_next`, the driver directories, `config/frozen`
(no new freeze), science (no re-tuning of any rule).

## Part 1 - loose ends before the passes (each small; verify each)
1. Merge `regenerate_steps_additions_D.tsv` (row 145 `06.31_egg_splice_selected_models`, updated rows 170, 505, 860)
   and the UPDATED `regenerate_steps_additions_C.tsv` (new steps 12.52 fit, 12.95, reordered 90/91/92; the feedback
   edge 11 -> 12 is gone: `90_r2_key_numbers.py` reads a frozen round-1 copy) into `workflow/regenerate_steps.tsv`;
   re-scan the stage graph; `tests/v2/test_stage_graph.py` green; dry run lists every step.
2. Module 11 still refers to read notes that C2 moved to `results/read_based/superseded_round1/`
   (`depth_headlines.md`, `variants_family_headlines.md`, `fig_read_variants_caption.md`): fix
   `07_consistency_checks.py`, claims C196-C213 (anchor only on `results/read_based/SUMMARY.md` and
   `r2_*_headlines.md`, or retire with a note), `response_to_reviewers.src.tsv`, the glob in
   `09_inventory_manifest.py`, and the template lines that name them. The `call` text of six TSOL18/TSOL16 rows
   changed in the read tables (`04_build_master.py` copies it): check the master carries the new text.
3. Claims C186 and C191 (module-14 egg values) must follow agent D's regenerated `results/host_interface` outputs
   (egg-specific genes 16 -> 18; replicated secreted/GPI 6 -> 7; OAF 3 -> 4 ...): re-anchor to keys read from tables.
   Add claims/keys for D's new headline numbers if A2's key import does not carry them: D wrote
   `results/expression/r2_egg_splice_key_numbers.tsv` - import it BY REFERENCE like the other module key tables
   (`key_table = expression`), collisions are errors; retire the integrated keys that state the old WBPS19-intron
   counts (TSOL18 1,165 / 3,114; class counts 4 / 1 / 3) or relabel them unmistakably as "on WBPS19 introns
   (superseded)" - one value per quantity; record old -> new in `key_numbers_changes.tsv`.
4. Module 12 (REPORT_C2 section 12): (i) rebuild `variants_family_loci.tsv`, `isolate_genotypes.tsv`,
   `psv_vs_depth.tsv` on the CURRENT oncA-like list (scripts 32/33, ~46 s; they are rebuilt today from round-1 copies
   with the old list - TsM_000348000, TsM_000381700) so that every module-12 table follows freeze 2; add the steps to
   the regeneration table if missing; report which values/keys change; (ii) the joint-likelihood variant labelled
   "four libraries (without GA IIx)" uses the Y69 counts of all five libraries: make label and definition say exactly
   that (label fix only, no re-fit), in table, keys and notes; (iii) `af_depth_compatibility.tsv` still has round-1
   integer-compatibility columns: remove them at the generating script or move the table to `superseded_round1/` if
   nothing current reads it (find readers first); (iv) script 40 would overwrite the superseded-files register if
   re-run: make it use the shared byte-stable helper or guard it. Re-run the module-12 chain and confirm the fixed
   point (two runs identical).
5. `results/antigen_family/SUMMARY.md` still has retired wording on lines A2 did not touch ("fixed" SNVs,
   "every isolate", "not an allele", possibly "single-copy" for TSOL18/TSOL16, "tandem array", "absent",
   "restricted", "specific"): bring every such sentence to the ruled wording (triage_value.md sections 6-8;
   rulings 10-12; read values from keys), keep `workflow/10_antigen_family/tests/check_summary_numbers.py` and the
   lint claims green. Do the same grep over EVERY module SUMMARY / README-level results note under `results/`
   (outside `superseded*/`): the retired list of COMMON_RULES must be gone from all current outputs; a phrase that
   appears only inside an explicit "withdrawn / not to be written" list is fine if the checker's rule allows it.
6. Consistency-checker rows that the regeneration will not clear (REPORT_A2 "need action now"): module 13's two
   tables with `TSO45-4B`, module 08's `onco_antigen_homology.tsv`, module 09's genome-wide annotation table, the
   Mexican locus tables of `results/loci_next` (phase B is writing there - do not edit; decide by reading), the three
   new rows (`results/read_based/r2_superseded_files.tsv`, the module-14 egg table). For each: is the string the name
   of a PUBLISHED record (a library protein / GenBank title - correct use, narrow documented exemption by column or
   identifier pattern) or the misused label on TsM_001089500 / its locus (fix at the generating script and
   regenerate cheaply; never by hand-editing a generated table without a logged script)? Figure-team rows
   (`figures/**`, `tables/**`) are not yours: add an explicit option to the checker (e.g. `--exclude-prefix figures/
   --exclude-prefix tables/`) for the DATA-SIDE strict pass, keep the default (everything) for the figure team's
   own later run, and list their rows in your report.

## Part 2 - the passes (in place)
`bash workflow/regenerate_all.sh --loci-allow-pending` (dry run) -> `--execute --pass 1 --loci-allow-pending --skip 18.build_all`
-> `--execute --pass 2 ...` -> `--execute --pass verify ...`. One thread, nice 10 (the driver enforces <= 2).
Module 12 step 12.12 peaks ~11 GB RSS: check `free -g`. Fix what fails at the cause (never by skipping a check or
loosening a threshold; `--skip` only for 18.build_all and for steps that are truly not cheap - say why). The verify
pass must show a FIXED POINT (0 files and 0 key values change), strict numbers lint with zero unexplained
mismatches over SYNTHESIS and every module SUMMARY, strict consistency (data side) with an EMPTY
`tests/v2/data/known_stale_outputs.tsv`, emptied allow-lists (`ALLOW` in `tests/v2/test_family_membership.py`,
`tests/v2/test_stage_graph.py`), stage-graph re-scan, accessions, deposit manifest, commit candidates.
Locus items of the two Peruvian assemblies, the four-way presence matrix and the negative control stay
`pending_phase_B` in this interim state - visibly, in keys, master and synthesis.
Then: full default `pytest` (`nice -n 10 python -B -m pytest -q -p no:cacheprovider`): every failure fixed or
explained and owned (figure-team tests under `workflow/18_figures/tests` may fail because they are mid-revision:
report, do not fix). Do NOT re-cut the smoke bundle yet (the lead does it after phase B).

## Part 3 - report
`REPORT_R.md` in this directory + final message (numbers first): loose ends done; pass timings; what failed and how it
was fixed; fixed-point proof; key count and the old -> new list of key VALUES that changed in this regeneration
relative to `db8a989` (path of `key_numbers_changes.tsv` / `key_numbers_removed.tsv` and the 20 most important rows);
strict lint / strict consistency / pytest results; rows left for the figure team; anything pending phase B; the exact
commands the lead must run after phase B for the final four-assembly state; every file changed outside
`workflow/11_integration`, `results/integrated`, `config/frozen`, `reviews/round2` with the reason.
