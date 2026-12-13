# Brief L - repair the empty-control crash of phase B, relaunch it, carry it through migration; report the control

Read first: `COMMON_RULES.md` (this directory) - but for THIS brief you ARE the agent allowed to edit
`workflow/04_loci_next/**`, `workflow/03_search_next/**`, `tests/v2/test_next_*`, and to (re)launch the unit
`adhesome-postdriver`; the migration step itself (not you by hand) edits `workflow/03_search`, `04_loci`, `07_run`.
Still forbidden: git writes, GPU use by hand, edits under `workflow/18_figures`, `figures/`, `tables/`,
`workflow/11_integration`, `results/integrated`. Budget is tight: narrow fixes, one verification each, no polish.
Then read: `reviews/round2/implementation/team_locus_layer.md` sections 4 and 7, the header of
`workflow/03_search_next/run_post_driver.sh`, `workflow/04_loci_next/FIXED_RULE.md` (how the two earlier AMENDMENTS
of the fixed rule were recorded), `rule_manifest.py`, `rederive_fixed_rule.sh`, `rerun_dataset.sh`, `negctrl_fixed_rule.sh`.

## State (verified by the lead at 11:00)
Production search ended cleanly 07:00. Phase B (`adhesome-postdriver`) passed `gate` and `rederive` (tsol_hua,
tsol_pun) and FAILED 08:37 in `negctrl` (rc 22). GPU searches of both controls are complete and verified (`.done`,
sha256 OK): reversed `negctrl_rev` 1,494 + 93 HSPs -> loci done, rule identity 32/32; dinucleotide-shuffled
`negctrl_dsh` 29 (c50) + 125 (self) HSPs -> `hsp_to_loci`: "154 HSPs -> 0 chains -> 0 loci" (no anchor) and wrote a
1-byte `negctrl_dsh.loci.tsv` WITHOUT a header; `locus_domains.py` line 108 then died with `EmptyDataError`. So the
shuffled control legitimately has ZERO loci and the code cannot represent an empty result.

## Tasks
1. Fix the `_next` code path properly: `hsp_to_loci.py` writes schema-correct, header-only tables when there are no
   chains / no loci; EVERY script downstream of locus calling in `rerun_dataset.sh` / `rederive_fixed_rule.sh` /
   `negctrl_fixed_rule.sh` / `negctrl_r2_summary.py` (both the E-value sensitivity mode and the bits/fixed-rule mode:
   domains, classes, locus Pfam scan, module-10 units, family, TE prep/run/filter, export, RULE.json, summary rows,
   sensitivity tables) accepts zero loci and writes schema-correct empty outputs (same columns as a non-empty run).
   An empty RESULT must stay distinguishable from a FAILED step (a missing/truncated input must still fail).
   Unit tests in `tests/v2` (new file `test_next_empty_loci.py`): (a) empty hit table, (b) HSPs but no anchor -
   through the real script chain as far as it runs without external tools, asserting header-only schema-correct outputs.
2. Keep the rule identity check intact: the edit changes sha256 of rule files, so record it as an AMENDMENT of the
   fixed rule exactly as the two earlier ones were (FIXED_RULE.md / fixed_rule.json / rule_manifest), with the
   evidence that it cannot change any non-empty result: re-run `negctrl_rev` (107 s) and show its outputs
   byte-identical before/after; and make sure `code_matches_fixed_rule` stays true for the four assemblies' existing
   `RULE.json` by the mechanism the earlier amendments used (do NOT re-derive the four assemblies unless that
   mechanism requires it - then say so and do it through the script, detached). The migration staging
   (`migration_staging/STAGING_MANIFEST.tsv`, base sha256 sums; staged copies of the files you edit) must be updated
   consistently, or step `migrate` will refuse (exit 52).
3. Relaunch phase B detached; it resumes from markers and must NOT re-run the completed GPU searches:
   `systemd-run --user --unit=adhesome-postdriver2 --working-directory=<repo> -E PATH="$PATH" -E HOME="$HOME" -p Nice=10 -p StandardOutput=append:<repo>/data/search_validation/post_driver_unit.log -p StandardError=append:<same> -E STEPS="negctrl rederive crossasm" -- bash workflow/03_search_next/run_post_driver.sh`
   (run `systemctl --user reset-failed adhesome-postdriver` first if you reuse the name). Poll with long sleeps via
   an until-loop; verify critically: negative-control summary, four `assembly_summary.tsv` rows, RULE.json
   `code_matches_fixed_rule`, positive controls, the four presence matrices (only the four states).
4. Migration (ruling 14) and final tables - ONLY after the file
   `reviews/round2/implementation/final_integration_parts/LEAD_OK_FOR_MIGRATE` exists (the lead is finishing in-place
   edits in module 11; the migration runs the real test suite and rolls back on any regression - wait for the file,
   polling every 2 minutes, up to 60 min; if it never appears, stop and report):
   `STEPS="migrate final" MIGRATE=apply ALLOW_LEGACY_TEST_PATCH=1 ALLOW_E2E_RETARGET=1 bash workflow/03_search_next/run_post_driver.sh`
   as a detached unit `adhesome-postdriver-migrate` (same systemd-run form with -E for each variable). Afterwards:
   `tests/v2` green (or every failure explained), `python -B workflow/repo_tools/write_search_code_manifest.py`
   (+ `--check`), backup tarball path, what was changed. If it rolls back: report the regression, do not force.
   Known issue to fix BEFORE migrate (do not touch module 11 - only report if still present):
   `results/loci_next/search_params_check.tsv` contains machine-absolute paths (guard test
   `tests/v2/test_repo_paths.py`; an exception row exists in `manifests/repo_abs_paths_exceptions.tsv`) - relativise
   them at the writer (`search_params_check.py`) if trivial.
5. Report the control result for the paper (write `results/loci_next/negctrl/` via the scripts, numbers from the
   tables): searched length of each control (Mb), HSPs, loci per class (all / clean / high-confidence /
   domain-confirmed / domain-confirmed set), false loci per Mb with an exact one-sided 95 % Poisson upper bound per
   class and control, and scaled to the 122.4-Mb genome; and the consequence for the sentence about high-confidence
   domain-confirmed loci without a gene model (22 in WBPS: 10 Pfam-route, 12 unit-route).

Final message (short, numbers first) + `REPORT_L.md` here: diagnosis confirmed; files changed; amendment record;
byte-identity evidence; control counts and bounds; four-assembly summary rows (loci / clean / high-confidence /
domain-confirmed set / without gene model); four-way presence states; migration result (applied or rolled back,
tests); anything not done with the exact remaining commands.
