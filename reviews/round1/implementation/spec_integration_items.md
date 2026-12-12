# Implementation spec: integration items R3-27, R3-28, R3-30, R3-31 (WP-I, module 11)

Written 2026-12-12 for the integration team. This is a spec, not the implementation. I changed nothing under
`workflow/11_integration/`, `results/` or any module directory. New files from this investigation:

- `workflow/repo_tools/numbers_lint_prototype.py`: the prototype lint. It is read-only and stand-alone.
- `workflow/repo_tools/numbers_lint_allowlist.draft.tsv`: first-draft allow-list, 30 rows.
- `manifests/repo_numbers_lint_prototype_output.tsv`: output of the prototype on the current template, 66 rows.
- this file.

Sources read: rows R3-27/28/30/31 of `reviews/round1/reviewer3/points.tsv`, §M12 and rows 1–3 and 18 of the §2 table
of `reviews/round1/reviewer3/review.md`, the triage rows in `reviews/round1/triage/triage_final.tsv`, WP-I in
`reviews/round1/triage/triage_feasibility.md`, and the referee's `scratch/rerun_clean.log` and `scratch/rerun_second.log`.
For interactions I also read §6 of `reviews/round1/implementation/team_scope_stats.md`, which lists the M7 schema changes.

**State of module 11 at the time of writing.** Every file in `workflow/11_integration/` is byte-identical to the
referee's snapshot in `reviews/round1/reviewer3/scratch/repo/workflow/11_integration/` (checked with `cmp`). The
same holds for every top-level file in `results/integrated/`. No other team had changed module 11 when I checked
(2026-12-12 ~04:00). The mtimes are:

| file | mtime (−0500) |
|---|---|
| `run_all.sh` | 2026-12-11 21:55:06 |
| `07_consistency_checks.py` | 2026-12-11 21:59:40 |
| `08_key_numbers.py` | 2026-12-11 22:00:02 |
| `09_inventory_manifest.py` | 2026-12-11 21:49:41 |
| `10_render_synthesis.py` | 2026-12-11 22:00:02 |
| `synthesis_template.md` | 2026-12-11 22:00:02 (sha256 `2d295406…6806c0`) |
| `README.md` | 2026-12-11 21:54:57 |

Upstream inputs of module 11 **have** changed tonight, and this matters for every item (§5):
`results/antigen_family/family_copy_number.tsv` was rewritten at 02:30 and has lost the columns
`subfamily` / `genome_core_loci_*` that `08_key_numbers.py:106-126` and `07_consistency_checks.py:222-226` read. The
stats team (M7) has also removed z/p/q from `results/adhesome/comparative_stats.tsv`. All line numbers below are
current as of the mtimes above. Re-check them with `grep -n` before editing, because other teams will edit these files
tonight.

---

## R3-27: numbers hard-coded in `synthesis_template.md`; add a numbers lint

### (a) Verification: confirmed

- `synthesis_template.md:2`: `Do not edit SYNTHESIS.md by hand: every number comes from results/integrated/key_numbers.tsv. -->`
- `synthesis_template.md:7`: `result below is marked **pending**. All numbers are taken from `results/integrated/key_numbers.tsv`, which records`
- `10_render_synthesis.py:6`: `Every number in the synthesis therefore comes from key_numbers.tsv or from a generated table; ...`
- The renderer only substitutes placeholders (`10_render_synthesis.py:117`:
  `out = re.sub(r"\{\{([^}]+)\}\}", sub, txt)`). It fails on unknown keys (`:118-119`). Nothing checks literals.

I ran the prototype with the draft allow-list on the current template
(`manifests/repo_numbers_lint_prototype_output.tsv`). It finds **66 offending literals: 53 numeric (45 single
numbers, 7 ranges, 1 ratio) and 13 number words**. Exit code 1.

- The referee said "at least 30" and named about 22 (points.tsv R3-27 and review §M12). The prototype finds all of
  them: 297, 22, 37, 457, 7,896/7,896, 56–86 %, 10–20, 151, 434, 1–119, 130–434, 8 kb, 9, "two of the 14", 13,
  8 and 4, ~29 %, 126 aa, 0.15 vs 82, ~1.5 %, 2.5× and 196.
- The referee's line numbers (26, 37, 57, 80, 112, 155, 202, 213, 230-231, 261-262, 300-305, 416) still match.

Checked against current tables, **3 of the 66 literals are wrong today**, not just unprotected:

1. `:267` "four are widespread". Of the 8 non-OAF Tier-2 genes, 4 fail C4, but only 3 have
   `phyletic_class_robust == widespread`. TsM_001172100 is `flatworm_specific` (`results/integrated/candidate_tiers.tsv`).
2. `:297` "Two concrete weaknesses of the canonical rule" is followed by three bullets (`:298`, `:300`, `:304`).
3. `:409` "Five existing figures must be regenerated". `results/integrated/figure_table_plan.tsv` has 4 rows whose
   status starts with `REGENERATE` (Fig. 2, S4, S6, S9).

Of the other literals, 44 rows are correct today (the referee checked nine of them), 16 I could not check cheaply,
and 3 are layout or editorial (see the table in (f)).

**The template is not the only route by which hard-coded numbers reach SYNTHESIS.md.** Generated tables carry
literal text too, and the template lint cannot see it:

- `09_inventory_manifest.py:22` (`T. solium 55`), `:32` (`OAF 34, classical CAM 91`), `:35` (`(163)`) and `:38`
  (`275-gene`) are rendered into §10 via `{{TABLE:figures}}`.
- `07_consistency_checks.py:63` (`canonical 34`), `:65` (`457`), `:131-135` (`1-119`, `130-434`, `8 kb`), `:167`
  (`0.15 vs 82`) and `:228` (`exactly one T. multiceps protein`) are rendered into §9 via `{{TABLE:consistency}}`.
- `04_build_master.py:315,318` (`2 stool-derived egg libraries, ~1.5 % parasite reads`) is a column of the master table.

These are in scope for a follow-up (§5 I-6), not for this lint.

### (b) Required behaviour after the fix (acceptance criteria)

A1. `10_render_synthesis.py` runs the lint on `synthesis_template.md` **before** substituting anything. On any finding
    it writes nothing (no `SYNTHESIS.md`, no `old_vs_new.tsv`), prints one line per finding to stderr in the form
    `synthesis_template.md:<line>:<col>: <kind>: '<literal>'  …context…`, and exits non-zero (exit code 3, kept
    distinct from the missing-key failure).
A2. With the migrated template and the reviewed allow-list (`workflow/11_integration/numbers_lint_allowlist.tsv`), the
    lint reports 0 findings, and `run_all.sh` completes.
A3. Adding any result-bearing literal to the template makes `run_all.sh` fail at step 10. Examples: the sentence
    "We found 17 genes.", "two of the 14" or "about 2.5×". `set -e` then also stops the manifest step (R3-28).
A4. The allow-list cannot grandfather a result:
    - its `class` column is a closed vocabulary with no `result` class;
    - every pattern must match context (each match must contain a letter or one of `§ ≤ ≥ < > = '`), so a bare-number
      pattern such as `0\.051` is rejected with exit code 2;
    - an allow-list row that matches nothing is an error (`--strict-allowlist` in the prototype).
    p/q/z values are not allow-listable at all (no class for statistics). After M7 lands, the statistic-symbol check
    (`--forbid-stat-symbols` in the prototype) is switched on by default (§5 I-1).
A5. The pytest test `workflow/11_integration/tests/test_numbers_lint.py` runs the same lint on the real template and on
    synthetic cases (d). It is collected by the default `pytest` / `make test` through `pytest.ini`
    `testpaths = workflow/*/tests`. There is no `.github/` CI in this repository, so "CI" means `make test`.
A6. The lint is deterministic and needs only the template and the allow-list. It does not read `key_numbers.tsv`, so it
    also runs in a fresh clone without results.

### (c) Lint specification

**Unit of scanning:** the raw template, line by line, with 1-based line and column numbers in the output.

**What counts as a number.** Each finding is reported with a `kind`, as in the prototype:

| kind | definition | examples from the template |
|---|---|---|
| `digit` | a digit run, with optional thousands separators (`1,066,030`), decimals or multi-dot (`1.2.5`), scientific notation (`1e-5`), a sign, an approximation or comparison prefix (`~ ≈ < > ≤ ≥`) and a unit suffix (`%`, `×`, `x`, `-fold`) | `297`, `~29 %`, `2.5×`, `> 1`, `0.15` |
| `range` | NUM–NUM, NUM-NUM, NUM—NUM, NUM to NUM | `56–86 %`, `1–119`, `10–20`, `8 to 24` |
| `ratio` | NUM/NUM[/NUM…] | `7,896/7,896`, `90/70/50 %` |
| `word` | written-out cardinals and multiplicatives: one…twenty, thirty…ninety, hundred, thousand, dozen, twice, half, twofold…tenfold (case-insensitive, whole word) | "Two of the 14", "three TSO45-type genes", "Five existing figures" |
| `code_number` | an inline code span whose whole content is a number (`` `0.051` ``) | none today |
| `stat_symbol` (opt-in until M7 lands, then default) | `p =`, `q =`, `z =`, `p <`, `BH q`, `\|z\|` in prose | `:122` `BH q =`, `:124` `z =` |
| `stat_key` (same switch) | a placeholder whose key names a p/q/z statistic (`_z_`, `z_tsol`, `bh_q`, `_q`, `_p`, `mwu`, `pvalue`, `fisher_p`) | `:102` `{{adhesome_z_tsol__strict}}`, `:122` `{{oaf_mwu_bh_q}}`, `:124` `{{oaf_z_tsol}}` |

A number glued to a unit with no space (`13x`, `8kb`, `151aa`, `10k`, `2Mb`, `18kDa`) is a `digit`. It is not an
identifier.

**Built-in exemptions.** These are syntax, so they live in code, not in the allow-list:

1. Renderer placeholders `{{name}}` and `{{TABLE:id}}`, using exactly the renderer's regex `\{\{([^}]+)\}\}`. Import
   one shared constant so the lint and the renderer cannot drift.
2. Inline code spans `` `…` `` (file names, column names such as `cds_maps_to__<ds>`), apart from `code_number` above.
   Fenced code blocks are also exempt; the template has none.
3. URLs (`https?://…`, `ftp://…`) and Markdown link targets `](…)`.
4. Markdown heading numbers (`## 3. Findings`, `### F1.`) and ordered-list markers at line start (`1. **The adhesome…`).
5. Identifiers: a digit run glued, with no space and no hyphen, to a letter or underscore, plus its dotted version
   suffix. Examples: `TsM_000390400`, `PF20805`, `GCA_001870725.1`, `PRJNA170813`, `WBPS19`, `TSOL18`, `OAF18`,
   `metazoa_odb12`, `log2`, `N50`, `F5`, `C05`, `2026_04`, `11_integration`, `10_render_synthesis.py`. File names
   and paths are covered by this rule or by rule 2. Gene, PF/IPR and accession identifiers always contain a letter
   glued to digits.
6. HTML comments are **not** exempt. They are copied into SYNTHESIS.md, and lines 1–2 pass anyway because they only
   contain identifiers.

Tables are scanned like prose: every cell counts, including the hand-written tables at `:127-142`, `:175-180` and
`:313-326`. Generated tables are not in the template, so they are out of scope (see (a)).

**Allow-list.** The integration team should own a single reviewed file,
`workflow/11_integration/numbers_lint_allowlist.tsv`, starting from `workflow/repo_tools/numbers_lint_allowlist.draft.tsv`.

- Format: TSV with header `id  class  pattern  reason`.
- `class` takes one of these values: `identifier`, `software_version`, `database_release`, `date`, `section_ref`,
  `method_threshold`, `method_parameter`, `unit`, `study_design`, `legacy_parameter`, `structural_word`.
- `pattern` is a Python regex searched in the raw line. A literal is exempt only if its whole span lies inside one
  match, so each pattern carries its context (`E ≤ 1e-5`, `Pfam 39.0`, `§9`, `2024 draft`), never a bare value.
- `reason` must be non-empty.
- Any change to this file needs code review, like code. Its diff is the audit trail of what is "not a result".

Decision rule for reviewers: a number is **result-bearing**, and must be a key, if it is derived from data or pipeline
output and could change when an input, a rule or a membership changes. This covers counts, lengths, coordinates,
percentages, fold changes, numbers of sets, figures to regenerate, and anything read off a table. The following are
**not** result-bearing and are allow-listable with a reason:

- protocol constants fixed in config or code: thresholds and clustering identities;
- software and database versions;
- years of the historical documents;
- section, figure and tier names;
- units ("per 10k");
- the study-design choice of four *T. solium* assemblies;
- quoted parameters of the 2024 scripts.

**Inline pragmas: not supported (decision).**

- A pragma sits next to the number. Whoever adds the number also adds the exemption, without a second reviewer seeing
  a separate diff.
- HTML-comment pragmas would be copied into SYNTHESIS.md.
- The two cases where a pragma seemed useful are wrapped lines: the `DeepSig`/`1.2.5` wrap at `:46-47` and the
  `Module`/`10` wrap at `:382-383`. Rewrapping is the right fix for both. The draft allow-list covers them temporarily
  with rows A08 and A03, and their reasons say "rewrap, then delete this row".

**Where the lint runs:**

1. Inside `10_render_synthesis.py`, as the first step of `main()` (before `K = tsv(...)` at `:101`).
2. As pytest `workflow/11_integration/tests/test_numbers_lint.py`, on the real template and allow-list, plus synthetic cases.
3. Recommended addition: after rendering, a second pass on the rendered `SYNTHESIS.md` that only runs the
   `stat_symbol` check (§5 I-1). Some key **values** embed `p = …` (`enrich_lineage__*`, `08_key_numbers.py:229`), and
   only the rendered text shows them.

### (d) Minimal change (pseudo-diff, not applied)

The prototype's functions `load_allowlist()` and `lint()` can be moved almost verbatim into a module
`workflow/11_integration/numbers_lint.py`. Keep `_NUM`, `NUMBER`, `WORD`, `UNIT_TOKEN`, `STAT`, `STAT_KEY` and
`CLASSES`; drop the CLI. Then:

```diff
# workflow/11_integration/10_render_synthesis.py
+from numbers_lint import PLACEHOLDER_RX, lint_file      # PLACEHOLDER_RX = r"\{\{([^}]+)\}\}" shared with sub()
+ALLOW = Path(__file__).with_name("numbers_lint_allowlist.tsv")
 def main():
+    problems = lint_file(TEMPLATE, ALLOW, forbid_stats=True)   # True once M7 has removed p/q/z (§5 I-1)
+    if problems:
+        for f in problems: print(f.format(), file=sys.stderr)
+        raise SystemExit(3)
     K = tsv(OUT / "key_numbers.tsv", dtype=str, keep_default_na=False)
 ...
-    out = re.sub(r"\{\{([^}]+)\}\}", sub, txt)
+    out = re.sub(PLACEHOLDER_RX, sub, txt)
```

Next, add the new keys in `08_key_numbers.py`, one `K(...)` call each, following the existing naming scheme:

- snake_case names;
- `__<qualifier>` for a species, category or variant (as in `oaf_members__tsol_wbps` and `strict_class__lectin`);
- `source_file` always given.

The proposed names and sources are in the table in (f). Some of them need a small upstream change:

- 03 must persist the 7,896/7,896 regression result to a table. Today it only goes to stderr
  (`rerun_clean.log:102`: `regression: 7896/7896 unchanged genes reproduce module 08 exactly`).
- 07 should expose C15, C16 and C27 as structured columns, or 08 should recompute them from the same inputs.

Replace each literal in the template with its placeholder. Delete or rewrite the editorial items `:297`, `:378`
and `:409`. Also remove the literal from the key definition text at `08_key_numbers.py:118`
(`"curated TSOL18 protein length (aa); WBPS19 model 151 aa"`), and compute `n_species_orthology` at
`08_key_numbers.py:45` (`K("n_species_orthology", 14, ...)`) from `orthofinder_qc_overall.tsv` instead of the literal 14.

### (e) Tests to add (`workflow/11_integration/tests/test_numbers_lint.py`)

| test | input | expected |
|---|---|---|
| `test_template_is_clean` | real template and real allow-list | 0 findings |
| `test_placeholders_exempt` | `"{{a}} genes and {{TABLE:tier1}}"` | 0 findings |
| `test_identifiers_exempt` | `TsM_000390400 PF20805 GCA_001870725.1 WBPS19 metazoa_odb12 log2 F2 C05 2026_04` | 0 |
| `test_paths_code_urls_exempt` | `` `results/x_2.tsv` `` and `https://x.org/a/123` and `[t](results/x_2.tsv)` | 0 |
| `test_heading_and_list_numbers_exempt` | `## 3. Findings` / `1. **Claim**` | 0 |
| `test_digit_kinds` | `13x larger, 8kb away, 2.5× smaller, -0.26, 1e-5, ~29 % over 126 aa` | `13x`, `8`, `2.5×`, `-0.26`, `1e-5`, `~29 %`, `126` (7 findings; kind `digit`) |
| `test_range_ratio` | `56–86 %`, `7,896/7,896`, `8 to 24` | 3 findings: kinds `range`, `ratio`, `range` |
| `test_number_words` | `Two of the 14` | `Two` (word), `14` (digit) |
| `test_code_number` | `` `0.051` `` | 1 finding, kind `code_number` |
| `test_allowlist_exempts_in_context_only` | allow `\bE ≤ 1e-5\b`; text `E ≤ 1e-5 and 1e-5` | 1 finding (the second `1e-5`) |
| `test_allowlist_rejects_bare_number` | allow row `0\.051` | exit 2 / `ValueError` |
| `test_allowlist_rejects_result_class` | class `result` | exit 2 |
| `test_unused_allowlist_row_fails` | row that matches nothing | exit 2 |
| `test_stat_symbols` (after M7) | `BH q = {{oaf_mwu_bh_q}}`, `z = {{x}}` | 4 findings (`stat_symbol` ×2, `stat_key` ×2) |
| `test_renderer_refuses_on_literal` | tmp template `"We found 17 genes."`, monkeypatched `TEMPLATE`/`OUT` | `SystemExit(3)`; no `SYNTHESIS.md` written |
| `test_rendered_has_no_stat_values` (after M7) | rendered `SYNTHESIS.md` | no `p =`/`q =`/`z =` outside generated tables |

The synthetic file `/tmp/.../scratchpad/intspec/selftest/t.md` (scratch) already reproduces the expected outputs of
rows 2–9 with the prototype.

### (f) Migration list: all 66 findings of the prototype run

Columns:

- `line:col` and `literal` are the prototype's own fields, copied from `manifests/repo_numbers_lint_prototype_output.tsv`.
- The proposed key follows the existing scheme.
- "Correct today?" was checked against `results/integrated/*.tsv` (22:00 snapshot) or the named source. "not checked"
  means I did not check it cheaply.

Of the 66 rows:

- 44 are correct today.
- 16 are not checked.
- 3 are wrong today (rows 41, 46, 65).
- 3 are layout or editorial: row 15 belongs to the sentence of rows 13–14, row 29 shares the key of row 28, and
  row 64 is a stale completion estimate to delete.

Eight literals already have a key that the template simply does not use: rows 6, 24, 25, 38, 53, 54, 57 and 60
(`n_species_orthology`, `oaf_members__tsol_wbps`, `rnaseq_runs__egg` twice, `candidates_Tier1`,
`draft2024_library_size`, `draft2024_filtered_hsps`, `tsol18_curated_length`). Row 57 is "130-aa" at `:349`, while
`:202` already uses `{{tsol18_curated_length}}`.

| # | line:col | literal | kind | fragment | proposed key / action | source for 08_key_numbers.py | correct today? |
|---|---|---|---|---|---|---|---|
| 1 | 26:69 | `297` | digit | …}} genes; NCBI FCS-GX removed 297 contaminant sequences, mostly… | fcs_removed_seqs__tsol_mex | manifests/data_fcs_summary.tsv: n_exclude (tsol_mex); "mostly pig" = by_contaminant Sus scrofa 259/297 → also key fcs_removed_seqs_pig__tsol_mex | yes (297; pig 259) |
| 2 | 30:69 | `6` | digit | …}} one-protein-per-gene sets: 6 other Taeniidae, *Hymenolepis… | n_gene_sets__taeniidae_other | len(intlib.TAEN) − 1 | yes (6) |
| 3 | 36:107 | `22` | digit | …ords, Pfam 39.0 signatures of 22… | library_route_b_families | manifests/library_summary.md ("signatures of 22 adhesion-related families") or count of b_route=yes in manifests/library_family_table.tsv | yes (22; config now has 31 rows, so do not count config) |
| 4 | 37:24 | `37` | digit | …adhesion families, and 37 curated positive controls. It… | library_positive_controls | manifests/library_summary.md row "C: positive controls" | yes (37) |
| 5 | 57:97 | `457` | digit | …ted family seeds than against 457 generic FnIII… | oaf_negative_set_size | module-10 generic-FnIII negative set (results/antigen_family/fig_specificity_data.tsv or the seed/negative FASTA; module-10 team to name the file) | not checked (also hard-coded in 07 C03 resolution) |
| 6 | 62:75 | `14` | digit | …). OrthoFinder 3.2 was run on 14 species… | n_species_orthology | exists; but 08_key_numbers.py:45 hard-codes 14 → compute from results/orthology/orthofinder_qc_overall.tsv ("Number of species") | yes (14), but the key itself is a literal in 08 |
| 7 | 71:32 | `21` | digit | …cyst activation time course: 21 runs;… | rnaseq_runs_by_study__CastanedaCarpio2025_activation | manifests/rnaseq_samples.tsv (included==yes) grouped by `study` | yes (21) |
| 8 | 72:47 | `9` | digit | …ular / racemose bladder wall: 9 runs;… | rnaseq_runs_by_study__Orrego2024_cysttypes | same | yes (9) |
| 9 | 73:24 | `1` | digit | …- Chinese cysticercus: 1 run.… | rnaseq_runs_by_study__Wang2021_methylome | same | yes (1) |
| 10 | 80:94 | `7,896/7,896` | ratio | …reproduced module 08 exactly (7,896/7,896).… | adhesome_regression_unchanged_genes (value "7896/7896") | 03_recompute_adhesome.py prints it to stderr only (rerun_clean.log:102); 03 must write it to a table (e.g. adhesome_counts_canonical.tsv or work/regression.tsv) for 08 to read | yes (7896/7896) |
| 11 | 102:51 | `11` | digit | …. solium* z-score against the 11 other flatworm sets is {{adhe… | n_gene_sets__flatworm_other_than_tsol | len(TAEN)+len(OTHERFLAT)−1; sentence is removed anyway by M7 (z-score) | yes (11) |
| 12 | 103:104 | `2.5×` | digit | …the taeniid adhesome is about 2.5× smaller.… | adhesome_fold_hosts_vs_taeniid__strict_uniform | 2**(−log2_taeniid_vs_hosts), comparative_stats_canonical.tsv strict ALL_ADHESOME, 1 decimal | yes (2^1.35 = 2.5) |
| 13 | 109:31 | `two` | word | …but a slightly different set (two OAF genes gain a signal pepti… | oaf_sp_gained_curated | master: OAF members with surface_candidate==no and surface_candidate_effective==yes | yes (2) |
| 14 | 109:94 | `two` | word | …but a slightly different set (two OAF genes gain a signal pepti… | oaf_sp_lost_curated | master: OAF members surface_candidate==yes and surface_candidate_effective!=yes | yes (2; they become 'unknown', not 'no') |
| 15 | 109:103 | `one` | word | …he curated model and two lose one; item C05 in §9).… | (same sentence; rewrite "and {{oaf_sp_lost_curated}} lose it") | — | — |
| 16 | 112:48 | `56–86 %` | range | …ness differs between species (56–86 % among flatworms), so differen… | proteome_complete_pct_range__flatworms | results/adhesome/proteome_completeness.tsv busco_C over TAEN+OTHERFLAT (+tsol_gb?) — state which sets | yes (56.10–86.16 → 56–86) |
| 17 | 121:65 | `7` | digit | …niidae}} per 10k genes in the 7 taeniid sets and {{oaf_rate_r… | n_gene_sets__taeniidae | len(TAEN) | yes (7) |
| 18 | 155:61 | `10–20` | range | …OL16B are not assembled), and 10–20 loci per assembly lie at cont… | oaf_contig_edge_loci_range | results/antigen_family/family_copy_number.tsv genome_loci_partial_contig_edge over the 4 T. solium assemblies (min–max) | not checked (schema changed tonight) |
| 19 | 169:86 | `7` | digit | …i* are equally low. *Caveat*: 7 vs 5 gene sets, and the… | n_gene_sets__taeniidae | len(TAEN) | yes (7) |
| 20 | 169:91 | `5` | digit | …e equally low. *Caveat*: 7 vs 5 gene sets, and the… | n_gene_sets__otherflat | len(OTHERFLAT) | yes (5) |
| 21 | 183:32 | `two` | word | …etectable host homologue. The two exceptions, {{oaf_moderate_wi… | oaf_with_host_hit_n | count of genes in oaf_moderate_with_host_hit | yes (2) |
| 22 | 201:84 | `3` | digit | …ced reads support the curated 3-exon,… | tsol18_curated_exons | results/antigen_family/family_loci.tsv n_exons of TSOL18 curated row | not checked |
| 23 | 202:45 | `151` | digit | …ed_length}}-aa model, not the 151-aa WBPS model.… | tsol18_wbps_model_length | WBPS19 protein length of TsM_000390400 (data/proteomes or master protein_length); also remove "WBPS19 model 151 aa" from the definition text at 08_key_numbers.py:118 | not checked (also in key definition) |
| 24 | 204:8 | `34` | digit | …Of the 34 OAF members, {{oaf_egg_eviden… | oaf_members__tsol_wbps | exists | yes (34) |
| 25 | 212:7 | `two` | word | …- The two egg libraries are made from 2… | rnaseq_runs__egg | exists | yes (2) |
| 26 | 212:39 | `2` | digit | …o egg libraries are made from 2 stool-derived eggs each, with… | egg_library_input_eggs | manifests/rnaseq_samples.tsv sample_title / library_prep of the egg runs (or a curated metadata column) | not checked |
| 27 | 212:71 | `~1.5 %` | digit | …stool-derived eggs each, with ~1.5 % parasite reads, and the repli… | egg_parasite_read_pct | results/expression/qc_summary.tsv (egg runs, parasite-mapping fraction) — the expression team must name the column | not checked (also in 04_build_master.py:315) |
| 28 | 213:20 | `0.15` | digit | …disagree (TSOL16 0.15 vs 82 exon-RPM).… | tsol16_egg_exon_rpm (value "0.15 / 82") | results/antigen_family/family_loci.tsv rpm_exon_egg_rep1/rep2 of the TSOL16 locus | yes per 07 C16 text (also hard-coded at 07:167) |
| 29 | 213:28 | `82` | digit | …disagree (TSOL16 0.15 vs 82 exon-RPM).… | (same key) | — | — |
| 30 | 230:35 | `434` | digit | …18: GenBank TSMEX_007196 is a 434-aa fusion model whose residue… | tsmex_007196_length | crosswalk validation (01_validate_crosswalk.py) or GenBank protein length | not checked (also hard-coded at 07:131-135) |
| 31 | 230:70 | `1–119` | range | …a fusion model whose residues 1–119 are identical to TSOL18 (exon… | tsmex_007196_tsol18_span | 01_validate_crosswalk.py alignment of TSMEX_007196 vs TsM_000390400 | not checked |
| 32 | 230:107 | `1–2` | range | …re identical to TSOL18 (exons 1–2 of… | tsmex_007196_tsol18_exons | same | not checked |
| 33 | 231:35 | `130–434` | range | …000390400) and whose residues 130–434 are identical to TsM_00095540… | tsmex_007196_downstream_span | same, vs TsM_000955400 | not checked |
| 34 | 231:75 | `8` | digit | …e identical to TsM_000955400, 8 kb downstream on the same con… | tsmex_007196_downstream_distance_kb | WBPS GFF distance TsM_000390400–TsM_000955400 | not checked |
| 35 | 261:77 | `three` | word | …antigens TSOL18, TSOL16A and three TSO45-type genes, plus 9 unch… | candidates_Tier1_named__TSO45 | candidate_tiers.tsv Tier1 named_antigen startswith TSO45 | yes (3) |
| 36 | 261:106 | `9` | digit | …three TSO45-type genes, plus 9 uncharacterised… | candidates_Tier1_uncharacterised | Tier1 with empty named_antigen | yes (9) |
| 37 | 262:17 | `Two` | word | …OAF paralogues. Two of the 14 (TsM_000794200, TsM… | candidates_Tier1_probable_pseudogene | Tier1 caveats contains "probable pseudogene" | yes (2) |
| 38 | 262:28 | `14` | digit | …OAF paralogues. Two of the 14 (TsM_000794200, TsM_000819700… | candidates_Tier1 | exists | yes (14) |
| 39 | 265:72 | `Three` | word | …, fail exactly one criterion. Three are cestode-specific secreted… | candidates_Tier2_nonOAF__cestode_secreted | candidate_tiers.tsv Tier2, oaf_status!=OAF_member, phyletic cestode_specific & class secreted_with_adhesion_module | yes (3) |
| 40 | 266:51 | `one` | word | …strict architecture classes, one is a taeniid-specific collage… | candidates_Tier2_nonOAF__taeniid_intracellular | same, failed C2_surface | yes (1) |
| 41 | 267:1 | `four` | word | …four are widespread.… | candidates_Tier2_nonOAF__failed_C4 | same, failed_criteria == C4_lineage | NO: 4 fail C4 but only 3 are 'widespread' (TsM_001172100 is flatworm_specific) — text wrong today |
| 42 | 277:46 | `8` | digit | …ive to the stage criterion**: 8 genes if both egg libraries m… | tier1_sensitivity__C5_egg_both_libraries (n only) | exists as "8 (8 OAF + 0 other)"; add tier1_n__<variant> with the bare count | yes (8) |
| 43 | 277:88 | `24` | digit | …oth egg libraries must agree, 24 if the criterion is… | tier1_n__drop_C5_stage | same | yes (24) |
| 44 | 278:12 | `1` | digit | …dropped, 1 if only activation counts.… | tier1_n__C5_activation_only | same | yes (1) |
| 45 | 279:107 | `3` | digit | …e signal-peptide rule removes 3 genes.… | tier1_lost__C2_conservative_sp | candidates_Tier1 − tier1_n__C2_conservative_sp | yes (14−11 = 3) |
| 46 | 297:1 | `Two` | word | …Two concrete weaknesses of the ca… | (rewrite: "Concrete weaknesses …"; the list has 3 bullets) | — | NO: says two, lists three |
| 47 | 300:67 | `13` | digit | …rthology.** Module 10 reports 13 "OAF18-type" loci in *T. mult… | oaf_genome_loci_OAF18__tmul | results/antigen_family/family_copy_number.tsv (tmul, OAF18) — as read by 07 (r18) | yes per 07 C27 (13), schema changed tonight |
| 48 | 301:87 | `one` | word | …18-kDa clade contains exactly one *T. multiceps* protein. Such… | oaf18_clade_tmul_members | results/antigen_family/tree_supported_clades.tsv (18-kDa clade, T. multiceps tips) | not checked (hard-coded text at 07_consistency_checks.py:228) |
| 49 | 304:25 | `8` | digit | …- **Within module 10**, 8 protein members have no overl… | oaf_members_without_core_locus | as computed for 07 C15 | yes per C15 (8) |
| 50 | 304:87 | `4` | digit | …pping genomic core locus, and 4 core loci overlap models that… | oaf_core_loci_failing_protein_test | as computed for 07 C15 | yes per C15 (4) |
| 51 | 305:88 | `~29 %` | digit | …hose N-terminal FnIII is only ~29 % identical to TSOL18 over 126… | tsm955400_tsol18_fn3_identity_pct | module-10 pairwise alignment (not in any integrated table; needs a computed source or deletion) | not checked |
| 52 | 305:119 | `126` | digit | …29 % identical to TSOL18 over 126 aa (so it is a paralogue, not… | tsm955400_tsol18_fn3_aln_len | same | not checked |
| 53 | 318:14 | `1,066,030` | digit | …/ Library of 1,066,030 sequences "built from Pfam cl… | draft2024_library_size | exists | yes (1066030) |
| 54 | 320:4 | `228,995` | digit | …/ "228,995 filtered HSPs, 50.84 % fibron… | draft2024_filtered_hsps | exists | yes (228995) |
| 55 | 320:27 | `50.84 %` | digit | …/ "228,995 filtered HSPs, 50.84 % fibronectin, lectin, cadherin… | draft2024_adhesion_hsp_pct | new constant key, source "2024 draft manuscript, Results" (like draft2024_*) | not checked (draft text) |
| 56 | 338:44 | `56–86 %` | range | …gene-set completeness varies (56–86 %); domain-defined families are… | proteome_complete_pct_range__flatworms | as 112:48 | yes |
| 57 | 349:54 | `130` | digit | …ecific expression and curated 130-aa structure are directly sup… | tsol18_curated_length | exists | yes (130) |
| 58 | 350:62 | `8 to 24` | range | …are poor; Tier 1 changes from 8 to 24 genes with the stage criterio… | tier1_n__C5_egg_both_libraries / tier1_n__drop_C5_stage | as 277 | yes (8, 24) |
| 59 | 354:3 | `~70 %` | digit | …~70 % complete). Near-identical par… | assembly_complete_pct_odb12 range (new key assembly_complete_pct_odb12_range__tsol) | min–max of assembly_complete_pct_odb12__* (68.3–70.83); line 29 already uses the two endpoints | yes (~70) |
| 60 | 358:30 | `2` | digit | …- **Egg RNA-seq.** There are 2 libraries from stool-derived… | rnaseq_runs__egg | exists | yes (2) |
| 61 | 358:71 | `~1.5 %` | digit | …from stool-derived eggs with ~1.5 % parasite reads and 3' bias, w… | egg_parasite_read_pct | as 212:71 | not checked |
| 62 | 372:43 | `7` | digit | …cs.** Cross-species tests use 7 taeniid against 5 other flatw… | n_gene_sets__taeniidae | as 121 | yes (7) |
| 63 | 372:61 | `5` | digit | …s tests use 7 taeniid against 5 other flatworm gene sets, whi… | n_gene_sets__otherflat | as 169 | yes (5) |
| 64 | 378:75 | `1.5` | digit | …un`; expected to finish about 1.5 days after this brief). Until… | (delete the ETA sentence; not a result and already stale) | — | n/a |
| 65 | 409:1 | `Five` | word | …Five existing figures must be rege… | figures_to_regenerate | count of figure_table_plan rows whose status starts with REGENERATE | NO: plan has 4 REGENERATE rows (Fig. 2, S4, S6, S9), text says Five |
| 66 | 416:139 | `196` | digit | …model ({{master_rows}} rows, 196 columns) /… | master_columns | results/integrated/tsol_adhesome_master.tsv column count | yes (196) |

The allow-listed (exempt) literals are not in the table. They are the 30 rows of the draft allow-list:

- section/module/tier references;
- years 2013/2024;
- WBPS 19, Pfam 39.0, InterProScan 5.78-109.0, DeepSig 1.2.5, TMbed 1.0.2, OrthoFinder 3.2, salmon 1.10.3,
  DESeq2 1.42, SignalP 6;
- thresholds E ≤ 1e-5, margin > 5 bits, PredGPI ≥ 0.70, ≥ 60 %/≥ 70 %, TPM/exon-RPM ≥ 1, > 1 exon-RPM;
- 90/70/50 % clustering;
- "per 10k" and "per 10,000 genes";
- 3' bias / 3'-UTR, "domains 2/3", "18-kDa clade";
- the four assemblies;
- structural words ("Two sets are defined", "five criteria", "exactly one criterion"…);
- quoted 2024 parameters ("E = 10 with 500 targets", "qcovhsp & scovhsp ≥ 70 %", "three assemblies").

The integration team must review each row. In particular, A20 ("four assemblies") and A28/A30 (comparator design,
pooled worms) are judgement calls: they are input facts fixed by design, not outputs.

---

## R3-28: `09_inventory_manifest.py` runs before `10_render_synthesis.py`

### (a) Verification: confirmed, and reproduced in a sandbox

- `run_all.sh:23`: `run $D/09_inventory_manifest.py`
- `run_all.sh:24`: `run $D/10_render_synthesis.py`
- `09_inventory_manifest.py:41`: `("Table 3 (main)", "results/integrated/SYNTHESIS.md (claims section)", ...`
- `09_inventory_manifest.py:74`: `P["files_exist"] = P.files.map(exists)`. This checks SYNTHESIS.md before step 10
  has written it.
- `09_inventory_manifest.py:90`: `files = sorted(OUT.glob("*.tsv")) + sorted(OUT.glob("*.md")) + [...]`. This globs
  before step 10 writes `SYNTHESIS.md` and `old_vs_new.tsv`.
- `10_render_synthesis.py:91-92`: `def t_figures(K): return md(tsv(OUT / "figure_table_plan.tsv"))`. SYNTHESIS embeds
  the plan, and the plan records whether SYNTHESIS exists, so the dependency is circular.

I reproduced this in a sandbox. I copied only `intlib.py`, `09`, `10`, the template and the top-level
`results/integrated/*.tsv` to `/tmp/…/scratchpad/intspec/repo/`; upstream result directories were read-only
symlinks, and outputs went to the sandbox. I ran steps 09 and 10 three times from a clean state
(log `/tmp/…/scratchpad/intspec/r328/current_order.log`):

```
pass 1: SYNTHESIS sha=166d1f01d7d5 manifest-recorded=ABSENT;       old_vs_new in manifest: 0; plan Table3: MISSING; MISSING in SYNTHESIS: 1
pass 2: SYNTHESIS sha=467b2714c9b7 manifest-recorded=166d1f01d7d5; old_vs_new in manifest: 1; plan Table3: yes;     MISSING in SYNTHESIS: 0
pass 3: SYNTHESIS sha=467b2714c9b7 manifest-recorded=467b2714c9b7; old_vs_new in manifest: 1; plan Table3: yes;     MISSING in SYNTHESIS: 0
```

The SHAs reproduce the referee's exactly. The clean-run SYNTHESIS is 166d…, which is the value in
`scratch/repo/manifests/integration_outputs.tsv` after the referee's second pass. The production SYNTHESIS is
467b…, so the fixed point needs 3 runs.

Production `manifests/integration_outputs.tsv` is currently consistent: its SYNTHESIS sha 467b… equals the file. That
is only because production has been run at least three times.

**A naive swap breaks a clean run.** With steps 10 → 09 on a clean state, step 10 dies with
`FileNotFoundError: …/results/integrated/figure_table_plan.tsv` (`r328/swapped_order_clean.log`), because
`t_figures` needs the plan.

### (b) Required behaviour (acceptance)

B1. From a clean state (no `SYNTHESIS.md`, `old_vs_new.tsv`, `figure_table_plan.tsv`, `manifests/integration_*.tsv`),
    **one** run of `run_all.sh` meets all of these:
    - `manifests/integration_outputs.tsv` lists `results/integrated/SYNTHESIS.md` and `results/integrated/old_vs_new.tsv`;
    - every `sha256` in it equals `sha256sum` of the file on disk;
    - `figure_table_plan.tsv` contains no `MISSING` for the SYNTHESIS row;
    - SYNTHESIS.md contains no `MISSING`.
B2. A second run immediately afterwards gives byte-identical `manifests/integration_outputs.tsv`,
    `manifests/integration_versions.tsv`, `results/integrated/figure_table_plan.tsv` and `results/integrated/SYNTHESIS.md`.
    That is the fixed point.
B3. The plan row for SYNTHESIS is not an existence check of the file that embeds the plan. It reads `this document`.
B4. The manifest step refuses to run (non-zero exit, clear message) if `SYNTHESIS.md`, `old_vs_new.tsv`,
    `figure_table_plan.tsv` or `key_numbers.tsv` is missing. The manifest is never one of its own inputs: `MAN` is not
    globbed, which keeps it that way.
B5. Update the README step table (`README.md:31-33`) and the shortcut at `README.md:72`
    (`python workflow/11_integration/08_key_numbers.py && python workflow/11_integration/10_render_synthesis.py`) so that
    the shortcut ends with the manifest step. Otherwise it leaves the manifest stale after a locus update.

### (c) Minimal change (prototyped in the sandbox; the diff is in `/tmp/…/scratchpad/intspec/r328/09_split.diff`)

```diff
# 09_inventory_manifest.py
+SELF = "results/integrated/SYNTHESIS.md"
 def exists(spec):
     if spec.startswith("("):
         return "new"
+    if spec.startswith(SELF):
+        return "this document"
 ...
-def main():
-    P = ...; P["files_exist"] = ...; write_tsv(P, OUT / "figure_table_plan.tsv")
-    rows = [] ... (manifest + versions)
+def write_plan(): <lines 73-75 + the stderr print of line 112>
+def write_manifest():
+    for req in ("SYNTHESIS.md", "old_vs_new.tsv", "figure_table_plan.tsv", "key_numbers.tsv"):
+        if not (OUT / req).exists(): raise SystemExit(f"manifest step needs {req}; run 10_render_synthesis.py first")
+    <lines 76-111 unchanged>
+def main():
+    mode = sys.argv[1] if len(sys.argv) > 1 else "--all"
+    if mode in ("--plan", "--all"): write_plan()
+    if mode in ("--manifest", "--all"): write_manifest()
# run_all.sh
-run $D/09_inventory_manifest.py
-run $D/10_render_synthesis.py
+run $D/09_inventory_manifest.py --plan
+run $D/10_render_synthesis.py
+run $D/09_inventory_manifest.py --manifest
```

Result with this patch in the sandbox (`r328/fixed_order.log`): clean pass 1 and pass 2 both give SYNTHESIS
`d9def100b57d`, manifest-recorded `d9def100b57d` and `old_vs_new` listed. Both manifests and both SYNTHESIS files are
byte-identical.

An alternative is to split 09 into two files, `09a_figure_plan.py` and `11_manifest.py`. That is equally fine and
clearer in the README, but it is a larger diff.

### (d) Tests (`workflow/11_integration/tests/test_manifest_order.py`)

- `test_run_all_order`: parse `run_all.sh` and assert this order of the `run $D/...` lines:
  `08_key_numbers.py` < `09_inventory_manifest.py --plan` < `10_render_synthesis.py` < `09_inventory_manifest.py --manifest`.
- `test_plan_self_row`: import 09, call `exists("results/integrated/SYNTHESIS.md (claims section)")` and expect
  `"this document"`.
- `test_manifest_requires_rendered_outputs`: monkeypatch `intlib.OUT`/`MAN` to `tmp_path`, leave out SYNTHESIS.md, and
  expect `SystemExit` from `write_manifest()`.
- `test_manifest_fixed_point`: monkeypatch `OUT`/`MAN`/`REPO` to `tmp_path` and write tiny fixture files
  (`key_numbers.tsv`, `SYNTHESIS.md`, `old_vs_new.tsv`, `figure_table_plan.tsv`). Run `write_manifest()` twice and
  check that the bytes are identical. Check that the recorded sha256 of SYNTHESIS.md equals `hashlib.sha256` of the
  fixture.
- Optional, slow, marked `slow`: run 09 `--plan`, 10 and 09 `--manifest` twice in a copied sandbox as above and
  assert B1/B2.

### (e) Interactions

- R3-27: the lint runs inside step 10. A lint failure stops `run_all.sh` before `--manifest`, so the manifest can never
  record a SYNTHESIS that failed the lint. Good, and intended.
- `09_inventory_manifest.py:105` calls minimap2 by an absolute path. The R3-02 team (`manifests/repo_abs_paths_*`)
  may change that line. Keep `--manifest` deterministic: `integration_versions.tsv` must not include timestamps.
- The `PLAN` strings at `:22,32,35,38` contain hard-coded numbers that are rendered into §10 (see R3-27 (a)).

---

## R3-30: "34 items were checked: 20 resolved here"; resolutions cut at 400 characters

### (a) Verification: confirmed

- `07_consistency_checks.py:60`: `add("C03", "oncosphere-antigen family (OAF) size, T. solium WBPS",` with status
  `"resolved_here"` (`:66`).
- `07_consistency_checks.py:67-73`: `for t in ["tsag", "tasi", "tmul", "htae", "emul", "egra", "mcor"]:` and
  `add(f"C03.{t}", ..., "resolved_here")`. These are 7 sub-rows with the same status.
- `08_key_numbers.py:261`: `K("consistency_items", len(ci), ...)` counts all 34 rows. `:262-265` build the per-status
  counts and the breakdown over all 34 rows.
- `10_render_synthesis.py:72`: `C = C[~C.id.str.contains(r"\.")]` filters the 7 sub-rows from the **table** only.
- `10_render_synthesis.py:73`:
  `return md(C[["id", "topic", "status", "resolution"]].assign(resolution=C.resolution.str.slice(0, 400)))`
- `synthesis_template.md:400`: `{{consistency_items}} items were checked: {{consistency_status_breakdown}}. The resolutions are abbreviated below;`

Observed in `results/integrated/consistency_issues.tsv`:

- 34 rows, of which 27 have a top-level id. C03 plus 7 `C03.*` rows means C03 counts 8 times. The referee's "eight
  times" is correct.
- Statuses over all rows: 20 resolved_here, 4 explained, 2 consistent, 2 superseded, 2 recorded_not_fixable, and
  1 each of the four `recorded_*`.
- Over the 27 top-level ids: **13 resolved_here**, and every other status is the same.
- Rendered `SYNTHESIS.md:506`: `34 items were checked: 20 resolved here, …`, above a 27-row table.
- Only C14 exceeds 400 characters (519). Rendered, it ends `… A domain-level reciprocal test wou |`.

### (b) Required behaviour (acceptance)

C1. `consistency_items` equals the number of distinct top-level ids, which is 27 today. It equals the number of data
    rows in the rendered §9 table (test).
C2. The `consistency__<status>` counts and `consistency_status_breakdown` are computed over top-level ids. Today the
    breakdown starts `13 resolved here, 4 explained, …` and its counts sum to `consistency_items`.
C3. Optionally, a separate key `consistency_rows` (34) and the sentence "(C03 has 7 per-species sub-rows in the TSV)".
C4. No rendered resolution ends mid-word. Either:
    - (preferred) render the full text, since only 1 of 27 is longer than 400 characters; or
    - truncate at the last sentence end (`. `, `; `) at or below 400 characters and append ` … (full text in consistency_issues.tsv)`.
    The test asserts that each rendered resolution either equals the full text or is a prefix that ends at a sentence
    boundary and is followed by the pointer.
C5. The template sentence at `:400-401` stays true. "The resolutions are abbreviated below" must be dropped if the
    full text is rendered.

### (c) Minimal change

```diff
# intlib.py  (one definition shared by 08 and 10)
+def top_level_issues(ci):  # sub-rows such as C03.tsag carry a dot
+    return ci[~ci.id.astype(str).str.contains(r"\.")]
# 08_key_numbers.py:260-265
-    ci = tsv(OUT / "consistency_issues.tsv")
+    ci_all = tsv(OUT / "consistency_issues.tsv"); ci = top_level_issues(ci_all)
     K("consistency_items", len(ci), "cross-module consistency issues audited (distinct ids; per-species sub-rows not counted)", ...)
+    K("consistency_rows", len(ci_all), "rows in consistency_issues.tsv incl. per-species sub-rows", ...)
     (status loop and breakdown unchanged, now over `ci`)
# 10_render_synthesis.py:70-73
-    C = C[~C.id.str.contains(r"\.")]
-    return md(C[[...]].assign(resolution=C.resolution.str.slice(0, 400)))
+    C = top_level_issues(C)
+    return md(C[["id", "topic", "status", "resolution"]])          # or: .assign(resolution=C.resolution.map(cut_at_sentence))
```

Alternative to the dot convention: 07 writes an explicit `parent_id` column. That is more robust, but it is a schema
change other readers must follow, so the shared helper is the minimal fix.

### (d) Tests (`workflow/11_integration/tests/test_consistency_counts.py`)

- `test_items_count_distinct_ids`: fixture with C01, C03, C03.a, C03.b, C04, statuses mixed. Expect
  `consistency_items == 3` and a breakdown that sums to 3. Use a function factored out of 08, or run 08's block on the
  fixture.
- `test_rendered_count_matches_table`: render with the fixture. The number in the §9 sentence must equal the number of
  rows of the §9 table.
- `test_resolution_not_cut_mid_word`: one resolution of 519 characters whose 400th character is mid-word (C14's text).
  The rendered cell either equals the full text, or ends with `.` or `;` and then the pointer.
- On real data, as a smoke test after the fix: `consistency_items == 27` and `consistency__resolved_here == 13`.
  Update these numbers if teams add issues.

### (e) Interactions

- Other teams may add issues to 07 tonight. The tests must not hard-code 27 except in the real-data smoke test.
- `07_consistency_checks.py:222-226` reads `cn2.subfamily` / `genome_core_loci_total` from
  `results/antigen_family/family_copy_number.tsv`. Those columns no longer exist (file rewritten at 02:30), so 07 will
  crash on the next run before R3-30 can be tested (§5 I-2).
- Resolutions contain hard-coded numbers (R3-27 (a)). The template lint does not cover them.

---

## R3-31: two *T. solium* strict rates in one F1 paragraph; OAF q from the permissive definition

### (a) Verification: confirmed. The OAF-q half is now superseded by M7.

- `synthesis_template.md:89-90`:
  `*T. solium* has {{adhesome_permissive}} permissive and {{adhesome_strict}} strict adhesome genes ({{adhesome_permissive_per10k}} and {{adhesome_strict_per10k}} per 10,000 genes)`.
  This renders as 356 / 163 and 288.1 / 131.9.
- `synthesis_template.md:99-102`: `Strict-adhesome rates span {{adhesome_rate_range_taeniidae__strict}} per 10k in the Taeniidae and ...`
  This renders as `121.9-164.0`, with log2 `0.04` and z `-0.74`.
- `08_key_numbers.py:147`:
  `K("adhesome_strict_per10k", round(1e4 * cnt.loc["tsol_wbps", "strict_new"] / ng, 1), ...)`. That is
  163 / 12,356 = 131.9, under the WBPS-topology strict call.
- `08_key_numbers.py:176-181`: `for d in ("strict", "permissive"): r = srow(d, "ALL_ADHESOME") ...` reads
  `comparative_stats_canonical.tsv`. There the `strict` row has `n_tsol_wbps = 155`, `rate_tsol = 125.445`, which is
  the uniform topology: `03_recompute_adhesome.py:288` `g[g.in_strict_uniform == 1]`.
- So the strict count and rate (163 → 131.9) and the cross-species range, log2 and z (155 → 125.4) sit in one paragraph
  with nothing saying they differ.
- **The permissive pair has the same problem, which the referee did not report.** `adhesome_permissive_per10k` is
  356 → 288.1, but the cross-species permissive row has `n_tsol_wbps = 350` → 283.3. The cause is the "uniformity
  exclusion" of *T. solium* secretome-only InterPro genes (`03_recompute_adhesome.py:281`).
- `08_key_numbers.py:183`: `r = srow("permissive", "taeniid_onco_antigen")` and `:186`:
  `K("oaf_mwu_bh_q", round(r.mwu_bh_q_exploratory, 3), ...)` give 0.051 (raw 0.050505). The strict OAF row has
  q = 0.067340. The referee cited `:182`; the current line is `:183`/`:186`, but the file is unchanged since the
  review. `synthesis_template.md:122` quotes `BH q = {{oaf_mwu_bh_q}}` without a definition.
  `oaf_rate_range_*`, `oaf_cliffs_delta` and `oaf_z_tsol` also come from the permissive row. Their values are
  identical in the strict row; only q differs.
- **Changed tonight.** The stats team has removed z, Cliff's δ and MWU p/q from module 08
  (`team_scope_stats.md` §6 items 1–2). It asks the integration team to delete `08_key_numbers.py:179, 185–187` and
  `synthesis_template.md:102, 122, 124`. Once that lands, the q half of R3-31 is moot: no q is quoted under any
  definition. It must not come back, which is the lint's `stat_*` check.
- The stats team also reports that the uniform strict count becomes 161 with r1 membership (provisional), so 125.4
  will change too.

### (b) Required behaviour (acceptance)

D1. Every rate or count in F1 states which definition it uses. No paragraph mixes the WBPS-topology strict call
    (163, 131.9) with cross-species values that use the uniform topology (155, 125.4), or the full permissive set
    (356) with the uniformity-filtered one (350).
D2. Keys carry the definition in their name. The cross-species keys read from `comparative_stats_canonical.tsv`
    `definition == "strict"` are renamed `…__strict_uniform`. New keys:
    - `adhesome_xspecies_n_tsol__strict_uniform` (155) and `adhesome_rate_tsol__strict_uniform` (125.4), from
      `rate_tsol` of the same row as the range;
    - `adhesome_xspecies_n_tsol__permissive` (350) and `adhesome_rate_tsol__permissive` (283.3).
    The old names `adhesome_rate_range_taeniidae__strict` etc. are **removed**, not aliased, so stale template text
    fails at render time (the renderer already fails on missing keys).
D3. Each of those key definitions names the topology and the exclusion, for example "strict, uniform cross-species
    topology (DeepSig + KD), T. solium secretome-only InterPro genes excluded".
D4. If M7 has not landed at integration time: `oaf_mwu_bh_q` is replaced by `oaf_mwu_bh_q__strict` and
    `oaf_mwu_bh_q__permissive`, and the template names the definition next to the value. If M7 has landed (expected):
    no `*_q`, `*_z*` or `mwu` key exists, and `numbers_lint --forbid-stat-symbols` passes on template and rendered text.
D5. Mechanical consistency: the T. solium rate under each definition lies within that definition's Taeniidae range,
    and `adhesome_rate_tsol__strict_uniform == round(1e4 * adhesome_xspecies_n_tsol__strict_uniform / genes_tsol_wbps, 1)`.

### (c) Minimal change

1. In `08_key_numbers.py:176-181`, rename the loop's key suffix to map `strict → strict_uniform`. For example, iterate
   `for d, tag in (("strict", "strict_uniform"), ("permissive", "permissive")):`. Add the n and rate keys from
   `r.n_tsol_wbps` and `r.rate_tsol`.
2. Template F1, `:89-103`. Split it into two paragraphs:
   - Paragraph 1 (T. solium census, module-08 topology): counts and per-10k from `adhesome_permissive` /
     `adhesome_strict`, labelled "T. solium gene-level topology". The strict-class bullets stay here; they are subsets
     of 163.
   - Paragraph 2 (cross-species, uniform topology): "For comparisons every gene set uses the same DeepSig + hydropathy
     topology; under it *T. solium* has {{adhesome_xspecies_n_tsol__strict_uniform}} strict genes
     ({{adhesome_rate_tsol__strict_uniform}} per 10k) and {{adhesome_xspecies_n_tsol__permissive}} permissive ones …
     rates span {{adhesome_rate_range_taeniidae__strict_uniform}} …". Delete the z sentence (M7).
3. `:121-122`: per M7, delete the Cliff's δ / q clause. Name "(permissive and strict give the same OAF counts)" if the
   ranges stay.
4. Preferred, more robust option: a `definition_set` column in `key_numbers.tsv` (values such as `tsol_topology`,
   `uniform_topology`, `permissive_all`, `permissive_xspecies`, `na`). The renderer then fails when one paragraph
   (blank-line separated) contains placeholders from two different strict sets or two different permissive sets.
   This makes D1 mechanical, not just a naming convention.

### (d) Tests (`workflow/11_integration/tests/test_definitions.py`)

- `test_no_mixed_strict_definitions_per_paragraph`: split the template on blank lines. No paragraph contains both
  `{{adhesome_strict}}`/`{{adhesome_strict_per10k}}` and any `__strict_uniform` placeholder. Same check for
  `{{adhesome_permissive*}}` and `__permissive` cross-species keys. If option 4 is taken, use `definition_set` instead.
- `test_xspecies_rate_consistent` (real `key_numbers.tsv`): checks D5. Today: 155 → 125.4 in 121.9–164.0, and
  350 → 283.3 in 222.3–354.3.
- `test_no_unqualified_q_key`: no key named exactly `oaf_mwu_bh_q`. After M7: no key matching `(_z_|z_tsol|bh_q|mwu)`.
- `test_uniform_keys_named`: every key whose `source_file` is `comparative_stats_canonical.tsv` and whose name ends in
  `__strict…` ends in `__strict_uniform`.

### (e) Interactions

- R3-27: the new F1 text must pass the lint. "about 2.5× smaller" (`:103`) becomes
  `{{adhesome_fold_hosts_vs_taeniid__strict_uniform}}`, and "11 other flatworm sets" (`:102`) disappears with the z sentence.
- M7: removing z/q/δ deletes the keys `adhesome_z_tsol__*`, `oaf_cliffs_delta`, `oaf_mwu_bh_q` and `oaf_z_tsol`. The
  allow-list has no class that could keep 0.051, 0.55 or −0.74 as literals.
- `03_recompute_adhesome.py:334-356` still computes the withdrawn statistics (stats team §6 item 2). If they are
  removed there, `comparative_stats_canonical.tsv` loses those columns and the 08 lines that read them must go at the
  same time.

---

## 5. Cross-item interactions and risks

- **I-1, M7 and the lint.**
  - Turn on `stat_symbol`/`stat_key` (default in the integrated lint) in the same change that removes
    `{{adhesome_z_tsol__strict}}` (`:102`), `{{oaf_mwu_bh_q}}` (`:122`) and `{{oaf_z_tsol}}` (`:124`). Today the stat
    check finds exactly these 3 placeholders plus 2 symbols (`BH q`, `z =`).
  - Also scan the rendered text: `enrich_lineage__*` values embed `p = 4.7e-04` (`08_key_numbers.py:229`) and reach
    F4 (`:192-193`) through placeholders.
- **I-2, upstream schema drift tonight.**
  - `results/antigen_family/family_copy_number.tsv` (mtime 2026-12-12 02:30) now has columns `species assembly_tag
    group annotation_proteome annotation_genes genome_loci_total genome_loci_complete genome_loci_partial_contig_edge
    …`. There is no `subfamily` and no `genome_core_loci_*`.
  - Reading it breaks `08_key_numbers.py:106` (`cna = cn[cn.subfamily == "ALL"]`), `:108-109`, `:124-126` and
    `07_consistency_checks.py:222-226`.
  - `run_all.sh` will therefore stop at step 07 until the integration team adapts to the module-10 r1 schema. The R3-27
    keys that read module-10 tables (rows 5, 18, 47, 48 of the table) must be written against the new schema.
- **I-3, values will move.** The r1 membership changes OAF and strict counts (stats team: strict uniform 155 → 161,
  provisional). The literals that duplicate keys are exactly the ones that would silently go stale: `:204` "34",
  `:262` "14", `:349` "130", `:277-279` / `:350` sensitivity counts, and `:409` "Five". Migrate these first.
- **I-4, R3-28 + R3-27.** The lint failure in step 10 must stop the run before `09 --manifest`. `set -euo pipefail` in
  `run_all.sh:4` already does this once the order is fixed.
- **I-5, idempotence.** R3-28's fixed-point test (two runs, byte-identical manifests) also guards R3-27: a lint that
  printed timestamps or nondeterministic ordering into an output would break it. The lint writes nothing.
- **I-6, generated text outside the template** (not covered by this lint): `09_inventory_manifest.py:22,32,35,38`,
  `07_consistency_checks.py:63-65,131-135,167,228`, `04_build_master.py:315,318`.
  - Recommendation: build these strings from `key_numbers.tsv` values, or from the same table reads, with f-strings.
  - Add a cheap test that greps those `PLAN` and `add()` literal strings for digits that are not identifiers. A full
    second lint is not worth it in round 1.
- **I-7, ownership.** The prototype stays in `workflow/repo_tools/` as a reference. The integration team moves it into
  `workflow/11_integration/numbers_lint.py`, owns `workflow/11_integration/numbers_lint_allowlist.tsv` (start from
  the draft) and deletes the prototype and the draft once the integrated lint and its tests pass. Until then, keep
  both in sync or mark the prototype superseded.

## 6. Order of work and effort

| order | item | what | estimate |
|---|---|---|---|
| 0 | prerequisite | adapt 07/08 to the module-10 r1 schema (I-2); otherwise nothing in module 11 runs | 1–2 h (not part of these items) |
| 1 | **R3-27 lint** | move the prototype into `numbers_lint.py`, hook it into `10_render_synthesis.py`, adopt the allow-list, write `test_numbers_lint.py`. **Do this first**, before other teams add numbers to the template. The lint can land in "report" mode (warn, exit 0) for an hour if migration lags, but no longer. | 1.5 h |
| 2 | R3-27 migration | ~45 new keys in 08 (table in (f)), placeholders in the template, rewrite of the 3 wrong sentences, 03 persists the regression count, structured C15/C16/C27 values | 3–4 h (includes 16 values not yet checked) |
| 3 | R3-31 | key renames and new n/rate keys, F1 split, M7 deletions, `test_definitions.py` | 0.5–1 h (with step 2) |
| 4 | R3-28 | 09 `--plan`/`--manifest`, `run_all.sh`, README, `test_manifest_order.py` | 1 h |
| 5 | R3-30 | shared `top_level_issues()`, 08/10 edits, full-text resolutions, `test_consistency_counts.py` | 0.5 h |
| 6 | final | clean run plus second run, then check B1/B2 byte identity; lint with `--forbid-stat-symbols`; `pytest workflow/11_integration/tests` | 0.5 h |

Total: about 7–8.5 agent-hours. Triage estimated 5 + 1 + 0.5 + 0.5 = 7 h. The overrun comes from the schema drift
(I-2) and the 16 values not yet checked.

## 7. What was NOT verified

- The 16 literals marked "not checked" in (f). They need module-10 or expression tables that have changed tonight, or
  that I did not trace: 457, contig-edge 10–20, 3-exon, 151 aa, 2 eggs per library, ~1.5 % parasite reads, the
  TSMEX_007196 coordinates (434, 1–119, exons 1–2, 130–434, 8 kb), 18-kDa-clade membership, ~29 % / 126 aa, and
  50.84 % from the 2024 draft.
- Whether the "mostly pig" description (259/297 FCS-GX exclusions are *Sus scrofa*) should itself be a key. I
  proposed one.
- Whether the run counts per study (21/9/1) should key on `study` or on stage groups. The stage groups of the
  activation study are 6 + 6 + 6 + 3 = 21, and `cyst_evaginated_24-48h` exists as a key with a hyphen in its name.
- I did not run `run_all.sh` or any module-11 script in place. R3-28 was shown in a sandbox with copies of `intlib.py`,
  09, 10, the template and the integrated tables, and read-only symlinks to the upstream result directories. The full
  chain 01–08 was not re-run, so whether 07/08 actually crash on the new module-10 schema is inferred from the code
  and the column header, not observed.
- The word list of the lint is English cardinals and multiplicatives only. Ordinals ("first", "second") and vague
  quantifiers ("most", "few") are deliberately not numbers. Fractions written as words ("a third") are not detected.
- The prototype handles one line at a time. A number split from its allow-list context by a line wrap is flagged.
  That is conservative but needs rewrapping, as at `:46-47` and `:382-383`.
- Whether the referee's other "…" literals beyond those named are all included. I assume they are: the prototype
  flags every digit outside the exemptions, and I read all 66 findings and all 30 allow-list matches by hand.
- Scratch evidence under `/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/intspec/`
  (`r328/*.log`, `r328/09_split.diff`, `selftest/`) is ephemeral. The essential outputs are quoted above.
