# Final integration - closing review round 2 (team report)

Final-integration lead, 2026-12-13 (05:10-12:30 local). Coding by subagents (A1, B, C, A2, C2, D, R, F, E, L); their
briefs, part reports and side tables are in `reviews/round2/implementation/final_integration_parts/`
(`BRIEF_*.md`, `REPORT_*.md`, `COMMON_RULES.md`). Nothing was committed, pushed or switched by this team (the
orchestrator made checkpoint commit `089b61f` at 11:23 while the work was in progress). The numbers below are a record;
the authoritative values are the keys of `results/integrated/key_numbers.tsv`.

## 1. Frozen state in one paragraph
Membership freeze 2 (`config/frozen/`, sets identical to freeze 1, 16 + 4 annotation columns) is read by every module
through one loader. Every module table was regenerated from caches in the two-pass order; `results/integrated/key_numbers.tsv`
is the single source of numbers (module key tables imported by reference); `SYNTHESIS.md`, `WRITERS_BRIEF.md`,
`FIGURE_INPUTS_HANDOVER.md` and the round-2 response are rendered from keys. The locus layer is final: phase B ran
(after a repair), the `_next` locus code was migrated (ruling 14) and all four assemblies are joined on the fixed rule.
The figure / table build was reassigned to the figure team during the session (coordinator, 06:15); this team
delivered the data side only.

## 2. Headline (as rendered in SYNTHESIS section 1)
TSOL18 and TSOL16 are multi-copy genes collapsed to single loci in all four assemblies. TSOL18: a 5,363-bp unit joined
head to tail; "4-5 complete units per haploid genome by the joint estimate from read depth and the Y69 read fraction
across five libraries (4.3, 3.6-5.2); the mapping-free 25-mer estimate from the three Illumina libraries taken alone
gives 5-7 (4-7 without the GC-biased GA IIx library)". TSOL16: supported set {4, 5} by depth. Both belong to the
FnIII-like oncosphere-antigen family (OAF), found in every taeniid gene set examined and not detected in 12 other species.

## 3. Membership (freeze 2) and the change requests
| tag tsol_wbps | freeze 1 | freeze 2 |
|---|---|---|
| OAF / oncA-like / mixed / union / no-FnIII | 42 / 18 / 3 / 57 / 3 | identical (sets hash unchanged; all 15 tags) |
| fragment flags among the 42 OAF models | - | 4 proven by transcript, 1 probable, 2 possible, 35 none |
| evidence classes of the 42 | - | RNA complete 10, RNA partial 6, homology only 11, contradicted 6, fragment 5, single exon 4 |
| distinct genes | - | 41-42 (TsM_000085200 + TsM_000120000 are one gene) |
| canonical small antigens | 33 | 33 by annotated architecture; 29 without proven / probable fragments (31 if completed models count: owner) |
32 membership change requests (`final_integration_parts/membership_change_decisions.tsv`): 18 applied as annotation
(12 fragment flags; 6 unit / architecture fields as gene-level `*_r2` columns - per-model fields and the unit-level
rule unchanged), 14 applied (10 through a fragment rule in module 14; 4 integrated-table rows through the gene-model
plug-in), 0 not applied. The misused label TSO45-4B was removed from 22 cells of 10 module-10 files by a logged script.
67 requests to integration (`requests_to_integration_decisions.tsv`): 49 done, 10 done differently, 7 not applicable, 1 declined.

## 4. What changed in values (old -> new)
Full lists: `results/integrated/key_numbers_changes.tsv`, `key_numbers_removed.tsv` (against `db8a989`),
`final_integration_parts/read_values_old_vs_new.tsv`, `egg_evidence_old_vs_new.tsv`, `read_keys_changes.tsv`.
| quantity | before | now | cause |
|---|---|---|---|
| keys | 1,029 (module 11) | 4,442 (1,132 integrated + 3,310 imported from 7 module tables) | keys by reference |
| TSOL18 copy number | 4.5 (4.0-6.5); "N = 5" | joint 4.3 (3.6-5.2), set {4, 5}; depth-only 4.6 (3.6-5.9); 25-mers 5.6 (4.0-7.8), set {5-7}; without GA IIx 5.1 (3.4-7.5), set {4-7} | ruling 10; three labelled estimates, each once |
| Y69 counts, Peruvian mate-pair | 20/82 and 19/77 in different tables | 19/77 canonical (fragments, base quality >= 20, MAPQ >= 0, duplicates excluded, supplementary alignments ignored); other rules labelled | one counting rule |
| Y69, Peruvian genotype 2 key | 0 of 15 (pileup reads) | 0/13 | canonical rule |
| TSOL16B-type fragments | 107 | 106 | canonical rule |
| TSO45-3A/5A-type fraction | 13-44 % | 14-44 % | duplicates had been included |
| T. multiceps 18K reads per assembled copy | 0.95 and 0.79 | 0.79 (locus span, canonical); 0.94-0.95 labelled CDS-only | two features of one estimator |
| TSA18 form B | "0 of 701" 25-mers | median 0; 5 and 12 of 701 with >= 1 read; 0 of 698 outside one shared site with > 1 read | exact counts |
| TSOL18 egg spliced fragments | 1,165 / 3,114 (WBPS19 introns; 94 % on a 3'-UTR intron) | 1,200 / 2,334 on the coding introns of the curated model; 1,798 / 3,856 with its 3'-UTR intron | S-006: selected models |
| OAF egg classes strong / replicated / one library | 4 / 1 / 3 of 42 models | 6 / 2 / 1 models = 5 / 2 / 1 of 41 genes; coding introns only 5 / 1 / 3 | S-006 |
| TSOL16A egg class | one library (1 / 0) | replicated (2 / 183 on its 3'-UTR intron; 1 / 0 coding) | S-006 |
| egg-specific genes (module 14) | 16 | 18 (secreted / GPI set unchanged: 8, 5 OAF) | S-006 |
| OAF secreted or GPI (selected models) | 30 / 42 | 28 / 42 | L084 hybrid withdrawn |
| synteny groups, two genera, positional | 3 | 2 | S1-28 |
| predicted recall | 0.051 | 5 % with interval (1-16 %) | never bare |
| loci WBPS (high confidence) | 5,912 (1,467) production rule | 5,715 (1,450) fixed rule; Mexico 6,253 (1,485); tsol_hua 5,232 (1,069); tsol_pun 5,340 (1,098) | fixed rule, four assemblies |
| locus family label precision | 6.3 % (196/3,108) | 96.3 % (155/161; label only where a domain is on the locus) | R1-32 |
| genome size | 190-236 Mb (depth) | + 245-253 Mb (21-mer spectrum; GenomeScope2 247-249 Mb), 122.4 Mb assembled | ruling 13 |

## 5. Locus layer (task D)
* Production search ended 07:00 (all / rc 0). Phase B was launched by a watcher unit at 07:03, failed at 08:37 in
  `negctrl` (the dinucleotide-shuffled control has legitimately ZERO loci: 29 + 125 HSPs, 0 anchors; the code wrote a
  header-less table). Repaired (amendment 3 of the fixed rule: header-only schema-correct outputs for zero loci in seven
  rule files; `tests/v2/test_next_empty_loci.py`, 8 tests; reversed control byte-identical before / after), relaunched
  11:15 (GPU searches not repeated), migration applied 11:29 without rollback
  (`results/loci_next/migration_apply_verdict.md`; backup under `data/search_validation/post_driver/migrate/backup/`).
* Negative control (10.02 Mb each): reversed 10 loci / 3 clean / 0 high-confidence / 0 domain-confirmed; shuffled 0.
  One-sided 95 % Poisson upper bound for a class with 0 false loci: 18.3 per 122.4-Mb genome (both controls), 36.6 (one).
  The bound is of the order of the 22 high-confidence domain-confirmed WBPS loci without a gene model (11 after the TE
  filter): the control is consistent with them and does not validate them - only the bounded sentence is allowed.
* Four-way presence: only present / present_degraded / not_assessable; 0 absent in any direction.

## 6. Checks
| check | result |
|---|---|
| freeze | `freeze_membership.py --check`: OK freeze2 |
| regeneration | pass 1 / pass 2 / verify by agent R (interim, 10:00-10:50): fixed point 0 files / 0 keys; final verify after phase B: see section 9 |
| numbers lint, strict (SYNTHESIS + 18 module summaries / reports) | clean: 229 / 229 claims linked, 0 mismatches |
| consistency checker, strict, data side (`--exclude-prefix figures/ --exclude-prefix tables/`) | 0 violations apart from the verify stamp (section 9); known-stale list EMPTY (was 78); 6-7 rows under `figures/plan`, `figures/style` belong to the figure team |
| pytest (default) | see section 9 |
| legends / tables lint | re-run by the figure team after their rebuild (command in the handover) |

## 7. Files changed outside `workflow/11_integration`, `results/integrated`, `config/frozen`, `reviews/round2`
Complete list (570 paths since 05:13, without the figure team's directories):
`final_integration_parts/files_changed_outside_integration_dirs.txt`. By area and reason:
* `results/loci_validation/` - moved back to its tracked path (blocker 1; all code reads it there).
* `workflow/lib/freeze_membership.py`, `tests/v2/test_family_membership.py` - per-tag annotations, allow-list emptied.
* `workflow/10_antigen_family` (+ `results/antigen_family`): patches, relabel script, summary wording, summary checker.
* `workflow/12_reads` (33 scripts; `results/read_based` 71 files): loader + path patches, canonical count rule and
  reconciliation (93), control verdict (94), evidence tables (95), key hygiene (90-92), identifier `TSOL18_unit`,
  integer copy-number columns removed, variant tables on freeze 2, fixed point.
* `workflow/15_structure` (+ `results/structure`): loader patch, byte-stable outputs, `08_r2_key_numbers.py`.
* `workflow/06_expression` (+ `results/expression`), `workflow/14_host_interface` (+ `results/host_interface`):
  egg splice evidence on selected models (rule file + sha256), fragment rule, summaries.
* `workflow/17_conservation` (+ `results/conservation`): loader, path fix; `workflow/08_adhesome/README.md`,
  `workflow/09_orthology` (env names, `27_r2_remove_cafe_pvalues.py`), `results/adhesome`, `results/orthology`,
  `results/xspecies_expression`: regenerated on freeze 2; retired wording removed.
* `workflow/04_loci_next`, `workflow/03_search_next`, `tests/v2/test_next_*`: zero-locus handling, portable paths.
  `workflow/03_search`, `workflow/04_loci`, `workflow/07_run`, `manifests/search_code_manifest.tsv`: by the migration step.
* `workflow/regenerate_all.sh`, `regenerate_steps.tsv` (78 steps), `REGENERATE.md`, `stages.tsv`,
  `workflow/repo_tools/{check_outputs_consistency,scan_stage_graph,commit_candidates}.py`, `tests/v2/data/known_stale_outputs.tsv`.
* `workflow/18_figures/inputs.tsv`: one path row (before the scope change; recorded in the handover).
* `manifests/`: regeneration stamp and timings, stage graph, accessions, deposit manifest, commit candidates,
  path exceptions (one TEMPORARY row for `manuscript/sections/01_introduction_refs.tsv`, see section 10).
* `data/search_validation`, `data/loci_next`: phase-B outputs (git-ignored).

## 8. Deviations from rulings' literal wording (for the coordinator)
1. Ruling 10: numbers kept; the sentence names the method of each half (second half = 25-mer joint estimate; no
   depth estimate on the Illumina libraries alone exists) - `final_integration_parts/ruling10_estimate_check.md`.
2. Ruling 11: "two libraries each" holds for T. saginata and T. asiatica; T. multiceps = 1 short-read run + 3 PacBio runs.
3. Triage claim 6: "1,165 and 3,114" and "three other OAF models" replaced by the selected-model counts (section 4).
4. Negative control: the sentence on loci without a gene model is allowed only in the bounded form (section 5).

## 9. Final verification (final four-assembly state, 13 Dec 12:08-13:20)
* Fixed point PROVEN by the second full verify pass (run id 20261213T120843): 0 in-place files changed, 0 module-11
  files differ, 0 key values differ (`data/regeneration/logs/20261213T120843/verify_fixed_point.txt`). Third pass
  (20261213T124532): 0 in-place files, 0 keys; `SYNTHESIS.md` differed only in the figure team's build times
  (they rebuilt at 13:09) - the time column was then removed from the rendered table.
* Strict numbers lint: clean (229 / 229 claims). Strict consistency, data side: PASS in the third pass (known-stale
  list empty). Default pytest: 1,125 passed, 8 skipped, 1 failed in the third pass (a smoke guard test that expected
  the old "stopped in module 11" outcome; updated - the re-cut bundle completes all 19 steps); afterwards
  `tests/v2` + module-11 tests: 563 passed, 1 failed = the stamp check itself.
* Smoke: bundle re-cut twice from the final tree (150.8 MB, `data/smoke/`), `make smoke` PASS: run_all.sh exit 0,
  19 steps, 4,442 / 4,442 key values equal, 11 / 11 outputs byte-identical.
* Regeneration stamp: `manifests/regeneration_stamp.tsv` row `verify.fixed_point` reads FAIL (bookkeeping of the
  passes above). A fourth pass (unit `adhesome-final-verify4`, started 13:20) was left running by instruction of the
  coordinator and not waited for; the figure and manuscript teams are changing files, so it may trip on files outside
  this team's control. Command to re-run after their work ends (env `adhesome`, repository root, ~28 min):
  `bash workflow/regenerate_all.sh --execute --pass verify --threads 1 --skip 18.build_all --keep-going`
  Legitimate differences then: figure-layer files only (`figures/`, `tables/`, `workflow/18_figures/`), and through
  them the figure-status table of `results/integrated/SYNTHESIS.md` section 8 (reads `figures/BUILD_STATUS.tsv`):
  if it differs, run `--execute --pass 2 --only 11.integration` once and verify again. No key value may differ.

## 10. Open issues and owner questions
See `results/integrated/WRITERS_BRIEF.md` section 6 (11 owner questions). In addition:
* `manuscript/sections/01_introduction_refs.tsv` (writing team) holds 4 local attachment paths; temporary exception
  row added so that the guard test reports only this team's state - fix the file and delete the row before commit.
* Egg classes: three class rises rest on one 3'-UTR intron each; the coding-only reading is beside them everywhere.
* Member-table cyst columns are still computed on the round-1 model (values equal the selected-model counts today).
* Orthology summary still describes its nomination rule with "p < 0.05" and uses the orthogroup class label
  "taeniid-specific"/"Taeniidae-restricted" (class vocabulary of the family-agnostic screen; wording rule 11 of the brief).
* CAFE5 p-value columns were removed from two orthology tables by a logged script (revertible; owner).
* Not verified by anyone this session: `make integration-clean` / slow clean-state test; the 04n gene-model benchmark
  (manual row); `threshold_sweep.py` on zero loci.
* Safe-deletion candidates (nothing deleted): scratch directories of the agents under the session scratchpad
  (~1 GB), `/tmp/regen_verify_*`, `data/search_validation/post_driver/migrate/scratch_{baseline,migrated}` (150 MB),
  `final_integration_parts/backup_before_template_swap/`.
