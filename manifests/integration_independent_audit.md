# Independent audit of the integrated results (review round 1) - 2026-12-12, 10:37-11:02

Auditor: read-only second-round referee. Document audited: `results/integrated/SYNTHESIS.md` as rendered at
10:59:54 (sha256 081bbaf9…; module 11 was re-run by another agent during the audit, renders at 10:20, 10:46,
10:50, 10:54, 10:56, 10:59 and 11:01 were compared (11:01 differs from 10:59 by two wording lines, no number); every number below was re-checked against the final render). All values
recomputed with my own code from the primary module tables (scripts and snapshots in the session scratchpad
`auditH/`). Row-level detail: `manifests/integration_independent_audit.tsv` (224 checks).

## Counts

| area | checks | match | match_rounding | mismatch | definition_unclear | cannot_recompute | other verdicts |
|---|---|---|---|---|---|---|---|
| numbers (S1, F1-F10, s3, s5-s7, s9-s10) | 149 rows (> 300 individual values) | 126 | 17 | 2 | 3 | 1 | - |
| claims (strength labels, wording, omissions) | 27 | 16 ok | | | | | 11 (overstatement 2, hidden caveat 4, omission 2, false statement 1, counting rule 1, wording 1) |
| genes (16 genes) | 16 | 15 | | | 1 | | |
| response table / summary / owner decisions | 22 | 18 | | 1 | | 1 | wording 1 |
| integrity | 10 | 8 | | 1 | 1 | | |

Severity: blocker 3 rows (2 distinct issues), major 14 rows (11 distinct issues), minor 31, ok 175.

## Blockers (wrong number or false statement) - with the fix

1. **s7, row "Secreted FN-III paralogues": "32 / 42 predicted secreted or GPI-anchored".** The master table gives
   18 secreted + 12 GPI-anchored = **30 / 42**; 32 is key `oaf_surface_effective` (OAF region predicted
   extracellular, incl. 2 single-pass membrane genes). Fix: "the OAF; 30 / 42 predicted secreted or GPI-anchored
   (32 / 42 with the OAF region predicted extracellular)"; relabel the key's use in the template.
2. **F6: "Transfer to *T. solium* genes works through orthogroups that are mostly many-to-many outside the 18K and
   16K groups".** For *T. multiceps*, the species the sentence then uses: 1:1 16, 1:many 16, many:1 3, many:many **0**
   of the 35 OAF genes with an orthologue; TSOL18 and TSOL16 themselves are 1:many (`tsol_stage_evidence_digest.tsv`).
   Many:many holds only for *Echinococcus*. Fix: "Of the 42 OAF genes, 35 have a *T. multiceps* orthologue (16 1:1,
   19 1:many or many:1): 15 oncosphere-enriched, 13 maximal in another stage, 5 on an unreliable model, 2 not
   expressed; 7 have none. In *Echinococcus* most relations are many:many, so calls transfer to subfamilies."

## Majors (overstatement, hidden caveat, omission) - with the fix

1. **Row a / F2 "discrete ... strong".** The floor (32 bits) is ceil of the join level (31.8) set by the same
   non-cestode units, so "0/2194 false positives" holds by construction; best human unit 31.8 bits; MCL I=1.4 puts 2
   non-cestode units in the OAF cluster; OAF_all monophyletic in 4/7 trees. Fix: say the floor is set at the join
   level, drop 0/2194 as independent evidence, add "monophyletic in 4 of 7 trees"; strength "moderate".
2. **F6 "23 member rows (18 genes)" for "the family".** 4 of the 18 genes are oncA-like-only. Fix: "19 OAF rows
   (14 OAF unit-bearing genes and 5 gene-less loci) and 4 oncA-like-only genes ...".
3. **F5 restored genes "364 / 280 unique fragments".** 356/364 and 275/280 come from ONE egg library; 0 from any of
   31 cyst/scolex libraries. Fix: "(8 / 356 and 5 / 275 unique fragments in the two egg libraries; none in cyst or
   scolex libraries)".
4. **F7 "OAF loci are elevated more often (52-73 %)".** These 71 are the round-0 list (52 modelled + 19 ORF
   fragments; C36), not the 71 round-1 loci of F2/§1. Fix: name the set in the sentence.
5. **F8 secretory groups.** OG0000088 is fully repeat-masked ("probable repeat / TE-derived" under the
   any-RepeatMasker rule) and transcribed in cysts only; the OAF superfamily is excluded by the clean_strict filter.
   Fix: add both facts in a parenthesis.
6. **F9 / validation.** Missing the focal-family test of the same benchmark: curated OAF loci 50/71 found, 12/15
   complete, family label fn3 for 38/50; recall on Pfam genes is partly circular (team_search_repo §2.3). Fix: add
   one sentence to F9.
7. **Omission (F2/F3):** 76 OAF genes sit in root OG0000011, which also contains 2 *H. microstoma* and 13 *M. corti*
   genes - orthology does not confine the family to Taeniidae-restricted orthogroups (orthology SUMMARY §4). Add one
   sentence next to "not detected outside Taeniidae".

## Omissions a referee would notice (ranked)
1. OG0000011 (76 OAF genes) is not Taeniidae-restricted (above). 2. Locus caller finds 50/71 curated OAF loci.
3. OAF_all monophyletic in only 4/7 tree runs. 4. Floor-sensitivity: a 25-bit floor calls 2 *M. corti* OAF genes; human
unit at 31.8 vs floor 32. 5. L084/L060 support from one egg library only. 6. *T. multiceps* oncosphere activation and
the *H. microstoma* paper link unverified; comparator runs capped (team_expression §10). 7. Of the 42 OAF genes, 13
have a *T. multiceps* orthologue maximal in a non-oncosphere stage. 8. Stratified lineage-specificity OR 0.247
(0.118-0.514) and the oncA-kept OR 2.70 (1.24-5.23) are unreported. 9. Negative control extrapolates to ~110 loci
(~37 clean) per genome. 10. 19 of the 71 WBPS OAF loci are uncurated round-1 additions. 11. The non-interpretable Peru
genotype-2 library has 0/15 H69Y reads. 12. Egg spliced classes are on WBPS19 models (TsM_001169900 "single exon"
though its selected model has 3 RNA-supported introns). 13. The 32 "strong" egg genes are dominated by housekeeping
genes; the spliced threshold does not cover cross-library contamination. 14. TSOL18 cyst TPM is flagged unreliable in
its own table. 15. In egg rep1 intergenic fragments are spliced more often (1.02 %) than CDS-exon fragments (0.79 %).

## Response table, summary, owner decisions
132/132 ids, decisions and WPs equal to the triage; all evidence paths exist. Sample of 40 (15 WP-E/WP-I `done` +
25 drawn with `random_state=20261212`): no `done` found to be only partly done; numbers reproduce. Minor: R2-22 says
"12 non-taeniid genomes" (5 are proteome-only); R1-34 calls TsM_000308000 a "non-member" (it remains a
family_associated_noFnIII member row); R2-12 omits "supported in part 1"; R1-33 "14/14 OAF" is the round-0 call.
R3-28 verified (manifest of 10:59:55 holds the SHA of the 10:59:54 SYNTHESIS.md; at 10:52 I had caught a stale
manifest mid-run). `response_summary.md`: 14 numbers checked, all correct. `owner_decisions.md` agrees with
`docs/COMMIT_PLAN.md` (order, tag, commands); note `--check --code-only` currently reports 1 difference
(config/paths.README.md, a doc), so the plan's "expect 0" needs a manifest refresh.

## Integrity
Driver PID 1132378 alive (18 h 57 m at 10:47). No file in `workflow/03_search`, `04_loci`, `07_run`, `data/loci`
changed after 08:30; in `data/search` only the running dataset's log/steps. Code-manifest check: 0 drift in the
three driver directories. git: 0 deleted tracked files; 13 modified legacy tracked files; the whole v2 tree is
untracked. Absolute paths: only executable hits are the legacy `scripts/run_mmseqs_gpu.sh` and
`scripts/build_mmseqs_db.sh` (/home/berg/bin/mmseqs fallback). `egg_detected`: no live use. Tests: 274 passed,
3 skipped, 0 failed when run per suite (a single combined invocation fails collection: conftest name clash); module 11
tests 188 + 17 passed at 10:56 during its re-run. `run_all.sh --list/--dry-run`: run, nothing executed, 18 stages
incl. 12 (provisional), 13, 14, 11a, commands present, 0 missing inputs.

## Not checked
Byte-identity of two module-11 runs (would write results); the round-0 circular OR 9.24 (rows deleted); literature
citations in owner_decisions (no web access); full-data manifest check (`--check` without `--code-only`: hashing GB
inputs); N50 of the other assemblies; crossasm "present" counts for the Peru assemblies were accepted by difference.
