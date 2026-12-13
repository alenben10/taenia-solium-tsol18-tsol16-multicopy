# REPORT F - the frozen synthesis template (results brief of the final study)

Agent F, 2026-12-13 07:50-08:30. COMMON_RULES kept: no git write command; nothing edited under `workflow/`, `results/`,
`figures/`, `tables/`, `config/`; `data/search*`, `data/loci*`, `results/loci_next` and both systemd units untouched (phase
B `adhesome-postdriver` active throughout; read-only reads of `results/loci_next`); no GPU; `nice -n 10`, 1 thread,
`python -B`, `-p no:cacheprovider`; no agent spawned. All work in a scratch copy of module 11
(`/tmp/claude-1000/-media-berg-ba5636bc-c880-4dcb-99bf-7ff8711e8633-taenia-solium-adhesome/90d1919d-1495-4f51-86d0-fc449d5062c5/scratchpad/f/`).

## 0. Numbers first
| item | result |
|---|---|
| template | `synthesis_template.final.md`: sections 0-9 (status; headline + title; the six claims + locus layer; detail; locus layer; withdrawn / restated + must-not list; 17 limitations; methods facts; figure/table status; pointers); 435 placeholders, 381 distinct keys (372 ok, 5 superseded_basis only in section 5, 4 pending_phase_B in gated sentences), 9 generated tables, 6 `r1old:` values (section 5 only) |
| template lint | 0 findings (allow-list: A01 extended, A26/A27/A39/A41 removed, A44-A53 added) |
| render (scratch, key table 4,243 keys) | exit 0, rendered-text check passed, 12,003 words; also rendered with all phase-B items pending and with them filled: both pass |
| tests touching the template (scratch module) | 58 passed (test_numbers_lint, test_synthesis_tables, test_audit_r1, test_key_numbers_r2) |
| strict docs lint of the rendered SYNTHESIS | 0 mismatch, 0 anchor missing, 33 stale_value candidates, all explained (NOTES section 10): 13 intended section-5 quotes, 8 same quantity under a renamed key, 12 coincidences |
| new keys | 5 (`oaf_canonical_small_antigen_incl_completed__tsol_wbps` 31; `oaf_egg_rna_evidence_coding_only__{spliced_replicated_strong,spliced_replicated,spliced_one_library}` 4/41, 1/41, 3/41; `r2_boundary_band_bits` 28-32) |
| patches (all `patch --dry-run -p1` clean at 08:24) | renderer, allow-list, step-08 keys, tests, join_loci dtype fix |

## 1. Done per brief item
1. Status block: generated table `status` (freeze id + sha256, key count by status, regeneration stamp, phase-B items, pending keys).
2. Headline / title / arrangement / family names / users paragraph (section 1), restated where rulings 10-13 or round-2 results require.
3. Claims 2.1-2.6 in triage order + 2.7 locus layer; each with supported wording, numbers by key, evidence files, strength,
   not-to-be-written; section 3 detail (boundary, recall, phylogeny, synteny, positional absence, structure, locus
   detail, named members, mixed architecture, egg table, census / host / S3-17 / S1-15, conservation, D. caninum,
   counts per gene set, nomenclature).
4. 5.1 withdrawn / restated in round 2 (23 rows incl. every item of the brief), 5.2 record rounds 0-1 (+ `old_new`
   table), 5.3 must-not list (once, in the exempt section 5).
5. Section 6: 17 limitations (triage 14 updated, no. 8 with read-based comparators; team items; REPORT_C2 section 12;
   REPORT_D questions 2/4; structure; locus layer).
6. Section 7 methods facts (versions by file, rules, provenance, accession table, freeze, regeneration, deposit, 2024 draft).
7. Section 8 figure / table status rendered from `figures/BUILD_STATUS.tsv` at render time.
8. Section 9 pointers (+ open consistency items).

## 2. Files
Created (this directory): `synthesis_template.final.md`, `synthesis_template.final.NOTES.md`,
`synthesis_template.final.{renderer,allowlist,key_numbers08,tests,join_loci_dtype}.patch`, `REPORT_F.md`.
Scratch only (safe to delete, 310 MB): `<scratch>/f/` (module copies `11_integration`, `11_integration_v1`, `orig`,
`orig2`; outputs `out0`, `out1`, `out_pend`, `out_fill`, `out_final`; lint reports; tools; `SYNTHESIS.rendered_scratch.md`).

## 3. Open issues for the lead / owner
1. Apply the five patches with the template (NOTES section 1); allow-list and template must change together.
2. `join_loci.py` latent dtype crash on the unannotated Peruvian assemblies (reproduced 07:53); R's `--pending` hides it
   in interim runs; the final run needs `synthesis_template.final.join_loci_dtype.patch` (NOTES section 7).
3. The member table still carries retired copy-number / variant text (NOTES 9.12) - R / WP2-C.
4. `WRITERS_BRIEF.md`, `FIGURE_INPUTS_HANDOVER.md` do not exist yet (pointed to).
5. Owner questions surfaced in the template: canonical small antigens 33 / 29 / 31; which record keeps the 4B name;
   whether the vaccine construct carries Y69 or H69.
6. Departures from literal ruling wording and team contradictions: NOTES sections 8 and 9.

## 4. Not verified
- The final four-assembly render (crossasm matrix and negative control not yet produced; gating tested with dummy values).
- The patches were tested together only in the scratch copy built from the in-place module of 08:12; R kept editing
  `08_key_numbers.py` (dry-run of my patch still clean at 08:24) - re-render after R's last edit.
- `11_lint_summaries.py --strict` over the module summaries (R's area; scratch shows R's in-flight claims).
- Scientific content was taken from the team reports, part reports and key definitions; numbers were spot-checked
  against source tables (TSOL18 joint estimates 4.28 [3.56-5.20] {4, 5} and 5.59 [4.04-7.76] {5-7}; Y69 0/13, 0/12,
  22/78; locus counts of all four assemblies; canonical 31; boundary band 28-32), not re-derived from raw data.
