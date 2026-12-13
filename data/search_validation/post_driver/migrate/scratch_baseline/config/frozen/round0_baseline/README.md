# Frozen round-0 baseline of the integration module (static, tracked inputs of `workflow/11_integration`)

These files are **inputs**, never outputs: nothing in the repository writes them. They are byte copies made on
2026-12-12 (revision round 2, work package WP2-D, review points S3-01 / S3-02) of files that until then lived either in
a referee's scratch directory excluded by `.gitignore` (`reviews/**/scratch/`) or inside the output tree of module 11
(`results/integrated/`, which a clean run must be able to start from empty; `results/integrated/work/` is also
git-ignored). Every module-11 step that reads one of them checks its sha256 against `SHA256SUMS` first and stops with
an error on any mismatch (`workflow/11_integration/intlib.py`, `frozen()`). Do not edit these files; if a baseline
ever has to change, that is a scientific decision of the integration lead, recorded here with old and new checksum.

| file | origin (byte copy of) | read by |
|---|---|---|
| `key_numbers.tsv` | `reviews/round1/reviewer3/scratch/repo/results/integrated/key_numbers.tsv`: the round-0 key-number table (316 keys) as reported before revision round 1; reviewer 3 of round 1 re-ran the round-0 module in a full copy of the repository (`scratch/repo`, files dated 2026-12-11 22:06) and confirmed it byte-identical to the reported table (`reviews/round1/reviewer3/review.md`, table row 1). md5 `996398e0440acb5ea3c4070694466438` | `08_key_numbers.py` (`key_numbers_removed.tsv`, `key_numbers_changes.tsv`, `withdrawn_r0__*` keys), `10_render_synthesis.py` (section 6, `old_vs_new.tsv` column `old_source`) |
| `consistency_issues.tsv` | `reviews/round1/reviewer3/scratch/repo/results/integrated/consistency_issues.tsv` (same snapshot; the round-0 cross-module audit). md5 `c0ef225baca644298154d3e3c9bc8e50` | `08_key_numbers.py` (`consistency_items_round0_distinct`, `consistency_rows_round0`) |
| `superseded_round0/` (5 files) | `results/integrated/superseded_round0/` as of 2026-12-12 13:30 (withdrawn candidate tiers and the frozen round-0 master; provenance and md5 in `superseded_round0/README.md`) | `08_key_numbers.py` (`candidate_tier_counts.tsv`: key `withdrawn_r0__tier1_oaf`); `00_static_inputs.py` copies the directory, verified, into the output tree (`results/integrated/superseded_round0/`, where `workflow/06_expression/17_egg_evidence_classes.py` and the integration manifest expect it) |
| `adhesion_families.tsv.before_integrin_merge` | `results/integrated/work/adhesion_families.tsv.before_integrin_merge` (the `config/adhesion_families.tsv` row set before the round-1 integrin merge; see `workflow/11_integration/README.md`, "Changes made outside this module's directories") | `00_static_inputs.py` copies it, verified, to `results/integrated/work/` (listed in `manifests/integration_outputs.tsv`) |

Checksums: `SHA256SUMS` (`sha256sum -c SHA256SUMS` in this directory). This directory must not be git-ignored
(`git check-ignore -v config/frozen/round0_baseline/key_numbers.tsv` prints nothing).
