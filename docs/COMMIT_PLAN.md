# Commit plan for the v2 tree after the checkpoint commit — PROPOSAL (round 2, S3-06 / S3-05)

**The repository owner approves and runs every git command below. No agent runs `git add`, `git commit` or `git tag`.**
Status 2026-12-12 15:45 (WP2-D, `d2_smoke_hygiene`): the owner made the checkpoint commit `db8a989` (12 Dec 13:22,
branch `redesign`) that tracks the whole v2 tree as it stood before round 2. This plan covers what has changed since.

## State at the close of round 2 (final integration, 2026-12-13) - read this first

* Checkpoint commits exist: `db8a989` (tag `round1-closed`) and `089b61f` (13 Dec 11:23, orchestrator, work in progress).
  Everything written after 11:23 (final four-assembly join, phase-B outputs, migration, keyed documents, final verify
  stamp) is uncommitted; refresh the candidate list with `python -B workflow/repo_tools/commit_candidates.py`
  (the verify pass of `workflow/regenerate_all.sh` already runs it) and check `git add -n -A` against
  `manifests/repo_commit_candidates.tsv`.
* The production search has ended and the `_next` locus code is MIGRATED (ruling 14): `workflow/03_search`,
  `workflow/04_loci`, `workflow/07_run` now carry the path rewrite and the fixed-rule code; the old code is in
  `workflow/04_loci/superseded_production_evalue/`; `manifests/search_code_manifest.tsv` was rewritten and
  `write_search_code_manifest.py --check` reports no difference. The section "Safety while the production search
  runs" below is history.
* `results/loci_validation/` is back at its tracked path (the 202 deletions are gone); the row "resolve first" of the
  table below is resolved.
* RESOLVE BEFORE COMMITTING: `manuscript/sections/01_introduction_refs.tsv` (writing team) contains local attachment
  paths under the home directory; `manifests/repo_abs_paths_exceptions.tsv` has a TEMPORARY row for it - fix the file,
  delete the row.
* Suggested commits (owner / orchestrator; no push): (1) code + tests + config/frozen (freeze 2) + workflow tables;
  (2) results, manifests (stamp, timings, accessions, deposit manifest, search-code manifest); (3) reviews/round2 and
  the keyed documents; (4) figures / tables / manuscript by their teams; then tag (e.g. `round2-closed`).
  Separate later commit: `bash workflow/repo_tools/relocate_legacy_2024.sh --execute --verify` (owner approval).
* Smoke bundle: see `reviews/round2/implementation/team_final_integration.md` section 9.

## Safety while the production search runs

* `git add` and `git commit` only read working-tree files and write inside `.git/`; they never touch
  `workflow/03_search`, `workflow/04_loci`, `workflow/07_run`, `data/search` or `data/loci`. The driver calls git only
  for an informational line in `logs/versions.txt` (`git rev-parse HEAD`, `git status --porcelain`), which is not part
  of the resume fingerprint.
* **Do not** run `git checkout`, `switch`, `stash`, `reset`, `rebase`, `rm`, `mv` or `clean` while
  `data/search/driver.pid` is alive: they rewrite files the driver still reads.

## What has changed since `db8a989`

`manifests/repo_commit_candidates.tsv` (written by `python -B workflow/repo_tools/commit_candidates.py`; read-only git
commands, no `git add -n`) lists every path with `status` (new / modified / deleted / typechange), `bytes`, `owner`
(best effort, from the round-2 ownership) and a `recommendation`. Regenerate it immediately before committing: the
teams are still writing. State at 15:43:

* **1,403 paths, 172.8 MB**: 1,026 new, 174 modified, 202 deleted, 1 type change.
* By recommendation: **commit** 1,104 paths / 82.3 MB; **too large - deposit** 5 / 73.1 MB; **scratch** 91 / 17.3 MB;
  **commit (check)** 1; **resolve first** 202.
* By owner (paths / MB): figures team 406 / 47.0; WP2-E 486 / 31.4; WP2-B 116 / 39.4; module owner
  (`results/xspecies_expression`) 11 / 31.6; WP2-C 98 / 14.7; WP2-D 139 / 6.4 (+ 71 shared with the wording team);
  WP2-A 17 / 1.0; legacy banners 24 / 0.4; review round 2 35 / 0.3.

To decide before the commit (none of these is in `.gitignore`, because the owners still write them):

| path | MB | why | proposal |
|---|---:|---|---|
| `results/xspecies_expression/tsol_orthologue_stage_evidence.tsv` | 18.2 | > 10 MB (repository policy) | deposit; add to `.gitignore` |
| `tables/draft/TableS26.tsv` | 16.0 | > 10 MB, figures team draft | deposit or compress; owner decides |
| `results/read_based/collapsed_regions_genomewide.tsv` | 13.8 | > 10 MB (WP2-B) | deposit; add to `.gitignore` |
| `results/xspecies_expression/tsol_stage_evidence_digest.tsv` | 13.1 | > 10 MB | deposit; add to `.gitignore` |
| `results/read_based/variants_family_loci.tsv` | 12.0 | > 10 MB (WP2-B) | deposit; add to `.gitignore` |
| `workflow/18_figures/tests/out/` (91 files) | 17.3 | test outputs of the figures team | `.gitignore` line `workflow/18_figures/tests/out/` once the team confirms they are not reference files |
| `results/orthology/adhesion_enrichment_tests.tsv` | 0.0 | regular file in `db8a989`, now a symlink | check the link target is inside the repository, then commit |
| `results/loci_validation/` (202 deletions) | — | moved to `results/loci/loci_validation/` at 13:26; module 11 still reads the old path (9 failing tests) | **resolve first**: repoint module 11 (or move back), then commit the deletions together with the additions so git records renames |

**Ignored in round 2** (appended to `.gitignore`; `git ls-files -ci --exclude-standard` = 0, i.e. no tracked file is
affected; none of `config/frozen/**`, `tests/smoke/**`, `manifests/*.tsv` except the long-ignored
`manifests/rnaseq_est_records.tsv`, `workflow/**` is ignored — `git check-ignore --no-index` on every file):
`results/integrated/gene_models/work/` (64 files, 34 MB of tool caches and logs with machine paths; reviewer S3-06),
`*.lock` (transient lock files, e.g. `results/loci_next/r2_key_numbers.tsv.lock`; no lock file is tracked),
`results/expression/splice_evidence/junctions_genomewide.tsv.gz` (30.7 MB). Never committed, as before: `data/**`
except the provenance whitelist (the smoke bundle `data/smoke/*.tar.xz` is a deposit item), `results/integrated/work/`,
the > 10 MB tables listed at the top of `.gitignore`, `config/paths.local.yml`, `reviews/**/scratch/`, byte-code.
Notable ignored items with sizes and destinations: `manifests/repo_ignored_notable.tsv`. Checked: no `__pycache__`,
`.pyc`, BAM/SAM, key/credential file or file > 50 MB among the candidates.

## Order of the next commits (owner; after the other teams have finished and the final regeneration has run)

    python -B workflow/repo_tools/commit_candidates.py              # refresh; no 'resolve first' / 'too large' / 'scratch' left
    python -B workflow/repo_tools/write_search_code_manifest.py --check   # 0 differences for the driver's code
    python -B workflow/repo_tools/abs_path_audit.py --check         # no machine path outside manifests/repo_abs_paths_exceptions.tsv
    make smoke-bundle && make smoke                                  # re-cut the smoke bundle on the final state (docs/REPRODUCE.md)
    pytest                                                           # default collection green

1. **Repository tooling and documentation**: `.gitignore`, `Makefile`, `README.md`, `CITATION.cff`, `ENVIRONMENTS.md`,
   `LICENSE-DATA.md`, `docs/`, `envs/`, `config/` (incl. `config/frozen/`), `workflow/lib/`, `workflow/repo_tools/`,
   `tests/` (incl. `tests/smoke/`), `manifests/` (incl. `search_code_manifest.tsv`, `repo_*`). About 1 MB.
2. **Workflow code per module** (`workflow/` except the above), after the pending patches of
   `reviews/round2/implementation/wp2d_parts/patches/` have been applied or rejected. About 31 MB (of which 6 MB
   gene-model inputs of WP2-C and the figure-test outputs, if kept).
3. **Results, tables and figures of the final regeneration** (`results/`, `tables/`, `figures/`, the small
   `data/` provenance files), together with the resolution of `results/loci_validation/`. About 135 MB before the
   five > 10 MB tables are moved to the deposit.
4. **Review round 2** (`reviews/round2/`).
5. **Tag the frozen state** (S3-05): `git tag -a v2-freeze-<YYYY-MM-DD> -m "frozen state of the manuscript numbers
   (freeze <id>, config/frozen/VERSION)"`; the code-availability statement cites this tag. Record the tag in
   `tests/smoke/BUNDLE.tsv` by re-cutting the bundle at the tag (`make smoke-bundle`, then commit `tests/smoke/`).

**Legacy relocation: a separate commit, run by the owner after 1-4** (the script refuses while moved or edited files
are uncommitted; it stages but never commits):

    bash workflow/repo_tools/relocate_legacy_2024.sh                # dry run: 19 moves, the files it writes
    bash workflow/repo_tools/relocate_legacy_2024.sh --execute --verify
    git commit -m "Move the 2024 BLASTX pipeline to legacy/2024 (S3-12)"

**After the production driver has finished** (`data/search/driver.pid` gone; a separate commit):

    python -B workflow/repo_tools/rewrite_abs_paths.py --only 'workflow/03_search/*' --only 'workflow/07_run/*'   # review the diff (6 files, 8 lines)
    python -B workflow/repo_tools/rewrite_abs_paths.py --apply --quiet --allow-driver-dirs --only 'workflow/03_search/*' --only 'workflow/07_run/*'
    python -B workflow/repo_tools/write_search_code_manifest.py      # re-fingerprint (the rewrite changes 6 driver files)
    python -B workflow/repo_tools/abs_path_audit.py --check
    git commit -m "Driver directories: machine paths through config/paths.yml (R3-02, S3-23)"

and add the two missing packages to env `adhesome` (S3-23; never while the driver runs, it uses this environment):

    conda install -n adhesome --dry-run --freeze-installed -c conda-forge -c bioconda minimap2=2.28 pyyaml=6.0.2
    conda install -n adhesome --freeze-installed -c conda-forge -c bioconda minimap2=2.28 pyyaml=6.0.2
    python -B workflow/repo_tools/sync_envs.py --write && python -B workflow/repo_tools/sync_envs.py --check

Then `make integration-clean` without `--skip-mapping` and the pyyaml test (`tests/v2/test_repo_paths.py`) run instead
of skipping; commit the refreshed locks in `envs/`.
