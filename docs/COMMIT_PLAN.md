# Commit plan for the v2 tree (R3-01, R3-35) — PROPOSAL, nothing has been committed

**The repository owner must approve and run these commands. No agent has run `git add` or `git commit`.**

## Can committing disturb the running production search?

* `git add` and `git commit` only **read** working-tree files. They write only inside `.git/` (objects, index,
  refs). They do not change, move or re-time any file under `workflow/03_search`, `workflow/04_loci`,
  `workflow/07_run`, `data/search` or `data/loci`.
* The driver calls git in one place: `run_translated_search.sh` runs `git rev-parse HEAD` and
  `git status --porcelain -- .` once per search invocation, and writes the result to `logs/versions.txt`
  (informational). This line is not part of `run.params`, so a new commit does not change the resume
  fingerprint. A search step started after the commit logs the new commit id, and that commit then really
  contains the code. If `git status` hits a concurrent `index.lock`, only that informational line is
  affected: under `set -e` a failing command substitution inside an `echo` does not abort the script.
* **Do not** run `git checkout`, `switch`, `stash`, `reset`, `rebase`, `git rm` or `git clean` while
  `data/search/driver.pid` is alive. These rewrite working-tree files that the driver reads later
  (`hsp_to_loci.py`, `loci_lib.py` and `annotate_loci.py` have not run yet for any dataset).

## What would be committed

`manifests/repo_commit_candidates.tsv` lists exactly what `git add -A` would stage under the new
`.gitignore`: path, bytes, area, whether already tracked. Regenerate it immediately before committing,
because other teams are still writing files:

    python -B workflow/repo_tools/commit_candidates.py

State at 2026-12-12T02:22:43-05:00 (before: `git add -n -A` wanted 1,302 files / 484.6 MB, plus PredGPI as an embedded repository; the 20 largest were 10–52 MB tables and DIAMOND/SAM work files):

* **After the new .gitignore:** 1543 files (13 modified tracked, 1530 new), 170.4 MB

| area | files | MB |
|---|---:|---:|
| results | 528 | 150.0 |
| data | 525 | 14.7 |
| workflow | 370 | 3.6 |
| manifests | 52 | 1.2 |
| reviews | 16 | 0.5 |
| tests | 20 | 0.3 |
| (root) | 8 | 0.0 |
| config | 4 | 0.0 |
| legacy | 13 | 0.0 |
| docs | 3 | 0.0 |
| src | 1 | 0.0 |
| analysis | 1 | 0.0 |
| scripts | 1 | 0.0 |
| notebooks | 1 | 0.0 |

Files > 5 MB that remain tracked (all < 10 MB):
* 9.4 MB  results/read_based/collapsed_regions_genomewide.tsv
* 7.4 MB  results/xspecies_expression/tsol_stage_evidence_digest.tsv
* 7.4 MB  results/expression/egg_evidence_genes.tsv
* 7.1 MB  results/orthology/tsol_gene_annotation_genomewide.tsv
* 6.6 MB  results/expression/splice_evidence/junctions_genomewide.tsv.gz
* 6.6 MB  results/xspecies_expression/tsol_orthologue_stage_evidence.tsv
* 5.2 MB  results/antigen_family/recall_vs_identity.tsv
* 5.1 MB  results/orthology/tsol_host_similarity.tsv

The 13 modified tracked files are .gitignore, README.md, CITATION.cff, environment.yml, pyproject.toml, requirements.txt, data/README.md and tests/{conftest,test_*}.py (banners, markers, GPU gate).

Ignored and notable (with size, reason and destination: deposit or regenerable):
`manifests/repo_ignored_notable.tsv`. This includes the nested PredGPI clone `data/topology/predgpi` (it
would otherwise be added as a gitlink), `results/integrated/work/`, `reviews/**/scratch/` (a full copy of the
repository), the > 10 MB tables (`de_results.tsv` 49 MB, `host_decoy_gene_effect.tsv` 52 MB, ...), the salmon
count/TPM matrices and the Pfam per-domain tables. These files are not moved, compressed or deleted;
module 11 and the figure scripts keep reading them in place. They go to the Zenodo deposit (review §7E).

## Suggested sequence (on branch `redesign`; do NOT run without the owner's approval)

    cd /media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2
    python -B workflow/repo_tools/commit_candidates.py              # refresh the list; check it
    git add -n -A | wc -l                                           # must equal the rows of the TSV

    # 1. repository hygiene (safe defaults first, so no later clone runs a GPU test)
    git add .gitignore pytest.ini conftest.py pyproject.toml tests/README.md tests/conftest.py tests/test_*.py \
            README.md environment.yml requirements.txt CITATION.cff data/README.md \
            src/LEGACY.md analysis/LEGACY.md scripts/LEGACY.md notebooks/LEGACY.md docs/
    git commit -m "Repository hygiene: safe default pytest, .gitignore for v2, legacy banners (R3-34/35/37)"

    # 2. the v2 code and configuration that the production run executes, plus its tests
    git add workflow/ config/ tests/v2/ legacy/
    git commit -m "v2 workflow code (modules 00-14), configs and tests"

    # 3. provenance manifests (incl. manifests/search_code_manifest.tsv)
    git add manifests/
    git commit -m "Manifests: data, tool versions, search code provenance (R3-01)"

    # 4. results and small data provenance records
    git add results/ data/
    git commit -m "v2 results (tidy tables, figures) and data provenance records"

    # 5. review round 1 (reports, triage; scratch is ignored)
    git add reviews/
    git commit -m "Review round 1: reports and triage"

    git status --short | wc -l                                      # expect 0 (other teams' new files aside)
    git tag -a v2-search-run-2026-12-11 -m "code of the production search started 2026-12-11T15:51:04-05:00"

Commit 2 must contain `workflow/03_search`, `workflow/04_loci` and `workflow/07_run` exactly as hashed in
`manifests/search_code_manifest.tsv`. Check before tagging:

    python -B workflow/repo_tools/write_search_code_manifest.py --check --code-only   # expect 0 differences
    for f in workflow/03_search/run_translated_search.sh workflow/03_search/lib/search_tools.py; do
      git show HEAD:$f | sha256sum; done        # must equal script_sha256 / tools_sha256 in data/search/*/logs/versions.txt

## After the run (round 2)

* Re-run `write_search_code_manifest.py --check` and compare the committed blobs with every `versions.txt`
  (all four datasets).
* Write the sha256 of `hsp_to_loci.py`, `loci_lib.py`, `annotate_loci.py`, `validate_loci.py` and
  `run_all_genomes.sh` into each `data/loci/<ds>/<ds>.params.json` (R3-01).
* Move the 2024 pipeline to `legacy/2024/` (`docs/LEGACY.md`) and replace `README.md`, `CITATION.cff` and
  `pyproject.toml` with v2 versions (R3-34).
