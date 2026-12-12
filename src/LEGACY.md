# SUPERSEDED — 2024 pipeline, kept for provenance

`src/` belongs to the 2024 BLASTX pipeline (version 1.0.0; commits c7b3960…d812e27, no tag): BLAST XML/MMseqs2 TSV parsing, HSP filters, family keyword matching, raw metrics and reference-DB preparation (`config.py` reads `config/parameters.json`).
It is **not** used by the v2 study, which is in `workflow/` (stages 00–14; tests in `tests/v2` and
`workflow/*/tests`). No v2 script imports or calls anything here (checked 2026-12-12 with
`grep -rn "from src|from analysis|scripts/run_|config/parameters.json" workflow tests/v2`).

Kept unchanged so that the 2024 results stay reproducible. It will be moved to `legacy/2024/src/` in
revision round 2 (review point R3-34). What is legacy, why it is kept and what the move has to fix:
[`docs/LEGACY.md`](../docs/LEGACY.md). Its tests run only with `ADHESOME_RUN_LEGACY=1` or by explicit path
([`tests/README.md`](../tests/README.md)).

Legacy files that cannot carry a banner (JSON has no comments): `config/parameters.json`, `data/datasets.json`.
