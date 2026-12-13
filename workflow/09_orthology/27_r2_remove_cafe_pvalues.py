#!/usr/bin/env python
"""27_r2_remove_cafe_pvalues.py - removes the CAFE5 p-value columns from the two module-09 tables that carry them
(final integration, 2026-12-13; ruling S3-14: no p, q or z value of a comparison of loci, families or species in any
current output; the same treatment as module 12's 56_remove_pvalues.py).

  results/orthology/expansions.tsv           cafe_family_p, tsol_branch_p, taeniid_path_min_p_increase removed
  results/orthology/tsol_gene_orthology.tsv  the same three columns removed

The CAFE5 p-values were used only to NOMINATE orthogroups for the manual artefact checks (R3-38: no CAFE-based expansion
call is reported); the nomination outcome is kept (expansion_flag, expansion_artefact_check, tsol_branch_change,
taeniid_path_change, the copy-number columns). Every other column and every row stays byte-identical (the tables are
rewritten from their raw text, not through a typed round trip).

Idempotent: the original of each table (with the p columns) is copied ONCE to
results/orthology/superseded_r2_pvalues/<name>.with_cafe_pvalues.tsv and every later run starts from that copy, so a
re-run is a byte-level fixed point. If 09_expansions_and_gene_table.py (OrthoFinder / CAFE layer, never re-run by the
regeneration) is ever re-run, delete the copies first so that they are refreshed. Log (one row per table and column):
results/orthology/superseded_r2_pvalues/r2_cafe_pvalue_removal_log.tsv.

Usage (repository root; conda env adhesome; seconds, 1 thread):
    nice -n 10 python -I -B workflow/09_orthology/27_r2_remove_cafe_pvalues.py
"""
from __future__ import annotations

import shutil
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ORTH = REPO / "results" / "orthology"
SUP = ORTH / "superseded_r2_pvalues"
TABLES = ("expansions.tsv", "tsol_gene_orthology.tsv")
DROP = ("cafe_family_p", "tsol_branch_p", "taeniid_path_min_p_increase")


def main() -> int:
    SUP.mkdir(parents=True, exist_ok=True)
    log = ["table\tcolumn\taction\toriginal_copy\tnote"]
    for name in TABLES:
        cur = ORTH / name
        orig = SUP / name.replace(".tsv", ".with_cafe_pvalues.tsv")
        if not orig.exists():
            hdr = cur.open(encoding="utf-8").readline().rstrip("\n").split("\t")
            if not set(DROP) & set(hdr):
                raise SystemExit(f"27: {cur} has none of {DROP} and no original copy exists in {SUP}")
            shutil.copy2(cur, orig)
        lines = orig.read_text(encoding="utf-8").split("\n")
        hdr = lines[0].split("\t")
        keep = [i for i, c in enumerate(hdr) if c not in DROP]
        gone = [c for c in hdr if c in DROP]
        out = []
        for ln in lines:
            if ln == "":
                out.append(ln)
                continue
            f = ln.split("\t")
            if len(f) != len(hdr):
                raise SystemExit(f"27: {orig.name}: a row has {len(f)} fields, the header {len(hdr)}")
            out.append("\t".join(f[i] for i in keep))
        new = "\n".join(out)
        if not cur.exists() or cur.read_text(encoding="utf-8") != new:
            cur.write_text(new, encoding="utf-8")
        for c in gone:
            log.append(f"results/orthology/{name}\t{c}\tremoved\t{orig.relative_to(REPO).as_posix()}\t"
                       "CAFE5 p-value, used only to nominate orthogroups for the manual artefact checks (R3-38); "
                       "ruling S3-14: no p value of a comparison of families or species in a current output")
        print(f"27: {name}: removed {', '.join(gone)}; {len(out) - 1} lines")
    lp = SUP / "r2_cafe_pvalue_removal_log.tsv"
    txt = "\n".join(log) + "\n"
    if not lp.exists() or lp.read_text(encoding="utf-8") != txt:
        lp.write_text(txt, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
