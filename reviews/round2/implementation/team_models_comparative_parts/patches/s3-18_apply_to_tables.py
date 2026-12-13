#!/usr/bin/env python3
"""S3-18 interim: apply to the two module-13 tables exactly what s3-18_08_stage_analysis.patch makes
workflow/13_xspecies_expression/08_stage_analysis.py write (the patch is NOT applied: 08 was modified by another team
at 13:38 on 12 Dec). Idempotent. Pre-change copies: results/xspecies_expression/superseded/r2_*.
Run from the repository root: python3 reviews/round2/implementation/team_models_comparative_parts/patches/s3-18_apply_to_tables.py"""
from pathlib import Path
import pandas as pd
X = Path("results/xspecies_expression")
b = pd.read_csv(X / "family_vs_baseline.tsv", sep="\t", dtype=str, keep_default_na=False)
b = b.drop(columns=[c for c in b.columns if c.startswith("fisher_p")])
b["note"] = b["note"].str.replace("gene-set composition test conditional on DESCRIPTIVE per-gene calls; it does not model ",
                                  "counts of DESCRIPTIVE per-gene calls (no test; round 2, S3-18); they do not model ", regex=False)
b.to_csv(X / "family_vs_baseline.tsv", sep="\t", index=False)
d = pd.read_csv(X / "definitions.tsv", sep="\t", dtype=str, keep_default_na=False)
d = d[d.term != "family_vs_baseline Fisher p"]
d.loc[d.term == "call: oncosphere_enriched", "definition"] = (
    "'oncosphere-enriched': onc_tpm >= 1 and log2_onc_enrichment >= 1, i.e. two-fold over every other stage (pseudocount 1); "
    "one library per stage (emul: two non-activated oncosphere libraries); descriptive, not a tested difference. For egra the "
    "same rule compares the activated-oncosphere library with the only (egg-containing adult) library and is written "
    "'expressed in activated oncospheres'; the tmul oncosphere library is hatched oncospheres (activation not stated)")
d.to_csv(X / "definitions.tsv", sep="\t", index=False)
