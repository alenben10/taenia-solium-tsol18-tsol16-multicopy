#!/usr/bin/env python3
"""ONE-TIME snapshot of the round-0 integration tables that WP-E replaces (not part of run_all.sh).

Other agents regenerate results/integrated/*.tsv and SYNTHESIS.md during revision round 1, so the round-0
state that this work package compares against (candidate tiers, the master table's model_used and topology
columns, the F6/F7 text of SYNTHESIS.md) is frozen here with md5 and mtime of each source.
Refuses to overwrite an existing snapshot unless --force is given.
Integration phase 2: the candidate-tier tables were moved to results/integrated/superseded_round0/ (read from there).
"""
import argparse, hashlib, shutil, sys, time
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent / "inputs_round0"
SRC = ROOT / "results/integrated"
MASTER_COLS = ["gene_id", "locus_id_module10", "named_antigen", "model_used", "model_quality_flags",
               "protein_length", "curated_protein_length", "curated_sp", "sp_deepsig", "sp_tmbed", "n_sp_tools",
               "sp_call", "gpi_call", "topology_class", "surface_candidate", "sp_effective",
               "surface_candidate_effective", "oaf_loci_module10", "oaf_existing_model_class", "oaf_model_tier",
               "oaf_locus_completeness", "oaf_pseudogene_flag", "host_similarity_class"]


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--force", action="store_true"); a = ap.parse_args()
    if (OUT / "MANIFEST.tsv").exists() and not a.force:
        sys.exit("snapshot exists; use --force to overwrite")
    OUT.mkdir(exist_ok=True)
    rows = []
    for name in ("candidate_tiers.tsv", "candidate_tier_counts.tsv", "SYNTHESIS.md"):
        src = SRC / "superseded_round0" / name if name.startswith("candidate_tier") else SRC / name
        shutil.copyfile(src, OUT / name)
        rows.append((name, str(src.relative_to(ROOT)), md5(src),
                     time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(src.stat().st_mtime)), "full copy"))
    m = pd.read_csv(SRC / "tsol_adhesome_master.tsv", sep="\t", low_memory=False)
    cols = [c for c in MASTER_COLS if c in m.columns]
    m[cols].to_csv(OUT / "master_round0_model_columns.tsv", sep="\t", index=False, na_rep="NA")
    p = SRC / "tsol_adhesome_master.tsv"
    rows.append(("master_round0_model_columns.tsv", "results/integrated/tsol_adhesome_master.tsv", md5(p),
                 time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(p.stat().st_mtime)), "columns: " + ",".join(cols)))
    pd.DataFrame(rows, columns=["snapshot_file", "source", "source_md5", "source_mtime", "content"]).to_csv(
        OUT / "MANIFEST.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
