#!/usr/bin/env python3
"""Per-gene table of the T. solium (tsol_wbps) host-interface panel genes.

    python -I workflow/14_host_interface/21_panel_tsol_genes.py \
        [--oaf-members results/antigen_family/proteome_family_members.tsv] \
        [--onca-like results/antigen_family/proteome_oncA_like.tsv]

One row per gene that is a member of >= 1 panel family (results/host_interface/panel_membership_all_species.tsv).
Columns: panel families/groups; Pfam architecture (all clan-resolved GA domains, N->C) and Inhibitor_I29
(PF08246) presence; length, initiator Met; uniform topology (hilib.uniform_topology: DeepSig SP and its end,
PredGPI score, GPI call, Kyte-Doolittle TM count/segments, topology class, secreted / GPI / membrane flags);
orthology (results/orthology/tsol_gene_orthology.tsv: og, hog_N0, phyletic_class, phyletic_class_robust, n_species,
CAFE expansion flag); host similarity (results/orthology/tsol_host_similarity.tsv); adhesome membership
(results/integrated/tsol_adhesome_master.tsv, row_type adhesome_gene: in_permissive, in_strict, in_strict_uniform);
OAF / oncA-like membership (INPUT tables) and the T. solium reconciliation (canonical_member); expression:
TPM and salmon read counts in each egg library (SRR14668032, SRR14668033), max and median TPM over the 31 non-egg
(cyst/scolex) libraries of manifests/rnaseq_samples.tsv (included == yes), and every mean_TPM__* column of
results/expression/gene_stage_summary.tsv. No egg-specificity call is made here (agent C owns that definition).
Output: results/host_interface/panel_tsol_genes.tsv (+ panel_tsol_genes.run.json).
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hilib  # noqa: E402

REPO = hilib.REPO
OUT = REPO / "results" / "host_interface"
EGG = ["SRR14668032", "SRR14668033"]
TAG = "tsol_wbps"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--oaf-members", default=str(REPO / "results/antigen_family/proteome_family_members.tsv"))
    ap.add_argument("--onca-like", default=str(REPO / "results/antigen_family/proteome_oncA_like.tsv"))
    ap.add_argument("--reconciliation", default=str(REPO / "results/integrated/antigen_family_reconciliation.tsv"))
    a = ap.parse_args()
    mem = [r for r in hilib.read_tsv(OUT / "panel_membership_all_species.tsv") if r["species_tag"] == TAG]
    fams, groups = defaultdict(list), defaultdict(list)
    for r in mem:
        fams[r["gene_id"]].append(r["family_id"])
        if r["panel_group"] not in groups[r["gene_id"]]:
            groups[r["gene_id"]].append(r["panel_group"])
    doms = hilib.load_domains(TAG)
    prot = hilib.proteome(TAG)
    ds, gpi = hilib.topology_inputs(TAG)
    orth = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/orthology/tsol_gene_orthology.tsv")}
    hsim = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/orthology/tsol_host_similarity.tsv")}
    master = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/integrated/tsol_adhesome_master.tsv")
              if r["row_type"] == "adhesome_gene"}
    ref = hilib.membership_inputs(Path(a.oaf_members), Path(a.onca_like))
    recon = {r["gene_id"]: r for r in hilib.read_tsv(Path(a.reconciliation))}
    samples = hilib.read_tsv(REPO / "manifests/rnaseq_samples.tsv")
    nonegg = [s["run"] for s in samples if s["included"] == "yes" and s["stage_group"] != "egg"]
    tpm = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/expression/salmon_gene_tpm.tsv")}
    cnt = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/expression/salmon_gene_counts.tsv")}
    missing_lib = [s for s in nonegg + EGG if s not in next(iter(tpm.values()))]
    if missing_lib:
        raise SystemExit(f"libraries missing from the TPM matrix: {missing_lib}")
    stage = {r["gene_id"]: r for r in hilib.read_tsv(REPO / "results/expression/gene_stage_summary.tsv")}
    stage_cols = [c for c in next(iter(stage.values())) if c.startswith("mean_TPM__")]
    rows = []
    for g in sorted(fams):
        sid, seq = prot[g]
        t = hilib.uniform_topology(sid, seq, ds, gpi)
        o, h, m, rc = orth.get(g, {}), hsim.get(g, {}), master.get(g), recon.get(g, {})
        e = tpm.get(g)
        nonegg_tpm = [float(e[s]) for s in nonegg] if e else []
        row = dict(gene_id=g, families=";".join(fams[g]), panel_groups=";".join(groups[g]),
                   pfam_architecture=hilib.architecture_string(doms.get(g, [])),
                   has_inhibitor_I29_PF08246="yes" if any(x["pfam_acc"] == "PF08246" for x in doms.get(g, [])) else "no",
                   protein_length=len(seq), starts_with_met=int(seq[:1] == "M"), **t,
                   secreted_call="yes" if t["topology_class_uniform"] == "secreted" else "no",
                   gpi_anchored_call="yes" if t["topology_class_uniform"] == "gpi_anchored" else "no",
                   membrane_call="yes" if t["n_tm_kd"] >= 1 else "no",
                   og=o.get("og", "NA"), hog_N0=o.get("hog_N0", "NA"), phyletic_class=o.get("phyletic_class", "NA"),
                   phyletic_class_robust=o.get("phyletic_class_robust", "NA"), n_species=o.get("n_species", "NA"),
                   expansion_flag=o.get("expansion_flag", "NA"),
                   host_similarity_class=h.get("host_similarity_class", o.get("host_similarity_class", "NA")),
                   host_best_hit=o.get("host_best_hit", "NA"), host_best_hit_symbol=h.get("host_best_hit_symbol", "NA"),
                   host_pident=h.get("host_pident", "NA"), host_qcov=h.get("host_qcov", "NA"),
                   host_evalue=h.get("host_evalue", "NA"),
                   in_adhesome_permissive=int(float(m["in_permissive"])) if m else 0,
                   in_adhesome_strict=int(float(m["in_strict"])) if m and m["in_strict"] not in ("", "NA") else 0,
                   in_adhesome_strict_uniform=(int(float(m["in_strict_uniform"])) if m and m["in_strict_uniform"] not in ("", "NA") else 0),
                   adhesome_families=(m["families"] if m else ""),
                   oaf_member_input="yes" if g in ref["OAF"].get(TAG, set()) else "no",
                   onca_like_member_input="yes" if g in ref["oncA_like"].get(TAG, set()) else "no",
                   oaf_canonical_member_reconciliation=rc.get("canonical_member", ""),
                   **{f"TPM_{s}": (e[s] if e else "NA") for s in EGG},
                   **{f"reads_{s}": (cnt[g][s] if g in cnt else "NA") for s in EGG},
                   max_TPM_31_nonegg_libraries=(round(max(nonegg_tpm), 3) if e else "NA"),
                   median_TPM_31_nonegg_libraries=(round(statistics.median(nonegg_tpm), 3) if e else "NA"),
                   **{c: stage.get(g, {}).get(c, "NA") for c in stage_cols})
        rows.append(row)
    cols = list(rows[0].keys())
    hilib.write_tsv(OUT / "panel_tsol_genes.tsv", rows, cols)
    run = dict(script="workflow/14_host_interface/21_panel_tsol_genes.py", n_genes=len(rows),
               n_nonegg_libraries=len(nonegg), nonegg_libraries=nonegg, egg_libraries=EGG,
               oaf_members=dict(path=hilib.rel(a.oaf_members), md5=hilib.md5(Path(a.oaf_members))),
               onca_like=dict(path=hilib.rel(a.onca_like), md5=hilib.md5(Path(a.onca_like))),
               reconciliation=dict(path=hilib.rel(a.reconciliation), md5=hilib.md5(Path(a.reconciliation))),
               inputs={hilib.rel(REPO / p): hilib.md5(REPO / p) for p in (
                   "results/host_interface/panel_membership_all_species.tsv", "results/orthology/tsol_gene_orthology.tsv",
                   "results/orthology/tsol_host_similarity.tsv", "results/integrated/tsol_adhesome_master.tsv",
                   "results/expression/salmon_gene_tpm.tsv", "results/expression/salmon_gene_counts.tsv",
                   "results/expression/gene_stage_summary.tsv")})
    (OUT / "panel_tsol_genes.run.json").write_text(json.dumps(run, indent=2, sort_keys=True) + "\n")
    print(f"{len(rows)} T. solium panel genes; {len(nonegg)} non-egg libraries")
    return 0


if __name__ == "__main__":
    sys.exit(main())
