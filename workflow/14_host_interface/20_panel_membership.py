#!/usr/bin/env python3
"""Host-interface comparator panel: per-gene membership and per-species counts in all 20 gene sets.

    python -I workflow/14_host_interface/20_panel_membership.py \
        [--oaf-members results/antigen_family/proteome_family_members.tsv] \
        [--onca-like results/antigen_family/proteome_oncA_like.tsv]

Membership (uniform for all gene sets, config/host_interface_families.tsv, column membership_expression):
  a gene is a member when its one-protein-per-gene protein carries clan-resolved Pfam-A 39.0 GA domains that
  satisfy the expression (hilib.is_member). Domain tables: full Pfam-A scans for the 15 core sets,
  clan-complete subset scans for the 5 outgroups (identical for these families, see
  results/adhesome/outgroups/clansubset_vs_full_check.tsv). evidence = pfam_ga; score = best bit score of a
  defining domain; n_domains = number of defining domains.
Topology (15 core sets only; DeepSig/PredGPI were not run on the outgroups): module-08 uniform topology
  (hilib.uniform_topology); secreted_or_membrane = DeepSig SP, or GPI (PredGPI >= 0.70 with SP), or >= 1
  Kyte-Doolittle TM segment.
Counts (same layout as results/adhesome/family_counts_by_species.tsv + row_type, busco_C, per_10k_complete_adj):
  definition 'signature' (all members) and 'signature_secreted_or_membrane' (core sets only),
  count_mode 'multilabel' (a gene counts in every family it belongs to; panel families rarely overlap).
  Reference rows (row_type = reference_from_antigen_team): OAF and oncA-like FnIII group, taken from the
  membership INPUT tables (gene sets they cover; outgroups were not assessed -> NA, not 0).
Outputs: results/host_interface/panel_membership_all_species.tsv, panel_counts_by_species.tsv,
         panel_membership.run.json (input paths + md5).
"""
from __future__ import annotations

import argparse
import json
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hilib  # noqa: E402

REPO = hilib.REPO
OUT = REPO / "results" / "host_interface"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--oaf-members", default=str(REPO / "results/antigen_family/proteome_family_members.tsv"))
    ap.add_argument("--onca-like", default=str(REPO / "results/antigen_family/proteome_oncA_like.tsv"))
    a = ap.parse_args()
    t0 = time.time()
    panel = hilib.load_panel()
    ref = hilib.membership_inputs(Path(a.oaf_members), Path(a.onca_like))
    comp = {r["species_tag"]: float(r["busco_C"])
            for r in hilib.read_tsv(REPO / "results/adhesome/outgroups/outgroup_completeness.tsv")}
    mem_rows, cnt_rows, inputs = [], [], {}
    for tag in hilib.ALL20:
        doms = hilib.load_domains(tag)
        prot = hilib.proteome(tag)
        ng = len(prot)
        topo_in = hilib.topology_inputs(tag) if tag in hilib.CORE15 else None
        inputs[tag] = dict(domain_table=str(hilib.domain_table_path(tag).relative_to(REPO)),
                           domain_table_md5=hilib.md5(hilib.domain_table_path(tag)),
                           proteome_md5=hilib.md5(hilib.proteome_path(tag)), topology=bool(topo_in))
        topo_cache = {}

        def topo_of(g):
            if topo_in is None:
                return {}
            if g not in topo_cache:
                sid, seq = prot[g]
                topo_cache[g] = hilib.uniform_topology(sid, seq, *topo_in)
            return topo_cache[g]

        def count_row(fid, tier, row_type, n, nsm, note=""):
            base = dict(family_id=fid, tier=tier, species_tag=tag, group=hilib.GROUP[tag], count_mode="multilabel",
                        proteome_genes=ng, busco_C=comp[tag], row_type=row_type, note=note)
            out = []
            for d, k in (("signature", n), ("signature_secreted_or_membrane", nsm)):
                if k is None:
                    if d == "signature_secreted_or_membrane" and topo_in is None and row_type == "panel":
                        continue   # outgroups: no topology -> row omitted
                    out.append({**base, "definition": d, "n_genes": "NA", "per_10k_genes": "NA",
                                "per_10k_complete_adj": "NA"})
                    continue
                rate = hilib.per_10k(k, ng)
                out.append({**base, "definition": d, "n_genes": k, "per_10k_genes": round(rate, 3),
                            "per_10k_complete_adj": round(rate / (comp[tag] / 100), 3)})
            return out

        for fam in panel:
            members = hilib.members(doms, fam["clauses"])
            for g in members:
                ds = doms[g]
                score, nd = hilib.member_evidence(ds, fam["clauses"])
                sid, seq = prot[g]
                t = topo_of(g)
                mem_rows.append(dict(species_tag=tag, gene_id=g, family_id=fam["family_id"],
                                     panel_group=fam["panel_group"], evidence="pfam_ga", score=round(score, 1),
                                     n_domains=nd, protein_length=len(seq), starts_with_met=int(seq[:1] == "M"),
                                     pfam_architecture=hilib.architecture_string(ds),
                                     topology_available="yes" if topo_in else "no",
                                     sp_deepsig=t.get("sp_deepsig", "NA"), gpi_call_uniform=t.get("gpi_call_uniform", "NA"),
                                     n_tm_kd=t.get("n_tm_kd", "NA"),
                                     topology_class_uniform=t.get("topology_class_uniform", "NA"),
                                     secreted_or_membrane=t.get("secreted_or_membrane", "NA")))
            nsm = sum(1 for g in members if topo_of(g).get("secreted_or_membrane") == "yes") if topo_in else None
            cnt_rows += count_row(fam["family_id"], fam["panel_group"], "panel", len(members), nsm)
        # reference rows from the antigen team's membership tables
        for name, label in (("OAF", "oncosphere_antigen_family_OAF"), ("oncA_like", "oncA_like_FnIII_group")):
            if tag in hilib.OUTGROUPS:
                cnt_rows += count_row(label, "reference", "reference_from_antigen_team", None, None,
                                      note="not assessed by the antigen-family team for this gene set")
                continue
            gs = ref[name].get(tag, set())
            unknown = sorted(g for g in gs if g not in prot)
            nsm = sum(1 for g in gs if g in prot and topo_of(g).get("secreted_or_membrane") == "yes") if topo_in else None
            cnt_rows += count_row(label, "reference", "reference_from_antigen_team", len(gs), nsm,
                                  note=(f"{len(unknown)} member ids not in the proteome: {','.join(unknown[:5])}"
                                        if unknown else ""))
        print(tag, ng, f"{time.time() - t0:.0f}s", flush=True)
    mcols = ["species_tag", "gene_id", "family_id", "panel_group", "evidence", "score", "n_domains", "protein_length",
             "starts_with_met", "pfam_architecture", "topology_available", "sp_deepsig", "gpi_call_uniform", "n_tm_kd",
             "topology_class_uniform", "secreted_or_membrane"]
    order = {f["family_id"]: i for i, f in enumerate(panel)}
    mem_rows.sort(key=lambda r: (hilib.ALL20.index(r["species_tag"]), order[r["family_id"]], r["gene_id"]))
    hilib.write_tsv(OUT / "panel_membership_all_species.tsv", mem_rows, mcols)
    ccols = ["family_id", "tier", "species_tag", "group", "definition", "count_mode", "n_genes", "proteome_genes",
             "per_10k_genes", "row_type", "busco_C", "per_10k_complete_adj", "note"]
    hilib.write_tsv(OUT / "panel_counts_by_species.tsv", cnt_rows, ccols)
    run = dict(script="workflow/14_host_interface/20_panel_membership.py",
               oaf_members=dict(path=hilib.rel(a.oaf_members), md5=hilib.md5(Path(a.oaf_members))),
               onca_like=dict(path=hilib.rel(a.onca_like), md5=hilib.md5(Path(a.onca_like))),
               panel_config_md5=hilib.md5(REPO / "config/host_interface_families.tsv"),
               topology_rules_source_md5=hilib.TOPOLOGY_SOURCE_MD5, inputs=inputs)
    (OUT / "panel_membership.run.json").write_text(json.dumps(run, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
