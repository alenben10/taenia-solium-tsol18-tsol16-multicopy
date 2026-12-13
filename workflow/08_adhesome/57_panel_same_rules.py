#!/usr/bin/env python
"""Push agent A's host-interface comparator panel through EXACTLY the adhesion-family rules (wave 2, task 3).

Input  results/host_interface/panel_counts_by_species.tsv (definitions `signature`, `signature_secreted_or_membrane`;
       outgroups only `signature`; OAF / oncA-like reference rows NA in the outgroups) and the gene-level
       results/host_interface/panel_membership_all_species.tsv (for the M. lignano 95 % cluster collapse: a cluster
       counts if ANY member gene does; for `signature_secreted_or_membrane` only members with secreted_or_membrane
       = yes count). The raw M. lignano counts recomputed from the gene table must equal the panel counts (checked).
Steps  1. counts + mlig_c95 rows -> results/adhesome/host_interface_panel.counts_mlig_c95.tsv
       2. 51_comparative_effects.py --extra-only (same library, same species policy, same stability rule: all
          denominators, M. lignano collapsed / excluded, leave-one-out, both panel definitions) with the 19-tip tree
          -> results/adhesome/host_interface_panel.{comparative_effects,call_stability,...}.tsv
       3. 51_comparative_effects.py tree on the 14-taxon OrthoFinder tree
          -> results/adhesome/host_interface_panel.tree_14taxa.tsv (+ .summary.tsv)
       4. assemble results/host_interface/panel_calls_same_rules.tsv (+ .run.json)
Restriction class (presence of >= 1 gene, definition `signature`, all gene sets with data incl. the outgroups
gsal, fhep, mgig, lgig, ctel): Taeniidae-restricted / cestode-restricted / Neodermata-restricted /
flatworm-restricted / widespread (also outside flatworms). For OAF and oncA-like the outgroups were not assessed
(NA): the class uses the 14 sets with data and says so.
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
W = R / "workflow/08_adhesome"
HI = R / "results/host_interface"
O = R / "results/adhesome"
PFX = "host_interface_panel"
TAEN = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
CEST = TAEN + ["hmic", "mcor"]
NEOD = CEST + ["sman", "fhep", "gsal"]
FLAT = NEOD + ["smed", "mlig"]
SHOW = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "fhep", "gsal", "smed",
        "mlig", "mlig_c95", "mgig", "lgig", "ctel", "hsap", "sscr"]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def restriction(n):
    pres = {t for t, v in n.items() if v == v and v > 0 and t not in ("tsol_gb", "mlig_c95")}
    if not pres:
        return "absent"
    for lab, s in (("Taeniidae-restricted", TAEN), ("cestode-restricted", CEST), ("Neodermata-restricted", NEOD),
                   ("flatworm-restricted", FLAT)):
        if pres <= set(s):
            return lab
    return "widespread (also outside flatworms)"


BEGIN, END = "<!-- B: calls under the adhesion-family rules (57_panel_same_rules.py) -->", "<!-- /B -->"


def rng(counts, tags):
    v = [int(x.split("=")[1]) for x in counts.split() if x.split("=")[0] in tags]
    return f"{min(v)}-{max(v)}" if v else "NA"


def write_summary_section(P):
    """(Re)write the section between BEGIN/END in results/host_interface/SUMMARY.md (idempotent)."""
    sig = P[P.definition == "signature"].copy()
    sec = P[P.definition == "signature_secreted_or_membrane"].set_index("family_id")
    lines = [BEGIN, "## 8. Calls under the adhesion-family rules (agent B; `panel_calls_same_rules.tsv`)", "",
             "The panel was pushed through exactly the library, species policy and stability rule used for the 22 "
             "adhesion families (`workflow/08_adhesome/57_panel_same_rules.py` -> `51_comparative_effects.py "
             "--extra-counts`): expansion = every Taeniidae value above the maximum of the other flatworms and log2 "
             "(Taeniidae / other flatworms) >= 1, retained only if it holds under all four denominators, M. lignano as "
             "95 % clusters and excluded, every leave-one-out variant and both panel definitions (`signature`, "
             "`signature_secreted_or_membrane`). Restriction class = presence over all gene sets with data, incl. "
             "G. salaris, F. hepatica and the three lophotrochozoans (definition `signature`). Dollo gain on the "
             "19-tip tree (agent A's `species_tree_20taxa.nwk`) and the 14-taxon OrthoFinder tree. No p-values.", "",
             "| family | Taeniidae | H. microstoma / M. corti | other sets | restriction class | Dollo gain (19 / 14 tips) "
             "| Taeniidae expansion under the rules | T. solium rank (Taeniidae; Taenia) |",
             "|---|---|---|---|---|---|---|---|"]
    others = ["sman", "fhep", "gsal", "smed", "mlig_c95", "mgig", "lgig", "ctel", "hsap", "sscr"]
    for r in sig.itertuples():
        c = r.counts
        hm = " / ".join(x.split("=")[1] for x in c.split() if x.split("=")[0] in ("hmic", "mcor"))
        oth = rng(c, others)
        call = f"{r.call_stable} ({r.n_pass_of_conditions})"
        rc = r.restriction_class
        if rc.startswith("Taeniidae-restricted"):        # presence pattern only; absence outside Taeniidae is not shown
            rc = rc.replace("Taeniidae-restricted", "not detected outside Taeniidae", 1)
        lines.append(f"| {r.family_id} | {rng(c, TAEN)} | {hm} | {oth} | {rc} | "
                     f"{r.dollo_gain_19tip} / {r.dollo_gain_14tip} | {call} | {r.tsol_rank_among_taeniidae}; "
                     f"{r.tsol_rank_among_taenia} |")
    exp = sig[sig.call_stable == "expanded_in_taeniids_stable"].family_id.tolist()
    restr = sig[sig.restriction_class.str.startswith(("Taeniidae", "cestode"))].family_id.tolist()
    lines += ["", f"* **Expanded in Taeniidae under the identical rules:** {', '.join(exp) if exp else 'none'} "
              "(the OAF reference row; membership = frozen round-1 antigen-family tables).",
              f"* **Lineage-restricted (detected only in cestodes or only in Taeniidae, over the sampled gene sets; not an "
              f"absence call — for the OAF see the detection limit of module 10):** {', '.join(restr)}. GP50 and the 8-kDa antigen "
              "are cestode-restricted but NOT expanded in Taeniidae by the rule: H. microstoma carries them too "
              "(GP50 41, 8-kDa 7), so the minimum Taeniidae count is not above the maximum of the other flatworms; "
              "their single Dollo gain is on the Hymenolepis + Taeniidae (GP50) or Cestoda (8-kDa) stem. Like the OAF, "
              "both are defined by cestode-seeded models (ascertainment circularity, section 6).",
              "* **Not expanded, widespread:** tetraspanins (Taeniidae 24-41 vs other flatworms 19-76 incl. "
              "M. lignano clusters; 0/232 conditions), Kunitz, C1 peptidases, fasciclin, glypican, syndecan, CD36, "
              "innexin, neurexin IV/Caspr, enolase, annexin, 14-3-3. The 'only lineage-specific innovation' statement "
              "must be limited to the 22 adhesion families (OAF); in this panel GP50 and PF05596 are cestode-level "
              "innovations with the same caveat.",
              "* Trypsin-like S1 proteases are the one panel family with a depletion candidate (190/224 conditions; "
              "not stable; hosts 119-136 genes), not pursued further here.", "", END]
    sp = HI / "SUMMARY.md"
    txt = sp.read_text()
    block = "\n".join(lines) + "\n"
    if BEGIN in txt and END in txt:
        pre, rest = txt.split(BEGIN, 1)
        post = rest.split(END, 1)[1].lstrip("\n")
        txt = pre + block + ("\n" + post if post else "")
    else:
        txt = txt.rstrip("\n") + "\n\n" + block
    sp.write_text(txt)


def main():
    pc = pd.read_csv(HI / "panel_counts_by_species.tsv", sep="\t")
    pm = pd.read_csv(HI / "panel_membership_all_species.tsv", sep="\t", dtype={"gene_id": str})
    cm = pd.read_csv(R / "data/orthology/mlig_clusters/mlig_cluster_map.tsv", sep="\t", dtype=str)
    cmap = dict(zip(cm.gene_id, cm.representative_gene_id)); ncl = len(set(cmap.values()))
    pc = pc[pc.n_genes.notna() | pc.species_tag.isin(["tsol_wbps"])]          # drop NA outgroup reference rows
    pc = pc[pc.n_genes.notna()]
    rows = []
    mm = pm[pm.species_tag == "mlig"]
    for _, r in pc[pc.species_tag == "mlig"].iterrows():
        g = mm[mm.family_id == r.family_id]
        if r.definition == "signature_secreted_or_membrane":
            g = g[g.secreted_or_membrane == "yes"]
        if r.family_id in ("oncosphere_antigen_family_OAF", "oncA_like_FnIII_group"):
            n_raw, n_c = int(r.n_genes), int(r.n_genes)          # membership tables: 0 in M. lignano
            if n_raw:
                raise SystemExit("unexpected OAF/oncA-like genes in M. lignano")
        else:
            n_raw, n_c = len(set(g.gene_id)), len({cmap.get(x, x) for x in g.gene_id})
            if n_raw != int(r.n_genes):
                raise SystemExit(f"mlig {r.family_id}/{r.definition}: {n_raw} recomputed vs {r.n_genes}")
        rr = r.copy()
        rr["species_tag"], rr["n_genes"], rr["proteome_genes"] = "mlig_c95", n_c, ncl
        rr["per_10k_genes"] = round(1e4 * n_c / ncl, 3)
        rr["per_10k_complete_adj"] = round(1e4 * n_c / ncl / (float(r.busco_C) / 100), 3)
        rows.append(rr)
    x = pd.concat([pc, pd.DataFrame(rows)], ignore_index=True)
    if "tier" not in x.columns:
        x["tier"] = x.get("row_type", "")
    cpath = O / f"{PFX}.counts_mlig_c95.tsv"
    x.to_csv(cpath, sep="\t", index=False)
    py = [sys.executable, "-I"]
    subprocess.run(py + [str(W / "51_comparative_effects.py"), "--extra-only", "--extra-counts", str(cpath),
                         "--completeness", str(O / "outgroups/outgroup_completeness.tsv"),
                         "--extra-tree", str(O / "outgroups/species_tree_20taxa.nwk"), "--out-prefix", PFX], check=True)
    t14 = O / f"{PFX}.tree_14taxa.tsv"
    subprocess.run(py + [str(W / "51_comparative_effects.py"), "tree", "--tree",
                         str(R / "results/orthology/species_tree_inferred.nwk"), "--counts", str(cpath), "--out", str(t14)],
                   check=True)
    E = pd.read_csv(O / f"{PFX}.comparative_effects.tsv", sep="\t")
    S = pd.read_csv(O / f"{PFX}.call_stability.tsv", sep="\t")
    T14 = pd.read_csv(str(t14).replace(".tsv", ".summary.tsv"), sep="\t")
    out = []
    for (f, d), xx in x.groupby(["family_id", "definition"], sort=False):
        n = dict(zip(xx.species_tag, xx.n_genes))
        e = E[(E.family_id == f) & (E.definition == d)]
        s = S[(S.family_id == f) & (S.definition == d)]
        t = T14[(T14.family_id == f) & (T14.definition == d)]
        e = e.iloc[0] if len(e) else {}
        s = s.iloc[0] if len(s) else {}
        sig = x[(x.family_id == f) & (x.definition == "signature")]
        nsig = dict(zip(sig.species_tag, sig.n_genes))
        outg_assessed = any(tg in nsig for tg in ("mgig", "lgig", "ctel", "gsal", "fhep"))
        r = dict(family_id=f, definition=d,
                 row_type=xx.row_type.iloc[0] if "row_type" in xx.columns else "",
                 counts=" ".join(f"{tg}={int(n[tg])}" for tg in SHOW if tg in n and n[tg] == n[tg]),
                 presence_pattern=e.get("presence_pattern", ""),
                 restriction_class=restriction(nsig) + ("" if outg_assessed else " (outgroups not assessed)"),
                 dollo_gain_19tip=e.get("dollo_gain_node", ""), dollo_losses_19tip=e.get("dollo_loss_branches", ""),
                 tips_used_19tip=e.get("tips_used", ""),
                 dollo_gain_14tip=t.dollo_gain_node.iloc[0] if len(t) else "",
                 dollo_losses_14tip=t.dollo_loss_branches.iloc[0] if len(t) else "",
                 legacy_call_base=s.get("call_base_collapsed", ""), candidate_call=s.get("candidate_call", ""),
                 call_stable=s.get("call_stable", ""),
                 n_pass_of_conditions=(f"{int(s['n_pass'])}/{int(s['n_conditions'])}" if len(s) else ""),
                 stable_within_this_definition=s.get("stable_within_this_definition", ""),
                 failing_conditions=str(s.get("failing_conditions", ""))[:400],
                 log2_taeniidae_vs_otherflat_per10k_collapsed=e.get("log2_taeniidae_vs_otherflat__per_10k_genes__mlig_collapsed", np.nan),
                 tsol_rank_among_taeniidae=e.get("tsol_rank_among_taeniidae__per_10k_genes", ""),
                 tsol_rank_among_taenia=e.get("tsol_rank_among_taenia__per_10k_genes", ""),
                 tsol_per10k=e.get("tsol_value__per_10k_genes", np.nan),
                 others_range_taeniidae_per10k=e.get("others_range_taeniidae__per_10k_genes", ""))
        out.append(r)
    P = pd.DataFrame(out)
    P.to_csv(HI / "panel_calls_same_rules.tsv", sep="\t", index=False)
    json.dump(dict(script=str(Path(__file__).relative_to(R)),
                   inputs={p: md5(R / p) for p in ["results/host_interface/panel_counts_by_species.tsv",
                                                   "results/host_interface/panel_membership_all_species.tsv",
                                                   "data/orthology/mlig_clusters/mlig_cluster_map.tsv",
                                                   "results/adhesome/outgroups/species_tree_20taxa.nwk",
                                                   "results/orthology/species_tree_inferred.nwk",
                                                   "workflow/08_adhesome/species_policy.tsv"]},
                   panel_membership_run_json=json.load(open(HI / "panel_membership.run.json")).get("family_membership", {}),
                   rules="51_comparative_effects.py --extra-only: identical library, species policy and stability rule "
                         "as the adhesion families (expansion: every Taeniidae value > max other flatworm and log2 >= 1; "
                         "retained only if it holds under all 4 denominators, M. lignano collapsed and excluded, every "
                         "leave-one-out variant and both panel definitions); gsal/fhep/outgroups enter only the "
                         "restriction class and the 19-tip tree (species policy: outgroup_pfam_only)",
                   intermediate_files=[f"results/adhesome/{PFX}.*"]),
              open(HI / "panel_calls_same_rules.run.json", "w"), indent=1)
    write_summary_section(P)
    print(P[P.definition == "signature"][["family_id", "restriction_class", "dollo_gain_19tip", "call_stable",
                                          "n_pass_of_conditions"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
