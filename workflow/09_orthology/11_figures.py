#!/usr/bin/env python3
"""Figures (task 6). Each figure is written as PNG + PDF with its plotted data as TSV.

fig_species_tree_gains   rooted species tree (cladogram) with per-branch HOG gains (origin of
                         N0 HOGs lacking host genes, by MRCA of the species present),
                         OrthoFinder gene duplications (>= 50 % support) and the number of CAFE5
                         family increases / decreases with UNCORRECTED branch p < 0.05 (11 flatworms,
                         M. lignano excluded; nominations for manual checks, not expansion calls - R3-38)
fig_adhesion_composition phyletic-class and host-similarity composition of adhesion-type
                         genes vs genome-wide and Pfam-annotated backgrounds + cross-tab
fig_host_identity        best-host-hit identity vs query coverage, with class thresholds,
                         and the shared-peptide heuristic vs a shuffled-sequence null
"""
import re
import sys
from pathlib import Path

import logging
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ete4 import Tree

logging.getLogger("fontTools").setLevel(logging.WARNING)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthlib import CLASS_ORDER, HOSTS, LABEL, OF_DIR, REPO, RES, SPECIES

FIG = RES / "figures"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none", "axes.edgecolor": "#666666",
                     "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#666666"})
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
# phyletic classes: ordinal (young -> old): one sequential blue ramp, host classes in greys/orange
PHYL_COL = dict(zip(CLASS_ORDER, ["#08306b", "#1c5aa6", "#3a7fd0", "#6aa5e6", "#9cc5f0",
                                  "#c9def6", "#f0a35e", "#b0b0b0"]))
HOSTCLS = ["no_detectable_host_homologue", "remote_domain_level", "moderate", "high_identity_full_length"]
HOST_COL = dict(zip(HOSTCLS, ["#d9d9d9", "#fdd0a2", "#f47230", "#a63603"]))
PRETTY = {"Tsolium_specific": "T. solium-specific", "Taenia_specific": "Taenia-specific",
          "taeniid_specific": "taeniid-specific", "cestode_specific": "cestode-specific",
          "Neodermata_specific": "Neodermata-specific", "flatworm_specific": "flatworm-specific",
          "shared_with_hosts_patchy": "host-shared, patchy in flatworms", "widespread": "widespread (incl. hosts)",
          "no_detectable_host_homologue": "no host homologue", "remote_domain_level": "remote / domain-level",
          "moderate": "moderate", "high_identity_full_length": "high identity, full length"}


def save(fig, name, data):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})   # deterministic PDF
    data.to_csv(FIG / f"{name}.data.tsv", sep="\t", index=False)
    plt.close(fig)


def leafset(n):
    return frozenset(x.name for x in n.leaves())


# ------------------------------------------------------------------ figure 1
def branch_stats(t):
    hog = pd.read_csv(RES / "hog_counts.tsv", sep="\t", keep_default_na=False)
    hog = hog[~hog.HOG.str.startswith("unassigned")]
    nodes = {leafset(n): n for n in t.traverse()}
    gains = {k: 0 for k in nodes}
    pres = (hog[[f"n_{s}" for s in SPECIES]].astype(int) > 0).values
    for row in pres:
        sp = [s for s, p in zip(SPECIES, row) if p]
        if set(sp) & set(HOSTS) and set(sp) - set(HOSTS):
            continue  # present at the root
        if len(sp) == 1:
            gains[frozenset(sp)] += 1
            continue
        m = t.common_ancestor(sp)
        gains[leafset(m)] += 1
    # OrthoFinder duplications (>= 50 % support), labels "name_count"
    dup = {}
    p = OF_DIR / "Gene_Duplication_Events/SpeciesTree_Gene_Duplications_0.5_Support.txt"
    if p.exists():
        dt = Tree(open(p).read().strip(), parser=1)
        cnt = {}
        for n in dt.traverse():
            nm, c = n.name.rsplit("_", 1)
            cnt[n] = int(c)
            n.name = nm
        for n in dt.traverse():
            dup[frozenset(x.name for x in n.leaves())] = cnt[n]
    # CAFE5 significant expansions/contractions per branch (11 flatworms; mapped by leaf set,
    # M. lignano / hosts ignored; the CAFE root branch is not a branch)
    inc, dec = {}, {}
    cr = REPO / "data/orthology/cafe/base/Base_clade_results.txt"
    asr = REPO / "data/orthology/cafe/base/Base_asr.tre"
    if cr.exists() and asr.exists():
        line = [l for l in open(asr).read().splitlines() if l.strip().startswith("TREE")][0]
        nwk = re.sub(r"\*?_\d+(?=[:,);])", "", line.split("=", 1)[1].strip())
        ct = Tree(nwk, parser=1)
        lab2set = {n.name: frozenset(re.sub(r"<\d+>", "", x.name) for x in n.leaves()) for n in ct.traverse()}
        c = pd.read_csv(cr, sep="\t")
        c.columns = [x.strip().lstrip("#") for x in c.columns]
        for _, r in c.iterrows():
            sset = lab2set.get(str(r.iloc[0]).strip())
            if sset is None:
                continue
            for k in nodes:
                if frozenset(k - {"mlig", "hsap", "sscr"}) == sset and not (k & {"hsap", "sscr"}) \
                        and ("mlig" not in k):
                    inc[k], dec[k] = int(r.Increase), int(r.Decrease)
    rows = []
    for k, n in nodes.items():
        rows.append({"clade": ",".join(sorted(k)), "n_leaves": len(k), "node": n.name,
                     "hog_gains": gains.get(k, 0), "duplications_ge50pct_support": dup.get(k, ""),
                     "cafe_expansions": inc.get(k, ""), "cafe_contractions": dec.get(k, "")})
    return pd.DataFrame(rows)


def fig_tree():
    t = Tree(open(RES / "species_tree_inferred.nwk").read().strip(), parser=1)
    st = branch_stats(t)
    sti = st.set_index("clade")
    leaves = [lf.name for lf in t.leaves()]
    y = {nm: i for i, nm in enumerate(leaves[::-1])}
    depth = {}
    for n in t.traverse("preorder"):
        depth[n] = 0 if n.up is None else depth[n.up] + 1
    maxd = max(depth.values())
    xpos, ypos = {}, {}
    for n in t.traverse("postorder"):
        if n.is_leaf:
            xpos[n], ypos[n] = maxd, y[n.name]
        else:
            xpos[n] = depth[n]
            ypos[n] = np.mean([ypos[c] for c in n.children])
    hs = pd.read_csv(RES / "orthofinder_qc_per_species.tsv", sep="\t", index_col=0)
    xs = 1.6   # horizontal stretch of the cladogram
    for k in list(xpos):
        xpos[k] *= xs
    maxd = maxd * xs
    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    for n in t.traverse():
        if n.up is None:
            continue
        p = n.up
        ax.plot([xpos[p], xpos[p]], [ypos[p], ypos[n]], color=TEXT2, lw=1)
        ax.plot([xpos[p], xpos[n]], [ypos[n], ypos[n]], color=TEXT2, lw=1)
        r = sti.loc[",".join(sorted(leafset(n)))]
        xm = (xpos[p] + xpos[n]) / 2
        ax.text(xm, ypos[n] + 0.1, f"+{r.hog_gains}", ha="center", va="bottom", fontsize=5.8, color=TEXT)
        if r.cafe_expansions != "":
            ax.text(xm, ypos[n] - 0.1, f"\u25B2{int(float(r.cafe_expansions))} \u25BC{int(float(r.cafe_contractions))}",
                    ha="center", va="top", fontsize=5.0, color=TEXT2)
    for n in t.traverse():
        if not n.is_leaf and n.name:
            ax.text(xpos[n] - 0.06, ypos[n], n.name, ha="right", va="center", fontsize=4.8, color=TEXT2)
    for lf in t.leaves():
        name = LABEL.get(lf.name, lf.name)
        ng = ""
        col = next((c for c in hs.columns if c.lower().startswith("number of genes") and "orthogroup" not in c.lower()), None)
        pct = next((c for c in hs.columns if "percentage of genes in orthogroups" in c.lower()), None)
        if col and pct:
            ng = f"  {int(float(hs.loc[lf.name, col])):,} genes, {float(hs.loc[lf.name, pct]):.0f}% in OGs"
        ax.text(maxd + 0.15, y[lf.name], name + ng, va="center", fontsize=7, style="italic", color=TEXT)
    ax.set_xlim(-0.6, maxd + 6.5)
    ax.set_ylim(-0.7, len(leaves) - 0.3)
    ax.axis("off")
    ax.set_title("Species tree (OrthoFinder topology, rooted on the hosts; cladogram): gene-family gains "
                 "and CAFE5 nominations (uncorrected)", fontsize=7.5, loc="left", color=TEXT)
    ax.text(0, -0.65, "Above branch: +n root-level orthogroups without host genes originating on the branch "
            "(MRCA of the species present; terminal = species-specific orthogroups; unassigned singletons not "
            "counted).\nBelow branch: \u25B2/\u25BC CAFE5 families with an increase/decrease at UNCORRECTED p<0.05 (nominations, not calls) "
            "on the branch, any size (11 flatworms; M. lignano and hosts not modelled); the gene-level\n"
            "expansion_flag additionally requires a gain of \u22653 copies. OrthoFinder duplication counts per "
            "branch are in the .data.tsv. Node names = OrthoFinder HOG nodes.", fontsize=5.3, color=TEXT2, va="top")
    save(fig, "fig_species_tree_gains", st)


# ------------------------------------------------------------------ figure 2
def fig_composition():
    ct = pd.read_csv(RES / "adhesion_phyletic_x_host.tsv", sep="\t")
    sets = ["genome", "pfam_annotated", "adhesion_pfam_no_antigen", "adhesion_specific_signature",
            "adhesion_promiscuous_only", "oncosphere_antigen_family"]
    names = {"genome": "all T. solium genes", "pfam_annotated": "Pfam-annotated genes",
             "adhesion_pfam_no_antigen": "adhesion-type (Pfam; antigen fam. excl.)",
             "adhesion_specific_signature": "  specific-signature families",
             "adhesion_promiscuous_only": "  promiscuous modules only",
             "oncosphere_antigen_family": "oncosphere-antigen FnIII family (profile)"}
    fig = plt.figure(figsize=(7.4, 7.0), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    data = []
    for col, (key, order, cols) in enumerate([("phyletic_class", CLASS_ORDER, PHYL_COL),
                                              ("host_similarity_class", HOSTCLS, HOST_COL)]):
        ax = fig.add_subplot(gs[0, col])
        for i, s_ in enumerate(sets):
            sub = ct[ct.gene_set == s_].groupby(key).n_genes.sum().reindex(order, fill_value=0)
            tot = sub.sum()
            left = 0
            for c in order:
                w = sub[c] / tot if tot else 0
                ax.barh(i, w, left=left, color=cols[c], edgecolor="white", linewidth=0.6, height=0.72)
                left += w
                data.append({"panel": key, "gene_set": s_, "class": c, "n": int(sub[c]), "fraction": w})
            ax.text(1.02, i, f"n={tot:,}", va="center", fontsize=5.8, color=TEXT2)
        ax.set_yticks(range(len(sets)))
        ax.set_yticklabels([names[x] for x in sets] if col == 0 else [], fontsize=6.2)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_xlabel("fraction of genes", fontsize=7)
        handles = [plt.Rectangle((0, 0), 1, 1, color=cols[c]) for c in order]
        ax.legend(handles, [PRETTY[c] for c in order], fontsize=5.6, frameon=False, loc="upper center",
                  bbox_to_anchor=(0.45, -0.17), ncol=2)
        ax.set_title(("a  phyletic class (orthogroup)" if col == 0 else "b  host-similarity class (DIAMOND)"),
                     fontsize=7.5, loc="left", color=TEXT)
    ax = fig.add_subplot(gs[1, :])
    a = ct[ct.gene_set == "adhesion_all"].pivot(index="phyletic_class", columns="host_similarity_class",
                                                values="n_genes").reindex(index=CLASS_ORDER, columns=HOSTCLS)
    b = ct[ct.gene_set == "pfam_annotated"].pivot(index="phyletic_class", columns="host_similarity_class",
                                                  values="fraction_of_set").reindex(index=CLASS_ORDER, columns=HOSTCLS)
    exp = b * a.values.sum()
    ratio = np.log2((a + 0.5) / (exp + 0.5))
    im = ax.imshow(ratio.values.T, cmap="RdBu_r", vmin=-4, vmax=4, aspect="auto")
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            ax.text(i, j, f"{int(a.values[i, j])}\n({exp.values[i, j]:.1f})", ha="center", va="center",
                    fontsize=5.8, color="white" if abs(ratio.values[i, j]) > 2.6 else TEXT)
    ax.set_yticks(range(len(HOSTCLS)))
    ax.set_yticklabels([PRETTY[c] for c in HOSTCLS], fontsize=6.2)
    ax.set_xticks(range(len(CLASS_ORDER)))
    ax.set_xticklabels([PRETTY[c].replace("-specific", "-\nspecific").replace(" (incl. hosts)", "\n(incl. hosts)")
                        .replace(", patchy in flatworms", ",\npatchy in\nflatworms") for c in CLASS_ORDER], fontsize=5.8)
    ax.set_title("c  all adhesion-type genes (n=%d, incl. antigen family): observed count (expected from the "
                 "Pfam-annotated background)" % int(a.values.sum()), fontsize=7.5, loc="left", color=TEXT)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("log2 (obs+0.5)/(exp+0.5)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    save(fig, "fig_adhesion_composition", pd.DataFrame(data))


# ------------------------------------------------------------------ figure 3
def fig_host_identity():
    d = pd.read_csv(RES / "tsol_host_similarity.tsv", sep="\t", keep_default_na=False)
    s = d[d.best_host != ""].copy()
    s = s[pd.to_numeric(s.host_evalue) <= 1e-5]
    for c in ("host_pident", "host_qcov"):
        s[c] = pd.to_numeric(s[c])
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.8), gridspec_kw={"width_ratios": [1.2, 1, 1.1]})
    ax = axs[0]
    for c in HOSTCLS[1:]:
        x = s[s.host_similarity_class == c]
        ax.scatter(x.host_qcov, x.host_pident, s=2, color=HOST_COL[c], alpha=0.6, lw=0, label=PRETTY[c])
    ax.axhline(30, color=TEXT2, lw=0.6, ls="--")
    ax.axhline(60, color=TEXT2, lw=0.6, ls="--")
    ax.axvline(50, color=TEXT2, lw=0.6, ls="--")
    ax.axvline(70, color=TEXT2, lw=0.6, ls=":")
    ax.set_xlabel("query coverage of best host hit (%)")
    ax.set_ylabel("identity (%)")
    ax.legend(fontsize=5.5, frameon=False, markerscale=4, loc="upper left")
    nn = (d.host_similarity_class == HOSTCLS[0]).sum()
    ax.set_title(f"best human/pig hit (E≤1e-5), n={len(s):,}\n{nn:,} genes: no host homologue", fontsize=7,
                 loc="left", color=TEXT)
    ax = axs[1]
    ax.hist(s.host_pident, bins=np.arange(15, 101, 2.5), color="#257de0", edgecolor="white", lw=0.4)
    for v in (30, 60):
        ax.axvline(v, color=TEXT2, lw=0.6, ls="--")
    ax.set_xlabel("identity of best host hit (%)")
    ax.set_ylabel("T. solium genes")
    ax.set_title("identity of best host hit\n(dashed: class cut-offs)", fontsize=7, loc="left", color=TEXT)
    ax = axs[2]
    nullp = REPO / "data/orthology/host_kmers_shuffled_null.tsv"
    obs = d[["hsap_longest_exact", "sscr_longest_exact"]].apply(pd.to_numeric).max(axis=1)
    bins = np.arange(0, 41, 1)
    ax.hist(obs.clip(upper=40), bins=bins, color="#f47230", alpha=0.8, label="observed", edgecolor="white", lw=0.3)
    data = pd.DataFrame({"gene_id": d.gene_id, "longest_exact_observed": obs})
    if nullp.exists():
        nl = pd.read_csv(nullp, sep="\t", keep_default_na=False)
        nv = nl[["hsap_longest_exact", "sscr_longest_exact"]].apply(pd.to_numeric).max(axis=1)
        ax.hist(nv.clip(upper=40), bins=bins, histtype="step", color=TEXT, lw=0.8, label="shuffled null")
        data["longest_exact_shuffled_null"] = nv.values
    ax.set_yscale("log")
    ax.set_xlabel("longest identical stretch\nshared with host (aa; ≥40 pooled)")
    ax.set_ylabel("genes")
    ax.legend(fontsize=5.5, frameon=False)
    ax.set_title("shared-peptide heuristic\nvs composition-shuffled null", fontsize=7, loc="left", color=TEXT)
    fig.tight_layout()
    out = s[["gene_id", "host_pident", "host_qcov", "host_similarity_class"]].merge(data, on="gene_id", how="right")
    save(fig, "fig_host_identity", out)


if __name__ == "__main__":
    fig_tree()
    fig_composition()
    fig_host_identity()
