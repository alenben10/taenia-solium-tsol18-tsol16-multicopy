#!/usr/bin/env python
"""Publication figures (PNG 300 dpi + PDF + the plotted data as TSV) in results/adhesome/figures/.
 Fig1 family x species heatmap (genes per 10k genes, counts printed) with proteome-completeness strip
 Fig2 T. solium adhesome composition (tier / architecture class / topology; permissive vs strict)
 Fig3 domain-architecture schematics of representative T. solium proteins per architecture class
 Fig4 expression heatmap of the strict T. solium adhesome across stage groups
Colours: categorical slots of the validated reference palette (dataviz skill), sequential blue ramp.
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap
from matplotlib.patches import FancyBboxPatch, Rectangle

R = Path(__file__).resolve().parents[2]; O = R / "results/adhesome"; F = O / "figures"; F.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#666666", "axes.labelcolor": "#191919", "xtick.color": "#444444", "ytick.color": "#444444",
                     "pdf.fonttype": 42})
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
GREY = "#bdbdbd"; TXT = "#191919"; TXT2 = "#666666"
SEQ = LinearSegmentedColormap.from_list("blue", ["#f4f8fd", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]
LABEL = {"tsol_wbps": "T. solium", "tsol_gb": "T. solium (GenBank)", "tsag": "T. saginata", "tasi": "T. asiatica",
         "tmul": "T. multiceps", "htae": "H. taeniaeformis", "emul": "E. multilocularis", "egra": "E. granulosus",
         "hmic": "H. microstoma", "mcor": "M. corti", "sman": "S. mansoni", "smed": "S. mediterranea",
         "mlig": "M. lignano", "hsap": "H. sapiens", "sscr": "S. scrofa"}
GROUPS = [("Taeniidae", 7), ("other\ncestodes", 2), ("trem-\natode", 1), ("free-\nliving", 2), ("hosts", 2)]

def save(fig, name, data):
    fig.savefig(F / f"{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(F / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    data.to_csv(F / f"{name}.data.tsv", sep="\t", index=False); plt.close(fig)

# ---------------- Fig 1
cnt = pd.read_csv(O / "family_counts_by_species.tsv", sep="\t")
fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
fam = fam[fam.tier != "legacy_not_adhesion"]
comp = pd.read_csv(O / "proteome_completeness.tsv", sep="\t").set_index("species_tag")
for d in ("strict", "permissive"):
    c = cnt[(cnt.definition == d) & (cnt.count_mode == "multilabel")]
    present = c.groupby("family_id").n_genes.sum()
    rows = [f for f in fam.family_id if present.get(f, 0) > 0]
    M = c.pivot(index="family_id", columns="species_tag", values="per_10k_genes").loc[rows, SPECIES]
    N = c.pivot(index="family_id", columns="species_tag", values="n_genes").loc[rows, SPECIES]
    tot = cnt[(cnt.definition == d) & (cnt.family_id == "ALL_ADHESOME")].set_index("species_tag")
    TI = dict(zip(fam.family_id, fam.tier))
    labels = [f"{f}  [{TI[f].replace('_', ' ')}]" for f in rows]
    fig = plt.figure(figsize=(7.2, 0.26 * len(rows) + 2.6))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.55, 0.35, 0.26 * len(rows)], width_ratios=[1, 0.025], hspace=0.08, wspace=0.03)
    ax0 = fig.add_subplot(gs[0, 0]); ax1 = fig.add_subplot(gs[1, 0], sharex=ax0); ax = fig.add_subplot(gs[2, 0], sharex=ax0)
    x = np.arange(len(SPECIES))
    C = comp.loc[SPECIES]
    ax0.bar(x, C.busco_S, color=CAT[0], width=0.7, label="complete, single")
    ax0.bar(x, C.busco_D, bottom=C.busco_S, color=CAT[6], width=0.7, label="complete, duplicated")
    ax0.bar(x, C.busco_F, bottom=C.busco_S + C.busco_D, color=GREY, width=0.7, label="fragmented")
    ax0.set_ylim(0, 100); ax0.set_ylabel("BUSCO %", fontsize=7)
    ax0.legend(ncol=3, fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0))
    ax0.tick_params(labelbottom=False)
    ax1.bar(x, tot.loc[SPECIES, "n_genes"], color="#444444", width=0.7)
    for xi, v in zip(x, tot.loc[SPECIES, "n_genes"]): ax1.text(xi, v, f"{v}", ha="center", va="bottom", fontsize=5.5, color=TXT)
    ax1.set_ylabel("genes", fontsize=7); ax1.text(-0.6, tot.n_genes.max() * 1.1, f"{d} adhesome (genes)", fontsize=6.5, color=TXT2); ax1.tick_params(labelbottom=False); ax1.set_ylim(0, tot.n_genes.max() * 1.25)
    V = np.log10(M.values + 1)
    im = ax.imshow(V, aspect="auto", cmap=SEQ, vmin=0, vmax=max(np.log10(M.values.max() + 1), 1))
    for i in range(N.shape[0]):
        for j in range(N.shape[1]):
            n = int(N.values[i, j])
            ax.text(j, i, str(n) if n else "·", ha="center", va="center", fontsize=5.5,
                    color="white" if V[i, j] > 0.62 * V.max() else TXT)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xticks(x); ax.set_xticklabels([LABEL[s] for s in SPECIES], rotation=55, ha="right", fontsize=6.5, style="italic")
    pos = 0
    for gname, n in GROUPS:
        if pos: ax.axvline(pos - 0.5, color="white", lw=2)
        ax.annotate(gname, xy=(pos + n / 2 - 0.5, 0.0), xycoords=("data", "axes fraction"), xytext=(0, -66), textcoords="offset points", ha="center", va="top", fontsize=6, color=TXT2)
        pos += n
    cax = fig.add_subplot(gs[2, 1]); cb = fig.colorbar(im, cax=cax)
    ticks = [0, 1, 3, 10, 30, 100, 300]; cb.set_ticks([np.log10(t + 1) for t in ticks if np.log10(t + 1) <= V.max() + 0.01])
    cb.set_ticklabels([str(t) for t in ticks if np.log10(t + 1) <= V.max() + 0.01]); cb.set_label("genes per 10,000 genes (colour);\ngene count printed", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    ax0.set_title(f"Adhesion-family gene counts, {d} definition (multi-label); completeness: compleasm metazoa_odb12", loc="left", fontsize=8.5, color=TXT, pad=16)
    data = N.reset_index().melt(id_vars="family_id", var_name="species_tag", value_name="n_genes").merge(
        M.reset_index().melt(id_vars="family_id", var_name="species_tag", value_name="per_10k_genes"))
    save(fig, f"fig1_family_species_heatmap_{d}", data)

# ---------------- Fig 2
t = pd.read_csv(O / "tsol_adhesome_genes.tsv", sep="\t")
t["positive_control"] = t.positive_control.fillna("")
dims = [("primary_tier", "tier (primary family)"), ("architecture_class", "architecture class"), ("topology_class", "topology class")]
nc = [t[d_].nunique() for d_, _ in dims]
fig, axes = plt.subplots(3, 1, figsize=(6.0, 0.36 * sum(nc) + 1.6), gridspec_kw={"hspace": 0.55, "height_ratios": nc})
alld = []
for ax, (dim, title) in zip(axes, dims):
    cats = t[dim].value_counts().index.tolist()
    pv = t[dim].value_counts().reindex(cats).fillna(0); sv = t[t.in_strict == 1][dim].value_counts().reindex(cats).fillna(0)
    y = np.arange(len(cats))
    ax.barh(y + 0.2, pv, height=0.38, color=GREY, label="permissive")
    ax.barh(y - 0.2, sv, height=0.38, color=CAT[0], label="strict")
    for yi, a, b in zip(y, pv, sv):
        ax.text(a + 1, yi + 0.2, f"{int(a)}", va="center", fontsize=5.5, color=TXT2)
        ax.text(b + 1, yi - 0.2, f"{int(b)}", va="center", fontsize=5.5, color=TXT)
    ax.set_yticks(y); ax.set_yticklabels([c.replace("_", " ") for c in cats], fontsize=6.3); ax.invert_yaxis()
    ax.set_title(title, fontsize=8, loc="left", color=TXT)
    if dim == "topology_class": ax.set_xlabel("genes", fontsize=7)
    ax.set_xlim(0, pv.max() * 1.2)
    alld.append(pd.DataFrame({"dimension": dim, "category": cats, "permissive": pv.values, "strict": sv.values}))
axes[0].legend(fontsize=6.5, frameon=False, loc="lower right")
fig.suptitle(f"T. solium adhesome: {len(t)} genes (permissive), {int(t.in_strict.sum())} (strict)", x=0.01, ha="left", fontsize=9, y=0.995)
save(fig, "fig2_tsol_adhesome_composition", pd.concat(alld))

# ---------------- Fig 3: architecture schematics
dom = pd.read_csv(R / "data/interpro/adhesome_work/tsol_wbps.domains.tsv", sep="\t")
picks = []
for cls in ["taeniid_onco_antigen", "classical_cam", "adhesion_gpcr", "ecm_component", "lectin", "junction_cytoplasmic",
            "receptor_with_adhesion_ectodomain_enzyme", "receptor_with_adhesion_ectodomain", "intracellular_with_promiscuous_domain"]:
    s = t[t.architecture_class == cls]
    if s.empty: continue
    pref = s[s.positive_control != ""]
    if cls == "taeniid_onco_antigen":
        picks += [(cls, r) for _, r in pref[pref.gene_id.isin(["TsM_000390400", "TsM_001089600"])].iterrows()]
        rest = s[(s.positive_control == "") & (s.protein_length > 300)]
        if len(rest): picks.append((cls, rest.sort_values("onco_full_evalue").iloc[0]))
        continue
    s = s[s.starts_with_met == 1] if (s.starts_with_met == 1).any() else s
    s = s.assign(nd=s.architecture.str.count("-")).sort_values(["nd", "protein_length"], ascending=False)
    picks.append((cls, s.iloc[len(s) // 4] if len(s) > 3 else s.iloc[0]))
TOKC = {}
EXACT = {"ca": CAT[2], "fn3": CAT[0], "ig": CAT[6], "ctld": CAT[4], "glect": CAT[4], "ipr013284": "#9c6b30",
         "ipr028435": "#9c6b30", "arm": "#9c6b30", "ldla": CAT[5], "tsp1": "#d0d0d0", "pk_tyr_ser-thr": "#555555",
         "y_phosphatase": "#555555", "oncoag": CAT[1]}
def tokcol(tok):
    base = tok.rstrip("*?~").lower()
    if base in EXACT: return EXACT[base]
    for k, c in [("fn3", CAT[0]), ("onco", CAT[1]), ("ig", CAT[6]), ("set", CAT[6]), ("cadherin", CAT[2]), ("collagen", CAT[3]),
                 ("egf", CAT[5]), ("lectin", CAT[4]), ("gal", CAT[4]), ("gps", "#6b6b6b"), ("gain", "#6b6b6b"), ("7tm", "#888888"),
                 ("vinculin", "#9c6b30"), ("talin", "#9c6b30"), ("kinase", "#555555"), ("pkinase", "#555555"), ("y_phosphatase", "#555555")]:
        if k in base: return c
    return "#d0d0d0"
fig, ax = plt.subplots(figsize=(7.2, 0.5 * len(picks) + 0.6))
Lmax = max(r.protein_length for _, r in picks)
scale = 6.0 / Lmax
rows3 = []
for i, (cls, r) in enumerate(picks):
    y = len(picks) - i
    L = r.protein_length
    ax.plot([0, L * scale], [y, y], color="#444444", lw=1)
    sp_end = r.sp_deepsig_end if r.sp_call == "yes" and r.sp_deepsig_end == r.sp_deepsig_end else (20 if r.sp_call == "yes" else 0)
    if sp_end: ax.add_patch(Rectangle((0, y - 0.09), float(sp_end) * scale, 0.18, color=CAT[7], lw=0))
    d = dom[dom.gene_id == r.gene_id]
    for _, x in d.iterrows():
        if x.source.startswith("pfam_subga") and len(d[(d.source == "pfam_ga")]) and False: continue
        h = 0.32 if x.source == "pfam_ga" else 0.22
        ax.add_patch(FancyBboxPatch((x.start * scale, y - h / 2), max((x.end - x.start) * scale, 0.02), h,
                                    boxstyle="round,pad=0,rounding_size=0.03", fc=tokcol(x.token), ec="white", lw=0.6,
                                    alpha=1.0 if x.source in ("pfam_ga",) or x.source.startswith("ipr") else 0.55))
        rows3.append(dict(gene_id=r.gene_id, architecture_class=cls, start=x.start, end=x.end, token=x.token, source=x.source))
    if isinstance(r.tm_segments, str):
        for seg in r.tm_segments.split(";"):
            a, b = seg.rstrip("Hh?Bb").split("-"); ax.add_patch(Rectangle((int(a) * scale, y - 0.25), (int(b) - int(a)) * scale, 0.5, color="#191919", lw=0))
    if r.gpi_call == "yes": ax.plot(L * scale, y, marker="v", color=CAT[3], ms=5)
    lab = r.positive_control if isinstance(r.positive_control, str) and r.positive_control else ""
    ax.text(-0.08, y, f"{cls.replace('_', ' ')}\n{r.gene_id}{(' ' + lab) if lab else ''} ({L} aa)", ha="right", va="center", fontsize=5.8, color=TXT)
    ax.text(L * scale + 0.08, y, r.architecture if len(r.architecture) < 60 else r.architecture[:57] + "...", va="center", fontsize=5.2, color=TXT2)
ax.set_xlim(-2.6, 9.6); ax.set_ylim(0.3, len(picks) + 0.7); ax.axis("off")
handles = [Rectangle((0, 0), 1, 1, color=c) for c in [CAT[7], "#191919", CAT[0], CAT[1], CAT[6], CAT[2], CAT[3], CAT[5], CAT[4], "#6b6b6b", "#9c6b30", "#555555", "#d0d0d0"]]
ax.legend(handles, ["signal peptide", "TM segment", "FnIII", "oncosphere-antigen homology", "Ig", "cadherin", "collagen", "EGF", "lectin", "GAIN/GPS", "junction (vinculin/talin/catenin)", "kinase/phosphatase", "other domain"],
          ncol=5, fontsize=5.8, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.06))
ax.plot([0, 500 * scale], [0.45, 0.45], color=TXT, lw=1); ax.text(250 * scale, 0.36, "500 aa", ha="center", va="top", fontsize=6)
fig.suptitle("Representative domain architectures of the T. solium adhesome classes (▼ predicted GPI anchor; faded = sub-threshold/homology)",
             x=0.01, ha="left", fontsize=8, y=1.02)
save(fig, "fig3_architecture_schematics", pd.DataFrame(rows3))

# ---------------- Fig 4: expression heatmap (strict adhesome)
# Revision round 1: the egg TPM column is not shown (egg salmon TPM measures mostly genomic-DNA background,
# results/expression/SUMMARY.md); the side strips show the calibrated egg RNA evidence and the activation flag of
# the expression module (read by 60_expression_join.py). The round-0 egg_detected strip was retired in round 1.
st = t[t.in_strict == 1].copy()
stages = ["cyst_noncultured", "cyst_activated_6h_nonevaginated", "cyst_evaginated_24-48h", "cyst_evaginated_120h",
          "vesicular_cyst_bladderwall", "scolex", "racemose_cyst_bladderwall", "cyst_noncultured_china"]
X = np.log2(st[[f"mean_TPM__{s}" for s in stages]].fillna(0).values + 1)
order = st.assign(_c=st.architecture_class, _m=X.max(axis=1)).sort_values(["_c", "_m"], ascending=[True, False]).index
st = st.loc[order]; X = np.log2(st[[f"mean_TPM__{s}" for s in stages]].fillna(0).values + 1)
h = max(4, 0.075 * len(st) + 1.5)
fig = plt.figure(figsize=(7.2, h))
gs = fig.add_gridspec(1, 5, width_ratios=[0.25, 0.12, 0.12, 0.12, 4.2], wspace=0.04, top=1 - 0.55 / h, bottom=1.6 / h)
axc = fig.add_subplot(gs[0, 0]); axs = fig.add_subplot(gs[0, 1]); axe = fig.add_subplot(gs[0, 2]); axa = fig.add_subplot(gs[0, 3]); ax = fig.add_subplot(gs[0, 4])
classes = list(dict.fromkeys(st.architecture_class))
cmapc = ListedColormap(CAT[:len(classes)])
axc.imshow(np.array([classes.index(c) for c in st.architecture_class])[:, None], aspect="auto", cmap=cmapc, vmin=-0.5, vmax=len(classes) - 0.5)
egg_lvl = np.where(st.egg_rna_evidence_replicated == "yes", 2, np.where(st.egg_rna_evidence_use == "yes", 1, 0))
for a_, col, ttl in [(axs, (st.surface_candidate == "yes").astype(int).values, "surface"),
                     (axe, egg_lvl, "egg RNA"),
                     (axa, (st.activation_responsive == "yes").astype(int).values, "activ.")]:
    a_.imshow(np.asarray(col)[:, None] / 2 if a_ is axe else np.asarray(col)[:, None], aspect="auto",
              cmap=ListedColormap(["#f0f0f0", "#999999", "#444444"]) if a_ is axe else ListedColormap(["#f0f0f0", "#444444"]),
              vmin=0, vmax=1)
    a_.set_xticks([0]); a_.set_xticklabels([ttl], rotation=90, fontsize=6); a_.set_yticks([])
axc.set_xticks([0]); axc.set_xticklabels(["class"], rotation=90, fontsize=6); axc.set_yticks([])
im = ax.imshow(X, aspect="auto", cmap=SEQ, vmin=0)
ax.set_xticks(range(len(stages))); ax.set_xticklabels([s.replace("_", " ") for s in stages], rotation=50, ha="right", fontsize=6)
lab = [f"{g} {p}" if isinstance(p, str) and p else g for g, p in zip(st.gene_id, st.positive_control)]
ax.set_yticks(range(len(st))); ax.set_yticklabels(lab, fontsize=3.6); ax.yaxis.tick_right()
ax.axvline(3.5, color="white", lw=1.5); ax.axvline(6.5, color="white", lw=1.5)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.12); cb.set_label("log2(mean TPM + 1)", fontsize=6.5); cb.ax.tick_params(labelsize=6)
handles = [Rectangle((0, 0), 1, 1, color=CAT[i]) for i in range(len(classes))]
fig.legend(handles, [c.replace("_", " ") for c in classes], ncol=3, fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0.02, 0.0))
fig.suptitle(f"Expression of the strict T. solium adhesome ({len(st)} genes) across stage groups\n"
             "studies differ (activation; cyst types; China) - columns are descriptive, not comparable; egg TPM not shown (not evidence);\n"
             "egg RNA strip: dark = spliced reads in both egg libraries, grey = one library (absence uninformative)",
             x=0.01, ha="left", fontsize=7.5, y=1 - 0.05 / h)
data = st[["gene_id", "positive_control", "architecture_class", "surface_candidate", "egg_rna_evidence", "activation_responsive"]].copy()
for k, s in enumerate(stages): data[f"log2TPM1__{s}"] = X[:, k]
save(fig, "fig4_tsol_adhesome_expression", data)
print("figures written")
