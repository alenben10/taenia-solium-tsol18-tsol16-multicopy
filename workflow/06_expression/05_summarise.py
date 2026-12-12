#!/usr/bin/env python3
"""QC table, contamination screen summary, sample PCA/correlation, per-stage gene
summary (mean/SD TPM, stage of max, tau) and the oncosphere-antigen sanity check.
Run with:  python -I 05_summarise.py <repo_root>   (after 04_tximport_deseq2.R)"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
D = ROOT / "data/rnaseq"; OUT = ROOT / "results/expression"; OUT.mkdir(parents=True, exist_ok=True)
man = pd.read_csv(ROOT / "manifests/rnaseq_samples.tsv", sep="\t", dtype=str).fillna("")
man = man[man.included == "yes"].set_index("run")
tpm = pd.read_csv(OUT / "salmon_gene_tpm.tsv", sep="\t", index_col=0)
man = man.loc[[r for r in tpm.columns]]

STAGE_ORDER = ["egg", "cyst_noncultured", "cyst_activated_6h_nonevaginated", "cyst_evaginated_24-48h",
               "cyst_evaginated_120h", "vesicular_cyst_bladderwall", "scolex", "racemose_cyst_bladderwall",
               "cyst_noncultured_china"]
STAGE_ORDER = [s for s in STAGE_ORDER if s in set(man.stage_group)] + sorted(set(man.stage_group) - set(STAGE_ORDER))

# ---------------- QC ---------------------------------------------------------------
RDNA = {"TSOLGENOME|pathogen_TSM_scaffold_02185", "TSOLGENOME|pathogen_TSM_contig_01891"}
rows = []
for run, m in man.iterrows():
    fp = json.load(open(D / "fastp" / f"{run}.fastp.json"))
    mi = json.load(open(D / "salmon" / run / "aux_info/meta_info.json"))
    lf = json.load(open(D / "salmon" / run / "lib_format_counts.json"))
    r = dict(run=run, study=m.study, stage_group=m.stage_group, condition=m.condition, replicate=m.replicate,
             platform=m.instrument, read_pairs_in=fp["summary"]["before_filtering"]["total_reads"] // 2,
             read_pairs_after_trim=fp["summary"]["after_filtering"]["total_reads"] // 2,
             pct_pairs_kept=round(100 * fp["summary"]["after_filtering"]["total_reads"] / fp["summary"]["before_filtering"]["total_reads"], 2),
             mean_len_after_trim_r1=fp["summary"]["after_filtering"]["read1_mean_length"],
             fastp_duplication_pct=round(100 * fp.get("duplication", {}).get("rate", float("nan")), 2),
             adapter_trimmed_reads=fp.get("adapter_cutting", {}).get("adapter_trimmed_reads", ""),
             salmon_num_processed=mi["num_processed"], salmon_num_mapped=mi["num_mapped"],
             salmon_mapping_rate_pct=round(mi["percent_mapped"], 2),
             salmon_decoy_fragments=mi.get("num_decoy_fragments", ""),
             salmon_decoy_pct=round(100 * mi.get("num_decoy_fragments", 0) / mi["num_processed"], 2),
             salmon_dovetail_fragments=mi.get("num_dovetail_fragments", ""),
             inferred_lib_type=lf.get("expected_format", ""),
             strand_mapping_bias=round(lf.get("strand_mapping_bias", float("nan")), 4),
             compatible_fragment_ratio=round(lf.get("compatible_fragment_ratio", float("nan")), 4),
             n_genes_tpm_ge1=int((tpm[run] >= 1).sum()))
    # contamination screen (2M-pair subsample, competitive salmon vs parasite+host references)
    sq = D / "screen" / run / "quant" / "quant.sf"
    if sq.exists():
        q = pd.read_csv(sq, sep="\t", usecols=["Name", "NumReads"])
        smi = json.load(open(D / "screen" / run / "quant/aux_info/meta_info.json"))
        tot = smi["num_processed"]; cat = q.Name.str.split("|").str[0]
        # rDNA-unit contigs of the WBPS19 assembly: scaffold_02185 carries T. solium 18S
        # (88% of KX866813 21-mers), contig_01891 carries 28S-like conserved k-mers (vs human 45S)
        cat = cat.where(~q.Name.isin(RDNA), "TSOLrDNA")
        agg = q.groupby(cat).NumReads.sum()
        for k, lab in [("TSOLTX", "Tsol_mRNA"), ("TSOLGENOME", "Tsol_genome_other"), ("TSOLrDNA", "Tsol_rDNA_contigs"), ("TSOLMT", "Tsol_mtDNA"),
                       ("TAENIArRNA", "Taenia_rRNA"), ("PIG", "pig"), ("HUMAN", "human"), ("HUMANrDNA", "human_rDNA")]:
            r[f"screen_pct_{lab}"] = round(100 * agg.get(k, 0) / tot, 2)
        r["screen_pct_unassigned"] = round(100 - smi["percent_mapped"], 2)
        r["screen_pct_host_total"] = round(r["screen_pct_pig"] + r["screen_pct_human"] + r["screen_pct_human_rDNA"], 2)
        r["screen_pct_parasite_total"] = round(sum(r[f"screen_pct_{x}"] for x in ["Tsol_mRNA", "Tsol_genome_other", "Tsol_rDNA_contigs", "Tsol_mtDNA", "Taenia_rRNA"]), 2)
        r["screen_pairs"] = tot
    rows.append(r)
qc = pd.DataFrame(rows)
qc.to_csv(OUT / "qc_summary.tsv", sep="\t", index=False)
print(qc.groupby("study")[["salmon_mapping_rate_pct", "salmon_decoy_pct", "screen_pct_host_total", "screen_pct_Tsol_mtDNA",
                           "screen_pct_Taenia_rRNA", "screen_pct_Tsol_rDNA_contigs", "screen_pct_unassigned"]].agg(["min", "median", "max"]).round(1).T.to_string())

# ---------------- PCA / correlation ---------------------------------------------------
lt = np.log2(tpm + 1)
expr = lt[(tpm >= 1).sum(axis=1) >= 2]
def pca(X, n=4):
    Xc = X.sub(X.mean(axis=1), axis=0).T.values
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    var = S**2 / (S**2).sum()
    return pd.DataFrame(U[:, :n] * S[:n], index=X.columns, columns=[f"PC{i+1}" for i in range(n)]), var[:n]
top = expr.loc[expr.var(axis=1).sort_values(ascending=False).index[:2000]]
pc_all, v_all = pca(top)
pcs = [pc_all.assign(scope="all_runs_top2000var_log2TPM")]
within = {}
for st in ["CastanedaCarpio2025_activation", "Orrego2024_cysttypes"]:
    runs = man.index[man.study == st]
    X = lt.loc[(tpm[runs] >= 1).sum(axis=1) >= 2, runs]; X = X.loc[X.var(axis=1).sort_values(ascending=False).index[:2000]]
    p, v = pca(X); within[st] = (p, v); pcs.append(p.assign(scope=f"within_{st}_top2000var_log2TPM"))
pcdf = pd.concat(pcs).join(man[["study", "stage_group", "condition", "replicate"]])
pcdf.index.name = "run"
var_rows = [("all", v_all)] + [(k, v[1]) for k, v in within.items()]
pcdf.to_csv(OUT / "sample_pca.tsv", sep="\t")
pd.DataFrame({k: v for k, v in var_rows}, index=[f"PC{i+1}" for i in range(4)]).to_csv(OUT / "sample_pca_variance_explained.tsv", sep="\t")
corr = expr.corr(method="spearman"); corr.index.name = "run"
corr.round(4).to_csv(OUT / "sample_correlation_spearman.tsv", sep="\t")

# figure ------------------------------------------------------------------------------
STUDY_COL = {"Sadlowski2021_egg": "#257de0", "CastanedaCarpio2025_activation": "#f47230",
             "Orrego2024_cysttypes": "#00b894", "Wang2021_methylome": "#6a4ce2"}
MARK = dict(zip(STAGE_ORDER, ["o", "s", "^", "D", "v", "P", "X", "*", "h", "p"]))
plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#999999", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(15, 11), dpi=150, facecolor="white")
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.25])
def scatter(ax, p, v, sub, title, legend=False):
    for (st, sg), d in sub.groupby(["study", "stage_group"]):
        ax.scatter(p.loc[d.index, "PC1"], p.loc[d.index, "PC2"], s=46, marker=MARK.get(sg, "o"), c=STUDY_COL[st],
                   edgecolors="white", linewidths=1.0, label=f"{sg}", zorder=3)
    ax.set_xlabel(f"PC1 ({100*v[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({100*v[1]:.1f}%)"); ax.set_title(title, loc="left", fontsize=9)
    ax.grid(color="#eeeeee", lw=0.6, zorder=0)
ax = fig.add_subplot(gs[0, 0:2])
scatter(ax, pc_all, v_all, man, "A  All runs: PCA of log2(TPM+1), top 2,000 variable genes\n   colour = study (confounded with platform/library prep), shape = stage group")
for run in man.index:
    if man.loc[run, "study"] in ("Sadlowski2021_egg", "Wang2021_methylome"):
        ax.annotate(man.loc[run, "stage_group"], (pc_all.loc[run, "PC1"], pc_all.loc[run, "PC2"]), fontsize=7, color="#666666",
                    xytext=(5, 4), textcoords="offset points")
h1 = [plt.Line2D([], [], ls="", marker="o", ms=7, mfc=c, mec="white", label=s) for s, c in STUDY_COL.items() if s in set(man.study)]
h2 = [plt.Line2D([], [], ls="", marker=MARK[s], ms=7, mfc="#888888", mec="white", label=s) for s in STAGE_ORDER]
l1 = ax.legend(handles=h1, title="study", loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7, title_fontsize=7)
ax.add_artist(l1); ax.legend(handles=h2, title="stage_group", loc="upper left", bbox_to_anchor=(1.01, 0.62), frameon=False, fontsize=7, title_fontsize=7)
order = [r for sg in STAGE_ORDER for r in man.index[man.stage_group == sg]]
ax = fig.add_subplot(gs[0, 2])
im = ax.imshow(corr.loc[order, order].values, cmap="Blues", vmin=max(0, corr.values.min()), vmax=1, aspect="auto")
SHORT = {"egg": "egg", "cyst_noncultured": "NC", "cyst_activated_6h_nonevaginated": "PRE", "cyst_evaginated_24-48h": "EV",
         "cyst_evaginated_120h": "POST", "vesicular_cyst_bladderwall": "vesicular", "scolex": "scolex",
         "racemose_cyst_bladderwall": "racemose", "cyst_noncultured_china": "cyst China"}
def short(r):
    m = man.loc[r]; ta = f" {m.taurocholate}" if m.taurocholate else ""
    return f"{SHORT.get(m.stage_group, m.stage_group)}{ta} r{m.replicate or 1}"
labs = [short(r) for r in order]
ax.set_xticks(range(len(order))); ax.set_xticklabels(labs, rotation=90, fontsize=6); ax.set_yticks(range(len(order))); ax.set_yticklabels(labs, fontsize=6)
ax.set_title("B  Spearman correlation, log2(TPM+1)\n   (genes TPM>=1 in >=2 runs)", loc="left", fontsize=9)
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
for i, (st, (p, v)) in enumerate(within.items()):
    ax = fig.add_subplot(gs[1, i]); sub = man.loc[p.index]
    if st.startswith("Cast"):
        for cond, d in sub.groupby("condition"):
            ta = d.taurocholate.iloc[0]
            ax.scatter(p.loc[d.index, "PC1"], p.loc[d.index, "PC2"], s=50, marker=MARK[d.stage_group.iloc[0]],
                       c=("#f47230" if ta == "TA+" else "#257de0" if ta == "TA-" else "#666666"), edgecolors="white", lw=1, zorder=3)
            ax.annotate(cond, (p.loc[d.index, "PC1"].mean(), p.loc[d.index, "PC2"].mean()), fontsize=7, color="#191919", xytext=(6, 6), textcoords="offset points")
        ax.set_title("C  Activation study only (GSE288552)\n   blue = TA-, orange = TA+, grey = non-cultured", loc="left", fontsize=9)
    else:
        for sg, d in sub.groupby("stage_group"):
            ax.scatter(p.loc[d.index, "PC1"], p.loc[d.index, "PC2"], s=50, marker=MARK[sg], c="#00b894", edgecolors="white", lw=1, zorder=3)
            for k, r in enumerate(d.index): ax.annotate(f"{SHORT[sg]} r{d.loc[r,'replicate']}", (p.loc[r, "PC1"], p.loc[r, "PC2"]), fontsize=7, color="#191919",
                                                          xytext=(6, 9 - 9 * k), textcoords="offset points")
        ax.set_title("D  Cyst-type study only (GSE266860)", loc="left", fontsize=9)
    ax.set_xlabel(f"PC1 ({100*v[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({100*v[1]:.1f}%)"); ax.grid(color="#eeeeee", lw=0.6, zorder=0)
ax = fig.add_subplot(gs[1, 2]); ax.axis("off")
ax.text(0, 1, "Notes\n- Cross-study structure is confounded by\n  study, platform (BGISEQ / NextSeq / HiSeq),\n  library prep (SMART-Seq2 / stranded polyA /\n  rRNA-depleted unstranded), host and lab;\n  it is not biological evidence by itself.\n"
        "- Egg libraries: ~1.5% of reads on mRNA\n  (stool bacteria dominate); <1% of egg exon\n  fragments spliced: egg TPMs mostly background.\n- Racemose r1 carries 12% human reads.\n"
        "- Tables: sample_pca.tsv,\n  sample_pca_variance_explained.tsv,\n  sample_correlation_spearman.tsv", va="top", fontsize=8, color="#191919", linespacing=1.4)
fig.tight_layout(); fig.savefig(OUT / "sample_pca_correlation.png", facecolor="white"); plt.close(fig)

# ---------------- gene x stage summary ---------------------------------------------
def tau(M):  # rows genes, cols groups; Yanai 2005 on log2(mean TPM + 1)
    X = np.log2(M + 1); mx = X.max(axis=1)
    t = ((1 - X.div(mx.replace(0, np.nan), axis=0)).sum(axis=1)) / (X.shape[1] - 1)
    return t.round(4)
gs_rows = {}
means = pd.DataFrame({sg: tpm[man.index[man.stage_group == sg]].mean(axis=1) for sg in STAGE_ORDER})
sds = pd.DataFrame({sg: tpm[man.index[man.stage_group == sg]].std(axis=1, ddof=1) for sg in STAGE_ORDER})
ns = {sg: int((man.stage_group == sg).sum()) for sg in STAGE_ORDER}
out = pd.DataFrame(index=tpm.index); out.index.name = "gene_id"
for sg in STAGE_ORDER:
    out[f"mean_TPM__{sg}"] = means[sg].round(3); out[f"sd_TPM__{sg}"] = sds[sg].round(3); out[f"n__{sg}"] = ns[sg]
out["max_stage_group_CROSS_STUDY"] = means.idxmax(axis=1).where(means.max(axis=1) > 0, "")
out["max_mean_TPM"] = means.max(axis=1).round(3)
out["tau_CROSS_STUDY_confounded"] = tau(means)
for st, short in [("CastanedaCarpio2025_activation", "activation"), ("Orrego2024_cysttypes", "cysttypes")]:
    sgs = [s for s in STAGE_ORDER if s in set(man.stage_group[man.study == st])]
    mm = pd.DataFrame({sg: tpm[man.index[(man.stage_group == sg) & (man.study == st)]].mean(axis=1) for sg in sgs})
    out[f"max_stage_group__{short}"] = mm.idxmax(axis=1).where(mm.max(axis=1) > 0, "")
    out[f"tau__{short}"] = tau(mm)
    if st.startswith("Cast"):  # also at condition level (7 groups incl. TA)
        cs = sorted(set(man.condition[man.study == st]))
        mc = pd.DataFrame({c: tpm[man.index[(man.condition == c) & (man.study == st)]].mean(axis=1) for c in cs})
        out["max_condition__activation"] = mc.idxmax(axis=1).where(mc.max(axis=1) > 0, ""); out["tau_conditions__activation"] = tau(mc)
eggr = man.index[man.stage_group == "egg"]
others = man.index[man.stage_group != "egg"]
out["egg_log2FC_vs_mean_of_other_stage_groups_DESCRIPTIVE"] = (np.log2(means["egg"] + 1) - np.log2(means.drop(columns="egg").mean(axis=1) + 1)).round(3)
dup = pd.read_csv(OUT / "salmon_collapsed_identical_genes.tsv", sep="\t")
out["identical_sequence_genes_collapsed_here"] = dup.groupby("retained_gene_id").collapsed_identical_gene_id.agg(",".join).reindex(out.index).fillna("")
out.to_csv(OUT / "gene_stage_summary.tsv", sep="\t")

# ---------------- antigen sanity check -------------------------------------------------
ANT = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16", "TsM_000794200": "TSO45 family", "TsM_001089600": "TSO45 family",
       "TsM_001089500": "TSO45 family", "TsM_000203200": "Tso31", "TsM_000847900": "oncosphere-specific antigen"}
pct = tpm.rank(pct=True)
a = means.loc[list(ANT)].round(2); a.insert(0, "antigen", [ANT[g] for g in a.index])
a["max_stage_group"] = means.loc[list(ANT)].idxmax(axis=1)
a["egg_rank_among_stage_groups"] = means.loc[list(ANT)].rank(axis=1, ascending=False)["egg"].astype(int)
a["egg_within_sample_percentile_mean"] = (100 * pct.loc[list(ANT), eggr].mean(axis=1)).round(1)
a["egg_TPM_rep1"] = tpm.loc[list(ANT), eggr[0]].round(2); a["egg_TPM_rep2"] = tpm.loc[list(ANT), eggr[1]].round(2) if len(eggr) > 1 else np.nan
a.index.name = "gene_id"; a.to_csv(OUT / "antigen_sanity_check.tsv", sep="\t")
print(a.to_string())
print("done")
