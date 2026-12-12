#!/usr/bin/env python3
"""Figure: read-backed variation (agent F).

Panels
  (a) heterozygous-looking SNV density vs the 1-kb window depth ratio, per Illumina library
      (results/read_based/fig_het_vs_depth_data.tsv, agent C1)
  (b) genome-wide diversity / divergence in the callable single-copy genome with 95 % CIs
      (diversity_genomewide.tsv, sample_identity.tsv; agent C1) + genotype membership of every library
  (c) coding variable sites of the named antigens on the protein
      (named_antigen_site_matrix.tsv, agent C2; protein regions from results/antigen_family/family_loci.tsv;
       locus depth ratios from locus_depth_copy_number.tsv, agent B)

Outputs (default --outdir results/read_based):
  fig_read_variants.png (300 dpi), fig_read_variants.pdf, fig_read_variants_data.tsv (every plotted value)

Nothing is recomputed: every plotted number is read from the tables above. The only derived quantities are
(i) the fold ratio of het density in collapsed vs single-copy windows for the allele-balance-filtered
definition (sum of sites / sum of bp over the bins), and (ii) the site class shown in panel (c), derived from
agent C2's per-run classes with the rule documented in fig_read_variants_caption.md.

Usage:  python -I workflow/12_reads/28_fig_variants.py [--outdir DIR]
Runtime ~3 s, 1 thread, < 1 GB RAM (reads the 60-MB depth table).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True  # never write __pycache__ into the read-only module-10 directory
sys.path.insert(0, str(ROOT / "workflow" / "10_antigen_family"))
import figstyle  # noqa: E402  (repo figure conventions: fonts, text inks, save())

import matplotlib.pyplot as plt  # noqa: E402  (figstyle selects the Agg backend)
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle, Patch  # noqa: E402

RB = ROOT / "results" / "read_based"
FAM = ROOT / "results" / "antigen_family" / "family_loci.tsv"

# ---------------------------------------------------------------- library palette
# Same scheme as agent B2's depth figures (workflow/12_reads/18_figlib.py, LIBSTYLE), mirrored here so that
# every read-based figure uses one colour per library: hue = isolate/genotype group, marker / fill / line
# style = library within the group. Blue = Mexico TsM Illumina genotype; aqua = Mexican 454 libraries
# (Titanium = reference genotype, GS20 = pool); orange = the Peruvian Illumina genotype (PE filled circle,
# mate-pair open square); grey = the second Peruvian genotype (454). check_palette() warns on drift.
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#9c9c9c"
LIB = {
    "SRR524725": dict(col=BLUE, mk="o", filled=True, ls="-", short="Mex Illumina"),
    "SRR522869": dict(col=AQUA, mk="o", filled=True, ls="-", short="Mex 454 Ti"),
    "SRR522868": dict(col=AQUA, mk="^", filled=False, ls="--", short="Mex 454 GS20"),
    "SRR646564": dict(col=ORANGE, mk="o", filled=True, ls="-", short="Peru PE"),
    "SRR650708": dict(col=ORANGE, mk="s", filled=False, ls="--", short="Peru MP"),
    "SRR644531": dict(col=GREY, mk="D", filled=False, ls=":", short="Peru 454"),
    "WBPS19": dict(col="#191919", mk="*", filled=True, ls="-", short="WBPS19 ref."),
}


def mkw(s, ms=4.0):
    """marker keyword arguments for library s (filled marker with white rim, or open marker)."""
    i = LIB[s]
    if i["filled"]:
        return dict(marker=i["mk"], ms=ms, mfc=i["col"], mec="white", mew=0.5, color=i["col"])
    return dict(marker=i["mk"], ms=ms * 0.9, mfc="white", mec=i["col"], mew=1.0, color=i["col"])


def check_palette():
    """Warn (stderr) if agent B2's 18_figlib.py LIBSTYLE assigns a different colour or marker to a library."""
    p = Path(__file__).with_name("18_figlib.py")
    if not p.exists():
        return
    txt = p.read_text()
    names = dict(BLUE=BLUE, ORANGE=ORANGE, AQUA=AQUA, GREY=GREY)
    for run, col, mk, filled in re.findall(r'"(SRR\d+)":\s*\((\w+),\s*"(.)",\s*(True|False)', txt):
        i = LIB.get(run)
        if i and (names.get(col) != i["col"] or mk != i["mk"] or (filled == "True") != i["filled"]):
            print(f"WARNING: style of {run} differs from 18_figlib.py ({col}, {mk}, filled={filled})", file=sys.stderr)


ILLUMINA = ["SRR524725", "SRR646564", "SRR650708"]
TEXT, TEXT2, GRID = figstyle.TEXT, figstyle.TEXT2, figstyle.GRID

ROWS = []  # long-format record of every plotted value


def rec(panel, element, series, x, y, lo=np.nan, hi=np.nan, n=np.nan, extra="", source=""):
    ROWS.append(dict(panel=panel, element=element, series=series, x=x, y=y, ci95_lo=lo, ci95_hi=hi, n=n,
                     extra=extra, source=source))


# ======================================================================== (a)
BINS = ["<0.5", "0.5-0.8", "0.8-1.2", "1.2-1.5", "1.5-2", "2-3", "3-5", ">=5"]
BIN_LABEL = ["<0.5", "0.5–0.8", "0.8–1.2", "1.2–1.5", "1.5–2", "2–3", "3–5", "≥5"]


def panel_a(ax):
    src = "fig_het_vs_depth_data.tsv"
    d = pd.read_csv(RB / src, sep="\t")
    d = d[d.mappability_filter == "kmer74_unique"]
    x = np.arange(len(BINS))
    ax.axvspan(0.5, 3.5, color="#f0f0f0", zorder=0, lw=0)
    ax.text(2.0, 4.0, "single-copy\nband (0.5–1.5)", ha="center", va="center", fontsize=5.8, color=TEXT2)
    ax.axvline(3.5, color=TEXT2, lw=0.6, ls=":", zorder=1)
    ax.text(3.62, 0.006, "collapsed ≥1.5× →", ha="left", va="bottom", fontsize=5.8, color=TEXT2)
    folds = {}
    for s in ILLUMINA:
        info = LIB[s]
        for hdef in ["het_GT_QUAL30_any_AB", "het_GT_QUAL30_AB0.2-0.8_both_strands"]:
            q = d[(d["sample"] == s) & (d.het_definition == hdef)].set_index("window_ratio_bin")
            y = q.loc[BINS, "het_per_kb"].to_numpy(float)
            if hdef.endswith("any_AB"):
                ax.plot(x, y, ls=info["ls"], lw=1.4, zorder=3, **mkw(s, 4.0))
            else:
                ax.plot(x, y, ls=(0, (1, 1.2)), lw=0.8, color=info["col"], alpha=0.85, zorder=2)
            for b, yy in zip(BINS, y):
                rec("a", "het_per_kb_by_window_ratio_bin", f"{s}|{hdef}", b, yy, n=int(q.loc[b, "het_sites"]),
                    extra=f"bp={int(q.loc[b, 'bp'])}", source=src)
            # fold: collapsed (>=1.5) vs single-copy (0.5-1.5)
            if hdef.endswith("any_AB"):
                g = q.loc[["group:ge1.5", "group:single_copy_0.5-1.5"], "het_per_kb"].to_numpy(float)
                fold = g[0] / g[1]
                basis = "group rows of the source table"
            else:
                sc, co = q.loc[["0.5-0.8", "0.8-1.2", "1.2-1.5"]], q.loc[["1.5-2", "2-3", "3-5", ">=5"]]
                fold = (co.het_sites.sum() / co.bp.sum()) / (sc.het_sites.sum() / sc.bp.sum())
                basis = "derived here: sum(sites)/sum(bp) over bins"
            folds[(s, hdef)] = fold
            rec("a", "fold_density_ge1.5_vs_single_copy", f"{s}|{hdef}", "ge1.5/0.5-1.5", fold, extra=basis,
                source=src)
    ax.set_yscale("log")
    ax.set_xticks(x, BIN_LABEL, rotation=35, ha="right", rotation_mode="anchor", fontsize=6.5)
    ax.set_xlim(-0.4, len(BINS) - 0.6)
    ax.set_ylim(0.004, 4000)
    ax.set_xlabel("1-kb window depth ratio (GC-corrected; 1 = single copy)", fontsize=6.5)
    ax.set_ylabel("heterozygous-looking SNVs per kb (log scale)", fontsize=6.5)
    ax.tick_params(labelsize=6.5)
    ax.grid(axis="y", which="major", color=GRID, lw=0.5, zorder=0)
    # fold annotations
    lines = ["≥1.5× vs single-copy:"]
    for s in ILLUMINA:
        lines.append(f"{LIB[s]['short'].replace(' Illumina', '')} {folds[(s, 'het_GT_QUAL30_any_AB')]:.0f}× "
                     f"(AB {folds[(s, 'het_GT_QUAL30_AB0.2-0.8_both_strands')]:.0f}×)")
    ax.text(0.995, 0.10, "\n".join(lines), transform=ax.transAxes, ha="right", va="bottom", fontsize=5.6,
            color=TEXT, linespacing=1.3)
    handles = [Line2D([], [], ls=LIB[s]["ls"], lw=1.4, label=LIB[s]["short"], **mkw(s, 4.0)) for s in ILLUMINA]
    handles += [Line2D([], [], color=TEXT2, lw=1.4, label="GT het, QUAL ≥ 30 (markers)"),
                Line2D([], [], color=TEXT2, lw=0.8, ls=(0, (1, 1.2)), label="+ AB 0.2–0.8, both strands")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=5.6, handlelength=2.2,
              borderaxespad=0.2, labelspacing=0.25)


# ======================================================================== (b)
def panel_b(ax, axg):
    src_d, src_i = "diversity_genomewide.tsv", "sample_identity.tsv"
    d = pd.read_csv(RB / src_d, sep="\t")
    d = d[d.site_class == "all"]

    def get(stat, sample):
        r = d[(d.statistic == stat) & (d["sample"] == sample)]
        assert len(r) == 1, (stat, sample)
        r = r.iloc[0]
        return (r.per_kb * 1e3, r.ci95_lo_per_kb * 1e3, r.ci95_hi_per_kb * 1e3, int(round(r.numerator)),
                r.callable_bp)

    rows = []  # (group, label, value tuple, colour, marker, sample key)
    for s in ILLUMINA:
        rows.append(("within one library: heterozygous-looking SNVs", f"{LIB[s]['short']} ({s})",
                     get("het_SNV", s), LIB[s]["col"], LIB[s]["mk"], s))
    rows.append(("fixed differences (opposite homozygotes), joint callable",
                 "Mex Illumina vs Peru PE", get("fixed_difference_opposite_homozygotes", "SRR524725|SRR646564"),
                 TEXT, "o", "SRR524725|SRR646564"))
    rows.append(("fixed differences (opposite homozygotes), joint callable",
                 "Mex Illumina vs Peru MP", get("fixed_difference_opposite_homozygotes", "SRR524725|SRR650708"),
                 TEXT, "o", "SRR524725|SRR650708"))
    rows.append(("fixed differences (opposite homozygotes), joint callable",
                 "Peru PE vs Peru MP", get("fixed_difference_opposite_homozygotes", "SRR646564|SRR650708"),
                 TEXT, "o", "SRR646564|SRR650708"))
    for s in ILLUMINA:
        rows.append(("homozygous differences from the WBPS19 reference genotype",
                     f"{LIB[s]['short']} vs WBPS19", get("hom_alt_SNV", s), LIB[s]["col"], LIB[s]["mk"], s))
    # y layout with group gaps
    y, ys, groups = 0.0, [], []
    last = None
    for g, *_ in rows:
        if g != last:
            if last is not None:
                y += 0.9
            groups.append((g, y))
            y += 0.75
            last = g
        ys.append(y)
        y += 1.0
    ys = np.array(ys)
    for (g, lab, (v, lo, hi, n, bp), col, mk, key), yy in zip(rows, ys):
        ax.plot([lo, hi], [yy, yy], color=col, lw=1.4, solid_capstyle="round", zorder=2)
        kw = mkw(key, 4.5) if key in LIB else dict(marker="o", ms=4.5, color=col, mec="white", mew=0.6)
        ax.plot(v, yy, zorder=3, ls="none", clip_on=False, **kw)
        txt = f"{v:.1f} ({lo:.1f}–{hi:.1f})  n={n:,}" if v > 0 else f"0  (0 of {bp / 1e6:.1f} Mb)"
        ax.text(max(hi, v) + 1.0, yy, txt, va="center", ha="left", fontsize=5.6, color=TEXT)
        ax.text(-1.8, yy, lab, va="center", ha="right", fontsize=6.0, color=TEXT)
        rec("b", "per_Mb_95CI", f"{g}|{lab}", key, v, lo, hi, n, extra=f"callable_bp={bp:.0f}", source=src_d)
    for g, gy in groups:
        ax.text(-0.70, gy - 0.05, g, va="center", ha="left", fontsize=6.0, color=TEXT2, style="italic",
                transform=ax.get_yaxis_transform())
    ax.set_ylim(ys.max() + 0.7, -0.6)
    ax.set_xlim(0, 50)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("SNVs per Mb of callable single-copy sequence (95 % CI)", fontsize=6.5)
    ax.tick_params(labelsize=6.5)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)

    # ---- genotype membership grid
    ident = pd.read_csv(RB / src_i, sep="\t")

    def ival(test, comp, site_set, metric):
        r = ident[(ident.test == test) & (ident.comparison == comp) & (ident.site_set == site_set) &
                  (ident.metric == metric)]
        assert len(r) == 1, (test, comp, site_set, metric)
        return float(r.iloc[0].value), r.iloc[0].n_sites

    f869, n869 = ival("a_454_vs_Mexico_Illumina", "SRR522869", "MX_hom_alt", "fraction_opposite")
    f531, n531 = ival("a_454_vs_Peru_Illumina", "SRR644531", "PE_both_hom_alt", "fraction_opposite")
    oh, _ = ival("a_illumina_pairs", "SRR646564 vs SRR650708", "jointly callable", "opposite_homozygotes_per_kb")
    bp_pp, _ = ival("a_illumina_pairs", "SRR646564 vs SRR650708", "jointly callable", "joint_callable_bp")
    cols = ["TsM\nref.", "TsM\nIllumina", "Peru\nIllumina", "Peru\n454"]
    libs = [("WBPS19", [0], "assembly consensus"),
            ("SRR522869", [0], f"REF-only at {f869 * 100:.0f} % of {int(n869):,} Mex-Ill. hom-alt"),
            ("SRR524725", [1], "hom. differences from WBPS19 (above)"),
            ("SRR522868", [0, 1], "pool: both alleles at 22–31 % of sites"),
            ("SRR646564", [2], f"PE vs MP: {oh:.0f} fixed diff. in {bp_pp / 1e6:.1f} Mb"),
            ("SRR650708", [2], "and identical mitogenomes"),
            ("SRR644531", [3], f"REF-only at {f531 * 100:.0f} % of {int(n531):,} Peru-Ill. hom-alt")]
    for j, c in enumerate(cols):
        axg.text(j, -0.7, c, ha="center", va="bottom", fontsize=5.4, color=TEXT2, linespacing=1.1)
    for i, (lib, members, note) in enumerate(libs):
        info = LIB[lib]
        axg.text(-0.55, i, f"{lib} {info['short']}" if lib != "WBPS19" else "WBPS19 reference", ha="right",
                 va="center", fontsize=5.6, color=TEXT)
        for j in [j for j in range(len(cols)) if j not in members]:
            axg.plot(j, i, marker="o", ms=4, color=GRID, ls="none", zorder=1)
        for j in members:
            axg.plot(j, i, ls="none", zorder=3, **mkw(lib, 7.5 if info["mk"] == "*" else 5.5))
        if len(members) > 1:
            axg.plot(members, [i, i], color=info["col"], lw=0.8, zorder=2)
        axg.text(len(cols) - 0.5, i, note, ha="left", va="center", fontsize=5.3, color=TEXT2)
        rec("b", "genotype_membership", lib, ";".join(cols[j].replace("\n", " ") for j in members), 1,
            extra=note, source=src_i)
    axg.set_xlim(-0.5, len(cols) - 0.5)
    axg.set_ylim(len(libs) - 0.5, -1.0)
    axg.axis("off")
    axg.plot([1.5, 1.5], [-0.4, len(libs) - 0.5], color=GRID, lw=0.6)


# ======================================================================== (c)
LOCI = [("L050", "TSOL18"), ("L079", "TSOL16"), ("L012", "Tso31"), ("L011", "TSO45-type"),
        ("L014", "TSO45-type"), ("L047", "TSO45-type"), ("L119", "TSO45-type")]
PUBLISHED = {("L050", "H69Y"): "AF017788", ("L079", "T37M"): "TSOL16B", ("L079", "Y38H"): "TSOL16B",
             ("L119", "E20K"): "TSO45-1A", ("L119", "E91K"): "TSO45-1A"}
INTERMEDIATE = {"PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous", "multimap_only",
                "fixed_alt", "sample_specific_in_collapsed", "library_discordant_in_collapsed"}
CLASS_STYLE = {  # fill encodes the site class (colour is reserved for libraries)
    "shared": dict(mfc=TEXT, mec=TEXT, label="paralogous variant shared by Mexico and Peru"),
    "libdisc": dict(mfc="white", mec=TEXT, label="library-discordant (Peru Illumina + Mexican 454, "
                                                   "not Mexican Illumina)"),
    "specific": dict(mfc="#ee7fac", mec=TEXT, label="in one isolate's Illumina library only"),
}
CONS_MARKER = {"synonymous": "o", "nonsynonymous": "^", "frameshift": "X"}


def site_class(r):
    cls = {s: r[f"class_{s}"] for s in ILLUMINA}
    if any(cls[s] == "library_discordant_in_collapsed" for s in ILLUMINA[1:]):
        return "libdisc"
    mex = cls["SRR524725"] in INTERMEDIATE and cls["SRR524725"] != "sample_specific_in_collapsed"
    peru = any(cls[s] in INTERMEDIATE and cls[s] != "sample_specific_in_collapsed" for s in ILLUMINA[1:])
    if mex and peru:
        return "shared"
    return "specific"


def regions(row):
    """Protein regions with agent C2's rule (README_variants_family.md section 5)."""
    L = int(row.protein_length)
    sp = 0
    if str(row.sp_consensus) in ("yes", "one_method"):
        sp = int(row.sp_deepsig_cleave_after if pd.notna(row.sp_deepsig_cleave_after)
                 else row.sp_sigcleave_cleave_after)
    doms = [tuple(map(int, x.split("-"))) for x in str(row.fnIII_domains_OAF).split(";") if "-" in x]
    out = []
    if sp:
        out.append(("SP", 1, sp))
    prev = sp
    for i, (a, b) in enumerate(doms, 1):
        if a > prev + 1:
            out.append(("linker", prev + 1, a - 1))
        out.append((f"FnIII{i}" if len(doms) > 1 else "FnIII", a, b))
        prev = b
    if L > prev:
        out.append(("C-term", prev + 1, L))
    return L, out


def spread(xs, mind, lo, hi):
    """1-D repel: keep order, minimum spacing mind, stay inside [lo, hi], stay close to the true x."""
    xs = np.asarray(xs, float)
    n = len(xs)
    if n == 0:
        return xs
    if (n - 1) * mind > hi - lo:
        mind = (hi - lo) / max(n - 1, 1)
    p = xs.copy()
    for _ in range(500):
        p = np.clip(p, lo, hi)
        moved = False
        for i in range(1, n):
            gap = p[i] - p[i - 1]
            if gap < mind - 1e-9:
                push = (mind - gap) / 2
                p[i - 1] -= push
                p[i] += push
                moved = True
        p = np.clip(p, lo, hi)
        if not moved:
            break
    for i in range(1, n):  # final forward pass guarantees the spacing
        p[i] = max(p[i], p[i - 1] + mind)
    if p[-1] > hi:
        p -= p[-1] - hi
    return p


def panel_c(ax):
    src_m = "named_antigen_site_matrix.tsv"
    m = pd.read_csv(RB / src_m, sep="\t")
    m["locus"] = m.primary_locus.str.split(":").str[1]
    m = m[m.locus.isin([l for l, _ in LOCI]) & m.consequence.isin(list(CONS_MARKER))].copy()
    # protein position: from aa_change (indels are written del<n>bp@aa<pos> / ins<n>bp@aa<pos>)
    m["aa_pos"] = m.aa_change.map(lambda a: int(re.search(r"(\d+)", a.split("@aa")[-1] if "@aa" in a else a)
                                                .group(1)))
    m["site_class"] = m.apply(site_class, axis=1)
    fam = pd.read_csv(FAM, sep="\t")
    fam = fam[fam.assembly_tag == "tsol_wbps"].set_index("locus")
    dep = pd.read_csv(RB / "locus_depth_copy_number.tsv", sep="\t", low_memory=False,
                      usecols=["sample_id", "target_id", "norm_all_gc", "ci_all_low", "ci_all_high"])
    dep = dep[dep.target_id.str.endswith("|CDS_union")].set_index(["target_id", "sample_id"])

    XMAX = 258
    XLEFT = -82          # left margin (in aa units) for the track annotations
    BAR_H = 0.42
    AF_LO, AF_HI = 0.95, 2.25   # bar heights: AF 0 .. 1 mapped to this band
    SYM_Y, LAB_Y = 2.52, 2.75
    H_FULL, H_EMPTY = 3.8, 2.25  # track heights (with / without variable sites)
    y_top = 0.0
    for locus, name in LOCI:
        sub = m[m.locus == locus].sort_values(["aa_pos", "pos", "alt"])
        h = H_FULL if len(sub) else H_EMPTY
        y0 = y_top - h  # baseline of the protein bar
        y_top = y0 - 0.6
        row = fam.loc[f"tsol_wbps:{locus}"]
        L, regs = regions(row)
        for reg, a, b in regs:
            fc = {"SP": "#bdbdbd", "linker": "#f4f4f4", "C-term": "#e0e0e0"}.get(reg, "#8f8f8f")
            ax.add_patch(Rectangle((a - 0.5, y0), b - a + 1, BAR_H, fc=fc, ec="white", lw=0.6, zorder=2))
            if b - a + 1 >= 14:
                ax.text((a + b) / 2, y0 + BAR_H / 2, reg, ha="center", va="center", fontsize=5.2,
                        color="white" if reg.startswith("FnIII") else TEXT, zorder=3)
            rec("c", "protein_region", f"{locus}", f"{a}-{b}", np.nan, extra=reg, source="family_loci.tsv")
        ax.add_patch(Rectangle((0.5, y0), L, BAR_H, fc="none", ec=TEXT2, lw=0.6, zorder=3))
        ax.text(L + 3, y0 + BAR_H / 2, f"{L} aa", ha="left", va="center", fontsize=5.3, color=TEXT2)
        # left-margin annotations
        ratios = []
        for s in ILLUMINA:
            r = dep.loc[(f"OAF|tsol_wbps:{locus}|CDS_union", s)]
            ratios.append(r.norm_all_gc)
            rec("c", "locus_CDS_depth_ratio", f"{locus}|{s}", s, r.norm_all_gc, r.ci_all_low, r.ci_all_high,
                source="locus_depth_copy_number.tsv")
        comp = str(row.completeness).replace("_", " ")
        top = y0 + (h if len(sub) else h) - 0.1
        ax.text(XLEFT, top, f"{name} ({locus})", ha="left", va="top", fontsize=6.6, color=TEXT, fontweight="bold")
        ax.text(XLEFT, top - 0.58, "depth ratio Mex / PE / MP:\n" + " / ".join(f"{v:.2f}" for v in ratios),
                ha="left", va="top", fontsize=5.6, color=TEXT, linespacing=1.2)
        pubs = [(a, PUBLISHED[(locus, a)]) for a in sub.aa_change if (locus, a) in PUBLISHED]
        extra = f"model: {comp}"
        if pubs:
            tag = pubs[0][1]
            extra += "\nbold = " + {"AF017788": "published AF017788 (TSOL18)",
                                     "TSOL16B": "TSOL16B-type copy",
                                     "TSO45-1A": "published TSO45-1A"}[tag]
        ax.text(XLEFT, top - 1.85, extra, ha="left", va="top", fontsize=5.2, color=TEXT2, linespacing=1.2)
        if sub.empty:
            ax.text(L / 2, y0 + BAR_H + 0.55, "no variable site in any run (0 sites over the locus ± 2 kb)",
                    ha="center", va="center", fontsize=6.3, color=TEXT, style="italic")
            rec("c", "coding_site", locus, "none", 0, n=0, extra="no variable site", source=src_m)
            continue
        slots = spread(sub.aa_pos.to_numpy(float), 9.6, 4, XMAX - 4)
        xa, xb = min(slots) - 4.5, max(slots) + 4.5
        ax.plot([xa, xb], [y0 + AF_LO] * 2, color=TEXT2, lw=0.4, zorder=1)
        ax.plot([xa, xb], [y0 + (AF_LO + AF_HI) / 2] * 2, color="#c8c8c8", lw=0.45, zorder=1, ls=(0, (2, 2)))
        for (_, r), sx in zip(sub.iterrows(), slots):
            px = r.aa_pos
            ax.plot([px, px, sx], [y0 + BAR_H, y0 + BAR_H + 0.18, y0 + AF_LO - 0.05], color=TEXT2, lw=0.4,
                    zorder=1)
            for j, s in enumerate(ILLUMINA):
                af = float(r[f"AF_{s}"]) if pd.notna(r[f"AF_{s}"]) else 0.0
                bx = sx - 2.6 + j * 2.6
                filled = LIB[s]["filled"]
                ax.add_patch(Rectangle((bx - 1.0, y0 + AF_LO), 2.0, max(af, 0.015) * (AF_HI - AF_LO),
                                       fc=LIB[s]["col"] if filled else "white", ec=LIB[s]["col"],
                                       lw=0 if filled else 0.6, zorder=3))
                rec("c", "allele_fraction", f"{locus}|{r.aa_change}|{r.contig}:{r.pos}{r.ref}>{r.alt}", s, af,
                    n=r[f"DP_{s}"], extra=f"class_{s}={r[f'class_{s}']}", source=src_m)
            st = CLASS_STYLE[r.site_class]
            ax.plot(sx, y0 + SYM_Y, marker=CONS_MARKER[r.consequence],
                    ms=4.0 if r.consequence != "frameshift" else 4.4, mfc=st["mfc"], mec=st["mec"], mew=0.7,
                    ls="none", zorder=4)
            pub = PUBLISHED.get((locus, r.aa_change))
            lab = re.sub(r"@aa\d+$", "", r.aa_change.replace("del", "Δ").replace("ins", "+"))
            ax.text(sx, y0 + LAB_Y, lab, rotation=90, ha="center", va="bottom", fontsize=5.0,
                    color=TEXT, fontweight="bold" if pub else "normal")
            rec("c", "coding_site", f"{locus}|{r.aa_change}", r.aa_pos, np.nan,
                extra=f"{r.contig}:{r.pos} {r.ref}>{r.alt};{r.consequence};{r.protein_region};"
                      f"class={r.site_class};published={pub or ''};slot_x={sx:.1f}", source=src_m)
    ax.set_xlim(XLEFT - 1, XMAX + 20)
    ax.set_ylim(y_top + 0.05, 0.05)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, 250)
    ax.set_xticks(np.arange(0, 251, 50))
    ax.tick_params(labelsize=6.3)
    ax.set_xlabel("amino-acid position in the WBPS19 protein model (symbols are spread out to avoid overlap; "
                  "thin lines lead to the true position)", fontsize=6.3)
    ax.xaxis.set_label_coords((125 - (XLEFT - 1)) / (XMAX + 20 - (XLEFT - 1)), -0.035)
    n_fixed = int((m.site_fixed_mex_vs_peru.notna() & (m.site_fixed_mex_vs_peru.astype(str) != "")).sum())
    rec("c", "fixed_mex_vs_peru_coding_sites", "7 loci", "count", n_fixed, n=len(m), source=src_m)
    return m, n_fixed


def legend_c(ax, m, n_fixed):
    ax.axis("off")
    h = [Line2D([], [], marker=CONS_MARKER[c], ls="none", mfc=TEXT, mec=TEXT, ms=4.0, label=c)
         for c in CONS_MARKER]
    h += [Line2D([], [], marker="s", ls="none", ms=4.3, mfc=v["mfc"], mec=v["mec"], mew=0.7, label=v["label"])
          for v in CLASS_STYLE.values()]
    h += [Patch(fc=LIB[s]["col"] if LIB[s]["filled"] else "white", ec=LIB[s]["col"], lw=0 if LIB[s]["filled"] else 0.8,
                label=f"allele fraction (bar height 0–1), {LIB[s]['short']}") for s in ILLUMINA]
    ax.legend(handles=h, loc="upper left", ncol=3, fontsize=5.6, handlelength=1.2, columnspacing=1.2,
              labelspacing=0.3, borderaxespad=0.0, bbox_to_anchor=(0.0, 1.0))
    counts = m.site_class.value_counts()
    ax.text(0.0, 0.02,
            f"{len(m)} coding variants ({int((m.consequence == 'nonsynonymous').sum())} nonsynonymous, "
            f"{int((m.consequence == 'synonymous').sum())} synonymous, {int((m.consequence == 'frameshift').sum())}"
            f" frameshift): {counts.get('shared', 0)} shared, {counts.get('libdisc', 0)} library-discordant, "
            f"{counts.get('specific', 0)} in one library only.  Fixed Mexico-vs-Peru coding differences: {n_fixed}.",
            transform=ax.transAxes, fontsize=6.0, color=TEXT, va="bottom", ha="left", fontweight="bold")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default=str(RB), help="output directory (default results/read_based)")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    figstyle.setup()
    check_palette()
    W, H = 7.2, 9.6
    fig = plt.figure(figsize=(W, H))

    def axes_in(left, bottom, width, height):  # inches -> figure fraction
        return fig.add_axes([left / W, bottom / H, width / W, height / H])

    ax_a = axes_in(0.45, 6.95, 2.25, 2.45)
    ax_b = axes_in(4.30, 7.95, 1.80, 1.50)
    ax_g = axes_in(4.18, 6.32, 1.38, 0.92)
    ax_l = axes_in(0.05, 5.62, 7.10, 0.42)
    ax_c = axes_in(0.05, 0.40, 7.10, 5.10)
    panel_a(ax_a)
    panel_b(ax_b, ax_g)
    m, n_fixed = panel_c(ax_c)
    legend_c(ax_l, m, n_fixed)
    for x, y, lab in [(0.02, 9.42, "a"), (2.98, 9.42, "b"), (0.02, 6.10, "c")]:
        fig.text(x / W, y / H, lab, fontsize=10, fontweight="bold", va="bottom", ha="left", color=TEXT)
    fig.text(2.98 / W, 7.48 / H, "which libraries carry the same genotype (columns = genotypes)", fontsize=6.0, color=TEXT2,
             style="italic", va="bottom", ha="left")
    figstyle.save(fig, str(out / "fig_read_variants"))
    pd.DataFrame(ROWS).to_csv(out / "fig_read_variants_data.tsv", sep="\t", index=False)
    print(f"wrote {out}/fig_read_variants.(png|pdf) and fig_read_variants_data.tsv ({len(ROWS)} rows)")


if __name__ == "__main__":
    main()
