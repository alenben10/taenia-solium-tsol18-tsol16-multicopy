#!/usr/bin/env python3
"""FigS11 - read-based variation (W2, GENOTYPE scale).

Plan row FigS11 A-C (old results/read_based/fig_read_variants.png, kept with changes; existing_figures_verdict.tsv and
existing_figures_critique.tsv rows of that file):
  A  heterozygous-looking sites per kb of 1-kb genome windows, by window depth relative to single-copy depth (the
     window-depth classes of the read team), for the three Illumina libraries (registry markers); filled = every site
     genotyped heterozygous (QUAL >= 30), open = the stricter allele-balance definition; collapse threshold at the
     1.5 class boundary, labelled in words. 48 points: no density needed (> 300 rule), no line, no fit.
  B  which libraries share a genotype: for every library (registry order), the fraction of reads that carry the
     non-WBPS19 base at three site sets defined by homozygous genotype calls of the Illumina libraries (sites where
     only Mexican genotype A, only Peruvian genotype 1, or both genotypes are homozygous for a non-WBPS19 base);
     seq_blue 0-1, values printed; the Zambian material is not in the identity analysis (not assessed).
  C  read-supported coding variants at the named loci other than TSOL18 and TSOL16 (those are Fig 4C, 4D): one cell
     per site x library (all nine libraries in registry order): fraction of reads with the variant only where at
     least 20 reads cover the site (same seq_blue scale as B); 0 of >= 20 reads = 'not seen' (open circle); fewer than
     20 reads = light cell (dot if the variant is on any read); no reads / library not analysed = not assessed.
     k and n of every cell are columns of the plotted-data table. Counts = variants_family_loci q0 (no base-quality
     filter, duplicates removed; n = all reads covering the site, as in Table S13), asserted equal to the Table S13 source (published_variant_read_support, q0) at
     every site that both tables hold, and to the rendered Table S13 when it exists.
Deviation (reported): the brief's k/n rows of Fig 4C/D cannot carry 52 sites x 9 libraries at 8 pt on one page; the
k/n grammar is kept in the data table and the cell states.

Inputs are read through figio only; the locus list of variants_family_loci pre-dates the membership freeze (DRAFT).
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS11_read_variants.py
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent      # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402
from matplotlib.lines import Line2D             # noqa: E402
from matplotlib.patches import Rectangle        # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402

FIG = "FigS11"
S = fs.semantics
ALL = list(S.LIBRARY_ORDER)
THREE = list(S.THREE_ILLUMINA)
COLLAPSE = 1.5            # collapse threshold (consistency_rules section 4: "collapsed (at or above 1.5 times ...)")
CELL_MM, CELL_B_MM = 3.6, 17.0   # cell height (one 8-pt label row) and width of the printed-value cells of B
MIN_N = 20                # fraction only where >= 20 reads cover the site (brief; FIGURE_PLAN Fig 4)
MAPPABILITY = "kmer74_unique"                                  # the read team's primary window mask
HET_ALL, HET_STRICT = "het_GT_QUAL30_any_AB", "het_GT_QUAL30_AB0.2-0.8_both_strands"
# panel C: classes of variants_family_loci that mean "the variant is read-supported in this library"
SUPPORTED = {"PSV_candidate", "polymorphic_single_copy", "fixed_alt", "intermediate_AF_depth_ambiguous",
             "sample_specific_in_collapsed", "library_discordant_in_collapsed"}
SKIP_ANTIGENS = {"TSOL18", "TSOL16"}            # drawn in Fig 4C and 4D (plan row FigS11 changes_required)
# display names of the named loci (existing_figures_critique: 'TSO45-4-type' label for L011; nomenclature_synonyms row
# 'TSO45-4-type two-FnIII product (contig-edge model)' = tsol_wbps:L011)
LOCUS_NAME = {"L011": "TSO45-4-type"}
# panel B: site sets of sample_identity (test a_admixture_minor_reads) -> column head, and the Illumina libraries that
# are homozygous for the non-WBPS19 base at that set (definition of the set; the others are homozygous WBPS19)
SITE_SETS = [("MX_homalt__PE_homref_both", "Mexican genotype A", {"SRR524725"}),
             ("MX_homref__PE_homalt_both", "Peruvian genotype 1", {"SRR646564", "SRR650708"}),
             ("all3_homalt", "both genotypes", {"SRR524725", "SRR646564", "SRR650708"})]


# ================================================================================================ panel A data
def _bin_bounds(lab: str) -> tuple[float, float]:
    if lab.startswith("<"):
        return 0.0, float(lab[1:])
    if lab.startswith(">="):
        return float(lab[2:]), np.inf
    a, b = lab.split("-")
    return float(a), float(b)


def _bin_label(lab: str) -> str:
    return lab.replace(">=", "≥").replace("-", "–")


def data_a(h: pd.DataFrame) -> pd.DataFrame:
    h = h[(h.mappability_filter == MAPPABILITY) & ~h.window_ratio_bin.str.startswith("group:")
          & h.het_definition.isin([HET_ALL, HET_STRICT])].copy()
    bins = sorted(h.window_ratio_bin.unique(), key=lambda s: _bin_bounds(s)[0])
    libs = [a for a in ALL if a in set(h["sample"])]
    if libs != THREE:
        raise ValueError(f"het_vs_depth libraries {libs} != the three Illumina libraries {THREE}")
    rows = []
    for (acc, hd, b), g in h.groupby(["sample", "het_definition", "window_ratio_bin"]):
        if len(g) != 1:
            raise ValueError(f"het_vs_depth: {len(g)} rows for {acc} {hd} {b}")
        r = g.iloc[0]
        lo, hi = _bin_bounds(b)
        q = re.search(r"QUAL(\d+)", hd)
        ab = re.search(r"AB([\d.]+)-([\d.]+)", hd)
        rows.append(dict(panel="A", library=acc, library_label=S.library_label(acc), window_ratio_bin=b,
                         bin_label=_bin_label(b), bin_index=bins.index(b), bin_low=lo, bin_high=hi,
                         het_definition=hd, filled=hd == HET_ALL, qual_min=int(q.group(1)),
                         allele_balance_min=float(ab.group(1)) if ab else np.nan,
                         allele_balance_max=float(ab.group(2)) if ab else np.nan,
                         window_bp=int(r.bp), het_sites=int(r.het_sites), het_per_kb=float(r.het_per_kb),
                         mappability_filter=MAPPABILITY))
    a = pd.DataFrame(rows)
    if (a.het_per_kb <= 0).any():
        raise ValueError("het_vs_depth: a zero rate cannot sit on the log axis (needs a zero position)")
    return a, bins


# ================================================================================================ panel B data
def data_b(ident: pd.DataFrame) -> pd.DataFrame:
    adm = ident[ident.test == "a_admixture_minor_reads"].copy()
    rows = []
    for col, (prefix, head, hom_other) in enumerate(SITE_SETS):
        sub = adm[adm.site_set.str.startswith(prefix + " ")]
        if sub.empty:
            raise ValueError(f"sample_identity: no a_admixture_minor_reads rows for site set {prefix}")
        set_n = None
        for acc in ALL:
            base = dict(panel="B", library=acc, library_label=S.library_label(acc), site_set=prefix, column=head,
                        column_index=col)
            g = sub[sub.comparison == acc]
            if acc in THREE:
                r = g[g.metric == "minor_allele_read_fraction"]
                if len(r) != 1:
                    raise ValueError(f"sample_identity {prefix} {acc}: {len(r)} minor-fraction rows")
                r = r.iloc[0]
                m = re.search(r"minor reads (\d+) of (\d+)", str(r.note))
                k_minor, n = int(m.group(1)), int(m.group(2))
                if abs(k_minor / n - float(r.value)) > 1e-5:
                    raise AssertionError(f"{prefix} {acc}: note {k_minor}/{n} != value {r.value}")
                k_other = n - k_minor if acc in hom_other else k_minor
                set_n = int(r.n_sites)
                rows.append(dict(base, state="value", reads_other_base=k_other, reads=n,
                                 fraction_other_base=k_other / n, sites=int(r.n_sites),
                                 measure="reads with the non-WBPS19 base / reads (pooled over the sites)"))
            elif len(g):
                r = g[g.metric == "ALT_read_fraction_pooled"]
                if len(r) != 1:
                    raise ValueError(f"sample_identity {prefix} {acc}: {len(r)} pooled ALT rows")
                r = r.iloc[0]
                rows.append(dict(base, state="value", fraction_other_base=float(r.value), sites=int(r.n_sites),
                                 measure="reads with the non-WBPS19 base, pooled over sites with >= 2 reads"))
            else:
                rows.append(dict(base, state="not assessed", measure="library not in the identity analysis"))
        for d in rows:
            if d["site_set"] == prefix:
                d["site_set_size"] = set_n
    return pd.DataFrame(rows)


def check_tableS14(b: pd.DataFrame) -> str:
    """the 454 fractions of panel B are rows of Table S14 part C (same source, same metric)"""
    p = next((d / "TableS14.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / "TableS14.tsv").exists()), None)
    if p is None:
        return "TableS14.tsv not rendered: panel B equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    t = t[t.part.str.startswith("C.")]
    tf = pd.to_numeric(t.fraction, errors="coerce")
    to = pd.to_numeric(t.out_of.str.replace(",", "", regex=False), errors="coerce")
    n = 0
    for x in b[(b.state == "value") & b.reads.isna()].itertuples():
        hit = t[(tf.round(4) == round(x.fraction_other_base, 4)) & (to == int(x.sites))
                & t.measure.str.startswith("reads carrying the non-WBPS19 base")]
        if hit.empty:
            raise AssertionError(f"Fig S11B {x.library} {x.site_set}: {x.fraction_other_base:.4f} of {x.sites} sites "
                                 f"not in Table S14 part C")
        n += 1
    return f"{n} pooled fractions of panel B equal to {figio.rel(p)} part C"


# ================================================================================================ panel C data
def _aa_pos(aa: str) -> int:
    m = re.search(r"@aa(\d+)", aa) or re.search(r"(\d+)", aa)
    return int(m.group(1))


def _aa_label(aa: str) -> str:
    m = re.match(r"(del|ins)\d+bp@aa(\d+)$", aa)
    return f"{m.group(2)}fs" if m else aa


def data_c(v: pd.DataFrame) -> pd.DataFrame:
    v = v[v.named_antigen.notna() & v.aa_change.notna() & ~v.named_antigen.isin(SKIP_ANTIGENS)].copy()
    v["locus"] = v.primary_locus.str.split(":").str[1]
    key = ["contig", "pos", "alt"]
    ill = v[v.run.isin(THREE)]
    sup = ill.groupby(key)["class"].apply(lambda s: bool(set(s) & SUPPORTED)).rename("read_supported")
    v = v.merge(sup.reset_index(), on=key)
    n_all = v[key].drop_duplicates().shape[0]
    v = v[v.read_supported]
    sites = v.drop_duplicates(key).copy()
    sites["aa_pos"] = sites.aa_change.map(_aa_pos)
    sites = sites.sort_values(["locus", "aa_pos", "pos", "alt"]).reset_index(drop=True)
    sites["label"] = sites.aa_change.map(_aa_label)
    dup = sites.duplicated(["locus", "label"], keep=False)
    # a second variant base at one codon: primed label (the bases are columns of the data table)
    sites.loc[dup & sites.duplicated(["locus", "label"], keep="first"), "label"] += "′"
    runs = set(v.run)
    rows = []
    for i, s in sites.iterrows():
        g = v[(v.contig == s.contig) & (v.pos == s.pos) & (v.alt == s.alt)].set_index("run")
        for acc in ALL:
            d = dict(panel="C", locus=s.locus, named_antigen=s.named_antigen, site_index=i, contig=s.contig.replace(
                "pathogen_TSM_", ""), pos=int(s.pos), ref=s.ref, alt=s.alt, aa_change=s.aa_change, aa_pos=int(s.aa_pos),
                label=s.label, consequence=s.consequence, library=acc, library_label=S.library_label(acc))
            if acc not in runs or acc not in g.index:
                rows.append(dict(d, state="not assessed", k=np.nan, n=np.nan, fraction=np.nan,
                                 variant_class=np.nan))
                continue
            r = g.loc[acc]
            # n = every read covering the site (dp_q0: also reads with a third base), as Table S13 counts it
            k, n = int(r.alt_q0), int(r.dp_q0)
            state = ("not assessed" if n == 0 else "fraction" if n >= MIN_N and k > 0 else
                     "not seen" if n >= MIN_N else "fewer than 20 reads")
            rows.append(dict(d, state=state, k=k, n=n, fraction=k / n if (n >= MIN_N and k > 0) else np.nan,
                             variant_class=r["class"]))
    c = pd.DataFrame(rows)
    c.attrs["n_coding_all"] = n_all
    return c


def check_published(c: pd.DataFrame, pv: pd.DataFrame) -> str:
    """counts at the sites that Table S13's source also holds are equal (same reads, same q0 filter)"""
    pv = pv.copy()
    pv["contig_s"] = pv.contig.astype(str).str.replace("pathogen_TSM_", "", regex=False)
    n_cmp, sites = 0, set()
    for x in c[c.k.notna()].itertuples():
        g = pv[(pv.contig_s == x.contig) & (pv.pos == x.pos) & (pv.published_base == x.alt)]
        for r in g.itertuples(index=False):
            rr = r._asdict()
            k, dp = rr.get(f"{x.library}_q0_pub"), rr.get(f"{x.library}_q0_depth")
            if k is None or pd.isna(k):
                continue
            if (int(k), int(dp)) != (int(x.k), int(x.n)):
                raise AssertionError(f"Fig S11C {x.contig}:{x.pos} {x.library}: {x.k}/{x.n} vs published_variant_"
                                     f"read_support {int(k)}/{int(dp)} ({r.accession})")
            n_cmp += 1
            sites.add((x.contig, x.pos))
    # the rendered Table S13 (when present): its 'q0' column for the same records
    p = next((d / "TableS13.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / "TableS13.tsv").exists()), None)
    n_tab = 0
    if p is not None:
        t = pd.read_csv(p, sep="\t", dtype=str)
        for x in c[c.k.notna()].itertuples():
            site = f"{x.contig}:{fs.num(x.pos)}"
            rows = t[(t.site == site) & (t.pub == x.alt) & (t.library == x.library_label)]
            want = (f"not seen (0 of {fs.num(x.n)})" if x.k == 0 else f"{fs.num(x.k)} of {fs.num(x.n)}")
            for q0 in rows.q0:
                if x.n == 0:
                    continue
                if q0 != want:
                    raise AssertionError(f"Fig S11C {site} {x.library}: {want} vs Table S13 {q0}")
                n_tab += 1
    tail = f"; {n_tab} cells equal to {figio.rel(p)}" if p is not None else "; TableS13.tsv not rendered"
    return f"{n_cmp} site x library x record counts equal to published_variant_read_support (q0) at {len(sites)} sites" + tail


# ================================================================================================ drawing
def draw_a(ax, a: pd.DataFrame, bins: list):
    dodge = {acc: (i - 1) * 0.24 for i, acc in enumerate(THREE)}
    for r in a.itertuples():
        ax.plot([r.bin_index + dodge[r.library]], [r.het_per_kb], zorder=3, clip_on=False,
                **fs.library_style(r.library, filled=bool(r.filled)))
    ax.set_yscale("log")
    lo, hi = a.het_per_kb.min(), a.het_per_kb.max()
    ax.set_ylim(lo / 1.8, hi * 1.8)
    dec = [10.0 ** e for e in range(int(np.ceil(np.log10(lo / 1.8))), int(np.floor(np.log10(hi * 1.8))) + 1)]
    fs.text.plain_log_axis(ax.yaxis, ticks=dec)
    ax.set_xlim(-0.6, len(bins) - 0.4)
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels([_bin_label(b) for b in bins])
    ax.tick_params(axis="x", length=0)
    i_thr = next(i for i, b in enumerate(bins) if _bin_bounds(b)[1] == COLLAPSE)
    fs.ref_line(ax, i_thr + 0.5, "collapse threshold", orient="v")
    ax.set_xlabel("Window depth relative to single-copy depth")
    ax.set_ylabel("Heterozygous-looking\nsites per kb", linespacing=1.0)


def key_a(a: pd.DataFrame) -> list:
    h = [Line2D([], [], label=S.library_label(acc), **fs.library_style(acc, filled=True)) for acc in THREE]
    strict = a[~a.filled].iloc[0]
    qual = int(a.qual_min.iloc[0])
    h.append(Line2D([], [], marker="o", markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE,
                    markeredgewidth=0.5, linestyle="none", label=f"all heterozygous calls, QUAL ≥ {qual}"))
    h.append(Line2D([], [], marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                    markeredgewidth=0.75, linestyle="none",
                    label=f"read fraction {fs.num(strict.allele_balance_min, 1)}–"
                          f"{fs.num(strict.allele_balance_max, 1)}, both strands"))
    return h


def draw_b(ax, b: pd.DataFrame):
    V = np.full((len(ALL), len(SITE_SETS)), np.nan)
    for r in b[b.state == "value"].itertuples():
        V[ALL.index(r.library), r.column_index] = r.fraction_other_base
    heads = [h.replace(" ", "\n", 1) for _p, h, _s in SITE_SETS]
    fs.heatmap(ax, V, norm=fs.seq_norm(0, 1), annotate=True, fmt="{:.2f}",
               row_labels=[S.library_label(a) for a in ALL], col_labels=heads, col_labels_top=True, rotate_cols=0,
               cell_mm=(CELL_B_MM, CELL_MM))
    ax.set_anchor("NW")
    for t in ax.get_xticklabels():
        t.set_linespacing(1.0)
    ax.set_xlabel("Sites where this genotype is\nhomozygous for a non-WBPS19 base", linespacing=1.0)


def _cell(ax, x, y, state, frac, k, norm):
    """one site x library cell of panel C (the three heat-map states of figstyle plus 'fewer than 20 reads')"""
    if state == "fraction":
        ax.add_patch(Rectangle((x, y), 1, 1, facecolor=fs.map_colour(fs.SEQ_BLUE, norm, frac), edgecolor="none",
                               linewidth=0, zorder=1))
    elif state == "not seen":
        ax.add_patch(Rectangle((x + 0.06, y + 0.06), 0.88, 0.88, facecolor=fs.WHITE, edgecolor=fs.N300,
                               linewidth=fs.LW_HAIR, zorder=1))
        ax.plot([x + 0.5], [y + 0.5], marker="o", markersize=2.5, markerfacecolor=fs.WHITE, markeredgecolor=fs.N500,
                markeredgewidth=0.75, linestyle="none", zorder=3)
    elif state == "fewer than 20 reads":
        ax.add_patch(Rectangle((x, y), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=1))
        if k > 0:
            ax.plot([x + 0.5], [y + 0.5], marker="o", markersize=2.5, markerfacecolor=fs.INK,
                    markeredgecolor=fs.INK, markeredgewidth=0, linestyle="none", zorder=3)
    else:
        p = Rectangle((x, y), 1, 1, **S.CELL_STATES["not_assessed"].patch_kw(), zorder=1)
        ax.add_patch(p)
        p.set_edgecolor("none")
        p.set_linewidth(0)


def draw_c_strip(ax, c: pd.DataFrame, loci: list):
    norm = fs.seq_norm(0, 1)
    sub = c[c.locus.isin(loci)]
    order = sorted(sub.site_index.unique())
    col = {s: j for j, s in enumerate(order)}
    for r in sub.itertuples():
        _cell(ax, col[r.site_index], ALL.index(r.library), r.state, r.fraction, r.k, norm)
    nc = len(order)
    for k in range(nc + 1):
        ax.plot([k, k], [0, len(ALL)], color=fs.WHITE, linewidth=1.0, zorder=2, solid_capstyle="butt")
    for k in range(len(ALL) + 1):
        ax.plot([0, nc], [k, k], color=fs.WHITE, linewidth=1.0, zorder=2, solid_capstyle="butt")
    ax.set_xlim(0, nc)
    ax.set_ylim(len(ALL), 0)
    ax.set_aspect(1, adjustable="box", anchor="NW")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.set_yticks(np.arange(len(ALL)) + 0.5)
    ax.set_yticklabels([S.library_label(a) for a in ALL])
    labs = sub.drop_duplicates("site_index").set_index("site_index").loc[order, "label"].tolist()
    ax.set_xticks(np.arange(nc) + 0.5)
    ax.set_xticklabels(labs, rotation=45, ha="right", va="top", rotation_mode="anchor")
    # locus headings above the cells: bracket line + name; narrow groups alternate between two heights
    x0 = 0
    for gi, locus in enumerate(loci):
        w = sub[sub.locus == locus].site_index.nunique()
        tier = 0 if (w >= 8 or gi % 2 == 0) else 1
        y = -0.35 - tier * 1.25
        ax.plot([x0 + 0.08, x0 + w - 0.08], [y, y], color=fs.N500, linewidth=fs.LW_HAIR, clip_on=False, zorder=2,
                solid_capstyle="butt")
        name = LOCUS_NAME.get(locus, sub[sub.locus == locus].named_antigen.iloc[0])
        text = f"{name} {locus}" if w >= 8 else locus
        ax.text(x0 + 0.05, y - 0.15, text, ha="left", va="bottom", clip_on=False)
        x0 += w
    return nc


def key_c() -> list:
    lv = S.CELL_STATES["not_assessed"]
    h = [Line2D([], [], marker="o", markersize=2.5, markerfacecolor=fs.WHITE, markeredgecolor=fs.N500,
                markeredgewidth=0.75, linestyle="none", label=f"not seen (0 of at least {MIN_N} reads)"),
         Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none",
                   label=f"fewer than {MIN_N} reads; dot: variant on a read"),
         Rectangle((0, 0), 1, 1, **lv.patch_kw(), label="not assessed (no reads or not analysed)")]
    return h


# ================================================================================================ main
def main():
    figio.require_report("reads_locus")      # read/locus results are provisional until the team report exists
    fs.use()
    h = figio.load("het_vs_depth")
    ident = figio.load("sample_identity")
    v = figio.load("variants_family_loci", usecols=["contig", "pos", "ref", "alt", "primary_locus", "named_antigen",
                                                    "aa_change", "consequence", "run", "ref_q0", "alt_q0", "dp_q0",
                                                    "class"],
                   low_memory=False)
    pv = figio.load("published_variant_read_support")
    out = figio.outdir()
    fs.declare_number(MIN_N, source="minimum reads for a printed fraction (FIGURE_PLAN Fig 4; brief for Fig S11C)")

    a, bins = data_a(h)
    b = data_b(ident)
    c = data_c(v)
    for m in (check_tableS14(b), check_published(c, pv)):
        figio.note(m)
        print(m, file=sys.stderr)
    loci = list(dict.fromkeys(c.sort_values("site_index").locus))
    # two strips of whole loci, as even as possible
    widths = [c[c.locus == L].site_index.nunique() for L in loci]
    cut = min(range(1, len(loci)), key=lambda i: abs(sum(widths[:i]) - sum(widths[i:])))
    strips = [loci[:cut], loci[cut:]]

    H = 205
    fig, _ = fs.figure(fs.W2, H, rows=0)
    top, mid = fs.subfigures(fig, 2, 1, height_ratios=[52, H - 52])
    ax_a = top.subplots()
    draw_a(ax_a, a, bins)
    fs.legend(top, key_a(a), where="right upper", ncol=1)
    ax_b, ax_c1, ax_c2 = mid.subplots(3, 1, height_ratios=[1, 1, 1])
    draw_b(ax_b, b)
    draw_c_strip(ax_c1, c, strips[0])
    draw_c_strip(ax_c2, c, strips[1])
    # one colour scale for B and C (the same measure), beside B in the free width of the page
    fs.colourbar(mid, ax_b, cmap="seq_blue", norm=fs.seq_norm(0, 1), label="Reads with a non-WBPS19\nbase (fraction)",
                 ticks=[0, 0.5, 1], length_mm=28, at_mm=(14, -CELL_MM * len(ALL) / 2), at_from=(1, 1))
    fs.legend(mid, key_c(), where="lower center", ncol=3)
    fs.panel_letters([ax_a, ax_b, ax_c1])
    summ = pd.DataFrame([dict(panel="C", element="coding sites at the named loci other than TSOL18 and TSOL16",
                              sites_all=int(c.attrs["n_coding_all"]), sites_read_supported=int(c.site_index.nunique()),
                              loci=", ".join(loci))])
    plotted = pd.concat([a, b, c, summ], ignore_index=True)
    if os.environ.get("FIG_PREVIEW_DIR"):          # coder's look during iteration only: never a product
        fs.save(fig, FIG, data=plotted, outdir=os.environ["FIG_PREVIEW_DIR"], colour_scale="GENOTYPE", strict=False)
        return
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
