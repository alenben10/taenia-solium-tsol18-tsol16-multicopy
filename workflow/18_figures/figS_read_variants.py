#!/usr/bin/env python3
"""`s_read_variants` - which libraries share a genotype, and the published TSO45-type sites on reads (W2).

Panels (figures/FIGURE_SET_FINAL.tsv row s_read_variants; brief redesign/WP-4.md; old Fig S11 B and C):
  A  which libraries share a genotype: for every library (columns, registry order), the percentage of reads carrying
     the non-WBPS19 base at three site sets defined by homozygous genotype calls of the Illumina libraries (rows);
     values printed; the Zambian runs are not in the identity analysis (not assessed).
  B  the published TSO45-type differences at the three TSO45-type loci counted on the reads of all nine libraries
     (the read team's canonical counts: base quality >= 20, duplicates excluded - the one counting rule of lead ruling
     5), turned: sites as rows in two blocks, libraries as columns aligned with A; the three diagnostic sites of the
     TSO45-3A/5A-type copy are bracketed ('copy differs between genotypes', S-035).
     Cell states: percentage colour where >= 20 reads cover the site and the base is on a read; 'not seen' (0 of >= 20
     reads, open circle); fewer than 20 reads (light cell, dot when the base is on a read); not assessed (no read,
     hatch). k and n of every cell are columns of the plotted-data table.
  Change against old S11C: the round-1 matrix of de-novo coding variants (no base-quality filter) is replaced by the
  read team's published-site counts, the only counts under the ruled counting rule; the round-1 per-site classes stay
  in ts_genotypes.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation, blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_read_variants"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_read_variants"
S = fs.semantics
NM = fs.names
ALL = list(S.LIBRARY_ORDER)
THREE = list(S.THREE_ILLUMINA)
MIN_N = 20
QUANTITY = "Non-WBPS19 base\n(% of reads)"
# panel A: site sets of sample_identity (test a_admixture_minor_reads) -> row label, Illumina libraries homozygous for
# the non-WBPS19 base at that set (definition of the set)
SITE_SETS = [("MX_homalt__PE_homref_both", "Mexican genotype A", {"SRR524725"}),
             ("MX_homref__PE_homalt_both", "Peruvian genotype 1", {"SRR646564", "SRR650708"}),
             ("all3_homalt", "both genotypes", {"SRR524725", "SRR646564", "SRR650708"})]
# display names of the three TSO45-type loci: gene first, WormBase ParaSite gene id or contig (lead ruling 2: no
# locus ids); from the member table's corrected names (results/integrated/gene_models/family_member_table.tsv)
LOCUS_HEAD = {"tsol_wbps:L011": "TSO45-4-type, TsM_001089500",
              "tsol_wbps:L014": "TSO45-type, TsM_000794200",
              "tsol_wbps:L119": "TSO45-1A/2A/3A/5A-type, contig_04413"}
TYPE_KEY = "r2read_var_TSO45_3A5A_type__SRR524725__counts"     # the read team's three diagnostic features
# geometry (mm): page 170 wide; columns at PITCH (>= 5.1 mm for 45-degree heads); rows 3.6 mm
W_MM, H_MM = 170, 185
PITCH, ROW = 6.5, 3.6               # A and the left block of B: annotated cells of A need >= 6.5 mm (QA editor pass)
PITCH_R = 5.2                       # right block of B (no numerals; 45-degree heads need >= 5.1 mm)
LEFT_LABEL, RIGHT_LABEL, GAP = 27.0, 21.0, 1.5
GAP_R = 2.5                      # between the left and the right block of B
X0 = 1.5
TOP_A = 41.0                     # top of panel A (below the 45-degree head band)
TOP_B = 62.0                     # top of the two blocks of panel B


# ================================================================================================ panel A data
def data_a() -> pd.DataFrame:
    ident = figio.load("sample_identity")
    adm = ident[ident.test == "a_admixture_minor_reads"]
    rows = []
    for r_i, (prefix, head, hom_other) in enumerate(SITE_SETS):
        sub = adm[adm.site_set.str.startswith(prefix + " ")]
        if sub.empty:
            raise ValueError(f"sample_identity: no a_admixture_minor_reads rows for site set {prefix}")
        for acc in ALL:
            base = dict(panel="A", library=acc, library_label=S.library_label(acc), site_set=prefix,
                        row_label=head, row_index=r_i)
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
                rows.append(dict(base, state="value", reads_other_base=k_other, reads=n,
                                 pct_other_base=100 * k_other / n, sites=int(r.n_sites),
                                 measure="reads with the non-WBPS19 base / reads (pooled over the sites)"))
            elif len(g):
                r = g[g.metric == "ALT_read_fraction_pooled"]
                if len(r) != 1:
                    raise ValueError(f"sample_identity {prefix} {acc}: {len(r)} pooled rows")
                r = r.iloc[0]
                rows.append(dict(base, state="value", pct_other_base=100 * float(r.value), sites=int(r.n_sites),
                                 fraction_other_base=float(r.value),
                                 measure="reads with the non-WBPS19 base, pooled over sites with >= 2 reads"))
            else:
                rows.append(dict(base, state="not assessed", measure="library not in the identity analysis"))
    return pd.DataFrame(rows)


def check_tableS7(a: pd.DataFrame) -> str:
    """the pooled 454 fractions of A are rows of ts_genotypes part C (same source, same metric)"""
    p = next((d / "TableS7.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / "TableS7.tsv").exists()), None)
    if p is None:
        return "TableS7.tsv not rendered: panel A equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    t = t[t.part.str.startswith("C.")]
    tf = pd.to_numeric(t.fraction, errors="coerce")
    to = pd.to_numeric(t.out_of.str.replace(",", "", regex=False), errors="coerce")
    n = 0
    for x in a[(a.state == "value") & a.reads.isna()].itertuples():
        hit = t[(tf.round(4) == round(x.fraction_other_base, 4)) & (to == int(x.sites))
                & t.measure.str.startswith("reads carrying the non-WBPS19 base")]
        if hit.empty:
            raise AssertionError(f"Fig S9A {x.library} {x.site_set}: {x.fraction_other_base:.4f} of {x.sites} "
                                 f"sites not in {figio.rel(p)} part C")
        n += 1
    return f"{n} pooled fractions of panel A equal to {figio.rel(p)} part C"


# ================================================================================================ panel B data
def _row_label(r) -> str:
    aa = r.aa_change
    if isinstance(aa, str) and aa:
        return aa.split(" ")[0]
    pos = fs.num(int(r.pos))
    return f"{r.diff_type}, {pos}" if bool(r.in_cds) else f"non-coding, {pos}"


def data_b() -> tuple[pd.DataFrame, list]:
    # HANDOVER: canonical variant counts (lead ruling 5): the read team's figure table until the handover
    v = figio.load("variant_fractions_r2")
    s = figio.load("variant_counts_summary")
    kn = figio.load("key_numbers_r2_reads")
    v = v[(v.site_class == "c_TSO45") & (v.fragment_class == "all")]
    rule = set(v["filter"])
    if len(rule) != 1 or not next(iter(rule)).startswith("base quality >= 20"):
        raise ValueError(f"variant_fractions_r2: counting rule changed: {rule}")
    meta = s[s.site_class == "c_TSO45"].drop_duplicates("site_id").set_index("site_id")
    # the three diagnostic features of the TSO45-3A/5A-type copy, as the read team defines them (key definition)
    k = kn[kn.name == TYPE_KEY]
    if len(k) != 1:
        raise ValueError(f"key {TYPE_KEY}: {len(k)} rows")
    type_pos = [int(x) for x in re.findall(r"\((\d+)\)", str(k.iloc[0].definition))]
    if len(type_pos) != 3:
        raise ValueError(f"key {TYPE_KEY}: diagnostic positions {type_pos}")
    sites = []
    for sid in dict.fromkeys(v.site):
        m = meta.loc[sid]
        sites.append(dict(site=sid, locus=m.locus, contig=m.contig.replace("pathogen_TSM_", ""), pos=int(m.pos),
                          site_label=m.site_label, records=m.published_records_with_alt,
                          row_label=_row_label(m), type_3a5a=(m.locus == "tsol_wbps:L119" and int(m.pos) in type_pos)))
    st = pd.DataFrame(sites)
    if int(st.type_3a5a.sum()) != 3:
        raise ValueError("the three TSO45-3A/5A-type sites were not found")
    rows = []
    for x in st.itertuples():
        g = v[v.site == x.site]
        for acc in ALL:
            r = g[g.library == acc]
            if len(r) != 1:
                raise ValueError(f"{x.site} {acc}: {len(r)} rows")
            r = r.iloc[0]
            kk, n = int(r.alt), int(r.total)
            state = ("not assessed" if n == 0 else "value" if (n >= MIN_N and kk > 0) else
                     "not seen" if n >= MIN_N else "fewer than 20 reads")
            rows.append(dict(panel="B", site=x.site, gene=LOCUS_HEAD[x.locus], contig=x.contig, pos=x.pos,
                             site_label=x.site_label, row_label=x.row_label, published_records=x.records,
                             tso45_3a5a_type_feature=x.type_3a5a, library=acc, library_label=S.library_label(acc),
                             k=kk, n=n, pct=100 * kk / n if n else np.nan, state=state,
                             counting_rule=next(iter(rule))))
    b = pd.DataFrame(rows)
    ga = b[b.tso45_3a5a_type_feature & (b.library == "SRR524725")].sort_values("pos")
    want = str(k.iloc[0].value)
    got = ", ".join(NM.frac(r.k, r.n) for r in ga.itertuples())
    if got != want:
        raise AssertionError(f"TSO45-3A/5A-type counts in Mexican genotype A {got} != key {want}")
    return b, type_pos


def blocks(b: pd.DataFrame) -> tuple[list, list]:
    """two blocks of rows: [('head', text) | ('bracket', text) | ('site', site_id)]: L011 + L014 left, L119 right
    with the three TSO45-3A/5A-type features first under their bracket"""
    st = b.drop_duplicates("site")
    left, right = [], []
    for locus_head in (LOCUS_HEAD["tsol_wbps:L011"], LOCUS_HEAD["tsol_wbps:L014"]):
        left.append(("head", locus_head))
        left += [("site", s) for s in st[st.gene == locus_head].sort_values("pos").site]
    lh = LOCUS_HEAD["tsol_wbps:L119"]
    sub = st[st.gene == lh]
    right.append(("head", lh))
    # the bracket names the copy and gives the evidence (reads of Mexican genotype A at its three diagnostic sites,
    # the ruled counting rule; asserted equal to the read team's key in data_b) instead of a sentence (QA editor pass)
    ga = b[b.tso45_3a5a_type_feature & (b.library == "SRR524725")].sort_values("pos")
    ga_txt = ", ".join(NM.frac(r.k, r.n) for r in ga.itertuples())
    right.append(("bracket", f"TSO45-3A/5A-type copy; {S.LIBRARY['SRR524725'].platform_label} reads: {ga_txt}"))
    right += [("site", s) for s in sub[sub.tso45_3a5a_type_feature].sort_values("pos").site]
    right.append(("head2", "other published sites"))
    right += [("site", s) for s in sub[~sub.tso45_3a5a_type_feature].sort_values("pos").site]
    return left, right


def check_tableS6(b: pd.DataFrame) -> str:
    p = next((d / "TableS6_D.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / "TableS6_D.tsv").exists()), None)
    if p is None:
        return "TableS6_D not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    n = 0
    for x in b.itertuples():
        r = t[(t.site == x.site_label) & (t.position.str.replace(",", "") == f"{x.contig}:{x.pos}") &
              (t.library == x.library_label)]
        if len(r) != 1:
            raise AssertionError(f"Table S6 part D: {len(r)} rows for {x.site_label} {x.pos} {x.library_label}")
        want = "not assessed" if x.n == 0 else NM.frac(x.k, x.n)
        if r.iloc[0].k != want:
            raise AssertionError(f"Fig S9B {x.site_label} {x.library}: {want} vs Table S6 {r.iloc[0].k}")
        n += 1
    return f"{n} cell counts equal to {figio.rel(p)} (same counting rule)"


# ================================================================================================ drawing
def add_axes_mm(fig, x, y_top, w, h):
    ax = fig.add_axes((x / W_MM, 1 - (y_top + h) / H_MM, w / W_MM, h / H_MM))
    ax.set_in_layout(False)
    return ax


def grid_axes(ax, nrows):
    ax.set_xlim(0, len(ALL))
    ax.set_ylim(nrows, 0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])


def cell(ax, x, y, state, pct, k, sc):
    """one cell: value (colour), not seen (white, open circle), fewer than 20 reads (n100, dot if the base is on a
    read), not assessed (hatch); white 1-pt separators are drawn over the grid"""
    if state == "value":
        ax.add_patch(Rectangle((x, y), 1, 1, facecolor=sc.colour(pct), edgecolor="none", linewidth=0, zorder=1))
    elif state == "not seen":
        ax.plot([x + 0.5], [y + 0.5], marker="o", markersize=2.5, markerfacecolor=fs.WHITE, markeredgecolor=fs.N500,
                markeredgewidth=0.75, linestyle="none", zorder=3)
    elif state == "fewer than 20 reads":
        ax.add_patch(Rectangle((x, y), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=1))
        if k > 0:
            ax.plot([x + 0.5], [y + 0.5], marker="o", markersize=2.5, markerfacecolor=fs.INK, markeredgecolor=fs.INK,
                    markeredgewidth=0, linestyle="none", zorder=3)
    else:
        p = Rectangle((x, y), 1, 1, **S.CELL_STATES["not_assessed"].patch_kw(), zorder=1)
        ax.add_patch(p)
        p.set_edgecolor("none")
        p.set_linewidth(0)


def separators(ax, nrows, rows=None):
    for k in range(len(ALL) + 1):
        ax.plot([k, k], [0, nrows], color=fs.WHITE, linewidth=1.0, zorder=2, solid_capstyle="butt")
    for r in (rows if rows is not None else range(nrows + 1)):
        ax.plot([0, len(ALL)], [r, r], color=fs.WHITE, linewidth=1.0, zorder=2, solid_capstyle="butt")


def heads(ax):
    labs = [S.library_label(a) for a in ALL]
    hs = fs.column_heads(ax, [i + 0.5 for i in range(len(ALL))], labs)
    for t in hs:
        t.set_in_layout(False)
    return hs


def draw_a(ax, a, sc):
    grid_axes(ax, len(SITE_SETS))
    for r in a.itertuples():
        x, y = ALL.index(r.library), r.row_index
        if r.state == "value":
            fc = sc.colour(r.pct_other_base)
            ax.add_patch(Rectangle((x, y), 1, 1, facecolor=fc, edgecolor="none", linewidth=0, zorder=1))
            ax.text(x + 0.5, y + 0.5, fs.num(r.pct_other_base), ha="center", va="center", color=fs.text_on(fc),
                    zorder=4).set_in_layout(False)
        else:
            cell(ax, x, y, "not assessed", np.nan, 0, sc)
    separators(ax, len(SITE_SETS))
    tr = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(-2 / 72, 0,
                                                                                    ax.figure.dpi_scale_trans)
    for i, (_p, lab, _h) in enumerate(SITE_SETS):
        t = ax.text(0, i + 0.5, lab, transform=tr, ha="right", va="center")
        t._fs_row_label = True
        t.set_in_layout(False)
    cap = ax.text(0, len(SITE_SETS) + 0.35, "rows: sites where that genotype is homozygous for a non-WBPS19 base",
                  transform=blended_transform_factory(ax.transAxes, ax.transData)
                  + ScaledTranslation(-LEFT_LABEL / 25.4 + 0.5 / 25.4, 0, ax.figure.dpi_scale_trans),
                  ha="left", va="top")
    cap.set_in_layout(False)


def draw_block(ax, rows, b, sc, label_mm, side="left"):
    """side='right': row labels right of the cells (the right block; its 45-degree heads then overhang the label
    column instead of the page edge), block heads from the left edge of the cells"""
    grid_axes(ax, len(rows))
    fig = ax.get_figure(root=True)
    right = side == "right"
    tr = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation((2 if right else -2) / 72, 0,
                                                                                    fig.dpi_scale_trans)
    if right:
        tr = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(1.6 / 25.4, 0,
                                                                                        fig.dpi_scale_trans)
        tr = (tr, 1.0)
    tr_h = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(
        (0.0 if right else -(label_mm - 0.5)) / 25.4, 0, fig.dpi_scale_trans)
    site_rows = []
    bracket = []
    in_bracket = False
    for i, (kind, val) in enumerate(rows):
        if kind == "site":
            sub = b[b.site == val]
            for r in sub.itertuples():
                cell(ax, ALL.index(r.library), i, r.state, r.pct, r.k, sc)
            if right:
                t = ax.text(tr[1], i + 0.5, sub.row_label.iloc[0], transform=tr[0], ha="left", va="center")
            else:
                t = ax.text(0, i + 0.5, sub.row_label.iloc[0], transform=tr, ha="right", va="center")
            t._fs_row_label = True
            t.set_in_layout(False)
            site_rows.append(i)
            if in_bracket:
                bracket.append(i)
        else:
            in_bracket = kind == "bracket"
            t = ax.text(0, i + 0.5, val, transform=tr_h, ha="left", va="center",
                        fontweight="bold" if kind == "head" else "normal")
            t.set_in_layout(False)
    edges = sorted({r for r in site_rows} | {r + 1 for r in site_rows})
    separators(ax, len(rows), rows=edges)
    if bracket:
        y0, y1 = min(bracket) + 0.1, max(bracket) + 0.9
        if right:
            # bracket right of the three TSO45-3A/5A-type rows, between the cells and their labels
            trb = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(0.7 / 25.4, 0,
                                                                                             fig.dpi_scale_trans)
            ax.plot([1.0 - 0.02, 1.0, 1.0, 1.0 - 0.02], [y0, y0, y1, y1], transform=trb, color=fs.INK,
                    linewidth=fs.LW_AXIS, clip_on=False, solid_joinstyle="miter")
        else:
            # bracket at the left of the three TSO45-3A/5A-type rows, inside the label column
            trb = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(
                -(label_mm - 0.8) / 25.4, 0, fig.dpi_scale_trans)
            ax.plot([0.03, 0, 0, 0.03], [y0, y0, y1, y1], transform=trb, color=fs.INK, linewidth=fs.LW_AXIS,
                    clip_on=False, solid_joinstyle="miter")


def key_cells() -> list:
    lv = S.CELL_STATES["not_assessed"]
    return [Line2D([], [], marker="o", markersize=2.5, markerfacecolor=fs.WHITE, markeredgecolor=fs.N500,
                   markeredgewidth=0.75, linestyle="none", label=f"not seen (0/n, n ≥ {MIN_N})"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none",
                      label=f"fewer than {MIN_N} reads (dot: base on a read)"),
            Rectangle((0, 0), 1, 1, **lv.patch_kw(), label="not assessed: no reads")]


# ================================================================================================ main
def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    a = data_a()
    b, type_pos = data_b()
    out = figio.outdir()
    fs.declare_number(MIN_N, source="minimum reads for a coloured cell (plan rule kept, A-037)")
    for m in (check_tableS7(a), check_tableS6(b)):
        figio.note(m)
        print(m, file=sys.stderr)
    left, right = blocks(b)

    fig, _ = fs.figure(fs.W2, H_MM, rows=0)
    sc = fs.scale(fig, QUANTITY, 0, 100)
    xl = X0 + LEFT_LABEL
    xr = xl + len(ALL) * PITCH + GAP_R              # right block: labels at its right (QA editor pass)
    ax_a = add_axes_mm(fig, xl, TOP_A, len(ALL) * PITCH, len(SITE_SETS) * ROW)
    ax_l = add_axes_mm(fig, xl, TOP_B, len(ALL) * PITCH, len(left) * ROW)
    ax_r = add_axes_mm(fig, xr, TOP_B, len(ALL) * PITCH_R, len(right) * ROW)
    draw_a(ax_a, a, sc)
    draw_block(ax_l, left, b, sc, LEFT_LABEL)
    draw_block(ax_r, right, b, sc, RIGHT_LABEL, side="right")
    heads(ax_a)
    heads(ax_r)
    fs.subpanel(ax_r, of=ax_l)
    # the one colour bar (A and B, one quantity), vertical with its title above, in the free corner above the row
    # labels of A (the right block's heads now fill the band right of A)
    bar = sc.colourbar(fig, ax_a, ticks=[0, 50, 100], length_mm=14, at_mm=(X0 + 12.0 - xl, 20.0), at_from=(0, 1))
    bar.set_in_layout(False)
    fs.legend(fig, key_cells(), where="lower center", ncol=3)
    fs.panel_letters([ax_a, ax_l])
    summ = pd.DataFrame([dict(panel="B (rows)", block="left" if any(r == ("site", s) for r in left) else "right",
                              site=s, row=i) for i, s in enumerate(b.site.drop_duplicates())])
    plotted = pd.concat([a, b, summ], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
