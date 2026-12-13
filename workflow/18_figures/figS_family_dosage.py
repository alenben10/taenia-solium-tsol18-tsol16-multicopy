#!/usr/bin/env python3
"""`s_family_dosage` - sequence dosage of the family loci against genes in general (W15, GENOTYPE scale).

Old Fig 4B (A-039, A-040, S-012; brief redesign/WP-5.md). Cumulative fraction of depth relative to single-copy depth
(coding sequence; median of the three Illumina libraries, GA IIx included as in the read team's comparison classes)
for: other genes (all WBPS19 genes except the family genes), genes of large orthogroups (>= 10 T. solium members;
family genes excluded), OAF-only loci and oncA-like loci of the membership freeze; the five loci inside genes with OAF
and oncA-like units ('mixed genes') as five open ink markers on the OAF curve (n = 5 is not a distribution).
Direct labels at the right end of each curve (no key) with n and the share at or above the collapse threshold
(1.5 times single-copy depth), read from the plotted values (the curve's height at the threshold). The per-library
shares of the read team (r2_family_dosage_classes, one value per library) go into the plotted data for the legend
and are asserted equal to the table `t_copy_number` where it prints them; their ranges name the library set and never
end at GA IIx. The relation of the loci to annotated gene models (S-012) is counted from the membership freeze and
written to the plotted data (legend sentence).
Target of every value: the coding sequence (CDS union of a locus; CDS of a gene); not the TSOL18 unit.
Inputs: fig4b_dosage_ecdf (derived, membership freeze; derive/fig4b_dosage_ecdf.py), family_dosage_classes,
family_loci_membership, family_membership.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_family_dosage"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_family_dosage"
S = fs.semantics
NM = fs.names
FIVE = list(S.FIVE_INTERPRETABLE)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
FOUR = [a for a in FIVE if a != GAIIX]
THRESHOLD = 1.5
XMIN, XMAX = 0.1, 10.0
DOTTED = (0, (1, 1.5))
# set key -> label, colour, line width, line style, team class (r2_family_dosage_classes), Table 2 row label
SETS = {
    "all": ("other genes", fs.N300, fs.LW_DATA, "solid", "all_WBPS_genes_nonfamily", "All other genes"),
    "large": ("genes of large orthogroups", fs.N500, fs.LW_DATA, "solid", "genes_in_orthogroups_ge10_tsol_nonfamily",
              "Genes of large orthogroups"),
    "oaf_only": ("OAF-only loci", fs.INK, fs.LW_EMPH, "solid", "all_OAF_88", "OAF loci"),
    "onca": ("oncA-like loci", fs.INK, fs.LW_DATA, DOTTED, "oncA_like_38", None),
    "mixed": ("loci in mixed genes", fs.INK, None, None, "loci_in_OAF_oncA_mixed_genes", None),
}


def data():
    d = figio.load("fig4b_dosage_ecdf")
    cls = figio.load("family_dosage_classes")
    loci = figio.load("family_loci_membership")
    genes = figio.load("family_membership")
    if set(d.set_key) != set(SETS):
        raise ValueError(f"fig4b_dosage_ecdf sets {sorted(set(d.set_key))} differ from {sorted(SETS)}")
    n = d.groupby("set_key").size()
    if int(n["oaf_only"]) != 88 or int(n["onca"]) != 38 or int(n["mixed"]) != 5:   # freeze-2 locus list
        raise AssertionError(f"{FIG}: class sizes {n.to_dict()} differ from 88 / 38 / 5")
    rows = []
    for key, g in d.groupby("set_key", sort=False):
        v = np.sort(g.value.astype(float).values)
        share = float((v >= THRESHOLD).mean())
        rows.append(pd.DataFrame(dict(panel="A", set_key=key, set=SETS[key][0], id=g.sort_values("value").id.values,
                                      value=v, ecdf=np.arange(1, len(v) + 1) / len(v), n=len(v),
                                      n_ge_threshold=int((v >= THRESHOLD).sum()), share_ge_threshold=share,
                                      share_pct=round(100 * share, 1), frac_above_xmax=float((v > XMAX).mean()),
                                      library_set="median of the three Illumina libraries (GA IIx included)")))
    df = pd.concat(rows, ignore_index=True)
    # the read team's per-library shares (one value per library; for the legend): ranges over the four libraries
    # other than GA IIx, GA IIx on its own
    t = cls[(cls.measure == "proportion_ge1.5x") & cls.library_or_set.isin(FIVE)]
    per = []
    for key, (_lab, *_x, team, _t2) in SETS.items():
        s = t[t.class_name == team].set_index("library_or_set").value.astype(float)
        if set(s.index) != set(FIVE):
            raise ValueError(f"family_dosage_classes {team}: libraries {sorted(s.index)}")
        four = 100 * s[FOUR]
        per.append(dict(panel="A_per_library", set_key=key, set=SETS[key][0], team_class=team,
                        per_library_pct_four_lo=round(float(four.min()), 1),
                        per_library_pct_four_hi=round(float(four.max()), 1),
                        per_library_pct_gaiix=round(float(100 * s[GAIIX]), 1),
                        library_set="four interpretable libraries other than GA IIx; GA IIx separately"))
    df = pd.concat([df, pd.DataFrame(per)], ignore_index=True)
    df = pd.concat([df, pd.DataFrame(loci_and_models(loci, genes))], ignore_index=True)
    return df


def loci_and_models(loci, genes) -> list[dict]:
    """S-012: how the loci relate to annotated gene models (WormBase ParaSite WBPS19), per class of the freeze"""
    lw = loci[(loci.tag == "tsol_wbps") & ~loci.r1_status.astype(str).str.startswith("r1_supplement_selfmap")]
    gw = genes[genes.tag == "tsol_wbps"]
    out = []
    for key, cc, gcc in (("oaf_only", "OAF_only", ("OAF_only", "OAF_oncA_mixed")),
                         ("onca", "oncA_like_only", ("oncA_like_only", "OAF_oncA_mixed"))):
        s = lw[lw.count_class == cc]
        has = s.member_genes.notna() & (s.member_genes.astype(str).str.strip() != "")
        gene_ids = {g for x in s.member_genes.dropna() for g in re.split(r"[;,]", str(x)) if g}
        out.append(dict(panel="A_loci_models", set_key=key, set=SETS[key][0], n=len(s),
                        n_loci_in_gene_model=int(has.sum()), n_loci_without_gene_model=int((~has).sum()),
                        n_orf_fragments_without_gene_model=int(((s.source == "orf_only") & ~has).sum()),
                        n_orf_fragments=int((s.source == "orf_only").sum()),
                        n_distinct_gene_models_of_loci=len(gene_ids),
                        n_gene_models_of_loci_in_class=len(gene_ids & set(gw[gw.count_class.isin(gcc)].gene_id)),
                        n_family_gene_models_of_class=int(gw.count_class.isin(gcc).sum()),
                        gene_model_source="WormBase ParaSite WBPS19 gene models (member_genes of the locus)"))
    return out


def check_table(df: pd.DataFrame) -> str:
    """the per-library shares equal the table t_copy_number (its 'Share at 1.5 times ...' rows), where printed"""
    tid = fs.text.ref("t_copy_number").replace("Table ", "Table")
    p = next((d / f"{tid}_B.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / f"{tid}_B.tsv").exists()), None)
    if p is None:
        return f"{tid}_B.tsv not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    # two layouts of the table: group 'Share at ...' (06:30 render) or group 'SHARE|<class>' (09:34 render)
    t = t[t.group.str.startswith("Share at") | t.group.str.startswith("SHARE|")]
    per = df[df.panel == "A_per_library"].set_index("set_key")
    n, bad = 0, []
    for key, (*_x, team, t2) in SETS.items():
        if t2 is None:
            continue
        r = t[t.group == f"SHARE|{team}"]
        if r.empty:
            r = t[t.measure.str.startswith(t2)]
        if len(r) != 1:
            raise AssertionError(f"{figio.rel(p)}: {len(r)} rows for {t2!r}")
        lo, hi = [float(x) for x in re.findall(r"[\d.]+", r.iloc[0]["range"])]
        if (abs(lo - per.loc[key, "per_library_pct_four_lo"]) > 0.051 or
                abs(hi - per.loc[key, "per_library_pct_four_hi"]) > 0.051 or
                abs(float(r.iloc[0][GAIIX]) - per.loc[key, "per_library_pct_gaiix"]) > 0.051):
            bad.append(f"{key}: figure {per.loc[key, 'per_library_pct_four_lo']}-"
                       f"{per.loc[key, 'per_library_pct_four_hi']} / GA IIx {per.loc[key, 'per_library_pct_gaiix']}"
                       f" vs {r.iloc[0]['range']} / {r.iloc[0][GAIIX]}")
        n += 1
    if bad:
        return table_disagrees(p, bad)
    return f"{n} per-library share rows equal to {figio.rel(p)}"


def table_disagrees(p: Path, bad: list[str]) -> str:
    """a table that disagrees with the figure: an error when the table is newer than every input of the figure;
    when it predates an input (the table has not been rebuilt on the new data), the disagreement is reported"""
    newest = max(pd.Timestamp(u["mtime"]) for u in figio.used())
    tt = pd.Timestamp(p.stat().st_mtime, unit="s", tz="UTC")
    msg = f"{len(bad)} values differ from {figio.rel(p)}: " + "; ".join(bad[:5])
    if tt >= newest:
        raise AssertionError(msg)
    msg = f"DISAGREEMENT (table older than the inputs, not rebuilt): {msg}"
    figio.note(msg)
    return msg


def draw(ax, df: pd.DataFrame) -> None:
    a = df[df.panel == "A"]
    ends = {}
    for key in ["all", "large", "onca", "oaf_only"]:          # OAF last: on top
        g = a[a.set_key == key]
        lab, col, lw, ls, *_x = SETS[key]
        x = np.clip(g.value.values, XMIN, None)
        y = g.ecdf.values
        keep = x <= XMAX
        xs, ys = np.r_[XMIN, x[keep], XMAX], np.r_[0, y[keep], y[keep][-1] if keep.any() else 0]
        ax.step(xs, ys, where="post", color=col, linewidth=lw, linestyle=ls, zorder=4 if key == "oaf_only" else 3,
                solid_capstyle="butt")
        ends[key] = float(ys[-1])
    # the five loci in mixed genes: open ink markers on the OAF curve, at their own depth
    m = a[a.set_key == "mixed"]
    oaf = a[a.set_key == "oaf_only"]
    ov, oy = oaf.value.values, oaf.ecdf.values
    my = np.array([oy[ov <= v].max() if (ov <= v).any() else 0.0 for v in m.value.values])
    df.loc[m.index, "marker_y_on_oaf_curve"] = my
    fs.dots(ax, m.value.values, my, colour=fs.INK, filled=False, zorder=5)
    fs.declare_number(THRESHOLD, source="collapse threshold of the study (consistency_rules section 4)")
    fs.ref_line(ax, THRESHOLD, fs.ref_label("collapse"), orient="v", ha="center")
    ax.set_xscale("log")
    ax.set_xlim(XMIN, XMAX)
    fs.text.plain_log_axis(ax.xaxis, ticks=[0.1, 1, 10])
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel(NM.COPY_AXES["depth"])
    ax.set_ylabel("Cumulative fraction")
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    to_pt = lambda y: ax.transData.transform((XMAX, y))[1] / fig.dpi * 72          # noqa: E731
    # direct labels in the column right of the axes, stacked from the top in the order of the line ends (so the
    # leaders never cross), each with a leader to its line end
    order = sorted(ends, key=lambda k: -ends[k])
    for i, key in enumerate(order):
        g = a[a.set_key == key]
        lab = (f"{SETS[key][0]}\n{fs.n_label(int(g.n.iloc[0]))}; "
               f"{fs.num(100 * g.share_ge_threshold.iloc[0])}% at ≥ {fs.num(THRESHOLD, 1)}×")
        dy_pt = to_pt(0.93 - i * 0.16) - to_pt(ends[key])
        fs.direct_label(ax, XMAX, ends[key], lab, dx_pt=12, dy_pt=dy_pt)
        fs.marks.leader(ax, XMAX, ends[key], 11, dy_pt, shrink_pt=0.5)
    # the five mixed-gene loci: label in the empty area right of the curves, leader from the marker nearest to it
    k = int((m.value >= THRESHOLD).sum())
    j = int(np.argmin(np.abs(m.value.values - 1.6)))
    x0, y0 = float(m.value.values[j]), float(my[j])
    lab = f"{SETS['mixed'][0]}\n{fs.n_label(len(m))}; {fs.frac(k, len(m))} at ≥ {fs.num(THRESHOLD, 1)}×"
    fs.direct_label(ax, x0, y0, lab, dx_pt=40, dy_pt=-48, va="center")
    fs.marks.leader(ax, x0, y0, 39, -44, shrink_pt=3)
    df.loc[m.index, "n_ge_threshold_mixed"] = k


def main():
    figio.require_report("reads_locus")   # the classes and loci are read-based (CONTRIBUTING 6.6)
    fs.use()
    df = data()
    out = figio.outdir()
    msg = check_table(df)
    figio.note(msg)
    print(msg, file=sys.stderr)
    fig, axs = fs.figure(fs.W15, 95)       # the layout reserves the column of the direct labels right of the axes
    ax = axs.flat[0]
    draw(ax, df)
    # the printed shares are of this median (not "in every library", a different statistic): say so on the figure
    ax.annotate("depth and shares: median of\nthe three Illumina libraries,\nGA IIx included", (1.0, 0.0),
                xycoords="axes fraction", xytext=(12, 2), textcoords="offset points", ha="left", va="bottom",
                color=fs.N700)
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
