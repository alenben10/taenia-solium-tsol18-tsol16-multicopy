#!/usr/bin/env python3
"""Fig S9 - Copy number of every family locus per library (W2, GENOTYPE scale).

One row per family locus of the FROZEN locus list of T. solium WBPS19 (88 OAF-only and 38 oncA-like loci; read
team's re-join S1-18, r2_family_loci_depth_summary, 18:38; asserted equal to the frozen membership), grouped: named
loci, other OAF-only loci, oncA-like loci (the frozen list has no locus of the mixed class; loci inside the three
mixed genes carry "(mixed gene)" in their label), ordered by the median of the five interpretable libraries within a
group; locus IDs as in Table S11. Per row: depth of the CDS union relative to single-copy depth in each of the five
interpretable libraries (registry mark, filled), the k-mer estimate of the three Illumina libraries (open;
kmer_copy_number_loci_tsol, S1-03 a; GA IIx fails the team's GC check Q4 and is reported as that library), an n300 range
bar across the four interpretable libraries other than GA IIx (CONTRIBUTING 6.4), an n100 row band where the libraries
are discordant. Log axis with a separate 0 position (k-mer estimates of 0); lines at 1 and 1.5.
Inputs: family_loci_depth_summary, kmer_copy_number_loci_tsol, family_loci_membership, family_membership (same as
Table S11).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "tables"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "FigS9"
S = fs.semantics
FIVE = list(S.FIVE_INTERPRETABLE)
THREE = list(S.THREE_ILLUMINA)
GROUPS = [("named", "Named loci"), ("OAF", "OAF-only loci"), ("oncA_like", "oncA-like loci")]
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
RANGE_SET = "four interpretable libraries other than GA IIx"


def lib_kw(acc: str, filled: bool) -> dict:
    """registry mark (shape + genotype colour); filled = read depth, open = k-mers; dense size for filled marks"""
    return fs.library_style(acc, size=fs.MS_DENSE if filled else fs.MS_DENSE + 0.5, filled=filled)


def load():
    """frozen locus list (S1-18 re-join of the read team) and its per-locus k-mer table (S1-03 a), both 18:38"""
    summ = figio.load("family_loci_depth_summary")
    km = figio.load("kmer_copy_number_loci_tsol")
    loci = figio.load("family_loci_membership")
    genes = figio.load("family_membership")
    return summ, km, loci, genes


def tidy(summ, km, loci, genes):
    import _tablesA as A          # Table S11's display helpers (same locus names)
    cds = summ[summ.feature_type == "CDS_union"]
    lw = loci[(loci.tag == "tsol_wbps") & ~loci.r1_status.astype(str).str.startswith("r1_supplement_selfmap")]
    want = {"OAF": set(lw[lw.count_class == "OAF_only"].locus), "oncA_like": set(lw[lw.count_class == "oncA_like_only"].locus)}
    for fc, ids in want.items():   # the team's loci = the frozen classes (88 OAF-only, 38 oncA-like)
        got = set(cds[cds.family_class == fc].locus)
        if got != ids:
            raise AssertionError(f"{fc}: read-team loci differ from the frozen list: {sorted(got ^ ids)[:10]}")
    gw = genes[genes.tag == "tsol_wbps"]
    mixed_genes = set(gw[gw.count_class == "OAF_oncA_mixed"].gene_id)
    kc = km[(km.species == "tsol") & (km.feature == "CDS")].set_index(["locus", "run"])
    rows = []
    for r in cds.itertuples():
        antigen = None if pd.isna(r.named_antigen) else A.translate(r.named_antigen)
        group = "named" if antigen else r.family_class
        name = r.locus.split(":")[-1]
        in_mixed = any(g in mixed_genes for g in str(r.member_genes).replace(";", ",").split(",") if g)
        label = name + (f" ({antigen})" if antigen else "") + (" (mixed gene)" if in_mixed else "")
        vals = {acc: float(getattr(r, f"ratio_{acc}")) for acc in FIVE}
        base = dict(panel="A", target_id=r.target_id, locus=label, group=group, family_class=r.family_class,
                    mixed_gene=in_mixed, median_five=float(np.median(list(vals.values()))),
                    discordant=str(r.discordant_between_libraries) == "True",
                    not_assessable_reason=r.not_assessable_reason if isinstance(r.not_assessable_reason, str) else "")
        for acc in FIVE:
            rows.append(dict(base, library=acc, method="depth", value=vals[acc]))
        nb = [vals[a] for a in FIVE if a != GAIIX]
        rows.append(dict(base, library=";".join(a for a in FIVE if a != GAIIX), method="range_depth", value=np.nan,
                         interval_lo=min(nb), interval_hi=max(nb), interval_kind=f"range across the {RANGE_SET}"))
        for acc in THREE:
            if (r.locus, acc) not in kc.index:
                continue
            k = kc.loc[(r.locus, acc)]
            rows.append(dict(base, library=acc, method="kmer", value=float(k.estimate),
                             interval_lo=float(k.interval_lo), interval_hi=float(k.interval_hi),
                             interval_kind="estimate / per-gene null 97.5 and 2.5 %",
                             kmer_run_usable=str(k.run_usable)))
    df = pd.DataFrame(rows)
    # values of 0 (no read / no read k-mer) are drawn at the separate 0 position of the log axis (draw())
    return df


def check_tableS11(df) -> str:
    """depth and k-mer values of Fig S9 equal Table S11 (two decimals), when the table file exists"""
    import re
    p = next((d / "TableS11.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / "TableS11.tsv").exists()), None)
    if p is None:
        return "TableS11.tsv not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str).set_index("locus")
    n = 0
    for x in df[df.method.isin(["depth", "kmer"])].itertuples():
        lid = x.target_id.split("|")[1].split(":")[-1]
        cell = t.loc[lid, ("d_" if x.method == "depth" else "k_") + x.library]
        m = re.match(r"\s*(-?[\d,]+\.\d+)", str(cell))
        if not m or abs(float(m.group(1).replace(",", "")) - round(x.value, 2)) > 0.0051:
            raise AssertionError(f"Fig S9 {lid} {x.method} {x.library}: {x.value} vs Table S11 {cell}")
        n += 1
    return f"{n} values equal to {figio.rel(p)}"


def layout_rows(df):
    """[(kind, label, target_id)] in drawing order: group heading, then loci by median (high first)"""
    order = []
    for g, head in GROUPS:
        sub = df[df.group == g].drop_duplicates("target_id").sort_values(["median_five", "locus"],
                                                                         ascending=[False, True])
        if sub.empty:
            continue
        order.append(("head", f"{head} ({fs.n_label(len(sub))})", head))
        order += [("locus", x.locus, x.target_id) for x in sub.itertuples()]
    return order


def split(order):
    """two columns, broken at a group heading nearest to the middle (else at the middle)"""
    mid = len(order) / 2
    heads = [i for i, (k, *_x) in enumerate(order) if k == "head" and i > 0]
    cut = min(heads, key=lambda i: abs(i - mid)) if heads else int(mid)
    if abs(cut - mid) > 0.15 * len(order):
        cut = int(np.ceil(mid))
    left, right = order[:cut], order[cut:]
    if right and right[0][0] != "head":
        last = [x for x in left if x[0] == "head"][-1]
        right = [("cont", f"{last[2]} (continued)", None)] + right
    return left, right


def draw(ax, rows, df, nmax):
    xmin, xmax = 0.1, 40
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    z = fs.zero_position(ax, axis="x", ticks=[0.1, 0.3, 1, 3, 10, 30])    # values of exactly 0
    for i, (kind, label, tid) in enumerate(rows):
        if kind != "locus":
            continue
        sub = df[df.target_id == tid]
        if sub.discordant.iloc[0]:
            ax.axhspan(i - 0.5, i + 0.5, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=0)
        rb = sub[sub.method == "range_depth"].iloc[0]
        fs.range_bar(ax, i, rb.interval_lo, rb.interval_hi, width=0.42, orient="h")
        for x in sub[sub.method.isin(["depth", "kmer"])].itertuples():
            ax.plot([x.value if x.value > 0 else z], [i], zorder=3, **lib_kw(x.library, x.method == "depth"))
    fs.ref_line(ax, 1.0, "single copy", orient="v", ha="right")
    fs.declare_number(1.5, source="collapse threshold of the study (consistency_rules section 4)")
    fs.ref_line(ax, 1.5, "collapsed", orient="v", second=True, ha="left")
    ax.set_ylim(nmax - 0.5, -0.5)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([lab for _k, lab, _t in rows])
    for t, (kind, _l, _t) in zip(ax.get_yticklabels(), rows):
        if kind in ("head", "cont"):
            t.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Copies relative to single-copy depth")


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    summ, km, loci, genes = load()
    df = tidy(summ, km, loci, genes)
    out = figio.outdir()
    msg = check_tableS11(df)
    figio.note(msg)
    print(msg, file=sys.stderr)
    order = layout_rows(df)
    left, right = split(order)
    nmax = max(len(left), len(right))
    fig, _ = fs.figure(fs.W2, 215, rows=0)
    sl, sr = fs.subfigures(fig, 1, 2, width_ratios=[1, 1.08])          # one sub-figure per column: the row labels differ in width
    axes = [sl.subplots(), sr.subplots()]
    draw(axes[0], left, df, nmax)
    draw(axes[1], right, df, nmax)
    hs = fs.library_handles(FIVE, filled=True)
    hs += [Line2D([], [], label="read depth", marker="o", markersize=fs.MS_DENSE, markerfacecolor=fs.INK,
                  markeredgecolor=fs.WHITE, markeredgewidth=0.5, linestyle="none")]
    if True:   # k-mers delivered (S1-03 a)
        hs += [Line2D([], [], label="k-mers", marker="o", markersize=fs.MS_DENSE + 0.5, markerfacecolor=fs.WHITE,
                      markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none")]
    hs += [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                     label="range, four interpretable\nlibraries other than GA IIx"),
           Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                     label="discordant between libraries")]
    fs.legend(fig, hs, where="lower center", ncol=3)
    # one panel (two columns of the same plot): no panel letter
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE",
            strict=os.environ.get("FIG_DEV_SOFT") != "1")   # FIG_DEV_SOFT: coder iterations only
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
