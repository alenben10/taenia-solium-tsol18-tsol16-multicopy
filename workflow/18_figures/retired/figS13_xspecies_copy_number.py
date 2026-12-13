#!/usr/bin/env python3
"""Fig S13 - Cross-species read-based copy number per library (W15; no categorical hue: ink and greys only).

CONDITIONAL (FIGURE_PLAN 8.1, S2-06): drawn only when the WP2-B B2 verdict on the T. multiceps positive control says
'passed' (registry xsp_reconcile_headlines = the team's current headlines of 20:54, which supersede the 17:06
file xsp_copy_number_verdict; a line with
'positive control' and 'passed' / 'failed'). Strict mode: PENDING while the verdict is not on disk; 'failed' ->
the figure is not drawn (exit PENDING naming the verdict; the loci go to the supplement as 'assembled loci, not copy
numbers'). FIG_DRAFT=1 draws it from the current tables to test the code (draft only, marked).

One row of axes per species (registry order: T. saginata, T. asiatica, T. multiceps). Categories: the 18K unit
(copies per haploid genome of the reference unit, median over its 25-mers; xsp_named_type_copy_number), then every
assembled locus of the 18K, 16K, 45W d1, 45W d2, Tso31 d1 and Tso31 d2 types, unnamed OAF loci (coding sequence) and
oncA-like loci (locus span) as k-mer estimates (xsp_kmer_copy_number_loci; read copies per assembled copy, or the
assembly-unique median where >= 100 unique 25-mers exist). Marker = run (open: k-mers); band = per-gene null of the
species' runs (2.5-97.5 % of single-copy BUSCO genes, xsp_kmer_qc); line at 1; loci with an estimate of 0 at a
separate '0' position after a break. Number of assembled loci printed under each category ('assembled loci, not copy
numbers'). The T. saginata libraries are GA II reads (flagged in the row heading). No species is compared by a test.
Inputs: xsp_reconcile_headlines (verdict), xsp_named_type_copy_number, xsp_kmer_copy_number_loci, xsp_kmer_qc.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "FigS13"
CATS = [("unit", "18K", None, "18K\nunit"), ("CDS", "18K", "OAF_member", "18K"), ("CDS", "16K", "OAF_member", "16K"),
        ("CDS", "45W_d1", "OAF_member", "45W\nd1"), ("CDS", "45W_d2", "OAF_member", "45W\nd2"),
        ("CDS", "Tso31_d1", "OAF_member", "Tso31\nd1"), ("CDS", "Tso31_d2", "OAF_member", "Tso31\nd2"),
        ("CDS", "divergent_unnamed", "OAF_member", "OAF,\nunnamed"), ("span", None, "oncA_like", "oncA-\nlike")]
RUN_MARKERS = ("o", "s")


def verdict() -> tuple[str, str]:
    try:
        p = figio.path("xsp_reconcile_headlines")   # 20:54; supersedes the 17:06 headlines (xsp_copy_number_verdict)
    except figio.PendingInput as e:
        return "not reported", e.reason
    qualified = None
    for line in p.read_text(encoding="utf-8").splitlines():
        low = line.lower()
        if "positive control" in low:
            if re.search(r"\bfail", low) or re.search(r"\bnot pass", low):
                return "failed", line.strip()
            if re.search(r"\bpass(ed|es)?\b", low):
                return "passed", line.strip()
        if "verdict" in low and "positive control" in low and qualified is None:
            qualified = line.strip()
    if qualified is not None:   # a verdict without 'passed' / 'failed': the lead decides; not drawn meanwhile
        return "stated without 'passed' or 'failed'", f"{figio.rel(p)}: {qualified[:400]}"
    return "not reported", f"{figio.rel(p)} has no line stating the positive-control verdict"


def run_kw(j: int) -> dict:
    return dict(marker=RUN_MARKERS[j], markersize=fs.MS_DENSE + 0.5, markerfacecolor=fs.WHITE,
                markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none")


def data():
    nt = figio.load("xsp_named_type_copy_number")
    km = figio.load("xsp_kmer_copy_number_loci")
    qc = figio.load("xsp_kmer_qc")
    usable = qc[qc.usable.astype(str) == "True"]
    rows = []
    species = [s for s in fs.SPECIES_ORDER if s in set(usable.species)]
    for sp in species:
        runs = list(dict.fromkeys(usable[usable.species == sp].run))
        for j, run in enumerate(runs):
            q = usable[usable.run == run].iloc[0]
            for ci, (feat, typ, cls, _lab) in enumerate(CATS):
                if feat == "unit":
                    r = nt[(nt.run == run) & (nt.named_type == typ) &
                           nt.measure.str.startswith("unit copies per haploid genome")]
                    for x in r.itertuples():
                        rows.append(dict(panel="A", species=sp, run=run, run_index=j, platform=q.platform,
                                         category=ci, target_id=x.measure, named_type=typ, value=float(x.estimate),
                                         null_lo=float(q.gene_null_q2_5), null_hi=float(q.gene_null_q97_5)))
                    continue
                sel = (km.run == run) & (km.feature == feat) & (km.target_class == cls)
                sel &= (km.named_type == typ) if typ else km.named_type.isna()
                for x in km[sel].itertuples():
                    rows.append(dict(panel="A", species=sp, run=run, run_index=j, platform=q.platform, category=ci,
                                     target_id=x.target_id, named_type=typ or "oncA-like", value=float(x.estimate),
                                     null_lo=float(q.gene_null_q2_5), null_hi=float(q.gene_null_q97_5)))
    df = pd.DataFrame(rows)
    n = (df[df.category > 0].groupby(["species", "category"]).target_id.nunique().rename("n_assembled_loci")
         .reset_index())
    return df.merge(n, on=["species", "category"], how="left"), species


def draw(ax, df, sp, *, last):
    d = df[df.species == sp]
    rng = fs.RNG()
    lo, hi = 0.25, 30.0
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    z = fs.zero_position(ax, axis="y", ticks=[0.3, 1, 3, 10, 30])
    fs.band(ax, d.null_lo.min(), d.null_hi.max(), None)
    fs.ref_line(ax, 1.0, None)
    nruns = d.run_index.nunique()
    for (ci, j), g in d.groupby(["category", "run_index"]):
        off = (j - (nruns - 1) / 2) * 0.3
        x = ci + off + rng.uniform(-0.1, 0.1, len(g))
        y = np.where(g.value.values > 0, g.value.values, z)
        ax.plot(x, y, zorder=3, **run_kw(j))
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for ci in range(1, len(CATS)):
        n = d[d.category == ci].n_assembled_loci.dropna()
        ax.text(ci, -0.04, fs.num(int(n.iloc[0])) if len(n) else "0", transform=tr, ha="center", va="top",
                color=fs.N700)
    ax.text(0, -0.04, "–", transform=tr, ha="center", va="top", color=fs.N700)
    ax.text(-0.02, -0.04, "assembled loci", transform=ax.transAxes, ha="right", va="top", color=fs.N700)
    ax.set_xlim(-0.6, len(CATS) - 0.4)
    ax.set_xticks(range(len(CATS)))
    if last:
        ax.set_xticklabels([c[3] for c in CATS], linespacing=1.0)
        ax.tick_params(axis="x", pad=14, length=0)
    else:
        ax.tick_params(axis="x", labelbottom=False, length=0)
    plat = str(d.platform.iloc[0])
    flag = ", GA II libraries" if "Genome Analyzer II" in plat else ""
    fs.row_heading(ax, fs.species(sp) + flag)
    ax.set_ylabel("Copies per\nhaploid genome")


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    vd, why = verdict()
    if vd != "passed":
        if not figio.draft_mode():
            raise figio.PendingInput("xsp_reconcile_headlines",
                                     f"T. multiceps positive-control verdict {vd} ({why}); FIGURE_PLAN 8.1: Fig S13 "
                                     "is drawn only if the positive control passes")
        figio.mark_draft(f"Fig S13 drawn for a code test: positive-control verdict {vd} ({why})")
    df, species = data()
    out = figio.outdir()
    fig, axes = fs.figure(fs.W15, 175, rows=len(species), cols=1, sharex=True)
    for i, (ax, sp) in enumerate(zip(np.atleast_1d(axes), species)):
        draw(ax, df, sp, last=i == len(species) - 1)
    runs = df.drop_duplicates("run")[["species", "run", "run_index", "platform"]]
    hs = [Line2D([], [], label=lab, **run_kw(j)) for j, lab in enumerate(("first run of the species (k-mers)",
                                                                           "second run (k-mers)"))
          if j in set(runs.run_index)]
    hs += [Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                     label="single-copy null (2.5–97.5% of BUSCO genes)")]
    fs.declare_number(2.5, source="quantile levels of the per-gene null (xsp_kmer_qc gene_null_q2_5 / q97_5)")
    fs.declare_number(97.5, source="quantile levels of the per-gene null (xsp_kmer_qc gene_null_q2_5 / q97_5)")
    fs.legend(fig, hs, where="lower center", ncol=2)
    # one panel (small multiples per species): no panel letter
    fs.save(fig, FIG, data=df, outdir=out, colour_scale=None,
            strict=os.environ.get("FIG_DEV_SOFT") != "1")   # FIG_DEV_SOFT: coder iterations only
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
