#!/usr/bin/env python3
"""`s_xsp_copy_number` - read-based copy number in three other Taenia species (W2, 200 mm; ink and greys only).

Split into the two quantities of science review S-004 (old Fig S13):
  A  copies of the 18K unit per haploid genome, one row per short-read run (k-mers open with the interval scaled from the
     species' single-copy null; mapping filled with its interval), each run's single-copy null as a band; T. solium's
     joint estimate as reference; T. multiceps array units: long-read depth (PacBio runs of the assembled isolate) and
     short-read 25-mer ranges and the assembled count, marked 'not supported by reads' (ruling 11). Libraries per
     species stated on the block heads.
  B  read copies per assembled copy (a ratio, not copies per genome) of every assembled locus of the 18K, 16K, 45W d1,
     45W d2, Tso31 d1 and Tso31 d2 types, unnamed OAF loci and oncA-like loci (25-mers over the locus span, the
     estimate of the read team's named-type table), species as row blocks; every point up to n = 49, an open box with
     outliers from n = 50 (fs.strip); the species' single-copy null as a band; 0 at a separate position after a break;
     number of assembled loci under each column.
No test between species, no ranking. Values the science review questions are marked '# HANDOVER:'.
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

FIG_KEY = "s_xsp_copy_number"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_xsp_copy_number"
NM = fs.names
XSP = ["tsag", "tasi", "tmul"]
RULED = "depth + allele fraction | five libraries"
PRIMARY_TAU = "empirical excess (primary)"
TMUL_KEYS = {"longread": "r2read_headline_tmul_longread_depth_array_units",
             "shortread": "r2read_headline_tmul_shortread_kmer_array_units",
             "assembled": "r2read_headline_tmul_assembled_array_units"}
# panel B columns: (named type or None, target class, column label)
CATS = [("18K", "OAF_member", "18K"), ("16K", "OAF_member", "16K"), ("45W_d1", "OAF_member", "45W\nd1"),
        ("45W_d2", "OAF_member", "45W\nd2"), ("Tso31_d1", "OAF_member", "Tso31\nd1"),
        ("Tso31_d2", "OAF_member", "Tso31\nd2"), ("divergent_unnamed", "OAF_member", "OAF,\nunnamed"),
        (None, "oncA_like", "oncA-like")]
RUN_MARK = ("o", "s")
DODGE = 0.2


def _platform(p: str) -> str:
    return re.sub(r"^ILLUMINA\s+Illumina\s+", "", str(p)).strip()


# ================================================================================================ data
def data_runs() -> tuple[pd.DataFrame, dict]:
    qc = figio.load("xsp_kmer_qc")
    pb = figio.load("tmul_pacbio_read_stats")
    runs = {}
    # HANDOVER: libraries per species (counted from the usable runs and the PacBio run table until the handover)
    for sp in XSP:
        r = qc[(qc.species == sp) & (qc.usable.astype(str) == "True")]
        if r.empty:
            raise ValueError(f"no usable run for {sp}")
        runs[sp] = [dict(run=x.run, run_index=j, platform=_platform(x.platform), null_lo=float(x.gene_null_q2_5),
                         null_hi=float(x.gene_null_q97_5)) for j, x in enumerate(r.itertuples())]
    n_pacbio = int(pb.run.astype(str).str.startswith("SRR").sum())
    return qc, dict(runs=runs, n_pacbio=n_pacbio)


def data_a(meta: dict) -> pd.DataFrame:
    nt = figio.load("xsp_named_type_copy_number")
    dp = figio.load("xsp_named_type_depth")
    kn = figio.load("key_numbers_r2_reads")
    j = figio.load("joint_copy_number_supported_sets")
    rows = []
    for sp in XSP:
        for r in meta["runs"][sp]:
            k = nt[(nt.run == r["run"]) & (nt.named_type == "18K") &
                   nt.measure.str.startswith("unit copies per haploid genome")]
            if len(k) != 1:
                raise ValueError(f"{r['run']}: {len(k)} unit k-mer rows")
            k = k.iloc[0]
            rows.append(dict(panel="A", species=sp, run=r["run"], run_index=r["run_index"], platform=r["platform"],
                             method="k-mers", value=float(k.estimate), interval_lo=float(k.null_lo),
                             interval_hi=float(k.null_hi), interval_kind="interval scaled from the per-gene null",
                             null_lo=r["null_lo"], null_hi=r["null_hi"],
                             quantity="copies of the 18K unit per haploid genome (all unit-like copies)"))
            m = dp[(dp.run == r["run"]) & (dp.mapq_min.astype(int) == 0) &
                   (dp.target_id == "UNITEQ|all unit-like copies")]
            if len(m) != 1:
                raise ValueError(f"{r['run']}: {len(m)} mapping rows")
            m = m.iloc[0]
            rows.append(dict(panel="A", species=sp, run=r["run"], run_index=r["run_index"], platform=r["platform"],
                             method="mapping", value=float(m.depth_ratio), interval_lo=float(m.interval_lo),
                             interval_hi=float(m.interval_hi), interval_kind="interval of the mapping estimate",
                             quantity="copies of the 18K unit per haploid genome (all unit-like copies)"))
    # HANDOVER: canonical T. multiceps array keys (read by name from the read team's key table until the handover)
    vals = {}
    for key, name in TMUL_KEYS.items():
        r = kn[kn.name == name]
        if len(r) != 1:
            raise ValueError(f"key {name}: {len(r)} rows")
        vals[key] = [float(x) for x in str(r.iloc[0].value_raw).split(";") if x.strip()]
    rows += [dict(panel="A", species="tmul", method="long-read depth", quantity="array units per haploid genome",
                  range_lo=min(vals["longread"]), range_hi=max(vals["longread"]),
                  n_definitions=len(vals["longread"]), n_pacbio_runs=meta["n_pacbio"]),
             dict(panel="A", species="tmul", method="short-read 25-mers", quantity="array units per haploid genome",
                  range_lo=min(vals["shortread"]), range_hi=max(vals["shortread"]),
                  n_definitions=len(vals["shortread"])),
             dict(panel="A", species="tmul", method="assembled", quantity="array units in the assembly (two arms)",
                  value=vals["assembled"][0], read_support="not supported by reads (second arm)")]
    t = j[(j.target == "TSOL18_unit_body") & (j.variant == RULED) & (j.tau_mode == PRIMARY_TAU)]
    if len(t) != 1:
        raise ValueError(f"ruled joint estimate: {len(t)} rows")
    t = t.iloc[0]
    rows.append(dict(panel="A", species="tsol", method="joint estimate (depth + Y69 read fraction, five libraries)",
                     quantity="complete TSOL18 units per haploid genome", value=float(t.continuous_N_ml),
                     interval_lo=float(t.continuous_N_lo95), interval_hi=float(t.continuous_N_hi95),
                     interval_kind="95% interval of the joint likelihood"))
    return pd.DataFrame(rows)


def data_b(meta: dict) -> pd.DataFrame:
    km = figio.load("xsp_kmer_copy_number_loci")
    nt = figio.load("xsp_named_type_copy_number")
    rows = []
    for sp in XSP:
        for r in meta["runs"][sp]:
            for ci, (typ, cls, lab) in enumerate(CATS):
                sel = (km.run == r["run"]) & (km.feature == "span") & (km.target_class == cls)
                sel &= (km.named_type == typ) if typ else km.named_type.isna()
                for x in km[sel].itertuples():
                    rows.append(dict(panel="B", species=sp, run=r["run"], run_index=r["run_index"], category=ci,
                                     category_label=lab.replace("\n", " "), named_type=typ or "oncA-like",
                                     target_class=cls, locus=x.target_id.split("|")[1], value=float(x.estimate),
                                     estimator=x.estimator, null_lo=r["null_lo"], null_hi=r["null_hi"],
                                     quantity="read copies per assembled copy (25-mers over the locus span)"))
    b = pd.DataFrame(rows)
    nloc = b[b.run_index == 0].groupby(["species", "category"]).locus.nunique().rename("n_assembled_loci")
    b = b.merge(nloc.reset_index(), on=["species", "category"], how="left")
    # the named-type loci equal the per-locus values of the read team's named-type table (2 decimals).
    # HANDOVER: T. multiceps per-locus value: 0.79 (locus span, this table and the figure) vs 0.95 (coding sequence,
    # the value of the old figure); lead ruling 6 uses 0.79 until the handover
    n_chk = 0
    for x in nt[nt.measure.str.startswith("sum over assembled loci") & nt.per_locus.notna()].itertuples():
        for item in str(x.per_locus).split(","):
            m = re.match(r"\s*(\S+):(\S+)\s+([\d.]+)", item)
            if not m:
                continue
            loc, v = f"{m.group(1)}:{m.group(2)}", float(m.group(3))
            g = b[(b.run == x.run) & (b.locus == loc) & (b.named_type == x.named_type)]
            if len(g) != 1 or abs(g.value.iloc[0] - v) > 0.0051:
                raise AssertionError(f"{x.run} {loc} {x.named_type}: {g.value.tolist()} vs named-type table {v}")
            n_chk += 1
    figio.note(f"{n_chk} named-type loci equal to the per-locus values of xsp_named_type_copy_number")
    print(f"{n_chk} named-type loci equal to the per-locus values of xsp_named_type_copy_number", file=sys.stderr)
    return b


# ================================================================================================ drawing
A_ROWS = []          # filled in draw_a: (key, label, kind)


def draw_a(ax, a: pd.DataFrame, meta: dict):
    rows = [("tsol", fs.species("tsol", bold=True) + ", joint estimate", "head")]
    for sp in XSP:
        rr = meta["runs"][sp]
        n = len(rr)
        plat = rr[0]["platform"]
        qual = f"{n} short-read run" + ("s" if n != 1 else "") + f" ({plat})"
        if sp == "tmul":            # the platform names the short-read run, not the PacBio runs (QA editor pass)
            qual += f", {meta['n_pacbio']} PacBio runs"
        rows.append((f"{sp}_head", fs.species(sp) + f", {qual}", "head"))
        for r in rr:
            rows.append((r["run"], r["run"], "run"))
        if sp == "tmul":
            rows.append(("tmul_array", "array units", "run"))
    y = {k: i for i, (k, _l, _t) in enumerate(rows)}
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 22)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_xlabel(NM.COPY_AXES["copies"])
    fig = ax.get_figure(root=True)
    tr = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(-3 / 72, 0, fig.dpi_scale_trans)
    for k, lab, kind in rows:
        t = ax.text(0, y[k], lab, transform=tr, ha="right", va="center")
        t._fs_row_label = True
    # single-copy null of each run on its row
    for r in a[a.method == "k-mers"].itertuples():
        ax.add_patch(Rectangle((r.null_lo, y[r.run] - 0.4), r.null_hi - r.null_lo, 0.8, facecolor=fs.N100,
                               edgecolor="none", linewidth=0, zorder=0))
    fs.ref_line(ax, 1.0, None, orient="v")
    for r in a[a.method.isin(["k-mers", "mapping"])].itertuples():
        yy = y[r.run] + (-0.17 if r.method == "k-mers" else 0.17)
        fs.interval(ax, r.value, yy, r.interval_lo, r.interval_hi)
        fs.dots(ax, [r.value], [yy], colour=fs.INK, marker=RUN_MARK[int(r.run_index)], filled=r.method == "mapping",
                zorder=4)
    t = a[a.species == "tsol"].iloc[0]
    ax.errorbar([t.value], [y["tsol"]], xerr=[[t.value - t.interval_lo], [t.interval_hi - t.value]], fmt="none",
                ecolor=fs.INK, elinewidth=fs.LW_DATA, capsize=2, capthick=fs.LW_DATA, zorder=3)
    ax.plot([t.value], [y["tsol"]], marker="|", markersize=7, markeredgewidth=fs.LW_EMPH, color=fs.INK,
            linestyle="none", zorder=3.5)
    ya = y["tmul_array"]
    lr = a[a.method == "long-read depth"].iloc[0]
    sr = a[a.method == "short-read 25-mers"].iloc[0]
    asm = a[a.method == "assembled"].iloc[0]
    tm = a[(a.species == "tmul") & (a.method == "k-mers")].iloc[0]
    ax.add_patch(Rectangle((tm.null_lo, ya - 0.4), tm.null_hi - tm.null_lo, 0.8, facecolor=fs.N100, edgecolor="none",
                           linewidth=0, zorder=0))
    fs.range_bar(ax, ya - 0.17, lr.range_lo, lr.range_hi, width=0.22, orient="h", colour=fs.N700)
    fs.range_bar(ax, ya + 0.17, sr.range_lo, sr.range_hi, width=0.22, orient="h", colour=fs.N300)
    ax.plot([asm.value], [ya], marker="x", markersize=4.5, markeredgewidth=fs.LW_DATA, color=fs.INK,
            linestyle="none", zorder=3)
    ax.annotate("assembled, not supported by reads", (asm.value, ya), xytext=(6, 0),
                textcoords="offset points", ha="left", va="center")


def key_a(n_pacbio: int) -> list:
    def mk(m, filled, lab):
        st = fs.shape_size(m, fs.MS if filled else fs.MS_OPEN, filled)
        return Line2D([], [], linestyle="none", marker=m, markersize=st, markerfacecolor=fs.INK if filled else fs.WHITE,
                      markeredgecolor=fs.WHITE if filled else fs.INK, markeredgewidth=0.5 if filled else 0.75,
                      label=lab)
    return [mk("o", False, "k-mers, first run"), mk("s", False, "k-mers, second run"),
            mk("o", True, "mapping, first run"), mk("s", True, "mapping, second run"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_CTX, label="interval"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label="single-copy null of the run"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N700, edgecolor="none", linewidth=0,
                      label=f"long-read depth ({n_pacbio} PacBio runs), range"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label="short-read 25-mers, range"),
            Line2D([], [], linestyle="none", marker="x", markersize=4.5, markeredgewidth=fs.LW_DATA, color=fs.INK,
                   label="assembled: ten units in two arms,\nnot supported by reads")]


def draw_b(ax, b: pd.DataFrame, sp: str, meta: dict, *, last: bool):
    d = b[b.species == sp]
    rr = meta["runs"][sp]
    ax.set_yscale("log")
    ax.set_ylim(0.2, 40)
    z = fs.zero_position(ax, axis="y", ticks=[1, 10])
    ax.axhspan(min(r["null_lo"] for r in rr), max(r["null_hi"] for r in rr), facecolor=fs.N100, edgecolor="none",
               linewidth=0, zorder=0)
    fs.ref_line(ax, 1.0, None)
    nruns = len(rr)
    for (ci, j), g in d.groupby(["category", "run_index"]):
        pos = ci + (j - (nruns - 1) / 2) * 2 * DODGE
        vals = np.where(g.value.values > 0, g.value.values, z)
        fs.strip(ax, pos, vals, colour=fs.INK, marker=RUN_MARK[j], open_marker=True, jitter=0.08 if nruns > 1 else 0.15,
                 show_n=False, median=True, median_width=0.3 if nruns > 1 else 0.45)
    tr = blended_transform_factory(ax.transData, ax.transAxes) + ScaledTranslation(0, -3 / 72,
                                                                                    ax.figure.dpi_scale_trans)
    for ci in range(len(CATS)):
        n = d[(d.category == ci) & (d.run_index == 0)].locus.nunique()
        ax.text(ci, 0, fs.num(n), transform=tr, ha="center", va="top", color=fs.N700)
    trl = blended_transform_factory(ax.transAxes, ax.transAxes) + ScaledTranslation(-3 / 72, -3 / 72,
                                                                                     ax.figure.dpi_scale_trans)
    ax.text(0, 0, "assembled loci", transform=trl, ha="right", va="top", color=fs.N700)
    ax.set_xlim(-0.6, len(CATS) - 0.4)
    ax.set_xticks(range(len(CATS)))
    if last:
        ax.set_xticklabels([c[2] for c in CATS], linespacing=1.05)
        ax.tick_params(axis="x", pad=13, length=0)
    else:
        ax.tick_params(axis="x", labelbottom=False, length=0)
    plat = rr[0]["platform"]
    n = len(rr)
    qual = f"{n} short-read run" + ("s" if n != 1 else "") + f" ({plat})"
    head = ax.text(0, 1, fs.species(sp, bold=True) + f", {qual}", transform=ax.transAxes
                   + ScaledTranslation(0, 4 / 72, ax.figure.dpi_scale_trans), ha="left", va="bottom")
    ax.set_ylabel(NM.COPY_AXES["ratio"].replace(" per ", " per\n", 1), linespacing=1.05)
    return head


def key_b() -> list:
    def mk(m, lab):
        # k-mers are open in A and B (fill is the method: mapping filled, k-mers open; QA editor pass)
        return Line2D([], [], linestyle="none", marker=m, markersize=fs.shape_size(m, fs.MS_OPEN, False),
                      markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75, label=lab)
    return [mk("o", "k-mers, first run"), mk("s", "k-mers, second run"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_EMPH, label="median"),
            Rectangle((0, 0), 1, 1, facecolor="none", edgecolor=fs.INK, linewidth=fs.LW_AXIS,
                      label="quartiles, whiskers to 1.5 IQR (n ≥ 50)"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, label="single-copy null")]


# ================================================================================================ main
def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    _qc, meta = data_runs()
    a = data_a(meta)
    b = data_b(meta)
    out = figio.outdir()
    fs.declare_number(50, source="box from n = 50 (STYLE_AMENDMENTS 43, fs.strip)")
    fs.declare_number(1.5, source="whisker length of the box (1.5 inter-quartile ranges, fs.strip)")

    fig, _ = fs.figure(fs.W2, 200, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[64, 136])
    ax_a = top.subplots()
    draw_a(ax_a, a, meta)
    fs.legend(top, key_a(meta["n_pacbio"]), where="lower center", ncol=3)
    axs = bot.subplots(len(XSP), 1, sharex=True)
    for i, (ax, sp) in enumerate(zip(axs, XSP)):
        draw_b(ax, b, sp, meta, last=i == len(XSP) - 1)
        if i:
            fs.subpanel(ax, of=axs[0])
    fs.legend(bot, key_b(), where="lower center", ncol=5)
    fs.panel_letters([ax_a, axs[0]])
    plotted = pd.concat([a, b], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=None)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
