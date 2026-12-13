#!/usr/bin/env python3
"""Rendered style samples for figures/style/STYLE_GUIDE.md.

ALL VALUES ARE SYNTHETIC. Nothing here is a result of the study; gene and species names are used only
to show the typographic rules. The first ~120 lines are a minimal sketch of the proposed
`workflow/18_figures/figstyle` module (rcParams, palette registry, helpers); see ../module_spec.md.

    python make_samples.py [outdir]      # PNG (300 dpi) into this directory; PDF/TIFF test files into outdir
"""
import sys, pathlib, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import transforms as mtr
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Rectangle, Polygon, PathPatch, ConnectionPatch
from matplotlib.path import Path as MPath
from cycler import cycler

HERE = pathlib.Path(__file__).resolve().parent
OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
MM = 1 / 25.4
W1, W15, W2, HMAX = 85 * MM, 132 * MM, 170 * MM, 215 * MM

# ------------------------------------------------------------------ palette registry (values = ../palette.tsv)
INK, N700, N500, N300, N200, N100, WHITE = "#1a1a1a", "#4d4d4d", "#808080", "#b3b3b3", "#d9d9d9", "#ededed", "#ffffff"
BLUE, ORANGE, PLUM, TEAL, OLIVE, LAVENDER, BRICK = "#1f5fbf", "#e4762c", "#80257b", "#03999f", "#516009", "#a67ef0", "#b3261e"
MASTER = dict(blue=BLUE, orange=ORANGE, plum=PLUM, teal=TEAL, olive=OLIVE, lavender=LAVENDER, brick=BRICK)
FAMILY = {"OAF": BLUE, "18K": ORANGE, "16K": BRICK, "45W": TEAL, "EG95": PLUM, "oncA-like": LAVENDER, "generic FnIII": N300, "undecided": WHITE}
GENOTYPE = {"mex_ref": INK, "mex_a": OLIVE, "peru_1": PLUM, "peru_2": N500, "zambia": N500}
LIBRARY = {  # accession: (genotype key, marker, filled, genotype label, platform label)
    "SRR522869": ("mex_ref", "^", True, "Mexico reference genotype", "454 Titanium"),
    "SRR522868": ("mex_ref", "v", False, "Mexico pool", "454 GS20"),
    "SRR524725": ("mex_a", "o", True, "Mexico genotype A", "GA IIx"),
    "SRR646564": ("peru_1", "o", True, "Peru genotype 1", "HiSeq paired-end"),
    "SRR650708": ("peru_1", "s", False, "Peru genotype 1", "HiSeq mate-pair"),
    "SRR644531": ("peru_2", "D", False, "Peru genotype 2", "454"),
}


def lib_label(acc, sep=", "):
    return LIBRARY[acc][3] + sep + LIBRARY[acc][4]


EVIDENCE = ["#002966", "#1551a8", "#4f80cc", "#90afe1"]
NEUTRAL_ORD = [INK, N700, N500, N300, WHITE]
SEQ = ["#f1f5fc", "#d2dff4", "#aec6ea", "#8bace0", "#6993d5", "#4679c9", "#215fbc", "#0e489c", "#00337a", "#012357"]
DIV = ["#10448f", "#2c63b9", "#5b86ca", "#89a9db", "#b8ccea", "#f2f2f2", "#edbfa6", "#de9369", "#cb661f", "#a04a04", "#713406"]
CMAP_SEQ = LinearSegmentedColormap.from_list("seq_blue", SEQ, N=256)
CMAP_DIV = LinearSegmentedColormap.from_list("div_blue_orange", DIV, N=255)
FS, FS_PANEL = 8, 12
LW_HAIR, LW_AXIS, LW_CTX, LW_DATA, LW_EMPH = 0.35, 0.5, 0.75, 1.0, 1.5
FONTS = ["Arial", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]


def use_style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": FONTS, "font.size": FS,
        "axes.labelsize": FS, "axes.titlesize": FS, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS, "legend.title_fontsize": FS, "figure.titlesize": FS,
        "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold", "mathtext.default": "regular",
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK,
        "axes.linewidth": LW_AXIS, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "axes.axisbelow": True,
        "axes.labelpad": 2.5, "axes.prop_cycle": cycler(color=[INK]),
        "xtick.major.width": LW_AXIS, "ytick.major.width": LW_AXIS, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.minor.width": LW_HAIR, "ytick.minor.width": LW_HAIR, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.major.pad": 2, "ytick.major.pad": 2, "xtick.direction": "out", "ytick.direction": "out",
        "lines.linewidth": LW_DATA, "lines.markersize": 4, "lines.markeredgewidth": 0.5, "patch.linewidth": LW_AXIS,
        "hatch.linewidth": LW_HAIR, "hatch.color": N700, "grid.color": N200, "grid.linewidth": LW_HAIR,
        "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.5, "legend.labelspacing": 0.3,
        "legend.borderaxespad": 0.0, "legend.borderpad": 0.0, "legend.columnspacing": 1.2,
        "figure.facecolor": WHITE, "savefig.facecolor": WHITE, "savefig.transparent": False, "figure.dpi": 150, "savefig.dpi": 600,
        "savefig.bbox": "standard", "savefig.pad_inches": 0, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "image.cmap": "gray_r", "image.interpolation": "nearest", "axes.unicode_minus": True,
    })


def new_figure(width, height_mm):
    fig = plt.figure(figsize=(width, height_mm * MM), layout="constrained")
    fig.get_layout_engine().set(w_pad=1.5 / 72, h_pad=1.5 / 72, wspace=0.05, hspace=0.05)
    return fig


def panel_label(ax, letter, dy_pt=4.0):
    """Bold 12-pt capital at the top-left corner of the panel's bounding box (tick labels included)."""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    bb = ax.get_tightbbox(); pos = ax.get_window_extent()
    dx_in = (bb.x0 - pos.x0) / fig.dpi
    tr = ax.transAxes + mtr.ScaledTranslation(dx_in, dy_pt / 72, fig.dpi_scale_trans)
    ax.text(0, 1, letter, transform=tr, fontsize=FS_PANEL, fontweight="bold", va="bottom", ha="left")


def sp(name):          # species inside a mixed string: italic via mathtext; pure labels use fontstyle="italic" instead
    return r"$\mathit{%s}$" % name.replace(". ", r".\,").replace(" ", r"\ ")


def gene(name):        # gene / locus / transcript: italic; protein: plain string
    return r"$\mathit{%s}$" % name.replace("-", r"\mathrm{-}")


def tint(c, f):
    return tuple(1 - f * (1 - v) for v in to_rgb(c))


def plain_log(ax, axis="y"):
    from matplotlib.ticker import FuncFormatter, LogLocator
    a = ax.yaxis if axis == "y" else ax.xaxis
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
    a.set_minor_formatter(FuncFormatter(lambda v, _: ""))


def note(fig, txt="Style sample. All values are synthetic."):
    fig.text(0.995, 0.004, txt, ha="right", va="bottom", fontsize=FS, color=N700)


def simulate(hexc, kind):
    M = {"protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
         "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]]}[kind]
    lin = [((c / 12.92) if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4) for c in to_rgb(hexc)]
    out = [min(1, max(0, sum(M[i][j] * lin[j] for j in range(3)))) for i in range(3)]
    return tuple((12.92 * c) if c <= 0.0031308 else 1.055 * c ** (1 / 2.4) - 0.055 for c in out)


def grey(hexc):
    r, g, b = to_rgb(hexc); y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return (y, y, y)


# ================================================================== sample 1: palette sheet
def palette_sheet():
    use_style()
    fig = plt.figure(figsize=(W2, 150 * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 170); ax.set_ylim(150, 0); ax.axis("off")

    def head(x, y, t): ax.text(x, y, t, fontweight="bold", va="top")

    def sw(x, y, c, w=7, h=4.2, edge=None, hatch=None):
        ax.add_patch(Rectangle((x, y), w, h, fc=c, ec=edge or "none", lw=LW_AXIS if edge else 0, hatch=hatch))
    head(3, 3, "Categorical master palette (fixed slot order)")
    for i, (n, c) in enumerate(MASTER.items()):
        x = 24 + i * 20.8
        sw(x, 8, c, w=19.2, h=6)
        ax.text(x, 15, f"{i + 1}  {n}", va="top"); ax.text(x, 18.6, c, va="top", color=N700)
        for k, f in enumerate((lambda v: simulate(v, "protan"), lambda v: simulate(v, "deutan"), grey)):
            sw(x, 24 + k * 3.6, f(c), w=19.2, h=3.0)
    ax.text(3, 11, "as specified", va="center")
    for k, lab in enumerate(("protanopia", "deuteranopia", "greyscale")):
        ax.text(3, 25.5 + k * 3.6, lab, va="center", color=N700)
    y = 45
    head(3, 40, "FAMILY scale")
    fam = [("OAF member (no named type)", BLUE, None, None), ("18K type", ORANGE, None, None), ("16K type", BRICK, None, None),
           ("45W type (incl. Tso31)", TEAL, None, None), ("EG95 type (incl. oncB)", PLUM, None, None), ("oncA-like group", LAVENDER, None, None),
           ("generic FnIII", N300, N700, None), ("undecided by sequence", WHITE, INK, "//////")]
    for i, (lab, c, e, h) in enumerate(fam):
        sw(3, y + i * 5.4, c, edge=e, hatch=h); ax.text(12, y + i * 5.4 + 2.1, lab, va="center")
    head(62, 40, "GENOTYPE scale")
    rows = [(lib, GENOTYPE[v[0]], v[1], v[2], lib_label(lib)) for lib, v in LIBRARY.items()]
    rows += [(None, N500, "o", False, "Zambian material, genomic run"), (None, N500, "s", False, "Zambian material, egg RNA")]
    for i, (lib, c, m, filled, lab) in enumerate(rows):
        yy = y + i * 5.4 + 2.1
        if lib: ax.plot([63, 69], [yy, yy], color=c, lw=LW_DATA, solid_capstyle="butt")
        ax.plot([66], [yy], marker=m, ms=4.5, mfc=c if filled else WHITE, mec=c, mew=0.75, ls="none")
        ax.text(72, yy, lab, va="center")
    head(133, 40, "EVIDENCE scale")
    ev = [("strongest class", EVIDENCE[0], None, None), ("second class", EVIDENCE[1], None, None), ("third class", EVIDENCE[2], None, None),
          ("weakest positive", EVIDENCE[3], None, None), ("no support", N200, None, None), ("not assessable", WHITE, N500, "//////")]
    for i, (lab, c, e, h) in enumerate(ev):
        sw(133, y + i * 5.4, c, edge=e, hatch=h); ax.text(142, y + i * 5.4 + 2.1, lab, va="center")
    y2 = 97
    head(3, 92, "SPECIES-GROUP scale")
    for i, lab in enumerate(("Taeniidae", "other cestodes", "trematodes", "free-living flatworms", "mammalian hosts")):
        sw(3, y2 + i * 5.4, NEUTRAL_ORD[i], edge=N700); ax.text(12, y2 + i * 5.4 + 2.1, lab, va="center")
    head(62, 92, "STAGE scale")
    for i, (lab, m) in enumerate((("egg", "o"), ("oncosphere", "^"), ("metacestode", "s"), ("adult", "D"))):
        ax.plot([66], [y2 + i * 5.4 + 2.1], marker=m, ms=5, mfc=NEUTRAL_ORD[i], mec=INK, mew=0.5); ax.text(72, y2 + i * 5.4 + 2.1, lab, va="center")
    head(108, 92, "Focal species (weight, not hue)")
    ax.plot([108, 115], [y2 + 2.1, y2 + 2.1], color=INK, lw=LW_EMPH)
    ax.text(118, y2 + 2.1, "T. solium", va="center", fontstyle="italic", fontweight="bold"); ax.text(134, y2 + 2.1, "ink, 1.5 pt", va="center")
    ax.plot([108, 115], [y2 + 7.5, y2 + 7.5], color=N500, lw=LW_CTX); ax.text(118, y2 + 7.5, "other species: grey, 0.75 pt", va="center")
    head(3, 126, "Sequential map (magnitude)")
    g = np.linspace(0, 1, 256)[None, :]
    ax.imshow(g, cmap=CMAP_SEQ, extent=(3, 80, 135.5, 131), aspect="auto")
    ax.text(3, 137, "low", va="top"); ax.text(80, 137, "high", va="top", ha="right")
    head(90, 126, "Diverging map (polarity)")
    ax.imshow(g, cmap=CMAP_DIV, extent=(90, 167, 135.5, 131), aspect="auto")
    ax.text(90, 137, "below reference", va="top"); ax.text(167, 137, "above reference", va="top", ha="right"); ax.text(128.5, 137, "0", va="top", ha="center")
    ax.set_xlim(0, 170); ax.set_ylim(150, 0)
    ax.text(167, 147.5, "Style sample.", ha="right", va="bottom", color=N700)
    fig.savefig(HERE / "sample_1_palette_sheet_170mm.png", dpi=300)
    plt.close(fig)


# ================================================================== shared synthetic panels
RNG = np.random.default_rng(7)


def panel_copy_number(ax, compact=False):
    loci = ["TSOL18", "TSOL16", "Tso31", "TSO45-1", "TSO45-4", "Tso22"][: 5 if compact else 6]
    centre = np.array([4.6, 4.1, 1.05, 2.3, 1.9, 1.0])[: len(loci)]
    libs = ["SRR522869", "SRR522868", "SRR524725", "SRR646564", "SRR650708"]
    ax.axhspan(0.6, 1.5, color=N100, lw=0, zorder=0); ax.axhline(1, color=N500, lw=LW_AXIS, ls=(0, (4, 2)), zorder=1)
    for i, c in enumerate(centre):
        v = c * np.exp(RNG.normal(0, 0.16, len(libs)))
        ax.add_patch(Rectangle((i - 0.34, v.min()), 0.68, v.max() - v.min(), fc=N300, ec="none", zorder=2))
        for k, (lib, val) in enumerate(zip(libs, v)):
            g, m, filled = LIBRARY[lib][:3]; col = GENOTYPE[g]
            ax.plot(i + (k - 2) * 0.14, val, marker=m, ms=4, mfc=col if filled else WHITE, mec=WHITE if filled else col,
                    mew=0.5 if filled else 0.75, ls="none", zorder=3)
    ax.set_yscale("log"); ax.set_ylim(0.4, 12); ax.set_yticks([0.5, 1, 2, 5, 10]); plain_log(ax)
    ax.set_xticks(range(len(loci))); ax.set_xticklabels(loci, fontstyle="italic")
    ax.set_xlim(-0.6, len(loci) - 0.4); ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Depth relative to\nsingle-copy depth")
    ax.text(len(loci) - 0.45, 0.62, "single-copy band", ha="right", va="bottom", color=N700)
    handles = [plt.Line2D([], [], marker=LIBRARY[l][1], ms=4, ls="none", mfc=GENOTYPE[LIBRARY[l][0]] if LIBRARY[l][2] else WHITE,
                          mec=GENOTYPE[LIBRARY[l][0]], mew=0.75, label=lib_label(l)) for l in libs]
    handles.append(Rectangle((0, 0), 1, 1, fc=N300, ec="none", label="range across the 5 libraries"))
    return handles


def panel_read_fraction(ax):
    rows = [("SRR524725", 34, 131), ("SRR522869", 21, 86), ("SRR646564", 38, 152), ("SRR650708", 19, 90), ("SRR644531", 0, 13)]
    ax.axvline(0.25, color=N500, lw=LW_AXIS, ls=(0, (4, 2))); ax.axvline(0.20, color=N500, lw=LW_AXIS, ls=(0, (1, 1.5)))
    for i, (lib, k, n) in enumerate(rows):
        g, m, filled = LIBRARY[lib][:3]; col = GENOTYPE[g]; p = k / n
        z = 1.96; den = 1 + z * z / n; mid = (p + z * z / (2 * n)) / den; half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
        ax.errorbar([p], [i], xerr=[[p - max(0, mid - half)], [min(1, mid + half) - p]], fmt="none", ecolor=INK, elinewidth=LW_CTX, capsize=2, capthick=LW_CTX, zorder=2)
        ax.plot(p, i, marker=m, ms=4.5, mfc=col if (filled and k > 0) else WHITE, mec=col, mew=0.75, ls="none", zorder=3, clip_on=False)
        ax.text(1.03, i, f"{k}/{n}" + ("\nnot seen" if k == 0 else ""), transform=ax.get_yaxis_transform(), va="center", ha="left")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([lib_label(r[0], "\n") for r in rows]); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 0.6); ax.set_xticks([0, 0.2, 0.4, 0.6]); ax.set_xticklabels(["0", "20", "40", "60"])
    ax.set_xlabel("Reads with Y69 (%)"); ax.spines["left"].set_visible(False)
    ax.text(0.255, -0.78, "1 copy in 4", ha="left", va="center", color=N700); ax.text(0.195, -0.78, "1 in 5", ha="right", va="center", color=N700)
    ax.set_ylim(len(rows) - 0.5, -1.15)


def panel_strip(ax):
    groups = [("OAF,\nheld out", BLUE, 0.13, 26, "o"), ("generic\nFnIII", N300, -0.15, 22, "o"), ("oncA-like\ngroup", LAVENDER, -0.11, 24, "o"), ("undecided", WHITE, -0.01, 5, "D")]
    ax.axhline(0, color=N500, lw=LW_AXIS)
    for t, lab in ((0.078, "upper\nthreshold"), (-0.073, "lower\nthreshold")):
        ax.axhline(t, color=N500, lw=LW_AXIS, ls=(0, (4, 2)))
        ax.text(1.02, t, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", color=N700)
    for i, (lab, col, mu, n, m) in enumerate(groups):
        v = RNG.normal(mu, 0.026, n); x = i + RNG.uniform(-0.2, 0.2, n)
        if col == WHITE: ax.plot(x, v, marker=m, ms=4.5, ls="none", mfc=WHITE, mec=INK, mew=0.75, zorder=3)
        else: ax.plot(x, v, marker=m, ms=3.5, ls="none", mfc=col, mec=N700 if col == N300 else WHITE, mew=0.35 if col == N300 else 0.5, zorder=3)
        ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=INK, lw=LW_EMPH, solid_capstyle="butt", zorder=4)
        ax.text(i, 0.285, f"n = {n}", ha="center", va="top")
    ax.set_xticks(range(4)); ax.set_xticklabels([g[0] for g in groups]); ax.tick_params(axis="x", length=0)
    ax.set_ylim(-0.27, 0.29); ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2]); ax.set_xlim(-0.5, 3.5)
    ax.set_ylabel("TM-score difference\n(OAF − generic references)")


def panel_heatmap(ax, fig):
    species = ["T. solium", "T. saginata", "T. multiceps", "E. granulosus", "Hym. microstoma", "Sch. mansoni"]
    stages = ["egg", "oncosphere", "metacestode", "adult"]
    M = np.array([[3.1, np.nan, 1.2, np.nan], [np.nan, 4.2, 0.8, 0.3], [np.nan, 4.8, 1.5, 0.6], [np.nan, 3.9, 0.0, 0.4], [0.0, 0.0, 0.0, 0.0], [0.0, np.nan, np.nan, 0.0]])
    nr, nc = M.shape
    for r in range(nr):
        for c in range(nc):
            v = M[r, c]
            if np.isnan(v):
                ax.add_patch(Rectangle((c, r), 1, 1, fc=WHITE, ec=N500, lw=0, hatch="//////"))
            else:
                ax.add_patch(Rectangle((c, r), 1, 1, fc=CMAP_SEQ(v / 5), ec="none"))
                ax.text(c + 0.5, r + 0.5, f"{v:.1f}" if v > 0 else "0", ha="center", va="center", color=WHITE if v / 5 > 0.48 else (N700 if v == 0 else INK))
    for k in range(nc + 1): ax.plot([k, k], [0, nr], color=WHITE, lw=LW_DATA)
    for k in range(nr + 1): ax.plot([0, nc], [k, k], color=WHITE, lw=LW_DATA)
    ax.set_xlim(0, nc); ax.set_ylim(nr, 0)
    ax.set_xticks(np.arange(nc) + 0.5); ax.xaxis.tick_top()
    ax.set_xticklabels(stages, rotation=45, ha="left", va="bottom", rotation_mode="anchor")
    ax.set_yticks(np.arange(nr) + 0.5); labs = ax.set_yticklabels(species, fontstyle="italic"); labs[0].set_fontweight("bold")
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP_SEQ, norm=plt.Normalize(0, 5)), ax=ax, fraction=0.08, pad=0.04, aspect=12, shrink=0.7)
    cb.outline.set_linewidth(LW_AXIS); cb.set_label("log2(TPM + 1)"); cb.set_ticks([0, 1, 2, 3, 4, 5]); cb.ax.tick_params(length=2)
    ax.add_patch(Rectangle((0, nr + 0.3), 0.5, 0.5, fc=WHITE, ec=N500, lw=0, hatch="//////", clip_on=False))
    ax.text(0.65, nr + 0.55, "no library for this stage", va="center", ha="left")


# ================================================================== sample 2: typography and marks
def marks(width, tag):
    use_style()
    if width == W1:
        fig = new_figure(W1, 180)
        sf = fig.subfigures(3, 1, height_ratios=[1.35, 1.0, 1.0])
        a = sf[0].subplots(); h = panel_copy_number(a, compact=True); sf[0].legend(handles=h, loc="outside lower center", ncol=1)
        b = sf[1].subplots(); panel_strip(b)
        c = sf[2].subplots(); panel_read_fraction(c)
        panels = ((a, "A"), (b, "B"), (c, "C"))
    else:
        fig = new_figure(W2, 128)
        sf = fig.subfigures(2, 1, height_ratios=[1.2, 1])
        a, b = sf[0].subplots(1, 2, width_ratios=[1.3, 1]); h = panel_copy_number(a, compact=True)
        sf[0].legend(handles=h, loc="outside lower center", ncol=3)
        panel_strip(b)
        c, d = sf[1].subplots(1, 2, width_ratios=[1.2, 1]); panel_read_fraction(c); panel_heatmap(d, sf[1])
        panels = ((a, "A"), (b, "B"), (c, "C"), (d, "D"))
    fig.get_layout_engine().set(rect=(0, 0.03, 1, 0.97))
    for ax, L in panels: panel_label(ax, L)
    note(fig)
    fig.savefig(HERE / f"sample_2_marks_{tag}.png", dpi=300)
    fig.savefig(OUT / f"test_marks_{tag}.pdf")
    return fig


# ================================================================== sample 3: specialised plot types
def specialised():
    use_style()
    fig = new_figure(W2, 165)
    left, right = fig.subfigures(1, 2, width_ratios=[0.78, 1.22])
    sfB, sfC = right.subfigures(2, 1, height_ratios=[1.45, 1])
    # ---- A: gene tree collapsed to clades, with a type strip and a species-group strip
    ax = left.subplots(); SX = 0.55
    clades = [("18K type", "18K", 29, 1.45, 1.5, [0]), ("16K type", "16K", 12, 1.6, 1.2, [0]), ("45W type, domain 1", "45W", 46, 1.75, 1.6, [0]),
              ("45W type, domain 2", "45W", 125, 1.8, 1.7, [0]), ("EG95 type", "EG95", 243, 1.3, 1.9, [0]), ("OAF, no named type", "OAF", 301, 1.0, 2.1, [0]),
              ("oncA-like group", "oncA-like", 388, 0.8, 2.3, [0, 1]), ("undecided", "undecided", 5, 1.3, 0.7, [1]), ("generic FnIII", "generic FnIII", 2194, 0.55, 2.6, [0, 1, 2, 3, 4])]
    n = len(clades); xs = 4.25
    for i, (lab, fam, cnt, stem, depth, groups) in enumerate(clades):
        h = 0.2 + 0.5 * min(1, math.log10(cnt) / 3.4); x0 = stem * SX; x1 = (stem + depth * 0.3) * SX
        ax.add_patch(Polygon([(x0, i), (x1, i - h / 2), (x1, i + h / 2)], closed=True, fc=N200, ec=INK, lw=LW_AXIS, joinstyle="miter"))
        ax.text(x1 + 0.07, i - 0.02, lab, va="bottom", ha="left"); ax.text(x1 + 0.07, i + 0.04, f"n = {cnt:,}", va="top", ha="left", color=N700)
        und, gen = fam == "undecided", fam == "generic FnIII"
        ax.add_patch(Rectangle((xs, i - 0.36), 0.2, 0.72, fc=FAMILY[fam], ec=INK if und else (N700 if gen else "none"), lw=LW_AXIS if und else LW_HAIR,
                               hatch="//////" if und else None, clip_on=False))
        for g in groups:
            ax.add_patch(Rectangle((xs + 0.32 + g * 0.14, i - 0.36), 0.12, 0.72, fc=NEUTRAL_ORD[g], ec=N700, lw=LW_HAIR, clip_on=False))

    def join(y1, y2, x, stable, x1, x2):
        x, x1, x2 = x * SX, x1 * SX, x2 * SX
        ax.plot([x, x], [y1, y2], color=INK, lw=LW_AXIS, solid_capstyle="projecting"); ax.plot([x, x1], [y1, y1], color=INK, lw=LW_AXIS); ax.plot([x, x2], [y2, y2], color=INK, lw=LW_AXIS)
        if stable: ax.plot(x, (y1 + y2) / 2, "o", ms=3, mfc=INK, mec=INK)
        return (y1 + y2) / 2
    y01 = join(0, 1, 1.15, True, clades[0][3], clades[1][3]); y23 = join(2, 3, 1.45, True, clades[2][3], clades[3][3])
    y03 = join(y01, y23, 0.95, False, 1.15, 1.45); y04 = join(y03, 4, 0.80, False, 0.95, clades[4][3])
    y05 = join(y04, 5, 0.62, True, 0.80, clades[5][3]); y06 = join(y05, 6, 0.44, False, 0.62, clades[6][3])
    y07 = join(y06, 7, 0.26, False, 0.44, clades[7][3]); join(y07, 8, 0.08, True, 0.26, clades[8][3])
    ax.plot([0.03 * SX, 0.53 * SX], [n - 0.2, n - 0.2], color=INK, lw=LW_DATA, solid_capstyle="butt")
    ax.text(0.03 * SX, n - 0.08, "0.5 substitutions per site", ha="left", va="top")
    ax.plot(0.06, n + 0.85, "o", ms=3, mfc=INK, mec=INK, clip_on=False); ax.text(0.16, n + 0.85, "split stable in all runs", va="center")
    ax.text(xs + 0.1, -0.55, "type", ha="center", va="bottom", rotation=90); ax.text(xs + 0.66, -0.55, "species groups", ha="center", va="bottom", rotation=90)
    ax.set_xlim(0, xs + 1.05); ax.set_ylim(n + 1.1, -2.9); ax.axis("off")
    # ---- B: locus tracks (one row per library) and an enlarged gene structure with junction arcs
    gs = sfB.add_gridspec(6, 1, height_ratios=[1, 1, 1, 0.42, 0.5, 1.3])
    x = np.arange(0, 12.0, 0.1); unit = (x >= 2.0) & (x < 7.36); axes = []
    for k, (lib, cn) in enumerate([("SRR524725", 5.0), ("SRR522869", 4.2), ("SRR646564", 4.6)]):
        a = sfB.add_subplot(gs[k], sharex=axes[0] if axes else None); axes.append(a)
        dep = np.where(unit, cn, 2.1) * np.exp(RNG.normal(0, 0.10, x.size))
        a.axvspan(2.0, 7.36, color=tint(ORANGE, 0.25), lw=0)
        a.fill_between(x, 0, dep, step="mid", color=N300, lw=0); a.step(x, dep, where="mid", color=INK, lw=LW_AXIS)
        a.axhline(1, color=N500, lw=LW_AXIS, ls=(0, (4, 2)))
        a.set_ylim(0, 7.5); a.set_yticks([0, 2, 4, 6]); a.tick_params(labelbottom=False, bottom=False); a.spines["bottom"].set_visible(False)
        a.text(0.997, 0.97, lib_label(lib, "\n"), transform=a.transAxes, ha="right", va="top", linespacing=1.05)
        if k == 1: a.set_ylabel("Depth relative to single-copy depth")
    axes[0].text(4.68, 7.7, "5.36-kb unit", ha="center", va="bottom", clip_on=False)
    gm = sfB.add_subplot(gs[3], sharex=axes[0])
    gm.add_patch(Rectangle((3.84, 0.25), 1.16, 0.5, fc=ORANGE, ec="none")); gm.text(5.12, 0.5, "TSOL18", fontstyle="italic", va="center", ha="left")
    gm.set_ylim(0, 1); gm.set_yticks([]); gm.spines["left"].set_visible(False)
    gm.set_xlim(0, 12); gm.set_xticks([0, 2, 4, 6, 8, 10, 12]); gm.set_xticklabels(["0", "2", "4", "6", "8", "10", "12 kb"])
    zo = sfB.add_subplot(gs[5]); z0, z1 = 3.70, 5.15
    exons = [(3.84, 3.90), (4.10, 4.39), (4.97, 5.00)]
    zo.plot([exons[0][0], exons[-1][1]], [0.3, 0.3], color=INK, lw=LW_AXIS)
    for e1, e2 in exons: zo.add_patch(Rectangle((e1, 0.14), e2 - e1, 0.32, fc=ORANGE, ec="none"))
    for xx in np.arange(4.5, 4.9, 0.09): zo.plot([xx - 0.012, xx + 0.012, xx - 0.012], [0.22, 0.3, 0.38], color=INK, lw=LW_HAIR)
    for (e1, e2), cnt in zip([(3.90, 4.10), (4.39, 4.97)], [1165, 3114]):
        hgt = 0.55 + 0.5 * math.log10(cnt) / 3.5
        zo.add_patch(PathPatch(MPath([(e1, 0.5), (e1, 0.5 + (hgt - 0.5) * 1.33 + 0.3), (e2, 0.5 + (hgt - 0.5) * 1.33 + 0.3), (e2, 0.5)], [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4]),
                               fc="none", ec=INK, lw=LW_CTX))
        zo.text((e1 + e2) / 2, hgt + 0.33, f"{cnt:,}", ha="center", va="bottom")
    zo.text(z0 + 0.01, 2.18, "Unique spliced fragments per junction", ha="left", va="top", color=N700)
    zo.set_xlim(z0, z1); zo.set_ylim(0, 2.2); zo.set_yticks([]); zo.spines["left"].set_visible(False)
    zo.set_xticks([3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0]); zo.set_xlabel("Position on contig (kb)")
    for xa, xb in ((z0, 0), (z1, 1)):
        gm.plot([xa, xa], [0, -1.25], transform=gm.get_xaxis_transform(), color=N500, lw=LW_HAIR, clip_on=False)
        fig.add_artist(ConnectionPatch(xyA=(xa, -1.25), coordsA=gm.get_xaxis_transform(), xyB=(xb, 1), coordsB=zo.transAxes, color=N500, lw=LW_HAIR))
    # ---- C: species x family matrix with a species-group strip
    ax3 = sfC.subplots()
    species = [("T. solium", 0), ("T. saginata", 0), ("T. multiceps", 0), ("Hyd. taeniaeformis", 0), ("E. granulosus", 0), ("Hym. microstoma", 1), ("Mes. corti", 1), ("Sch. mansoni", 2), ("Mac. lignano", 3), ("Homo sapiens", 4)]
    counts = {"OAF": [42, 59, 86, 36, 23, 0, 0, 0, 0, 0], "oncA-like": [18, 70, 89, 19, 13, 0, 5, 0, 0, 0]}
    for r, (fam, vals) in enumerate(counts.items()):
        for c, v in enumerate(vals):
            if v > 0:
                ax3.add_patch(Rectangle((c + 0.04, r + 0.06), 0.92, 0.88, fc=CMAP_SEQ(min(1, v / 100)), ec="none"))
                ax3.text(c + 0.5, r + 0.5, str(v), ha="center", va="center", color=WHITE if v / 100 > 0.48 else INK)
            else:
                ax3.add_patch(Rectangle((c + 0.04, r + 0.06), 0.92, 0.88, fc=WHITE, ec=N300, lw=LW_HAIR)); ax3.text(c + 0.5, r + 0.5, "0", ha="center", va="center", color=N700)
        ax3.add_patch(Rectangle((-0.32, r + 0.2), 0.2, 0.6, fc=FAMILY[fam], ec="none"))
    for c, (s, g) in enumerate(species):
        ax3.add_patch(Rectangle((c + 0.04, 2.12), 0.92, 0.16, fc=NEUTRAL_ORD[g], ec=N700, lw=LW_HAIR))
        ax3.text(c + 0.45, -0.1, s, rotation=45, ha="left", va="bottom", rotation_mode="anchor", fontstyle="italic", fontweight="bold" if c == 0 else "normal")
    ax3.set_xlim(-0.4, 10); ax3.set_ylim(3.75, -0.05)
    ax3.set_yticks([0.5, 1.5]); ax3.set_yticklabels(["OAF", "oncA-like\ngroup"]); ax3.set_xticks([]); ax3.tick_params(length=0, pad=9)
    for lab, x0, x1 in (("Taeniidae", 0, 5), ("other\ncestodes", 5, 7), ("trema-\ntode", 7, 8), ("free-\nliving", 8, 9), ("host", 9, 10)):
        ax3.text((x0 + x1) / 2, 2.42, lab, ha="center", va="top", linespacing=1.05)
    [s.set_visible(False) for s in ax3.spines.values()]
    ax3.text(0.04, 3.7, "Annotated gene models per gene set; 0 = not detected", ha="left", va="bottom", color=N700)
    fig.get_layout_engine().set(rect=(0, 0.03, 1, 0.97))
    for a_, L in ((ax, "A"), (axes[0], "B"), (ax3, "C")): panel_label(a_, L)
    note(fig)
    fig.savefig(HERE / "sample_3_specialised_170mm.png", dpi=300)
    fig.savefig(OUT / "test_specialised.pdf")
    return fig


if __name__ == "__main__":
    palette_sheet()
    f1 = marks(W1, "single_85mm"); f2 = marks(W2, "double_170mm"); f3 = specialised()
    # export test: flattened 600-dpi RGB TIFF with LZW compression (the PLOS format)
    from PIL import Image
    import io
    buf = io.BytesIO(); f2.savefig(buf, format="png", dpi=600); buf.seek(0)
    im = Image.open(buf).convert("RGBA"); bg = Image.new("RGB", im.size, (255, 255, 255)); bg.paste(im, mask=im.split()[3])
    bg.save(OUT / "test_marks_double_170mm.tif", compression="tiff_lzw", dpi=(600, 600))
    sizes = sorted({round(t.get_fontsize(), 1) for f in (f1, f2, f3) for t in f.findobj(matplotlib.text.Text) if t.get_text().strip()})
    print("font sizes used in the samples (pt):", sizes)
    from matplotlib import font_manager as fm
    print("font resolved:", fm.findfont(fm.FontProperties(family=FONTS)))
