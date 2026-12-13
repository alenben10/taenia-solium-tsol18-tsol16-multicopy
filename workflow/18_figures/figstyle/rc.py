"""The rcParams of the paper (module_spec.md section 2; STYLE_GUIDE.md sections 3 and 5)."""
from cycler import cycler

INK, N700, N200 = "#1a1a1a", "#4d4d4d", "#d9d9d9"
FONTS = ["Arial", "Liberation Sans"]
LINESPACING = 1.05          # every multi-line text (A-005); matplotlib has no rcParam for it: see install_linespacing()

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": list(FONTS),
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.title_fontsize": 8,
    "figure.titlesize": 8,
    "figure.labelsize": 8,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "mathtext.fontset": "custom",
    "mathtext.rm": "sans",
    "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold",
    "mathtext.bfit": "sans:italic:bold",
    "mathtext.sf": "sans",
    "mathtext.default": "regular",
    "mathtext.fallback": "cm",
    "mathtext.cal": "sans:italic",
    "mathtext.tt": "sans",
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.prop_cycle": cycler(color=[INK]),
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "patch.linewidth": 0.5,
    "xtick.minor.width": 0.35,
    "ytick.minor.width": 0.35,
    "hatch.linewidth": 0.35,
    "grid.linewidth": 0.35,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5,
    "xtick.major.pad": 2,
    "ytick.major.pad": 2,
    "axes.labelpad": 2.5,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "axes.axisbelow": True,
    "axes.unicode_minus": True,
    "axes.formatter.useoffset": False,
    "axes.formatter.use_mathtext": False,
    "lines.linewidth": 1.0,
    "lines.markersize": 4,
    "lines.markeredgewidth": 0.5,
    "lines.solid_capstyle": "butt",
    "lines.solid_joinstyle": "round",
    "lines.dash_capstyle": "butt",
    "hatch.color": N700,
    "grid.color": N200,
    "legend.frameon": False,
    "legend.handlelength": 1.2,
    "legend.handletextpad": 0.5,
    "legend.labelspacing": 0.3,
    "legend.columnspacing": 1.2,
    "legend.borderpad": 0,
    "legend.borderaxespad": 0,
    "figure.facecolor": "white",
    "figure.edgecolor": "white",
    "savefig.facecolor": "white",
    "savefig.edgecolor": "white",
    "savefig.transparent": False,
    "figure.dpi": 300,          # layout measured at the dpi of the PNG preview and the raster lint
    "savefig.dpi": 600,
    "savefig.bbox": "standard",
    "savefig.pad_inches": 0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "figstyle",
    "pdf.compression": 6,
    "image.cmap": "seq_blue",
    "image.interpolation": "nearest",
    "text.usetex": False,
    # true font metrics: with Agg's default hinting a text measures about 3 % narrower than in the PDF master, so a
    # layout that fits on screen collides in the PDF (found by the raster test of the saved files)
    "text.hinting": "no_hinting",
}


def install_linespacing() -> None:
    """Make 1.05 the default line spacing of every Text matplotlib creates (tick labels, legend entries, annotations):
    matplotlib has no rcParam for it (its default is 'normal'). Idempotent; called by figstyle.use()."""
    from matplotlib.text import Text
    if getattr(Text._reset_visual_defaults, "_fs_linespacing", False):
        return
    orig = Text._reset_visual_defaults

    def _reset_visual_defaults(self, *args, linespacing=None, **kw):
        return orig(self, *args, linespacing=LINESPACING if linespacing is None else linespacing, **kw)
    _reset_visual_defaults._fs_linespacing = True
    _reset_visual_defaults._fs_orig = orig
    Text._reset_visual_defaults = _reset_visual_defaults
