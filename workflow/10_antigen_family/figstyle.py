"""Shared figure style for module 10 (reference palette of the dataviz method; fixed order)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SUBFAM_ORDER = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB", "oncA-like"]
SUBFAM_LABEL = {"OAF18": "18-kDa type (TSOL18/To18/TSA18)", "OAF16": "16-kDa type (TSOL16/To16)",
                "OAF45W": "45W type (TSOL45/To45W/TSA9)", "OAF31": "Tso31 type", "OAF95": "EG95/EM95 type",
                "OAFhtB": "oncB type (H. taeniaeformis)", "oncA-like": "oncA-like (separate group)"}
COL = {"OAF18": "#257de0", "OAF16": "#f47230", "OAF45W": "#00b894", "OAF31": "#f2a600",
       "OAF95": "#ee7fac", "OAFhtB": "#008a17", "oncA-like": "#6a4ce2", "OAFhtA": "#6a4ce2",
       "generic": "#9c9c9c", "other": "#cfcfcf"}
TEXT = "#191919"; TEXT2 = "#666666"; GRID = "#e6e6e6"


def setup():
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
                         "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": False, "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
                         "font.family": "DejaVu Sans"})


def save(fig, path_noext):
    fig.savefig(f"{path_noext}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{path_noext}.pdf", bbox_inches="tight")
    plt.close(fig)
