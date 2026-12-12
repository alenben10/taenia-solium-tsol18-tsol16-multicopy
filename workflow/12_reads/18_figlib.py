"""Shared style for the depth figures (agent B2). Mirrors workflow/10_antigen_family/figstyle.py (imported
read-only; same fonts, inks, spines, save settings) and fixes one colour per library.

Library colours: the reference palette caps scatter-type plots at three validated hues (all-pairs CVD and
normal-vision checks pass only for blue/orange/aqua; validate_palette.js --pairs all). Hue therefore
encodes the isolate/genotype group and marker / line style the library within a group:
  blue   = Mexico TsM genotype A, Illumina GA IIx (SRR524725)
  aqua   = Mexico TsM 454: Titanium (reference genotype, SRR522869; filled circle, solid) and
           GS20 (pool of >= 2 genotypes, SRR522868; open triangle, dashed)
  orange = Peru genotype 1, two HiSeq libraries of ONE genotype: PE (SRR646564; filled circle, solid)
           and mate-pair (SRR650708; open square, dashed)
  grey   = Peru genotype 2, 454 (SRR644531): too uneven for locus copy number, shown de-emphasised.
"""
import importlib.util
from pathlib import Path

_p = Path(__file__).resolve().parents[1] / "10_antigen_family" / "figstyle.py"
_spec = importlib.util.spec_from_file_location("figstyle", _p)
fs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fs)
plt = fs.plt
TEXT, TEXT2, GRID = fs.TEXT, fs.TEXT2, fs.GRID
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#9c9c9c"
NULLBAND = "#ececec"

LIBSTYLE = {  # colour, marker, filled, linestyle, label
    "SRR524725": (BLUE, "o", True, "-", "Mexico genotype A, GA IIx (SRR524725)"),
    "SRR522869": (AQUA, "o", True, "-", "Mexico ref. genotype, 454 Ti (SRR522869)"),
    "SRR522868": (AQUA, "^", False, "--", "Mexico pool, 454 GS20 (SRR522868)"),
    "SRR646564": (ORANGE, "o", True, "-", "Peru genotype 1, HiSeq PE (SRR646564)"),
    "SRR650708": (ORANGE, "s", False, "--", "Peru genotype 1, HiSeq MP (SRR650708)"),
    "SRR644531": (GREY, "D", False, ":", "Peru genotype 2, 454 (SRR644531; not interpretable)"),
}
ORDER = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708", "SRR644531"]


def setup():
    fs.setup()
    plt.rcParams.update({"axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 7, "lines.linewidth": 1.0})


def save(fig, path_noext):
    fs.save(fig, path_noext)


def panel_letter(ax, s, x=-0.07, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", color=TEXT, va="bottom", ha="left")
