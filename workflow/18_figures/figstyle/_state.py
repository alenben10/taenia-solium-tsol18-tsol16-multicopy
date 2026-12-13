"""Process state of figstyle: constants, the `use()` flag, the RNG, declared numbers.

Internal module; everything public is re-exported by `figstyle/__init__.py`.
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------------------------------- constants
MM = 1 / 25.4
W1 = 85 * MM
W15 = 132 * MM
W2 = 170 * MM
WIDTHS_MM = {"W1": 85.0, "W15": 132.0, "W2": 170.0}
HMIN_MM = 40
HMAX_MM = 215
HMAIN_MM = 215   # 2026-12-13 (owner): a main figure may grow to 215 mm to give its panels room
FS = 8
FS_PANEL = 12
LW_HAIR = 0.35
LW_AXIS = 0.5
LW_CTX = 0.75
LW_DATA = 1.0
LW_EMPH = 1.5
LW_MIN = 0.35
LW_MAX = 1.5
MS = 4
MS_DENSE = 3
MS_OPEN = 4.5
MS_MIN = 2.5
RNG_SEED = 7
# size factor per marker shape for equal inked area (A-001; STYLE_AMENDMENTS 2). Measured by rasterising the five
# library marks at 2,400 dpi (filled: face with the 0.5-pt white edge; open: 0.75-pt ring on white) and solving for the
# ink of the circle of the same nominal size; tests/test_figstyle.py::test_marker_ink_equal re-measures them (+-5 %).
SHAPE_FACTOR_FILLED = {"o": 1.0, "^": 1.30, "v": 1.30, "<": 1.30, ">": 1.30, "D": 0.90, "s": 0.90}
SHAPE_FACTOR_OPEN = {"o": 1.0, "^": 1.0, "v": 1.0, "<": 1.0, ">": 1.0, "D": 0.80, "s": 0.80}
NOMINAL_SIZES = (3.0, 3.5, 4.0, 4.5, 5.0)
SYNTHETIC_NOTE = "Style sample. All values are synthetic."

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIGDIR = HERE.parent                      # workflow/18_figures
REPO = Path(os.environ["FIG_REPO"]).resolve() if os.environ.get("FIG_REPO") else HERE.parents[2]

STATE = {"used": False, "profile": "plos", "font": None}
RNG = np.random.default_rng(RNG_SEED)

# numbers registered with declare_number(): list of (value, source)
DECLARED: list[tuple[float, str]] = []


def shape_size(marker, size: float, filled: bool = True) -> float:
    """markersize that gives `marker` the ink of a circle of nominal `size` (filled or open); unknown shapes keep
    the nominal size. Every marker drawn through figstyle goes through this function exactly once."""
    tab = SHAPE_FACTOR_FILLED if filled else SHAPE_FACTOR_OPEN
    return round(float(size) * tab.get(marker if isinstance(marker, str) else "", 1.0), 3)


class FigstyleError(RuntimeError):
    """raised for every misuse of the style module"""


def require_use() -> None:
    if not STATE["used"]:
        raise FigstyleError("call figstyle.use() before any other figstyle function")


def reseed() -> np.random.Generator:
    global RNG
    RNG = np.random.default_rng(RNG_SEED)
    return RNG


def rng() -> np.random.Generator:
    """the module's generator, seeded with RNG_SEED by use()"""
    return RNG


def declare_number(value, *, source: str) -> float:
    """Register a number that a text artist may print (typed-literal lint, rule E (iii)).

    `source` must say where the number comes from ("column depth_ratio of the plotted data", "scale bar length").
    Returns the value unchanged."""
    if not source or not str(source).strip():
        raise FigstyleError("declare_number needs a non-empty source")
    DECLARED.append((float(value), str(source)))
    return value


# ------------------------------------------------------------------------------------- deferred refusals
def refuse(obj, rule: str, artist: str, message: str, level: str = "error") -> None:
    """Record a rule violation found while drawing (a helper cannot always raise: the layout is not final, or an
    existing script must keep running until save()). The lint reports every refusal of the figure; strict save()
    therefore refuses the figure."""
    fig = obj.get_figure(root=True) if hasattr(obj, "get_figure") and obj.get_figure(root=True) is not None else obj
    lst = getattr(fig, "_fs_refusals", None)
    if lst is None:
        lst = []
        fig._fs_refusals = lst
    item = (level, rule, artist, message)
    if item not in lst:
        lst.append(item)


def report_only() -> bool:
    """FIG_LINT_REPORT_ONLY=1: save() records lint findings without raising (the WP-STYLE survey only; never in the
    build)"""
    return os.environ.get("FIG_LINT_REPORT_ONLY", "").strip().lower() in ("1", "true", "yes", "on")
