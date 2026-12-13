"""lint() on the live figure and save() of all export files (module_spec.md section 10; STYLE_GUIDE 9).

Figure-level rules (STYLE_GUIDE 9.3), each finding is Finding(level, rule, artist, message):
 1 size        width 85/132/170 mm ± 0.1, height multiple of 5 mm in 40-215
 2 font-size   every text 8 pt; 12 pt bold only for panel letters placed by the helper; no mathtext sub/superscript
 3 font        every text resolves to Arial or Liberation Sans (not Narrow)
 4 line-width  every line / edge / marker edge 0 or 0.35-1.5 pt; markers >= 2.5 pt
 5 colour      every face, edge, hatch and text colour in palette.tsv, a registered map or a declared tint;
               text is ink, n700 or white
 6 alpha       no alpha < 1 anywhere
 7 title       no suptitle, no axes title
 8 scale       FAMILY and GENOTYPE never together (and as declared by colour_scale); at most six hues per axes
 9 overlap     text/text and text/canvas overlap (renderer bounding boxes; rotated text as rotated rectangles);
               text over a marker
10 wording     forbidden wording, snake_case, internal IDs (wording.py); species names italic; at most 12 words per
               text element; no typed numeric literal (rule E of the lead's brief)
11 letters     panel letters consecutive, placed by panel_letters()
12 bars-axes   no bar on a log axis; no second y axis
 + raster      no image or rasterised artist unless allow_raster
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.axes import Axes
from matplotlib.collections import Collection
from matplotlib.colors import to_rgba
from matplotlib.container import BarContainer
from matplotlib.image import AxesImage, FigureImage
from matplotlib.legend import Legend
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text

from . import _state
from . import numbers as NUM
from . import palette as P
from . import profiles
from . import semantics as S
from . import wording as W

FIG_ID_RE = re.compile(r"^Fig(S)?[0-9]+$")
EXTRA_ID_RE = re.compile(r"^[A-Z][A-Za-z]+$")
PREVIEW_DIR = "previews"


@dataclass
class Finding:
    level: str      # "error" | "warning"
    rule: str
    artist: str
    message: str


class LintError(_state.FigstyleError):
    def __init__(self, findings):
        self.findings = findings
        errs = [f for f in findings if f.level == "error"]
        super().__init__(f"{len(errs)} lint error(s):\n" + "\n".join(f"  [{f.rule}] {f.artist}: {f.message}"
                                                                     for f in errs[:60]))


# =========================================================================================== collection
def _subfigs(fig):
    yield fig
    for sf in getattr(fig, "subfigs", []):
        yield from _subfigs(sf)


def _axes_tree(ax):
    yield ax
    for ch in getattr(ax, "child_axes", []):
        yield from _axes_tree(ch)


def all_axes(fig) -> list[Axes]:
    out = []
    for f in _subfigs(fig):
        for ax in getattr(f, "_localaxes", f.axes):
            for a in _axes_tree(ax):
                if a not in out:
                    out.append(a)
    return out


def _vis(a) -> bool:
    return a is not None and a.get_visible()


def _drawn_texts(fig):
    """(Text, owner axes or None, kind) of every text that is drawn; kind: tick | axislabel | letter | text"""
    out = []
    for f in _subfigs(fig):
        sup = {id(getattr(f, nm, None)): nm for nm in ("_suptitle", "_supxlabel", "_supylabel")
               if getattr(f, nm, None) is not None}
        for nm in ("_suptitle", "_supxlabel", "_supylabel"):
            t = getattr(f, nm, None)
            if _vis(t) and t.get_text().strip():
                out.append((t, None, "suptitle" if nm == "_suptitle" else "text"))
        for t in f.texts:
            if id(t) in sup:
                continue
            if _vis(t) and t.get_text().strip() and not getattr(t, "_fs_spacer", False):
                out.append((t, None, "letter" if getattr(t, "_fs_panel_letter", False) else "text"))
        for lg in f.legends:
            if _vis(lg):
                out += [(t, None, "legend") for t in lg.get_texts() if _vis(t) and t.get_text().strip()]
                if lg.get_title().get_text().strip():
                    out.append((lg.get_title(), None, "legend"))
    for ax in all_axes(fig):
        if not ax.get_visible():
            continue
        for t in ax.texts:
            if _vis(t) and t.get_text().strip() and not getattr(t, "_fs_spacer", False):
                out.append((t, ax, "text"))
        for t in (ax.title, ax._left_title, ax._right_title):
            if _vis(t) and t.get_text().strip():
                out.append((t, ax, "title"))
        if ax.legend_ is not None and _vis(ax.legend_):
            out += [(t, ax, "legend") for t in ax.legend_.get_texts() if _vis(t) and t.get_text().strip()]
        if not ax.axison:
            continue
        for axis in (ax.xaxis, ax.yaxis):
            if not axis.get_visible():
                continue
            for tick in axis._update_ticks():
                for lab in (tick.label1, tick.label2):
                    if _vis(lab) and lab.get_text().strip():
                        out.append((lab, ax, "tick"))
            if _vis(axis.label) and axis.label.get_text().strip():
                out.append((axis.label, ax, "axislabel"))
            ot = axis.get_offset_text()
            if _vis(ot) and ot.get_text().strip():
                out.append((ot, ax, "tick"))
    seen, uniq = set(), []
    for item in out:
        if id(item[0]) not in seen:
            seen.add(id(item[0]))
            uniq.append(item)
    return uniq


def _drawn_artists(fig):
    """(artist, owner axes or None) of lines, patches, collections, images"""
    out = []
    for f in _subfigs(fig):
        out.append((f.patch, None))
        for coll in (f.lines, f.patches, f.artists, f.images):
            out += [(a, None) for a in coll if _vis(a)]
        for lg in f.legends:
            if _vis(lg):
                out += [(a, None) for a in lg.findobj(lambda x: isinstance(x, (Line2D, Patch, Collection)))
                        if _vis(a) and a is not lg.legendPatch]
    for ax in all_axes(fig):
        if not ax.get_visible():
            continue
        if ax.axison and ax.get_frame_on():
            out.append((ax.patch, ax))
            out += [(s, ax) for s in ax.spines.values() if _vis(s)]
        for coll in (ax.lines, ax.patches, ax.collections, ax.images, ax.artists):
            out += [(a, ax) for a in coll if _vis(a) and not getattr(a, "_fs_spacer", False)]
        if ax.legend_ is not None and _vis(ax.legend_):
            out += [(a, ax) for a in ax.legend_.findobj(lambda x: isinstance(x, (Line2D, Patch, Collection)))
                    if _vis(a) and a is not ax.legend_.legendPatch]
    return out


def _name(a) -> str:
    s = type(a).__name__
    if isinstance(a, Text):
        s += f" {a.get_text()[:40]!r}"
    lab = a.get_label() if hasattr(a, "get_label") else ""
    if lab and not str(lab).startswith("_"):
        s += f" [{lab}]"
    return s


# ============================================================================================ geometry
def _text_poly(t, renderer):
    bb = t.get_window_extent(renderer)
    rot = t.get_rotation() % 180
    if rot == 0 or abs(rot - 180) < 1e-9:
        return np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]]), bb
    orig = t.get_rotation()
    t.set_rotation(0)
    b0 = t.get_window_extent(renderer)
    t.set_rotation(orig)
    w, h = b0.width, b0.height
    cx, cy = (bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2
    a = math.radians(orig)
    R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    pts = np.array([[-w / 2, -h / 2], [w / 2, -h / 2], [w / 2, h / 2], [-w / 2, h / 2]]) @ R.T + [cx, cy]
    return pts, bb


def _shrink(poly, d):
    c = poly.mean(axis=0)
    out = []
    for p in poly:
        v = p - c
        n = np.linalg.norm(v)
        out.append(p - v / n * d * 1.4142 if n > d * 2 else c)
    return np.array(out)


def _sat(p, q) -> bool:
    """convex polygons intersect (separating axis theorem)"""
    for poly in (p, q):
        for i in range(len(poly)):
            e = poly[(i + 1) % len(poly)] - poly[i]
            nrm = np.array([-e[1], e[0]])
            a, b = p @ nrm, q @ nrm
            if a.max() <= b.min() or b.max() <= a.min():
                return False
    return True


# ================================================================================================ numbers
_NUM_TOKEN = re.compile(r"(?<![\w.,−-])[-−]?\d{1,3}(?:,\d{3})+(?:\.\d+)?%?|(?<![\w.,−-])[-−]?\d+(?:\.\d+)?%?")
_IDENT = re.compile(r"(?<![\w])[A-Za-z][A-Za-z0-9]*(?:[-_./][A-Za-z0-9]+)*")


def _allowed_patterns():
    with open(_state.DATA / "allowed_number_patterns.tsv", newline="") as fh:
        return [re.compile(r["pattern"]) for r in csv.DictReader(fh, delimiter="\t")]


ALLOWED_NUMBER_PATTERNS = _allowed_patterns()


def number_tokens(text: str) -> list[str]:
    """numeric tokens a reader sees in a text element, after removing allowed patterns and identifiers"""
    s = W._strip_math(text)
    for rx in ALLOWED_NUMBER_PATTERNS:
        s = rx.sub(" ", s)
    s = _IDENT.sub(lambda m: " " if re.search(r"\d", m.group(0)) else m.group(0), s)
    return [m.group(0) for m in _NUM_TOKEN.finditer(s)]


def _values_from_frame(df) -> list[float]:
    vals = []
    if df is None:
        return vals
    for c in df.columns:
        col = df[c]
        if pd.api.types.is_bool_dtype(col):
            continue
        if pd.api.types.is_numeric_dtype(col):
            vals += [float(v) for v in col.dropna().to_numpy()]
        else:
            for v in col.dropna().astype(str):
                vals += [float(x.replace(",", "").replace("−", "-").rstrip("%")) for x in number_tokens(v)]
    return vals


class _NumberOracle:
    def __init__(self, df):
        base = _values_from_frame(df)
        for _k, v in NUM.used().items():
            try:
                base.append(float(v))
            except ValueError:
                base += [float(x.replace(",", "").rstrip("%")) for x in number_tokens(str(v))]
        for _k, s in NUM.formatted():
            base += [float(x.replace(",", "").replace("−", "-").rstrip("%")) for x in number_tokens(s)]
        base += [v for v, _src in _state.DECLARED]
        vals = np.unique(np.asarray([v for v in base if np.isfinite(v)], float))
        self.variants = np.unique(np.concatenate([vals, vals * 100, vals / 1e3, vals / 1e6, np.abs(vals)])) \
            if len(vals) else np.array([])
        self.rounded = {d: set(np.round(self.variants, d).tolist()) for d in range(0, 4)}

    def ok(self, tok: str) -> bool:
        s = tok.replace("−", "-").replace(",", "").rstrip("%")
        try:
            x = float(s)
        except ValueError:
            return True
        d = len(s.split(".")[1]) if "." in s else 0
        if d <= 3:
            r = self.rounded[d]
            return round(x, d) in r or round(-x, d) in r
        return bool(len(self.variants)) and bool(np.any(np.abs(np.round(self.variants, d) - x) < 10 ** -(d + 1)))


# ============================================================================================ species
def _species_patterns():
    pats = []
    for sp in S.SPECIES.values():
        names = {sp.full, sp.short}
        for n in names:
            pats.append((sp.key, re.compile(r"(?<![\w])" + re.escape(n).replace(r"\ ", r"\s?") + r"(?![\w])")))
    genera = sorted({sp.full.split()[0] for sp in S.SPECIES.values()})
    gen = re.compile(r"\b(?:" + "|".join(genera) + r")\b")
    return pats, gen


_SP_PATS, _GENUS = _species_patterns()


def species_in(text: str) -> set[str]:
    s = W._strip_math(text)
    return {k for k, rx in _SP_PATS if rx.search(s)}


def _roman_species(text: str) -> bool:
    outside = re.sub(r"\$.*?\$", " ", text)
    return any(rx.search(outside) for _k, rx in _SP_PATS) or bool(_GENUS.search(outside))


# ================================================================================================== lint
def _rgba_list(c):
    if c is None:
        return []
    if isinstance(c, str):
        if c.lower() == "none":
            return []
        return [to_rgba(c)]
    arr = np.asarray(c, dtype=object)
    if arr.ndim == 2 or (arr.ndim == 1 and len(arr) and not np.isscalar(arr[0])):
        return [to_rgba(tuple(x)) for x in np.asarray(c, float)] if np.asarray(c).size else []
    return [to_rgba(c)]


def _font_ok_cache():
    return {}


_FONT_CACHE: dict = {}


def _font_file(t) -> str:
    fp = t.get_fontproperties()
    key = (tuple(fp.get_family()), fp.get_style(), fp.get_weight(), fp.get_stretch())
    if key not in _FONT_CACHE:
        try:
            _FONT_CACHE[key] = font_manager.findfont(fp, fallback_to_default=False)
        except Exception:
            _FONT_CACHE[key] = ""
    return _FONT_CACHE[key]


def _font_ok(path: str) -> bool:
    b = os.path.basename(path)
    return (b.startswith("LiberationSans-") or b.lower().startswith("arial")) and "Narrow" not in b


def _legends_of(fig):
    from .rules import _legends
    return _legends(fig)


def declare_species(obj, species: str):
    """declare the species of a text or of every text of an axes (species-specific wording rules: 'enriched' for
    E. granulosus, 'activated' for T. multiceps, 'EG95 type' for Taenia ...); returns obj"""
    from .names import species_key
    obj._fs_species = species_key(species)
    return obj


def lint(fig, *, colour_scale: str | None = None, allow_raster: bool = False, data=None,
         main_figure: bool = True, check_numbers: bool = True, figure_id: str | None = None,
         raster: bool = True) -> list[Finding]:
    """the figure-level checks of STYLE_GUIDE 9.3 (see the module docstring) and the amended rules of
    figures/STYLE_AMENDMENTS.md (figstyle.rules, including the raster collision test); returns all findings.
    figure_id: Fig<n> / FigS<n> (main-figure height limit, the identifier allow-list of supplementary figures)."""
    _state.require_use()
    from . import rules as RULES
    F: list[Finding] = []

    def add(level, rule, a, msg):
        F.append(Finding(level, rule, _name(a) if not isinstance(a, str) else a, msg))
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    dpi = fig.dpi
    # 1 size
    w_mm, h_mm = fig.get_figwidth() * 25.4, fig.get_figheight() * 25.4
    if not any(abs(w_mm - w) <= 0.1 for w in _state.WIDTHS_MM.values()):
        add("error", "1 size", "figure", f"width {w_mm:.2f} mm is not 85, 132 or 170 mm")
    if abs(h_mm - round(h_mm / 5) * 5) > 0.1 or not (_state.HMIN_MM - 0.1 <= h_mm <= _state.HMAX_MM + 0.1):
        add("error", "1 size", "figure", f"height {h_mm:.2f} mm is not a multiple of 5 mm in 40-215 mm")
    elif main_figure and h_mm > _state.HMAIN_MM + 0.1 and not (figure_id and RULES.MAIN_HEIGHT_RE.match(figure_id)):
        add("warning", "1 size", "figure", f"main figure height {h_mm:.0f} mm > 180 mm")

    texts = _drawn_texts(fig)
    # 7 titles
    for t, ax, kind in texts:
        if kind in ("title", "suptitle"):
            add("error", "7 title", t, "no titles in figures (legend text belongs in the caption)")
    # 2, 3, 5 (text colour), 10
    letters = []
    oracle = _NumberOracle(data) if check_numbers else None
    for t, ax, kind in texts:
        s = t.get_text()
        size = t.get_fontsize()
        if getattr(t, "_fs_panel_letter", False):
            letters.append(t)
            if abs(size - _state.FS_PANEL) > 0.01 or t.get_fontweight() not in ("bold", 700):
                add("error", "2 font-size", t, "panel letter must be 12 pt bold")
        elif abs(size - _state.FS) > 0.01:
            add("error", "2 font-size", t, f"text is {size:g} pt; only 8 pt (12 pt bold panel letters)")
        for seg in re.findall(r"\$(.*?)\$", s):
            if re.search(r"(?<!\\)[_^]", seg):
                add("error", "2 font-size", t, "mathtext sub- or superscript (write log2, log10; no indices)")
        ff = _font_file(t)
        if not _font_ok(ff):
            add("error", "3 font", t, f"font resolves to {os.path.basename(ff) or 'nothing'}")
        c = P.to_hex(t.get_color())
        a_ = to_rgba(t.get_color())[3]
        if c not in (P.INK, P.N700, P.WHITE):
            add("error", "5 colour", t, f"text colour {c} (text is ink or n700; white only inside fills)")
        if a_ < 1 or (t.get_alpha() is not None and t.get_alpha() < 1):
            add("error", "6 alpha", t, "text with alpha < 1")
        if t.get_bbox_patch() is not None:
            add("error", "10 wording", t, "no boxes around labels")
        if kind in ("letter",):
            continue
        # 10 wording
        # the species context of a text: the text itself (one species named in it), else an explicit declaration
        # (fs.declare_species on the text or its axes) -- never another text of the same axes
        own = species_in(s)
        sp = next(iter(own)) if len(own) == 1 else (getattr(t, "_fs_species", None) or
                                                   (getattr(ax, "_fs_species", None) if ax is not None else None))
        ids = W.id_allowlist(figure_id) if not main_figure else None
        for v in W.check_text(s, context="figure", species=sp, main_figure=main_figure, allowed_ids=ids):
            add("error", "10 names" if v.startswith("names:") else "10 wording", t, v)
        if _roman_species(s) and t.get_fontstyle() not in ("italic", "oblique"):
            add("error", "10 species-italic", t, "species and genus names are italic")
        nwords = len(re.findall(r"\S+", W._strip_math(s)))
        if nwords > 12:
            add("error", "10 wording", t, f"{nwords} words in one text element (at most 12)")
        if oracle is not None and kind != "tick":
            for tok in number_tokens(s):
                if not oracle.ok(tok):
                    add("error", "10 typed-number", t,
                        f"number {tok!r} is not in the plotted data, the numbers tables or a declare_number() source")

    # 4, 5, 6 on artists; raster; hues per axes; scales
    fam_hues = {"blue", "orange", "brick", "teal", "lavender"}
    gt_hues = {"olive"}
    used_fam, used_gt = set(), set()
    hues_by_axes: dict = {}
    for a, ax in _drawn_artists(fig):
        if isinstance(a, (AxesImage, FigureImage)) or a.get_rasterized():
            if not allow_raster:
                add("error", "raster", a, "raster content in a vector figure (allow_raster=True only for densities)")
        al = a.get_alpha()
        if al is not None and al < 1:
            add("error", "6 alpha", a, f"alpha {al}")
        cols, lws = [], []
        is_tick = isinstance(a, Line2D) and a.get_marker() in (2, 3, 0, 1, "|", "_") and a.get_linestyle() in (
            "None", "none", "", " ")
        if isinstance(a, Line2D):
            if a.get_linestyle() not in ("None", "none", "", " ") and a.get_linewidth() > 0:
                cols.append(a.get_color())
                lws.append(a.get_linewidth())
            m = a.get_marker()
            if m not in (None, "None", "none", "", " "):
                cols += [a.get_markerfacecolor(), a.get_markeredgecolor()]
                if a.get_fillstyle() != "full":
                    cols.append(a.get_markerfacecoloralt())
                if a.get_markeredgewidth() > 0:
                    lws.append(a.get_markeredgewidth())
                if a.get_markersize() < _state.MS_MIN - 1e-6 and not is_tick and not _is_tickline(a):
                    add("error", "4 line-width", a, f"marker {a.get_markersize():g} pt < 2.5 pt")
        elif isinstance(a, Patch):
            fc = a.get_facecolor()
            ec = a.get_edgecolor()
            if a.get_fill() and to_rgba(fc)[3] > 0:
                cols.append(fc)
            if to_rgba(ec)[3] > 0 and a.get_linewidth() > 0:
                cols.append(ec)
                lws.append(a.get_linewidth())
            if a.get_hatch():
                hc = a.get_hatchcolor() if hasattr(a, "get_hatchcolor") else matplotlib.rcParams["hatch.color"]
                cols.append(hc)
        elif isinstance(a, Collection):
            fcs = a.get_facecolor()
            ecs = a.get_edgecolor()
            lw_arr = np.atleast_1d(a.get_linewidth())
            cmap_name = a.get_cmap().name if a.get_array() is not None else None
            for c in _rgba_list(fcs):
                if c[3] > 0 and not (cmap_name in P.CMAPS):
                    cols.append(c)
                elif 0 < c[3] < 1:
                    cols.append(c)
            if np.any(lw_arr > 0) and not (isinstance(ecs, str) and ecs == "face"):
                for c in _rgba_list(ecs):
                    if c[3] > 0 and not (cmap_name in P.CMAPS):
                        cols.append(c)
                lws += [float(x) for x in lw_arr if x > 0]
            if cmap_name is not None and cmap_name not in P.CMAPS:
                add("error", "5 colour", a, f"colour map {cmap_name!r} is not one of the registered maps")
        for c in cols:
            if isinstance(c, str) and c.lower() == "none":
                continue
            rg = to_rgba(c)
            if rg[3] == 0:
                continue
            if rg[3] < 1:
                add("error", "6 alpha", a, f"colour with alpha {rg[3]:.2f}")
            h = P.to_hex(rg)
            if h not in P.ALLOWED:
                add("error", "5 colour", a, f"colour {h} is not in palette.tsv / registered maps / declared tints")
            hue = P.hue_of(h)
            if hue:
                if hue in fam_hues:
                    used_fam.add(hue)
                if hue in gt_hues:
                    used_gt.add(hue)
                if ax is not None:
                    hues_by_axes.setdefault(id(ax), (ax, set()))[1].add(hue)
        for lw in lws:
            if lw > 0 and not (_state.LW_MIN - 1e-6 <= lw <= _state.LW_MAX + 1e-6):
                add("error", "4 line-width", a, f"line width {lw:g} pt outside 0.35-1.5 pt")
    for _k, (ax, hs) in hues_by_axes.items():
        if len(hs) > 6:
            add("error", "8 scale", f"Axes at {ax.get_position().bounds}", f"{len(hs)} hues in one panel (max 6)")
    cs = (colour_scale or "").upper() or None
    if used_fam and used_gt:
        add("error", "8 scale", "figure", f"FAMILY hues {sorted(used_fam)} and GENOTYPE hues {sorted(used_gt)} together")
    if cs == "GENOTYPE" and used_fam:
        add("error", "8 scale", "figure", f"GENOTYPE figure uses FAMILY hues {sorted(used_fam)}")
    if cs == "FAMILY" and used_gt:
        add("error", "8 scale", "figure", f"FAMILY figure uses GENOTYPE hues {sorted(used_gt)}")
    if cs in (None, "NONE") and (used_fam or used_gt):
        add("warning", "8 scale", "figure", "categorical hues present but colour_scale not declared")

    # 9 overlap
    _overlap(fig, texts, renderer, add)
    # the amended rules (STYLE_AMENDMENTS.md): sizes by id, refusals of the helpers, typography, keys, colour scales,
    # minimum sizes, rotated heads, raster collision test
    RULES.run(fig, texts, renderer, add, figure_id=figure_id, main_figure=main_figure, raster=raster)
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    # 11 letters
    if letters:
        if not getattr(fig, "_fs_letters_placed", False):
            add("error", "11 letters", "figure", "panel letters not placed by panel_letters()")
        seq = [t.get_text() for t in letters]
        start = seq[0]
        exp = [chr(ord(start) + i) for i in range(len(seq))]
        if start.upper() != "A" or seq != exp:
            add("error", "11 letters", "figure", f"panel letters {seq} are not consecutive from A")
        prof = profiles.get(_state.STATE["profile"])
        if any((L.isupper() != prof.upper_letters) for L in seq):
            add("error", "11 letters", "figure", "panel-letter case does not follow the profile")
        pos = [(t.get_position()[1], t.get_position()[0]) for t in letters]
        for (y0, x0), (y1, x1), L in zip(pos, pos[1:], seq[1:]):
            # reading order is violated only when a later letter lies both to the left of and above an earlier one
            if x1 < x0 - 0.02 and y1 > y0 + 0.02:
                add("warning", "11 letters", "figure", f"letter {L} is not left-to-right then top-to-bottom")
    # 12 bars on log axes; second y axis
    for ax in all_axes(fig):
        for cont in ax.containers:
            if isinstance(cont, BarContainer):
                vert = cont.orientation == "vertical"
                if (ax.get_yscale() if vert else ax.get_xscale()) == "log":
                    add("error", "12 bars-axes", f"Axes {ax.get_label()}", "bar on a log axis")
        if len(ax._twinned_axes.get_siblings(ax)) > 1:
            add("error", "12 bars-axes", f"Axes {ax.get_label()}", "second y axis (twin axes)")
        for ch in ax.child_axes:
            if type(ch).__name__ == "SecondaryAxis" and getattr(ch, "_orientation", "") == "y":
                add("error", "12 bars-axes", f"Axes {ax.get_label()}", "secondary y axis")
    return F


def _is_tickline(a) -> bool:
    return a.get_marker() in (0, 1, 2, 3, "|", "_") and a.get_linestyle() in ("None", "none", "", " ")


def _overlap(fig, texts, renderer, add):
    W_, H_ = fig.bbox.width, fig.bbox.height
    tol = 1.0 / 72 * fig.dpi
    polys = []
    for t, ax, kind in texts:
        if t.get_clip_on() and t.get_clip_box() is not None:
            x, y = t.get_transform().transform(t.get_position())
            cb = t.get_clip_box()
            if not (cb.x0 - 1 <= x <= cb.x1 + 1 and cb.y0 - 1 <= y <= cb.y1 + 1):
                continue
        poly, bb = _text_poly(t, renderer)
        polys.append((t, poly, bb))
        if bb.x0 < -0.5 or bb.y0 < -0.5 or bb.x1 > W_ + 0.5 or bb.y1 > H_ + 0.5:
            add("error", "9 overlap", t, "text leaves the canvas")
        else:
            # STYLE_GUIDE 2.2: the outermost ink is at least 0.5 mm from the page edge (glyph boxes include about
            # 1 pt of leading above and below, so the test allows 0.5 mm minus 1 pt vertically)
            m = 0.5 / 25.4 * fig.dpi
            mv = max(0.0, m - 1.0 / 72 * fig.dpi)
            if bb.x0 < m - 0.5 or bb.x1 > W_ - m + 0.5 or bb.y0 < mv - 0.5 or bb.y1 > H_ - mv + 0.5:
                add("error", "9 overlap", t, "text closer than 0.5 mm to the page edge")
    n = len(polys)
    if n:
        # axis-aligned texts must keep 1 pt of horizontal clearance (boxes widened by 0.5 pt each) and may touch
        # vertically by up to 1 pt (line boxes include leading); rotated texts are tested as rotated rectangles
        hx = 0.5 / 72 * fig.dpi
        vy = 0.5 / 72 * fig.dpi
        B = np.array([[b.x0, b.y0, b.x1, b.y1] for _, _, b in polys])
        rot = np.array([bool(t.get_rotation() % 180) for t, _, _ in polys])
        for i in range(n):
            j0 = i + 1
            cand = np.where((B[j0:, 0] < B[i, 2] + 2 * hx) & (B[j0:, 2] > B[i, 0] - 2 * hx) &
                            (B[j0:, 1] < B[i, 3] - 2 * vy) & (B[j0:, 3] > B[i, 1] + 2 * vy))[0] + j0
            for j in cand:
                if rot[i] or rot[j]:
                    if not _sat(_shrink(polys[i][1], tol), _shrink(polys[j][1], tol)):
                        continue
                add("error", "9 overlap", polys[i][0], f"overlaps or touches text {polys[j][0].get_text()[:40]!r}")
    # text over markers
    marks = []
    for a, ax in _drawn_artists(fig):
        if not isinstance(a, Line2D) or _is_tickline(a):
            continue
        m = a.get_marker()
        if m in (None, "None", "none", "", " "):
            continue
        xy = a.get_xydata()
        if not len(xy):
            continue
        try:
            pts = a.get_transform().transform(np.asarray(xy, float))
        except Exception:
            continue
        if a.get_clip_on() and a.get_clip_box() is not None:
            cb = a.get_clip_box()
            keep = (pts[:, 0] >= cb.x0 - 1) & (pts[:, 0] <= cb.x1 + 1) & (pts[:, 1] >= cb.y0 - 1) & (
                pts[:, 1] <= cb.y1 + 1)
            pts = pts[keep]
        r = a.get_markersize() / 2 / 72 * fig.dpi
        for p_ in pts:
            marks.append((p_[0], p_[1], r, a))
    if marks and polys:
        M_ = np.array([[x, y, r] for x, y, r, _ in marks])
        t2 = 0.75 / 72 * fig.dpi       # line boxes include leading above and below the glyphs
        for t, poly, bb in polys:
            x0, y0, x1, y1 = bb.x0, bb.y0 + t2, bb.x1, bb.y1 - t2
            if t.get_rotation() % 180:
                continue
            dx = np.maximum(np.maximum(x0 - M_[:, 0], 0), M_[:, 0] - x1)
            dy = np.maximum(np.maximum(y0 - M_[:, 1], 0), M_[:, 1] - y1)
            hit = np.where(np.hypot(dx, dy) < M_[:, 2])[0]
            if len(hit):
                add("error", "9 overlap", t, f"text lies on {len(hit)} marker(s)")


# ================================================================================================== save
def _sha(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit() -> str | None:
    try:
        return subprocess.run(["git", "-C", str(_state.REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                              timeout=10).stdout.strip() or None
    except Exception:
        return None


def _rel(p) -> str:
    p = Path(p).resolve()
    try:
        return str(p.relative_to(_state.REPO))
    except ValueError:
        return str(p)


def _inputs_record(inputs):
    if inputs is None:
        fio = sys.modules.get("figio")
        if fio is not None and hasattr(fio, "used"):
            try:
                inputs = [u["path"] for u in fio.used()]
            except Exception:
                inputs = []
        else:
            inputs = []
    out = []
    for p in inputs:
        pp = Path(p)
        if not pp.is_absolute():
            pp = _state.REPO / pp
        if pp.is_file():
            out.append({"path": _rel(pp), "sha256": _sha(pp), "mtime": pp.stat().st_mtime})
        elif pp.is_dir():
            out.append({"path": _rel(pp), "sha256": None, "mtime": pp.stat().st_mtime})
        else:
            raise FileNotFoundError(f"input {p} does not exist")
    return out


_MACHADO = {"protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216],
                       [-0.003882, -0.048116, 1.051998]],
            "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413],
                       [-0.011820, 0.042940, 0.968881]]}


def _cvd(img, kind):
    from PIL import Image
    a = np.asarray(img.convert("RGB"), float) / 255
    lin = np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)
    sim = np.clip(lin @ np.array(_MACHADO[kind]).T, 0, 1)
    srgb = np.where(sim <= 0.0031308, 12.92 * sim, 1.055 * sim ** (1 / 2.4) - 0.055)
    return Image.fromarray((srgb * 255 + 0.5).astype(np.uint8), "RGB")


def _tiff(fig, path: Path) -> int:
    from PIL import Image
    for dpi in (600, 450, 300):
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
        buf.seek(0)
        im = Image.open(buf).convert("RGBA")
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[3])
        bg.save(path, compression="tiff_lzw", dpi=(dpi, dpi))
        if path.stat().st_size <= 10 * 1024 * 1024:
            return dpi
    return dpi


def _opaque_strokes(fig) -> int:
    """Invisible strokes (edge colour 'none', i.e. alpha 0) make matplotlib write a /CA 0 graphics state into the PDF,
    which the transparency check (STYLE_GUIDE 9.3, files 5) cannot tell from real transparency. Give every such patch
    or collection an opaque edge colour (its own face colour, else white) at width 0: nothing changes on the page and
    the PDF holds no alpha below 1. Returns the number of artists changed."""
    n = 0
    for a in fig.findobj(lambda x: isinstance(x, (Patch, Collection))):
        try:
            if isinstance(a, Patch):
                ec = a.get_edgecolor()
                if to_rgba(ec)[3] == 0:
                    fc = to_rgba(a.get_facecolor())
                    a.set_edgecolor(fc if fc[3] == 1 else P.WHITE)
                    a.set_linewidth(0)
                    n += 1
            else:
                ecs = a.get_edgecolor()
                if isinstance(ecs, str):
                    continue
                arr = np.atleast_2d(np.asarray(ecs, float)) if np.size(ecs) else np.zeros((0, 4))
                if len(arr) == 0 or np.all(arr[:, 3] == 0):
                    if np.all(np.atleast_1d(a.get_linewidth()) == 0) or len(arr) == 0:
                        fcs = np.atleast_2d(np.asarray(a.get_facecolor(), float)) if np.size(a.get_facecolor()) \
                            else np.zeros((0, 4))
                        if len(fcs) and np.all(fcs[:, 3] == 1):
                            a.set_edgecolor(fcs)
                            a.set_linewidth(0)
                            n += 1
        except (ValueError, TypeError):
            continue
    return n


def _data_wording(df) -> list:
    """the plotted-data table goes to readers (S1 Data): its text VALUES pass the table wording check, with
    identifiers split at underscores ('TSOL18_tandem_unit' -> 'TSOL18 tandem unit'); findings are warnings
    ('10 data-wording'), one per distinct value (S-050)"""
    out = []
    seen = set()
    for c in df.columns:
        col = df[c]
        if pd.api.types.is_numeric_dtype(col) or pd.api.types.is_bool_dtype(col):
            continue
        for v in col.dropna().astype(str).unique()[:5000]:
            if v in seen or not re.search(r"[A-Za-z]{3}", v):
                continue
            seen.add(v)
            words = re.sub(r"[_|]+", " ", v)
            hits = [h for h in W.check_text(words, context="table") if not h.startswith("names:")]
            if hits:
                out.append(Finding("warning", "10 data-wording", f"column {c!r}", f"value {v[:60]!r}: {hits[0]}"))
    return out


def save(fig, figure_id: str, *, data, outdir, colour_scale: str | None = None, allow_raster: bool = False,
         strict: bool = True, inputs=None, script: str | None = None, extra_product: bool = False) -> dict[str, str]:
    """Lint, then write into `outdir` (required): <id>.pdf (Type 42 fonts, no creation date), .svg (text as text),
    .png (300 dpi), .tif (600 dpi RGB LZW flattened; 450 / 300 dpi above 10 MB), <id>_data.tsv and <id>.lint.json
    (findings, fonts, sizes, key numbers {key: value} under 'numbers', declared numbers, input checksums, previews);
    greyscale / protan / deutan previews go to <outdir>/previews/. strict=True raises LintError on any lint error
    before writing anything; strict=False writes and records the findings. data: the plotted DataFrame (or the path
    of a TSV that holds it). inputs: input paths whose checksums are recorded (default: figio.used() when figio is
    loaded). Closes the figure. Returns {kind: path}."""
    _state.require_use()
    import matplotlib.pyplot as plt
    # extra_product=True: a product of workflow/18_figures/extras.tsv (e.g. GraphicalAbstract), written to its own
    # directory; linted as a main figure; no journal copy name
    if extra_product:
        if not EXTRA_ID_RE.match(figure_id) or FIG_ID_RE.match(figure_id):
            raise ValueError(f"extra product id {figure_id!r} must be CamelCase letters and not Fig<n>/FigS<n>")
    elif not FIG_ID_RE.match(figure_id):
        raise ValueError(f"figure id {figure_id!r} must match Fig<n> or FigS<n>")
    if outdir is None:
        raise ValueError("outdir is required (pass figio.outdir())")
    report_only = _state.report_only()
    if report_only:
        # the WP-STYLE survey switch: findings are recorded, nothing raises; FIG_LINT_REPORT_DIR (if set) receives the
        # files instead of `outdir`, so that a survey never overwrites the build's figures
        strict = False
        if os.environ.get("FIG_LINT_REPORT_DIR", "").strip():
            outdir = os.environ["FIG_LINT_REPORT_DIR"].strip()
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    if isinstance(data, pd.DataFrame):
        df = data
    else:
        p = Path(data)
        if not p.is_file():
            raise FileNotFoundError(f"plotted-data table {p} does not exist; save() refuses to run without it")
        df = pd.read_csv(p, sep="\t")
    if df is None or len(df.columns) == 0:
        raise ValueError("save() needs the plotted data")
    main = extra_product or not figure_id.startswith("FigS")
    findings = lint(fig, colour_scale=colour_scale, allow_raster=allow_raster, data=df, main_figure=main,
                    figure_id=figure_id)
    findings += _data_wording(df)
    compact = [{"axes": a.get_label() or f"axes {i}", "reason": a._fs_compact}
               for i, a in enumerate(all_axes(fig)) if getattr(a, "_fs_compact", None)]
    errors = [f for f in findings if f.level == "error"]
    if strict and errors:
        raise LintError(findings)
    paths = {}
    dpath = out / f"{figure_id}_data.tsv"
    if isinstance(data, pd.DataFrame):
        d2 = df.reset_index() if (df.index.name or any(df.index.names)) else df
        d2.to_csv(dpath, sep="\t", index=False, lineterminator="\n")
    elif Path(data).resolve() != dpath.resolve():
        shutil.copyfile(data, dpath)
    paths["data"] = str(dpath)
    _opaque_strokes(fig)
    meta_pdf = {"CreationDate": None, "ModDate": None, "Creator": f"figstyle {figure_id}", "Producer": None}
    fig.savefig(out / f"{figure_id}.pdf", format="pdf", metadata=meta_pdf)
    paths["pdf"] = str(out / f"{figure_id}.pdf")
    fig.savefig(out / f"{figure_id}.svg", format="svg", metadata={"Date": None, "Creator": f"figstyle {figure_id}"})
    paths["svg"] = str(out / f"{figure_id}.svg")
    fig.savefig(out / f"{figure_id}.png", format="png", dpi=300, metadata={"Software": None})
    paths["png"] = str(out / f"{figure_id}.png")
    tif_dpi = _tiff(fig, out / f"{figure_id}.tif")
    paths["tif"] = str(out / f"{figure_id}.tif")
    from PIL import Image
    # previews go to <outdir>/previews/ so that the delivery directory holds only files that pass STYLE_GUIDE 9.3
    # check 8 (Fig<n>.<ext>, the data table and the lint report)
    pdir = out / PREVIEW_DIR
    pdir.mkdir(exist_ok=True)
    im = Image.open(paths["png"])
    prev = {}
    im.convert("L").save(pdir / f"{figure_id}.grey.png", optimize=True)
    prev["grey"] = f"{PREVIEW_DIR}/{figure_id}.grey.png"
    small = im.convert("RGB").resize((im.width // 2, im.height // 2))
    for kind in ("protan", "deutan"):
        _cvd(small, kind).save(pdir / f"{figure_id}.{kind}.png", optimize=True)
        prev[kind] = f"{PREVIEW_DIR}/{figure_id}.{kind}.png"
    for stale in (out / f"{figure_id}.grey.png", out / f"{figure_id}.protan.png", out / f"{figure_id}.deutan.png"):
        if stale.exists():          # previews of older figstyle versions sat next to the delivery files
            stale.unlink()
    prof = profiles.get(_state.STATE["profile"])
    if prof.copy_name and not extra_product:
        m = re.match(r"Fig(S?)(\d+)", figure_id)
        if not m.group(1):
            cp = out / prof.copy_name.format(n=m.group(2))
            shutil.copyfile(paths["pdf"], cp)
            paths["copy"] = str(cp)
    # fonts and sizes
    texts = _drawn_texts(fig)
    fonts = sorted({os.path.basename(_font_file(t)) for t, _a, _k in texts})
    sizes = sorted({round(t.get_fontsize(), 2) for t, _a, _k in texts})
    if script is None:
        main_mod = sys.modules.get("__main__")
        script = getattr(main_mod, "__file__", None)
    rec = {
        "figure_id": figure_id,
        "script": _rel(script) if script else None,
        "script_sha256": _sha(script) if script and Path(script).is_file() else None,
        "width_mm": round(fig.get_figwidth() * 25.4, 2),
        "height_mm": round(fig.get_figheight() * 25.4, 2),
        "colour_scale": colour_scale,
        "allow_raster": bool(allow_raster),
        "strict": bool(strict),
        "report_only": bool(report_only),
        "budget": getattr(fig, "_fs_budget", None),
        "compact": compact,
        "profile": _state.STATE["profile"],
        "main_figure": main,
        "findings": [asdict(f) for f in findings],
        "n_errors": len(errors),
        "fonts": fonts,
        "font_sizes": sizes,
        "numbers": NUM.used(),
        "numbers_tables": NUM.load()["tables"] if NUM.used() else {},
        "declared_numbers": [{"value": v, "source": s} for v, s in _state.DECLARED],
        "inputs": _inputs_record(inputs),
        "files": {k: os.path.basename(v) for k, v in paths.items()},
        "data_sha256": _sha(dpath),
        "tif_dpi": tif_dpi,
        "previews": prev,
        "git_commit": _git_commit(),
    }
    lj = out / f"{figure_id}.lint.json"
    lj.write_text(json.dumps(rec, indent=1, sort_keys=False, default=str) + "\n")
    paths["lint"] = str(lj)
    plt.close(fig)
    return paths
