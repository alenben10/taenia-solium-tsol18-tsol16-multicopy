"""Raster collision test of text against ink (A-015, A-016; STYLE_AMENDMENTS 14).

The bounding-box tests of the lint cannot see a depth trace running through a label, a key standing on data points
or a number squeezed between two arcs. This module renders the figure at 300 dpi

    1. once with every text artist suppressed: the non-text ink (lines, arcs, patches and their edges, markers,
       hatch, fills),
    2. every text artist alone, into its own bounding box: its glyph mask,

and reports, per text,

    9 raster-ink       glyph pixels (dilated by 0.75 pt) over NON-UNIFORM non-text ink: a line, an arc, a marker,
                       a patch edge or hatch under or touching the text (ERROR);
    9 text-contrast    text on a uniform fill (heat-map cell, band) whose WCAG contrast is below 4.2 : 1 for white
                       text, 3 : 1 for ink / n700 text (ERROR); text on a uniform fill with enough contrast passes;
    9 raster-text      glyphs of two texts closer than 0.5 pt (ERROR);
    9 margin           glyph pixels within 1 mm of the page edge, or non-text ink within 0.5 mm (ERROR).

The file-level twin `check_pdf()` (used by `figstyle.validate`, check 13) needs no live figure: Ghostscript renders the
saved PDF with and without its text (-dFILTERTEXT); the difference is the text, `pdftotext -bbox` names the words.
Results are cached per PDF checksum in <dir>/previews/<id>.raster.json.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

import numpy as np

DPI = 300
INK_DILATE_PT = 1.0         # "touching" distance between a glyph and other ink (the art editor's 1 pt; 0.75 pt
                            # missed the '440' between two arcs of Fig 5A)
TEXT_DILATE_PT = 0.5        # between the glyphs of two texts
FILE_DILATE_PT = 0.5        # the file-level test (validate check 13): glyphs within 0.5 pt of other ink
TEXT_MARGIN_MM = 1.0
INK_MARGIN_MM = 0.5
COLOUR_TOL = 40             # 8-bit channel difference that counts as another colour
MIN_PIXELS = 3              # foreign pixels under a glyph before it is a collision (anti-aliasing noise below)


def _dilate(mask: np.ndarray, r: int) -> np.ndarray:
    if r <= 0:
        return mask
    from scipy import ndimage
    st = np.zeros((2 * r + 1, 2 * r + 1), bool)
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    st[(yy ** 2 + xx ** 2) <= r * r] = True
    return ndimage.binary_dilation(mask, structure=st)


def _pack(rgb: np.ndarray) -> np.ndarray:
    rgb = rgb.astype(np.int32)
    return (rgb[..., 0] << 16) | (rgb[..., 1] << 8) | rgb[..., 2]


def _uniform(rgb_under: np.ndarray):
    """(modal colour as (r, g, b), number of pixels that differ from it by more than COLOUR_TOL)"""
    if rgb_under.size == 0:
        return (255, 255, 255), 0
    packed = _pack(rgb_under)
    vals, counts = np.unique(packed, return_counts=True)
    m = int(vals[np.argmax(counts)])
    mode = np.array([(m >> 16) & 255, (m >> 8) & 255, m & 255])
    diff = np.abs(rgb_under.astype(np.int32) - mode).max(axis=-1)
    return tuple(int(v) for v in mode), int((diff > COLOUR_TOL).sum())


@contextmanager
def _dpi(fig, dpi):
    old = fig.dpi
    fig.set_dpi(dpi)
    try:
        yield
    finally:
        fig.set_dpi(old)


@contextmanager
def _no_text():
    from matplotlib.text import Text
    orig = Text.draw

    def draw(self, renderer):          # noqa: ARG001
        return None
    Text.draw = draw
    try:
        yield orig
    finally:
        Text.draw = orig


def _hex(c):
    return "#%02x%02x%02x" % tuple(int(v) for v in c[:3])


def check_live(fig, texts, *, dpi: int = DPI) -> list[tuple[str, str, object, str]]:
    """the raster tests on the live figure; texts: [(Text, owner axes, kind)] as from export._drawn_texts.
    Returns [(level, rule, artist, message)]."""
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.text import Text

    from . import palette as P
    out = []
    px_mm = dpi / 25.4
    with _dpi(fig, dpi):
        W, H = int(round(fig.get_figwidth() * dpi)), int(round(fig.get_figheight() * dpi))
        r = RendererAgg(W, H, dpi)
        with _no_text() as text_draw:
            fig.draw(r)
            ink = np.asarray(r.buffer_rgba())[..., :3].copy()          # rows top -> bottom
            # glyph masks: each text alone into its own box
            r.clear()
            r_ink = int(round(INK_DILATE_PT / 72 * dpi))
            r_txt = int(round(TEXT_DILATE_PT / 72 * dpi))
            masks = []
            intra = []
            for t, ax, kind in texts:
                try:
                    bb = t.get_window_extent(r)
                except Exception:          # noqa: BLE001
                    continue
                if not (np.isfinite(bb.x0) and np.isfinite(bb.y1)):
                    continue
                pad = r_ink + 2
                x0, x1 = max(0, int(math.floor(bb.x0)) - pad), min(W, int(math.ceil(bb.x1)) + pad)
                y0, y1 = max(0, int(math.floor(H - bb.y1)) - pad), min(H, int(math.ceil(H - bb.y0)) + pad)
                if x1 <= x0 or y1 <= y0:
                    if bb.x1 < 0 or bb.x0 > W or bb.y1 < 0 or bb.y0 > H:
                        continue
                    continue
                buf = np.asarray(r.buffer_rgba())
                text_draw(t, r)
                a = buf[y0:y1, x0:x1, 3].copy()
                rgb = buf[y0:y1, x0:x1, :3].copy()
                buf[y0:y1, x0:x1, :] = 0
                glyph = a > 64
                if not glyph.any():
                    continue
                masks.append((t, kind, (x0, y0, x1, y1), glyph, rgb))
                lt = _lines_touch(t, r, text_draw, W, H)
                if lt:
                    intra.append((t, lt))
    for t, (i, gap_pt) in intra:
        out.append(("error", "9 raster-text", f"{type(t).__name__} {t.get_text()[:40]!r}",
                    f"lines {i + 1} and {i + 2} of the text touch ({gap_pt:.2f} pt apart; an underscore, accent or "
                    "parenthesis below the line needs a wider line spacing or one line)"))
    # the canvas size in pixels may differ from W x H by rounding; work on the ink image as rendered
    Hh, Ww = ink.shape[:2]
    m_txt = int(round(TEXT_MARGIN_MM * px_mm))
    m_ink = int(round(INK_MARGIN_MM * px_mm))
    # 9 margin: non-text ink within 0.5 mm of the page edge
    nonwhite = np.abs(ink.astype(np.int32) - 255).max(axis=-1) > COLOUR_TOL
    edge = np.zeros_like(nonwhite)
    edge[:m_ink, :] = edge[-m_ink:, :] = True
    edge[:, :m_ink] = edge[:, -m_ink:] = True
    if (nonwhite & edge).sum() > MIN_PIXELS:
        ys, xs = np.nonzero(nonwhite & edge)
        out.append(("error", "9 margin", "figure", f"non-text ink within {INK_MARGIN_MM} mm of the page edge (at "
                    f"{xs[0] / px_mm:.1f}, {ys[0] / px_mm:.1f} mm from the top left)"))
    for t, kind, (x0, y0, x1, y1), glyph, rgb in masks:
        name = f"{type(t).__name__} {t.get_text()[:40]!r}"
        where = f"at {(x0 + x1) / 2 / px_mm:.0f}, {(y0 + y1) / 2 / px_mm:.0f} mm"
        gy, gx = np.nonzero(glyph)
        gx_abs, gy_abs = gx + x0, gy + y0
        if (gx_abs < m_txt).any() or (gx_abs >= Ww - m_txt).any() or (gy_abs < m_txt).any() or \
                (gy_abs >= Hh - m_txt).any():
            out.append(("error", "9 margin", name, f"text within {TEXT_MARGIN_MM} mm of the page edge ({where})"))
        if getattr(t, "_fs_allow_on_ink", None):
            continue
        box = ink[y0:y1, x0:x1]
        g1 = _dilate(glyph, 1)[: box.shape[0], : box.shape[1]]
        mode1, _ = _uniform(box[g1])
        # text ON a fill (a heat-map cell, a band, a key swatch) may come close to the fill's own edge: there only
        # the glyphs themselves (+1 px) must lie on one colour; text on the white page must keep 1 pt from all ink
        on_fill = mode1 != (255, 255, 255) or getattr(t, "_fs_in_cell", False)
        dil = g1 if on_fill else _dilate(glyph, r_ink)[: box.shape[0], : box.shape[1]]
        under = box[dil]
        mode, n_bad = _uniform(under)
        if n_bad > MIN_PIXELS:
            out.append(("error", "9 raster-ink", name, f"text touches or crosses non-text ink: {n_bad} px of other "
                        f"colours than {_hex(mode)} under its glyphs ({where})"))
        elif mode != (255, 255, 255):
            # text on a uniform fill: allowed when the contrast passes
            tc = P.to_hex(t.get_color())
            if not P.text_contrast_ok(tc, _hex(mode)):
                out.append(("error", "9 text-contrast", name, f"text {tc} on fill {_hex(mode)}: contrast "
                            f"{P.contrast(tc, _hex(mode)):.1f} : 1 (white text needs 4.2 : 1, dark text 3 : 1; "
                            f"use fs.text_on) ({where})"))
    # 9 raster-text: glyphs of two texts
    n = len(masks)
    boxes = np.array([m[2] for m in masks]) if n else np.zeros((0, 4))
    for i in range(n):
        ti, ki, (ax0, ay0, ax1, ay1), gi, _ = masks[i]
        cand = np.nonzero((boxes[i + 1:, 0] < ax1) & (boxes[i + 1:, 2] > ax0) & (boxes[i + 1:, 1] < ay1) &
                          (boxes[i + 1:, 3] > ay0))[0] + i + 1
        if not len(cand):
            continue
        di = _dilate(gi, r_txt)
        for j in cand:
            tj, kj, (bx0, by0, bx1, by1), gj, _ = masks[j]
            ix0, iy0, ix1, iy1 = max(ax0, bx0), max(ay0, by0), min(ax1, bx1), min(ay1, by1)
            if ix1 <= ix0 or iy1 <= iy0:
                continue
            a = di[iy0 - ay0:iy1 - ay0, ix0 - ax0:ix1 - ax0]
            b = gj[iy0 - by0:iy1 - by0, ix0 - bx0:ix1 - bx0]
            if (a & b).sum() > 0:
                out.append(("error", "9 raster-text", f"{type(ti).__name__} {ti.get_text()[:40]!r}",
                            f"glyphs touch or overlap text {tj.get_text()[:40]!r} (at {(ix0 + ix1) / 2 / px_mm:.0f}, "
                            f"{(iy0 + iy1) / 2 / px_mm:.0f} mm)"))
    return out


LINE_GAP_PX = 1             # glyph rows of two lines of ONE text closer than this (at 300 dpi, 0.24 pt) touch


def _lines_touch(t, r, text_draw, W, H):
    """(index of the upper line, gap in pt) if two consecutive lines of a multi-line, horizontal text touch: each
    line is drawn alone at its own baseline (from the text's layout) and the masks are compared. None otherwise.
    At line spacing 1.05 the line boxes of matplotlib ('lp' ascent + descent) are 5 % apart, i.e. about 0.4 pt at
    8 pt, so letters never touch; glyphs that reach below the 'p' descender (underscore, some brackets) can."""
    from matplotlib.text import Text as _T
    from matplotlib.transforms import IdentityTransform
    s = t.get_text()
    if "\n" not in s or (t.get_rotation() % 360) != 0:
        return None
    try:
        ext = t.get_window_extent(r)
        bb, info, _d = t._get_layout(r)
    except Exception:          # noqa: BLE001
        return None
    lines = []
    for line, _whd, (x, y) in info:
        if not line.strip():
            lines.append(None)
            continue
        tl = _T(ext.x0 + (x - bb.x0), ext.y0 + (y - bb.y0), line, transform=IdentityTransform(),
                fontproperties=t.get_fontproperties(), ha="left", va="baseline", color="#000000")
        tl.set_figure(t.get_figure(root=False))
        lb = tl.get_window_extent(r)
        x0, x1 = max(0, int(math.floor(lb.x0)) - 2), min(W, int(math.ceil(lb.x1)) + 2)
        y0, y1 = max(0, int(math.floor(H - lb.y1)) - 2), min(H, int(math.ceil(H - lb.y0)) + 2)
        if x1 <= x0 or y1 <= y0:
            lines.append(None)
            continue
        buf = np.asarray(r.buffer_rgba())
        text_draw(tl, r)
        m = buf[y0:y1, x0:x1, 3].copy() > 64
        buf[y0:y1, x0:x1, :] = 0
        lines.append(((x0, y0, x1, y1), m))
    for i in range(len(lines) - 1):
        a, b = lines[i], lines[i + 1]
        if a is None or b is None:
            continue
        (ax0, ay0, ax1, ay1), ma = a
        (bx0, by0, bx1, by1), mb = b
        ra = np.nonzero(ma.any(axis=1))[0]
        rb = np.nonzero(mb.any(axis=1))[0]
        if not len(ra) or not len(rb):
            continue
        # the vertical gap between the lowest ink row of line i and the highest of line i+1, where they overlap in x
        ca = np.zeros(W, bool)
        cb = np.zeros(W, bool)
        ca[ax0:ax1] = ma.any(axis=0)
        cb[bx0:bx1] = mb.any(axis=0)
        cols = np.nonzero(ca & cb)[0]
        if not len(cols):
            continue
        low_a = max(ay0 + np.nonzero(ma[:, c - ax0])[0].max() for c in cols if ma[:, c - ax0].any())
        top_b = min(by0 + np.nonzero(mb[:, c - bx0])[0].min() for c in cols if mb[:, c - bx0].any())
        gap = top_b - low_a - 1
        if gap < LINE_GAP_PX:
            return i, max(gap, 0) / (r.dpi / 72)
    return None


def allow_on_ink(text_artist, reason: str):
    """exempt one text from the raster ink test (e.g. a label deliberately set on a rule); the reason is recorded as a
    warning in <id>.lint.json. Use sparingly: the reviewer reads every exemption."""
    if not reason or not str(reason).strip():
        raise ValueError("allow_on_ink needs a reason")
    text_artist._fs_allow_on_ink = str(reason)
    return text_artist


# ============================================================================================ file level
def _run(cmd, timeout=180) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, capture_output=True, timeout=timeout)


def _gs_png(pdf: Path, out: Path, dpi: int, filter_text: bool) -> np.ndarray:
    from PIL import Image
    cmd = ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=png16m", f"-r{dpi}", "-dTextAlphaBits=4",
           "-dGraphicsAlphaBits=4"]
    if filter_text:
        cmd.append("-dFILTERTEXT")
    cmd += [f"-sOutputFile={out}", str(pdf)]
    p = _run(cmd)
    if p.returncode != 0 or not out.exists():
        raise RuntimeError(f"ghostscript failed on {pdf.name}: {p.stderr.decode(errors='replace')[:300]}")
    return np.asarray(Image.open(out).convert("RGB"))


def _words(pdf: Path) -> list[tuple[str, float, float, float, float]]:
    """(word, xmin, ymin, xmax, ymax) in pt, from pdftotext -bbox"""
    p = _run(["pdftotext", "-bbox", str(pdf), "-"])
    out = []
    for m in re.finditer(rb'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>',
                         p.stdout):
        out.append((m.group(5).decode(errors="replace"), *(float(m.group(i)) for i in range(1, 5))))
    return out


def check_pdf(pdf: Path, *, dpi: int = DPI, cache_dir: Path | None = None) -> list[str]:
    """Independent second line of the raster test on a saved PDF (validate check 13): words whose glyph pixels touch
    non-uniform non-text ink, text within 1 mm of the page edge, non-text ink within 0.5 mm. Returns messages."""
    pdf = Path(pdf)
    sha = hashlib.sha256(pdf.read_bytes()).hexdigest()
    cache = None
    if cache_dir is not None:
        cache = Path(cache_dir) / f"{pdf.stem}.raster.json"
        if cache.exists():
            try:
                rec = json.loads(cache.read_text())
                if rec.get("sha256") == sha and rec.get("dpi") == dpi:
                    return list(rec["messages"])
            except (ValueError, KeyError):
                pass
    with tempfile.TemporaryDirectory() as td:
        full = _gs_png(pdf, Path(td) / "full.png", dpi, False)
        bare = _gs_png(pdf, Path(td) / "bare.png", dpi, True)
    H, W = bare.shape[:2]
    px_pt = dpi / 72
    px_mm = dpi / 25.4
    textpix = np.abs(full.astype(np.int32) - bare.astype(np.int32)).max(axis=-1) > COLOUR_TOL
    msgs = []
    nonwhite = np.abs(bare.astype(np.int32) - 255).max(axis=-1) > COLOUR_TOL
    m_ink, m_txt = int(round(INK_MARGIN_MM * px_mm)), int(round(TEXT_MARGIN_MM * px_mm))
    edge = np.zeros_like(nonwhite)
    edge[:m_ink, :] = edge[-m_ink:, :] = True
    edge[:, :m_ink] = edge[:, -m_ink:] = True
    if (nonwhite & edge).sum() > MIN_PIXELS:
        msgs.append(f"non-text ink within {INK_MARGIN_MM} mm of the page edge")
    tedge = np.zeros_like(textpix)
    tedge[:m_txt, :] = tedge[-m_txt:, :] = True
    tedge[:, :m_txt] = tedge[:, -m_txt:] = True
    if (textpix & tedge).sum() > MIN_PIXELS:
        msgs.append(f"text within {TEXT_MARGIN_MM} mm of the page edge")
    r_ink = int(round(INK_DILATE_PT / 72 * dpi))
    r_file = int(round(FILE_DILATE_PT / 72 * dpi))
    for w, xa, ya, xb, yb in _words(pdf):
        x0, x1 = max(0, int(xa * px_pt) - r_ink - 1), min(W, int(math.ceil(xb * px_pt)) + r_ink + 1)
        y0, y1 = max(0, int(ya * px_pt) - r_ink - 1), min(H, int(math.ceil(yb * px_pt)) + r_ink + 1)
        if x1 <= x0 or y1 <= y0:
            continue
        g = textpix[y0:y1, x0:x1]
        if not g.any():
            continue
        box = bare[y0:y1, x0:x1]
        g1 = _dilate(g, 1)
        mode1, _ = _uniform(box[g1])
        # as in check_live: on a fill only the glyphs (+1 px) must lie on one colour; on white the file-level test
        # uses FILE_DILATE_PT (it cannot tell a cell frame from a data line, the live test can)
        dil = g1 if mode1 != (255, 255, 255) else _dilate(g, r_file)
        under = box[dil]
        mode, n_bad = _uniform(under)
        if n_bad > MIN_PIXELS:
            msgs.append(f"text {w!r} touches or crosses non-text ink ({n_bad} px; at {(x0 + x1) / 2 / px_mm:.0f}, "
                        f"{(y0 + y1) / 2 / px_mm:.0f} mm)")
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps({"sha256": sha, "dpi": dpi, "messages": msgs}, indent=1) + "\n")
    return msgs
