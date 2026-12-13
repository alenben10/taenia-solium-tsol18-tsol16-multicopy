"""Colours of `data/palette.tsv`, the three colour maps, tints, text-on-fill (module_spec.md section 4).

Every colour an artist may carry is in ALLOWED: the rows of palette.tsv, the 256 entries of each registered colour map
and every tint made with `tint()`. The lint compares colours exactly (after rounding to 8-bit RGB).
"""
from __future__ import annotations

import csv
import math

import numpy as np
from matplotlib.colors import ListedColormap, Normalize, TwoSlopeNorm, to_rgba

from . import _state

_TSV = _state.DATA / "palette.tsv"


def _read():
    with open(_TSV, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r["id"]: r for r in rows}


ROWS = _read()
PALETTE = {k: r["hex"].lower() for k, r in ROWS.items()}

INK = PALETTE["neutral.ink"]
N700 = PALETTE["neutral.n700"]
N500 = PALETTE["neutral.n500"]
N300 = PALETTE["neutral.n300"]
N200 = PALETTE["neutral.n200"]
N100 = PALETTE["neutral.n100"]
WHITE = PALETTE["neutral.white"]
NEUTRALS = (INK, N700, N500, N300, N200, N100, WHITE)

MASTER = {}
for _k in sorted((k for k in PALETTE if k.startswith("cat.")), key=lambda s: int(s.split(".")[1])):
    MASTER[_k.split(".")[2]] = PALETTE[_k]
BLUE, ORANGE, PLUM, TEAL, OLIVE, LAVENDER, BRICK = (MASTER[k] for k in
                                                    ("blue", "orange", "plum", "teal", "olive", "lavender", "brick"))
EVIDENCE_RAMP = [PALETTE[f"evidence.ev{i}"] for i in (4, 3, 2, 1)]     # strongest -> weakest
SEQ_ANCHORS = [PALETTE[f"seq_blue.{i}"] for i in range(10)]
DIV_ANCHORS = [PALETTE[f"div_blue_orange.{i}"] for i in range(11)]

_SHORT = {"ink": INK, "n700": N700, "n500": N500, "n300": N300, "n200": N200, "n100": N100, "white": WHITE, **MASTER}


def to_hex(c) -> str:
    """'#rrggbb' of any matplotlib colour (alpha ignored)."""
    r, g, b, _ = to_rgba(c)
    return "#%02x%02x%02x" % (round(r * 255), round(g * 255), round(b * 255))


def colour(key: str) -> str:
    """Any id of palette.tsv ("fam.18k", "neutral.n300", "seq_blue.3") or a short name (ink, n300, blue ...)."""
    if key in PALETTE:
        return PALETTE[key]
    if key in _SHORT:
        return _SHORT[key]
    raise KeyError(f"colour {key!r} is not in palette.tsv")


# ------------------------------------------------------------------------------------------------- OKLab
def _srgb_to_lin(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def _lin_to_srgb(c):
    c = np.clip(np.asarray(c, float), 0, 1)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def _to_oklab(rgb):
    r, g, b = _srgb_to_lin(rgb).T
    l_ = np.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b)
    m_ = np.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b)
    s_ = np.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b)
    return np.stack([0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
                     1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
                     0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_], axis=-1)


def _from_oklab(lab):
    L, a, b = np.asarray(lab, float).T
    l_ = (L + 0.3963377774 * a + 0.2158037573 * b) ** 3
    m_ = (L - 0.1055613458 * a - 0.0638541728 * b) ** 3
    s_ = (L - 0.0894841775 * a - 1.2914855480 * b) ** 3
    rgb = np.stack([4.0767416621 * l_ - 3.3077115913 * m_ + 0.2309699292 * s_,
                    -1.2684380046 * l_ + 2.6097574011 * m_ - 0.3413193965 * s_,
                    -0.0041960863 * l_ - 0.7034186147 * m_ + 1.7076147010 * s_], axis=-1)
    return _lin_to_srgb(rgb)


def _ramp(anchors, n=256):
    rgb = np.array([to_rgba(a)[:3] for a in anchors])
    lab = _to_oklab(rgb)
    pos = np.linspace(0, 1, len(anchors))
    t = np.linspace(0, 1, n)
    out = np.stack([np.interp(t, pos, lab[:, k]) for k in range(3)], axis=-1)
    rgb = _from_oklab(out)
    # snap to 8 bit so that every entry is an exact, listable colour
    rgb = np.round(rgb * 255) / 255
    rgb[0] = np.round(np.array(to_rgba(anchors[0])[:3]) * 255) / 255
    rgb[-1] = np.round(np.array(to_rgba(anchors[-1])[:3]) * 255) / 255
    return rgb


def _listed(rgb, name):
    cm = ListedColormap(rgb, name=name)
    return cm.with_extremes(bad=WHITE, under=cm(0.0), over=cm(1.0))


SEQ_BLUE = _listed(_ramp(SEQ_ANCHORS), "seq_blue")
DIV_BLUE_ORANGE = _listed(_ramp(DIV_ANCHORS), "div_blue_orange")
SEQ_GREY = _listed(_ramp([WHITE, INK]), "seq_grey")
CMAPS = {"seq_blue": SEQ_BLUE, "div_blue_orange": DIV_BLUE_ORANGE, "seq_grey": SEQ_GREY}

# ------------------------------------------------------------------------------------------- allowed set
ALLOWED: set[str] = set(PALETTE.values())
for _cm in CMAPS.values():
    ALLOWED.update(to_hex(c) for c in _cm(np.linspace(0, 1, _cm.N)))
CMAP_COLOURS = {name: {to_hex(c) for c in cm(np.linspace(0, 1, cm.N))} for name, cm in CMAPS.items()}

# hue of each categorical colour (for "at most six hues" and the scale check)
HUE_OF: dict[str, str] = {}
for _k, _h in PALETTE.items():
    p = _k.split(".")
    if p[0] == "cat":
        HUE_OF[_h] = p[2]
    elif p[0] == "tint25":
        HUE_OF[_h] = p[1]
TINTS: dict[str, tuple[str, float]] = {}


def tint(c: str, f: float = 0.25) -> str:
    """Opaque mix of `c` with white, the equivalent of opacity f on white; registered as allowed."""
    if not 0 < f < 1:
        raise ValueError("tint fraction must lie in (0, 1)")
    base = to_hex(c)
    if base not in ALLOWED:
        raise KeyError(f"tint of a colour that is not in the palette: {c!r}")
    r, g, b, _ = to_rgba(base)
    h = "#%02x%02x%02x" % tuple(round((1 - f * (1 - v)) * 255) for v in (r, g, b))
    ALLOWED.add(h)
    TINTS[h] = (base, f)
    if base in HUE_OF:
        HUE_OF.setdefault(h, HUE_OF[base])
    return h


def is_allowed(c) -> bool:
    return to_hex(c) in ALLOWED


def hue_of(c) -> str | None:
    """master hue name of a categorical colour or its tint; None for neutrals and map colours"""
    return HUE_OF.get(to_hex(c))


# ------------------------------------------------------------------------------------------------ text on
def _rel_lum(c):
    r, g, b = _srgb_to_lin(to_rgba(c)[:3])
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def _apca(txt, bg) -> float:
    """APCA 0.0.98G lightness contrast Lc (absolute value)."""
    def y(c):
        r, g, b = to_rgba(c)[:3]
        yy = 0.2126729 * r ** 2.4 + 0.7151522 * g ** 2.4 + 0.0721750 * b ** 2.4
        return yy + (0.022 - yy) ** 1.414 if yy < 0.022 else yy
    yt, yb = y(txt), y(bg)
    if yb > yt:
        s = (yb ** 0.56 - yt ** 0.57) * 1.14
    else:
        s = (yb ** 0.65 - yt ** 0.62) * 1.14
    if abs(s) < 0.1:
        return 0.0
    return abs(s - 0.027 if s > 0 else s + 0.027) * 100


WHITE_TEXT_MIN = 4.2       # WCAG contrast white text needs on a fill (A-003; STYLE_AMENDMENTS 6)
DARK_TEXT_MIN = 3.0        # ink / n700 text on a fill (ink reaches >= 4.0 wherever white falls below 4.2)


def contrast(a, b) -> float:
    """WCAG 2 contrast ratio of two colours (1 to 21)"""
    la, lb = sorted((_rel_lum(a), _rel_lum(b)))
    return (lb + 0.05) / (la + 0.05)


def text_on(fill) -> str:
    """WHITE or INK for text inside `fill`, by WCAG contrast: white only where contrast(white, fill) >= 4.2 (on
    seq_blue from anchor 5 upward; on blue, plum, olive, brick, n700, ink), ink everywhere else (orange, teal,
    lavender, n500 and lighter). The text_on_fill column of palette.tsv (APCA, anchor 4 white) is superseded
    (STYLE_AMENDMENTS 6); the palette file itself is the read-only copy of figures/style/palette.tsv."""
    return WHITE if contrast(WHITE, to_hex(fill)) >= WHITE_TEXT_MIN else INK


def text_contrast_ok(text_colour, fill) -> bool:
    """the lint's test for a text on a uniform fill: white needs >= 4.2 : 1, ink / n700 >= 3 : 1"""
    c = contrast(text_colour, fill)
    return c >= (WHITE_TEXT_MIN if to_hex(text_colour) == WHITE else DARK_TEXT_MIN)


# ------------------------------------------------------------------------------------------------- norms
def seq_norm(vmin: float, vmax: float) -> Normalize:
    if not vmax > vmin:
        raise ValueError("seq_norm needs vmax > vmin")
    return Normalize(vmin=vmin, vmax=vmax, clip=True)


def div_norm(limit: float, reference: float = 0.0) -> Normalize:
    """symmetric limits reference ± limit by construction"""
    if not limit > 0:
        raise ValueError("div_norm needs a positive limit")
    return TwoSlopeNorm(vcenter=reference, vmin=reference - limit, vmax=reference + limit)


def map_colour(cmap, norm: Normalize, value: float) -> str:
    """hex colour of `value` on one of the registered maps (always an allowed colour)"""
    cm = CMAPS[cmap] if isinstance(cmap, str) else cmap
    if cm.name not in CMAPS:
        raise KeyError(f"colour map {cm.name!r} is not one of {', '.join(CMAPS)}")
    v = float(norm(value))
    if math.isnan(v):
        return WHITE
    return to_hex(cm(min(max(v, 0.0), 1.0)))


def register_cmaps() -> None:
    import matplotlib
    for name, cm in CMAPS.items():
        if name in matplotlib.colormaps:
            matplotlib.colormaps.unregister(name)
        matplotlib.colormaps.register(cm, name=name)
