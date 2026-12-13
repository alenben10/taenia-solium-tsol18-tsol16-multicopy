"""Shared data logic and drawing of the gene-model figures (Fig 6 `gene_models`, Fig S20 `s_other_gene_structures`).

Not a figure script. Data come only through figio (the caller loads them).

Drawing convention: the module's ONE gene-model convention (STYLE_AMENDMENTS 11 and 33; `figstyle.tracks.GeneStructure`).
`GeneStructure` itself draws one contig on one kb axis with the model row as the arc baseline; these figures need contig
windows side by side on one bp scale (Fig 6B), an arc row per stage group above the models (Fig 6A, S20) and a
zero-read bracket under a rival model, which `GeneStructure` cannot place. This helper therefore REPRODUCES the
`GeneStructure` primitives exactly, taking every constant from the module:
  * model(style="supported")  exons filled in the FAMILY colour of the model's type (`figstyle.family_cell`);
    model(style="rival")      white exons with a 0.75-pt (LW_CTX) ink edge; CDS 3 mm high, UTR half height;
    introns 0.5-pt (LW_AXIS) ink with 0.35-pt chevrons (at most six, about one per 8 % of the axis width).
  * evidence is never the box fill (the evidence class is a separate mark: the tiles of Fig 6C).
  * splice arcs 0.75-pt ink, cubic curves with control points at 1.33 x the apex height, apex height by nesting level
    `GeneStructure.ARC_LEVEL_MM` = 3 / 6.2 / 9 mm (never more than 9 mm); count 1 pt above the apex.
  * a junction with 0 reads: a FLAT dashed bracket 1.5 mm high (dash 2/1.5 pt, 0.75 pt) with "0" 1 pt above it.
Two additions, both needed so that "a count never stands between two arcs" (STYLE_AMENDMENTS 11; A-044):
  * an arc rises one level above a nested arc or bracket whose label would touch it (still at most 9 mm);
  * the count of a nested inner arc that would touch the outer arc even at 9 mm (and a nested "0") is set beside the
    nearer foot of the outer arc with a 0.35-pt n500 leader to the inner apex (the art editor's fix of A-044); a "0" that an arc
    crosses moves to the left of its bracket.
Coordinates: x = data units of the axes (bp, or pseudo-bp for contig windows side by side), y = points measured from
the TOP of the axes (negative downward), so that every height is physical whatever the size of the axes.
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd
from matplotlib import rcParams
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.textpath import TextPath

import figstyle as fs
from figstyle import geometry as G
from figstyle import semantics as S
from figstyle.tracks import GeneStructure

MM_PT = 72 / 25.4
EXON_H = 3.0 * MM_PT                                        # GeneStructure.model: h = 3 mm (CDS), UTR h / 2
ARC_LEVELS_PT = tuple(h * MM_PT for h in GeneStructure.ARC_LEVEL_MM)     # 3 / 6.2 / 9 mm
ZERO_PT = 1.5 * MM_PT                                       # flat bracket of a zero-read junction
LABEL_DY = 1.0                                              # count 1 pt above the apex / bracket (as the module)
BASE_DY = 0.5                                               # arcs start 0.5 pt above their baseline (as the module)
DASH0 = (0, (2, 1.5))                                       # the module's dash of the zero bracket
CLEAR = 1.0                                                 # pt between a count and any other ink (raster lint)


# ============================================================================================== data helpers
def parse_ranges(s: str) -> list[tuple[int, int]]:
    """'1843-1894,2088-2393' -> [(1843, 1894), (2088, 2393)]"""
    out = []
    for part in str(s).replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        a, b = part.split("-")
        out.append((int(a), int(b)))
    return out


def gff_models(path, gene_ids) -> dict:
    """{gene_id: dict(contig, strand, exons=[(a, b)], cds=[(a, b)])} of WBPS19 transcripts (first transcript)"""
    want = set(gene_ids)
    out: dict = {}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "CDS"):
                continue
            m = re.search(r"Parent=transcript:([^;,]+)", f[8])
            if not m:
                continue
            tid = m.group(1)
            gid = re.sub(r"\.\d+$", "", tid)
            if gid not in want:
                continue
            d = out.setdefault(gid, dict(contig=f[0], strand=f[6], exons=[], cds=[], transcript=tid))
            if d["transcript"] != tid:
                continue
            (d["exons"] if f[2] == "exon" else d["cds"]).append((int(f[3]), int(f[4])))
    for d in out.values():
        d["exons"].sort()
        d["cds"].sort()
    missing = want - set(out)
    if missing:
        raise KeyError(f"genes not in the WBPS19 GFF3: {sorted(missing)}")
    return out


def curated_gff_cds(path, locus: str) -> dict:
    """CDS segments of a curated model (tsol_curated_gff), e.g. locus 'tsol_wbps_L050'"""
    cds, contig, strand = [], None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            if f"Parent={locus}.t1" not in f[8]:
                continue
            cds.append((int(f[3]), int(f[4])))
            contig, strand = f[0], f[6]
    if not cds:
        raise KeyError(f"curated model {locus} not in {path}")
    return dict(contig=contig, strand=strand, exons=sorted(cds), cds=sorted(cds))


def sam_model(path, query_substring: str) -> dict:
    """blocks of one spliced CDS alignment of a SAM file: exons from M/=/X runs (a D inside an exon extends it),
    introns from N; returns dict(contig, strand, exons, cds, query_nt)"""
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t")
            if query_substring not in f[0]:
                continue
            flag, contig, pos, cigar = int(f[1]), f[2], int(f[3]), f[5]
            if flag & 0x900:
                continue
            exons, cur, ref, qn = [], None, pos, 0
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                n = int(n)
                if op in "M=X":
                    cur = [ref, ref + n - 1] if cur is None else [cur[0], ref + n - 1]
                    ref += n
                    qn += n
                elif op == "D":
                    cur = [ref, ref + n - 1] if cur is None else [cur[0], ref + n - 1]
                    ref += n
                elif op == "N":
                    if cur is not None:
                        exons.append(tuple(cur))
                        cur = None
                    ref += n
                elif op == "I":
                    qn += n
            if cur is not None:
                exons.append(tuple(cur))
            strand = "-" if flag & 16 else "+"
            return dict(contig=contig, strand=strand, exons=exons, cds=list(exons), query_nt=qn)
    raise KeyError(f"{query_substring} not in {path}")


def introns_of(exons) -> list[tuple[int, int]]:
    ex = sorted(exons)
    return [(a[1] + 1, b[0] - 1) for a, b in zip(ex[:-1], ex[1:])]


def cds_length_aa(cds) -> int:
    """codons of the CDS minus the stop codon"""
    nt = sum(b - a + 1 for a, b in cds)
    return nt // 3 - 1


def depth_million_pairs(depth_value: str) -> int | None:
    """'first_10M_pairs' -> 10 (the read depth of a subsampled library, from the library table)"""
    m = re.match(r"first_(\d+)M_pairs$", str(depth_value))
    return int(m.group(1)) if m else None


def stage_junction_counts(jgw: pd.DataFrame, libs: pd.DataFrame, contigs) -> tuple[pd.DataFrame, pd.DataFrame]:
    """unique spliced fragments per (contig, intron, stage group): egg = the two full-depth egg BAMs, every other
    group = its subsampled libraries (the subsampled egg BAMs are subsets of the full ones and are left out).
    This is the library set of the gene-model team's `pooled_unique` (asserted by the callers).
    Returns (long table, libraries per stage group with their depth)."""
    ok = libs[libs.status.astype(str) == "ok"].copy()
    sub = ok.depth.map(depth_million_pairs).notna()
    use = ok[((ok.stage_group == "egg") & (ok.depth == "full_depth_existing_bam")) | ((ok.stage_group != "egg") & sub)]
    lib2stage = dict(zip(use.library, use.stage_group))
    j = jgw[jgw.contig.isin(set(contigs)) & jgw.library.isin(set(lib2stage))].copy()
    j["stage_group"] = j.library.map(lib2stage)
    long = (j.groupby(["contig", "intron_start", "intron_end", "stage_group"], as_index=False)
            .fragments_unique.sum())
    nlib = use.groupby("stage_group").agg(n_libraries=("library", "nunique"), depth=("depth", "first")).reset_index()
    nlib["full_depth"] = nlib.depth.eq("full_depth_existing_bam")
    nlib["depth_million_pairs"] = nlib.depth.map(depth_million_pairs)
    return long, nlib


def counts_for(long: pd.DataFrame, contig: str, a: int, b: int) -> dict:
    """{stage_group: unique fragments} of one intron (absent stage groups = 0)"""
    s = long[(long.contig == contig) & (long.intron_start == a) & (long.intron_end == b)]
    return dict(zip(s.stage_group, s.fragments_unique.astype(int)))


def library_max(jgw: pd.DataFrame, libs: pd.DataFrame, contig: str, a: int, b: int) -> int:
    """largest number of unique spliced fragments of one intron in one library of the pooled set"""
    long_libs = libs[libs.status.astype(str) == "ok"]
    s = jgw[(jgw.contig == contig) & (jgw.intron_start == a) & (jgw.intron_end == b)
            & jgw.library.isin(set(long_libs.library))]
    return int(s.fragments_unique.max()) if len(s) else 0


# ============================================================================================ coordinates
@dataclass
class Seg:
    key: str
    lo: int
    hi: int
    flip: bool = False
    off: float = 0.0

    @property
    def width(self):
        return self.hi - self.lo


class Segments:
    """contig windows side by side on one x axis (pseudo-bp, ONE common bp scale), separated by gaps (pseudo-bp);
    a flipped window runs from hi (left) to lo (right): minus-strand genes with the 5' end at the left"""

    def __init__(self, segs, gaps):
        self.s = {}
        pos = 0.0
        gaps = list(gaps) if isinstance(gaps, (list, tuple)) else [gaps] * max(0, len(segs) - 1)
        for i, sg in enumerate(segs):
            sg.off = pos
            self.s[sg.key] = sg
            pos += sg.width + (gaps[i] if i < len(gaps) else 0)
        self.total = pos

    def x(self, key, bp):
        sg = self.s[key]
        bp = np.asarray(bp, float)
        return sg.off + ((sg.hi - bp) if sg.flip else (bp - sg.lo))

    def span(self, key):
        sg = self.s[key]
        return sg.off, sg.off + sg.width


def ytr(ax, *, x_data: bool = True):
    """(x data or axes fraction, y in points from the TOP of the axes)"""
    return G.y_points_from_axes(ax, 1.0, x_data=x_data)


def pt_per_x(ax, width_pt: float) -> float:
    """points per data unit of x, for an axes `width_pt` wide"""
    lo, hi = ax.get_xlim()
    return width_pt / abs(hi - lo)


_FP = None


def text_width_pt(s: str) -> float:
    """advance width of an 8-pt label in the figure font (layout estimate; the raster lint checks the result)"""
    global _FP
    if _FP is None:
        _FP = FontProperties(family=rcParams["font.family"], size=fs.FS)
    if not s:
        return 0.0
    return float(TextPath((0, 0), s.replace(" ", " "), size=fs.FS, prop=_FP).get_extents().width) + 0.6


TEXT_H = 7.6      # pt: height of the box of an 8-pt one-line label set va="bottom" (descent + ascent)
DIGIT_TOP = 7.4   # pt above the bottom of that box where digits end


# ============================================================================================== primitives
def box(ax, x0, x1, y, h, *, style="supported", cls=None, zorder=3, clip_on=True):
    """one exon box centred on y (pt from top), height h (pt): 'supported' = FAMILY colour of `cls`, 'rival' = white
    with a 0.75-pt ink edge, 'ink' = evidence block of a transcript (EST / mRNA)"""
    tr = ytr(ax)
    x0, x1 = (x0, x1) if x0 <= x1 else (x1, x0)
    if style == "rival":
        r = Rectangle((x0, y - h / 2), x1 - x0, h, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_CTX,
                      transform=tr, zorder=zorder, clip_on=clip_on)
        ax.add_patch(r)
        return [r]
    if style == "supported":
        return fs.family_cell(ax, x0, y - h / 2, x1 - x0, h, cls, transform=tr, zorder=zorder, clip_on=clip_on)
    if style == "ink":
        r = Rectangle((x0, y - h / 2), x1 - x0, h, facecolor=fs.INK, edgecolor="none", linewidth=0, transform=tr,
                      zorder=zorder, clip_on=clip_on)
        ax.add_patch(r)
        return [r]
    raise ValueError(f"box style {style!r}")


def hline(ax, x0, x1, y, *, lw=None, colour=None, dashed=False, zorder=2):
    ax.plot([x0, x1], [y, y], transform=ytr(ax), color=colour or fs.INK, linewidth=lw or fs.LW_AXIS,
            linestyle=DASH0 if dashed else "-", solid_capstyle="butt", zorder=zorder)


def chevrons(ax, x0, x1, y, direction: int, *, xspan: float):
    """strand chevrons (0.35-pt ink) on an intron line as `GeneStructure` draws them: about one per 8 % of the axis
    width (at most six), each 0.6 % of the axis width; direction +1 = 5'->3' points right on the page"""
    lo, hi = (x0, x1) if x0 < x1 else (x1, x0)
    d = xspan * 0.006
    if hi - lo < 4 * d:
        return
    k = max(1, min(6, int((hi - lo) / xspan / 0.08)))
    tr = ytr(ax)
    for x in np.linspace(lo, hi, k + 2)[1:-1]:
        s = d * direction
        ax.plot([x - s, x + s, x - s], [y - 1.6, y, y + 1.6], transform=tr, color=fs.INK, linewidth=fs.LW_HAIR,
                zorder=3, solid_joinstyle="miter")


def model(ax, xs, exons, cds, y, *, style="supported", cls=None, direction=1, xspan=1.0, chevron=True,
          clip_on=True):
    """a gene model (GeneStructure.model convention): intron line 0.5 pt ink with chevrons, exons (CDS full height,
    UTR half height); style 'supported' (FAMILY colour of `cls`) or 'rival' (open, 0.75-pt ink). xs: bp -> x.
    Returns the x extent (lo, hi)."""
    if style not in ("supported", "rival"):
        raise ValueError("gene-model style: 'supported' or 'rival' (STYLE_AMENDMENTS 33)")
    ex = sorted(exons)
    xa = [float(xs(a)) for a, _ in ex]
    xb = [float(xs(b + 1)) for _, b in ex]
    lo, hi = min(xa + xb), max(xa + xb)
    hline(ax, lo, hi, y)
    if chevron:
        for (a1, b1), (a2, b2) in zip(ex[:-1], ex[1:]):
            chevrons(ax, float(xs(b1 + 1)), float(xs(a2)), y, direction, xspan=xspan)
    c0 = min(a for a, _ in cds) if cds else None
    c1 = max(b for _, b in cds) if cds else None
    for a, b in ex:
        parts = []
        if c0 is None:
            parts.append((a, b, EXON_H))
        else:
            ca, cb = max(a, c0), min(b, c1)
            if ca <= cb:
                parts.append((ca, cb, EXON_H))
            for ua, ub in ((a, min(b, c0 - 1)), (max(a, c1 + 1), b)):
                if ua <= ub:
                    parts.append((ua, ub, EXON_H / 2))
        for pa, pb, h in parts:
            box(ax, float(xs(pa)), float(xs(pb + 1)), y, h, style=style, cls=cls, clip_on=clip_on)
    return lo, hi


# ======================================================================================== junction layout
@dataclass
class Junction:
    """one junction of an arc row: x0 < x1 in data units, n unique spliced fragments, an optional key"""
    x0: float
    x1: float
    n: int
    key: object = None
    text: str | None = None      # label text (default: the count with a thousands separator)
    # filled by layout_junctions
    height: float = 0.0          # pt above the row baseline (apex of an arc; flat part of a bracket)
    level: int = -1              # arc level (0, 1, 2); -1 = zero bracket
    label_x: float = 0.0
    label_y: float = 0.0
    label_va: str = "bottom"
    label_ha: str = "center"
    label_pos: str = "apex"      # 'apex' | 'right' (beside the outer arc, leader) | 'left' (left of a bracket)
    outer: object = None         # the arc whose right foot a 'right' label stands beside


def label_text(j: Junction) -> str:
    return j.text if j.text is not None else fs.num(j.n)


def _curve_y(j: Junction, x: float) -> float:
    """height (pt above the base) of the arc of j at x (cubic with control points at 1.33 x the apex height)"""
    if not (j.x0 < x < j.x1):
        return 0.0
    f = (x - j.x0) / (j.x1 - j.x0)
    lo, hi = 0.0, 1.0
    for _ in range(40):                       # solve 3t^2 - 2t^3 = f
        t = (lo + hi) / 2
        if 3 * t * t - 2 * t ** 3 < f:
            lo = t
        else:
            hi = t
    t = (lo + hi) / 2
    return 3 * t * (1 - t) * 1.33 * j.height


def layout_junctions(js: list[Junction], x_per_pt: float) -> list[Junction]:
    """apex heights and label places of the junctions of ONE arc row (see the module docstring).
    Arcs: level = nesting level (0 = 3 mm), at least one above every nested non-zero arc (the module's rule), and
    raised (at most to 9 mm) until the count of every nested arc clears the curve by 1 pt; a nested count that clears
    no level, and a nested "0", is set beside the outer arc's right foot with a leader. Zero brackets: flat at
    1.5 mm; a "0" that another arc crosses moves left of its bracket."""
    def label_box(j):
        w = text_width_pt(label_text(j)) * x_per_pt
        if j.label_pos == "apex":
            return j.label_x - w / 2, j.label_x + w / 2, j.height + LABEL_DY, j.height + LABEL_DY + DIGIT_TOP
        return None

    order = sorted(range(len(js)), key=lambda i: js[i].x1 - js[i].x0)
    for i in order:
        j = js[i]
        j.label_x = (j.x0 + j.x1) / 2
        if j.n == 0:
            j.height, j.level = ZERO_PT + BASE_DY, -1
            continue
        inner = [js[k] for k in order if k != i and js[k].x0 >= j.x0 - 1e-9 and js[k].x1 <= j.x1 + 1e-9
                 and (js[k].x1 - js[k].x0) < (j.x1 - j.x0) and js[k].level >= -1 and js[k].height > 0]
        lev = max([k.level + 1 for k in inner if k.n > 0] + [0])
        lev0 = lev
        while True:
            j.level = min(lev, len(ARC_LEVELS_PT) - 1)
            j.height = ARC_LEVELS_PT[j.level] + BASE_DY
            clash = []
            for k in inner:
                bx = label_box(k)
                if bx is None:
                    continue
                xs_ = np.linspace(bx[0], bx[1], 9)
                if min(_curve_y(j, x) for x in xs_) < bx[3] + CLEAR:
                    clash.append(k)
            for k in [k for k in clash if k.n == 0]:   # a nested "0" goes beside the arc; the arc stays low
                k.label_pos, k.outer = "right", j
            clash = [k for k in clash if k.n != 0]
            if not clash:
                break
            if lev >= len(ARC_LEVELS_PT) - 1:
                for k in clash:                       # no level clears it: the count goes beside the outer arc
                    k.label_pos, k.outer = "right", j
                # ... and the arc goes back to the lowest level its nesting allows (QA editor: raising it bought
                # nothing, it only made the row tall)
                j.level = min(lev0, len(ARC_LEVELS_PT) - 1)
                j.height = ARC_LEVELS_PT[j.level] + BASE_DY
                break
            lev += 1
    # zero brackets crossed by an arc: "0" to the left of the bracket
    for j in js:
        if j.n != 0 or j.label_pos != "apex":
            continue
        bx = label_box(j)
        for k in js:
            if k is j or k.n == 0:
                continue
            if k.x1 < bx[0] or k.x0 > bx[1]:
                continue
            ys = [_curve_y(k, x) for x in np.linspace(max(bx[0], k.x0), min(bx[1], k.x1), 9)]
            if max(ys) > bx[2] - CLEAR and min(ys) < bx[3] + CLEAR:
                j.label_pos = "left"
                break
    for j in js:
        if j.label_pos == "apex":
            j.label_y, j.label_va, j.label_ha = j.height + LABEL_DY, "bottom", "center"
        elif j.label_pos == "right":           # beside the nearer foot of the outer arc
            o = j.outer
            near_left = (j.x0 + j.x1) / 2 - o.x0 < o.x1 - (j.x0 + j.x1) / 2
            if near_left:
                j.label_x, j.leader_end, j.label_ha = o.x0 - 2.5 * x_per_pt, o.x0 - 1.0 * x_per_pt, "right"
            else:
                j.label_x, j.leader_end, j.label_ha = o.x1 + 2.5 * x_per_pt, o.x1 + 1.0 * x_per_pt, "left"
            j.label_y, j.label_va = BASE_DY + max(j.height * 0.45, TEXT_H / 2), "center"
        else:                                  # left of the bracket's left leg, centred on its flat part
            j.label_x = j.x0 - 1.5 * x_per_pt
            j.label_y, j.label_va, j.label_ha = j.height / 2 + 0.2, "center", "right"
    return js


def draw_junctions(ax, js: list[Junction], y_base: float, *, sign: int = 1, label=True):
    """arcs and zero brackets of one row (layout_junctions first). y_base = row baseline (pt from the top);
    sign -1 draws the row downward (junctions hanging under a model). Returns the count texts."""
    tr = ytr(ax)
    out = []
    for j in js:
        b = y_base + sign * BASE_DY
        if j.n == 0:
            h = y_base + sign * j.height
            ax.plot([j.x0, j.x0, j.x1, j.x1], [b, h, h, b], transform=tr, color=fs.INK, linewidth=fs.LW_CTX,
                    linestyle=DASH0, zorder=3, solid_joinstyle="miter", dash_joinstyle="miter")
        else:
            hgt = y_base + sign * j.height
            c = b + (hgt - b) * 1.33
            path = MPath([(j.x0, b), (j.x0, c), (j.x1, c), (j.x1, b)],
                         [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=fs.INK, linewidth=fs.LW_CTX, transform=tr,
                                   zorder=3))
        if not label:
            continue
        if sign > 0:
            ly, va = y_base + j.label_y, j.label_va
        else:
            ly = y_base - j.label_y
            va = {"bottom": "top", "top": "bottom", "center": "center"}[j.label_va]
        out.append(ax.text(j.label_x, ly, label_text(j), transform=tr, ha=j.label_ha, va=va, zorder=4))
        if j.label_pos == "right":           # leader from the inner apex to the count
            ax.plot([(j.x0 + j.x1) / 2, j.leader_end], [y_base + sign * j.height, ly], transform=tr,
                    color=fs.N500, linewidth=fs.LW_HAIR, zorder=2, solid_capstyle="butt")
    return out


def row_top(js: list[Junction]) -> float:
    """pt above the baseline that the row's ink and counts need"""
    top = 0.0
    for j in js:
        top = max(top, j.height + (LABEL_DY + TEXT_H if j.label_pos == "apex" else 0.0))
    return top


def row_bottom(js: list[Junction]) -> float:
    """pt under the baseline that the row needs (nothing: no count is set under a row)"""
    return 0.0


# ================================================================================================ text etc
def text_pt(ax, x, y, s, *, x_data=True, ha="left", va="center", italic=False, bold=False, secondary=False,
            zorder=4, **kw):
    t = ax.text(x, y, s, transform=ytr(ax, x_data=x_data), ha=ha, va=va, zorder=zorder,
                color=fs.N700 if secondary else fs.INK, **kw)
    if italic:
        t.set_fontstyle("italic")
    if bold:
        t.set_fontweight("bold")
    return t


def bar_scale(ax, x0, length, y, label, *, ha="left"):
    """1-pt ink scale bar with its length above (a declared number), as GeneStructure.scale_bar"""
    tr = ytr(ax)
    ax.plot([x0, x0 + length], [y, y], transform=tr, color=fs.INK, linewidth=fs.LW_DATA, solid_capstyle="butt",
            zorder=3)
    return ax.text(x0 if ha == "left" else x0 + length, y + 2.0, label, transform=tr, ha=ha, va="bottom")


def connector(ax, x0, x1, y, *, zorder=2):
    """dashed n500 connector between the alignment blocks of one transcript on two contigs"""
    ax.plot([x0, x1], [y, y], transform=ytr(ax), color=fs.N500, linewidth=fs.LW_CTX, linestyle=(0, (3, 2)),
            zorder=zorder)


def bare_axes(ax):
    ax.set_yticks([])
    for sp in ("left", "right", "top", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.set_xticks([])
    ax.set_ylim(0, 1)


# ===================================================================================== shared by the figures
def type_class(named, nearest):
    """FAMILY class of a T. solium model (lead ruling L5): rule-based named type, else the tint of the nearest Taenia
    type, else 'OAF, unnamed'"""
    if named not in ("divergent_unnamed", "not_applicable_no_OAF_unit"):
        return S.family_of(named)
    near = S.family_of(nearest).key if isinstance(nearest, str) and nearest not in ("", "nan") else None
    return S.divergent(near) if near in ("18k", "16k", "45w", "tso31") else S.family_of("oaf")


def marker(ax, x, y, mk, *, filled=True, size=None, colour=None, zorder=5, transform=None):
    """a marker in (x data, y pt from the top) coordinates with figstyle's equal-ink size and edges (as fs.dots)"""
    colour = colour or fs.INK
    if filled:
        kw = dict(markerfacecolor=colour, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                  markersize=fs.shape_size(mk, size or fs.MS))
    else:
        kw = dict(markerfacecolor=fs.WHITE, markeredgecolor=colour, markeredgewidth=0.75,
                  markersize=fs.shape_size(mk, size or fs.MS_OPEN, False))
    return ax.plot([x], [y], linestyle="none", marker=mk, transform=transform or ytr(ax), zorder=zorder,
                   clip_on=False, **kw)[0]


def pooled_by_intron(long, contig):
    s = long[long.contig == contig].groupby(["intron_start", "intron_end"]).fragments_unique.sum()
    return {(int(a), int(b)): int(v) for (a, b), v in s.items()}


def intron_calls(mie, contig):
    """{(start, end): (pooled_unique, supported_by_rnaseq)} of every intron of the gene-model team's table on a contig
    (the same intron in several models carries one call)"""
    m = mie[mie.contig == contig]
    out = {}
    for r in m.itertuples():
        k = (int(r.intron_start), int(r.intron_end))
        v = (int(r.pooled_unique), str(r.supported_by_rnaseq).lower() == "true")
        if k in out:
            assert out[k] == v, (k, out[k], v)
        out[k] = v
    return out
