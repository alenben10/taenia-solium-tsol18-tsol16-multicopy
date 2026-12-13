"""Small shared drawing and formatting helpers for Fig 6 (`gene_models`) and Fig 7 (`stage_tsol`).

Avoids editing shared module files (`gene_model_draw.py`, `stage_draw.py`, `figstyle/`).
"""
from __future__ import annotations

import re

from matplotlib.patches import PathPatch
from matplotlib.path import Path as MPath

import figstyle as fs
import gene_model_draw as gm

DASH_NOMODEL = (0, (3.5, 1.5, 1.0, 1.5))


def draw_styled_junctions(ax, js: list[gm.Junction], y_base: float, *,
                          styles: list[str] | None = None, sign: int = 1, label: bool = True):
    """Draw splice arcs / zero brackets with per-junction style ('curated', 'other', 'nomodel').

    - n == 0: dashed ink flat bracket (gm.DASH0, LW_CTX)
    - 'curated': solid 18K orange (LW_DATA)
    - 'other': solid ink (LW_CTX)
    - 'nomodel': dash-dot N500 (LW_CTX)
    """
    tr = gm.ytr(ax)
    out = []
    if styles is None:
        styles = ["other"] * len(js)
    for j, st in zip(js, styles):
        b = y_base + sign * gm.BASE_DY
        if j.n == 0:
            h = y_base + sign * j.height
            ax.plot([j.x0, j.x0, j.x1, j.x1], [b, h, h, b], transform=tr, color=fs.INK, linewidth=fs.LW_CTX,
                    linestyle=gm.DASH0, zorder=3, solid_joinstyle="miter", dash_joinstyle="miter")
        else:
            hgt = y_base + sign * j.height
            c = b + (hgt - b) * 1.33
            path = MPath([(j.x0, b), (j.x0, c), (j.x1, c), (j.x1, b)],
                         [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4])
            if st == "curated":
                col, lw, ls, zo = fs.ORANGE, fs.LW_DATA, "-", 3.4
            elif st == "nomodel":
                col, lw, ls, zo = fs.N500, fs.LW_CTX, DASH_NOMODEL, 3.0
            else:
                col, lw, ls, zo = fs.INK, fs.LW_CTX, "-", 3.2
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=col, linewidth=lw, linestyle=ls,
                                   transform=tr, zorder=zo))
        if not label:
            continue
        if sign > 0:
            ly, va = y_base + j.label_y, j.label_va
        else:
            ly = y_base - j.label_y
            va = {"bottom": "top", "top": "bottom", "center": "center"}[j.label_va]
        out.append(ax.text(j.label_x, ly, gm.label_text(j), transform=tr, ha=j.label_ha, va=va, zorder=4))
        if j.label_pos == "right":
            ax.plot([(j.x0 + j.x1) / 2, j.leader_end], [y_base + sign * j.height, ly], transform=tr,
                    color=fs.N500, linewidth=fs.LW_HAIR, zorder=2, solid_capstyle="butt")
    return out


_TSM_RE = re.compile(r"^TsM_00(\d{5})00$")


def short_tsm_id(gene_id: str) -> str:
    """Short distinguishing-digits label for a WBPS19 T. solium gene id ('TsM_000794200' -> '…07942')."""
    m = _TSM_RE.match(str(gene_id))
    if not m:
        raise ValueError(f"unexpected WBPS19 gene id format: {gene_id!r}")
    return f"\u2026{m.group(1)}"
