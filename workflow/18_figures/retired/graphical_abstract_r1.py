#!/usr/bin/env python3
"""GraphicalAbstract: the Fig 1A concept schematic alone, landscape, for the journals that ask for a graphical abstract
(FIGURE_PLAN section 2: Parasites & Vectors, landscape, about 920 x 300 px - NOT verified against the journal's own
guidelines; check before submission).

Drawn by the SAME function as Fig 1A (fig1_design.draw_concept) from the SAME specification table
(fig1_concept_spec), so the two cannot drift. 170 x 55 mm (the figstyle size closest to 3.07 : 1), no panel letter,
8-pt text, labelled "schematic, not data". Also writes GraphicalAbstract_920x300.png rendered from the same figure
(the 170-mm width at 920 px; the 298-px rendered height is padded with white to 300 px).
Output: figures/graphical_abstract/ (an extras.tsv product, not figures/final or figures/draft).

Inputs (figio): fig1_concept_spec.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from PIL import Image  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from fig1_design import draw_concept  # noqa: E402

PID = "GraphicalAbstract"
HEIGHT_MM = 55
PX = (920, 300)


def main():
    fs.use()
    spec = figio.load("fig1_concept_spec", keep_default_na=False)
    out = figio.REPO / "figures" / "graphical_abstract"
    fig, axes = fs.figure(fs.W2, HEIGHT_MM)
    draw_concept(axes[0], spec.copy())
    # the pixel version is rendered from the live figure before save() closes it
    out.mkdir(parents=True, exist_ok=True)
    dpi = PX[0] / fig.get_figwidth()
    tmp = out / f"{PID}_920.tmp.png"
    fig.savefig(tmp, format="png", dpi=dpi, metadata={"Software": None})
    fs.save(fig, PID, data=spec.assign(panel="A"), outdir=out, colour_scale=None, extra_product=True)
    im = Image.open(tmp).convert("RGB")
    if im.width != PX[0] or im.height > PX[1]:
        raise ValueError(f"pixel render is {im.size}, expected width {PX[0]} and height <= {PX[1]}")
    canvas = Image.new("RGB", PX, (255, 255, 255))
    canvas.paste(im, (0, (PX[1] - im.height) // 2))
    canvas.save(out / f"{PID}_920x300.png", optimize=True)
    tmp.unlink()
    figio.report_extra(PID, out)


if __name__ == "__main__":
    figio.main_guard(main, PID)
