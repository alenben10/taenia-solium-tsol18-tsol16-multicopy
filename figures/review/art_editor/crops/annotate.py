#!/usr/bin/env python3
"""Annotated crops of the art-editor review. Reads the 300-dpi figure PNGs, writes PNGs beside this script only.
All coordinates are millimetres from the top-left corner of the figure page."""
import os
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
K = 300 / 25.4
RED = (208, 2, 27)


def font(size):
    for p in ("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
              "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf",
              "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"):
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def find(fig):
    for d in ("final", "draft", "graphical_abstract"):
        p = os.path.join(ROOT, d, fig + ".png")
        if os.path.exists(p):
            return p
    raise SystemExit("no " + fig)


def make(out, fig, crop, scale, notes, caption=None):
    """notes: list of (x0, y0, x1, y1, label) in mm; label is drawn above the box (below if no room)."""
    im = Image.open(find(fig)).convert("RGB")
    x0, y0, x1, y1 = crop
    c = im.crop(tuple(int(round(v * K)) for v in crop))
    if scale != 1:
        c = c.resize((int(c.width * scale), int(c.height * scale)), Image.LANCZOS)
    pad = 46 if caption else 0
    canvas = Image.new("RGB", (c.width, c.height + pad), "white")
    canvas.paste(c, (0, pad))
    d = ImageDraw.Draw(canvas)
    f = font(24)
    s = K * scale
    for (a, b, e, g, lab) in notes:
        bx = [(a - x0) * s, (b - y0) * s + pad, (e - x0) * s, (g - y0) * s + pad]
        d.rectangle(bx, outline=RED, width=4)
        tw = d.textlength(lab, font=f)
        tx = min(max(2, bx[0]), canvas.width - tw - 8)
        ty = bx[1] - 32 if bx[1] - 32 >= pad else bx[3] + 4
        d.rectangle([tx - 3, ty - 2, tx + tw + 5, ty + 28], fill="white", outline=RED, width=2)
        d.text((tx, ty), lab, fill=RED, font=f)
    if caption:
        d.text((6, 8), caption, fill=(26, 26, 26), font=font(26))
    canvas.save(os.path.join(HERE, out))
    print(out, canvas.size)


make("Fig1_C_rotated_heads.png", "Fig1", (100, 38, 170, 115), 2, [
    (127, 40, 169.5, 66.5, "A-017 heads touch (pitch 4.2 mm)"),
    (126, 66.8, 164, 71.2, "A-018 bracket label wedged in"),
    (103.5, 73.5, 108.5, 88, "A-001 triangles half size"),
    (153.5, 108, 169.5, 115, "A-020 axis title grey, over 'RNA-seq'"),
], "Fig 1C, 2x: rotated column heads and bracket label")
make("Fig1_B_rotated_heads.png", "Fig1", (30, 38, 100, 72), 2, [
    (33, 44, 82, 67, "A-019 nine heads at 3.9-mm pitch: descenders touch"),
], "Fig 1B, 2x")
make("Fig2_AB_annotations.png", "Fig2", (0, 0, 170, 56), 1, [
    (0, 4.2, 89, 11, "A-024 label stack under the panel letter"),
    (123.5, 0.3, 169.7, 9, "A-024 labels beside and above 'B', 0.7 mm from the edge"),
], "Fig 2A and 2B at final size (data area of A: 27 mm high, A-025)")
make("Fig2_D_loci.png", "Fig2", (0, 168, 170, 205), 1, [
    (141, 178.5, 156, 185, "A-026 family loci = hairlines; 18K (orange) not findable"),
    (64, 189.5, 69, 193, "A-027"),
    (18, 170, 169.8, 176.5, "A-008 heads are result sentences"),
], "Fig 2D at final size")
make("Fig3_A_label_collision.png", "Fig3", (100, 0, 170, 62), 2, [
    (158.5, 19.6, 170, 25, "A-030 trace through 'GA IIx'"),
], "Fig 3A, right end of the depth rows, 2x")
make("Fig3_B_junction_arcs.png", "Fig3", (0, 66, 170, 113), 1, [
    (54, 95.2, 80, 99.6, "A-031 label on the grey arc"),
    (89, 95.5, 121, 111, "A-031 leaders cross the arcs"),
    (131, 98, 169.8, 111.5, "A-031 labels against a fan of dotted lines"),
    (143.5, 80.5, 167, 85.5, "A-034 pale box, tick on the label"),
], "Fig 3, gene row and panel B at final size: seven numbers, no word says what they are")
make("Fig4_A_markers.png", "Fig4", (0, 0, 110, 80), 1.6, [
    (9.8, 39.3, 14.6, 43.6, "A-001"),
    (26.5, 55, 31, 59, "A-001"),
    (91.5, 58.5, 104, 67.5, "A-038 25 marks in 6 mm"),
], "Fig 4A, 1.6x: triangles against the other library marks")
make("Fig4_CD_rows_without_marker.png", "Fig4", (0, 82, 170, 180), 1, [
    (41, 104, 58, 109, "A-037 5/18: no marker"),
    (41, 126, 58, 153.5, "A-037 no marker, no key entry"),
    (70.5, 126, 84.5, 138.5, "A-037"),
], "Fig 4C and 4D at final size: fractions are drawn only for n >= 20, and the figure does not say so")
make("Fig5_A_arc_labels.png", "Fig5", (95, 0, 170, 30), 2, [
    (131, 12, 141, 21.5, "A-044 '440' between two arcs"),
    (100, 6, 160, 12, "A-045 largest mark = 'no read'"),
], "Fig 5A, 2x")
make("Fig5_B_layout.png", "Fig5", (0, 76, 170, 131), 1, [
    (1.5, 109, 11, 113.8, "1"),
    (1.5, 125, 11, 130, "2"),
    (100.5, 125, 111, 130, "3: whose?"),
    (115, 125, 127, 130, "4"),
    (115, 97.5, 134.5, 102, "A-043 head on a third baseline"),
    (116, 110, 168.5, 114.5, "A-011 navy = evidence; orange = type in A"),
], "Fig 5B at final size: four scale bars, three scales, three baselines")
make("Fig5_C_names.png", "Fig5", (0, 130, 110, 150), 2, [
    (27, 135, 74, 140.2, "A-046 four names, three crossing leaders"),
], "Fig 5C, 2x")
make("Fig6_A_inset.png", "Fig6", (0, 0, 170, 50), 1, [
    (117.5, 1, 169.8, 33, "A-049 unlettered second plot; point cut at 0; floating key"),
    (31, 10, 57, 35, "A-050 navy = evidence class, reads as 'OAF, unnamed'"),
], "Fig 6A at final size")
make("Fig6_C_colourbars.png", "Fig6", (0, 120, 170, 210), 1, [
    (152.5, 135, 169.8, 160, "A-047 bar 1"),
    (84, 172.5, 102.5, 190, "A-047 bar 2"),
    (89.5, 196.5, 108.5, 209.9, "A-047 bar 3, at the page edge"),
    (55, 164.3, 65, 168.5, "A-052"),
], "Fig 6C at final size: one quantity, three colour scales")
make("FigS9_rows.png", "FigS9", (0, 0, 85, 50), 2, [
    (0.5, 6, 30.5, 36.5, "A-069 row pitch 2.9 mm: labels touch"),
    (53, 6, 80, 36.5, "A-069 5-8 marks per row on top of each other"),
], "Fig S9, top left, 2x")
make("FigS10_B_key_on_data.png", "FigS10", (85, 0, 170, 62), 1.5, [
    (147, 16.5, 169.8, 26, "A-071 key markers among the data points"),
], "Fig S10B, 1.5x")
make("FigS10_D_overlaid.png", "FigS10", (85, 68, 170, 135), 1.5, [
    (163, 76, 169.8, 81, "A-072 overflow bin"),
    (118, 95, 152, 118, "A-072 five overlaid step lines"),
], "Fig S10D, 1.5x")
make("FigS14_vs_Fig5_models_S14.png", "FigS14", (0, 70, 170, 108), 1, [
    (1, 71.5, 82, 77.5, "A-083 WBPS19 filled"),
    (88, 96.5, 166, 106, "A-083 WBPS19 filled, curated open"),
], "Fig S14A: database model filled, curated model open ...")
make("FigS14_vs_Fig5_models_Fig5.png", "Fig5", (0, 54, 170, 72), 1, [
    (1, 56, 146, 69.5, "A-011 curated filled, WBPS19 and GenBank open"),
], "... Fig 5A: the reverse")
make("FigS15_B_key_on_axis.png", "FigS15", (98, 0, 170, 56), 1.5, [
    (120.5, 29.5, 140.5, 35.3, "A-085 key on the axis line"),
], "Fig S15B, 1.5x")
make("FigS18_cell_numerals.png", "FigS18", (60, 20, 170, 62), 2, [
    (70.5, 25.8, 129.6, 29.9, "A-003 white on mid blue, 2.5-3 : 1"),
], "Fig S18, 2x: white numerals switch on too early; heads read downward (A-091)")
make("FigS20_columns.png", "FigS20", (0, 0, 170, 60), 1, [
    (55, 30.5, 160, 36, "A-095 168 columns of 0.55 mm"),
    (68, 40, 79, 58, "A-095 OAF block: hatch"),
], "Fig S20, upper part at final size")
make("FigS5_overview.png", "FigS5", (0, 0, 170, 155), 0.5, [], "Fig S5 at half size: a list drawn as a comb (A-062)")
