#!/usr/bin/env python3
"""`unit_species`: the 18K unit across species (W2, FAMILY).

A  assembled loci matching the T. solium 18K unit and its flank across Taenia species (T. solium WBPS19,
   T. saginata, T. asiatica, T. multiceps other unit copies; the T. multiceps LG5 array is cross-referenced to B
   so it is drawn once), all on one kb scale, left-aligned, four glyph types, compact two-row key.
B  shared-axis block on T. multiceps LG5 (18.15-18.27 Mb): top track = assembled LG5 array drawn once (units,
   flank homologues, J segments, scaffold gaps, 18K-type gene models, arm 2 in light grey labelled 'arm 2 as
   assembled'); middle = equal-scale dot plot of T. solium contig_01408 (y, with annotated unit/flank schematic)
   against T. multiceps LG5 (x), with annotations in the margin outside the plotting area.
C  bottom track of the same shared-axis block: PacBio long reads spanning each assembled array junction in one
   alignment (mapping quality >= 20) as lollipops directly beneath each junction (zero as an open circle), sharing
   the single LG5 Mb x-axis with B.
D  PacBio reads by number of units on one read (unit hits filled, longest head-to-tail run open).
E  reads typed to each J sequence, with the short-read 25-mer copy counts of the two inner J sequences below.
F  reads spanning each tested interval in one alignment.
Data only through figio (read team tables of results/read_based); drawing through figstyle.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B fig3_18k_unit_species.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent      # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402
from matplotlib.patches import Polygon, Rectangle   # noqa: E402
from matplotlib.transforms import ScaledTranslation   # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402
from figstyle import geometry as G              # noqa: E402

FIG_KEY = "unit_species"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "unit_species"
S = fs.semantics
ORANGE = fs.FAMILY["18k"].colour
MM_PT = 72 / 25.4
GENOMES = ["tsol_wbps", "tsag", "tasi", "tmul"]          # canonical species order (consistency rules s.1)
UNIT_PROBE, FLANK_PROBE = "tsol_unit", "tsol_flank"
JOIN_BP, PAD_BP, ROW_GAP_BP = 15_000, 1_000, 4_000       # hits closer than JOIN_BP share a window; padding; gap in a row
SCALE_BP = 10_000
NOT_SUPPORTED = "assembled, not supported by reads"
ARM2 = "arm 2 as assembled"
ARCH_GENOME = {"T. saginata": "tsag", "T. asiatica": "tasi", "T. multiceps": "tmul"}
J_ALIGN_RE = re.compile(r"(T\. \w+) ([\w.]+):(\d+)-(\d+) \((\d+) bp\): (\d+) bp aligned to the T\. multiceps J at "
                        r"([\d.]+)")
SPAN_RE = re.compile(r"spanned by (\d+) reads \((\d+) at MAPQ >= 20\)")
INTERVAL_WORDS = {
    "J_left..X4..A1-1..A1-3": "outer J to units",
    "A1-4..A1-5..J_arm1..spacer 2 kb": "units to inner J and spacer",
    "whole arm 1 from X4 to J_arm1": "whole arm 1, end to end",
    "spacer unique part": "spacer, unique part",
    "J_arm2..A2-5..A2-3": "arm 2: J to units",
    "A2-3..A2-1": "arm 2: units",
    "right of gap 2": "beyond gap 2",
}
J_WORDS = {"J_left": "outer J",
           "J_arm1": "inner J as assembled",
           "J_arm2": "inner J, arm-2 sequence",
           "J_ambiguous": "J, not decided"}

# ------------------------------------------------------------------------------------------------- page layout (mm)
W_MM, H_MM = 170, 190
X0, X1 = 45.0, 168.0          # aligned data column for A, B (array + dot plot) and C (reads per junction)
ROW_A_MM = 5.6                # uniform pitch of the 5 rows of A (>= 3.6 mm lint minimum)
TOP_A = 6.0
KEY_A_H = 8.2                 # compact 2-row key (5 entries, ncol=3)
GAP_AB = 12.0                 # clean gutter (>= 8 mm) from bottom of A's key to top of B's array labels/letter
H_ARR = 8.5                   # top track of B: assembled T. multiceps LG5 array
GAP_ARR_B = 5.5               # margin above dot plot (holds unit-length/identity & line-style note)
GAP_BC = 5.0                  # tight shared-axis gap between dot plot (B) and reads per junction (C)
H_C = 22.0                    # bottom track (C): long reads per junction
GAP_C3 = 12.5                 # clean gutter (>= 8 mm) from C x-axis title to D/E/F headings/letters
D_LEFT, D_W = 13.5, 35.5
DATA3_H = 35.0


def place(ax, left, top, width, height):
    ax.set_position([left / W_MM, 1 - (top + height) / H_MM, width / W_MM, height / H_MM])


# =============================================================================================== panel A
def _kind(segment_type: str) -> str:
    t = str(segment_type).strip().lower()
    if t.startswith("partial unit"):
        return "partial"
    if t.startswith("unit"):
        return "unit"
    if t.startswith("flank homolog"):
        return "flank"
    if t.startswith("j ") or t == "j":
        return "J"
    if t == "gap":
        return "gap"
    if t.startswith("scaffold"):
        return "end"
    return "other"


def j_segments(arch: pd.DataFrame) -> dict:
    """assembled segments of T. saginata and T. asiatica that align to the T. multiceps J (test iv)"""
    t = arch[(arch.species == "comparison") & arch.segment_type.astype(str).str.startswith("(iv)")]
    out = {}
    for note in t.note.astype(str):
        for m in J_ALIGN_RE.finditer(note):
            sp, contig, a, b, _len, al, ident = m.groups()
            if int(al) > 0:
                out[(sp, contig, int(a), int(b))] = (int(al), float(ident))
    if not out:
        raise AssertionError("no J segment of another species in the architecture table (test iv)")
    return out


def elements_a(hits: pd.DataFrame, arch: pd.DataFrame) -> pd.DataFrame:
    """one row per assembled element across the four Taenia genomes"""
    jseg = j_segments(arch)
    el = []
    a = arch[arch.species.isin(ARCH_GENOME)].copy()
    a["genome"] = a.species.map(ARCH_GENOME)
    for r in a.itertuples():
        if pd.isna(r.start):
            continue
        k = _kind(r.segment_type)
        jj = jseg.get((r.species, str(r.contig), int(r.start), int(r.end)))
        j_note = ""
        if jj is not None:
            k = "J"
            j_note = f"aligned to the T. multiceps J over {jj[0]} bp at {jj[1]}"
        if k == "end":
            continue
        ev = str(r.evidence_level)
        support = ("not supported" if NOT_SUPPORTED in ev else "gap" if k == "gap" else
                   "long reads" if ev.startswith("long reads") else "assembly only")
        strand = str(r.orientation).strip()[:1] if str(r.orientation) not in ("nan", "") else ""
        el.append(dict(genome=r.genome, contig=str(r.contig), start=int(r.start), end=int(r.end), strand=strand,
                       kind=k, support=support, segment=r.segment_type, identity=r.identity_to_tsol,
                       unit_positions=r.unit_positions_covered, j_homology=j_note, source="architecture table"))
    covered = {}
    for e in el:
        key = (e["genome"], e["contig"])
        lo, hi = covered.get(key, (e["start"], e["end"]))
        covered[key] = (min(lo, e["start"]), max(hi, e["end"]))
    h = hits[hits.method.str.startswith("minimap2") & hits.probe.isin([UNIT_PROBE, FLANK_PROBE])]
    h = h.drop_duplicates(["genome", "probe", "contig", "t_start", "t_end", "strand"])
    for r in h[h.genome.isin(GENOMES)].itertuples():
        span = covered.get((r.genome, r.contig))
        if span and r.t_end >= span[0] - JOIN_BP and r.t_start <= span[1] + JOIN_BP:
            continue
        k = ("flank" if r.probe == FLANK_PROBE else
             "unit" if str(r.unit_class).startswith("unit-length") else "partial")
        el.append(dict(genome=r.genome, contig=r.contig, start=int(r.t_start), end=int(r.t_end), strand=r.strand,
                       kind=k, support="assembly only", segment=f"{r.probe} hit ({r.unit_class})",
                       identity=r.identity, unit_positions=f"{int(r.q_start)}-{int(r.q_end)}", j_homology="",
                       source="unit-probe hits"))
    E = pd.DataFrame(el)
    clen = hits.drop_duplicates("contig").set_index("contig").contig_length
    E["contig_length"] = E.contig.map(clen).astype(int)
    return E


def check_against_figure_data(E: pd.DataFrame, figdata: pd.DataFrame) -> str:
    """the T. multiceps segments of the architecture table equal the segment track of the team's figure data"""
    t = figdata[figdata.track == "tmul_feature"]
    m = E[(E.genome == "tmul") & (E.source == "architecture table")]
    n = 0
    for r in m.itertuples():
        hit = t[(t.tmul_start == r.start) & (t.tmul_end == r.end)]
        if hit.empty:
            raise AssertionError(f"T. multiceps segment {r.segment} {r.start}-{r.end} not in the figure-data track")
        rs = str(hit.read_support.iloc[0])
        if (r.support == "not supported") != rs.startswith(NOT_SUPPORTED):
            raise AssertionError(f"read support of {r.segment}: architecture {r.support} vs figure data {rs}")
        n += 1
    return f"{n} T. multiceps segments equal in the architecture table and the figure-data track"


def data_a(E: pd.DataFrame, loci: pd.DataFrame, lg5_w0: int):
    """windows around every unit-carrying cluster, packed into rows per assembly"""
    genes = loci[(loci.named_type_call.astype(str) == "18K") & loci.tag.isin(GENOMES)]
    windows = []
    for g in GENOMES:
        eg = E[E.genome == g]
        if not ((eg.kind == "unit") | (eg.kind == "partial")).any():
            raise ValueError(f"no unit for {g}")
        for contig in dict.fromkeys(eg.contig):
            cg = eg[eg.contig == contig].sort_values("start")
            cl = []
            for s_, e_ in zip(cg.start, cg.end):
                if cl and s_ - cl[-1][1] <= JOIN_BP:
                    cl[-1][1] = max(cl[-1][1], e_)
                else:
                    cl.append([s_, e_])
            clen = int(cg.contig_length.iloc[0])
            for s_, e_ in cl:
                inside = cg[(cg.end >= s_) & (cg.start <= e_)]
                if not inside.kind.isin(["unit", "partial"]).any():
                    continue
                arch_win = (inside.source == "architecture table").any() and g == "tmul"
                w0 = lg5_w0 if arch_win else max(1, int(s_) - PAD_BP)
                if arch_win and w0 > s_:
                    raise AssertionError("the To18 array starts left of the B/C window")
                windows.append(dict(genome=g, contig=contig, contig_length=clen, w0=w0,
                                    w1=min(clen, int(e_) + PAD_BP), order=len(windows), array=arch_win))
    W = pd.DataFrame(windows)
    cap = int((W.w1 - W.w0).max())
    lay = []
    for g in GENOMES:
        ws = W[W.genome == g].assign(L=lambda d: d.w1 - d.w0).sort_values("L", ascending=False)
        grows = []
        for w in ws.itertuples():
            for gr in grows:
                if not gr["array"] and not w.array and gr["used"] + ROW_GAP_BP + w.L <= cap:
                    gr["items"].append(w)
                    gr["used"] += ROW_GAP_BP + w.L
                    break
            else:
                grows.append(dict(items=[w], used=w.L, array=bool(w.array)))
        for gr in grows:
            lay.append((g, sorted(gr["items"], key=lambda w: w.order), gr["array"]))
    return lay, genes


def _arrow(ax, x0, x1, y, strand, h, face, *, edge=None, hatch=None, zorder=3, body=0.32, hl=0.55):
    hl = min(hl, (x1 - x0))
    if strand == "+":
        pts = [(x0, y - h * body), (x1 - hl, y - h * body), (x1 - hl, y - h / 2), (x1, y), (x1 - hl, y + h / 2),
               (x1 - hl, y + h * body), (x0, y + h * body)]
    elif strand == "-":
        pts = [(x1, y - h * body), (x0 + hl, y - h * body), (x0 + hl, y - h / 2), (x0, y), (x0 + hl, y + h / 2),
               (x0 + hl, y + h * body), (x1, y + h * body)]
    else:
        pts = [(x0, y - h * body), (x1, y - h * body), (x1, y + h * body), (x0, y + h * body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge or fs.INK, linewidth=fs.LW_HAIR,
                         hatch=hatch, zorder=zorder))


def _gap_mark(ax, x, y, *, transform=None, half_w=0.55, h_pt=7.0):
    """scaffold gap: two slanted strokes ('//') over a white break of the backbone"""
    tr = transform or ax.transData
    hb = 0.12 if transform is None else 1.5
    ax.add_patch(Rectangle((x - half_w, y - hb), 2 * half_w, 2 * hb, facecolor=fs.WHITE, edgecolor="none",
                           linewidth=0, transform=tr, zorder=2.1))
    ax.plot([x], [y], transform=tr, marker=r"$//$", markersize=h_pt, markerfacecolor=fs.INK, markeredgecolor=fs.INK,
            markeredgewidth=0, linestyle="none", zorder=5)


def _end_mark(ax, x, y):
    ax.plot([x], [y], marker="|", markersize=5.5, markeredgewidth=fs.LW_AXIS, color=fs.INK, linestyle="none", zorder=2)


def draw_a(ax, lay, E, genes, rows):
    """Species comparison on one shared kb scale, all rows left-aligned at x = 0.
    The T. multiceps LG5 array is NOT duplicated here (it is drawn once in the shared-axis block B);
    its row carries a pointer 'array on LG5 — see B'.
    """
    k = 1e3
    labels = []
    max_kb = 0.0
    for ri, (g, items, is_array) in enumerate(lay):
        if is_array:
            # Cross-reference only: LG5 array is drawn once at full resolution in the shared-axis block B
            ax.text(0.0, ri, "assembled array — see B", ha="left", va="center", color=fs.N700)
            labels.append(fs.species("tmul") + " LG5")
            continue
        x = 0.0
        n_cont = len({w.contig for w in items})
        for w in items:
            X = lambda p, _w=w, _x=x: _x + (float(p) - _w.w0) / k          # noqa: E731
            ax.plot([X(w.w0), X(w.w1)], [ri, ri], color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                    solid_capstyle="butt")
            for end, at in ((w.w0, 1), (w.w1, w.contig_length)):
                if end == at:
                    _end_mark(ax, X(end), ri)
                    rows.append(dict(panel="A", genome=g, element="contig end", contig=w.contig, start=int(end),
                                     end=int(end), contig_length=int(w.contig_length)))
            ew = E[(E.genome == g) & (E.contig == w.contig) & (E.end >= w.w0) & (E.start <= w.w1)]
            for r in ew.itertuples():
                x0, x1 = X(max(r.start, w.w0)), X(min(r.end, w.w1))
                if r.kind == "flank":
                    _arrow(ax, x0, x1, ri, r.strand, 0.28, fs.WHITE, edge=fs.N700, hatch="////", zorder=2.5,
                           body=0.5, hl=0.5)
                elif r.kind == "J":
                    ax.add_patch(Rectangle((x0, ri - 0.12), x1 - x0, 0.24, facecolor=fs.WHITE, edgecolor=fs.INK,
                                           linewidth=fs.LW_HAIR, hatch="....", zorder=2.5))
                elif r.kind in ("unit", "partial"):
                    face = fs.N300 if r.kind == "unit" else fs.WHITE
                    _arrow(ax, x0, x1, ri, r.strand, 0.44, face, edge=fs.INK, hl=0.5)
                rows.append(dict(panel="A", genome=g, element=r.kind, segment=r.segment, contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, read_support=r.support,
                                 identity=r.identity, unit_positions=r.unit_positions, j_homology=r.j_homology,
                                 source=r.source))
            gg = genes[(genes.tag == g) & (genes.contig == w.contig) & (genes.end >= w.w0) & (genes.start <= w.w1)]
            for r in gg.itertuples():
                ax.add_patch(Rectangle((X(r.start), ri - 0.09), (r.end - r.start) / k, 0.18, facecolor=ORANGE,
                                       edgecolor="none", linewidth=0, zorder=4))
                rows.append(dict(panel="A", genome=g, element="18K-type gene model", contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, locus=r.locus,
                                 read_support=""))
            rows.append(dict(panel="A", genome=g, element="window", contig=w.contig, start=int(w.w0), end=int(w.w1),
                             contig_length=int(w.contig_length), row=ri, x_offset_kb=x, padding_bp=PAD_BP))
            x = X(w.w1) + ROW_GAP_BP / k
            max_kb = max(max_kb, X(w.w1))
        if g == "tsol_wbps":
            lab = fs.species("tsol", bold=True) + " WBPS19"
        elif g == "tmul":
            lab = fs.species("tmul") + ", other unit copies"
        else:
            lab = fs.species(g) + (", one scaffold" if n_cont == 1 else f", {n_cont} scaffolds")
            rows.append(dict(panel="A", genome=g, element="scaffolds in the row", value=n_cont))
        labels.append(lab)
    return labels, len(lay), max_kb


def key_a():
    """Compact 2-row key covering the four glyph types (unit [complete/partial], flank homologue, J segment, 18K gene)"""
    def sw(**kw):
        return Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, **kw)
    return [sw(facecolor=fs.N300, edgecolor=fs.INK, label="complete unit (arrow: orientation)"),
            sw(facecolor=fs.WHITE, edgecolor=fs.INK, label="partial unit"),
            sw(facecolor=fs.WHITE, edgecolor=fs.N700, hatch="////",
               label="flank homologue"),
            sw(facecolor=fs.WHITE, edgecolor=fs.INK, hatch="....", label="J segment"),
            Rectangle((0, 0), 1, 1, facecolor=ORANGE, edgecolor="none", linewidth=0, label="18K-type gene model"),
            ]


# =============================================================================================== shared-axis B & C
def lg5_window(xfig: pd.DataFrame):
    """the read team's alignment window (whole 10 kb around every segment of its figure data)"""
    x = xfig[xfig.tmul_contig == "LG5"]
    w0 = int(np.floor(x.tmul_start.min() / 1e4) * 1e4)
    w1 = int(np.ceil(x.tmul_end.max() / 1e4) * 1e4)
    return x[x.track == "alignment"], x[x.track == "tmul_feature"], w0, w1


def mb_ticks(ax, w0, w1):
    t = np.arange(np.ceil(w0 / 2e4) * 2e4, w1 + 1, 2e4)
    ax.set_xticks((t - w0) / 1e3)
    ax.set_xticklabels([f"{v / 1e6:.2f}" for v in t])


def _arrow_pt(ax, x0, x1, tr, strand, *, face, edge, hatch=None, h_pt=6.4, body_frac=0.33, hl_kb=1.2, zorder=3):
    hh, body = h_pt / 2, h_pt * body_frac
    hl = min(hl_kb, x1 - x0)
    if strand == "+":
        pts = [(x0, -body), (x1 - hl, -body), (x1 - hl, -hh), (x1, 0), (x1 - hl, hh), (x1 - hl, body), (x0, body)]
    elif strand == "-":
        pts = [(x1, -body), (x0 + hl, -body), (x0 + hl, -hh), (x0, 0), (x0 + hl, hh), (x0 + hl, body), (x1, body)]
    else:
        pts = [(x0, -body), (x1, -body), (x1, body), (x0, body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge, linewidth=fs.LW_HAIR, hatch=hatch,
                         transform=tr, zorder=zorder))


def draw_lg5_array(ax, xfig, genes, rows, w0, w1):
    """Top track of the shared-axis block (B): the assembled T. multiceps LG5 array drawn ONCE on 18.15-18.27 Mb"""
    _, feats, _, _ = lg5_window(xfig)
    k = 1e3
    kbw = (w1 - w0) / k
    X = lambda p: (float(p) - w0) / k                       # noqa: E731
    ax.set_xlim(0, kbw)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    tr = G.y_points_from_axes(ax, 0.34)
    gaps = feats[feats.tmul_feature == "gap"].sort_values("tmul_start")
    cuts = [w0] + [v for r in gaps.itertuples() for v in (r.tmul_start, r.tmul_end)] + [w1]
    for a, b in zip(cuts[0::2], cuts[1::2]):
        ax.plot([X(a), X(b)], [0, 0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                solid_capstyle="butt")
    gap_xs = []
    for r in gaps.itertuples():
        xg = X((r.tmul_start + r.tmul_end) / 2)
        gap_xs.append(xg)
        _gap_mark(ax, xg, 0.0, transform=tr)
        rows.append(dict(panel="B", genome="tmul", element="gap", contig="LG5",
                         start=int(r.tmul_start), end=int(r.tmul_end)))
    unsupported = []
    for r in feats[feats.tmul_feature != "gap"].itertuples():
        name, a, b = str(r.tmul_feature), int(r.tmul_start), int(r.tmul_end)
        weak = str(r.read_support).startswith("assembled")
        if weak:
            unsupported.append((a, b))
        edge = fs.N500 if weak else fs.INK
        if re.search(r"\bunit\b", name):
            face = fs.N100 if weak else (fs.WHITE if name.startswith("partial") else fs.N300)
            _arrow_pt(ax, X(a), X(b), tr, r.strand, face=face, edge=edge, h_pt=6.8)
        elif name.startswith("flank homolog"):
            _arrow_pt(ax, X(a), X(b), tr, r.strand, face=fs.WHITE, edge=fs.N500 if weak else fs.N700,
                      hatch="////", h_pt=4.4, body_frac=0.5, zorder=2.5)
        elif name.startswith("J"):
            ax.add_patch(Rectangle((X(a), -2.0), X(b) - X(a), 4.0, facecolor=fs.N100 if weak else fs.WHITE,
                                   edgecolor=edge, linewidth=fs.LW_HAIR, hatch="....", transform=tr, zorder=2.5))
        rows.append(dict(panel="B", genome="tmul", element="assembly", segment=name, contig="LG5",
                         start=a, end=b, length_bp=b - a + 1, strand=r.strand, read_support=r.read_support))
    gg = genes[(genes.tag == "tmul") & (genes.contig == "LG5") & (genes.end >= w0) & (genes.start <= w1)]
    for r in gg.itertuples():
        weak = any(a_ <= r.start and r.end <= b_ for a_, b_ in unsupported)
        ax.add_patch(Rectangle((X(r.start), -1.3), (r.end - r.start) / k, 2.6, facecolor=ORANGE,
                               edgecolor="none", linewidth=0, transform=tr, zorder=4))
        rows.append(dict(panel="B", genome="tmul", element="18K-type gene model", contig="LG5",
                         start=int(r.start), end=int(r.end), strand=r.strand, locus=r.locus,
                         read_support="not supported" if weak else ""))
    # Clean single-baseline feature labels ABOVE the array
    sup = feats[feats.read_support.str.startswith("supported")]
    arm2 = feats[feats.read_support.str.startswith("assembled")]
    outer = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "-")].iloc[0]
    inner = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "+")].iloc[0]
    direct = sup[sup.tmul_feature.str.match(r"^(partial )?unit A")]
    lbls = [("flank homologue", outer.tmul_start, outer.tmul_end),
            ("direct units", direct.tmul_start.min(), direct.tmul_end.max()),
            ("flank homologue", inner.tmul_start, inner.tmul_end),
            (ARM2, arm2.tmul_start.min(), arm2.tmul_end.max())]
    for txt, a, b in lbls:
        ax.annotate(txt, (X((a + b) / 2), 0), xycoords=tr, xytext=(0, 5.5), textcoords="offset points",
                    ha="center", va="bottom", annotation_clip=False)
    # Row label on the left, right-aligned with Panel A's species labels
    lab = ax.annotate(fs.species("tmul") + " LG5\nassembled array", (0.0, 0.34), xycoords="axes fraction",
                      xytext=(-4.0, 0.0), textcoords="offset points", ha="right", va="center",
                      linespacing=1.05, annotation_clip=False)
    lab._fs_row_label = True
    fs.compact(ax, "track")
    return gap_xs


def draw_b(ax, xfig, feat, tsol_len, rows, len_tsol, len_tmul):
    """Middle track of the shared-axis block (B): equal-scale dot plot of T. solium contig_01408 vs LG5.
    All text annotations sit in the margins outside the plotting area (zero labels crossing diagonals), and
    the T. solium y-axis carries a labelled vertical mini-schematic of unit and flank.
    """
    al, feats, w0, w1 = lg5_window(xfig)
    matches = []
    for r in al.itertuples():
        ts, te, qs, qe = int(r.tmul_start), int(r.tmul_end), int(r.tsol_start), int(r.tsol_end)
        m = (ts - w0, qs, te - w0, qe, False) if r.strand == "+" else (ts - w0, qe, te - w0, qs, True)
        matches.append(m)
        rows.append(dict(panel="B", element="alignment", start=ts, end=te, q_start=qs, q_end=qe, strand=r.strand,
                         identity=r.identity, aln_columns=int(r.aln_columns), segment=r.tmul_feature,
                         read_support=r.read_support))
    unit = feat[feat.feature_type == "unit"].iloc[0]
    cds = feat[feat.feature_type == "CDS_exon"]
    flank = feat[feat.feature_type == "flank_segment"]
    # Draw dot plot at equal scales without the unexplained default grey strips (array is directly above in ax_arr;
    # T. solium unit/flank is drawn below as an explicit labelled vertical mini-schematic beside the y-axis)
    fs.dot_plot(ax, matches, x_label="", y_label="", x_features=(), y_features=(),
                x_len_bp=w1 - w0, y_len_bp=tsol_len)
    # Hide x-tick labels (shared Mb x-axis is drawn once below panel C); keep matching subtle ticks
    mb_ticks(ax, w0, w1)
    ax.tick_params(axis="x", labelbottom=False)
    ax.set_yticks([0, 5, 10, 15])
    # Annotated vertical mini-schematic of T. solium contig_01408 left of the y-axis tick labels
    # Geometry (points left of y-spine): ticks 0..16 pt, gap 3 pt, schematic bar 19..25 pt (2.1 mm wide),
    # 1-word labels ('unit', 'flank') right-aligned at -27.5 pt, rotated axis title at -58 pt
    try_ = G.x_points_from_axes(ax, 0.0)
    bar_x0, bar_w = -25.0, 6.0   # 6.0 pt = 2.12 mm wide
    u0, u1 = (int(unit.start1) - 1) / 1e3, int(unit.end) / 1e3
    f0, f1 = (int(flank.start1.min()) - 1) / 1e3, int(flank.end.max()) / 1e3
    ax.add_patch(Rectangle((bar_x0, u0), bar_w, u1 - u0, facecolor=fs.N300, edgecolor=fs.INK,
                           linewidth=fs.LW_HAIR, transform=try_, zorder=4, clip_on=False))
    for r in cds.itertuples():
        e0, e1 = (int(r.start1) - 1) / 1e3, int(r.end) / 1e3
        ax.add_patch(Rectangle((bar_x0 + 0.6, e0), bar_w - 1.2, max(e1 - e0, 0.25), facecolor=ORANGE,
                               edgecolor="none", linewidth=0, transform=try_, zorder=5, clip_on=False))
    ax.add_patch(Rectangle((bar_x0, f0), bar_w, f1 - f0, facecolor=fs.WHITE, edgecolor=fs.N700,
                           linewidth=fs.LW_HAIR, hatch="////", transform=try_, zorder=4, clip_on=False))
    t_u = ax.text(bar_x0 - 2.5, (u0 + u1) / 2, "unit", transform=try_, ha="right", va="center",
                  color=fs.N700, clip_on=False)
    t_f = ax.text(bar_x0 - 2.5, (f0 + f1) / 2, "flank", transform=try_, ha="right", va="center",
                  color=fs.N700, clip_on=False)
    fs.category_label(t_u)
    fs.category_label(t_f)
    ax.set_ylabel(fs.species("tsol", bold=True) + "\ncontig_01408 (kb)", labelpad=38.0)
    rows.append(dict(panel="B", element="y schematic: unit", q_start=int(unit.start1), q_end=int(unit.end)))
    rows.append(dict(panel="B", element="y schematic: flank", q_start=int(flank.start1.min()), q_end=int(flank.end.max())))
    for r in cds.itertuples():
        rows.append(dict(panel="B", element="y schematic: TSOL18 exon", q_start=int(r.start1), q_end=int(r.end)))
    # Vertical scaffold-gap guide lines across the dot plot (labelled 'gap' in empty top margin beside each line)
    ylen = tsol_len / 1e3
    for r in feats[feats.tmul_feature == "gap"].itertuples():
        xg = (r.tmul_start - w0) / 1e3
        ax.axvline(xg, color=fs.N500, linewidth=fs.LW_AXIS, zorder=1.5)
        ax.annotate("gap", (xg, ylen), xytext=(2.5, -1.5), textcoords="offset points", ha="left", va="top",
                    color=fs.N700)
    # Unit lengths & full-length identity (S-041) placed in the TOP MARGIN outside the plotting area (zero overlap)
    sup = al.read_support.str.startswith("supported")
    full = al[(al.tsol_part == "unit") & sup & (al.strand == "+") & (al.tsol_end == int(unit.end))
              & (al.aln_columns >= 0.99 * (int(unit.end) - al.tsol_start + 1))]
    full = full[full.tsol_start == full.tsol_start.min()]
    # HANDOVER: identity key r2read_xsp_unit_identity_minimap2 has status 'text' in r2_key_numbers.tsv (not printable);
    # the value printed is the identity of the read-supported full-length unit alignments of the figure-data table
    ident = float(full.identity.median())
    rows += [dict(panel="B", element="T. solium unit length (bp)", value=len_tsol),
             dict(panel="B", element="T. multiceps unit length (bp)", value=len_tmul),
             dict(panel="B", element="identity of the T. solium unit to read-supported complete T. multiceps "
                                     "units (median of full-length alignments)", value=ident,
                  n=len(full), q_start=int(full.tsol_start.min()), q_end=int(unit.end))]
    fig = ax.get_figure(root=True)
    tr_top = ax.transAxes + ScaledTranslation(0, 3.0 / 72, fig.dpi_scale_trans)
    ax.text(0.0, 1.0, f"unit {fs.num(len_tsol)} against {fs.num(len_tmul)} bp, {fs.text.pct(ident)} identity",
            transform=tr_top, ha="left", va="bottom", color=fs.INK)
    ax.text(1.0, 1.0, "solid: direct, dashed: inverted", transform=tr_top, ha="right", va="bottom", color=fs.N700)
    fs.compact(ax, "track")
    return w0, w1


def draw_c(ax, xfig, arch, rows, w0, w1):
    """Bottom track (C) of the shared-axis block: PacBio long reads spanning each assembled junction (MAPQ >= 20)
    as lollipops placed directly under that junction (zero drawn as an open circle on the baseline).
    """
    _, feats, _, _ = lg5_window(xfig)
    tm = arch[(arch.species == "T. multiceps") & (arch.contig == "LG5")].sort_values("segment_order")
    k = 1e3
    kbw = (w1 - w0) / k
    X = lambda p: (float(p) - w0) / k                       # noqa: E731
    ax.set_xlim(0, kbw)
    # Matching vertical scaffold-gap lines
    for r in feats[feats.tmul_feature == "gap"].itertuples():
        xg = X((r.tmul_start + r.tmul_end) / 2)
        ax.axvline(xg, color=fs.N500, linewidth=fs.LW_AXIS, zorder=1.5)
    # Collect junctions and draw lollipops at exact LG5 coordinates
    juncs = []
    for r in tm.itertuples():
        m = SPAN_RE.search(str(r.note))
        if m is None or not (w0 < r.start < w1):
            continue
        juncs.append((int(r.start), int(m.group(1)), int(m.group(2)), str(r.segment_type), str(r.evidence_level)))
        rows.append(dict(panel="C", element="reads spanning the junction to the previous segment",
                         segment=str(r.segment_type), start=int(r.start), reads=int(m.group(1)),
                         reads_mapq20=int(m.group(2)), read_support=str(r.evidence_level)))
    juncs.sort()
    ymax = 90.0
    for x_bp, _n_all, n20, _seg, ev in juncs:
        xj = X(x_bp)
        if n20 == 0:
            fs.dots(ax, [xj], [0.0], filled=False, size=fs.MS, clip_on=False, zorder=5)
        else:
            ax.plot([xj, xj], [0.0, float(n20)], color=fs.N500, linewidth=fs.LW_DATA,
                    solid_capstyle="butt", zorder=2)
            fs.dots(ax, [xj], [float(n20)], filled=True, size=fs.MS_DENSE)
    ax.set_ylim(0, ymax)
    ax.set_yticks([0, 40, 80])
    ax.set_ylabel("Long reads\nper junction")
    mb_ticks(ax, w0, w1)
    ax.set_xlabel("Position on " + fs.species("tmul") + " LG5 (Mb)")
    fs.compact(ax, "track")


# =============================================================================================== panels D, E, F
def data_counts(upr: pd.DataFrame, keys: pd.DataFrame, gap_edges: pd.DataFrame, recon: pd.DataFrame) -> pd.DataFrame:
    kv = keys.set_index("key")["value"]
    rows = []
    hits = upr.n_unit_hits.value_counts().sort_index()
    h2t = upr.max_head_to_tail_units.value_counts().sort_index()
    for name, s in (("units_per_read_distribution", hits), ("max_head_to_tail_distribution", h2t)):
        want = dict(tuple(map(int, x.split(":"))) for x in str(kv[name]).split(";"))
        if want != {int(k): int(v) for k, v in s.items()}:
            raise AssertionError(f"{name}: summary {want} != per-read table {dict(s)}")
    if int(float(kv["max_head_to_tail_units_one_read"])) != int(h2t.index.max()):
        raise AssertionError("longest head-to-tail run: summary key and per-read table differ")
    for n in sorted(set(hits.index) | set(h2t.index)):
        rows.append(dict(panel="D", element="units per read", units=int(n), measure="unit hits on the read",
                         reads=int(hits.get(n, 0)), reads_total=len(upr)))
        rows.append(dict(panel="D", element="units per read", units=int(n), measure="longest head-to-tail run",
                         reads=int(h2t.get(n, 0)), reads_total=len(upr)))
    # HANDOVER: J-sequence 25-mer copies have no named key; read from r2_tmul_array_reconciliation.tsv (S-016)
    kq = {}
    for j in ("J_arm1", "J_arm2"):
        row = recon[recon.quantity.astype(str).str.startswith(f"{j}: its own")]
        if len(row) != 1:
            raise AssertionError(f"reconciliation table: no single row for the 25-mers of {j}")
        m = re.match(r"\s*([\d.]+)\s*\(n = (\d+)\)", str(row.estimate.iloc[0]))
        kq[j] = (m.group(1), int(m.group(2)))
    for j, words in J_WORDS.items():
        k = f"jtype_reads_{j}"
        d = str(keys.set_index("key").loc[k, "definition"])
        m = re.search(r"molecules (\d+)", d)
        km = kq.get(j)
        rows.append(dict(panel="E", element="reads typed to a J sequence", segment=j, label=words,
                         reads=int(float(kv[k])), molecules=int(m.group(1)) if m else np.nan,
                         kmer25_copies=float(km[0]) if km else np.nan,
                         kmer25_copies_text=km[0] if km else "",
                         kmer25_n=km[1] if km else np.nan))
    for k, v in kv.items():
        if not str(k).startswith("reads_spanning:"):
            continue
        name = str(k).split(":", 1)[1]
        m = re.search(r"^(.*) \((\d+)-(\d+)\)\s*$", name)
        rows.append(dict(panel="F", element="reads spanning an interval in one alignment", segment=m.group(1),
                         label=INTERVAL_WORDS[m.group(1)], start=int(m.group(2)), end=int(m.group(3)),
                         reads=int(float(v))))
    ge = gap_edges[gap_edges.read == "SUMMARY"].copy()
    ge["gap"] = ge.edge.str.extract(r"gap(\d)_")[0].astype(int)
    for gnum, g in ge.groupby("gap"):
        rows.append(dict(panel="F", element="reads spanning an interval in one alignment", segment=f"gap {gnum} edges",
                         label=f"gap {gnum}, either edge", start=int(g.position.min()), end=int(g.position.max()),
                         reads=int(g.reads_spanning_edge_by_one_alignment.astype(int).max()),
                         reads_spanning_left_edge=int(g[g.edge.str.contains("left")]
                                                      .reads_spanning_edge_by_one_alignment.iloc[0]),
                         reads_spanning_right_edge=int(g[g.edge.str.contains("right")]
                                                       .reads_spanning_edge_by_one_alignment.iloc[0])))
    return pd.DataFrame(rows)


def draw_d(ax, bc: pd.DataFrame):
    u = bc[bc.panel == "D"]
    for meas, dx, filled in (("unit hits on the read", -0.13, True), ("longest head-to-tail run", 0.13, False)):
        s = u[u.measure == meas]
        fs.dots(ax, s.units + dx, s.reads, filled=filled)
    ax.set_yscale("log")
    ax.set_ylim(1, 1000)
    fs.text.plain_log_axis(ax.yaxis)
    ax.set_xticks(sorted(u.units.unique()))
    ax.set_xlim(u.units.min() - 0.5, u.units.max() + 0.5)
    ax.set_xlabel("Units on one read")
    ax.set_ylabel(f"Reads ({fs.n_label(int(u.reads_total.iloc[0]))})")
    ax.tick_params(axis="x", length=0)
    s1 = u[(u.units == u.units.min())]
    yr = float(s1[s1.measure == "longest head-to-tail run"].reads.iloc[0])
    x1 = float(u.units.min())
    s2 = u[(u.units == x1 + 1) & (u.measure == "unit hits on the read")]
    fs.direct_label(ax, x1 + 0.13, yr, "longest head-to-tail run", dx_pt=5)
    fs.direct_label(ax, x1 + 1 - 0.13, float(s2.reads.iloc[0]), "unit hits on the read", dx_pt=5)


def draw_list(ax, sub: pd.DataFrame, *, xpad=1.45):
    """lollipops, one row per item at the pitch of the axes; value printed right of the dot"""
    for i, r in enumerate(sub.itertuples()):
        if r.reads == 0:
            fs.dots(ax, [0], [i], filled=False, clip_on=False)
        else:
            ax.plot([0, r.reads], [i, i], color=fs.N300, linewidth=fs.LW_EMPH, solid_capstyle="butt", zorder=2)
            fs.dots(ax, [r.reads], [i])
        ax.annotate(fs.num(r.reads), (r.reads, i), xytext=(5, 0), textcoords="offset points", ha="left",
                    va="center")
    ax.set_ylim(len(sub) - 0.5, -0.5)
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels(sub.label.tolist())
    ax.tick_params(axis="y", length=0, pad=4)
    ax.spines["left"].set_visible(False)
    vmax = float(sub.reads.max())
    step = 10 ** np.floor(np.log10(vmax))
    ticks = np.arange(0, vmax + 1e-9, step)
    ax.set_xlim(0, vmax * xpad)
    ax.set_xticks(ticks)
    ax.spines["bottom"].set_bounds(0, float(ticks[-1]))
    ax.set_xlabel("Reads")


# =============================================================================================== main
def main():
    figio.require_report("reads_locus")
    fs.use()
    hits = figio.load("xsp18k_unit_hits")
    summ = figio.load("xsp18k_unit_summary")
    arch = figio.load("xsp18k_architecture", comment="#")
    xfig = figio.load("xsp18k_locus_figure_data", comment="#")
    recon = figio.load("tmul_array_reconciliation", comment="#")
    feat = figio.load("tsol18_locus_features")
    loci = figio.load("family_loci_membership")
    upr = figio.load("tmul_pacbio_units_per_read")
    keys = figio.load("key_numbers_tmul_pacbio")
    gap_edges = figio.load("tmul_pacbio_gap_edges")
    out = figio.outdir()

    rows = []
    E = elements_a(hits, arch)
    msg = check_against_figure_data(E, xfig)
    figio.note(msg)
    print(msg, file=sys.stderr)
    _, _, w0, w1 = lg5_window(xfig)
    lay, genes = data_a(E, loci, w0)
    tsol_len = int(hits[(hits.genome == "tsol_wbps") & (hits.probe == UNIT_PROBE)].contig_length.iloc[0])
    unit_f = feat[feat.feature_type == "unit"].iloc[0]
    len_tsol = int(unit_f.end) - int(unit_f.start1) + 1
    tu = xfig[(xfig.track == "tmul_feature") & xfig.tmul_feature.astype(str).str.match(r"^unit A1-")
              & xfig.read_support.astype(str).str.startswith("supported")]
    len_tmul = int(np.median(tu.tmul_end - tu.tmul_start + 1))
    for key, v in (("r2read_tsol18_unit_length_bp", len_tsol), ("r2read_xsp_unit_length_tmul_bp", len_tmul)):
        if int(str(fs.numbers.lookup(key, record=False)).replace(",", "")) != v:
            raise AssertionError(f"unit length: key {key} and the plotted data differ")
    bc = data_counts(upr, keys, gap_edges, recon)

    fig, _ = fs.figure(fs.W2, H_MM, rows=0)
    fig.set_layout_engine("none")
    kbw = (w1 - w0) / 1e3
    mmkb = (X1 - X0) / kbw

    # ---- A: species comparison (same kb scale, all rows left-aligned at x = 0, LG5 cross-referenced to B)
    ax_a = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    labels, n, max_kb = draw_a(ax_a, lay, E, genes, rows)
    hA = n * ROW_A_MM
    place(ax_a, X0, TOP_A, X1 - X0, hA)
    xmax_a = float(np.ceil(max_kb / 2.0) * 2.0) + 2.0        # clean shared scale (~56 kb)
    ax_a.set_xlim(0, xmax_a)
    ax_a.set_ylim(n - 0.5, -0.5)
    ax_a.set_yticks(range(n))
    ax_a.set_yticklabels(labels)
    ax_a.tick_params(axis="y", length=0, pad=3)
    ax_a.set_xticks([])
    for s_ in ax_a.spines.values():
        s_.set_visible(False)
    fs.declare_number(SCALE_BP / 1e3, source="scale bar of panel A (a drawing constant)")
    ysb = 0.0
    ax_a.plot([xmax_a - SCALE_BP / 1e3, xmax_a], [ysb, ysb], color=fs.INK, linewidth=fs.LW_DATA,
              solid_capstyle="butt", clip_on=False)
    ax_a.text(xmax_a - SCALE_BP / 1e3 - 0.8, ysb, f"{fs.num(SCALE_BP / 1e3)} kb", ha="right", va="center")
    fs.compact(ax_a, "schematic")
    # Compact 2-row key below A
    top_key = TOP_A + hA + 0.8
    sf_rows = fig.subfigures(3, 1, height_ratios=[top_key, KEY_A_H, H_MM - top_key - KEY_A_H], hspace=0,
                             facecolor="none")
    fs.legend(sf_rows[1], key_a(), where="lower center", ncol=3)

    # ---- B (top track: assembled LG5 array; middle track: dot plot) & C (bottom track: long reads per junction)
    # All three share ONE exact x-axis (18.15-18.27 Mb on T. multiceps LG5)
    top_arr = top_key + KEY_A_H + GAP_AB
    ax_arr = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    place(ax_arr, X0, top_arr, X1 - X0, H_ARR)
    draw_lg5_array(ax_arr, xfig, genes, rows, w0, w1)

    hB = (tsol_len / 1e3) * mmkb
    top_b = top_arr + H_ARR + GAP_ARR_B
    ax_b = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    draw_b(ax_b, xfig, feat, tsol_len, rows, len_tsol, len_tmul)
    place(ax_b, X0, top_b, X1 - X0, hB)
    fs.subpanel(ax_b, of=ax_arr)

    top_c = top_b + hB + GAP_BC
    ax_c = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    draw_c(ax_c, xfig, arch, rows, w0, w1)
    place(ax_c, X0, top_c, X1 - X0, H_C)
    fs.small_panel(ax_c, shares_axis_with=ax_arr)

    # Verify numerically that ax_arr, ax_b and ax_c share the exact same x-box and x-limits
    fig.canvas.draw()
    for other in (ax_b, ax_c):
        p0, p1 = ax_arr.get_position(), other.get_position()
        if abs(p0.x0 - p1.x0) > 1e-9 or abs(p0.width - p1.width) > 1e-9:
            raise AssertionError(f"shared LG5 block x-box mismatch: {p0} vs {p1}")
        if any(abs(a - b) > 1e-9 for a, b in zip(ax_arr.get_xlim(), other.get_xlim())):
            raise AssertionError(f"shared LG5 block xlim mismatch: {ax_arr.get_xlim()} vs {other.get_xlim()}")
        for x_chk in (30.0, 80.0):
            x0_px = ax_arr.transData.transform((x_chk, 0.0))[0]
            x1_px = other.transData.transform((x_chk, 0.0))[0]
            if abs(x0_px - x1_px) > 1e-6:
                raise AssertionError(f"shared LG5 block pixel mismatch at {x_chk} kb: {x0_px} vs {x1_px}")

    # ---- D, E, F (bottom row, aligned grid)
    top3 = top_c + H_C + 10.0 + GAP_C3
    ax_d = fig.add_axes([0.1, 0.1, 0.3, 0.1])
    draw_d(ax_d, bc)
    place(ax_d, D_LEFT, top3, D_W, DATA3_H)

    ax_e = fig.add_axes([0.1, 0.1, 0.2, 0.1])
    ej = bc[bc.panel == "E"].reset_index(drop=True)
    draw_list(ax_e, ej)

    ax_f = fig.add_axes([0.1, 0.1, 0.2, 0.1])
    fl = bc[bc.panel == "F"].reset_index(drop=True)
    draw_list(ax_f, fl)

    fig.canvas.draw()
    r_ = fig.canvas.get_renderer()

    def lab_w(ax):
        return max(t.get_window_extent(r_).width for t in ax.get_yticklabels()) / fig.dpi * 25.4
    le, lf = lab_w(ax_e) + 2.0, lab_w(ax_f) + 2.0
    gde, gef = 8.4, 8.6
    free = (W_MM - 2.0) - (D_LEFT + D_W) - gde - le - gef - lf
    we = wf = free / 2
    xe = D_LEFT + D_W + gde + le
    pitch3 = DATA3_H / len(fl)
    place(ax_e, xe, top3, we, pitch3 * len(ej))
    xf = xe + we + gef + lf
    place(ax_f, xf, top3, wf, DATA3_H)

    # Compact short-read 25-mer note below Panel E (values not otherwise shown in E)
    e_a1 = ej[ej.segment == "J_arm1"].iloc[0]
    e_a2 = ej[ej.segment == "J_arm2"].iloc[0]
    tr_enote = ax_e.transAxes + ScaledTranslation(-le / 25.4, -34.0 / 72, fig.dpi_scale_trans)
    ax_e.text(0.0, 0.0, "Short-read 25-mers (copies)", transform=tr_enote, ha="left", va="top",
              color=fs.N700, clip_on=False)
    ax_e.text(0.0, 0.0, f"inner J as assembled: {e_a1.kmer25_copies_text}",
              transform=tr_enote + ScaledTranslation(0, -10.5 / 72, fig.dpi_scale_trans),
              ha="left", va="top", color=fs.N700, clip_on=False)
    ax_e.text(0.0, 0.0, f"inner J, arm-2 sequence: {e_a2.kmer25_copies_text}",
              transform=tr_enote + ScaledTranslation(0, -21.0 / 72, fig.dpi_scale_trans),
              ha="left", va="top", color=fs.N700, clip_on=False)

    print(f"row 3: label E {le:.1f}, F {lf:.1f}, data widths {we:.1f} mm; F pitch {DATA3_H / len(fl):.2f} mm",
          file=sys.stderr)
    for ax_, head in ((ax_d, "Units per long read"), (ax_e, "Reads typed to each J sequence"),
                      (ax_f, "Reads spanning in one alignment")):
        ax_.text(1, 1, head, transform=ax_.transAxes + ScaledTranslation(0, 3 / 72, fig.dpi_scale_trans),
                 ha="right", va="bottom", fontweight="bold")

    letters = fs.panel_letters([ax_a, ax_arr, ax_c, ax_d, ax_e, ax_f])
    x_left = min(t.get_position()[0] for t in letters[:4])
    for t in letters[:4]:
        t.set_x(x_left)

    # Checks of acceptance geometry
    wd, hd = fs.axes_size_mm(ax_d)
    wb, hb = fs.axes_size_mm(ax_b)
    sx, sy = wb / kbw, hb / (tsol_len / 1e3)
    print(f"{FIG_ID}: D data {wd:.1f} x {hd:.1f} mm; B {wb:.1f} x {hb:.1f} mm, x {sx:.4f} / y {sy:.4f} mm per kb; "
          f"content ends at {top3 + DATA3_H + 10:.1f} mm of {H_MM}", file=sys.stderr)
    if min(wd, hd) < 35 - 0.05 or abs(sx - sy) > 1e-3 or DATA3_H / len(fl) < 3.8:
        raise AssertionError("acceptance geometry not met (D >= 35 x 35 mm, B equal scales, F rows >= 3.8 mm)")

    other = summ[~summ.genome.isin(GENOMES + ["tsol_mex", "tsol_hua", "tsol_pun"])][
        ["genome", "species", "unit_hits_minimap2", "unit_length_hits"]]
    other = other.assign(panel="A", element="genome without an assembled unit (not drawn)")
    rc = recon[recon.section.astype(str).str.startswith("c")].assign(panel="-", element="reconciled array statement "
                                                                                        "(cited, not drawn)")
    plotted = pd.concat([pd.DataFrame(rows), bc, other, rc], ignore_index=True)
    plotted.insert(0, "figure", FIG)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
