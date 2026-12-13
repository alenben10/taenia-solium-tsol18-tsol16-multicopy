#!/usr/bin/env python3
"""`unit_species`: the 18K unit across species (W2, FAMILY).

A  every assembled locus that carries the T. solium 18K unit, one row each (T. solium WBPS19 as the reference row,
   T. saginata, T. asiatica, T. multiceps LG5 = the To18 array as assembled, T. multiceps other unit copies): units
   with orientation, partial units, flank homologues, J segments, 18K-type gene models, scaffold gaps, contig ends;
   the assembled second arm of the T. multiceps array in light grey ('assembled, not supported by reads'). Assembled
   loci, not copy numbers. The LG5 row is drawn in the coordinates and at the scale of B and C.
B  dot plot of T. solium contig_01408 (y) against T. multiceps LG5 18.15-18.27 Mb (x), equal scales; forward ink,
   inverted n500 dashed; feature strips 0.8 mm outside the axes; the two unit lengths and the identity over the full
   unit printed in the panel.
C  the T. multiceps array as assembled (same x axis as B) with PacBio reads spanning each junction in one alignment
   (mapping quality >= 20; the any-quality values are in the data table only), reads typed to each J sequence and the
   short-read 25-mer copies of the two inner J sequences.
D  PacBio reads by number of units on one read (unit hits filled, longest head-to-tail run open).
E  reads typed to each J sequence.  F  reads spanning each tested interval in one alignment.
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
from matplotlib.lines import Line2D             # noqa: E402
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
ARM2 = "arm 2 as assembled"                              # label on the figure (light pass); the rest is legend text      # the read team's words (r2_xspecies_reconcile_thyd_headlines s.2)
ARCH_GENOME = {"T. saginata": "tsag", "T. asiatica": "tasi", "T. multiceps": "tmul"}
J_ALIGN_RE = re.compile(r"(T\. \w+) ([\w.]+):(\d+)-(\d+) \((\d+) bp\): (\d+) bp aligned to the T\. multiceps J at "
                        r"([\d.]+)")
SPAN_RE = re.compile(r"spanned by (\d+) reads \((\d+) at MAPQ >= 20\)")
# words for the read team's tested intervals (keys 'reads_spanning:<name> (start-end)' of r2_tmul_pacbio_array_summary)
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
W_MM, H_MM = 170, 185
X0, X1 = 45.0, 168.4          # data columns of A, B and C (A's LG5 row, B and C share one LG5 scale)
ROW_A_MM = 6.0                # pitch of the rows of A
TOP_A = 6.0
KEY_A_H = 10.6
GAP_AB = 6.5
GAP_BC = 7.5                  # light pass: >= 8-mm gutters between panels
GAP_C3 = 9.0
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
    return "other"                                           # linker, sequence without T. solium homology


def j_segments(arch: pd.DataFrame) -> dict:
    """the read team's test (iv) 'J segment between unit end and flank': assembled segments of T. saginata and
    T. asiatica that align to the T. multiceps J (aligned bp > 0); {(species, contig, start, end): (aligned, identity)}"""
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
    """one row per drawn element: the architecture table where it describes an assembly (segment types, orientation,
    read support; J segments of T. saginata / T. asiatica from test iv), the unit-probe hits of r2_xsp_18K_unit_hits
    for every other contig with a unit hit (T. solium WBPS19; T. multiceps copies outside the To18 array)"""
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
            continue                                         # described by the architecture table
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
    """windows around every unit-carrying cluster, packed into rows per assembly; the T. multiceps LG5 array window
    starts at the start of the B/C window so that the row stands in B/C coordinates"""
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
    for g in GENOMES:          # pack windows of one assembly into rows (first fit, largest first)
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


def _arrow(ax, x0, x1, y, strand, h, face, *, edge=None, hatch=None, zorder=3, body=0.32):
    hl = min(0.9, (x1 - x0))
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


def _gap_mark(ax, x, y, *, transform=None, half_w=0.9, h_pt=7.0):
    """scaffold gap: two slanted strokes (the key's '//' glyph) over a white break of the backbone; half_w in x data
    units (kb)"""
    tr = transform or ax.transData
    hb = 0.08 if transform is None else 1.0
    ax.add_patch(Rectangle((x - half_w, y - hb), 2 * half_w, 2 * hb, facecolor=fs.WHITE, edgecolor="none",
                           linewidth=0, transform=tr, zorder=2.2))
    ax.plot([x], [y], transform=tr, marker=r"$//$", markersize=h_pt, markerfacecolor=fs.INK, markeredgecolor=fs.INK,
            markeredgewidth=0, linestyle="none", zorder=2.3)


def _end_mark(ax, x, y):
    ax.plot([x], [y], marker="|", markersize=6, markeredgewidth=fs.LW_AXIS, color=fs.INK, linestyle="none", zorder=2)


def draw_a(ax, lay, E, genes, rows, lg5_w0):
    k = 1e3
    labels = []
    for ri, (g, items, is_array) in enumerate(lay):
        x = (items[0].w0 - lg5_w0) / k if is_array else 0.0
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
            unsupported = []
            for r in ew.itertuples():
                x0, x1 = X(max(r.start, w.w0)), X(min(r.end, w.w1))
                weak = r.support == "not supported"
                if weak:
                    unsupported.append((r.start, r.end))
                if r.kind == "flank":
                    _arrow(ax, x0, x1, ri, r.strand, 0.26, fs.WHITE, edge=fs.N500 if weak else fs.N700,
                           hatch="////", zorder=2.5, body=0.5)
                elif r.kind == "J":
                    ax.add_patch(Rectangle((x0, ri - 0.11), x1 - x0, 0.22, facecolor=fs.N100 if weak else fs.WHITE,
                                           edgecolor=fs.N500 if weak else fs.INK, linewidth=fs.LW_HAIR, hatch="....",
                                           zorder=2.5))
                elif r.kind in ("unit", "partial"):
                    face = fs.N100 if weak else (fs.N300 if r.kind == "unit" else fs.WHITE)
                    _arrow(ax, x0, x1, ri, r.strand, 0.42, face, edge=fs.N500 if weak else fs.INK)
                elif r.kind == "gap":
                    _gap_mark(ax, (x0 + x1) / 2, ri)
                rows.append(dict(panel="A", genome=g, element=r.kind, segment=r.segment, contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, read_support=r.support,
                                 identity=r.identity, unit_positions=r.unit_positions, j_homology=r.j_homology,
                                 source=r.source))
            gg = genes[(genes.tag == g) & (genes.contig == w.contig) & (genes.end >= w.w0) & (genes.start <= w.w1)]
            for r in gg.itertuples():
                weak = any(a_ <= r.start and r.end <= b_ for a_, b_ in unsupported)
                ax.add_patch(Rectangle((X(r.start), ri - 0.085), (r.end - r.start) / k, 0.17, facecolor=ORANGE,
                                       edgecolor="none", linewidth=0, zorder=4))
                rows.append(dict(panel="A", genome=g, element="18K-type gene model", contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, locus=r.locus,
                                 read_support="not supported" if weak else ""))
            rows.append(dict(panel="A", genome=g, element="window", contig=w.contig, start=int(w.w0), end=int(w.w1),
                             contig_length=int(w.contig_length), row=ri, x_offset_kb=x, padding_bp=PAD_BP))
            if unsupported:   # the assembled second arm: labelled directly above the row (read team's words)
                a_ = X(min(a for a, _ in unsupported))
                b_ = X(max(b for _, b in unsupported))
                t_ = ax.text((a_ + b_) / 2, ri - 0.5, ARM2, ha="center", va="center")   # 'not supported': legend
                rows.append(dict(panel="A", genome=g, element="label: " + NOT_SUPPORTED, contig=w.contig,
                                 start=int(min(a for a, _ in unsupported)), end=int(max(b for _, b in unsupported))))
            x = X(w.w1) + ROW_GAP_BP / k
        if g == "tsol_wbps":
            lab = fs.species("tsol", bold=True) + " WBPS19"
        elif g == "tmul":
            lab = fs.species("tmul") + (" LG5" if is_array else ", other unit copies")
        else:
            lab = fs.species(g) + (", one scaffold" if n_cont == 1 else f", {n_cont} scaffolds")
            rows.append(dict(panel="A", genome=g, element="scaffolds in the row", value=n_cont))
        labels.append(lab)
    n = len(lay)
    return labels, n


def key_a():
    def sw(**kw):
        return Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, **kw)
    return [sw(facecolor=fs.N300, edgecolor=fs.INK, label="complete unit (arrow: orientation)"),
            sw(facecolor=fs.WHITE, edgecolor=fs.INK, label="partial unit"),
            sw(facecolor=fs.WHITE, edgecolor=fs.N700, hatch="////",
               label="homologue of the " + fs.species("tsol", bold=True) + " flank"),
            sw(facecolor=fs.WHITE, edgecolor=fs.INK, hatch="....", label="J segment"),
            Line2D([], [], marker=r"$//$", markersize=7, markerfacecolor=fs.INK, markeredgecolor=fs.INK,
                   markeredgewidth=0, linestyle="none", label="scaffold gap"),
            Line2D([], [], marker="|", markersize=6, markeredgewidth=fs.LW_AXIS, color=fs.INK, linestyle="none",
                   label="end of contig or scaffold"),
            Rectangle((0, 0), 1, 1, facecolor=ORANGE, edgecolor="none", linewidth=0, label="18K-type gene model"),
            ]


# =============================================================================================== panels B, C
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


def draw_b(ax, xfig, feat, tsol_len, rows, len_tsol, len_tmul):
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
    is_unit = feats.tmul_feature.str.contains(r"\bunit\b")
    units_f = feats[is_unit]
    flank_f = feats[feats.tmul_feature.str.startswith("flank homolog")]
    weak_units = units_f.read_support.str.startswith("assembled")
    xf = [(int(r.tmul_start) - w0, int(r.tmul_end) - w0, "unit") for r in units_f[~weak_units].itertuples()]
    xf += [(int(r.tmul_start) - w0, int(r.tmul_end) - w0, "flank") for r in flank_f.itertuples()]
    yf = [(int(unit.start1) - 1, int(unit.end), "unit"), (int(flank.start1.min()) - 1, int(flank.end.max()), "flank")]
    yf += [(int(r.start1) - 1, int(r.end), "18k") for r in cds.itertuples()]
    fs.dot_plot(ax, matches, x_label="", y_label=fs.species("tsol", bold=True) + "\ncontig_01408 (kb)",
                x_features=xf, y_features=yf, x_len_bp=w1 - w0, y_len_bp=tsol_len)
    # arm 2 as assembled: its unit strip in the colours of 'assembled, not supported by reads' (key of A)
    h = 0.8 * MM_PT
    off = 2.5 + 1.0
    trx = G.y_points_from_axes(ax, 0.0)
    for r in units_f[weak_units].itertuples():
        a_, b_ = (int(r.tmul_start) - w0) / 1e3, (int(r.tmul_end) - w0) / 1e3
        ax.add_patch(Rectangle((a_, -off - h), b_ - a_, h, facecolor=fs.N100, edgecolor=fs.N500,
                               linewidth=fs.LW_HAIR, transform=trx, zorder=4, clip_on=False))
        rows.append(dict(panel="B", element="x strip: unit, " + NOT_SUPPORTED, start=int(r.tmul_start),
                         end=int(r.tmul_end)))
    for a, b, kind in xf:
        rows.append(dict(panel="B", element=f"x strip: {kind}", start=a + w0, end=b + w0))
    for a, b, kind in yf:
        rows.append(dict(panel="B", element=f"y strip: {kind}", q_start=a + 1, q_end=b))
    # scaffold gaps of the T. multiceps window
    ylen = tsol_len / 1e3
    for r in feats[feats.tmul_feature == "gap"].itertuples():
        xg = (r.tmul_start - w0) / 1e3
        ax.axvline(xg, color=fs.N500, linewidth=fs.LW_AXIS, zorder=1.5)
        ax.annotate("gap", (xg, ylen), xytext=(2, -1.5), textcoords="offset points", ha="left", va="top",
                    color=fs.N700)
        rows.append(dict(panel="B", element="gap", start=int(r.tmul_start), end=int(r.tmul_end)))
    ax.set_yticks([0, 5, 10, 15])
    mb_ticks(ax, w0, w1)
    ax.set_xlabel("Position on " + fs.species("tmul") + " LG5 (Mb)")
    # the numbers the panel exists for (S-041): unit lengths and the identity over the full unit, from the data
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
    feats_u = units_f[~weak_units & units_f.tmul_feature.str.match(r"^unit A")]
    xc = float(((feats_u.tmul_start.min() + feats_u.tmul_end.max()) / 2 - w0) / 1e3)
    ax.text(xc, 0.60 * ylen, f"unit {fs.num(len_tsol)} against {fs.num(len_tmul)} bp\n"
                             f"{fs.text.pct(ident)} identity over the full length",
            ha="center", va="bottom", linespacing=1.05)
    # direct labels of the homology (orientation by line style: dashed = inverted)
    outer = flank_f[flank_f.strand == "-"].iloc[0]
    inner = flank_f[flank_f.strand == "+"].iloc[0]
    xo = (int(outer.tmul_end) - w0) / 1e3
    ax.annotate("flank, inverted", (xo, int(flank.start1.min()) / 1e3), xytext=(3, 2), textcoords="offset points",
                ha="left", va="bottom")
    xi = (int(inner.tmul_start) - w0) / 1e3
    ax.annotate("flank", (xi, int(flank.start1.min()) / 1e3), xytext=(3, -2), textcoords="offset points",
                ha="left", va="top")
    a2 = units_f[weak_units]
    xa = ((a2.tmul_start.min() + a2.tmul_end.max()) / 2 - w0) / 1e3
    # the assembled second arm is not established: named as in panel C, never as a result (QA editor, lead's round);
    # "flank, inverted" stays: the outer flank homologue is read-supported (xsp18k_architecture, long reads)
    ax.annotate("arm 2 as assembled", (xa, int(unit.end) / 1e3), xytext=(-4, 3), textcoords="offset points",
                ha="center", va="bottom")
    fs.compact(ax, "dot plot at equal scales: 120 kb of T. multiceps LG5 against the 18.1-kb T. solium contig; "
                   "x shared with panel C")
    return w0, w1


C_LABEL_PT, C_ASM_PT, C_COUNT_PT, C_TAG_PT, C_J_PT, C_K_PT, C_BOTTOM_PT = -2.0, -24.0, -39.0, -52.5, -64.5, -74.0, -80.0


def _row_tr(ax, y_pt):
    """(x data, y points) with y = 0 at y_pt points below the top of the axes"""
    fig = ax.get_figure(root=True)
    return G.y_points_from_axes(ax, 1.0) + ScaledTranslation(0, y_pt / 72, fig.dpi_scale_trans)


def _arrow_c(ax, x0, x1, tr, strand, *, face, edge, h_pt=6.0):
    hh, body = h_pt / 2, h_pt * 0.34
    hl = min(1.3, x1 - x0)
    if strand == "+":
        pts = [(x0, -body), (x1 - hl, -body), (x1 - hl, -hh), (x1, 0), (x1 - hl, hh), (x1 - hl, body), (x0, body)]
    else:
        pts = [(x1, -body), (x0 + hl, -body), (x0 + hl, -hh), (x0, 0), (x0 + hl, hh), (x0 + hl, body), (x1, body)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge, linewidth=fs.LW_HAIR, transform=tr,
                         zorder=3))


def _spread(xs, min_gap):
    """1-D label positions: as close to xs as possible, at least min_gap apart (order kept)"""
    pos = list(xs)
    for _ in range(400):
        moved = False
        for i in range(1, len(pos)):
            d_ = pos[i] - pos[i - 1]
            if d_ < min_gap - 1e-9:
                sh = (min_gap - d_) / 2
                pos[i - 1] -= sh
                pos[i] += sh
                moved = True
        if not moved:
            break
    return pos


def draw_c(ax, xfig, arch, keys, recon, rows, w0, w1):
    """the To18 array as assembled: read-supported segments in the encoding of A, arm 2 light grey; below, the reads
    spanning each junction (one alignment, mapping quality >= 20), the reads typed to each J sequence and the
    short-read 25-mer copies of the two inner J sequences"""
    _, feats, _, _ = lg5_window(xfig)
    tm = arch[(arch.species == "T. multiceps") & (arch.contig == "LG5")].sort_values("segment_order")
    kv = keys.set_index("key")["value"]
    k = 1e3
    X = lambda p: (float(p) - w0) / k                       # noqa: E731
    ax.set_xlim(0, (w1 - w0) / k)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    tr0 = _row_tr(ax, C_ASM_PT)
    gaps = feats[feats.tmul_feature == "gap"].sort_values("tmul_start")
    cuts = [w0] + [v for r in gaps.itertuples() for v in (r.tmul_start, r.tmul_end)] + [w1]
    for a, b in zip(cuts[0::2], cuts[1::2]):
        ax.plot([X(a), X(b)], [0, 0], transform=tr0, color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                solid_capstyle="butt")
    for r in gaps.itertuples():
        _gap_mark(ax, X((r.tmul_start + r.tmul_end) / 2), 0.0, transform=tr0)
        rows.append(dict(panel="C", element="gap", start=int(r.tmul_start), end=int(r.tmul_end)))
    for r in feats[feats.tmul_feature != "gap"].itertuples():
        name, a, b = str(r.tmul_feature), int(r.tmul_start), int(r.tmul_end)
        weak = str(r.read_support).startswith("assembled")
        edge = fs.N500 if weak else fs.INK
        if re.search(r"\bunit\b", name):
            face = fs.N100 if weak else (fs.WHITE if name.startswith("partial") else fs.N300)
            _arrow_c(ax, X(a), X(b), tr0, r.strand, face=face, edge=edge)
        elif name.startswith("flank homolog"):
            ax.add_patch(Rectangle((X(a), -2.0), X(b) - X(a), 4.0, facecolor=fs.WHITE,
                                   edgecolor=fs.N500 if weak else fs.N700, linewidth=fs.LW_HAIR, hatch="////",
                                   transform=tr0, zorder=3))
        elif name.startswith("J"):
            ax.add_patch(Rectangle((X(a), -2.0), X(b) - X(a), 4.0, facecolor=fs.N100 if weak else fs.WHITE,
                                   edgecolor=edge, linewidth=fs.LW_HAIR, hatch="....", transform=tr0, zorder=3))
        rows.append(dict(panel="C", element="assembly", segment=name, start=a, end=b, length_bp=b - a + 1,
                         strand=r.strand, read_support=r.read_support))
    # segment labels above the row (one line each; arm 2 in two)
    sup = feats[feats.read_support.str.startswith("supported")]
    arm2 = feats[feats.read_support.str.startswith("assembled")]
    outer = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "-")].iloc[0]
    inner = sup[sup.tmul_feature.str.startswith("flank homolog") & (sup.strand == "+")].iloc[0]
    direct = sup[sup.tmul_feature.str.match(r"^(partial )?unit A")]
    labels = [("flank homologue", outer.tmul_start, outer.tmul_end),
              ("direct units", direct.tmul_start.min(), direct.tmul_end.max()),
              ("flank homologue", inner.tmul_start, inner.tmul_end),
              (ARM2, arm2.tmul_start.min(), arm2.tmul_end.max())]
    for txt, a, b in labels:
        ax.annotate(txt, (X((a + b) / 2), 0), xycoords=tr0, xytext=(0, 4.5), textcoords="offset points",
                    ha="center", va="bottom", linespacing=1.05)
    # reads spanning each junction (adjacency to the previous segment), mapping quality >= 20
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
    fig = ax.get_figure(root=True)
    for txt, y in (("assembled array", C_ASM_PT), ("long reads per junction", C_COUNT_PT),
                   ("long reads per J sequence", C_J_PT), ("short-read 25-mers, copies", C_K_PT)):
        ax.text(0, 1, txt, transform=ax.transAxes + ScaledTranslation(-4 / 72, y / 72, fig.dpi_scale_trans),
                ha="right", va="center")
    mm_per_kb = (X1 - X0) / ((w1 - w0) / k)
    pos = _spread([X(j[0]) for j in juncs], 4.6 / mm_per_kb)
    trc = _row_tr(ax, C_COUNT_PT)
    for (x_bp, n_all, n20, seg, ev), xl in zip(juncs, pos):
        ax.annotate(fs.num(n20), (xl, 0), xycoords=trc, ha="center", va="center")
        ax.plot([X(x_bp), xl], [C_ASM_PT - 4.0, C_COUNT_PT + 4.6], transform=_row_tr(ax, 0), color=fs.N500,
                linewidth=fs.LW_HAIR, solid_capstyle="butt", zorder=2)
    # reads typed to each J sequence (long reads) and the J sequences' own 25-mers (short reads), under the J
    jl = sup[sup.tmul_feature.str.startswith("J (J_left)")].iloc[0]
    ji = sup[sup.tmul_feature.str.startswith("J (inner")].iloc[0]
    n_left, n_a1, n_a2 = (int(float(kv[k_])) for k_ in ("jtype_reads_J_left", "jtype_reads_J_arm1",
                                                       "jtype_reads_J_arm2"))
    # HANDOVER: J-sequence 25-mer copies have no named key; read from r2_tmul_array_reconciliation.tsv (the table the
    # science review names for S-016), quantities 'J_arm1/J_arm2: its own (assembly-unique) 25-mers'
    kq = {}
    for j in ("J_arm1", "J_arm2"):
        row = recon[recon.quantity.astype(str).str.startswith(f"{j}: its own")]
        if len(row) != 1:
            raise AssertionError(f"reconciliation table: no single row for the 25-mers of {j}")
        m = re.match(r"\s*([\d.]+)\s*\(n = (\d+)\)", str(row.estimate.iloc[0]))
        kq[j] = (m.group(1), int(m.group(2)))
    xl_ = X((jl.tmul_start + jl.tmul_end) / 2)
    xi = X((ji.tmul_start + ji.tmul_end) / 2)
    dx = 9.5 / mm_per_kb                   # the two columns under the inner J, 19 mm apart
    cols = [(xl_, "outer J", fs.num(n_left), None, "J_left"),
            (xi - dx, "arm-2\nsequence", fs.num(n_a2), kq["J_arm2"], "J_arm2"),
            (xi + dx, "sequence\nassembled here", fs.num(n_a1), kq["J_arm1"], "J_arm1")]
    for xx, tag, nr, kmer, j in cols:
        ax.annotate(tag, (xx, 0), xycoords=_row_tr(ax, C_TAG_PT), ha="center", va="center", color=fs.N700,
                    linespacing=1.05)
        ax.annotate(nr, (xx, 0), xycoords=_row_tr(ax, C_J_PT), ha="center", va="center")
        if kmer is not None:
            ax.annotate(kmer[0], (xx, 0), xycoords=_row_tr(ax, C_K_PT), ha="center", va="center")
        rows.append(dict(panel="C", element="J sequence", segment=j, label=tag.replace("\n", " "), reads=int(nr.replace(",", "")),
                         value=float(kmer[0]) if kmer else np.nan, n=kmer[1] if kmer else np.nan,
                         start=int(jl.tmul_start if j == "J_left" else ji.tmul_start)))
    mb_ticks(ax, w0, w1)
    ax.set_xlabel("Position on " + fs.species("tmul") + " LG5 (Mb)")


# =============================================================================================== panels D, E, F
def data_counts(upr: pd.DataFrame, keys: pd.DataFrame, gap_edges: pd.DataFrame) -> pd.DataFrame:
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
    for j, words in J_WORDS.items():
        k = f"jtype_reads_{j}"
        d = str(keys.set_index("key").loc[k, "definition"])
        m = re.search(r"molecules (\d+)", d)
        rows.append(dict(panel="E", element="reads typed to a J sequence", segment=j, label=words,
                         reads=int(float(kv[k])), molecules=int(m.group(1)) if m else np.nan))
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
    # direct labels of the two measures at their first point
    s1 = u[(u.units == u.units.min())]
    yr = float(s1[s1.measure == "longest head-to-tail run"].reads.iloc[0])
    x1 = float(u.units.min())
    s2 = u[(u.units == x1 + 1) & (u.measure == "unit hits on the read")]
    fs.direct_label(ax, x1 + 0.13, yr, "longest head-to-tail run", dx_pt=5)
    fs.direct_label(ax, x1 + 1 - 0.13, float(s2.reads.iloc[0]), "unit hits on the read", dx_pt=5)


def draw_list(ax, sub: pd.DataFrame, *, xpad=1.45):
    """lollipops, one row per item at the pitch of the axes; value printed right of the axes"""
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
    figio.require_report("reads_locus")      # read/locus results are provisional until the team report exists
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
    # unit lengths from the plotted data (T. solium: the read-defined unit of the locus features; T. multiceps: the
    # read-supported complete units A1-2..A1-5 of the figure data), cross-checked against the read team's keys
    # (lookup without recording: figstyle.numbers.stale compares the recorded int with the raw '5,363' and fails)
    unit_f = feat[feat.feature_type == "unit"].iloc[0]
    len_tsol = int(unit_f.end) - int(unit_f.start1) + 1
    tu = xfig[(xfig.track == "tmul_feature") & xfig.tmul_feature.astype(str).str.match(r"^unit A1-")
              & xfig.read_support.astype(str).str.startswith("supported")]
    len_tmul = int(np.median(tu.tmul_end - tu.tmul_start + 1))
    for key, v in (("r2read_tsol18_unit_length_bp", len_tsol), ("r2read_xsp_unit_length_tmul_bp", len_tmul)):
        if int(str(fs.numbers.lookup(key, record=False)).replace(",", "")) != v:
            raise AssertionError(f"unit length: key {key} and the plotted data differ")
    bc = data_counts(upr, keys, gap_edges)

    fig, _ = fs.figure(fs.W2, H_MM, rows=0)
    fig.set_layout_engine("none")          # panels share one LG5 scale: axes are placed in mm
    kbw = (w1 - w0) / 1e3
    mmkb = (X1 - X0) / kbw
    # ---- A
    ax_a = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    labels, n = draw_a(ax_a, lay, E, genes, rows, w0)
    hA = n * ROW_A_MM
    place(ax_a, X0, TOP_A, X1 - X0, hA)
    ax_a.set_xlim(0, kbw)
    ax_a.set_ylim(n - 0.5, -0.5)
    ax_a.set_yticks(range(n))
    ax_a.set_yticklabels(labels)
    ax_a.tick_params(axis="y", length=0, pad=3)
    ax_a.set_xticks([])
    for s_ in ax_a.spines.values():
        s_.set_visible(False)
    fs.declare_number(SCALE_BP / 1e3, source="scale bar of panel A (a drawing constant)")
    ysb = 0.0
    ax_a.plot([kbw - SCALE_BP / 1e3, kbw], [ysb, ysb], color=fs.INK, linewidth=fs.LW_DATA, solid_capstyle="butt",
              clip_on=False)
    ax_a.text(kbw - SCALE_BP / 1e3 - 1.5, ysb, f"{fs.num(SCALE_BP / 1e3)} kb", ha="right", va="center")
    # key of A below it (a sub-figure band of the page)
    top_key = TOP_A + hA + 0.6
    sf_rows = fig.subfigures(3, 1, height_ratios=[top_key, KEY_A_H, H_MM - top_key - KEY_A_H], hspace=0,
                             facecolor="none")
    fs.legend(sf_rows[1], key_a(), where="lower center", ncol=3)
    # ---- B
    ax_b = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    draw_b(ax_b, xfig, feat, tsol_len, rows, len_tsol, len_tmul)
    hB = (tsol_len / 1e3) * mmkb
    top_b = top_key + KEY_A_H + GAP_AB
    place(ax_b, X0, top_b, X1 - X0, hB)
    # ---- C
    ax_c = fig.add_axes([0.1, 0.1, 0.8, 0.1])
    draw_c(ax_c, xfig, arch, keys, recon, rows, w0, w1)
    hC = -C_BOTTOM_PT / MM_PT
    top_c = top_b + hB + 10.5 + GAP_BC
    place(ax_c, X0, top_c, X1 - X0, hC)
    # ---- D, E, F (one row)
    top3 = top_c + hC + 8.0 + GAP_C3 + 3.5
    ax_d = fig.add_axes([0.1, 0.1, 0.3, 0.1])
    draw_d(ax_d, bc)
    place(ax_d, D_LEFT, top3, D_W, DATA3_H)
    ax_e = fig.add_axes([0.1, 0.1, 0.2, 0.1])
    ej = bc[bc.panel == "E"].reset_index(drop=True)
    draw_list(ax_e, ej)
    ax_f = fig.add_axes([0.1, 0.1, 0.2, 0.1])
    fl = bc[bc.panel == "F"].reset_index(drop=True)
    draw_list(ax_f, fl)
    # widths from the measured label columns
    fig.canvas.draw()
    r_ = fig.canvas.get_renderer()

    def lab_w(ax):
        return max(t.get_window_extent(r_).width for t in ax.get_yticklabels()) / fig.dpi * 25.4
    le, lf = lab_w(ax_e) + 2.0, lab_w(ax_f) + 2.0
    gde, gef = 7.4, 8.6                    # light pass: >= 8-mm gutters between D, E and F (tight boxes)
    free = (W_MM - 2.0) - (D_LEFT + D_W) - gde - le - gef - lf
    we = wf = free / 2
    xe = D_LEFT + D_W + gde + le
    pitch3 = DATA3_H / len(fl)
    place(ax_e, xe, top3, we, pitch3 * len(ej))
    xf = xe + we + gef + lf
    place(ax_f, xf, top3, wf, DATA3_H)
    print(f"row 3: label E {le:.1f}, F {lf:.1f}, data widths {we:.1f} mm; F pitch {DATA3_H / len(fl):.2f} mm",
          file=sys.stderr)
    for ax_, head in ((ax_d, "Units per long read"), (ax_e, "Reads typed to each J sequence"),
                      (ax_f, "Reads spanning in one alignment")):
        ax_.text(1, 1, head, transform=ax_.transAxes + ScaledTranslation(0, 3 / 72, fig.dpi_scale_trans),
                 ha="right", va="bottom", fontweight="bold")
    letters = fs.panel_letters([ax_a, ax_b, ax_c, ax_d, ax_e, ax_f])
    # the letters of the left-hand panels on one vertical line (QA editor pass: A, B, C, D stood at four x positions)
    x_left = min(t.get_position()[0] for t in letters[:4])
    for t in letters[:4]:
        t.set_x(x_left)
    # checks of the acceptance list (D data >= 35 x 35 mm; F rows >= 3.8 mm; B equal scales)
    wd, hd = fs.axes_size_mm(ax_d)
    wb, hb = fs.axes_size_mm(ax_b)
    sx, sy = wb / kbw, hb / (tsol_len / 1e3)
    print(f"{FIG_ID}: D data {wd:.1f} x {hd:.1f} mm; B {wb:.1f} x {hb:.1f} mm, x {sx:.4f} / y {sy:.4f} mm per kb; "
          f"content ends at {top3 + DATA3_H + 8:.1f} mm of {H_MM}", file=sys.stderr)
    if min(wd, hd) < 35 - 0.05 or abs(sx - sy) > 1e-3 or DATA3_H / len(fl) < 3.8:
        raise AssertionError("acceptance geometry not met (D >= 35 x 35 mm, B equal scales, F rows >= 3.8 mm)")
    # genomes searched without an assembled unit (named in the legend through the table, not drawn)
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
