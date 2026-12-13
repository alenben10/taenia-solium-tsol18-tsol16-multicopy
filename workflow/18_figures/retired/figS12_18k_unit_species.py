#!/usr/bin/env python3
"""FigS12 - the 18K unit in every species with an assembled 18K locus; long reads of T. multiceps; digest (W2, FAMILY).

Plan row FigS12 A-C (new; FIGURE_PLAN Fig 3 D/E notes: the other species' rows of the 18K locus go here):
  A  every assembled locus that carries the T. solium 18K unit (minimap2 hits of the unit probe, r2_xsp_18K_unit_hits),
     one row per assembly in canonical species order (T. solium WBPS19 and the three other T. solium assemblies by
     accession, T. saginata, T. asiatica, T. multiceps: the To18 array and its other unit copies), on one kb scale
     (scale bar; rows start at their own window): unit hits as arrows in assembly orientation (n300 = unit-length hit,
     white = partial unit), segments of the T. solium flank (hatched), the 18K-type gene models of the frozen
     membership (FAMILY orange, the only hue), contig ends, scaffold gaps of the T. multiceps array. No copy number.
  B  T. multiceps long reads (PacBio Sequel, the read team's tables): left, the reads the team selected for display
     (30 molecules with the longest runs of units, then one read per array-end class), each drawn in its own
     coordinates and turned so that most of its units point right, with the J segments typed on the read; right,
     units per read over all unit-carrying reads (unit hits and longest head-to-tail run) and the per-interval
     evidence: reads typed to each J sequence, reads spanning each tested interval in one alignment, reads spanning
     each scaffold-gap edge. The team's verdict is stated only in the legend.
  C  in-silico digest of the T. solium unit (40 six-cutters of the team's table): fragment lengths per enzyme that
     cuts, enzymes cutting once in one row, enzymes without a site in one row; fill = share of the TSOL18 coding
     sequence on the fragment; reference line at the unit length. A prediction, labelled 'in silico'.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS12_18k_unit_species.py
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent      # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))

import numpy as np                              # noqa: E402
import pandas as pd                             # noqa: E402
from matplotlib.lines import Line2D             # noqa: E402
from matplotlib.patches import Polygon, Rectangle   # noqa: E402

import figio                                    # noqa: E402
import figstyle as fs                           # noqa: E402

FIG = "FigS12"
S = fs.semantics
ORANGE = fs.FAMILY["18k"].colour
GENOMES = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul"]   # canonical order (rules s.1-2)
UNIT_PROBE, FLANK_PROBE = "tsol_unit", "tsol_flank"
JOIN_BP, PAD_BP, ROW_GAP_BP = 15_000, 1_000, 4_000   # hits closer than JOIN_BP share a window; padding; gap in a row
SCALE_BP = 10_000
SELECTED_TOP = 30          # the read team's display selection: 30 most informative molecules (66_tmul_pacbio_units.py)
# words for the read team's tested intervals (keys 'reads_spanning:<name> (start-end)' of r2_tmul_pacbio_array_summary)
INTERVAL_WORDS = {
    "J_left..X4..A1-1..A1-3": "outer end: J, partial unit, units",
    "A1-4..A1-5..J_arm1..spacer 2 kb": "inner end: units, J, spacer",
    "whole arm 1 from X4 to J_arm1": "whole arm 1, end to end",
    "spacer unique part": "spacer, unique part",
    "J_arm2..A2-5..A2-3": "assembled arm 2 (not read-supported): J, units",
    "A2-3..A2-1": "assembled arm 2 (not read-supported): units",
    "right of gap 2": "beyond gap 2",
}
J_WORDS = {"J_left": "outer J sequence",
           "J_arm1": "inner J, sequence assembled after arm 1",
           "J_arm2": "inner J, sequence assembled at arm 2",
           "J_ambiguous": "J, sequence not decided"}


# =============================================================================================== panel A
# species names of the architecture table (r2_xsp_18K_architecture_comparison) -> assembly tags; T. solium rows of that
# table are the read-compatible model M4 ("compatible, not resolved"): never drawn as an assembled locus here
ARCH_GENOME = {"T. solium (Mexico assembly)": "tsol_mex", "T. saginata": "tsag", "T. asiatica": "tasi",
               "T. multiceps": "tmul"}
NOT_SUPPORTED = "assembled, not supported by reads"          # the read team's words (headlines 2026-12-12 20:54)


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


def elements_a(hits: pd.DataFrame, arch: pd.DataFrame) -> pd.DataFrame:
    """one row per drawn element: the regenerated architecture table where it describes an assembly (segment types,
    orientation, read support), the unit-probe hits of r2_xsp_18K_unit_hits for every other contig with a unit hit"""
    el = []
    a = arch[arch.species.isin(ARCH_GENOME)].copy()
    a["genome"] = a.species.map(ARCH_GENOME)
    for r in a.itertuples():
        k = _kind(r.segment_type)
        if k == "end" or pd.isna(r.start):
            continue
        ev = str(r.evidence_level)
        support = ("not supported" if NOT_SUPPORTED in ev else "gap" if k == "gap" else
                   "long reads" if ev.startswith("long reads") else "assembly only")
        strand = str(r.orientation).strip()[:1] if str(r.orientation) not in ("nan", "") else ""
        el.append(dict(genome=r.genome, contig=str(r.contig), start=int(r.start), end=int(r.end), strand=strand,
                       kind=k, support=support, segment=r.segment_type, identity=r.identity_to_tsol,
                       unit_positions=r.unit_positions_covered, source="architecture table"))
    covered = {(e["genome"], e["contig"]): (min(x["start"] for x in el if (x["genome"], x["contig"]) ==
                                                (e["genome"], e["contig"])),
                                            max(x["end"] for x in el if (x["genome"], x["contig"]) ==
                                                (e["genome"], e["contig"]))) for e in el}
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
                       identity=r.identity, unit_positions=f"{int(r.q_start)}-{int(r.q_end)}",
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


def data_a(E: pd.DataFrame, loci: pd.DataFrame):
    genes = loci[(loci.named_type_call.astype(str) == "18K")]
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
                windows.append(dict(genome=g, contig=contig, contig_length=clen, w0=max(1, int(s_) - PAD_BP),
                                    w1=min(clen, int(e_) + PAD_BP), order=len(windows)))
    W = pd.DataFrame(windows)
    cap = int((W.w1 - W.w0).max())
    lay = []
    for g in GENOMES:          # pack windows of one assembly into rows (first fit, largest first)
        ws = W[W.genome == g].assign(L=lambda d: d.w1 - d.w0).sort_values("L", ascending=False)
        grows = []
        for w in ws.itertuples():
            for gr in grows:
                if gr["used"] + ROW_GAP_BP + w.L <= cap:
                    gr["items"].append(w)
                    gr["used"] += ROW_GAP_BP + w.L
                    break
            else:
                grows.append(dict(items=[w], used=w.L))
        for gr in grows:
            lay.append((g, sorted(gr["items"], key=lambda w: w.order)))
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


def draw_a(ax, lay, E, genes, rows):
    k = 1e3
    labels = []
    for ri, (g, items) in enumerate(lay):
        x = 0.0
        n_cont = len({w.contig for w in items})
        for w in items:
            X = lambda p, _w=w, _x=x: _x + (float(p) - _w.w0) / k          # noqa: E731
            ax.plot([X(w.w0), X(w.w1)], [ri, ri], color=fs.INK, linewidth=fs.LW_AXIS, zorder=2,
                    solid_capstyle="butt")
            for end, at in ((w.w0, 1), (w.w1, w.contig_length)):
                if end == at:
                    ax.plot([X(end)] * 2, [ri - 0.22, ri + 0.22], color=fs.INK, linewidth=fs.LW_AXIS, zorder=2)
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
                    xm = (x0 + x1) / 2
                    ax.add_patch(Rectangle((xm - 0.45, ri - 0.05), 0.9, 0.1, facecolor=fs.WHITE, edgecolor="none",
                                           zorder=2.2))
                    for dx in (-0.4, 0.4):
                        ax.plot([xm + dx - 0.3, xm + dx + 0.3], [ri + 0.17, ri - 0.17], color=fs.INK,
                                linewidth=fs.LW_AXIS, zorder=2.3, solid_capstyle="butt")
                rows.append(dict(panel="A", genome=g, element=r.kind, segment=r.segment, contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, read_support=r.support,
                                 identity=r.identity, unit_positions=r.unit_positions, source=r.source))
            gg = genes[(genes.tag == g) & (genes.contig == w.contig) & (genes.end >= w.w0) & (genes.start <= w.w1)]
            for r in gg.itertuples():
                weak = any(a_ <= r.start and r.end <= b_ for a_, b_ in unsupported)
                ax.add_patch(Rectangle((X(r.start), ri - 0.08), (r.end - r.start) / k, 0.16,
                                       facecolor=fs.tint(ORANGE) if weak else ORANGE, edgecolor="none", linewidth=0,
                                       zorder=4))
                rows.append(dict(panel="A", genome=g, element="18K-type gene model", contig=w.contig,
                                 start=int(r.start), end=int(r.end), strand=r.strand, locus=r.locus,
                                 read_support="not supported" if weak else ""))
            rows.append(dict(panel="A", genome=g, element="window", contig=w.contig, start=int(w.w0), end=int(w.w1),
                             contig_length=int(w.contig_length), row=ri, x_offset_kb=x, padding_bp=PAD_BP))
            x = X(w.w1) + ROW_GAP_BP / k
        tag = "tsol" if g.startswith("tsol") else g
        if g.startswith("tsol"):
            second = S.ASSEMBLY[g].label
        elif g == "tmul":
            second = "LG5, the To18 array" if any(w.w1 - w.w0 > 50_000 for w in items) else "other unit copies"
        else:
            second = "one scaffold" if n_cont == 1 else f"{n_cont} scaffolds"
            rows.append(dict(panel="A", genome=g, element="scaffolds in the row", value=n_cont))
        labels.append(fs.species(tag) + "\n" + second)
    n = len(lay)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, linespacing=1.0)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    xmax = max(r.get("x_offset_kb", 0) + (r["end"] - r["start"]) / k for r in rows if r.get("element") == "window")
    ax.set_xlim(-0.5, xmax + 0.5)
    fs.declare_number(SCALE_BP / 1e3, source="scale bar of panel A (a drawing constant)")
    ax.plot([xmax - SCALE_BP / k, xmax], [n - 0.55, n - 0.55], color=fs.INK, linewidth=fs.LW_DATA,
            solid_capstyle="butt", clip_on=False)
    ax.text(xmax - SCALE_BP / k / 2, n - 0.65, f"{fs.num(SCALE_BP / 1e3)} kb", ha="center", va="bottom")
    return ax


def key_a():
    tri = lambda **kw: Polygon([(0, 0.15), (0.75, 0.15), (1, 0.5), (0.75, 0.85), (0, 0.85)], closed=True,  # noqa: E731
                               linewidth=fs.LW_HAIR, **kw)
    return [tri(facecolor=fs.N300, edgecolor=fs.INK, label="unit (direction: orientation)"),
            tri(facecolor=fs.WHITE, edgecolor=fs.INK, label="partial unit"),
            tri(facecolor=fs.WHITE, edgecolor=fs.N700, hatch="////",
                label="homolog of the " + fs.species("tsol") + " flank"),
            Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_HAIR, hatch="....",
                      label="J segment"),
            Rectangle((0, 0), 1, 1, facecolor=ORANGE, edgecolor="none", label="18K-type gene model"),
            tri(facecolor=fs.N100, edgecolor=fs.N500, label=NOT_SUPPORTED),
            Line2D([], [], marker="|", markersize=6, markeredgewidth=fs.LW_AXIS, color=fs.INK, linestyle="none",
                   label="end of contig or scaffold"),
            Line2D([], [], marker=r"$//$", markersize=7, markeredgewidth=0, color=fs.INK, linestyle="none",
                   label="scaffold gap")]


# =============================================================================================== panel B
def data_b_reads(lr: pd.DataFrame) -> pd.DataFrame:
    out = []
    for rank, g in lr.groupby("read_rank", sort=True):
        L = int(g.read_len.iloc[0])
        u = g[g.seg_type.str.startswith("unit")]
        flip = (u.seg_type == "unit-").sum() > (u.seg_type == "unit+").sum()
        for r in g.itertuples():
            a, b = (L - r.seg_end, L - r.seg_start) if flip else (r.seg_start, r.seg_end)
            t = r.seg_type
            if flip and t.startswith("unit"):
                t = "unit+" if t == "unit-" else "unit-"
            out.append(dict(panel="B", track="selected reads", read=r.read, read_rank=int(rank), read_len=L,
                            turned=bool(flip), seg_type=t, start=int(a), end=int(b),
                            group="30 most informative molecules" if rank <= SELECTED_TOP
                            else "one read per array-end class", detail=r.detail))
    return pd.DataFrame(out)


def data_b_counts(upr: pd.DataFrame, keys: pd.DataFrame, gap_edges: pd.DataFrame) -> pd.DataFrame:
    kv = keys.set_index("key")["value"]
    rows = []
    hits = upr.n_unit_hits.value_counts().sort_index()
    h2t = upr.max_head_to_tail_units.value_counts().sort_index()
    # the team's summary strings must say the same
    for name, s in (("units_per_read_distribution", hits), ("max_head_to_tail_distribution", h2t)):
        want = dict(tuple(map(int, x.split(":"))) for x in str(kv[name]).split(";"))
        if want != {int(k): int(v) for k, v in s.items()}:
            raise AssertionError(f"{name}: summary {want} != per-read table {dict(s)}")
    for n in sorted(set(hits.index) | set(h2t.index)):
        rows.append(dict(panel="B", track="units per read", units=int(n), measure="unit hits on the read",
                         reads=int(hits.get(n, 0)), reads_total=len(upr)))
        rows.append(dict(panel="B", track="units per read", units=int(n), measure="longest head-to-tail run",
                         reads=int(h2t.get(n, 0)), reads_total=len(upr)))
    for j, words in J_WORDS.items():
        k = f"jtype_reads_{j}"
        d = str(keys.set_index("key").loc[k, "definition"])
        m = re.search(r"molecules (\d+)", d)
        rows.append(dict(panel="B", track="reads per J sequence", item=j, label=words, reads=int(float(kv[k])),
                         molecules=int(m.group(1)) if m else np.nan))
    for k, v in kv.items():
        if not str(k).startswith("reads_spanning:"):
            continue
        name = str(k).split(":", 1)[1]
        m = re.search(r"^(.*) \((\d+)-(\d+)\)\s*$", name)
        rows.append(dict(panel="B", track="reads spanning an interval", item=m.group(1),
                         label=INTERVAL_WORDS[m.group(1)], start=int(m.group(2)), end=int(m.group(3)),
                         reads=int(float(v))))
    ge = gap_edges[gap_edges.read == "SUMMARY"].copy()
    ge["gap"] = ge.edge.str.extract(r"gap(\d)_")[0].astype(int)
    for gnum, g in ge.groupby("gap"):       # one row per gap: reads spanning either edge (the edges in the data)
        near = [int(m.group(1)) for m in (re.search(r"(\d+) reads end within", str(x)) for x in g.clipped_part_maps_to)
                if m]
        rows.append(dict(panel="B", track="reads spanning an interval", item=f"gap {gnum} edges",
                         label=f"gap {gnum}, either edge", start=int(g.position.min()), end=int(g.position.max()),
                         reads=int(g.reads_spanning_edge_by_one_alignment.astype(int).max()),
                         reads_spanning_left_edge=int(g[g.edge.str.contains("left")].reads_spanning_edge_by_one_alignment.iloc[0]),
                         reads_spanning_right_edge=int(g[g.edge.str.contains("right")].reads_spanning_edge_by_one_alignment.iloc[0]),
                         reads_ending_near_edges=sum(near)))
    return pd.DataFrame(rows)


SEG_STYLE = {"J_left": dict(facecolor=fs.WHITE, edgecolor=fs.INK, hatch="////"),
             "J_arm2": dict(facecolor=fs.N700, edgecolor=fs.N700),
             "J_arm1": dict(facecolor=fs.N500, edgecolor=fs.N500),
             "J_ambiguous": dict(facecolor=fs.N100, edgecolor=fs.INK)}


def draw_b_reads(ax, br: pd.DataFrame):
    k = 1e3
    n = br.read_rank.max()
    for rank, g in br.groupby("read_rank"):
        y = rank - 1
        L = g.read_len.iloc[0]
        ax.plot([0, L / k], [y, y], color=fs.INK, linewidth=fs.LW_HAIR, zorder=1, solid_capstyle="butt")
        for r in g[g.seg_type.str.startswith("J")].itertuples():
            ax.add_patch(Rectangle((r.start / k, y - 0.32), (r.end - r.start) / k, 0.64, linewidth=fs.LW_HAIR,
                                   zorder=2, **SEG_STYLE[r.seg_type]))
        for r in g[g.seg_type.str.startswith("unit")].itertuples():
            _arrow(ax, r.start / k, r.end / k, y, "+" if r.seg_type == "unit+" else "-", 0.95,
                   fs.N300 if r.seg_type == "unit+" else fs.WHITE)
    ax.set_ylim(n - 0.3, -0.7)
    ax.set_xlim(0, np.ceil(br.read_len.max() / 1e4) * 10)
    ax.set_xticks(np.arange(0, ax.get_xlim()[1] + 1, 10))
    ax.set_xlabel("Position on the read (kb)")
    ax.spines["left"].set_visible(False)
    # the two groups of the read team's selection: bracket + label at the left
    tick_pos, tick_lab = [], []
    for grp, g in br.groupby("group", sort=False):
        lo, hi = g.read_rank.min() - 1, g.read_rank.max() - 1
        ax.plot([-0.8, -0.8], [lo - 0.3, hi + 0.3], color=fs.N500, linewidth=fs.LW_HAIR, clip_on=False)
        tick_pos.append((lo + hi) / 2)
        nr = g.read_rank.nunique()
        tick_lab.append(("most informative\nmolecules" if grp.startswith("30") else "one read per\narray-end class")
                        + f"\n{fs.n_label(nr)}")
    ax.set_yticks(tick_pos)
    ax.set_yticklabels(tick_lab, linespacing=1.0)
    ax.tick_params(axis="y", length=0, pad=6)


def draw_b_units(ax, bc: pd.DataFrame):
    u = bc[bc.track == "units per read"]
    for meas, dx, filled in (("unit hits on the read", -0.14, True), ("longest head-to-tail run", 0.14, False)):
        s = u[u.measure == meas]
        ax.plot(s.units + dx, s.reads, marker="o", linestyle="none", zorder=3,
                **(dict(markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5)
                   if filled else dict(markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                                       markeredgewidth=0.75)))
    ax.set_xticks(sorted(u.units.unique()))
    ax.set_xlim(u.units.min() - 0.5, u.units.max() + 0.5)
    ax.set_ylim(0, u.reads.max() * 1.12)
    ax.set_xlabel("Units on one read")
    ax.set_ylabel(f"Reads ({fs.n_label(int(u.reads_total.iloc[0]))})")
    ax.tick_params(axis="x", length=0)


def draw_b_list(ax, sub: pd.DataFrame, xmax: float, *, last: bool):
    from matplotlib.transforms import blended_transform_factory
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    for i, r in enumerate(sub.itertuples()):
        ax.plot([0, r.reads], [i, i], color=fs.N300, linewidth=fs.LW_EMPH, solid_capstyle="butt", zorder=2)
        if r.reads == 0:
            ax.plot([0], [i], marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                    markeredgewidth=0.75, linestyle="none", zorder=3, clip_on=False)
        else:
            ax.plot([r.reads], [i], marker="o", markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE,
                    markeredgewidth=0.5, linestyle="none", zorder=3)
        ax.text(1.03, i, fs.num(r.reads), transform=tr, ha="left", va="center")
    ax.set_ylim(len(sub) - 0.5, -0.5)
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels(sub.label.tolist())
    ax.tick_params(axis="y", length=0, pad=7)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, xmax)
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    if last:
        ax.set_xlabel("Reads")
    else:
        ax.tick_params(axis="x", labelbottom=False)


def key_b():
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                      label="unit pointing right"),
            Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_HAIR,
                      label="unit pointing left (inverted)"),
            Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, label=J_WORDS["J_left"], **SEG_STYLE["J_left"]),
            Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, label=J_WORDS["J_arm2"], **SEG_STYLE["J_arm2"]),
            Rectangle((0, 0), 1, 1, linewidth=fs.LW_HAIR, label=J_WORDS["J_ambiguous"], **SEG_STYLE["J_ambiguous"]),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_HAIR, label="other sequence on the read"),
            Line2D([], [], marker="o", markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE,
                   markeredgewidth=0.5, linestyle="none", label="unit hits on the read"),
            Line2D([], [], marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                   markeredgewidth=0.75, linestyle="none", label="longest head-to-tail run")]


# =============================================================================================== panel C
def data_c(dg: pd.DataFrame) -> pd.DataFrame:
    t = dg[dg.sequence.str.startswith("tsol_unit")].copy()
    unit_len = int(t.unit_length.iloc[0])
    cds = [int(x) for x in str(t.cds_span.iloc[0]).split("-")]
    cds_len = cds[1] - cds[0] + 1
    rows = []
    for r in t.itertuples():
        if int(r.cuts_per_unit) == 0:
            rows.append(dict(panel="C", enzyme=r.enzyme, cuts=0, fragment_bp=np.nan, cds_bp_on_fragment=np.nan,
                             unit_length=unit_len, cds_span_bp=cds_len, site=r.site))
            continue
        frs = [int(x) for x in str(r.tandem_fragment_sizes_bp).split(";")]
        cds_on = {}
        for m in re.finditer(r"(\d+)\((\d+)/(\d+) CDS-span bp\)", str(r.cds_carrying_fragment_bp)):
            cds_on.setdefault(int(m.group(1)), []).append(int(m.group(2)))
        used = {}
        for f in frs:
            lst = cds_on.get(f, [])
            i = used.get(f, 0)
            c = lst[i] if i < len(lst) else 0
            used[f] = i + 1
            rows.append(dict(panel="C", enzyme=r.enzyme, cuts=int(r.cuts_per_unit), fragment_bp=f, cds_bp_on_fragment=c,
                             unit_length=unit_len, cds_span_bp=cds_len, site=r.site,
                             array_end_fragment_bp=r.array_end_fragment_bp))
        if sum(frs) != unit_len:
            raise AssertionError(f"digest {r.enzyme}: fragments {frs} do not sum to the unit length {unit_len}")
    return pd.DataFrame(rows)


def enzyme_label(name: str) -> str:
    """restriction enzyme in the conventional form: the three letters of the source organism italic (mathtext, same
    font), strain letters and Roman numeral roman, e.g. NheI -> $\\mathit{Nhe}$I, BspHI -> $\\mathit{Bsp}$HI"""
    return r"$\mathit{" + name[:3] + "}$" + name[3:]


def draw_c(ax, c: pd.DataFrame):
    k = 1e3
    unit_len = int(c.unit_length.iloc[0])
    once = c[c.cuts == 1]
    multi = c[c.cuts > 1]
    none = c[c.cuts == 0]
    order = (multi.groupby("enzyme").agg(cuts=("cuts", "first"), big=("fragment_bp", "max"))
             .sort_values(["cuts", "big"], ascending=[True, False]).index.tolist())
    labels = [f"cut once ({fs.num(once.enzyme.nunique())} enzymes)"] + [enzyme_label(e) for e in order] + \
             [f"no site ({fs.num(none.enzyme.nunique())} enzymes)"]

    def mark(x, y, cds_bp, cds_len):
        if cds_bp >= cds_len:
            kw = dict(markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5)
        elif cds_bp > 0:
            kw = dict(markersize=fs.MS, markerfacecolor=fs.N500, markeredgecolor=fs.WHITE, markeredgewidth=0.5)
        else:
            kw = dict(markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75)
        ax.plot([x / k], [y], marker="o", linestyle="none", zorder=3, clip_on=False, **kw)

    r0 = once.iloc[0]
    if not (once.fragment_bp == unit_len).all():
        raise AssertionError("an enzyme cutting once must give one fragment of the unit length")
    mark(r0.fragment_bp, 0, r0.cds_bp_on_fragment, r0.cds_span_bp)
    for i, e in enumerate(order, start=1):
        for r in multi[multi.enzyme == e].itertuples():
            mark(r.fragment_bp, i, r.cds_bp_on_fragment, r.cds_span_bp)
    yn = len(labels) - 1
    ax.annotate("one fragment of all units", (unit_len / k, yn), xytext=(4, 0), textcoords="offset points",
                ha="left", va="center", color=fs.N700)
    ax.plot([unit_len / k], [yn], marker=">", markersize=fs.MS, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
            markeredgewidth=0.75, linestyle="none", zorder=3)
    fs.ref_line(ax, unit_len / k, "unit length", orient="v")
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 6)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_xlabel("Predicted fragment length, in silico (kb)")


def key_c():
    return [Line2D([], [], marker="o", markersize=fs.MS, markerfacecolor=fs.INK, markeredgecolor=fs.WHITE,
                   markeredgewidth=0.5, linestyle="none", label="whole TSOL18 coding sequence"),
            Line2D([], [], marker="o", markersize=fs.MS, markerfacecolor=fs.N500, markeredgecolor=fs.WHITE,
                   markeredgewidth=0.5, linestyle="none", label="part of it"),
            Line2D([], [], marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK,
                   markeredgewidth=0.75, linestyle="none", label="none of it")]


# =============================================================================================== main
def main():
    figio.require_report("reads_locus")      # read/locus results are provisional until the team report exists
    fs.use()
    hits = figio.load("xsp18k_unit_hits")
    summ = figio.load("xsp18k_unit_summary")
    arch = figio.load("xsp18k_architecture", comment="#")
    figdata = figio.load("xsp18k_locus_figure_data", comment="#")
    recon = figio.load("tmul_array_reconciliation", comment="#")
    loci = figio.load("family_loci_membership")
    lr = figio.load("tmul_array_longreads", comment="#")
    upr = figio.load("tmul_pacbio_units_per_read")
    keys = figio.load("key_numbers_tmul_pacbio")
    gap_edges = figio.load("tmul_pacbio_gap_edges")
    dg = figio.load("tsol18_insilico_digest", comment="#")
    out = figio.outdir()

    rows = []
    E = elements_a(hits, arch)
    msg = check_against_figure_data(E, figdata)
    figio.note(msg)
    print(msg, file=sys.stderr)
    lay, genes = data_a(E, loci)
    rows_nd = []
    # the read team's reconciled array statement (cited in the legend, not drawn)
    rc = recon[recon.section.str.startswith("c")].assign(panel="B", track="reconciled statement (legend only)")
    br = data_b_reads(lr)
    bc = data_b_counts(upr, keys, gap_edges)
    c = data_c(dg)

    H = 215
    fig, _ = fs.figure(fs.W2, H, rows=0)
    sf_a, sf_b, sf_c = fs.subfigures(fig, 3, 1, height_ratios=[70, 100, 45])
    ax_a = sf_a.subplots()
    draw_a(ax_a, lay, E, genes, rows)
    fs.legend(sf_a, key_a(), where="lower center", ncol=3)
    sbl, sbr = fs.subfigures(sf_b, 1, 2, width_ratios=[0.8, 1.2])
    ax_r = sbl.subplots()
    draw_b_reads(ax_r, br)
    ax_u, ax_j, ax_s = sbr.subplots(3, 1, height_ratios=[6, 4.8, 10.5])
    draw_b_units(ax_u, bc)
    jl = bc[bc.track == "reads per J sequence"]
    sp = bc[bc.track == "reads spanning an interval"]
    # two quantities on two scales (reads typed per J sequence; reads spanning an interval)
    draw_b_list(ax_j, jl, jl.reads.max() * 1.1, last=True)
    draw_b_list(ax_s, sp, sp.reads.max() * 1.1, last=True)
    for ax_, head in ((ax_j, "Reads typed to each J sequence"), (ax_s, "Reads spanning in one alignment")):
        ax_.annotate(head, (1.0, 1.0), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points",
                     ha="right", va="bottom", fontweight="bold")
    fs.legend(sf_b, key_b(), where="lower center", ncol=3)
    ax_c = sf_c.subplots()
    draw_c(ax_c, c)
    fs.legend(sf_c, key_c(), where="right upper", ncol=1)
    fs.panel_letters([ax_a, ax_r, ax_c])
    # genomes searched without an assembled unit (named in the legend, not drawn)
    other = summ[~summ.genome.isin(GENOMES)][["genome", "species", "unit_hits_minimap2", "unit_hits_blastn_dcmegablast",
                                              "dcmegablast_identity_range", "dcmegablast_columns_range"]]
    other = other.assign(panel="A", element="genome without a unit-length hit (not drawn)")
    plotted = pd.concat([pd.DataFrame(rows + rows_nd), other, br, bc, rc, c], ignore_index=True)
    if os.environ.get("FIG_PREVIEW_DIR"):          # coder's look during iteration only: never a product
        fs.save(fig, FIG, data=plotted, outdir=os.environ["FIG_PREVIEW_DIR"], colour_scale="FAMILY", strict=False)
        return
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
