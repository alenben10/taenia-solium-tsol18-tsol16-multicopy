#!/usr/bin/env python3
"""`s_synteny_arrays`: gene order around the named arrays of the family in taeniid assemblies.

A-C  the three synteny groups with positional evidence in two genera (the arrays of {ref:family.C}): one row per
     assembly with positional evidence (canonical species order; T. solium bold, by its assembly accession), the
     Echinococcus anchor intervals where no array was placed, and the bracketed Hymenolepis microstoma interval
     ('no candidate in N kb'); links join anchor genes of one orthogroup in neighbouring rows.
D    the other named arrays (old panels D-G in ONE panel, one scale): five rows, the array types of each row as a short
     label at the right of its track.
Marks as in {ref:family.C}: anchor genes 2.5-mm ink ticks; family loci 3-mm boxes in FAMILY colours (rule-based named
type, genus rule) drawn over the anchors, never narrower than 0.75 pt; genes in the bracketed interval n300; the
bracketed interval a light blue band; '←' left of a reversed row. Heads name the array (and, for A-C, the T. multiceps
sequence that Table {ref:ts_synteny} uses as the reference position); no synteny-group number, no scaffold nickname.
Evidence column in ink under ONE bold head: evidence class of the row and the number of shared anchor genes.

Inputs (figio): fig_s6_synteny_rows (derive/figS6_synteny_rows.py: windows, anchors, frozen family loci, intervals,
rows not drawn with the reason), synteny_groups_positional (genera with positional evidence; asserted for A-C). The
rendered table ts_synteny is read only to assert that its evidence classes, anchor counts and interval lengths equal
the figure.

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_synteny_arrays.py
"""
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerBase  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import marks as FM  # noqa: E402
from figstyle import semantics as S  # noqa: E402

warnings.filterwarnings("ignore", message="There are no gridspecs with layoutgrids")
FIG_KEY = "s_synteny_arrays"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_synteny_arrays"
MM_PT = 72 / 25.4
WIDTH_MM = 170.0
POSITIONAL = ("SG001", "SG023", "SG129")            # panels A-C (the groups of the family figure, panel C)
OTHER = ("SG133", "SG138–SG140", "SG014–SG015", "SG078")   # panel D
EVIDENCE_WORD = {"reference": "reference", "strong": "strong", "moderate": "moderate",
                 "bracketed interval": "interval", "projection_only": "projection only"}
SCALE_BARS_KB = (50, 100, 200, 250, 500)
# geometry (mm)
PITCH = 4.5            # row pitch
LABEL_MM = 44.0        # row-label column (species, arrow slot)
EVID_MM = 24.0         # evidence column at the right
HEAD_MM = 5.5          # bold head above each panel
GAP_MM = 2.5           # between panels
TOP_MM = 2.0
KEY_MM = 11.0
BELOW_ROWS = 1.25      # row units under the last row (interval label, scale bar)


# ======================================================================================= key entries (as Fig 5C)
class BarHandle:
    """key entry drawn as the mark in the plot: a narrow vertical bar (family locus, anchor gene)"""
    def __init__(self, colour, label, height_mm, width_pt):
        self.colour, self._label, self.h, self.w = colour, label, height_mm, width_pt

    def get_label(self):
        return self._label


class _HandlerBar(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs_, trans):
        hh = orig.h * MM_PT
        return [Rectangle((x0 + w / 2 - orig.w / 2, y0 + h / 2 - hh / 2), orig.w, hh, facecolor=orig.colour,
                          edgecolor="none", linewidth=0, transform=trans)]


class TickHandle:
    """key entry of an anchor gene: the 2.5-mm ink tick as drawn (a line, not a box)"""
    def __init__(self, label, height_mm=2.5):
        self._label, self.h = label, height_mm

    def get_label(self):
        return self._label


class _HandlerTick(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs_, trans):
        hh = orig.h * MM_PT
        return [Line2D([x0 + w / 2] * 2, [y0 + h / 2 - hh / 2, y0 + h / 2 + hh / 2], color=fs.INK,
                       linewidth=fs.LW_AXIS, solid_capstyle="butt", transform=trans)]


FM.HANDLER_MAP.setdefault(BarHandle, _HandlerBar())
FM.HANDLER_MAP.setdefault(TickHandle, _HandlerTick())


# ================================================================================================ data
def table_file(key: str):
    m = pd.read_csv(figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv", sep="\t").set_index("key")
    stem = str(m.loc[key, "new_id"])
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d / f"{stem}.tsv"
        if p.exists():
            return p
    return None


def row_species_label(r) -> str:
    """the species as the synteny table names it (T. solium with its assembly)"""
    sp = S.species_entry(r.tag).short
    return f"{sp} {fs.ASSEMBLY[r.tag].label}" if r.tag in fs.ASSEMBLY else sp


def check_table(d: pd.DataFrame):
    """ts_synteny prints the same evidence classes, anchor counts and interval lengths"""
    p = table_file("ts_synteny")
    if p is None:
        figio.note("ts_synteny not rendered: equality with the figure not checked")
        return
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    a = t[t.part.str.startswith("A.")].set_index("group")
    b = t[t.part.str.startswith("B.")].set_index("group")
    n = 0
    for r in d[d.feature == "row"].itertuples():
        groups = str(r.groups).split(";")
        if r.row_kind == "array":
            want = f"{row_species_label(r)} {r.evidence}, {int(r.shared_anchors)} anchors"
            cells = ";".join(a.loc[g, "taenia"] + ";" + a.loc[g, "echino"] for g in groups if g in a.index)
            if r.evidence == "projection_only":
                # rows without positional evidence: the table lists the group with no positional row
                assert want not in cells, (r.panel, want)
            else:
                assert want in cells, f"ts_synteny {r.panel}: '{want}' not in '{cells}'"
        else:
            key = f"{groups[0]}: {S.species_entry(r.tag).full}"
            m = re.match(r"(\d+) left, (\d+) right", b.loc[key, "anchors"])
            assert m and int(m.group(1)) + int(m.group(2)) == int(r.shared_anchors), (key, b.loc[key, "anchors"])
            if r.row_kind == "outgroup interval":
                iv = d[(d.panel == r.panel) & (d.feature == "bracketed interval")].iloc[0]
                kb = re.search(r"\(([\d.,]+) kb\)", b.loc[key, "interval"]).group(1)
                assert abs(float(kb.replace(",", "")) - iv.interval_len_bp / 1e3) < 0.051, (key, kb)
        n += 1
    figio.note(f"ts_synteny ({p.parent.name}/{p.name}): {n} drawn rows equal to the table")


def head_of(dp: pd.DataFrame) -> str:
    """the head names the array: what most loci of the reference row are, and the T. multiceps sequence"""
    ref = dp[(dp.feature == "row") & (dp.evidence == "reference")].iloc[0]
    loc = dp[(dp.feature == "family locus") & (dp.row == ref.row)]
    fams = [fs.family_of(f).key for f in loc.family]
    named = [f for f in fs.FAMILY_ORDER if f in fams and f != "oaf"]
    n_named = sum(f != "oaf" for f in fams)
    if named and n_named > len(fams) / 2:
        head = fs.names.key_label(named[0]).replace(" type", " array")
    else:
        head = "Array of unnamed OAF loci"
    return head + ", " + fs.species(ref.tag, bold=True) + f" {ref.sequence}"


def type_label(dr: pd.DataFrame) -> str:
    fams = [fs.family_of(f).key for f in dr.family]
    out = [fs.FAMILY[f].short for f in fs.FAMILY_ORDER if f in fams and f != "oaf"]
    if "oaf" in fams:
        out.append("unnamed")
    return " + ".join(out)


# ================================================================================================ drawing
def mm_axes(fig, x_mm, y_top_mm, w_mm, h_mm, H):
    ax = fig.add_axes((x_mm / WIDTH_MM, 1 - (y_top_mm + h_mm) / H, w_mm / WIDTH_MM, h_mm / H))
    ax.set_in_layout(False)
    return ax


def array_rows(dp: pd.DataFrame, row_ids) -> list:
    rows = []
    for r in row_ids:
        rr = dp[(dp.feature == "row") & (dp.row == r)].iloc[0]
        f = dp[(dp.row == r) & (dp.feature != "row")]
        anc = f[f.feature == "anchor gene"]
        loc = f[f.feature == "family locus"]
        gen = f[f.feature == "gene in the interval"]
        loci = [(int(x.start), int(x.end), fs.family_of(x.family).key) for x in loc.itertuples()]
        loci.sort(key=lambda t: t[2] != "oaf")             # named-type loci drawn last, on top
        seq = fs.ASSEMBLY[rr.tag].label if rr.tag in fs.ASSEMBLY else ""
        rows.append(fs.ArrayRow(rr.tag, seq, int(rr.win_start), int(rr.win_end), reversed=bool(rr.reversed),
                                anchors=[(a.start + a.end) / 2 for a in anc.itertuples()], loci=loci,
                                other_genes=[(int(x.start), int(x.end)) for x in gen.itertuples()]))
    return rows


def links_of(dp: pd.DataFrame, row_ids, same_group: dict | None = None) -> list:
    links = []
    for i in range(len(row_ids) - 1):
        ra, rb = row_ids[i], row_ids[i + 1]
        if same_group is not None and same_group[ra] != same_group[rb]:
            continue
        a = dp[(dp.row == ra) & (dp.feature == "anchor gene")]
        b = dp[(dp.row == rb) & (dp.feature == "anchor gene")]
        for og, x in a.groupby("orthogroup"):
            for p in x.itertuples():
                for q in b[b.orthogroup == og].itertuples():
                    links.append((i, (p.start + p.end) / 2, i + 1, (q.start + q.end) / 2))
    return links


def move_scale_bar(ax, bar_kb, x_end_kb, n_rows):
    """the scale bar of array_plot (under the first track's start) moves to the right end, one row unit under the
    last row, so that the interval label under the band keeps its place"""
    y_old = n_rows - 0.35
    y_new = n_rows - 1 + BELOW_ROWS
    for ln in ax.lines:
        yd = np.asarray(ln.get_ydata(), float)
        xd = np.asarray(ln.get_xdata(), float)
        if len(yd) == 2 and np.allclose(yd, y_old) and abs((xd[1] - xd[0]) - bar_kb) < 1e-9:
            ln.set_xdata([x_end_kb - bar_kb, x_end_kb])
            ln.set_ydata([y_new, y_new])
    lab = fs.kb(int(bar_kb * 1000), 0)
    for t in ax.texts:
        if t.get_text() == lab and hasattr(t, "xy"):
            t.xy = (x_end_kb, y_new)
            t.set_position((3.0, 0.0))
            t.set_ha("left")
            t.set_va("center")


def evidence_column(ax, rows_d: pd.DataFrame, y_of: dict):
    trl = blended_transform_factory(ax.transAxes, ax.transData)
    out = []
    for r in rows_d.itertuples():
        word = EVIDENCE_WORD[r.evidence]
        txt = word if r.evidence in ("reference", "projection_only") else f"{word} ({int(r.shared_anchors)})"
        ax.annotate(txt, (1, y_of[r.row]), xycoords=trl, xytext=(6, 0), textcoords="offset points", ha="left",
                    va="center")
        out.append(dict(evidence_printed=txt))
    return out


def scale_bar_kb(span_kb: float) -> int:
    return max(b for b in SCALE_BARS_KB if b <= span_kb / 4)


def draw_positional(ax, dp: pd.DataFrame, span_kb: float):
    rows_d = dp[dp.feature == "row"].sort_values("row")
    ids = list(rows_d.row)
    rows = array_rows(dp, ids)
    links = links_of(dp, ids)
    iv = dp[dp.feature == "bracketed interval"].iloc[0]
    if int(iv.n_candidates) != 0:
        raise ValueError("the bracketed interval holds a candidate: the label would be wrong")
    ih = ids.index(iv.row)
    bar = scale_bar_kb(span_kb)
    fs.array_plot(ax, rows, links, scale_bar_bp=int(bar * 1000),
                  interval=(ih, int(iv.start), int(iv.end), f"no candidate in {fs.kb(iv.interval_len_bp, 0)}"))
    for t in ax.texts:                                       # the interval label: secondary text, as in Fig 5C
        if t.get_text().startswith("no candidate"):
            t.set_color(fs.N700)
    move_scale_bar(ax, bar, span_kb, len(rows))
    ax.set_xlim(-0.01 * span_kb, span_kb * 1.01)
    ax.set_ylim(len(rows) - 1 + BELOW_ROWS + 0.45, -0.6)
    ev = evidence_column(ax, rows_d, {r: i for i, r in enumerate(ids)})
    # a named-type locus that is a minority among unnamed loci is pointed out (one box among many; Fig 5C)
    ref_i = ids.index(rows_d[rows_d.evidence == "reference"].row.iloc[0])
    ref = rows[ref_i]
    fams = [f for _a, _b, f in ref.loci]
    named = [lc for lc in ref.loci if lc[2] != "oaf"]
    if named and len(named) < len(fams) / 2:
        for a0, b0, fam in named:
            mid = (a0 + b0) / 2
            xm = ((ref.end_bp - mid) if ref.reversed else (mid - ref.start_bp)) / 1e3     # as array_plot draws it
            fs.direct_label(ax, xm, ref_i, fs.FAMILY[fam].label, dx_pt=-3.0, dy_pt=1.5 * MM_PT + 4.5,
                            ha="right", va="bottom")
            FM.leader(ax, xm, ref_i, -2.2, 1.5 * MM_PT + 4.8, shrink_pt=1.5 * MM_PT + 0.6)
    return rows, ev, bar


def draw_other(ax, d: pd.DataFrame, span_kb: float):
    rows, panels, recs = [], [], []
    for p in OTHER:
        dp = d[d.panel == p]
        for r in dp[dp.feature == "row"].sort_values("row").itertuples():
            panels.append((p, r.row))
    sub = []
    for k, (p, r) in enumerate(panels):
        x = d[(d.panel == p) & (d.row == r)].copy()
        x["row"] = k
        x["src_panel"] = p
        sub.append(x)
    dd = pd.concat(sub, ignore_index=True)
    ids = list(range(len(panels)))
    rows = array_rows(dd, ids)
    same = {k: panels[k][0] for k in ids}
    links = links_of(dd, ids, same)
    bar = scale_bar_kb(span_kb)
    fs.array_plot(ax, rows, links, scale_bar_bp=int(bar * 1000))
    move_scale_bar(ax, bar, span_kb, len(rows))
    ax.set_xlim(-0.01 * span_kb, span_kb * 1.01)
    ax.set_ylim(len(rows) - 1 + BELOW_ROWS + 0.45, -0.6)
    rows_d = dd[dd.feature == "row"].sort_values("row")
    ev = evidence_column(ax, rows_d, {r: r for r in ids})
    labels = []
    for k, rw in enumerate(rows):
        lab = type_label(dd[(dd.row == k) & (dd.feature == "family locus")])
        x_end = (rw.end_bp - rw.start_bp) / 1e3
        ax.annotate(lab, (x_end, k), xytext=(4, 0), textcoords="offset points", ha="left", va="center")
        labels.append(lab)
    return dd, rows, ev, labels, bar


def main():
    fs.use()
    d = figio.load("fig_s6_synteny_rows")
    pos = figio.load("synteny_groups_positional").set_index("synteny_group")
    out = figio.outdir()
    panels = list(dict.fromkeys(d.panel))
    assert panels == list(POSITIONAL) + list(OTHER), panels
    for g in POSITIONAL:                                    # two genera with positional evidence (A-C)
        gen = set(str(pos.loc[g, "genera_positional_OAF"]).split(";"))
        assert len(gen) >= 1 and "Taenia" in gen, (g, gen)
    check_table(d)

    # ---- layout
    n_rows = {p: int((d[(d.panel == p) & (d.feature == "row")]).shape[0]) for p in POSITIONAL}
    n_d = int(d[d.panel.isin(OTHER) & (d.feature == "row")].shape[0])
    unit_h = {p: (n + BELOW_ROWS + 0.45 + 0.6 - 1) * PITCH for p, n in n_rows.items()}
    unit_h["D"] = (n_d + BELOW_ROWS + 0.45 + 0.6 - 1) * PITCH
    body = sum(HEAD_MM + h + GAP_MM for h in unit_h.values())
    height = int(5 * np.ceil((TOP_MM + body + KEY_MM) / 5))
    fig, _ = fs.figure(fs.W2, height, rows=0)
    x0, w = LABEL_MM, WIDTH_MM - LABEL_MM - EVID_MM
    y = TOP_MM
    axes, recs = {}, []
    for p in list(POSITIONAL) + ["D"]:
        y += HEAD_MM
        axes[p] = mm_axes(fig, x0, y, w, unit_h[p], height)
        y += unit_h[p] + GAP_MM
    # ---- A-C
    for k, p in enumerate(POSITIONAL):
        dp = d[d.panel == p]
        span = float((dp[dp.feature == "row"].win_end - dp[dp.feature == "row"].win_start + 1).max()) / 1e3
        rows, ev, bar = draw_positional(axes[p], dp, span)
        head = head_of(dp)
        fs.row_heading(axes[p], head)
        recs.append(dict(panel="ABC"[k], group=p, feature="head", head=head, scale_bar_kb=bar))
        for r, e in zip(dp[dp.feature == "row"].sort_values("row").itertuples(), ev):
            recs.append(dict(panel="ABC"[k], group=p, feature="row", tag=r.tag, sequence=r.sequence, contig=r.contig,
                             evidence=r.evidence, shared_anchors=r.shared_anchors, **e))
    # ---- D: one panel, one scale
    sub = d[d.panel.isin(OTHER) & (d.feature == "row")]
    span = float((sub.win_end - sub.win_start + 1).max()) / 1e3
    lab_room = span * 27.0 / (w - 27.0)                     # 27 mm for the type label right of the longest track
    dd, rows_dd, ev, labels, bar = draw_other(axes["D"], d, span + lab_room)
    fs.row_heading(axes["D"], "Arrays without positional evidence in a second genus")
    recs.append(dict(panel="D", feature="head", head="Arrays without positional evidence in a second genus",
                     scale_bar_kb=bar))
    for r, e, lab in zip(dd[dd.feature == "row"].sort_values("row").itertuples(), ev, labels):
        recs.append(dict(panel="D", group=r.src_panel, feature="row", tag=r.tag, sequence=r.sequence,
                         contig=r.contig, evidence=r.evidence, shared_anchors=r.shared_anchors, type_label=lab, **e))
    # ---- evidence head (once, bold) above panel A's evidence column
    trh = fs.geometry.y_points_from_axes(axes["SG001"], 1.0, x_data=False)
    axes["SG001"].text(1.0 + (EVID_MM - 1.6) / w, 2.0, "Positional evidence (anchor genes, n)", transform=trh,
                       ha="right", va="bottom", fontweight="bold")
    # ---- key (marks as drawn; the family key one entry per colour)
    fams = [f for f in fs.FAMILY_ORDER if f in {fs.family_of(x).key for x in d[d.feature == "family locus"].family}]
    seen, fam_h = set(), []
    for f in fams:
        kl = fs.names.key_label(f)
        if kl in seen:
            continue
        seen.add(kl)
        fam_h.append(BarHandle(fs.FAMILY[f].colour, kl, 3.0, 1.5))
    handles = [TickHandle("anchor gene"),
               Line2D([], [], color=fs.N300, linewidth=fs.LW_HAIR, label="same orthogroup"),
               Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="gene in the interval"),
               Rectangle((0, 0), 1, 1, facecolor=fs.tint(fs.BLUE, 0.25), edgecolor="none", linewidth=0,
                         label="bracketed interval")] + fam_h + [fs.reversed_handle()]
    fs.legend(fig, handles, where="lower center", ncol=5)
    letters = fs.panel_letters([axes[p] for p in list(POSITIONAL) + ["D"]])
    x_l = min(t.get_position()[0] for t in letters)          # one left edge for every letter
    for t in letters:
        t.set_x(x_l)
    plotted = pd.concat([d.assign(panel_letter=d.panel.map(
        {**{p: "ABC"[i] for i, p in enumerate(POSITIONAL)}, **{p: "D" for p in OTHER}})), pd.DataFrame(recs)],
        ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
