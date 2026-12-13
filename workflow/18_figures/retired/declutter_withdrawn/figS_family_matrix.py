#!/usr/bin/env python3
"""`s_family_matrix`: the full species x class matrix of the FnIII-like oncosphere-antigen family (OAF) - moved out of
the family figure in the declutter round (DECLUTTER.md); drawing code and assertions are those of the former panel A.

One panel: species (rows, grouped under category heads of the seven species groups) x class (six named-type columns
with colour blocks, 'OAF, unnamed', all OAF models, mixed, oncA-like only) of printed counts of annotated gene models
(no colour scale); genome search (presence only: dot = detected, grey 0 = not detected); BUSCO completeness as dots on a
0-100 axis. 0 = not detected (grey), dash = no gene set, hatch = not assessed, open diamond = undecided (M. corti),
small triangle = D. caninum searched after removal of the T. multiceps contigs (defined in the legend). One key of five
entries. Counts are the frozen membership, asserted equal to the VERSION record, to named_type_counts and to the
rendered family-complement table (ts_complement). The reads/assembly dosage line and the held-out specificity are in
the legend and tables.
Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_family_matrix.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import json  # noqa: E402
import re  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerBase  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import marks as FM  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_family_matrix"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_family_matrix"
HEIGHT_MM = 180
MM_PT = 72 / 25.4

# ============================================================================================ layout (mm)
# one grid over the page: row 1 (A | B), row 2 (C)
ROWS_MM = [134.0, 46.0]
COLS_MM = [116.0, 54.0]
# panel A inside its cell: axes left edge, top of the first matrix row (from the cell's top), row pitch
A_LEFT_MM, A_TOP_MM, ROW_MM = 39.0, 26.5, 3.6
# panel B inside its cell; B's plot + key sub-figure ends at B_KEY_BOTTOM_MM, held-out lines and group key below
B_LEFT_MM, B_TOP_MM, B_W_MM, B_H_MM = 16.0, 9.0, 35.0, 35.0
B_KEY_BOTTOM_MM = 75.0
# panel C inside row 2: strips (left edge of the first, width, gap), axes top, mm per row unit
C_LEFT_MM, C_W_MM, C_GAP_MM, C_TOP_MM, C_UNIT_MM = 23.0, 44.5, 4.2, 15.0, 8.0

# matrix columns: x centres in mm from the left edge of the cells (data unit of the matrix axes = 1 mm)
PITCH = 5.5
TYPE_COLS = [("18k", ("18K",)), ("16k", ("16K",)), ("45w", ("45W_d1", "45W_d2")), ("tso31", ("Tso31_d1", "Tso31_d2")),
             ("eg95", ("EG95",)), ("oncb", ("oncB",)), ("oaf", ("divergent_unnamed",))]
NT_COLS = {"18k": "genes_18K", "16k": "genes_16K", "45w": "genes_45W", "tso31": "genes_Tso31", "eg95": "genes_EG95",
           "oncb": "genes_oncB", "oaf": "genes_OAF_divergent"}
COUNT_COLS = ["all OAF models", "of which mixed", "oncA-like only"]
X_TYPE = [PITCH / 2 + PITCH * i for i in range(7)]
X_COUNT = [7 * PITCH + 1.5 + PITCH / 2 + PITCH * i for i in range(3)]
X_GENOME = 10 * PITCH + 3.0 + PITCH / 2
COMP_X0, COMP_W = 11 * PITCH + 4.5, 10.0         # completeness axis: 0-100 % over [COMP_X0, COMP_X0 + COMP_W]
A_W = COMP_X0 + COMP_W
# colour blocks: (family class, first column, last column); the pairs that share a colour are one block
BLOCKS = [("18k", 0, 0), ("16k", 1, 1), ("45w", 2, 3), ("eg95", 4, 5), ("oaf", 6, 6)]
TAENIID_GROUPS = ("taenia", "taeniidae_other")


def _cx(v):
    return COMP_X0 + 0.5 + (COMP_W - 1.0) * float(v) / 100.0


def table_file(stem: str):
    """a rendered table (final first, then draft) - read only to assert that the figure shows its values"""
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d / f"{stem}.tsv"
        if p.exists():
            return p
    return None


# ============================================================================================= panel A data
def type_label(k):
    return fs.FAMILY[k].label


def data_a():
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    loci = figio.load("family_loci_membership", dtype=str, keep_default_na=False)
    version = json.loads(figio.path("freeze_version").read_text())
    nt = figio.load("named_type_counts").set_index("assembly_tag")
    ex = figio.load("extra_species_counts")
    comp = figio.load("geneset_completeness").set_index("species_tag")
    mc = figio.load("mcorti_candidates")
    sv = figio.load("structure_verdict").set_index("question")
    cons = figio.load("key_numbers_r2_conservation").set_index("name")

    # HANDOVER: freeze-2 counts -- every count of the frozen gene sets is read from the frozen membership itself and
    # checked against the VERSION record, the named-type table and the rendered family-complement table (below)
    assert version["freeze_id"] == str(mem.freeze_id.iloc[0]), (version["freeze_id"], mem.freeze_id.iloc[0])
    frozen = {}
    for tag, rec in version["gene_counts_by_tag"].items():
        d = mem[mem.tag == tag]
        o = d[d.in_OAF == "True"]
        f = dict(OAF=len(o), mixed=int((d.count_class == "OAF_oncA_mixed").sum()),
                 oncA_like_only=int((d.count_class == "oncA_like_only").sum()))
        assert f["OAF"] == int(rec["OAF"]) and f["mixed"] == int(rec["OAF_oncA_mixed"]) and \
            f["oncA_like_only"] == int(rec["oncA_like_only"]), (tag, f, rec)
        calls = o.named_type_call.value_counts().to_dict()
        unknown = set(calls) - {c for _k, cs in TYPE_COLS for c in cs}
        assert not unknown, (tag, unknown)
        for k, cs in TYPE_COLS:
            f[k] = int(sum(calls.get(c, 0) for c in cs))
        assert sum(f[k] for k, _ in TYPE_COLS) == f["OAF"], (tag, f)
        if tag in nt.index:          # the module-10 named-type table agrees with the freeze
            for k, col in NT_COLS.items():
                assert int(nt.loc[tag, col]) == f[k], (tag, k, nt.loc[tag, col], f[k])
        frozen[tag] = f
    assert frozen["tsol_wbps"]["OAF"] == int(fs.numbers.value("oaf_members__tsol_wbps"))
    assert frozen["tsol_wbps"]["mixed"] == int(fs.numbers.value("oaf_oncA_mixed__tsol_wbps"))

    # gene sets: frozen ones (T. solium: the WBPS19 gene set) and the round-1 extra gene sets
    gs = {}
    for tag in frozen:
        if tag == "tsol_gb":
            continue                 # GenBank annotation of T. solium: in the family-complement table
        gs.setdefault(S.species_entry(tag).key, []).append(("freeze", tag))
    xp = ex[ex.level == "proteome"]
    for r in xp.itertuples():
        gs.setdefault(S.species_entry(r.tag).key, []).append(("extra", r.tag))
    # genome search (presence only): frozen loci and the genome-only searches
    gen = {}
    lo = loci.assign(o=loci.in_OAF == "True").groupby("tag").o.sum()
    for tag, n in lo.items():
        k = S.species_entry(tag).key
        gen[k] = gen.get(k, 0) + int(n)
    gx = ex[ex.level == "genome"]
    for r in gx.itertuples():
        if r.tag == "dcan" and r.assembly_or_annotation != "primary_excluding_contaminant_contigs":
            continue                 # D. caninum: the search after removal of the T. multiceps contigs
        k = S.species_entry(r.tag).key
        gen[k] = gen.get(k, 0) + int(r.OAF_total)
    rows = [k for k in fs.SPECIES_ORDER if k in gs or k in gen]

    n_undecided = int(mc.gene_id.nunique())
    assert "undecided" in str(sv.loc["M_corti_candidates_primary", "verdict"])
    dcan_n = float(cons.loc["dcan_contaminant_contigs_n", "value"])
    dcan_bp = float(cons.loc["dcan_contaminant_contigs_bp", "value"])

    recs = []
    for k in rows:
        sets = gs.get(k, [])
        vals = {}
        if sets:
            per = []
            for src, tag in sets:
                if src == "freeze":
                    f = frozen[tag]
                    v = {"all OAF models": f["OAF"], "of which mixed": f["mixed"],
                         "oncA-like only": f["oncA_like_only"]}
                    v.update({type_label(t): f[t] for t, _ in TYPE_COLS})
                else:
                    r = xp[xp.tag == tag].iloc[0]
                    v = {"all OAF models": int(r.OAF_total), "of which mixed": int(r.OAF_oncA_mixed),
                         "oncA-like only": int(r.oncA_only)}
                    # named types were not assigned in the extra gene sets: 0 where no OAF model, else not assessed
                    v.update({type_label(t): (0 if int(r.OAF_total) == 0 else np.nan) for t, _ in TYPE_COLS})
                per.append(v)
            for col in per[0]:
                xs = {(-1 if np.isnan(p[col]) else p[col]) for p in per}
                assert len(xs) == 1, (k, col, per)      # two annotations of one species (H. diminuta) agree
            vals = per[0]
        for col in [type_label(t) for t, _ in TYPE_COLS] + COUNT_COLS:
            if not sets:
                state, v = "no_gene_set", np.nan
            elif np.isnan(vals[col]):
                state, v = "not_assessed", np.nan
            elif vals[col] == 0:
                state, v = "not_detected", 0
            else:
                state, v = "count", vals[col]
            if k == "mcor" and col == "all OAF models":
                state = "undecided"
            recs.append(dict(panel="A", species=S.SPECIES[k].full, tag=k, column=col, value=v, state=state,
                             gene_set=";".join(t for _s, t in sets)))
        st = ("detected" if gen[k] > 0 else "not_detected") if k in gen else "not_assessed"
        recs.append(dict(panel="A", species=S.SPECIES[k].full, tag=k, column="genome search", value=np.nan,
                         state=st + ("_after_contaminant_removal" if k == "dcan" else "")))
        if not sets:
            cv, cst = np.nan, "no_gene_set"
        elif len(sets) == 1 and sets[0][1] in comp.index:
            cv, cst = float(comp.loc[sets[0][1], "busco_C"]), "value"
        else:
            cv, cst = np.nan, "not_assessed"
        recs.append(dict(panel="A", species=S.SPECIES[k].full, tag=k, column="BUSCO completeness (%)", value=cv,
                         state=cst))
    a = pd.DataFrame(recs)
    check_complement_table(a, frozen, xp)
    extra = dict(n_undecided=n_undecided, dcan_n=dcan_n, dcan_bp=dcan_bp, freeze_id=version["freeze_id"])
    return rows, a, extra


def check_complement_table(a, frozen, xp):
    """the rendered family-complement table (ts_complement) shows the same gene-model counts and named types"""
    p = table_file(figio_table_id("ts_complement"))
    if p is None:
        figio.note("ts_complement not rendered: equality with the matrix not checked")
        return
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    t = t[t.set.str.contains("gene set")]
    n = 0
    for r in t.itertuples():
        k = S.species_entry(r.species).key
        if k == "tsol" and "WBPS19" not in r.set:
            continue
        m = a[(a.tag == k)].set_index("column")
        for col, tc in (("all OAF models", "oaf"), ("of which mixed", "mixed"), ("oncA-like only", "onca")):
            tv = getattr(r, tc)
            want = 0 if tv.startswith("0") else int(tv.replace(",", ""))
            got = m.loc[col, "value"]
            assert int(got) == want, f"ts_complement {r.species} {r.set} {col}: table {tv} vs figure {got}"
        if re.search(r"type \d", r.types):
            tt = dict((lab.rsplit(" ", 1)[0], int(lab.rsplit(" ", 1)[1])) for lab in r.types.split("; "))
            for tk, _c in TYPE_COLS:
                lab = type_label(tk)
                assert int(np.nan_to_num(m.loc[lab, "value"])) == tt.get(lab, 0), (r.species, lab, tt)
        n += 1
    assert n >= 15, n
    figio.note(f"ts_complement ({p.parent.name}/{p.name}): {n} gene-set rows equal to the matrix")


def figio_table_id(key: str) -> str:
    m = pd.read_csv(figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv", sep="\t")
    return str(m.set_index("key").loc[key, "new_id"])


# ------------------------------------------------------------------------------------- dosage (reads / assembly)
def data_dosage():
    """OAF sequence in the reads relative to the assembled loci, one estimator (25-mers over merged locus spans) for
    the four species with reads; usable runs only. # HANDOVER: OAF dosage ratio keys (until the canonical keys exist:
    r2_family_dosage_kmer_all_species.tsv, whose comparator rows equal r2_xsp_family_dosage.tsv)."""
    k = figio.load("family_dosage_kmer_all_species")
    x = figio.load("xsp_family_dosage")
    sel = (k.family_class == "OAF_member") & (k.subset == "all loci")
    ks = k[sel]
    xs = x[(x.family_class == "OAF_member") & (x.subset == "all loci")]
    m = xs.merge(ks, on=["species", "run"], suffixes=("_x", "_k"))
    assert len(m) == len(xs) and np.allclose(m.sequence_dosage_rel_assembly_x, m.sequence_dosage_rel_assembly_k)
    u = ks[ks.run_usable.astype(str) == "True"]
    rows = []
    for sp in ("tsol", "tsag", "tasi", "tmul"):
        d = u[u.species == sp]
        assert len(d), sp
        rows.append(dict(panel="A", feature="OAF sequence in reads / assembled (25-mers, usable runs)", tag=sp,
                         species=S.SPECIES[sp].full, n_runs=len(d), runs=";".join(d.run),
                         dosage_lo=float(d.sequence_dosage_rel_assembly.min()),
                         dosage_hi=float(d.sequence_dosage_rel_assembly.max()), n_loci=int(d.n_loci.iloc[0])))
    excl = ks[(ks.run_usable.astype(str) != "True")]
    for r in excl.itertuples():
        figio.note(f"dosage: run {r.run} ({r.species}) not usable (excluded from the range)")
    return pd.DataFrame(rows)


# ============================================================================================= panel A draw
class TextHandle:
    """key entry whose mark is a printed character (the grey '0' of a not-detected cell)"""
    def __init__(self, char, colour, label):
        self.char, self.colour, self._label = char, colour, label

    def get_label(self):
        return self._label


class _HandlerText(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs_, trans):
        return [Text(x0 + w / 2, y0 + h / 2, orig.char, ha="center", va="center", color=orig.colour,
                     transform=trans)]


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


FM.HANDLER_MAP.setdefault(TextHandle, _HandlerText())
FM.HANDLER_MAP.setdefault(BarHandle, _HandlerBar())


def draw_a(ax, rows, a):
    nr = len(rows)
    ax.set_xlim(0, A_W)
    ax.set_ylim(nr, 0)
    ri = {k: i for i, k in enumerate(rows)}
    na = S.CELL_STATES["not_assessed"]
    colx = {type_label(t): x for (t, _), x in zip(TYPE_COLS, X_TYPE)}
    colx.update(dict(zip(COUNT_COLS, X_COUNT)))
    colx["genome search"] = X_GENOME
    dx_digits = 1.2                      # digits right-aligned 1.2 mm right of the column centre
    for r in a[a.column != "BUSCO completeness (%)"].itertuples():
        y = ri[r.tag] + 0.5
        x = colx[r.column]
        if r.column == "genome search":          # presence only: a mark, never a number
            if r.state.startswith("detected"):
                fs.dots(ax, [x], [y], colour=fs.INK, size=fs.MS_DENSE)
            elif r.state.startswith("not_detected"):
                fs.dots(ax, [x], [y], colour=fs.N500, filled=False, size=fs.MS_DENSE)
                if r.state.endswith("contaminant_removal"):
                    fs.dots(ax, [x + 2.6], [y], colour=fs.INK, marker="v", size=fs.MS_DENSE)
            elif r.state == "not_assessed":
                ax.add_patch(Rectangle((x - 2.1, y - 0.36), 4.2, 0.72, **na.patch_kw()))
            else:
                raise ValueError(r.state)
        elif r.state == "count":
            ax.text(x + dx_digits, y, fs.num(r.value), ha="right", va="center")
        elif r.state in ("not_detected", "undecided"):
            if r.state == "undecided":
                fs.class_dots(ax, [x - 3.4], [y], "undecided", size=fs.MS)
            ax.text(x + dx_digits, y, "0", ha="right", va="center", color=fs.N700)
        elif r.state == "not_assessed":
            ax.add_patch(Rectangle((x - 2.1, y - 0.36), 4.2, 0.72, **na.patch_kw()))
        elif r.state == "no_gene_set":
            ax.plot([x - 0.8, x + 0.8], [y, y], color=fs.N700, linewidth=fs.LW_CTX, solid_capstyle="butt")
        else:
            raise ValueError(r.state)
    # completeness: dots on a 0-100 % axis drawn under the column
    for r in a[a.column == "BUSCO completeness (%)"].itertuples():
        y = ri[r.tag] + 0.5
        if r.state == "value":
            fs.dots(ax, [_cx(r.value)], [y], colour=fs.INK, size=fs.MS_DENSE)
        elif r.state == "not_assessed":
            ax.add_patch(Rectangle((_cx(50) - 2.1, y - 0.36), 4.2, 0.72, **na.patch_kw()))
        else:
            ax.plot([_cx(50) - 0.8, _cx(50) + 0.8], [y, y], color=fs.N700, linewidth=fs.LW_CTX,
                    solid_capstyle="butt")
    trb = fs.geometry.y_points(ax, nr)
    ax.plot([_cx(0), _cx(100)], [-1.0, -1.0], transform=trb, color=fs.INK, linewidth=fs.LW_AXIS,
            solid_capstyle="butt", clip_on=False)
    for v in (0, 50, 100):
        ax.plot([_cx(v), _cx(v)], [-1.0, -3.0], transform=trb, color=fs.INK, linewidth=fs.LW_AXIS, clip_on=False)
    fs.declare_number(100, source="upper end of the completeness scale (per cent of complete BUSCO genes)")
    fs.declare_number(50, source="middle tick of the completeness scale (per cent)")
    ax.text(_cx(0), -4.0, "0", transform=trb, ha="center", va="top")
    ax.text(_cx(100), -4.0, "100", transform=trb, ha="center", va="top")
    ax.text(_cx(100) + 0.5, -13.0, "BUSCO completeness (%)", transform=trb, ha="right", va="top")
    # light guide lines between species groups (the strip between names and cells carries the groups)
    runs = fs.matrix._group_runs(rows)
    for _g, a_, _b in runs[1:]:
        ax.plot([0, A_W], [a_, a_], color=fs.N200, linewidth=fs.LW_HAIR, zorder=0)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0)
    ax.set_xticks([])
    ax.set_yticks(np.arange(nr) + 0.5)
    fs.set_species_labels(ax.yaxis, rows)
    group_strip(ax, rows)
    # colour blocks over the type columns; the pairs that share a colour are joined under one block
    trt = fs.geometry.y_points_from_axes(ax, 1.0)
    for fam, i0, i1 in BLOCKS:
        x0, x1 = X_TYPE[i0] - PITCH / 2 + 0.35, X_TYPE[i1] + PITCH / 2 - 0.35
        FM.family_cell(ax, x0, 1.5 * MM_PT, x1 - x0, 2.0 * MM_PT, fam, transform=trt, clip_on=False)
    heads = [type_label(t) for t, _ in TYPE_COLS] + COUNT_COLS + ["genome search", "completeness"]
    pos = X_TYPE + X_COUNT + [X_GENOME, COMP_X0 + COMP_W / 2]
    hs = fs.column_heads(ax, pos, heads, top=True, gap_pt=4.3 * MM_PT, rotate=True)
    return hs


def group_strip(ax, rows):
    """species-group strip between the names and the cells: one block per run of a group (registry colours)"""
    tr = fs.geometry.x_points_from_axes(ax, 0.0)
    w, g = 1.6 * MM_PT, 1.2 * MM_PT
    for gk, a_, b_ in fs.matrix._group_runs(rows):
        grp = S.GROUP[gk]
        ax.add_patch(Rectangle((-(g + w), a_ + 0.08), w, (b_ - a_) - 0.16, facecolor=grp.colour, edgecolor=grp.edge,
                               linewidth=grp.edge_lw, transform=tr, clip_on=False, zorder=3))
    ax.tick_params(axis="y", pad=g + w + 2.0)


def bracket_head(ax, hs):
    """'annotated gene models (not a family size)' over the ten count columns, above every rotated head"""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    top_px = max(t.get_window_extent(r).y1 for t in hs[:10])
    ax_top = ax.get_window_extent(r).y1
    off = (top_px - ax_top) / fig.dpi * 72 + 2.0
    return fs.bracket_heads(ax, [(0.0, X_COUNT[-1] + PITCH / 2, "annotated gene models (not a family size)")],
                            top=True, offset_pt=off)


def handles_a(rows, extra):
    na = S.CELL_STATES["not_assessed"]
    dcan = (f"after removal of {fs.num(extra['dcan_n'])} contigs\n({fs.kb(extra['dcan_bp'])}) of "
            + fs.species("tmul") + " sequence")
    hs = [TextHandle("0", fs.N700, "not detected"),
          Line2D([], [], color=fs.N700, linewidth=fs.LW_CTX, label="no gene set"),
          Rectangle((0, 0), 1, 1, **na.patch_kw(), label="not assessed"),
          Line2D([], [], label=f"undecided by sequence and by\npredicted structure "
                               f"({fs.num(extra['n_undecided'])} gene models)", **fs.FAMILY["undecided"].marker_kw()),
          Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS_DENSE),
                 markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                 label="genome search: detected"),
          Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS_DENSE, False),
                 markerfacecolor=fs.WHITE, markeredgecolor=fs.N500, markeredgewidth=0.75,
                 label="genome search: not detected"),
          Line2D([], [], linestyle="none", marker="v", markersize=fs.shape_size("v", fs.MS_DENSE),
                 markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=dcan)]
    # A's key holds every mark of the matrix (the genome-search marks included); the species-group strip has its
    # own key at the same height in the right column, level with this one (QA editor: not under B's lines)
    return [hs[i] for i in (0, 1, 2, 4, 3, 6, 5)], []


def handles_groups(rows):
    """key of the species-group strip: one swatch per group present, registry order (fs.group_key_handles; seven
    distinct neutral steps, STYLE_AMENDMENTS 14); the genus name italic"""
    out = fs.group_key_handles(rows)
    for h in out:
        if h.get_label() == "Taenia":
            h.set_label(r"$\mathit{Taenia}$")
    return out


