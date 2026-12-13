#!/usr/bin/env python3
"""`family`: the FnIII-like oncosphere-antigen family (OAF) - where it is found.

A  species x class matrix of printed counts of annotated gene models (no colour scale): six named-type columns with
   colour blocks (pairs that share a colour under one block), 'OAF, unnamed', all OAF models, mixed, oncA-like only;
   genome search (presence only); BUSCO completeness as dots on a 0-100 axis. 0 = not detected (grey), dash = no gene
   set, hatch = not assessed, open diamond = undecided (M. corti). Species-group strip between names and cells, the
   group names in the key. One line under the matrix: the OAF sequence in the reads relative to the assembly for the
   four species with reads (counts are not family sizes).
B  detection limit: pooled recall of simulated units against simulated divergence (Clopper-Pearson 95 %), the
   expected divergence at the Taeniidae-Mesocestoididae and Taeniidae-Hymenolepididae splits (lines with their values
   under the axis), the inter-quartile range of rates; held-out specificity as k/n with the one-sided 95 % bound.
C  the three T. multiceps arrays with positional evidence above the bracketed, empty H. microstoma interval.

Counts are the frozen membership (config/frozen, read through the registry rows family_membership /
family_loci_membership) and are asserted equal to the VERSION record, to named_type_counts and to the rendered
family-complement table (ts_complement); held-out specificity is asserted equal to the rendered ts_boundary table.
Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B fig5_family.py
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

FIG_KEY = "family"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "family"
HEIGHT_MM = 205
MM_PT = 72 / 25.4

# ============================================================================================ layout (mm)
# one grid over the page: row 1 (A | B), row 2 (C)
ROWS_MM = [150.0, 55.0]
COLS_MM = [113.0, 57.0]
A_KEYS_MM = 17.0                 # the species-group key in its own band under A's states key
# panel A inside its cell: axes left edge, top of the first matrix row (from the cell's top), row pitch
A_LEFT_MM, A_TOP_MM, ROW_MM = 39.0, 26.5, 3.6
# panel B inside its cell; B's plot + key sub-figure ends at B_KEY_BOTTOM_MM, held-out lines and group key below
B_LEFT_MM, B_TOP_MM, B_W_MM, B_H_MM = 20.0, 9.0, 35.0, 35.0
B_KEY_BOTTOM_MM = 75.0
# panel C inside row 2: strips (left edge of the first, width, gap), axes top, mm per row unit
C_LEFT_MM, C_W_MM, C_GAP_MM, C_TOP_MM, C_UNIT_MM = 23.0, 44.5, 4.2, 22.0, 8.0

# matrix columns: x centres in mm from the left edge of the cells (data unit of the matrix axes = 1 mm)
PITCH = 5.1
TYPE_COLS = [("18k", ("18K",)), ("16k", ("16K",)), ("45w", ("45W_d1", "45W_d2")), ("tso31", ("Tso31_d1", "Tso31_d2")),
             ("eg95", ("EG95",)), ("oncb", ("oncB",)), ("oaf", ("divergent_unnamed",))]
NT_COLS = {"18k": "genes_18K", "16k": "genes_16K", "45w": "genes_45W", "tso31": "genes_Tso31", "eg95": "genes_EG95",
           "oncb": "genes_oncB", "oaf": "genes_OAF_divergent"}
COUNT_COLS = ["all OAF models", "of which mixed", "oncA-like only"]
X_TYPE = [PITCH / 2 + PITCH * i for i in range(7)]
X_COUNT = [7 * PITCH + 1.5 + PITCH / 2 + PITCH * i for i in range(3)]
X_GENOME = 10 * PITCH + 2.0 + PITCH / 2
COMP_X0, COMP_W = 11 * PITCH + 3.0, 10.0         # completeness axis: 0-100 % over [COMP_X0, COMP_X0 + COMP_W]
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
    heads = [type_label(t) for t, _ in TYPE_COLS] + COUNT_COLS + ["genome search"]
    pos = X_TYPE + X_COUNT + [X_GENOME]          # the completeness column is named by its axis title under it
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
    dcan = "contaminant contigs removed"          # how many and how long: legend
    hs = [TextHandle("0", fs.N700, "not detected"),
          Line2D([], [], color=fs.N700, linewidth=fs.LW_CTX, label="no gene set"),
          Rectangle((0, 0), 1, 1, **na.patch_kw(), label="not assessed"),
          Line2D([], [], label=f"undecided ({fs.num(extra['n_undecided'])} gene models)",
                 **fs.FAMILY["undecided"].marker_kw()),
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


# ============================================================================================= panel B data
SPLITS = ("Taeniidae-Mesocestoididae", "Taeniidae-Hymenolepididae")
POOLED = "all_types:within_genus_orthologues"
HELDOUT_ROWS = [("i_leave_one_noncestode_species_out", "pooled over the 5 runs", "non-cestode species"),
                ("iii_outgroup_gene_sets_never_used", "pooled 5 outgroup gene sets", "outgroup gene sets"),
                ("iv_cestode_outside_Taeniidae_frozen", "pooled 5 non-taeniid cestode proteomes",
                 "non-taeniid cestodes")]


def data_b():
    rc = figio.load("recall_curve")
    rc = rc[rc.type == "all_OAF_core"].sort_values("subs_per_site").reset_index(drop=True)
    st = figio.load("recall_statement")
    st = st[(st.rate_basis == POOLED) & (st.level == "fnIII_unit")]
    iqr = st[st.interval_kind.str.startswith("IQR_of_pair_rates")]
    sp = {}
    for split in SPLITS:
        r = iqr[iqr.split == split].iloc[0]
        lo, hi = (float(x) for x in str(r.expected_subs_per_site_interval).split("-"))
        sp[split] = dict(expected=float(r.expected_subs_per_site), iqr_lo=lo, iqr_hi=hi, n_pairs=int(r.n_pairs),
                         recall_point=float(r.predicted_recall_point_isotonic), recall_lo=float(r.lo),
                         recall_hi=float(r.hi))
    hym = sp["Taeniidae-Hymenolepididae"]
    assert abs(hym["expected"] - float(fs.numbers.value("r2_recall_TaeHym_expected_subs_per_site"))) < 1e-9
    assert round(100 * hym["recall_point"]) == int(fs.numbers.value("r2_recall_TaeHym_point_pct"))
    # held-out specificity: k/n with the one-sided 95 % upper bound (Clopper-Pearson, from the table)
    # HANDOVER: held-out specificity key (until then the heldout_specificity table)
    h = figio.load("heldout_specificity")
    rows = []
    for analysis, item, label in HELDOUT_ROWS:
        r = h[(h.analysis == analysis) & (h.held_out_set == item)]
        assert len(r) == 1, (analysis, item)
        r = r.iloc[0]
        k, n = int(r.n_OAF_calls), int(r.n_units)
        rows.append(dict(panel="B", feature="held-out units called OAF", analysis=analysis, label=label, k=k, n=n,
                         upper95=float(r.upper95), upper95_pct=100 * float(r.upper95)))
    hd = pd.DataFrame(rows)
    check_boundary_table(hd)
    return rc, sp, hd


def check_boundary_table(hd):
    p = table_file(figio_table_id("ts_boundary"))
    if p is None:
        figio.note("ts_boundary not rendered: held-out specificity not checked against it")
        return
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    for r in hd.itertuples():
        frac = fs.frac(r.k, r.n)
        m = t[t.calls == frac]
        assert len(m) >= 1, f"ts_boundary has no row {frac}"
        assert any(abs(float(u) - r.upper95_pct) < 5e-4 for u in m.upper), (frac, list(m.upper), r.upper95_pct)
    figio.note(f"ts_boundary ({p.parent.name}/{p.name}): held-out specificity rows equal")


def bound_text(pct: float) -> str:
    """the one-sided upper bound in per cent, two significant digits ('0.12%')"""
    d = max(0, 1 - int(np.floor(np.log10(pct))))
    return f"{fs.num(pct, d)}%"


# ============================================================================================= panel B draw
def interval_light(ax, x, y, lo, hi):
    """computed interval drawn lighter than the data line: n500, 0.75 pt, 1.5-pt caps (A-058)"""
    x, y, lo, hi = map(np.atleast_1d, (x, y, lo, hi))
    ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt="none", ecolor=fs.N500, elinewidth=fs.LW_CTX, capsize=1.5,
                capthick=fs.LW_CTX, zorder=2)


def draw_b(ax, rc, sp):
    fs.declare_number(95, source="confidence level of the Clopper-Pearson intervals and of the one-sided upper "
                                 "bounds of held-out specificity (per cent)")
    c = fs.FAMILY["oaf"].colour
    x, y = rc.subs_per_site.to_numpy(float), 100 * rc.recall.to_numpy(float)
    hym, mes = sp["Taeniidae-Hymenolepididae"], sp["Taeniidae-Mesocestoididae"]
    fs.band(ax, hym["iqr_lo"], hym["iqr_hi"], None, orient="v")
    interval_light(ax, x, y, 100 * rc.recall_cp95_lo.to_numpy(float), 100 * rc.recall_cp95_hi.to_numpy(float))
    ax.plot(x, y, color=c, linewidth=fs.LW_DATA, zorder=3, clip_on=False)
    fs.class_dots(ax, x, y, "oaf", size=fs.MS_DENSE, zorder=4, clip_on=False)
    ax.set_xlim(-0.15, 5.15)
    ax.set_ylim(-4, 104)
    ax.spines["bottom"].set_bounds(0, 5)
    ax.spines["left"].set_bounds(0, 100)
    ax.set_xticks([0, 1, 2, 3, 4, 5])
    ax.set_xticklabels(["0", "1", "2", "", "4", "5"])
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel("Recall (%)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    # the two split divergences: lines through the plot, continued under the axis to their values
    tr = fs.geometry.y_points_from_axes(ax, 0.0)
    for s_, second, ha, dx in ((mes, True, "right", 0.06), (hym, False, "left", -0.06)):
        fs.ref_line(ax, s_["expected"], None, orient="v", second=second)
        ls = FM.DOT_REF if second else FM.DASH_REF
        ax.plot([s_["expected"]] * 2, [0, -12.5], transform=tr, color=fs.N500, linewidth=fs.LW_AXIS, linestyle=ls,
                clip_on=False, zorder=1.5)
        ax.text(s_["expected"] + dx, -12.5, fs.num(s_["expected"], 2), transform=tr, ha=ha, va="top")
    ax.set_xlabel("Simulated divergence\n(substitutions per site)", labelpad=12)


def handles_b():
    return [Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=FM.DOT_REF,
                   label="Mesocestoididae split"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=FM.DASH_REF,
                   label="Hymenolepididae split"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label="inter-quartile range"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_CTX, label="95% interval")]


def draw_heldout(ax, hd):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig = ax.get_figure(root=True)
    trp = fs.geometry.pt_transform(fig) + ScaledTranslation(0, 1, ax.transAxes)
    y = -1.0
    ax.text(0, y, "Held-out units called OAF", transform=trp, ha="left", va="top", fontweight="bold")
    y -= 10.5
    # one line per held-out set: short name, k/n; the one-sided 95% bounds are in the legend (light pass)
    r_ = fig.canvas.get_renderer()

    def wpt(t_):
        tt = ax.text(0, 0, t_)
        out = tt.get_window_extent(r_).width / fig.dpi * 72
        tt.remove()
        return out
    x_kn = max(wpt(r.label) for r in hd.itertuples()) + 6.0
    for r in hd.itertuples():
        ax.text(0, y, r.label, transform=trp, ha="left", va="top")
        ax.text(x_kn, y, fs.frac(r.k, r.n), transform=trp, ha="left", va="top")
        y -= 10.5


# ============================================================================================= panel C data
def data_c():
    t = figio.load("positional_absence_tracks")
    s = figio.load("positional_absence_summary")
    s = s[(s.target == "hmic") & (s.interval_status == "bracketed") & (s.row_kind == "requested")].set_index("group")
    g = figio.load("synteny_groups_positional").set_index("synteny_group")
    groups = [p for p in ("SG001", "SG023", "SG129") if p in set(t.panel)]
    assert groups == ["SG001", "SG023", "SG129"]
    out = []
    for sg in groups:
        p = t[t.panel == sg]
        tm, hm = p[p.track == "taeniid_reference"], p[p.track == "hmic"]
        genera = str(g.loc[sg, "genera_positional_OAF"]).split(";")
        fl = tm[tm.feature == "family_locus"]
        cls = [fs.family_of(str(x).split(":")[-1]) for x in fl.label]
        cls = [c for c in cls if c.key != "unassigned"]        # noFnIII loci are not family members
        n_named = sum(c.key != "oaf" for c in cls)
        named = [f for f in fs.FAMILY_ORDER if f in {c.key for c in cls} and f != "oaf"]
        if n_named > len(cls) / 2:                              # the head names what most loci are
            head = fs.names.key_label(named[0]).replace(" type", " array")
        else:
            head = "Array of unnamed OAF loci"
        if genera == ["Taenia"]:
            ev = r"$\mathit{Taenia}$ species"
        elif set(genera) == {"Taenia", "Echinococcus"}:
            ev = r"$\mathit{Taenia}$ and $\mathit{Echinococcus}$"
        else:
            raise ValueError(f"{sg}: unexpected genera {genera}")
        sm = s.loc[sg]
        out.append(dict(group=sg, tm=tm, hm=hm, head=head, evidence=ev, genera=";".join(genera),
                        n_loci=len(cls), n_named=n_named,
                        n_by_class=";".join(f"{fs.FAMILY[f].label}:{sum(c.key == f for c in cls)}"
                                            for f in fs.FAMILY_ORDER if any(c.key == f for c in cls)),
                        interval_len=float(sm.interval_len), n_left=int(sm.n_anchors_left),
                        n_right=int(sm.n_anchors_right), n_genes=int(sm.n_genes_overlapping),
                        n_cand=int(sm.n_candidates), n_fn3=int(sm.n_genes_fnIII_like_signal),
                        best6=float(sm.best_interval_6frame_bits),
                        taenia_species=str(g.loc[sg, "taenia_species_positional_OAF"]),
                        echinococcus_rows=str(g.loc[sg, "Echinococcus_positional_OAF"])))
        assert out[-1]["n_cand"] == 0 and out[-1]["n_fn3"] == 0
    return out


def draw_c(axes, pairs, label_ax):
    recs = []
    for j, (ax, P) in enumerate(zip(axes, pairs)):
        tm, hm = P["tm"], P["hm"]
        Wt = float(tm.win_end.iloc[0] - tm.win_start.iloc[0] + 1)
        Wh = float(hm.win_end.iloc[0] - hm.win_start.iloc[0] + 1)
        rev = bool(hm.flipped.iloc[0])

        def bp(x_kb, W, reverse):      # data are window-relative kb, already flipped; array_plot flips reversed rows
            return W - x_kb * 1e3 if reverse else x_kb * 1e3
        ta = tm[tm.feature == "anchor"].drop_duplicates("id")
        ha = hm[hm.feature == "anchor"].drop_duplicates("id")
        loci = []
        for r in tm[tm.feature == "family_locus"].itertuples():
            f = fs.family_of(str(r.label).split(":")[-1])
            if f.key == "unassigned":
                continue
            loci.append((bp(r.x_start_kb, Wt, False), bp(r.x_end_kb, Wt, False), f.key))
            recs.append(dict(panel="C", group=P["group"], track="T. multiceps", feature="family locus",
                             id=r.id, family_type=f.label, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb))
        loci.sort(key=lambda t_: t_[2] != "oaf")             # named-type loci drawn last, on top
        iv = hm[hm.feature == "interval"].iloc[0]
        genes = [(bp(r.x_start_kb, Wh, rev), bp(r.x_end_kb, Wh, rev))
                 for r in hm[hm.feature == "interval_gene"].itertuples()]
        rows = [fs.ArrayRow("tmul", "", 0, int(Wt), anchors=[bp((r.x_start_kb + r.x_end_kb) / 2, Wt, False)
                                                             for r in ta.itertuples()], loci=loci),
                fs.ArrayRow("hmic", "", 0, int(Wh), reversed=rev,
                            anchors=[bp((r.x_start_kb + r.x_end_kb) / 2, Wh, rev) for r in ha.itertuples()],
                            other_genes=genes)]
        links = []
        for og, x in ha.groupby("orthogroup"):
            y = ta[ta.orthogroup == og]
            for r1 in y.itertuples():
                for r2 in x.drop_duplicates("id").itertuples():
                    links.append((0, bp((r1.x_start_kb + r1.x_end_kb) / 2, Wt, False), 1,
                                  bp((r2.x_start_kb + r2.x_end_kb) / 2, Wh, rev)))
        a_bp, b_bp = bp(iv.x_start_kb, Wh, rev), bp(iv.x_end_kb, Wh, rev)
        fs.array_plot(ax, rows, links, scale_bar_bp=500000, interval=(1, a_bp, b_bp, ""))
        lower_scale_bar(ax, len(rows))
        # the interval label starts at the left end of the band (a centred label would run into the next pair)
        x_left = min(iv.x_start_kb, iv.x_end_kb)
        fs.direct_label(ax, x_left, 1, f"no candidate in {fs.kb(P['interval_len'], 0)}", dx_pt=0,
                        dy_pt=-(2.4 * MM_PT + 1), ha="left", va="top", secondary=True)
        # species names once, in the label column; the arrow of a reversed row stays in its fixed slot
        for txt in list(ax.texts):
            if txt.get_text().startswith("$\\mathit{"):
                if j > 0:
                    txt.remove()
                elif "Hymenolepis" in txt.get_text():
                    txt.set_text(r"$\mathit{Hymenolepis}$" + "\n" + r"$\mathit{microstoma}$")
                    txt.set_linespacing(1.05)
        # the minority named-type locus of an array of unnamed loci is pointed out (it is one box among many)
        if P["n_named"] and P["n_named"] < P["n_loci"] / 2:
            nl = [lc for lc in loci if lc[2] != "oaf"]
            for a0, b0, fam in nl:
                xm = (a0 + b0) / 2 / 1e3
                # a 0.8-pt white margin on each side, so that the named box does not run into the unnamed box
                # beside it (QA editor); the box itself is drawn again on top at its own width (>= 0.75 pt)
                fig_ = ax.get_figure(root=True)
                fig_.draw_without_rendering()
                w_pt = max(abs(ax.transData.transform((b0 / 1e3, 0))[0] - ax.transData.transform((a0 / 1e3, 0))[0])
                           / fig_.dpi * 72, 0.75)
                trl_ = fs.geometry.y_points(ax, 0)
                pt_per_kb = (ax.transData.transform((1.0, 0))[0] - ax.transData.transform((0.0, 0))[0]) \
                    / fig_.dpi * 72
                for half, fc, z in ((w_pt / 2 + 0.8, fs.WHITE, 6.15), (w_pt / 2, fs.FAMILY[fam].colour, 6.2)):
                    ax.add_patch(Rectangle((xm - half / pt_per_kb, -1.5 * MM_PT - (0.3 if z < 6.2 else 0)),
                                           2 * half / pt_per_kb, 3.0 * MM_PT + (0.6 if z < 6.2 else 0),
                                           facecolor=fc, edgecolor="none", linewidth=0, transform=trl_, zorder=z))
                fs.direct_label(ax, xm, 0, fs.FAMILY[fam].label, dx_pt=-3.0, dy_pt=1.5 * MM_PT + 4.5,
                                ha="right", va="bottom", leader=False)
                FM.leader(ax, xm, 0, -2.2, 1.5 * MM_PT + 4.8, shrink_pt=1.5 * MM_PT + 0.6)
        # head names the object; the evidence row says where the position is shared
        trh = fs.geometry.y_points_from_axes(ax, 1.0, x_data=False)
        ax.text(0, 6.0 + 9.6, P["head"], transform=trh, ha="left", va="bottom", fontweight="bold")
        ax.text(0, 6.0, P["evidence"], transform=trh, ha="left", va="bottom", color=fs.N700)
        recs += [dict(panel="C", group=P["group"], track="T. multiceps", feature="anchor", id=r.id,
                      orthogroup=r.orthogroup, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb) for r in ta.itertuples()]
        recs += [dict(panel="C", group=P["group"], track="Hymenolepis microstoma", feature="anchor", id=r.id,
                      orthogroup=r.orthogroup, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb) for r in ha.itertuples()]
        recs += [dict(panel="C", group=P["group"], track="Hymenolepis microstoma", feature="gene in the interval",
                      id=r.id, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb)
                 for r in hm[hm.feature == "interval_gene"].itertuples()]
        recs.append(dict(panel="C", group=P["group"], track="Hymenolepis microstoma", feature="bracketed interval",
                         id=iv.id, x_start_kb=iv.x_start_kb, x_end_kb=iv.x_end_kb,
                         interval_len_bp=P["interval_len"], n_anchors_left=P["n_left"],
                         n_anchors_right=P["n_right"], n_anchors=P["n_left"] + P["n_right"], n_genes=P["n_genes"],
                         n_candidates=P["n_cand"], n_genes_fnIII_like_signal=P["n_fn3"],
                         best_six_frame_bits=P["best6"], heading=P["head"], loci_by_class=P["n_by_class"],
                         n_family_loci=P["n_loci"], genera_positional=P["genera"],
                         taenia_species_positional=P["taenia_species"],
                         echinococcus_rows_positional=P["echinococcus_rows"], window_kb_tmul=Wt / 1e3,
                         window_kb_hmic=Wh / 1e3, hmic_reversed=rev))
    # row label of the evidence row (in the label column, level with the evidence lines)
    trl = fs.geometry.y_points_from_axes(axes[0], 1.0, x_data=False)
    axes[0].annotate("position\nshared by", (0, 0), xycoords=trl, xytext=(-4 - 10.0, 6.0),
                     textcoords="offset points", ha="right", va="bottom", color=fs.N700, linespacing=1.05)
    del label_ax
    return pd.DataFrame(recs)


def one_scale_c(axes):
    """QA editor: the three pairs on ONE horizontal scale (kb per mm), so that the one scale bar and the interval
    lengths compare across pairs; the bar is drawn once, under the first pair"""
    span = max(ax.get_xlim()[1] for ax in axes)
    for j, ax in enumerate(axes):
        ax.set_xlim(-0.01 * span / 1.01, span)
        if j == 0:
            continue
        y1 = 1 + (2.4 * MM_PT + 1 + 9.0 + 4.0) / (C_UNIT_MM * MM_PT)
        for ln in list(ax.lines):
            if np.allclose(np.asarray(ln.get_ydata(), float), y1) and len(ln.get_ydata()) == 2:
                ln.remove()
        for t in list(ax.texts):
            if hasattr(t, "xy") and abs(t.xy[1] - y1) < 1e-9:
                t.remove()


def lower_scale_bar(ax, n_rows):
    """array_plot puts the scale bar 0.65 row units under the last row, where the interval label stands: move it
    (bar and its label) under the interval label"""
    y0 = n_rows - 0.35
    y1 = n_rows - 1 + (2.4 * MM_PT + 1 + 9.0 + 4.0) / (C_UNIT_MM * MM_PT)
    for ln in ax.lines:
        yd = np.asarray(ln.get_ydata(), float)
        if len(yd) == 2 and np.allclose(yd, y0):
            ln.set_ydata([y1, y1])
    bar = [ln for ln in ax.lines if np.allclose(np.asarray(ln.get_ydata(), float), y1)]
    x_end = float(np.max(bar[0].get_xdata()))
    for t in ax.texts:
        if hasattr(t, "xy") and abs(t.xy[1] - y0) < 1e-9:
            t.xy = (x_end, y1)
            t.set_position((3.0, 0.0))
            t.set_ha("left")
            t.set_va("center")
    ax.set_ylim(c_bottom(), -0.6)


def handles_c():
    return [BarHandle(fs.INK, "anchor gene", 2.5, fs.LW_AXIS),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="gene in the interval"),
            Rectangle((0, 0), 1, 1, facecolor=fs.tint(fs.BLUE, 0.25), edgecolor="none", linewidth=0,
                      label="bracketed interval"),
            BarHandle(fs.FAMILY["18k"].colour, fs.names.key_label("18k"), 3.0, 1.5),
            BarHandle(fs.FAMILY["45w"].colour, fs.names.key_label("45w"), 3.0, 1.5),
            BarHandle(fs.FAMILY["oaf"].colour, fs.names.key_label("oaf"), 3.0, 1.5),
            fs.reversed_handle()]


# ===================================================================================================== layout
def mm_axes(sf, x_mm, y_top_mm, w_mm, h_mm):
    """an axes at fixed millimetres inside a sub-figure (outside the layout engine)"""
    fig = sf.get_figure(root=True)
    fig.draw_without_rendering()
    bb = sf.bbox
    W, H = bb.width / fig.dpi * 25.4, bb.height / fig.dpi * 25.4
    ax = sf.add_axes((x_mm / W, 1 - (y_top_mm + h_mm) / H, w_mm / W, h_mm / H))
    ax.set_in_layout(False)
    return ax


def c_bottom():
    """lower y limit of a strip of C (row units): the scale bar sits under the interval label"""
    y1 = 1 + (2.4 * MM_PT + 1 + 9.0 + 4.0) / (C_UNIT_MM * MM_PT)
    return y1 + 2.0 / C_UNIT_MM + 0.05


def main():
    figio.require_report("reads_locus")   # the dosage line reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    rows, a, extra = data_a()
    dos = data_dosage()
    rc, sp, hd = data_b()
    pairs = data_c()
    out = figio.outdir()

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    gs = fig.add_gridspec(2, 2, height_ratios=ROWS_MM, width_ratios=COLS_MM, hspace=0, wspace=0, left=0, right=1,
                          bottom=0, top=1)
    sfa = fig.add_subfigure(gs[0, 0])
    sfb = fig.add_subfigure(gs[0, 1])
    sfc = fig.add_subfigure(gs[1, :])
    # ---- A: matrix, the line on counts and reads under it, its key below
    nr = len(rows)
    sfa_top, sfa_bot = sfa.subfigures(2, 1, height_ratios=[ROWS_MM[0] - A_KEYS_MM, A_KEYS_MM], hspace=0)
    ax_top = mm_axes(sfa_top, A_LEFT_MM - 2.0, 1.0, 2.0, 1.0)      # top of the head band: the panel letter's anchor
    ax_top.axis("off")
    ax_a = mm_axes(sfa_top, A_LEFT_MM, A_TOP_MM, A_W, nr * ROW_MM)
    fs.subpanel(ax_top, of=ax_a)
    hs = draw_a(ax_a, rows, a)
    bracket_head(ax_a, hs)
    # the dosage sentence that stood under the matrix is in the legend now (light pass); A's two keys under A
    h_states, h_genome = handles_a(rows, extra)
    fs.legend(sfa_top, h_states, where="lower center", ncol=2)
    fs.legend(sfa_bot, handles_groups(rows), where="lower center", ncol=2, title="Species-group strip")
    # ---- B: recall curve and its key; held-out specificity; the key of A's species-group strip at the bottom
    sfb1, sfb2 = sfb.subfigures(2, 1, height_ratios=[B_KEY_BOTTOM_MM, ROWS_MM[0] - B_KEY_BOTTOM_MM], hspace=0)
    ax_b = mm_axes(sfb1, B_LEFT_MM, B_TOP_MM, B_W_MM, B_H_MM)
    draw_b(ax_b, rc, sp)
    fs.legend(sfb1, handles_b(), where="lower center", ncol=1)
    ax_h = mm_axes(sfb2, B_LEFT_MM - 12.0, 1.5, COLS_MM[1] - B_LEFT_MM + 10.0, 20.0)
    fs.subpanel(ax_h, of=ax_b)
    draw_heldout(ax_h, hd)
    # ---- C
    ax_ctop = mm_axes(sfc, C_LEFT_MM - 2.0, C_TOP_MM - 12.0, 2.0, 1.0)      # top of the head lines: the letter's anchor
    ax_ctop.axis("off")
    axes_c = []
    for j in range(3):
        axc = mm_axes(sfc, C_LEFT_MM + j * (C_W_MM + C_GAP_MM), C_TOP_MM, C_W_MM, (c_bottom() + 0.6) * C_UNIT_MM)
        axes_c.append(axc)
    d = draw_c(axes_c, pairs, None)
    one_scale_c(axes_c)
    for axc in axes_c[1:]:
        fs.subpanel(axc, of=axes_c[0])
    fs.legend(sfc, handles_c(), where="lower center", ncol=4)
    fs.subpanel(ax_ctop, of=axes_c[0])
    fs.panel_letters([sfa, ax_b, sfc])
    for nm, ax in (("A", ax_a), ("B", ax_b), ("C1", axes_c[0])):
        w, h = fs.axes_size_mm(ax)
        print(f"axes {nm}: {w:.1f} x {h:.1f} mm", file=sys.stderr)

    pb = rc.assign(panel="B", recall_pct=100 * rc.recall, recall_cp95_lo_pct=100 * rc.recall_cp95_lo,
                   recall_cp95_hi_pct=100 * rc.recall_cp95_hi)
    pbs = pd.DataFrame([dict(panel="B", split=k, expected_subs_per_site=v["expected"],
                             iqr_rates_subs_per_site_lo=v["iqr_lo"], iqr_rates_subs_per_site_hi=v["iqr_hi"],
                             predicted_recall_pct=100 * v["recall_point"], recall_over_iqr_lo_pct=100 * v["recall_lo"],
                             recall_over_iqr_hi_pct=100 * v["recall_hi"], n_pairs=v["n_pairs"])
                        for k, v in sp.items()])
    pce = pd.DataFrame([dict(panel="A", feature="undecided gene models (Mesocestoides corti)",
                             value=extra["n_undecided"]),
                        dict(panel="A", feature="Dipylidium caninum contigs of T. multiceps sequence removed",
                             value=extra["dcan_n"], length_bp=extra["dcan_bp"])])
    plotted = pd.concat([a, dos, pce, pb, pbs, hd, d], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


def draw_dosage_line(ax, dos):
    """three lines under the matrix (left of the completeness axis): counts follow assembly and annotation; OAF
    sequence in the reads relative to the assembled loci for the four species with reads (one estimator)"""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    trp = fs.geometry.pt_transform(fig) + ScaledTranslation(0, 1, ax.transAxes)
    ax.text(0, 0, "Counts follow assembly and annotation. OAF sequence, reads ÷ assembled:", transform=trp,
            ha="left", va="top")
    W = ax.get_window_extent(r).width
    lines = [list(dos.itertuples())[:2], list(dos.itertuples())[2:]]
    for li, grp in enumerate(lines):
        x = 0.0
        for i, d in enumerate(grp):
            v = (fs.num(d.dosage_lo, 1) if round(d.dosage_lo, 1) == round(d.dosage_hi, 1)
                 else f"{fs.num(d.dosage_lo, 1)}–{fs.num(d.dosage_hi, 1)}")
            last = li == len(lines) - 1 and i == len(grp) - 1
            txt = fs.species(d.tag, bold=S.species_entry(d.tag).focal) + f" {v}" + ("" if last else ";")
            t = ax.text(x * 72 / fig.dpi, -10.0 * (li + 1), txt, transform=trp, ha="left", va="top")
            x += t.get_window_extent(r).width + 4.0 / 72 * fig.dpi
    del W


if __name__ == "__main__":
    figio.main_guard(main, FIG)
