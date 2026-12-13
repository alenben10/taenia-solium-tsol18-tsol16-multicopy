#!/usr/bin/env python3
"""`s_stable_groups`: the stable groups of the unit tree as a presence table (replaces the collapsed tree).

No internal split above the stable groups is stable, so the reference-run tree collapsed to its stable bipartitions
is one polytomy (STYLE_AMENDMENTS 12; art editor A-062): the figure is the list it always was. One row per maximal
stable bipartition (stable group) in type order (18K, 16K, 45W, Tso31, EG95, oncB, OAF unnamed, oncA-like, generic
FnIII); in each type block the stable groups (cross-genus first, then larger first) and ONE row for the single units of
the type (units outside every stable bipartition). Columns: type block (FAMILY colour, the type named once on the
first row of its block), n (units = tips of the tree), presence of units of Taenia / Hydatigera / Echinococcus and of
T. solium (ink dot), published names of the units in the row (proteins roman; d1 / d2 = first / second FnIII-like
unit of a two-unit protein). The 18K block has one more row, all units of the type, with the run counts of the
reference-clade check as the data give them (recovered 7/7, criterion met in 6/7, minimum UFBoot 92); the criterion
itself is stated in the legend. The Newick file with branch lengths is the deposited tree.

Inputs (figio): fig_s5_collapsed_nodes and fig_s5_collapsed_tree (derive/figS5_collapsed_tree.py: the reference-run
consensus tree with every split that is not stable collapsed; type per node by the rule-based named type of its tips,
genus rule), stable_bipartitions (maximal splits; asserted equal to the root children), reference_clade_checks (18K
group), key_numbers_r2_antigen (the stability criterion, read from the key definition). The rendered table
ts_stable_bipartitions is read only to assert that its counts of maximal bipartitions per composition and its 18K row
equal the figure.

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_stable_groups.py
"""
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import Phylo  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

# the table is placed in millimetres (axes outside the layout); the layout engine only places the key
warnings.filterwarnings("ignore", message="There are no gridspecs with layoutgrids")
FIG_KEY = "s_stable_groups"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_stable_groups"
NAMED = ("18k", "16k", "45w", "tso31", "eg95", "oncb")
TYPE_ORDER = NAMED + ("oaf", "onca", "generic")
GENERA = ("Taenia", "Hydatigera", "Echinococcus")
ANTIGEN_ORDER = ("TSOL18", "TSOL16A", "TSOL16B", "TSOL45-1A", "TSO45-4 product", "Tso31a", "EG95", "EM95", "oncB")
MM_PT = 72 / 25.4
# geometry (mm)
ROW = 3.8                  # row pitch (labelled rows >= 3.6 mm; brief: 3.8)
BLOCK_GAP = 1.4            # white space between type blocks
SWATCH = 2.0               # type block width
PITCH = 5.1                # dot columns (+45-degree heads need >= 5.1 mm)
HEAD_MM = 17.0             # band of the column heads above the first row
KEY_MM = 9.0               # key under the table
EDGE = 1.3                 # page edge to the table
GUTTER = 3.0               # between the three lower columns
LOWER_GAP = 3.0            # between the named-type rows and the head band of the lower columns
NAME_WRAP_MM = 50.0        # names column of the left half (longer names wrap to a second line)
RIGHT_NAME_MM = 19.5       # names column of the right half
TYPE_MAX_MM = 15.0         # a longer type name is set on two lines (its block has two rows or more)
WIDTH_MM = 170.0


# ============================================================================================ data
def criterion(keys: pd.DataFrame) -> dict:
    """SH-aLRT and UFBoot thresholds of the stable-split rule, as written by the analysis team"""
    d = keys.set_index("name").loc["refclade_18K_runs_meeting_threshold", "definition"]
    m = re.search(r"SH-aLRT\s*>=\s*([\d.]+)\s+and\s+UFBoot\s*>=\s*([\d.]+)", str(d))
    if not m:
        raise ValueError(f"stability criterion not found in the key-number definition: {d!r}")
    return {"sh": float(m.group(1)), "ufb": float(m.group(2))}


def genus_order(genera: str) -> tuple:
    gs = [g for g in str(genera).split(";") if g]
    return (-len(gs), min((GENERA.index(g) if g in GENERA else len(GENERA)) for g in gs) if gs else 9)


def antigen_key(a: str):
    return (0, ANTIGEN_ORDER.index(a)) if a in ANTIGEN_ORDER else (1, a)


def names_of(antigens, units) -> str:
    a = [x for x in str(antigens).split(";") if x and x != "nan"]
    s = ", ".join(sorted(set(a), key=antigen_key))
    u = sorted({x for x in str(units).split(";") if x and x != "nan"})
    if s and u:
        s += f" ({', '.join(u)})"
    return s


def presence(genera: str, has_tsol: bool) -> dict:
    gs = set(str(genera).split(";"))
    return {**{g: g in gs for g in GENERA}, "T. solium": bool(has_tsol)}


def build_rows(nodes: pd.DataFrame, ref18: dict) -> list[dict]:
    rc = nodes[nodes.root_child].copy()
    unknown = set(rc.family) - set(TYPE_ORDER)
    if unknown:
        raise ValueError(f"root children of a type outside the registry order: {unknown}")
    rows = []
    for fam in TYPE_ORDER:
        b = rc[rc.family == fam].copy()
        if not len(b):
            continue
        b["_g"] = b.genera.map(genus_order)
        grp = b[b.node_kind == "stable_split"].sort_values(["_g", "n_tips", "node_id"], ascending=[True, False, True])
        tips = b[b.node_kind == "tip"]
        non_taeniid = sorted({s for v in b.species for s in str(v).split(";")
                              if S.species_entry(s).group not in ("taenia", "taeniidae_other")})
        for r in grp.itertuples():
            rows.append(dict(kind="stable group", family=fam, node_ids=r.node_id, n=int(r.n_tips),
                             genera=r.genera, species=r.species, has_tsol=bool(r.has_tsol),
                             names=names_of(r.antigens, r.antigen_units),
                             composition_class=r.composition_class, min_sh=float(r.min_sh), min_ufb=float(r.min_ufb)))
        if len(tips):
            genera = ";".join(sorted({g for v in tips.genera for g in str(v).split(";") if g}))
            species = ";".join(sorted({s for v in tips.species for s in str(v).split(";") if s}))
            nm = names_of(";".join(tips.antigens.fillna("").astype(str)), ";".join(tips.antigen_units.fillna("")
                                                                                     .astype(str)))
            rows.append(dict(kind="single units", family=fam, node_ids=";".join(tips.node_id), n=len(tips),
                             genera=genera, species=species, has_tsol=bool(tips.has_tsol.any()), names=nm))
        if fam == "18k":
            all18 = b
            n_all = int(all18.n_tips.sum())
            if n_all != ref18["n_anchor_tips"]:
                raise ValueError(f"18K units in the tree ({n_all}) != anchor tips of the reference-clade check "
                                 f"({ref18['n_anchor_tips']})")
            rows.append(dict(kind="all units of the type (not a stable group)", family=fam,
                             node_ids=";".join(all18.node_id), n=n_all,
                             genera=";".join(sorted({g for v in all18.genera for g in str(v).split(";") if g})),
                             species=";".join(sorted({s for v in all18.species for s in str(v).split(";") if s})),
                             has_tsol=bool(all18.has_tsol.any()), names="",
                             runs_recovered=ref18["recovered"], n_runs=ref18["runs"],
                             runs_meeting_criterion=ref18["meeting"], min_ufb_over_runs=ref18["min_ufb"],
                             min_sh_over_runs=ref18["min_sh"]))
        for r in rows:
            if r["family"] == fam:
                r["non_taeniid_species"] = ";".join(non_taeniid) if fam == "generic" else ""
    return rows


def table_file(key: str):
    """a rendered table (final first, then draft) - read only to assert that the figure shows its values"""
    m = pd.read_csv(figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv", sep="\t").set_index("key")
    stem = str(m.loc[key, "new_id"])
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d / f"{stem}.tsv"
        if p.exists():
            return p
    return None


COMP_LABEL = {"within_Taenia_ge2_species": "Taenia, two or more species", "Taenia+Hydatigera": "Taenia and Hydatigera",
              "Taenia+Echinococcus": "Taenia and Echinococcus",
              "Taenia+Echinococcus+Hydatigera": "Taenia, Echinococcus and Hydatigera",
              "Echinococcus+Hydatigera": "Echinococcus and Hydatigera",
              "Echinococcus_ge2_species": "Echinococcus, two species", "species_specific": "one species",
              "other_with_non_taeniid": "with units of non-taeniid species"}


def check_table(rows, ref18):
    """ts_stable_bipartitions shows the same maximal bipartitions per composition and the same 18K numbers"""
    p = table_file("ts_stable_bipartitions")
    if p is None:
        figio.note("ts_stable_bipartitions not rendered: equality with the figure not checked")
        return
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    a = t[t.part.str.startswith("A.")].set_index("group")
    grp = pd.Series([r["composition_class"] for r in rows if r["kind"] == "stable group"]).value_counts()
    for cls, lab in COMP_LABEL.items():
        want = int(a.loc[lab, "maxi"])
        got = int(grp.get(cls, 0))
        assert got == want, f"ts_stable_bipartitions '{lab}': {want} maximal bipartitions, figure {got}"
    assert int(a.loc["all compositions", "maxi"]) == int(grp.sum())
    b = t[t.part.str.startswith("B.")].set_index("group").loc["18K type"]
    assert b.rec == fs.frac(ref18["recovered"], ref18["runs"]), (b.rec, ref18)
    assert b.meets == fs.frac(ref18["meeting"], ref18["runs"]), (b.meets, ref18)
    assert float(b.minufb) == ref18["min_ufb"], (b.minufb, ref18)
    figio.note(f"ts_stable_bipartitions ({p.parent.name}/{p.name}): maximal bipartitions per composition and the 18K "
               "row equal to the figure")


# ============================================================================================ drawing
def mm_axes(fig, x_mm, y_top_mm, w_mm, h_mm, H):
    ax = fig.add_axes((x_mm / WIDTH_MM, 1 - (y_top_mm + h_mm) / H, w_mm / WIDTH_MM, h_mm / H))
    ax.set_in_layout(False)
    ax.set_xlim(0, w_mm)
    ax.axis("off")
    return ax


def text_mm(fig, s, **kw) -> float:
    r = fig.canvas.get_renderer()
    t = fig.text(0, 0, s, **kw)
    w = t.get_window_extent(r).width / fig.dpi * 25.4
    t.remove()
    return w


def type_label(fam: str) -> str:
    return fs.FAMILY[fam].label


def type_lines(fig, fam: str) -> list[str]:
    """the registry label, on two lines (at its comma or space) when it is wider than the type column"""
    lab = type_label(fam)
    if text_mm(fig, lab) <= TYPE_MAX_MM:
        return [lab]
    k = lab.find(", ")
    return [lab[:k + 1], lab[k + 2:]] if k > 0 else lab.split(" ", 1)


def name_text(r: dict) -> str:
    if r["kind"] == "single units":
        base = "single units"
        if r["family"] == "generic":
            return base + ", " + fs.species("hsap", short=False)
        return base + (": " + r["names"] if r["names"] else "")
    if r["kind"].startswith("all units"):
        return (f"all units: in {fs.frac(r['runs_recovered'], r['n_runs'])} runs, criterion met in "
                f"{fs.frac(r['runs_meeting_criterion'], r['n_runs'])} (minimum UFBoot {fs.num(r['min_ufb_over_runs'])})")
    if r["family"] == "generic":
        return fs.species("hsap", short=False)
    return r["names"]


def wrap(fig, s: str, width_mm: float) -> list[str]:
    """break a names text at ', ' or ': ' (or a space) so that every line fits width_mm"""
    if "$" in s or text_mm(fig, s) <= width_mm:
        return [s]
    words = s.split(" ")
    lines, cur = [], ""
    for w in words:
        cand = (cur + " " + w).strip()
        if cur and text_mm(fig, cand) > width_mm:
            lines.append(cur)
            cur = w
        else:
            cur = cand
    lines.append(cur)
    return lines


def layout_rows(fig, rows, name_w):
    """rows -> heights in row units (1 or the number of name lines) and the two halves"""
    for r in rows:
        r["lines"] = wrap(fig, name_text(r), name_w)
        r["h"] = max(1, len(r["lines"]))
    def height(part):
        return sum(r["h"] for r in part) * ROW + BLOCK_GAP * (len({r["family"] for r in part}) - 1)
    best = min((i for i in range(1, len(rows)) if rows[i]["family"] not in NAMED),
               key=lambda i: max(height(rows[:i]), height(rows[i:])))
    return rows[:best], rows[best:]


def draw_half(ax, part, cols, *, first: bool):
    """one half of the table: rows placed from the top (y in row units), blocks separated by BLOCK_GAP"""
    y = 0.0
    gap = BLOCK_GAP / ROW
    recs = []
    prev = None
    block_start = {}
    for i, r in enumerate(part):
        if prev is not None and r["family"] != prev:
            y += gap
        if r["family"] != prev:
            block_start[r["family"]] = y
            # type named once, on the first row(s) of its block (in each half)
            for k, ln in enumerate(type_lines(ax.get_figure(root=True), r["family"])):
                ax.text(cols["type"], y + 0.5 + k, ln, ha="left", va="center")
        yc = y + 0.5
        ax.text(cols["n"], yc, fs.num(r["n"]), ha="right", va="center")
        pres = presence(r["genera"], r["has_tsol"])
        for j, g in enumerate(list(GENERA) + ["T. solium"]):
            if pres[g]:
                fs.dots(ax, [cols["dots"][j]], [yc], colour=fs.INK)
        for k, ln in enumerate(r["lines"]):          # one text per row line, level with the row's n and dots
            if ln:
                ax.text(cols["names"], y + 0.5 + k, ln, ha="left", va="center")
        r["_y0"], r["_y1"] = y, y + r["h"]
        recs.append(dict(r, **{f"present_{g.replace('. ', '_')}": v for g, v in pres.items()}))
        y += r["h"]
        prev = r["family"]
        nxt = part[i + 1]["family"] if i + 1 < len(part) else None
        if nxt != r["family"]:
            y0 = block_start[r["family"]]
            S_ = fs.FAMILY[r["family"]]
            fs.marks.family_cell(ax, 0.0, y0 + 0.08, SWATCH, y - y0 - 0.16, S_)
    ax.set_ylim(y, 0)
    return recs, y


def column_positions(fig, rows):
    type_w = max(text_mm(fig, ln) for f in TYPE_ORDER if any(r["family"] == f for r in rows)
                 for ln in type_lines(fig, f))
    n_w = max(text_mm(fig, fs.num(r["n"])) for r in rows)
    x_type = SWATCH + 1.2
    x_n = x_type + type_w + 2.0 + max(n_w, text_mm(fig, "n"))
    dots = [x_n + 3.6 + PITCH * j for j in range(4)]
    x_names = dots[-1] + 5.0
    return dict(type=x_type, n=x_n, dots=dots, names=x_names)


def heads(ax, cols, first_names: bool):
    trh = fs.geometry.y_points_from_axes(ax, 1.0)
    g = 2.0
    ax.text(cols["type"], g, "type", transform=trh, ha="left", va="bottom")
    ax.text(cols["n"], g, "n", transform=trh, ha="right", va="bottom")
    labels = list(GENERA) + [fs.species("tsol", bold=True)]
    hs = fs.column_heads(ax, cols["dots"], labels, top=True, gap_pt=g, italic=GENERA, rotate=True)
    if first_names:
        ax.text(cols["names"] + 7.0, g, "published names", transform=trh, ha="left", va="bottom")
    return hs


def main():
    fs.use()
    nodes = figio.load("fig_s5_collapsed_nodes")
    tree = Phylo.read(str(figio.path("fig_s5_collapsed_tree")), "newick")
    stab = figio.load("stable_bipartitions")
    ref = figio.load("reference_clade_checks")
    keys = figio.load("key_numbers_r2_antigen")
    out = figio.outdir()

    # ---- the criterion and the stable splits (checked, not changed)
    crit = criterion(keys)
    if not ((stab.min_sh >= crit["sh"]) & (stab.min_ufb >= crit["ufb"])).all():
        raise ValueError("a stable split misses the stability criterion")
    if not (ref.meets_threshold == (ref.recovered & (ref.sh >= crit["sh"]) & (ref.ufb >= crit["ufb"]))).all():
        raise ValueError("reference_clade_checks disagree with the stability criterion")
    rc = nodes[nodes.root_child]
    maximal = stab[stab.maximal.astype(str) == "True"]
    if set(rc[rc.node_kind == "stable_split"].node_id) != set(maximal.split_id):
        raise ValueError("the stable groups of the collapsed tree are not the maximal stable bipartitions")
    nt = maximal.set_index("split_id").n_tips
    for r in rc[rc.node_kind == "stable_split"].itertuples():
        assert int(nt[r.node_id]) == int(r.n_tips), (r.node_id, nt[r.node_id], r.n_tips)
    if {c.name for c in tree.root.clades} != set(rc.node_id):
        raise ValueError("root children of the collapsed tree and of the node table differ")
    n_tips_all = int((nodes.node_kind == "tip").sum())
    if int(rc.n_tips.sum()) != n_tips_all:
        raise ValueError("stable groups and single units do not cover every tip once")
    r18 = ref[ref.clade == "18K"]
    ref18 = dict(recovered=int(r18.recovered.sum()), runs=int(r18.run.nunique()),
                 meeting=int(r18.meets_threshold.sum()), min_ufb=float(r18.ufb.min()), min_sh=float(r18.sh.min()),
                 n_anchor_tips=int(r18.n_anchor_tips.iloc[0]))
    if ref18["meeting"] == ref18["runs"]:
        raise ValueError("the 18K group meets the criterion in every run: it would be a stable group")
    rows = build_rows(nodes, ref18)
    check_table(rows, ref18)
    n_groups = sum(r["kind"] == "stable group" for r in rows)
    n_single = sum(r["n"] for r in rows if r["kind"] == "single units")
    assert n_groups == len(maximal) and n_single == int((rc.node_kind == "tip").sum())

    # ---- layout (QA editor pass): the named types, whose rows carry the published names, span the page width on
    # top; the unnamed OAF, oncA-like and generic FnIII rows (no names but "single units" / host) follow in three
    # columns under a second head band. Two halves with a 50-mm names column left half the page empty beside the
    # unnamed OAF rows (QA3 finding).
    probe, _ = fs.figure(fs.W2, 100, rows=0)
    cols = column_positions(probe, rows)
    top = [r for r in rows if r["family"] in NAMED]
    rest = [r for r in rows if r["family"] not in NAMED]
    top_name_w = WIDTH_MM - 2 * EDGE - cols["names"]
    for r in top:
        r["lines"] = wrap(probe, name_text(r), top_name_w)
        r["h"] = max(1, len(r["lines"]))
    for r in rest:
        t = name_text(r)
        r["lines"] = wrap(probe, t, RIGHT_NAME_MM) if "$" not in t else \
            ([t] if text_mm(probe, t) <= RIGHT_NAME_MM else t.split(", ", 1))
        if len(r["lines"]) == 2 and not r["lines"][0].endswith(","):
            r["lines"][0] += ","
        r["h"] = max(1, len([x for x in r["lines"] if x]))

    def part_h(part):
        return sum(r["h"] for r in part) * ROW + BLOCK_GAP * (len({r["family"] for r in part}) - 1)

    def part_w(part):
        names = [text_mm(probe, ln) for r in part for ln in r["lines"] if ln]
        return cols["names"] + max(names) + 0.5 if names else cols["dots"][-1] + 2.5

    n = len(rest)
    i, j = min(((i, j) for i in range(1, n - 1) for j in range(i + 1, n)),
               key=lambda ij: (max(part_h(rest[:ij[0]]), part_h(rest[ij[0]:ij[1]]), part_h(rest[ij[1]:])), ij))
    parts = [rest[:i], rest[i:j], rest[j:]]
    widths = [part_w(p_) for p_ in parts]
    import matplotlib.pyplot as plt
    plt.close(probe)
    gutter = (WIDTH_MM - 2 * EDGE - sum(widths)) / 2
    if gutter < GUTTER:
        raise RuntimeError(f"the three lower columns do not fit the page width (gutter {gutter:.1f} mm)")
    h_top = part_h(top)
    h_low = max(part_h(p_) for p_ in parts)
    y_low = EDGE + HEAD_MM + h_top + LOWER_GAP + HEAD_MM
    height = int(5 * np.ceil((y_low + h_low + EDGE) / 5))      # the key stands in the free top-right corner
    fig, _ = fs.figure(fs.W2, height, rows=0)
    top_w = cols["names"] + max(text_mm(fig, ln) for r in top for ln in r["lines"]) + 0.5
    ax_t = mm_axes(fig, EDGE, EDGE + HEAD_MM, top_w, h_top, height)
    axes = [(ax_t, top, True)]
    x = EDGE
    for p_, w in zip(parts, widths):
        axes.append((mm_axes(fig, x, y_low, w, part_h(p_), height), p_, False))
        x += w + gutter
    recs = []
    for k, (ax, part, _first) in enumerate(axes, start=1):
        rr, _ = draw_half(ax, part, cols, first=k == 1)
        recs += [dict(x_, half=k) for x_ in rr]
    fig.draw_without_rendering()
    # the column heads stand in a thin axes of their own directly above each table part: the species of a head
    # ('T. solium') is not the species of the rows (the wording check reads one species per axes)
    for ax, _part, first in axes:
        x0 = ax.get_position().x0 * WIDTH_MM
        y0 = (1 - ax.get_position().y1) * height
        axh = mm_axes(fig, x0, y0 - 0.2, ax.get_xlim()[1], 0.2, height)
        heads(axh, cols, first)
        fs.subpanel(axh, of=ax_t)
        if ax is not ax_t:
            fs.subpanel(ax, of=ax_t)
    dot = Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS),
                 markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                 label="units of the genus (of " + fs.species("tsol", bold=True) + ") in the row")
    fs.legend(fig, [dot], where="right upper", ncol=1)

    plotted = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_") and k not in ("lines", "h")}
                            for r in recs])
    plotted.insert(0, "panel", "A")
    plotted["type"] = plotted.family.map(type_label)
    plotted["printed_names"] = [" ".join(r["lines"]) for r in recs]
    extra = pd.DataFrame([dict(panel="A", kind="stability criterion", criterion_min_sh=crit["sh"],
                               criterion_min_ufb=crit["ufb"], n_runs=ref18["runs"]),
                          dict(panel="A", kind="summary", n_stable_groups=n_groups, n_single_units=n_single,
                               n_tips_total=n_tips_all, n_stable_splits=int(len(stab)))])
    plotted = pd.concat([plotted, extra], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
