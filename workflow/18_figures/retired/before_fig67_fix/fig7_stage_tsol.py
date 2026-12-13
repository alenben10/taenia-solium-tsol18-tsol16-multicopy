#!/usr/bin/env python3
"""(stage_tsol): stage of transcription of the OAF gene models in T. solium.

A  unique spliced fragments in egg library 1 against egg library 2 (full depth). Background: every other multi-exon
   WBPS19 gene with >= 1 spliced fragment, counted on its annotated introns (grey hexagons, 2.2 mm; the genes of the
   strong class as n700 points). OAF gene models (frozen membership) counted on their SELECTED model (model_selection,
   curated where curated): filled mark = coding introns, open mark = 3'-UTR introns of the same transcript, joined by
   a hairline (module-06 table egg_splice_selected_models_classes; S-006). Models with a spliced fragment labelled;
   models without one counted at (0, 0); single-exon models counted, not drawn. Dashed lines at the chosen k.
B  spliced share of the CDS-exon fragments in the two egg libraries and three metacestode libraries (dot per library,
   range per group, own letter; A-049).
C  spliced-read support of the OAF gene models per T. solium stage group: unique spliced fragments on the coding
   introns of the selected model per million mapped fragments of each library, mean over the libraries of the group
   (S-026); dot where >= 2 libraries have a spliced fragment; models without any spliced fragment counted, not drawn.
   Two blocks of columns (columns >= 5.1 mm for 45-degree heads); study brackets at the left (A-053); type strip with
   bracket heads (A-051); one colour bar.
Inputs (figio): egg_spliced_scatter, egg_spliced_ladder, egg_background_composition, egg_splice_selected_models_classes,
family_membership, family_member_table, fig7_selected_model_counts, rnaseq_samples.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import stage_draw as SD  # noqa: E402

FIG_KEY = "stage_tsol"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 150
TAG = "tsol_wbps"
ROW_MM = 3.6
PITCH_MM = 5.15                        # 45-degree gene heads need >= 5.1 mm
C_TOP = 64.0                           # top of panel C (bracket heads of the type strip)
C_HEADS_MM = 8.0                       # bracket heads + type strip above the first head row
C_NAMES_MM = 17.0                      # 45-degree gene names under the last row
CELL_QUANTITY = "Spliced fragments per million"


# ================================================================================================== data
def family_table(mem, fmt):
    m = mem[(mem.tag == TAG) & (mem.in_OAF.str.lower() == "true")].copy()
    m["strip_class"] = [SD.strip_label(a, b, c, TAG) for a, b, c in
                        zip(m.family_class, m.named_type_call, m.nearest_named_type)]
    corr = fmt[fmt.row_type == "gene"].set_index("gene_id").corrected_name
    nm = {g: SD.display_name(g, corr.get(g)) for g in m.gene_id}
    m["display_name"] = m.gene_id.map(lambda g: nm[g][0])
    m["name_italic"] = m.gene_id.map(lambda g: nm[g][1])
    return m.set_index("gene_id")


def data_a(sc, ladder, cls, fam):
    k = ladder.loc[ladder.chosen_K.astype(bool), "k"]
    if len(k) != 1:
        raise ValueError("egg_spliced_ladder must have exactly one chosen_K row")
    K = int(k.iloc[0])
    # background: every multi-exon gene with a spliced fragment except the OAF models (drawn from their selected model)
    bg = sc[~sc.gene_id.isin(fam.index)].copy()
    bg["mark"] = np.where(bg.egg_rna_evidence == "spliced_replicated_strong", "other gene, strong class (point)",
                          "other gene (hexagon density)")
    bg = bg.rename(columns={"spliced_frag_unique_rep1": "x_rep1", "spliced_frag_unique_rep2": "y_rep2"})
    bg["count_basis"] = "WBPS19 annotated introns"
    bg["egg_rna_evidence_label"] = [S.level("EGG_EVIDENCE", v).label for v in bg.egg_rna_evidence]
    # OAF models on their selected model (# HANDOVER: splice counts on the selected models -> module-06 table
    # r2_egg_splice_selected_models_classes until the integration lead's canonical keys exist)
    c = cls[cls.gene_id.isin(fam.index) & (cls.row_type == "gene")].set_index("gene_id")
    if set(c.index) != set(fam.index):
        raise AssertionError("selected-model egg table does not hold every frozen OAF gene model")
    f = pd.DataFrame(index=fam.index)
    f["selected_model"] = c.selected_model
    f["strip_class"] = fam.strip_class
    f["display_name"] = fam.display_name
    f["name_italic"] = fam.name_italic
    for kind, col in (("coding", "egg_spliced_coding_unique"), ("utr", "egg_spliced_utr_unique"),
                      ("other", "egg_spliced_other_unique")):
        for rep in ("rep1", "rep2"):
            f[f"{kind}_{rep}"] = c[f"{col}_{rep}"].astype(int)
    f["assessable"] = c.splicing_assessable.astype(str).str.lower() == "true"
    f["egg_rna_evidence_selected_model"] = c.egg_rna_evidence_selected_model
    f["class_label"] = [S.level("EGG_EVIDENCE", v).label for v in f.egg_rna_evidence_selected_model]
    f["shared_evidence_units"] = c.shared_evidence_units
    any_frag = f[["coding_rep1", "coding_rep2", "utr_rep1", "utr_rep2"]].sum(axis=1) > 0
    f["state"] = np.where(~f.assessable, "single exon, not assessable",
                          np.where(any_frag, "spliced fragment", "no spliced fragment"))
    # one mark for gene models that share one transcript's evidence (a joined model: identical counts)
    f["mark_id"] = f.index
    for g in f.index:
        sh = str(f.loc[g, "shared_evidence_units"])
        if sh not in ("none", "nan", ""):
            grp = sorted({g, *sh.split(";")} & set(f.index))
            same = f.loc[grp, ["coding_rep1", "coding_rep2", "utr_rep1", "utr_rep2"]].nunique().max() == 1
            if not same:
                raise AssertionError(f"shared-evidence models {grp} have different counts")
            f.loc[g, "mark_id"] = "+".join(grp)
    return bg, f.reset_index(), K


def data_b(comp):
    cds = comp[comp.fragment_class == "CDS_exon"].copy()
    cds = cds[cds.library != "gdna_control"]
    cds["group"] = np.where(cds.library.str.startswith("egg"), "egg, stool-derived", "metacestode")
    cds["spliced_share_pct"] = 100 * cds.spliced_fraction
    cds["n_group"] = cds.groupby("group").library.transform("size")
    return cds[["library", "run", "group", "spliced_fragments", "fragments", "spliced_fraction",
                "spliced_share_pct", "n_group"]]


def data_c(cnt, fam, samples):
    stages = [s.value for s in S.stages("tsol")]
    inc = samples[samples.included.astype(str).str.lower() == "yes"]
    study = inc.drop_duplicates("stage_group").set_index("stage_group")
    n_lib = inc.groupby("stage_group").run.size()
    v = cnt[cnt.state == "value"]
    g = v.groupby(["gene_id", "stage_group"])
    cell = pd.DataFrame({"mean_per_million": g.per_million_mapped.mean(),
                         "n_libraries": g.size(),
                         "n_libraries_spliced": g.unique_spliced_fragments.apply(lambda s: int((s > 0).sum())),
                         "sum_fragments": g.unique_spliced_fragments.sum()}).reset_index()
    bad = cell[cell.n_libraries != cell.stage_group.map(n_lib)]
    if len(bad):
        raise AssertionError(f"libraries per stage group differ from the RNA-seq manifest: {bad.head()}")
    cell["dot_ge2_libraries"] = cell.n_libraries_spliced >= 2
    tot = v.groupby("gene_id").unique_spliced_fragments.sum()
    single = sorted(set(cnt[cnt.state != "value"].gene_id))
    drawn = sorted(tot[tot > 0].index)
    none = sorted(tot[tot == 0].index)
    cols = pd.DataFrame({"gene_id": drawn})
    cols["strip_class"] = cols.gene_id.map(fam.strip_class)
    cols["rank"] = cols.strip_class.map(SD.strip_rank)
    P = cell.pivot_table(index="gene_id", columns="stage_group", values="mean_per_million").reindex(
        index=drawn, columns=stages)
    cols["first_stage"] = [int(np.argmax(P.loc[x].fillna(0).to_numpy() > 0)) for x in drawn]
    cols["total"] = [float(P.loc[x].sum()) for x in drawn]
    cols = cols.sort_values(["rank", "first_stage", "total"], ascending=[True, True, False]).reset_index(drop=True)
    cols["column_order"] = range(len(cols))
    cols["display_name"] = cols.gene_id.map(fam.display_name)
    cols["name_italic"] = cols.gene_id.map(fam.name_italic)
    cols["bracket_head"] = cols.strip_class.map(SD.strip_group)
    cell = cell[cell.gene_id.isin(drawn)].copy()
    cell["stage_label"] = [S.stage_label(s, "tsol") for s in cell.stage_group]
    cell["study"] = cell.stage_group.map(study.study)
    cell["study_display"] = cell.stage_group.map(study.paper).map(SD.study_display)
    cell["column_order"] = cell.gene_id.map(dict(zip(cols.gene_id, cols.column_order)))
    cell["row_order"] = cell.stage_group.map(stages.index)
    meta = dict(stages=stages, n_lib=n_lib, study=study, single=single, none=none)
    return cols, cell, P, meta


# ================================================================================================ panel A
def spread(want, gaps, lo, hi):
    """positions (top-down, decreasing y in points) at least gaps[i] apart, as close as possible to want"""
    n = len(want)
    y = list(want)
    for _ in range(200):
        moved = False
        for i in range(1, n):
            need = (gaps[i - 1] + gaps[i]) / 2
            if y[i - 1] - y[i] < need - 1e-6:
                d = need - (y[i - 1] - y[i])
                y[i - 1] += d / 2
                y[i] -= d / 2
                moved = True
        y = [min(max(v, lo), hi) for v in y]
        if not moved:
            break
    for i in range(1, n):                                    # hard pass downwards
        need = (gaps[i - 1] + gaps[i]) / 2
        y[i] = min(y[i], y[i - 1] - need)
    return y


def label_column(ax, items, marks, x_col_mm, lo_mm):
    """labels in a column x_col_mm right of the axes, spread vertically (>= one line per text line) and joined to
    their marks by a hairline leader: straight where it keeps 1.5 pt from every other mark and crosses no earlier
    leader, else one elbow (shortest clear path on a grid). Returns [(item, label y offset pt, path)]."""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    k = fig.dpi / 72
    abb = ax.get_window_extent()
    M = np.array([ax.transData.transform((x, y)) for x, y, _ in marks])
    R = np.array([rr * k for _x, _y, rr in marks])
    x_col = abb.x1 + x_col_mm / 25.4 * fig.dpi
    # top-down by the height of the mark; at one height the left-most mark first (its leader rises over the others)
    order = sorted(items, key=lambda it: (-round(ax.transData.transform((it[0], it[1]))[1], 1),
                                          ax.transData.transform((it[0], it[1]))[0]))
    line = SD.LINE_MM / 25.4 * fig.dpi
    gaps = [line * (it[2].count("\n") + 1) + 0.6 / 25.4 * fig.dpi for it in order]
    want = [ax.transData.transform((it[0], it[1]))[1] for it in order]
    ys = spread(want, gaps, abb.y0 - lo_mm / 25.4 * fig.dpi, abb.y1)
    segs, out = [], []

    def clear(a, b, own):
        ab = b - a
        t = np.clip(((M - a) @ ab) / max(ab @ ab, 1e-9), 0, 1)
        dist = np.hypot(*(M - (a + np.outer(t, ab))).T)
        return not np.any((dist < R + 1.5 * k) & ~own)

    def crosses(a, b):
        def ccw(p, q, r):
            return (r[1] - p[1]) * (q[0] - p[0]) > (q[1] - p[1]) * (r[0] - p[0])
        return any(ccw(a, c, d_) != ccw(b, c, d_) and ccw(a, b, c) != ccw(a, b, d_) for c, d_ in segs)

    for it, y_t in list(zip(order, ys))[::-1]:          # routed bottom-up: lower leaders are the straight ones
        p0 = ax.transData.transform((it[0], it[1]))
        L = np.array([x_col - 1.5 * k, y_t])
        own = np.hypot(*(M - p0).T) < 0.5
        u = (L - p0) / np.hypot(*(L - p0))
        a0 = p0 + 3.0 * k * u
        best = None
        if clear(a0, L, own) and not crosses(a0, L):
            best = (0, [L])
        else:
            for ex in np.linspace(p0[0], x_col - 4 * k, 40):
                for ey in np.linspace(abb.y0 - lo_mm / 25.4 * fig.dpi, abb.y1, 60):
                    E = np.array([ex, ey])
                    if np.hypot(*(E - p0)) < 4 * k:
                        continue
                    a1 = p0 + 3.0 * k * (E - p0) / np.hypot(*(E - p0))
                    if not (clear(a1, E, own) and clear(E, L, own)) or crosses(a1, E) or crosses(E, L):
                        continue
                    length = np.hypot(*(E - p0)) + np.hypot(*(L - E))
                    if best is None or length < best[0]:
                        best = (length, [E, L])
        if best is None:                                   # no clear path: the straight leader (reported)
            print(f"{FIG}: leader of {it[2]!r} passes near another mark", file=sys.stderr)
            best = (0, [L])
        pts = [p0] + best[1]
        segs += list(zip(pts[:-1], pts[1:]))
        out.append((it, (y_t - p0[1]) / k, [tuple((q - p0) / k) for q in best[1]]))
    return out[::-1]


def draw_a(ax, bg, f, K):
    fam_marks = f[f.state == "spliced fragment"].drop_duplicates("mark_id")
    xs = np.concatenate([bg.x_rep1, fam_marks.coding_rep1, fam_marks.utr_rep1]).astype(float)
    ys = np.concatenate([bg.y_rep2, fam_marks.coding_rep2, fam_marks.utr_rep2]).astype(float)
    hi = 10 ** np.ceil(np.log10(max(xs.max(), ys.max()) * 1.3))
    lo = 1.0
    z = lo / 10 ** (0.16 * np.log10(hi / lo))           # = fs.zero_position's zero coordinate (asserted below)

    def zc(v):
        v = np.asarray(v, float)
        return np.where(v > 0, v, z)
    dens = bg["mark"] == "other gene (hexagon density)"
    pc = fs.density(ax, zc(bg.x_rep1[dens]), zc(bg.y_rep2[dens]), xscale="log", yscale="log")
    ticks = [t for t in (1, 10, 100, 1000, 10000) if t < hi]
    for axis in ("x", "y"):
        (ax.set_xlim if axis == "x" else ax.set_ylim)(lo, hi)
        if not np.isclose(fs.zero_position(ax, axis=axis, ticks=ticks), z):
            raise RuntimeError("zero position differs from the binned coordinates")
    fs.ref_line(ax, K, fs.ref_label("chosen_k"), orient="v")
    fs.ref_line(ax, K, None, orient="h")
    st = ~dens
    fs.dots(ax, zc(bg.x_rep1[st]), zc(bg.y_rep2[st]), colour=fs.N700, size=fs.MS_DENSE)
    marks = [(x, y, fs.MS_DENSE / 2) for x, y in zip(zc(bg.x_rep1[st]), zc(bg.y_rep2[st]))]
    items = []
    for r in fam_marks.sort_values("strip_class", key=lambda s: s.map(SD.strip_rank), ascending=False).itertuples():
        x0, y0 = float(zc(r.coding_rep1)), float(zc(r.coding_rep2))
        has_utr = (r.utr_rep1 + r.utr_rep2) > 0
        if has_utr:
            x1, y1 = float(zc(r.utr_rep1)), float(zc(r.utr_rep2))
            ax.plot([x0, x1], [y0, y1], color=S.family_of(r.strip_class).edge or S.family_of(r.strip_class).colour,
                    linewidth=fs.LW_HAIR, zorder=3.5)
            cl = S.family_of(r.strip_class)
            fs.dots(ax, x1, y1, colour=cl.edge or cl.colour, filled=False, size=fs.MS_OPEN, zorder=4)
            marks.append((x1, y1, fs.MS_OPEN / 2))
        fs.class_dots(ax, x0, y0, r.strip_class, size=fs.MS, zorder=5)
        marks.append((x0, y0, fs.MS / 2))
        ids = r.mark_id.split("+")
        if len(ids) > 1:
            text = " and\n".join(ids) + "\n(one joined model)"
        else:
            text = r.display_name
        # labelled: the models of the strong class and TSOL16A (map: 'four strong-class models and TSOL16A
        # labelled'); the two weaker models keep their type mark and are named in C (QA editor: no long leaders
        # through the density)
        if r.egg_rna_evidence_selected_model == "spliced_replicated_strong" or r.display_name == "TSOL16A":
            items.append((x0, y0, text, bool(r.name_italic)))
    n0 = int((f.state == "no spliced fragment").sum())
    fs.dots(ax, z, z, colour=fs.N700, marker="s", filled=False, size=fs.MS_OPEN, zorder=4.5)
    marks.append((z, z, fs.MS_OPEN / 2))
    ax.set_xlabel("Egg library 1: unique spliced fragments")
    ax.set_ylabel("Egg library 2: unique\nspliced fragments")
    ax._fig7_zero = z
    return pc, items, marks, n0, hi


def place_labels(ax, items, marks):
    """labels in a column right of the axes. Marks in the two lowest rows (0 and 1 fragment) reach their labels
    through the empty band between the zero row and the first decade: a short vertical stub into the band, a lane
    along it, a short diagonal to the label (no leader crosses the hexagon density)."""
    fig = ax.get_figure(root=True)
    low = [it for it in items if it[1] <= 1.0]
    upper = [it for it in items if it[1] > 1.0]
    out = label_column(ax, [(x, y, t) for x, y, t, _i in upper], marks, x_col_mm=3.5, lo_mm=0.0)
    italic = {t: i for _x, _y, t, i in items}
    k = fig.dpi / 72
    z = ax._fig7_zero
    ybz = ax.transData.transform((1.0, z))[1]
    yb1 = ax.transData.transform((1.0, 1.0))[1]
    yc = (ybz + yb1) / 2                                     # display y of the band's middle
    # lane order: marks of row 1 descend (right-most on the top lane), marks of row 0 ascend (right-most on the
    # bottom lane): no stub crosses another lane
    row1 = sorted([it for it in low if it[1] == 1.0], key=lambda it: -it[0])
    row0 = sorted([it for it in low if it[1] != 1.0], key=lambda it: it[0])
    lanes = row1 + row0
    lane_pt = 2.2
    abb = ax.get_window_extent()
    x_end = abb.x1 + 1.2 / 25.4 * fig.dpi
    x_col = abb.x1 + 3.5 / 25.4 * fig.dpi
    n = len(lanes)
    for j, (x, y, text, it_) in enumerate(lanes):
        p0 = ax.transData.transform((x, y))
        y_lane = yc + ((n - 1) / 2 - j) * lane_pt * k
        y_lab = yc + ((n - 1) / 2 - j) * (SD.LINE_MM / 25.4 * fig.dpi)
        pts = [p0, (p0[0], y_lane), (x_end, y_lane), (x_col - 1.5 * k, y_lab)]
        for q, (a, b) in enumerate(zip(pts[:-1], pts[1:])):
            sx, sy = ax.transData.inverted().transform(a)
            fs.marks.leader(ax, sx, sy, (b[0] - a[0]) / k, (b[1] - a[1]) / k, shrink_pt=3.0 if q == 0 else 0.0)
        t = fs.direct_label(ax, x, y, text, dx_pt=(x_col - p0[0]) / k, dy_pt=(y_lab - p0[1]) / k, ha="left")
        t.set_in_layout(False)
        if it_:
            fs.text.italic_text(t)
    for (x, y, text), dy_lab, path in out:
        t = fs.direct_label(ax, x, y, text, dx_pt=path[-1][0] + 1.5, dy_pt=dy_lab, ha="left")
        t.set_in_layout(False)
        if italic.get(text):
            fs.text.italic_text(t)
        for j, (px, py) in enumerate(path):
            q0 = path[j - 1] if j else (0.0, 0.0)
            start = ax.transData.inverted().transform(ax.transData.transform((x, y)) + np.array(q0) * fig.dpi / 72)
            fs.marks.leader(ax, start[0], start[1], px - q0[0], py - q0[1], shrink_pt=3.0 if j == 0 else 0.0)


# ================================================================================================ panel B
def draw_b(ax, cds):
    groups = ["egg, stool-derived", "metacestode"]
    for gi, g in enumerate(groups):
        v = cds[cds.group == g].spliced_share_pct.to_numpy()
        fs.range_bar(ax, gi, v.min(), v.max(), width=0.4, orient="h")
        o = np.argsort(v)
        dy = np.zeros(len(v))
        for j in range(1, len(o)):                     # coincident values side by side (A-049: every point visible)
            if v[o[j]] - v[o[j - 1]] < 2.5 and dy[o[j - 1]] == 0:
                dy[o[j - 1]], dy[o[j]] = -0.14, 0.14
        fs.dots(ax, v, gi + dy, colour=fs.INK)
        n = int(cds[cds.group == g].n_group.iloc[0])
        ax.annotate(fs.n_label(n), (v.max(), gi), xytext=(5, 0), textcoords="offset points",
                    ha="left", va="center")
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels(groups)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(groups) - 0.45, -0.55)
    ax.set_xlim(-2, 60)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Spliced share of exon fragments (%)")
    ax.spines["left"].set_visible(False)


# ================================================================================================ panel C
def c_blocks(cell, meta):
    """the stage groups as study blocks (QA editor: one block of 23 columns at the 5.1-mm head pitch needs short row
    labels): [(study head, [stage groups], [row labels])]. Where every stage label of a study starts with the same
    word ('cysticercus, ...'), that word moves into the study head and the rows keep the rest of the registered
    label (A-084's form: 'cysticercus' over 'evaginated, 24-48 h')."""
    stages = meta["stages"]
    st = [cell.loc[cell.stage_group == s, "study_display"].iloc[0] for s in stages]
    out = []
    for a, b, name in SD.runs(st):
        grp = stages[a:b + 1]
        labs = [S.stage_label(s, "tsol") for s in grp]
        firsts = {lab.split(", ", 1)[0] for lab in labs}
        if len(firsts) == 1 and all(", " in lab for lab in labs):
            head = f"{name}, {firsts.pop()}"
            labs = [lab.split(", ", 1)[1] for lab in labs]
        else:
            head = name
        out.append((head, grp, labs))
    return out


def draw_c_block(ax, cols, cell, meta, sc, grp, labs, *, first, last):
    genes = cols.gene_id.tolist()
    P = cell.pivot_table(index="stage_group", columns="gene_id", values="mean_per_million").reindex(
        index=grp, columns=genes)
    D = cell.pivot_table(index="stage_group", columns="gene_id", values="dot_ge2_libraries",
                         aggfunc="first").reindex(index=grp, columns=genes).fillna(False).astype(bool)
    V = P.to_numpy(float)
    fs.heatmap(ax, V, norm=sc, annotate=False)
    # zero (no spliced fragment in any library of the group) is quiet: an empty light-grey cell, outside the blue
    # ramp (whose lowest value is the scale minimum), with its key entry (QA editor: no mark in every cell)
    for r, c in zip(*np.where(V == 0)):
        ax.add_patch(Rectangle((c, r), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=1.5))
    for r in range(V.shape[0]):
        for c in range(V.shape[1]):
            if D.iloc[r, c] and V[r, c] > 0:
                dc = fs.text_on(sc.colour(V[r, c]))
                ax.plot([c + 0.5], [r + 0.5], marker="o", markersize=2.6, linestyle="none", zorder=4,
                        markerfacecolor=dc, markeredgecolor=dc, markeredgewidth=0.0)
    if first:
        fs.strip_cells(ax, np.arange(len(genes)) + 0.5, cols.strip_class.tolist(), orient="h", side="top")
        groups = [(a, b + 1, lab) for a, b, lab in SD.runs(cols.bracket_head.tolist())]
        SD.bracket_heads_fit(ax, groups, offset_pt=(1.5 + 2.5 + 0.8) / 25.4 * 72)
    heads = None
    if last:
        heads = fs.column_heads(ax, np.arange(len(genes)) + 0.5, cols.display_name.tolist(), top=False,
                                rotate=True, italic=[n for n, i in zip(cols.display_name, cols.name_italic) if i])
    ax.set_yticks(np.arange(len(grp)) + 0.5)
    ax.set_yticklabels(labs)
    trn = G.x_points_from_axes(ax, 1.0)
    for i, s in enumerate(grp):
        ax.text(3.0, i + 0.5, fs.n_label(int(meta["n_lib"][s])), transform=trn, ha="left", va="center")
    return heads


# ================================================================================================== main
def main():
    fs.use()
    sc_ = figio.load("egg_spliced_scatter")
    ladder = figio.load("egg_spliced_ladder")
    comp = figio.load("egg_background_composition")
    cls = figio.load("egg_splice_selected_models_classes")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    fmt = figio.load("family_member_table")
    cnt = figio.load("fig7_selected_model_counts")
    samples = figio.load("rnaseq_samples")
    out = figio.outdir()

    fam = family_table(mem, fmt)
    bg, f, K = data_a(sc_, ladder, cls, fam)
    cds = data_b(comp)
    cols, cell, P, meta = data_c(cnt, fam, samples)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    pg = SD.Page(fig, HEIGHT_MM)
    # ---------------- row 1: A (left), B and the key of A (right)
    a_left, a_top, a_side = 19.0, 7.0, 42.0
    ax_a = pg.axes(a_left, a_top, a_side, a_side)
    pc, items, marks, n0, hi = draw_a(ax_a, bg, f, K)
    b_left, b_top = 125.0, 7.0
    ax_b = pg.axes(b_left, b_top, 34.0, 11.0)
    draw_b(ax_b, cds)
    kx, ky = 99.0, 33.0
    kax = pg.key_axes(kx, ky, 169.0 - kx, 27.0, of=ax_a)
    key = SD.Key(kax)
    present = list(dict.fromkeys(f[f.state == "spliced fragment"].strip_class.map(SD.strip_rank).sort_values().index))
    classes = f[f.state == "spliced fragment"].strip_class
    named = [c for c in SD.NAMED_ORDER if c in set(classes)]
    for c in named:
        key.class_marker(c, S.family_of(c).key_label)
    tints, seen = [], set()
    for c in ["divergent_" + k for k in SD.NAMED_ORDER]:
        if c in set(classes) and S.family_of(c).colour not in seen:
            seen.add(S.family_of(c).colour)
            tints.append(c)
    if tints:
        yc = key.y + key.dy / 2
        for i, c in enumerate(tints):
            fs.class_dots(kax, key.x + 0.4 + i * 2.2, yc, c, size=fs.MS, clip_on=False)
        key.y += 0
        kax.text(key.x + 2.2 * len(tints) + 0.6, yc, "lighter: divergent, nearest type", ha="left",
                 va="center")
        key.y += key.dy
    key.marker("filled: coding introns", colour=fs.INK)
    key.marker("open: 3′-UTR introns", colour=fs.INK, filled=False)
    key.marker("other genes, strong class", colour=fs.N700, size=fs.MS_DENSE)
    key.marker(f"{n0} models, no spliced fragment", colour=fs.N700, marker="s", filled=False, size=fs.MS_OPEN)
    cb = fs.colourbar(fig, kax, cmap=pc.get_cmap(), norm=pc.norm, label="Other genes per hexagon",
                      ticks=[1, 10, 100], length_mm=14.0, at_mm=(-14.75, 8.0), at_from=(1.0, 0.0))
    # ---------------- C: one block of columns (23 models at the 5.1-mm head pitch), the stage groups as rows under
    # one head row per study (A-053), gene names at 45 degrees under the last row, one colour bar under the n column
    # the ramp starts at 0.001 so that the smallest values drawn (one fragment over six libraries, about 0.02) are a
    # visible blue, apart from the light-grey zero cells (QA editor)
    sc = fs.scale(fig, CELL_QUANTITY, 0.001, 100.0, log=True)
    blocks = c_blocks(cell, meta)
    r_ = fig.canvas.get_renderer()

    def width_mm(s):
        t_ = fig.text(0, 0, s)
        w = t_.get_window_extent(r_).width / fig.dpi * 25.4
        t_.remove()
        return w
    lab_w = max(width_mm(lab) for _h, _g, labs in blocks for lab in labs)
    c_left = 1.3 + lab_w + 1.6
    c_w = PITCH_MM * len(cols)
    if c_left + c_w + 9.0 > 169.0:
        raise RuntimeError(f"panel C does not fit the width: {c_left + c_w + 9.0:.1f} mm")
    top = C_TOP + C_HEADS_MM                  # first head row (the type strip and its bracket heads stand above)
    axes_c, head_texts = [], []
    for bi, (head, grp, labs) in enumerate(blocks):
        top += 1.2 if bi else 0.0             # a little air above each study head: it belongs to the rows below
        ht = fig.text(1.3 / pg.W, 1 - (top + ROW_MM / 2) / pg.H, head, ha="left", va="center", fontweight="bold")
        head_texts.append(ht)
        top += ROW_MM
        ax = pg.axes(c_left, top, c_w, ROW_MM * len(grp))
        draw_c_block(ax, cols, cell, meta, sc, grp, labs, first=bi == 0, last=bi == len(blocks) - 1)
        axes_c.append(ax)
        top += ROW_MM * len(grp)
    c_bottom = top
    for ax in axes_c[1:]:
        fs.subpanel(ax, of=axes_c[0])
    # lead: the bar at the lower LEFT, in the free corner under the stage labels and left of the 45-degree gene
    # names (they run down to the left from each column), beside the two key lines
    bar_len = 14.0
    sc.colourbar(fig, axes_c[-1], ticks=[0.001, 0.01, 0.1, 1, 10, 100],
                 tick_labels=["0.001", "0.01", "0.1", "1", "10", "100"],
                 length_mm=bar_len, at_mm=(2.6 - c_left, -(1.5 + 2 * SD.LINE_MM + 1.1 + bar_len / 2)),
                 at_from=(0.0, 0.0))
    # key of C right of the bar, under the gene names
    ck = pg.key_axes(17.0, c_bottom + C_NAMES_MM, 120.0, 2 * SD.LINE_MM + 0.4, of=axes_c[0])
    k2 = SD.Key(ck)
    yc = k2.y + k2.dy / 2
    ck.add_patch(Rectangle((k2.x, yc - 1.4), k2.sw, 2.8, facecolor=sc.colour(10.0), edgecolor="none"))
    ck.plot([k2.x + k2.sw / 2], [yc], marker="o", markersize=2.6, linestyle="none",
            markerfacecolor=fs.text_on(sc.colour(10.0)), markeredgecolor=fs.text_on(sc.colour(10.0)),
            markeredgewidth=0.0)
    t1 = ck.text(k2.x + k2.sw + k2.gap, yc, "spliced fragment in \u2265 2 libraries of the group", ha="left",
                 va="center")
    fig.draw_without_rendering()
    x2 = k2.x + k2.sw + k2.gap + width_mm(t1.get_text()) + 5.0
    ck.add_patch(Rectangle((x2, yc - 1.4), k2.sw, 2.8, facecolor=fs.N100, edgecolor="none"))
    ck.text(x2 + k2.sw + k2.gap, yc, "0: no spliced fragment", ha="left", va="center")
    k2.y += k2.dy
    k2.note(f"not drawn: {len(meta['none'])} models without fragments, {len(meta['single'])} single-exon")
    cref = pg.key_axes(1.3, C_TOP + 3.0, 10.0, 1.0)         # the letter of C stands above the first study head
    for ax in axes_c:
        fs.subpanel(ax, of=cref) if ax is axes_c[0] else None
    fs.panel_letters([ax_a, ax_b, cref])
    place_labels(ax_a, items, marks)

    # ---------------- plotted data
    pa_bg = bg.assign(panel="A")[["panel", "gene_id", "x_rep1", "y_rep2", "egg_rna_evidence", "egg_rna_evidence_label",
                                  "mark", "count_basis"]]
    pa_f = f.assign(panel="A", count_basis="selected model: coding and 3'-UTR introns", chosen_k=K,
                    n_models_no_spliced_fragment=n0,
                    n_models_single_exon=int((f.state == "single exon, not assessable").sum()),
                    n_oaf_models=len(f))
    pb = cds.assign(panel="B")
    pc_cells = cell.assign(panel="C", quantity="mean over libraries of unique spliced fragments on the coding "
                           "introns of the selected model per million mapped fragments")
    pc_libs = cnt.assign(panel="C, per library")
    pc_cols = cols.assign(panel="C, columns", n_not_drawn_no_fragment=len(meta["none"]),
                          n_not_drawn_single_exon=len(meta["single"]))
    plotted = pd.concat([pa_bg, pa_f, pb, pc_cells, pc_libs, pc_cols], ignore_index=True)
    if os.environ.get("FIG_PREVIEW"):                      # development look before the strict lint
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
