#!/usr/bin/env python3
"""Fig6 (Stage): TSOL18 is transcribed in eggs; some family members are transcribed in cysticerci; in single libraries
of other taeniids the genes of the named types are mostly oncosphere-enriched.

A  unique spliced fragments in egg library 1 against egg library 2 (WBPS19 annotated introns, full-depth egg BAMs):
   multi-exon genes with >= 1 spliced fragment as a 2-D binned density, genes of the strong egg RNA evidence class as
   points on the EVIDENCE ramp, family gene models as FAMILY-coloured points (the four strong ones labelled);
   threshold lines at K (ladder row chosen_K); zero after a marked break on both log axes. Below: spliced share of
   CDS-exon fragments in the two egg libraries and in three cyst-stage libraries.
B  spliced-read support of the OAF gene models of T. solium (selected model of module 11) per stage group: unique
   pass-1 fragments on the model's introns, every library limited to its first 10 million read pairs, summed over
   the libraries of a stage group; columns grouped by study; models with no read in any group are counted, not drawn;
   models whose selected model has no intron are hatched ('single exon, not assessable').
C  comparator stage heat maps (T. multiceps, E. multilocularis, E. granulosus), turned: stages as rows (word-exact
   labels, n libraries), OAF-only and mixed gene models as columns ordered by rule-based named type (frozen
   membership: named_type_call; divergent members by nearest_named_type, lighter shade), log10(mean TPM + 1) with one
   colour scale per species; models flagged split or disrupted are marked by a hatched cell under the column.

Inputs (figio): egg_spliced_scatter, egg_spliced_ladder, egg_background_composition, family_membership,
family_member_table, intron_support_by_stage, model_intron_evidence, model_selection, rnaseq_samples,
xsp_family_stage.
"""
import re
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np
import pandas as pd
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation, blended_transform_factory

import figio
import figstyle as fs
from figstyle import geometry as G
from figstyle import matrix as FM
from figstyle import semantics as S

FIG = "Fig6"
HEIGHT_MM = 210
HEIGHTS = [57.5, 60.5, 92]                # mm: row A, row B, row C
LABEL_COL_MM = 27.0                   # panel A: label column starts this far right of the axes (after the colour bar)
LABEL_W_MM = 21.5                     # width of the label column
WIDTHS_A = [48, 26]                   # inner widths: scatter | composition strip (margins come on top)
BOX_A = 0.90                          # height / width of the scatter
COMP = ["tmul", "emul", "egra"]
NAMED_ORDER = ["18k", "16k", "45w", "tso31", "eg95", "oncb"]
CELL_C = (1.10, 3.6)          # mm, every comparator cell (all three blocks)
CELL_B = (3.9, 3.6)           # mm, every T. solium cell


# ============================================================================================ family classes
# lead's ruling (consistency_rules section 3): a type is shown only in the genus it applies to; a model without a
# rule-based named type whose nearest type does not apply to its genus is drawn as 'OAF, unnamed'
GENUS_TYPES = {"Taenia": {"18k", "16k", "45w", "tso31"}, "Echinococcus": {"eg95"}, "Hydatigera": {"oncb"}}


def genus_types(tag: str) -> set:
    return GENUS_TYPES.get(S.species_entry(tag).full.split()[0], set())


def strip_label(family_class: str, named: str, nearest: str, tag: str) -> str:
    """label resolved by fs.family_of: the rule-based named type; a divergent member as 'divergent_<nearest type>'
    (lighter shade) when that type applies to the genus, else 'oaf' (OAF, unnamed); a mixed OAF + oncA-like gene
    model as 'mixed'"""
    if family_class == "OAF_oncA_mixed":
        return "mixed"
    ok = genus_types(tag)
    if isinstance(named, str) and not S.is_null_label(named) and named != "divergent_unnamed":
        k = S.family_of(named).key
        if k not in ok:
            raise ValueError(f"{tag}: rule-based named type {named!r} does not apply to the genus")
        return k
    if isinstance(nearest, str) and not S.is_null_label(nearest):
        k = S.family_of(nearest).key
        if k in ok:
            return "divergent_" + k
    return "oaf"


def displayed_class(lab: str) -> str:
    return S.family_of(lab).label


def strip_rank(lab: str) -> tuple:
    """type order: named types, then divergent members (by nearest type), OAF without nearest type, mixed"""
    if lab in NAMED_ORDER:
        return (0, NAMED_ORDER.index(lab))
    if lab.startswith("divergent_"):
        return (1, NAMED_ORDER.index(lab.split("_", 1)[1]))
    return (2, 0) if lab == "oaf" else (3, 0)


def family_key_handles(labels) -> list:
    """FAMILY key entries for the strip classes present, registry order. One entry per hue: the named type (solid
    swatch) beside its lighter shade ('divergent, nearest type', tint swatch) when present; types that share a hue
    (45W and Tso31; EG95 and oncB) share the entry, named both where both occur."""
    present = set(labels)
    by_hue = {}
    for k in NAMED_ORDER:
        if k in present or "divergent_" + k in present:
            hue = S.FAMILY[k].colour
            e = by_hue.setdefault(hue, {"names": [], "solid": None, "tint": None})
            e["names"].append(S.FAMILY[k].short)
            if k in present and e["solid"] is None:
                e["solid"] = fs.family_handle(k)
            if "divergent_" + k in present and e["tint"] is None:
                e["tint"] = fs.family_handle(S.divergent(k))
    hs = []
    for e in by_hue.values():
        parts = tuple(h for h in (e["solid"], e["tint"]) if h is not None)
        lab = " or ".join(e["names"]) + " type"
        for h in parts:
            h.set_label(lab)
        hs.append(parts if len(parts) > 1 else parts[0])
    if "oaf" in present:
        hs.append(fs.family_handle("oaf"))
    if "mixed" in present:
        hs.append(fs.family_handle("mixed"))
    return hs


def display_name(gene_id: str, corrected: str):
    """(text, italic): the gene name of the integrated member table when the synonym table knows it, else the
    WormBase ParaSite gene identifier (roman)"""
    if isinstance(corrected, str):
        try:
            return fs.text.gene_plain(corrected), True
        except KeyError:
            pass
    return gene_id, False


# ================================================================================================ panel A
def label_column(ax, items, marks):
    """Labels in a column LABEL_COL_MM right of the axes, sorted by the height of their marks (top first), each at
    its mark's height or moved down to keep 3.3 mm between labels. Leader: straight if it keeps 1.5 pt from every
    other highlighted mark and crosses no earlier leader; otherwise one elbow, searched on a grid, shortest path.
    Returns (items in column order, [(dy_label_pt, [(x, y) vertex offsets in pt from the mark, ...])])."""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    k = fig.dpi / 72
    abb = ax.get_window_extent()
    M = np.array([ax.transData.transform((x, y)) for x, y, _ in marks])
    R = np.array([rr * k for _x, _y, rr in marks])
    x_col = abb.x1 + LABEL_COL_MM / 25.4 * fig.dpi
    order = sorted(items, key=lambda it: -ax.transData.transform((it[0], it[1]))[1])
    segs, out, prev = [], [], None
    gap = 3.3 / 25.4 * fig.dpi

    def clear(a, b, own):
        ab = b - a
        t = np.clip(((M - a) @ ab) / max(ab @ ab, 1e-9), 0, 1)
        dist = np.hypot(*(M - (a + np.outer(t, ab))).T)
        return not np.any((dist < R + 1.5 * k) & ~own)

    def crosses(a, b):
        def ccw(p, q, r):
            return (r[1] - p[1]) * (q[0] - p[0]) > (q[1] - p[1]) * (r[0] - p[0])
        return any(ccw(a, c, d_) != ccw(b, c, d_) and ccw(a, b, c) != ccw(a, b, d_) for c, d_ in segs)

    for x, y, text in order:
        p0 = ax.transData.transform((x, y))
        y_t = p0[1] if prev is None else min(p0[1], prev - gap)
        prev = y_t
        L = np.array([x_col - 1.5 * k, y_t])
        own = np.hypot(*(M - p0).T) < 0.5
        u = (L - p0) / np.hypot(*(L - p0))
        a0 = p0 + 3.2 * k * u
        best = None
        if clear(a0, L, own) and not crosses(a0, L):
            best = (0, [L])
        else:
            for ex in np.linspace(p0[0], abb.x1, 30):
                for ey in np.linspace(abb.y0, abb.y1, 60):
                    E = np.array([ex, ey])
                    if np.hypot(*(E - p0)) < 4 * k:
                        continue
                    a1 = p0 + 3.2 * k * (E - p0) / np.hypot(*(E - p0))
                    if not (clear(a1, E, own) and clear(E, L, own)) or crosses(a1, E) or crosses(E, L):
                        continue
                    length = np.hypot(*(E - p0)) + np.hypot(*(L - E))
                    if best is None or length < best[0]:
                        best = (length, [E, L])
        if best is None:
            raise RuntimeError(f"no leader path for {text!r}")
        path = best[1]
        pts = [p0] + path
        for a_, b_ in zip(pts[:-1], pts[1:]):
            segs.append((a_, b_))
        out.append(((y_t - p0[1]) / k, [tuple((q - p0) / k) for q in path]))
    return order, out


def data_a(sc, ladder, comp, fam_strip, names):
    k = ladder.loc[ladder.chosen_K.astype(bool), "k"]
    if len(k) != 1:
        raise ValueError("egg_spliced_ladder must have exactly one chosen_K row")
    K = int(k.iloc[0])
    d = sc[["gene_id", "n_introns_annotated", "spliced_frag_unique_rep1", "spliced_frag_unique_rep2",
            "egg_rna_evidence"]].copy()
    d["family"] = d.gene_id.isin(fam_strip)
    d["mark"] = np.where(d.family, "family point",
                         np.where(d.egg_rna_evidence == "spliced_replicated_strong", "strong class point",
                                  "density"))
    d["strip_class"] = d.gene_id.map(fam_strip)
    d["egg_rna_evidence_label"] = [S.level("EGG_EVIDENCE", v).label for v in d.egg_rna_evidence]
    d["label"] = ""
    for i in d.index[d.family & (d.egg_rna_evidence == "spliced_replicated_strong")]:
        d.loc[i, "label"] = names[d.loc[i, "gene_id"]][0]
    d["K"] = K
    # composition: spliced share of CDS-exon fragments, egg libraries against the cyst-stage libraries
    cds = comp[comp.fragment_class == "CDS_exon"].copy()
    cds["group"] = np.where(cds.library.str.startswith("egg"), "egg libraries",
                            np.where(cds.library == "gdna_control", "genomic DNA control", "cysticercus libraries"))
    cds = cds[cds.group != "genomic DNA control"]
    cds["spliced_share_pct"] = 100 * cds.spliced_fraction
    cds["n_group"] = cds.groupby("group").library.transform("size")
    return d, K, cds[["library", "run", "group", "spliced_fragments", "fragments", "spliced_fraction",
                      "spliced_share_pct", "n_group"]]


def draw_a(ax, axc, d, K, cds, names_italic):
    x = d.spliced_frag_unique_rep1.to_numpy(float)
    y = d.spliced_frag_unique_rep2.to_numpy(float)
    hi = 5000.0 if max(x.max(), y.max()) < 4000 else 10 ** np.ceil(np.log10(max(x.max(), y.max()) * 1.3))
    lo = 1.0
    span = np.log10(hi / lo)
    z = lo / 10 ** (0.16 * span)                 # = fs.zero_position's zero coordinate (asserted below)
    xz, yz = np.where(x > 0, x, z), np.where(y > 0, y, z)
    bg = (d["mark"] == "density").to_numpy()
    pc = fs.density(ax, xz[bg], yz[bg], gridsize=22, xscale="log", yscale="log")
    ticks = [t for t in (1, 10, 100, 1000) if t < hi]
    for axis in ("x", "y"):
        (ax.set_xlim if axis == "x" else ax.set_ylim)(lo, hi)
        zz = fs.zero_position(ax, axis=axis, ticks=ticks)
        if not np.isclose(zz, z):
            raise RuntimeError("zero position differs from the binned coordinates")
    fs.ref_line(ax, K, "threshold", orient="v")
    fs.ref_line(ax, K, "threshold", orient="h")
    st = (d["mark"] == "strong class point").to_numpy()
    lv = S.level("EGG_EVIDENCE", "spliced_replicated_strong")
    strong_dots = fs.dots(ax, xz[st], yz[st], colour=lv.colour, size=fs.MS_DENSE)
    strong_dots.set_label(f"other genes:\n{lv.label}")
    fam = d[d["mark"] == "family point"]
    order = fam.assign(r=fam.strip_class.map(strip_rank)).sort_values("r", ascending=False)
    for r in order.itertuples():
        fs.class_dots(ax, xz[d.index.get_loc(r.Index)], yz[d.index.get_loc(r.Index)], r.strip_class,
                      size=fs.MS_OPEN, zorder=4)
    ax.set_xlabel("Egg library 1: unique spliced fragments")
    ax.set_ylabel("Egg library 2: unique\nspliced fragments")
    # colour bar beside the axes, in its lower part and right of the threshold label at the end of the line at K;
    # the label column for the strong family models follows it (space reserved by an empty, non-drawing box)
    cb = fs.colourbar(ax.get_figure(), ax, cmap=pc.get_cmap(), norm=pc.norm, label="Genes per bin", ticks=[1, 10, 100],
                      length_mm=14, at_mm=(15.25, 9.0), at_from=(1.0, 0.0))
    fig = ax.get_figure(root=True)
    w_res = (LABEL_COL_MM + LABEL_W_MM) / 25.4 * 72
    sp = Rectangle((0, 0), w_res, 1.0, fill=False, linewidth=0, edgecolor="none", clip_on=False,
                   transform=G.pt_transform(fig) + ScaledTranslation(1.0, 0.5, ax.transAxes))
    ax.add_patch(sp)
    lab = fam[fam.label != ""]
    marks = [(xz[k], yz[k], fs.MS_DENSE / 2) for k in np.where(st)[0]]
    marks += [(xz[d.index.get_loc(i)], yz[d.index.get_loc(i)], fs.MS_OPEN / 2) for i in fam.index]
    items = [(xz[d.index.get_loc(r.Index)], yz[d.index.get_loc(r.Index)], r.label) for r in lab.itertuples()]

    def label_strong():
        """called once every panel exists (the layout no longer moves the axes): the labels in a column right of
        the colour bar, stacked in the order of their marks' heights; each leader straight, or with one elbow where
        a straight line would pass a highlighted point"""
        for (x, y, text), (dy_lab, path) in zip(*label_column(ax, items, marks)):
            t = fs.direct_label(ax, x, y, text, dx_pt=path[-1][0] + 1.5, dy_pt=dy_lab, leader=False, ha="left")
            t.set_in_layout(False)
            if names_italic.get(text):
                fs.text.italic_text(t)
            ex, ey = x, y
            for j, (px, py) in enumerate(path):
                q0 = path[j - 1] if j else (0.0, 0.0)
                start = ax.transData.inverted().transform(
                    ax.transData.transform((x, y)) + np.array(q0) * fig.dpi / 72)
                ln = fs.marks.leader(ax, start[0], start[1], px - q0[0], py - q0[1],
                                     shrink_pt=3.2 if j == 0 else 0.0)
                if ln is not None:
                    ln.set_in_layout(False)
    # composition: one marker per library, range across the libraries of a group
    groups = ["egg libraries", "cysticercus libraries"]
    axc.set_anchor("NW")
    shown = groups
    for gi, g in enumerate(groups):
        v = cds[cds.group == g].spliced_share_pct.to_numpy()
        fs.range_bar(axc, gi, v.min(), v.max(), width=0.42, orient="h")
        fs.dots(axc, v, np.full(len(v), gi))
        n = int(cds[cds.group == g].n_group.iloc[0])
        axc.annotate(fs.n_label(n), (v.max(), gi), xytext=(6, 0), textcoords="offset points", ha="left",
                     va="center", color=fs.N700)
    axc.set_yticks(range(len(groups)))
    axc.set_yticklabels(shown)
    axc.tick_params(axis="y", length=0)
    axc.set_ylim(len(groups) - 0.4, -0.6)
    axc.set_xlim(0, 60)
    axc.set_xticks([0, 20, 40, 60])
    axc.set_xlabel("Spliced share of\nexon fragments (%)")
    axc.spines["left"].set_visible(False)
    return cb, strong_dots, label_strong


# ================================================================================================ panel B
def data_b(mem_t, names, sel, mie, isb, samples):
    stages = [s.value for s in S.stages("tsol")]
    lib = samples[samples.included.astype(str).str.lower() == "yes"]
    n_lib = lib.groupby("stage_group").run.size()
    study = lib.drop_duplicates("stage_group").set_index("stage_group")[["study", "paper"]]
    for s in stages:
        col = isb[f"nlib__{s}"].dropna().unique()
        if len(col) != 1 or int(col[0]) != int(n_lib.get(s, 0)):
            raise ValueError(f"libraries of stage group {s}: manifest {n_lib.get(s, 0)} vs intron table {col}")
    key = isb.drop_duplicates(["contig", "intron_start", "intron_end"]).set_index(
        ["contig", "intron_start", "intron_end"])
    sel_g = sel[sel.row_type == "gene"].set_index("gene_id")
    rows = []
    for r in mem_t.itertuples():
        s_ = sel_g.loc[r.gene_id]
        model = s_.model_selected
        introns = mie[(mie.unit_id == r.gene_id) & (mie.model_id == model)]
        nm, it = names[r.gene_id]
        base = dict(panel="B", gene_id=r.gene_id, display_name=nm, name_italic=it, selected_model=model,
                    model_evidence_class=s_.model_evidence_class, strip_class=r.strip_class,
                    family_class=r.family_class, named_type_call=r.named_type_call,
                    nearest_named_type=r.nearest_named_type)
        if int(s_.n_introns) == 0:
            for st in stages:
                rows.append({**base, "stage_group": st, "unique_spliced_fragments": np.nan, "n_introns": 0,
                             "introns_not_in_table": 0, "state": "single exon, not assessable"})
            continue
        if len(introns) != int(s_.n_introns):
            raise ValueError(f"{r.gene_id}: {len(introns)} introns of {model} in model_intron_evidence, "
                             f"{s_.n_introns} in model_selection")
        miss = 0
        tot = {st: 0 for st in stages}
        for q in introns.itertuples():
            k = (q.contig, q.intron_start, q.intron_end)
            if k not in key.index:
                miss += 1
                continue
            for st in stages:
                tot[st] += int(key.loc[k, f"p1u__{st}"])
        for st in stages:
            rows.append({**base, "stage_group": st, "unique_spliced_fragments": tot[st] if miss == 0 else np.nan,
                         "n_introns": len(introns), "introns_not_in_table": miss,
                         "state": "value" if miss == 0 else "intron not in table"})
    b = pd.DataFrame(rows)
    b["n_libraries"] = b.stage_group.map(n_lib).astype(int)
    b["study"] = b.stage_group.map(study.study)
    b["paper"] = b.stage_group.map(study.paper)
    b["stage_label"] = [S.stage_label(s, "tsol") for s in b.stage_group]
    tot = b.groupby("gene_id").unique_spliced_fragments.sum(min_count=1)
    single = b.groupby("gene_id").state.first() == "single exon, not assessable"
    b["any_read"] = b.gene_id.map(tot.fillna(0) > 0)
    b["drawn"] = b.any_read | b.gene_id.map(single)
    b["log10_fragments_plus_1"] = np.log10(b.unique_spliced_fragments + 1)
    b["n_models_no_read"] = int(((tot.fillna(0) == 0) & ~single).sum())
    b["n_models_drawn"] = int(b[b.drawn].gene_id.nunique())
    b["n_models_oaf"] = int(b.gene_id.nunique())
    return b, stages


def order_b(b):
    g = b[b.drawn].drop_duplicates("gene_id").copy()
    stages = [s.value for s in S.stages("tsol")]
    peak = b[b.drawn].pivot_table(index="gene_id", columns="stage_group", values="unique_spliced_fragments",
                                  dropna=False).reindex(index=g.gene_id, columns=stages)
    g["single"] = g.state == "single exon, not assessable"
    g["first_stage"] = [int(np.argmax(peak.loc[x].fillna(0).to_numpy() > 0)) for x in g.gene_id]
    g["total"] = [peak.loc[x].sum(min_count=1) for x in g.gene_id]
    g["rank"] = g.strip_class.map(strip_rank)
    g = g.sort_values(["single", "rank", "first_stage", "total"], ascending=[True, True, True, False])
    return g


def row_text(ax, text, *, dy_pt=0.0, frac=1.0, bold=False, italic=False):
    """text right-aligned just left of the cells (in the label column), dy_pt points above the top (frac 1) or the
    bottom (frac 0) of the axes"""
    tr = G.pt_transform(ax.get_figure(root=True)) + ScaledTranslation(0, frac, ax.transAxes)
    t = ax.text(-3.0, dy_pt, text, transform=tr, ha="right", va="center")
    if bold:
        t.set_fontweight("bold")
    if italic:
        fs.text.italic_text(t, bold=bold)
    return t


def species_heading(ax, tag):
    """bold italic species name at the left edge of the (sub-)figure, on the line of the FAMILY strip"""
    sf = ax.get_figure()
    yt = G.pt_transform(ax.get_figure(root=True)) + ScaledTranslation(0, 1.0, ax.transAxes)
    tr = blended_transform_factory(sf.transSubfigure, yt)
    t = ax.text(0.004, (1.5 + 1.25) / 25.4 * 72, S.species_entry(tag).short, transform=tr, ha="left", va="center")
    fs.text.italic_text(t, bold=True)
    return t


def stage_rows(ax, labels, n_values):
    """stage labels at the left, 'n = k' just right of the cells"""
    ax.set_yticks(np.arange(len(labels)) + 0.5)
    ax.set_yticklabels(labels)
    trn = G.x_points_from_axes(ax, 1.0)
    for i, n in enumerate(n_values):
        ax.text(3.0, i + 0.5, fs.n_label(int(n)), transform=trn, ha="left", va="center")


def draw_b(axes, b, stages):
    """turned heat map: stage groups as rows (one axes per study, in registry order), gene models as columns"""
    g = order_b(b)
    genes = g.gene_id.tolist()
    V = b[b.drawn].pivot_table(index="stage_group", columns="gene_id", values="log10_fragments_plus_1",
                               dropna=False).reindex(index=stages, columns=genes)
    studies = []
    for s in stages:
        st = b.loc[b.stage_group == s, "study"].iloc[0]
        if not studies or studies[-1][0] != st:
            studies.append((st, []))
        studies[-1][1].append(s)
    if len(studies) != len(axes):
        raise ValueError(f"{len(studies)} studies, {len(axes)} axes")
    vmax = float(np.nanmax(V.to_numpy()))
    norm = fs.seq_norm(0, vmax)
    nlib = b.drop_duplicates("stage_group").set_index("stage_group").n_libraries
    gi = g.set_index("gene_id")
    for j, ((st, rows), ax) in enumerate(zip(studies, axes)):
        ax.set_anchor("W")
        fs.heatmap(ax, V.loc[rows].to_numpy(), norm=norm, annotate=False, cell_mm=CELL_B,
                   col_labels=[gi.display_name[x] for x in genes] if j == 0 else None, rotate_cols=45)
        stage_rows(ax, [S.stage_label(s, "tsol") for s in rows], [nlib[s] for s in rows])
    ax0 = axes[0]
    for t, x in zip(ax0.get_xticklabels(), genes):
        if gi.name_italic[x]:
            fs.text.italic_text(t)
    fs.strip_cells(ax0, np.arange(len(genes)) + 0.5, g.strip_class.tolist(), orient="h", side="top",
                   heading="type")
    species_heading(ax0, "tsol")
    ticks = [0, 10, 100, 1000]
    big = axes[int(np.argmax([len(r) for _s, r in studies]))]
    cb = fs.colourbar(big.get_figure(), big, cmap="seq_blue", norm=norm, label="Unique spliced fragments",
                      ticks=[np.log10(t + 1) for t in ticks], tick_labels=[fs.text._plain(t) for t in ticks],
                      length_mm=26, pad_mm=9.0)
    cb.set_in_layout(False)            # beside the 'n = k' column; must not widen the gaps between the studies
    return cb, g


# ================================================================================================ panel C
def data_c(xs, mem):
    m = mem[mem.tag.isin(COMP) & mem.in_OAF.astype(bool)].copy()
    m["strip_class"] = [strip_label(a, b_, c, t) for a, b_, c, t in zip(m.family_class, m.named_type_call,
                                                                       m.nearest_named_type, m.tag)]
    x = xs[xs.species_tag.isin(COMP) & xs.member_set.isin(["OAF", "OAF_oncA_mixed"])].copy()
    x = x.merge(m[["gene_id", "tag", "family_class", "named_type_call", "nearest_named_type", "strip_class"]],
                left_on=["species_tag", "gene_id"], right_on=["tag", "gene_id"], how="left")
    if x.strip_class.isna().any():
        bad = x[x.strip_class.isna()].gene_id.unique()[:5]
        raise ValueError(f"comparator genes not in the frozen OAF membership: {list(bad)}")
    x["excluded"] = (x.n == 0) | x.stage_flag.fillna("").str.contains("excluded_run")
    x["log10_tpm_plus_1"] = np.where(x.excluded, np.nan, np.log10(x.mean_tpm + 1))
    x["unreliable_model"] = x.model_unreliable == "yes"
    x["stage_label"] = [S.stage_label(s, t) for s, t in zip(x.stage, x.species_tag)]
    x["n_members_frozen"] = x.species_tag.map(m.groupby("tag").gene_id.nunique())
    x["n_genes_drawn"] = x.species_tag.map(x.groupby("species_tag").gene_id.nunique())
    x["species_vmax_log10"] = x.species_tag.map(x.groupby("species_tag").log10_tpm_plus_1.max())
    x["panel"] = "C"
    return x


def order_c(xc, tag):
    d = xc[xc.species_tag == tag]
    stages = [s.value for s in S.stages(tag) if s.value in set(d.stage)]
    P = d.pivot_table(index="gene_id", columns="stage", values="log10_tpm_plus_1", dropna=False)[stages]
    g = d.drop_duplicates("gene_id").set_index("gene_id")
    arr = P.fillna(-1).to_numpy()
    o = pd.DataFrame({"gene_id": P.index, "rank": [strip_rank(g.strip_class[i]) for i in P.index],
                      "peak_stage": arr.argmax(axis=1), "peak": arr.max(axis=1)})
    o.loc[o.peak <= 0, "peak_stage"] = len(stages)          # not expressed in any library: last within its type
    o = o.sort_values(["rank", "peak_stage", "peak"], ascending=[True, True, False])
    return o.gene_id.tolist(), stages, P


def comparator_names(tips, xc) -> dict:
    """{(tag, gene_id): (label, italic)} for comparator gene models with a published name: (i) the OAF unit is
    identical to a published sequence (de-replicated tip of the phylogeny that holds a 'published|' record), label =
    the published name; (ii) the gene identifier of the gene set itself carries a name of the synonym table
    (E. granulosus EG95_n), label = the identifier. No other registered table names comparator genes."""
    syn = fs.text._synonyms()
    known = syn["gene"] | syn["protein"]
    drawn = set(map(tuple, xc[["species_tag", "gene_id"]].drop_duplicates().to_numpy()))
    out = {}
    for r in tips.itertuples():
        mem = str(r.member_genes_or_loci).split(";")
        if not any(m.startswith("published|") for m in mem):
            continue
        for m in mem:
            tag, _, g = m.partition("|")
            if (tag, g) in drawn and str(r.labels) in known:
                out[(tag, g)] = (str(r.labels), True)
    for tag, g in drawn:
        if re.split(r"[_-]", g)[0] in known:
            out[(tag, g)] = (g, False)              # the identifier itself is the published name plus copy number
    return out


def draw_c_block(ax, xc, tag, cnames):
    genes, stages, P = order_c(xc, tag)
    d = xc[xc.species_tag == tag].drop_duplicates("gene_id").set_index("gene_id")
    V = P.loc[genes, stages].to_numpy().T                    # stages as rows, genes as columns
    vmax = float(np.nanmax(V))
    norm = fs.seq_norm(0, vmax)
    ax.set_anchor("W")
    fs.heatmap(ax, V, norm=norm, annotate=False, cell_mm=CELL_C)
    n = xc[xc.species_tag == tag].drop_duplicates("stage").set_index("stage").n
    stage_rows(ax, [S.stage_label(s, tag) for s in stages], [n[s] for s in stages])
    cls = [d.strip_class[g] for g in genes]
    fs.strip_cells(ax, np.arange(len(genes)) + 0.5, cls, orient="h", side="top", heading="type")
    # split or disrupted gene models: a hatched cell under the column
    tr = G.y_points_from_axes(ax, 0.0)
    w_pt, gap_pt = 2.5 / 25.4 * 72, 1.5 / 25.4 * 72
    unrel = [bool(d.unreliable_model[g]) for g in genes]
    for i, u in enumerate(unrel):
        if u:
            ax.add_patch(Rectangle((i + 0.08, -(gap_pt + w_pt)), 0.84, w_pt, transform=tr, clip_on=False,
                                   **S.CELL_STATES["not_assessed"].patch_kw()))
    if any(unrel):
        row_text(ax, "split or disrupted model", dy_pt=-(gap_pt + w_pt / 2), frac=0.0)
    y0 = 1.5 / 25.4 * 72 + 2.5 / 25.4 * 72 + 1.5
    trb = G.y_points_from_axes(ax, 1.0)
    named = [(i, *cnames[(tag, g)]) for i, g in enumerate(genes) if (tag, g) in cnames]
    if named:
        # named genes: horizontal heads above the strip, fanned to the right where neighbours would touch, each on
        # a hair leader to its column (four adjacent E. granulosus columns cannot carry 45-degree heads at 8 pt)
        fig = ax.get_figure(root=True)
        r_ = fig.canvas.get_renderer()
        cw_pt = CELL_C[0] / 25.4 * 72
        y_lab = y0 + 3.5
        x_prev = -1e9
        heads = []
        i0 = named[0][0]
        tr0 = trb + ScaledTranslation(0, 0, fig.dpi_scale_trans)
        for i, text, italic in named:
            tmp = ax.text(0, 0, text)
            w_pt = tmp.get_window_extent(r_).width / fig.dpi * 72
            tmp.remove()
            col_pt = (i - i0) * cw_pt                                  # column centre, points from the first one
            x_lab = max(col_pt - w_pt / 2, x_prev + 4.0)               # left edge of the head, points
            x_prev = x_lab + w_pt
            t = ax.text(i0 + 0.5, y_lab, text, ha="left", va="bottom",
                        transform=trb + ScaledTranslation(x_lab / 72, 0, fig.dpi_scale_trans))
            t.set_in_layout(False)
            heads.append(t)
            if italic:
                fs.text.italic_text(t)
            dx = x_lab + w_pt / 2 - col_pt
            dy = y_lab - 0.5
            if abs(dx) > 1.0:
                L = float(np.hypot(dx, dy))
                ln = fs.marks.leader(ax, i + 0.5, 0.0, dx, dy, shrink_pt=(y0 - 0.5) * L / dy)
                if ln is not None:
                    ln.set_in_layout(False)
        FM._reserve_above(ax.get_figure(), [(ax, heads, False)])
    else:
        # no named gene: a bracket over each run of a named type, labelled with the type
        runs = []
        for i, c in enumerate(cls):
            if c in NAMED_ORDER:
                if runs and runs[-1][0] == c and runs[-1][2] == i - 1:
                    runs[-1][2] = i
                else:
                    runs.append([c, i, i])
        for c, a, b_ in runs:
            ax.plot([a + 0.15, b_ + 0.85], [y0, y0], transform=trb, clip_on=False, solid_capstyle="butt")
            ax.text((a + b_ + 1) / 2, y0 + 1.5, S.FAMILY[c].short, transform=trb, ha="left", va="bottom",
                    rotation=45, rotation_mode="anchor")
    species_heading(ax, tag)
    ticks = [t for t in (0, 100, 10000) if np.log10(t + 1) <= vmax]
    cb = fs.colourbar(ax.get_figure(), ax, cmap="seq_blue", norm=norm, label="Mean TPM",
                      ticks=[np.log10(t + 1) for t in ticks], tick_labels=[fs.text._plain(t) for t in ticks],
                      length_mm=max(10.0, min(22.0, len(stages) * CELL_C[1])), pad_mm=10.0)
    return genes, stages, cb


# ================================================================================================== main
def main():
    fs.use()
    sc = figio.load("egg_spliced_scatter")
    ladder = figio.load("egg_spliced_ladder")
    comp = figio.load("egg_background_composition")
    mem = figio.load("family_membership")
    fmt = figio.load("family_member_table")
    isb = figio.load("intron_support_by_stage")
    mie = figio.load("model_intron_evidence")
    sel = figio.load("model_selection")
    samples = figio.load("rnaseq_samples")
    xs = figio.load("xsp_family_stage")
    tips = figio.load("tree_tips")
    out = figio.outdir()

    mem_t = mem[(mem.tag == "tsol_wbps") & mem.in_OAF.astype(bool)].copy()
    mem_t["strip_class"] = [strip_label(a, b_, c, t) for a, b_, c, t in zip(
        mem_t.family_class, mem_t.named_type_call, mem_t.nearest_named_type, mem_t.tag)]
    fam_strip = dict(zip(mem_t.gene_id, mem_t.strip_class))
    corr = fmt[fmt.row_type == "gene"].set_index("gene_id").corrected_name
    names = {g: display_name(g, corr.get(g)) for g in mem_t.gene_id}

    a, K, cds = data_a(sc, ladder, comp, fam_strip, names)
    b, stages = data_b(mem_t, names, sel, mie, isb, samples)
    xc = data_c(xs, mem)
    cnames = comparator_names(tips, xc)
    xc["published_name_label"] = [cnames.get((t, g), ("", False))[0] for t, g in zip(xc.species_tag, xc.gene_id)]
    xc["displayed_class"] = xc.strip_class.map(displayed_class)
    b["displayed_class"] = b.strip_class.map(displayed_class)
    near = dict(zip(mem_t.gene_id, mem_t.nearest_named_type))
    a["nearest_named_type"] = a.gene_id.map(near)
    a["displayed_class"] = a.strip_class.map(lambda v: displayed_class(v) if isinstance(v, str) else "")
    studies = [b.loc[b.stage_group == s_, "study"].iloc[0] for s_ in stages]
    study_rows = [studies.count(s_) for s_ in dict.fromkeys(studies)]

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    row_a, row_b, row_c = fs.subfigures(fig, 3, 1, height_ratios=HEIGHTS)
    gsa = row_a.add_gridspec(1, 2, width_ratios=WIDTHS_A)
    ax_a = row_a.add_subplot(gsa[0, 0])
    ax_a.set_box_aspect(BOX_A)
    ax_a.set_anchor("NW")
    gsr = gsa[0, 1].subgridspec(3, 1, height_ratios=[11, 9, 14], hspace=0.0)
    ax_c = row_a.add_subplot(gsr[0, 0])                 # compact composition strip, top-aligned with the scatter
    kax_a = row_a.add_subplot(gsr[1, 0])
    kax_a.set_axis_off()
    cb_a, strong_dots, label_strong = draw_a(ax_a, ax_c, a, K, cds, {v[0]: v[1] for v in names.values()})
    leg_a = kax_a.legend(handles=[strong_dots], loc="upper right")
    leg_a.set_in_layout(False)                          # its width must not squeeze the composition strip

    # B: one axes per study (registry order), rows = stage groups; inner heights proportional to rows
    gsb = row_b.add_gridspec(len(study_rows), 1, height_ratios=study_rows, hspace=0.0)
    axes_b = [row_b.add_subplot(gsb[i, 0]) for i in range(len(study_rows))]
    cb_b, gb = draw_b(axes_b, b, stages)

    # C: T. multiceps across the width; E. multilocularis and E. granulosus below it, the key beside them
    gs = row_c.add_gridspec(3, 2, height_ratios=[7, 4, 2], width_ratios=[1, 1.25], hspace=0.0)
    ax_tm = row_c.add_subplot(gs[0, :])
    ax_em = row_c.add_subplot(gs[1, 0])
    ax_eg = row_c.add_subplot(gs[2, 0])
    kax = row_c.add_subplot(gs[1:, 1])
    kax.set_axis_off()
    order = {}
    for tag, ax in zip(COMP, (ax_tm, ax_em, ax_eg)):
        order[tag] = draw_c_block(ax, xc, tag, cnames)
    present = set(xc.strip_class) | set(b[b.drawn].strip_class) | set(a.loc[a.family, "strip_class"])
    hs = family_key_handles(present)
    hs += fs.cell_handles(zero=True, not_detected=False, not_assessed=True,
                          labels={"zero": "0 = not detected",
                                  "not_assessed": "single exon, not assessable; excluded run"})
    leg = kax.legend(handles=hs, labels=[(h[0] if isinstance(h, tuple) else h).get_label() for h in hs],
                     loc="center left", ncol=1, title="type\nlighter shade: divergent, nearest type",
                     handler_map={**fs.marks.HANDLER_MAP, tuple: HandlerTuple(ndivide=None)})
    leg.get_title().set_fontweight("bold")
    leg._legend_box.align = "left"
    leg.set_in_layout(False)           # placed in the free space beside the two Echinococcus blocks

    label_strong()
    fs.panel_letters([ax_a, axes_b[0], ax_tm])

    # ------------------------------------------------------------------ plotted data
    pa = a.assign(panel="A")
    pcomp = cds.assign(panel="A, composition")
    rows_c = []
    for tag in COMP:
        genes, stg, _cb = order[tag]
        sub = xc[xc.species_tag == tag].copy()
        sub["column_order"] = sub.gene_id.map({g: i for i, g in enumerate(genes)})
        sub["row_order"] = sub.stage.map({s: i for i, s in enumerate(stg)})
        rows_c.append(sub)
    pc_ = pd.concat(rows_c, ignore_index=True)[
        ["panel", "species_tag", "gene_id", "member_set", "family_class", "named_type_call", "nearest_named_type",
         "strip_class", "displayed_class", "published_name_label", "stage", "stage_label", "n", "stage_flag", "excluded", "mean_tpm", "log10_tpm_plus_1",
         "model_unreliable", "unreliable_model", "column_order", "row_order", "n_genes_drawn", "n_members_frozen",
         "species_vmax_log10"]]
    pb = b.assign(row_order=b.gene_id.map({g_: i for i, g_ in enumerate(gb.gene_id)}))
    plotted = pd.concat([pa, pcomp, pb, pc_], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY", allow_raster=False)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
