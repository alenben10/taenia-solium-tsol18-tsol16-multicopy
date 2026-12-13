#!/usr/bin/env python3
"""FigS17: stage profile of every family gene model in the comparator species, including the oncA-like FnIII group.

Turned heat maps in the grammar of Fig 6C: stage libraries as rows (word-exact labels of consistency_rules section 5,
developmental order, 'n = k' at the right, libraries that contain eggs marked in the label, the excluded
E. multilocularis run hatched), gene models as columns under a FAMILY strip, log10(mean TPM + 1) on seq_blue with one
colour scale per species, equal cells in every block. Classes: OAF with rule-based named type (frozen membership:
named_type_call; divergent members by nearest_named_type, lighter shade, only where the type applies to the genus),
OAF unnamed, mixed (OAF and oncA-like units) and oncA-like only. T. multiceps (153 gene models) does not fit one row at
1.1 mm per column: its block is wrapped into two rows with the same stage rows and the same colour scale, OAF and
mixed gene models in the first, oncA-like gene models in the second. Models flagged split or disrupted: a hatched cell
under the column. Named comparator genes are labelled where a registered table names them (EM95; EG95_n identifiers).
The H. microstoma block of the stage table is not drawn: its two rows are not family genes (no OAF or oncA-like unit;
genes of a hierarchical orthogroup that holds T. solium family genes). No stage-call marker (Fig 6C ruling, STYLE_GUIDE
7.8): the per-gene call is in the plotted-data table only. Descriptive, single libraries, no test.

Inputs (figio): xsp_family_stage, xsp_family_calls, family_membership, tree_tips.
Shared helpers imported from fig6_stage.py (import has no side effect): strip_label, family_key_handles,
comparator_names, stage_rows, row_text, displayed_class, NAMED_ORDER, CELL_C. draw_block() is an adapted copy of
fig6_stage.draw_c_block (shared scale across the wrapped rows; one colour bar per species; oncA-like rank).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation, blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import matrix as FM  # noqa: E402
from figstyle import semantics as S  # noqa: E402
from fig6_stage import (CELL_C, NAMED_ORDER, comparator_names, displayed_class, family_key_handles,  # noqa: E402
                        row_text, stage_rows, strip_label)

FIG = "FigS17"
# layout (mm): label column left of X0; space above a block for named-gene heads / type brackets / the strip only
X0_MM = 59.0
TOP_MM, BOTTOM_MM, GAP_MM = 1.0, 1.0, 4.0
ABOVE_NAMED_MM, ABOVE_TYPES_MM, ABOVE_STRIP_MM = 9.0, 13.0, 4.5
BELOW_SPLIT_MM, BELOW_MM = 5.5, 1.0
KEY_MM, KEY_INDENT_MM = 16.0, 55.0
COMP = ["tmul", "emul", "egra"]
# member_set of the stage table -> family_class of the frozen membership
SET_TO_CLASS = {"OAF": "OAF_member", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like"}
CALL_COLUMNS = {"oncosphere_enriched": "n_oncosphere_enriched",
                "oncosphere_expressed_not_enriched": "n_oncosphere_expressed_not_enriched",
                "other_stage_max": "n_other_stage_max", "not_expressed": "n_not_expressed"}
CALL_WORDS = {"oncosphere_enriched": "oncosphere-enriched",
              "oncosphere_expressed_not_enriched": "expressed in oncospheres, not enriched",
              "other_stage_max": "maximal in another stage", "not_expressed": "not expressed"}
# E. granulosus: the only other library (adult) contains eggs -> 'expressed in activated oncospheres', never enriched
EGRA_WORD = "expressed in activated oncospheres"


def strip_rank(lab: str) -> tuple:
    """type order: named types, divergent members (by nearest type), OAF unnamed, mixed, oncA-like"""
    if lab in NAMED_ORDER:
        return (0, NAMED_ORDER.index(lab))
    if lab.startswith("divergent_"):
        return (1, NAMED_ORDER.index(lab.split("_", 1)[1]))
    return {"oaf": (2, 0), "mixed": (3, 0), "onca": (4, 0)}[lab]


# ================================================================================================== data
def data(xs, mem):
    m = mem[mem.tag.isin(COMP)].copy()
    m["in_OAF_b"] = m.in_OAF.astype(str) == "True"
    m["in_onca_b"] = m.in_oncA_like.astype(str) == "True"
    m["strip_class"] = [strip_label(a, b_, c, t) if o else ("onca" if q else None)
                        for a, b_, c, t, o, q in zip(m.family_class, m.named_type_call, m.nearest_named_type, m.tag,
                                                     m.in_OAF_b, m.in_onca_b)]
    x = xs[xs.species_tag.isin(COMP)].copy()
    unknown = sorted(set(x.member_set) - set(SET_TO_CLASS))
    if unknown:
        raise ValueError(f"member_set values without a class: {unknown}")
    x = x.merge(m[["tag", "gene_id", "family_class", "named_type_call", "nearest_named_type", "strip_class"]],
                left_on=["species_tag", "gene_id"], right_on=["tag", "gene_id"], how="left")
    if x.family_class.isna().any():
        bad = x[x.family_class.isna()].gene_id.unique()[:5]
        raise ValueError(f"comparator genes not in the frozen membership: {list(bad)}")
    clash = x[x.member_set.map(SET_TO_CLASS) != x.family_class]
    if len(clash):
        raise ValueError(f"stage-table class differs from the frozen membership: "
                         f"{clash[['species_tag', 'gene_id', 'member_set', 'family_class']].drop_duplicates()[:5]}")
    x["excluded"] = (x.n == 0) | x.stage_flag.fillna("").str.contains("excluded_run")
    x["log10_tpm_plus_1"] = np.where(x.excluded, np.nan, np.log10(x.mean_tpm + 1))
    x["unreliable_model"] = x.model_unreliable == "yes"
    x["stage_label"] = [S.stage_label(s, t) for s, t in zip(x.stage, x.species_tag)]
    x["call_kind"] = x.call.str.split(":").str[0]
    x["call_label"] = [EGRA_WORD if (t == "egra" and k in ("oncosphere_enriched",
                                                           "oncosphere_expressed_not_enriched"))
                       else CALL_WORDS[k] for t, k in zip(x.species_tag, x.call_kind)]
    x["wrap"] = np.where((x.species_tag == "tmul") & (x.family_class == "oncA_like"), 2, 1)
    frozen = m.groupby(["tag", "family_class"]).gene_id.nunique()
    x["n_members_frozen_class"] = [int(frozen.get((t, c), 0)) for t, c in zip(x.species_tag, x.family_class)]
    drawn = x.groupby(["species_tag", "family_class"]).gene_id.nunique()
    x["n_drawn_class"] = [int(drawn[(t, c)]) for t, c in zip(x.species_tag, x.family_class)]
    x["species_vmax_log10"] = x.species_tag.map(x.groupby("species_tag").log10_tpm_plus_1.max())
    x["displayed_class"] = x.strip_class.map(displayed_class)
    x["panel"] = "A"
    return x, m


def check_against_table_s18(x, calls, m):
    """the figure shows the same genes and calls as Table S18 (xsp_family_calls, grouping family_class)"""
    g = x.drop_duplicates(["species_tag", "gene_id"])
    for (tag, cls), sub in g.groupby(["species_tag", "family_class"]):
        row = calls[(calls.species_tag == tag) & (calls.grouping == "family_class") & (calls.group == cls)]
        if len(row) != 1:
            raise ValueError(f"Table S18 source has no row for {tag} {cls}")
        row = row.iloc[0]
        if int(row.n_in_tpm_matrix) != len(sub):
            raise ValueError(f"{tag} {cls}: {len(sub)} genes drawn, {int(row.n_in_tpm_matrix)} in Table S18")
        n_frozen = int(((m.tag == tag) & (m.family_class == cls)).sum())
        if int(row.n_members) != n_frozen:
            raise ValueError(f"{tag} {cls}: Table S18 {int(row.n_members)} members, freeze {n_frozen}")
        vc = sub.call_kind.value_counts()
        for k, col in CALL_COLUMNS.items():
            if int(vc.get(k, 0)) != int(row[col]):
                raise ValueError(f"{tag} {cls} {k}: {int(vc.get(k, 0))} in the stage table, {int(row[col])} in "
                                 f"Table S18")
    # libraries per stage = the column heads of Table S18 (n_per_stage)
    for tag in COMP:
        r = calls[(calls.species_tag == tag) & (calls.grouping == "all_members")].iloc[0]
        nps = dict(kv.split("=") for kv in str(r.n_per_stage).split(";"))
        st = x[x.species_tag == tag].drop_duplicates("stage").set_index("stage").n
        for s, n in st.items():
            if s in nps and int(float(nps[s])) != int(n):
                raise ValueError(f"{tag} {s}: n = {int(n)} here, {nps[s]} in Table S18")


def order_genes(d, stages):
    P = d.pivot_table(index="gene_id", columns="stage", values="log10_tpm_plus_1", dropna=False)[stages]
    g = d.drop_duplicates("gene_id").set_index("gene_id")
    arr = P.fillna(-1).to_numpy()
    o = pd.DataFrame({"gene_id": P.index, "rank": [strip_rank(g.strip_class[i]) for i in P.index],
                      "peak_stage": arr.argmax(axis=1), "peak": arr.max(axis=1)})
    o.loc[o.peak <= 0, "peak_stage"] = len(stages)          # not expressed in any library: last within its type
    o = o.sort_values(["rank", "peak_stage", "peak"], ascending=[True, True, False])
    return o.gene_id.tolist(), P


# ================================================================================================== drawing
def heading(ax, text, italic=True):
    """bold (italic) block heading at the left edge of the sub-figure, on the line of the FAMILY strip"""
    sf = ax.get_figure()
    yt = G.pt_transform(ax.get_figure(root=True)) + ScaledTranslation(0, 1.0, ax.transAxes)
    tr = blended_transform_factory(sf.transSubfigure, yt)
    t = ax.text(0.004, (1.5 + 1.25) / 25.4 * 72, text, transform=tr, ha="left", va="center")
    t.set_fontweight("bold")
    if italic:
        fs.text.italic_text(t, bold=True)
    return t


def draw_block(ax, xc, tag, wrap, cnames, norm, *, colourbar=True):
    d_all = xc[xc.species_tag == tag]
    d = d_all[d_all.wrap == wrap]
    stages = [s.value for s in S.stages(tag) if s.value in set(d.stage)]
    genes, P = order_genes(d, stages)
    g = d.drop_duplicates("gene_id").set_index("gene_id")
    V = P.loc[genes, stages].to_numpy().T                    # stages as rows, genes as columns
    ax.set_anchor("W")
    fs.heatmap(ax, V, norm=norm, annotate=False, cell_mm=CELL_C)
    n = d_all.drop_duplicates("stage").set_index("stage").n
    stage_rows(ax, [S.stage_label(s, tag) for s in stages], [n[s] for s in stages])
    cls = [g.strip_class[i] for i in genes]
    fs.strip_cells(ax, np.arange(len(genes)) + 0.5, cls, orient="h", side="top", heading="type")
    tr = G.y_points_from_axes(ax, 0.0)
    w_pt, gap_pt = 2.5 / 25.4 * 72, 1.5 / 25.4 * 72
    unrel = [bool(g.unreliable_model[i]) for i in genes]
    for i, u in enumerate(unrel):
        if u:
            ax.add_patch(Rectangle((i + 0.08, -(gap_pt + w_pt)), 0.84, w_pt, transform=tr, clip_on=False,
                                   **S.CELL_STATES["not_assessed"].patch_kw()))
    if any(unrel):
        row_text(ax, "split or disrupted model", dy_pt=-(gap_pt + w_pt / 2), frac=0.0)
    y0 = 1.5 / 25.4 * 72 + 2.5 / 25.4 * 72 + 1.5
    trb = G.y_points_from_axes(ax, 1.0)
    named = [(i, *cnames[(tag, gg)]) for i, gg in enumerate(genes) if (tag, gg) in cnames]
    if named:
        # named genes: horizontal heads above the strip, fanned to the right where neighbours would touch, each on
        # a hair leader to its column (as in Fig 6C)
        fig = ax.get_figure(root=True)
        r_ = fig.canvas.get_renderer()
        cw_pt = CELL_C[0] / 25.4 * 72
        y_lab = y0 + 3.5
        x_prev = -1e9
        heads = []
        i0 = named[0][0]
        for i, text, italic in named:
            tmp = ax.text(0, 0, text)
            tw_pt = tmp.get_window_extent(r_).width / fig.dpi * 72
            tmp.remove()
            col_pt = (i - i0) * cw_pt
            x_lab = max(col_pt - tw_pt / 2, x_prev + 4.0)
            x_prev = x_lab + tw_pt
            t = ax.text(i0 + 0.5, y_lab, text, ha="left", va="bottom",
                        transform=trb + ScaledTranslation(x_lab / 72, 0, fig.dpi_scale_trans))
            t.set_in_layout(False)
            heads.append(t)
            if italic:
                fs.text.italic_text(t)
            dx = x_lab + tw_pt / 2 - col_pt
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
    heading(ax, S.species_entry(tag).short)
    cb = None
    if colourbar:
        vmax = norm.vmax
        ticks = [t for t in (0, 100, 10000) if np.log10(t + 1) <= vmax]
        cb = fs.colourbar(ax.get_figure(), ax, cmap="seq_blue", norm=norm, label="Mean TPM",
                          ticks=[np.log10(t + 1) for t in ticks], tick_labels=[fs.text._plain(t) for t in ticks],
                          length_mm=max(10.0, min(22.0, len(stages) * CELL_C[1])), pad_mm=10.0)
    return genes, stages, cb


# ================================================================================================== main
def main():
    fs.use()
    xs = figio.load("xsp_family_stage")
    calls = figio.load("xsp_family_calls")
    mem = figio.load("family_membership")
    tips = figio.load("tree_tips")
    out = figio.outdir()

    xc, m = data(xs, mem)
    check_against_table_s18(xc, calls, m)
    cnames = comparator_names(tips, xc)
    xc["published_name_label"] = [cnames.get((t, g), ("", False))[0] for t, g in zip(xc.species_tag, xc.gene_id)]
    norms = {t: fs.seq_norm(0, float(xc.loc[xc.species_tag == t, "log10_tpm_plus_1"].max())) for t in COMP}

    # ---- layout in mm (layout engine off): every cell CELL_C in every block; blocks stacked, key below
    blocks = [("tmul", 1), ("tmul", 2), ("emul", 1), ("egra", 1)]
    geo, y = [], TOP_MM
    for tag, wrap in blocks:
        d = xc[(xc.species_tag == tag) & (xc.wrap == wrap)]
        n_g, n_s = d.gene_id.nunique(), d.stage.nunique()
        named = any((tag, g) in cnames for g in d.gene_id.unique())
        has_named_type = d.strip_class.isin(NAMED_ORDER).any()
        above = ABOVE_NAMED_MM if named else (ABOVE_TYPES_MM if has_named_type else ABOVE_STRIP_MM)
        below = BELOW_SPLIT_MM if d.unreliable_model.any() else BELOW_MM
        y += above
        geo.append((tag, wrap, y, n_g * CELL_C[0], n_s * CELL_C[1]))
        y += n_s * CELL_C[1] + below + GAP_MM
    height = int(np.ceil((y + KEY_MM + BOTTOM_MM) / 5.0) * 5)
    fig, _ = fs.figure(fs.W2, height, rows=0)
    fig.set_layout_engine("none")
    W = fs.W2 / fs.MM

    def rect(x0, y0, w, h):
        return [x0 / W, 1 - (y0 + h) / height, w / W, h / height]

    order = {}
    seen = set()
    for tag, wrap, y0, w, h in geo:
        ax = fig.add_axes(rect(X0_MM, y0, w, h))
        order[(tag, wrap)] = draw_block(ax, xc, tag, wrap, cnames, norms[tag], colourbar=tag not in seen)
        seen.add(tag)
    kax = fig.add_axes(rect(X0_MM - KEY_INDENT_MM, y, W - X0_MM + KEY_INDENT_MM - 1, KEY_MM))
    kax.set_axis_off()

    present = set(xc.strip_class)
    hs = family_key_handles(present - {"onca"})
    if "onca" in present:
        hs.append(fs.family_handle("onca"))
    hs += fs.cell_handles(zero=True, not_detected=False, not_assessed=True,
                          labels={"zero": "0 = not detected", "not_assessed": "excluded run; split or disrupted model"})
    leg = kax.legend(handles=hs, labels=[(h[0] if isinstance(h, tuple) else h).get_label() for h in hs],
                     loc="upper left", ncol=3, title="type (lighter shade: divergent, nearest type)",
                     handler_map={**fs.marks.HANDLER_MAP, tuple: HandlerTuple(ndivide=None)})
    leg.get_title().set_fontweight("bold")
    leg._legend_box.align = "left"

    rows = []
    for (tag, wrap), (genes, stg, _cb) in order.items():
        sub = xc[(xc.species_tag == tag) & (xc.wrap == wrap)].copy()
        sub["column_order"] = sub.gene_id.map({g: i for i, g in enumerate(genes)})
        sub["row_order"] = sub.stage.map({s: i for i, s in enumerate(stg)})
        rows.append(sub)
    plotted = pd.concat(rows, ignore_index=True)[
        ["panel", "species_tag", "wrap", "gene_id", "member_set", "family_class", "named_type_call",
         "nearest_named_type", "strip_class", "displayed_class", "published_name_label", "stage", "stage_label", "n",
         "stage_flag", "excluded", "mean_tpm", "log10_tpm_plus_1", "model_unreliable", "unreliable_model", "call",
         "call_label", "column_order", "row_order", "n_drawn_class", "n_members_frozen_class",
         "species_vmax_log10"]]
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY", allow_raster=False)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
