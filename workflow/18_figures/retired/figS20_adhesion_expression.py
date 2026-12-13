#!/usr/bin/env python3
"""FigS20 (priority 3): expression of the strict adhesion-domain gene set of T. solium, one panel per RNA-seq study.

Turned layout (168 rows cannot be labelled at 8 pt): the canonical strict set (adhesome_master in_strict == 1) as
columns, grouped in blocks by primary adhesion-domain family in the census order (adhesion_families_config), each block
headed by a neutral bracket and its name with n; within a block, gene models by decreasing mean log10(mean TPM + 1)
over the eight stage groups of panels B-D (ordering only), gene models whose TPM is withheld last. Stage groups as
rows in registry order, one panel per study, 'n = k' libraries at the right:
A  Sadlowski et al. 2021 (egg, stool-derived): the egg RNA evidence class (unique spliced fragments; EGG_EVIDENCE
   ramp; 'single exon, not assessable' and 'not uniquely mappable' hatched). Never egg TPM.
B  Castaneda-Carpio et al. 2025 (cysticerci, not cultured and in culture), C Orrego et al. 2024 (cyst types),
D  Wang et al. 2021 (second study): log10(mean TPM + 1) on seq_blue, one colour scale per study (R2-37); 0 TPM as the
   lowest anchor; gene models whose salmon TPM is flagged unreliable (TPM counted on a WBPS19 transcript that is
   contradicted by RNA or differs from the selected model) hatched: TPM not shown (their spliced-read support per
   stage is Fig 6B, all of them being OAF gene models).
Only named genes (synonym table) are labelled, under panel D. No FAMILY colours (the egg classes are a second
categorical scale). Nothing about the adult worm.

Inputs (figio): adhesome_master, adhesome_counts_canonical, adhesion_families_config, family_membership (frozen),
gene_stage_summary, egg_evidence_genes, rnaseq_samples; key numbers adhesome_strict, strict_primary__<family>.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import palette as P  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG = "FigS20"
HEIGHT_MM = 120
MARGIN = 1.0                   # mm page margin
ROW_MM = 4.4                   # mm per stage-group row
GAP_COLS = 1.6                 # empty columns between family blocks
PANEL_GAP_MM = 5.5             # mm between panels (room for the study heading in the label column)
N_COL_MM = 10.0                # mm right of the cells for 'n = k'
KEY2_X = 58.0                  # mm: left edge of the cell-state key
CB_LEN_MM, CB_PITCH_MM = 19.0, 23.0   # mm: colour-bar length and centre-to-centre pitch (labels about 20 mm wide)
HEAD_SPACING_MM = 4.3          # mm between the anchors of two 45-degree block headings
KEY_MM = 22.0                  # mm of the key row at the bottom (two keys and three colour bars side by side)
UNRELIABLE = "salmon TPM unreliable"
OAF_ID = "taeniid_onco_antigen"
# block headings (display words; the census labels of adhesion_families_config are full sentences)
SHORT = {OAF_ID: "OAF", "protocadherin": "protocadherins", "cadherin": "cadherins", "integrin": "integrins",
         "selectin": "selectins", "adhesion_gpcr": "adhesion GPCRs", "icam": "ICAM domain", "claudin": "claudins",
         "laminin": "laminins", "fibronectin_matrix": "fibronectin type I", "aggrecan_link": "link module",
         "galectin": "galectins", "lectin_ctype": "C-type lectins", "collagen": "collagens", "catenin": "catenins",
         "alpha_catulin": "alpha-catulin", "vinculin_talin": "vinculin and talin", "tsp1": "TSP1 repeat",
         "cub": "CUB domain", "ldla": "LDL receptor class A", "vwa": "VWA domain", "igsf": "Ig superfamily",
         "fn3": "FnIII domain", "egf": "EGF-like", "cam_named": "named CAMs", "lectin_other": "other lectins"}
EGG_EXTRA = {"not_assessable": "not_assessable_single_exon"}   # 'not uniquely mappable' drawn as not assessable


def study_label(paper: str) -> tuple[str, int]:
    m = re.match(r"(\S+)\s.*?et al\.\s+(\d{4})", paper)
    if not m:
        raise ValueError(f"cannot read author and year from {paper!r}")
    return f"{m.group(1)} et al. {m.group(2)}", int(m.group(2))


def load_data():
    keep = ["gene_id", "primary_family", "in_strict", "expression_reliability_flag", "corrected_name",
            "egg_rna_evidence"]
    master = figio.load("adhesome_master", low_memory=False)
    canon = figio.load("adhesome_counts_canonical")
    cfg = figio.load("adhesion_families_config")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    gss = figio.load("gene_stage_summary")
    egg = figio.load("egg_evidence_genes", usecols=["gene_id", "egg_rna_evidence", "assessable"])
    samples = figio.load("rnaseq_samples")

    st = master.loc[master.in_strict.astype(int) == 1, keep + [c for c in master.columns
                                                               if c.startswith("mean_TPM__")]].copy()
    n_key = int(float(fs.numbers.value("adhesome_strict")))
    n_can = int(canon.loc[canon.species_tag == "tsol_wbps", "strict_new"].iloc[0])
    if not (len(st) == n_key == n_can):
        raise AssertionError(f"strict set: {len(st)} genes in adhesome_master, key {n_key}, canonical {n_can}")
    for fam, k in st.primary_family.value_counts().items():
        kn = int(float(fs.numbers.value(f"strict_primary__{fam}")))
        if kn != k:
            raise AssertionError(f"strict genes of {fam}: {k} vs key number {kn}")
    fam_order = [f for f in cfg.family_id if f in set(st.primary_family)]
    if set(fam_order) != set(st.primary_family):
        raise AssertionError(f"families not in the census configuration: {set(st.primary_family) - set(fam_order)}")
    # OAF block = the frozen OAF gene models of T. solium (CONTRIBUTING 6.2)
    m = mem[(mem.tag == "tsol_wbps") & (mem.in_OAF.str.lower() == "true")]
    oaf = set(m.gene_id)
    blk = set(st.loc[st.primary_family == OAF_ID, "gene_id"])
    if blk != oaf:
        raise AssertionError(f"OAF block differs from the frozen membership: {sorted(blk ^ oaf)[:5]}")
    # egg classes: three sources agree (Table S17 reads egg_evidence_genes)
    e = egg.set_index("gene_id").egg_rna_evidence
    g = gss.set_index("gene_id")
    bad = [x for x in st.gene_id if not (e[x] == g.loc[x, "egg_rna_evidence"] == st.set_index("gene_id").loc[x,
           "egg_rna_evidence"])]
    if bad:
        raise AssertionError(f"egg RNA evidence class differs between inputs for {bad[:5]}")
    stages = [s.value for s in S.stages("tsol")]
    tpm_stages = [s for s in stages if s != "egg"]
    for s in tpm_stages:
        diff = np.abs(g.loc[st.gene_id, f"mean_TPM__{s}"].to_numpy() - st[f"mean_TPM__{s}"].to_numpy())
        if np.nanmax(diff) > 1e-6:
            raise AssertionError(f"mean TPM of {s} differs between gene_stage_summary and adhesome_master")
    lib = samples[samples.included.astype(str).str.lower() == "yes"]
    n_lib = lib.groupby("stage_group").run.size()
    for s in stages:
        v = g.loc[st.gene_id, f"n__{s}"].unique()
        if len(v) != 1 or int(v[0]) != int(n_lib.get(s, 0)):
            raise AssertionError(f"libraries of {s}: manifest {n_lib.get(s, 0)}, gene_stage_summary {v}")
    study = lib.drop_duplicates("stage_group").set_index("stage_group")[["study", "paper"]]
    n_unrel = int(master.expression_reliability_flag.fillna("").str.contains(UNRELIABLE).sum())
    try:
        k_unrel = int(float(fs.numbers.value("genes_expression_unreliable_model")))
        if k_unrel != n_unrel:
            msg = (f"{FIG}: adhesome_master flags {n_unrel} adhesion-domain genes with unreliable salmon TPM; key "
                   f"number genes_expression_unreliable_model = {k_unrel}")
            figio.note(msg)
            print("WARNING " + msg, file=sys.stderr)
    except KeyError:
        pass
    return st, cfg, fam_order, g, e, egg.set_index("gene_id"), n_lib, study, stages, tpm_stages


def order_columns(st, fam_order, tpm_stages):
    st = st.copy()
    st["withheld"] = st.expression_reliability_flag.fillna("").str.contains(UNRELIABLE)
    logv = np.log10(st[[f"mean_TPM__{s}" for s in tpm_stages]].to_numpy(float) + 1)
    st["mean_log10"] = np.where(st.withheld, -1.0, logv.mean(axis=1))
    st["fam_rank"] = st.primary_family.map(fam_order.index)
    st = st.sort_values(["fam_rank", "withheld", "mean_log10", "gene_id"],
                        ascending=[True, True, False, True]).reset_index(drop=True)
    pos, x, prev = [], 0.0, None
    for f in st.primary_family:
        if prev is not None and f != prev:
            x += GAP_COLS
        pos.append(x)
        x += 1.0
        prev = f
    st["x"] = pos
    st["n_family"] = st.primary_family.map(st.primary_family.value_counts())
    st["family_heading"] = [f"{SHORT[f]} ({n})" for f, n in zip(st.primary_family, st.n_family)]
    names = []
    for c in st.corrected_name:
        try:
            names.append(fs.text.gene_plain(c) if isinstance(c, str) and c != "unnamed" and "(" not in c else "")
        except KeyError:
            names.append("")
    st["display_name"] = names
    return st, x


def draw_cells(ax, st, rows, values, norm, kind):
    """one rectangle per gene x row (columns abut; rows separated by a white gap); withheld runs as one hatched box"""
    for r, key in enumerate(rows):
        run = None
        for i, g in enumerate(st.itertuples()):
            if kind == "egg":
                lv = S.level("EGG_EVIDENCE", EGG_EXTRA.get(values[key][g.gene_id], values[key][g.gene_id]))
                ax.add_patch(Rectangle((g.x, r + 0.08), 1, 0.84, **lv.patch_kw(), zorder=1))
                continue
            if g.withheld:
                run = [g.x, g.x + 1] if run is None or abs(run[1] - g.x) > 1e-9 else [run[0], g.x + 1]
                nxt = st.withheld.iloc[i + 1] if i + 1 < len(st) else False
                if not nxt:
                    ax.add_patch(Rectangle((run[0], r + 0.08), run[1] - run[0], 0.84,
                                           **S.CELL_STATES["not_assessed"].patch_kw(), zorder=1))
                    run = None
                continue
            v = values[key][g.gene_id]
            fc = P.SEQ_ANCHORS[0] if v == 0 else P.map_colour(P.SEQ_BLUE, norm, np.log10(v + 1))
            ax.add_patch(Rectangle((g.x, r + 0.08), 1, 0.84, facecolor=fc, edgecolor="none", linewidth=0, zorder=1))
    ax.set_ylim(len(rows), 0)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([S.stage_label(k, "tsol") for k in rows])
    ax.set_xticks([])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def isotonic_spread(c, s, lo, hi):
    """positions >= s apart, as close as possible to c (pool-adjacent-violators on c_i - i s), clamped to [lo, hi]"""
    q = [ci - i * s for i, ci in enumerate(c)]
    blocks = []
    for v in q:
        blocks.append([v, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            a, b = blocks.pop(), blocks.pop()
            blocks.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
    fit = [v for v, n in blocks for _ in range(n)]
    p = [f + i * s for i, f in enumerate(fit)]
    shift = max(0.0, p[-1] - hi) if p else 0.0
    p = [x - shift for x in p]
    shift = max(0.0, lo - p[0]) if p else 0.0
    return [x + shift for x in p]


def main():
    fs.use()
    st, cfg, fam_order, gss, egg_cls, egg_tab, n_lib, study, stages, tpm_stages = load_data()
    out = figio.outdir()
    st, ncols = order_columns(st, fam_order, tpm_stages)

    # panels = studies in registry order of their stage groups
    panels = []
    for s in stages:
        sd = study.loc[s, "study"]
        if not panels or panels[-1][0] != sd:
            panels.append((sd, []))
        panels[-1][1].append(s)
    if panels[0][1] != ["egg"]:
        raise ValueError("the egg libraries are expected as the first study")

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    fig.set_layout_engine("none")
    W, H = fig.get_size_inches() * 25.4
    r_ = fig.canvas.get_renderer()

    # label column from the longest stage label
    probe = [fig.text(0, 0, S.stage_label(s, "tsol")) for s in stages]
    lab_mm = max(t.get_window_extent(r_).width for t in probe) / fig.dpi * 25.4
    for t in probe:
        t.remove()
    x0 = MARGIN + lab_mm + 1.5
    x1 = W - MARGIN - N_COL_MM
    cw = (x1 - x0) / ncols                      # mm per column

    # block headings: longest heading sets the header height (45 degrees)
    heads = st.drop_duplicates("primary_family")[["primary_family", "family_heading", "n_family", "x"]]
    probe = [fig.text(0, 0, h) for h in heads.family_heading]
    head_w = [t.get_window_extent(r_).width / fig.dpi * 25.4 for t in probe]
    for t in probe:
        t.remove()
    head_h = max(head_w) * np.sin(np.pi / 4) + 6.5
    top = MARGIN + head_h
    hax = fig.add_axes([x0 / W, 1 - top / H, (x1 - x0) / W, (head_h - 0.5) / H])
    hax.set_axis_off()
    hax.set_xlim(0, ncols)
    hax.set_ylim(0, head_h - 0.5)              # y in mm above the cells

    # panel axes
    axes, letter_anchors, y = [], [], top + 1.0
    for j, (sd, rows) in enumerate(panels):
        if j:
            y += PANEL_GAP_MM
        h = ROW_MM * len(rows)
        ax = fig.add_axes([x0 / W, 1 - (y + h) / H, (x1 - x0) / W, h / H])
        ax.set_xlim(0, ncols)
        axes.append((ax, sd, rows))
        # letter anchor: an empty 1-mm axes at the page margin, top-aligned with the panel's first row, so that the
        # four letters share one left edge whatever the length of the stage labels (panel_letters places at its left)
        lax = fig.add_axes([MARGIN / W, 1 - (y + 1.0) / H, 1.0 / W, 1.0 / H])
        lax.set_axis_off()
        letter_anchors.append(lax)
        y += h
    y_cells_end = y

    # draw
    plotted = []
    tpm = {s: dict(zip(st.gene_id, st[f"mean_TPM__{s}"])) for s in tpm_stages}
    norms = {}
    for ax, sd, rows in axes:
        lab, year = study_label(study.loc[rows[0], "paper"])
        if rows == ["egg"]:
            draw_cells(ax, st, rows, {"egg": egg_cls.to_dict()}, None, "egg")

        else:
            vmax = max(np.log10(st.loc[~st.withheld, f"mean_TPM__{s}"].max() + 1) for s in rows)
            norms[sd] = fs.seq_norm(0, vmax)
            draw_cells(ax, st, rows, tpm, norms[sd], "tpm")
        trn = fs.geometry.x_points_from_axes(ax, 1.0)
        for i, s in enumerate(rows):
            ax.text(3.0, i + 0.5, fs.n_label(int(n_lib[s])), transform=trn, ha="left", va="center")
        # study heading in the label column, just above the first row
        t = ax.annotate(lab, (0, 1), xycoords="axes fraction", xytext=(-3, 2.5),
                        textcoords="offset points", ha="right", va="bottom")
        t.set_fontweight("bold")
        for s in rows:
            for g in st.itertuples():
                rec = dict(panel="ABCD"[[a[1] for a in axes].index(sd)], study=sd, study_label=lab,
                           study_year=year, stage_group=s, stage_label=S.stage_label(s, "tsol"),
                           n_libraries=int(n_lib[s]), gene_id=g.gene_id, display_name=g.display_name,
                           family_id=g.primary_family, family_heading=g.family_heading, n_family=int(g.n_family),
                           column_order=int(np.round(g.x)), column_x=g.x)
                if s == "egg":
                    ev = egg_cls[g.gene_id]
                    rec.update(egg_rna_evidence=ev, egg_assessable=egg_tab.loc[g.gene_id, "assessable"],
                               egg_class_label=S.level("EGG_EVIDENCE", EGG_EXTRA.get(ev, ev)).label,
                               state="egg RNA evidence class")
                else:
                    v = float(tpm[s][g.gene_id])
                    rec.update(mean_tpm=v, log10_tpm_plus_1=np.log10(v + 1), log2_tpm_plus_1=np.log2(v + 1),
                               state=("TPM withheld: unreliable gene model" if g.withheld
                                      else "0 TPM" if v == 0 else "value"),
                               study_vmax_log10=norms[sd].vmax)
                plotted.append(rec)

    # block brackets and 45-degree headings with leaders
    c = [(r.x + r.x + r.n_family) / 2 for r in heads.itertuples()]      # block centres (columns)
    s_col = HEAD_SPACING_MM / cw
    hi = [(W - MARGIN - x0) / cw - w * np.cos(np.pi / 4) / cw for w in head_w]
    p = isotonic_spread(c, s_col, 0.0, min(hi))
    y_br, y_lab = 0.8, 4.2                                         # mm above the cells
    for r, cc, pp in zip(heads.itertuples(), c, p):
        hax.plot([r.x + 0.1, r.x + r.n_family - 0.1], [y_br, y_br], solid_capstyle="butt")
        dx_pt = (pp - cc) * cw / 25.4 * 72
        dy_pt = (y_lab - 0.6 - y_br) / 25.4 * 72
        fs.marks.leader(hax, cc, y_br, dx_pt, dy_pt, shrink_pt=0.0)
        hax.text(pp, y_lab, r.family_heading, rotation=45, rotation_mode="anchor", ha="left", va="bottom")

    # named genes under the last panel
    ax_last = axes[-1][0]
    named = st[st.display_name != ""]
    if len(named):
        cx = list(named.x + 0.5)
        probe = [fig.text(0, 0, n) for n in named.display_name]
        nw = [t.get_window_extent(r_).width / fig.dpi * 25.4 for t in probe]
        for t in probe:
            t.remove()
        gap = (max(nw) + 2.0) / cw
        px = isotonic_spread(cx, gap, 0.0, ncols)
        for (g, cxi, pxi) in zip(named.itertuples(), cx, px):
            dy = -7.0
            fs.marks.leader(ax_last, cxi, len(axes[-1][2]), (pxi - cxi) * cw / 25.4 * 72, dy + 1.0, shrink_pt=0.0)
            t = ax_last.annotate(g.display_name, (cxi, len(axes[-1][2])), xytext=((pxi - cxi) * cw / 25.4 * 72, dy),
                                 textcoords="offset points", ha="center", va="top")
            fs.text.italic_text(t)

    # key row under the panels: egg classes (A) | cell states (B-D) | one colour bar per TPM study, side by side
    y_key = y_cells_end + 9.0
    kax = fig.add_axes([MARGIN / W, 1 - (y_key + KEY_MM) / H, 54 / W, KEY_MM / H])
    kax.set_axis_off()
    present = [k for k in S.EGG_EVIDENCE if k in set(egg_cls[st.gene_id].map(lambda v: EGG_EXTRA.get(v, v)))]
    hs = []
    for k in present:
        lv = S.EGG_EVIDENCE[k]
        lab = lv.label if k != "not_assessable_single_exon" else "single exon or not uniquely mappable"
        hs.append(Rectangle((0, 0), 1, 1, **lv.patch_kw(), label=lab))
    leg = kax.legend(handles=hs, loc="upper left", title="A: egg RNA evidence class")
    leg.get_title().set_fontweight("bold")
    leg._legend_box.align = "left"
    kax2 = fig.add_axes([KEY2_X / W, 1 - (y_key + KEY_MM) / H, 40 / W, KEY_MM / H])
    kax2.set_axis_off()
    hs2 = [Rectangle((0, 0), 1, 1, facecolor=P.SEQ_ANCHORS[0], edgecolor=fs.N300, linewidth=fs.LW_HAIR,
                     label="0 TPM"),
           Rectangle((0, 0), 1, 1, **S.CELL_STATES["not_assessed"].patch_kw(),
                     label="TPM not shown:\nunreliable gene model")]
    leg2 = kax2.legend(handles=hs2, loc="upper left", title="B–D: cell states")
    leg2.get_title().set_fontweight("bold")
    leg2._legend_box.align = "left"
    ticks = [0, 10, 100, 1000]
    for j, (ax, sd, rows) in enumerate(axes[1:]):
        nrm = norms[sd]
        tk = [t for t in ticks if np.log10(t + 1) <= nrm.vmax + 1e-9]
        cb_c = W - MARGIN - CB_PITCH_MM / 2 - (len(axes) - 2 - j) * CB_PITCH_MM     # bar centres B, C, D left to right
        anchor = fig.add_axes([cb_c / W, 1 - (y_key + 1.0) / H, 1e-3, 1e-3])
        anchor.set_axis_off()
        fs.colourbar(fig, anchor, cmap="seq_blue", norm=nrm, label=f"{'BCD'[j]}: mean TPM",
                     ticks=[np.log10(t + 1) for t in tk], tick_labels=[fs.text._plain(t) for t in tk], orient="h",
                     length_mm=CB_LEN_MM, at_mm=(0.0, 0.0), at_from=(0.0, 0.0))

    fs.panel_letters(letter_anchors)
    data = pd.DataFrame(plotted)
    fs.save(fig, FIG, data=data, outdir=out, colour_scale=None, allow_raster=False)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
