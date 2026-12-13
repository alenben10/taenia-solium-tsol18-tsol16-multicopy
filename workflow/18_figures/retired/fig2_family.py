#!/usr/bin/env python3
"""Fig2: the family and where it is found.

A  units in the component holding the prototype units against the single-linkage threshold (bits), taeniid and
   non-taeniid units, OAF and oncA-like FnIII group; boundary band, rule floor, three join levels, rug of the join
   levels between named types.
B  recall of simulated units against simulated divergence; expected divergence at the Taeniidae-Hymenolepididae and
   Taeniidae-Mesocestoididae splits; inter-quartile range of pair rates (not a confidence interval).
C  printed counts of annotated gene models per gene set (no colour scale), genome search (presence only), the
   undecided M. corti group, gene-set completeness.
D  the T. multiceps arrays above the bracketed, empty H. microstoma interval at the three array positions.

Reads only registry inputs (figio); every printed number comes from the plotted data or the key-number tables.
Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B fig2_family.py
"""
import sys

from pathlib import Path  # noqa: E402
HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG = "Fig2"
TAENIID_GROUPS = ("taenia", "taeniidae_other")


def _is_taeniid(tag: str) -> bool:
    return S.species_entry(tag).group in TAENIID_GROUPS


# ============================================================================================== panel A data
def data_a():
    """long table: threshold_bits, group (family key), taeniid / non-taeniid units (reference units excluded)"""
    e = figio.load("unit_linkage_components")
    e = e.assign(fam=[fs.family_of(g).key for g in e.group])
    rows = [dict(threshold_bits=float(r.threshold_bits), fam=r.fam, taeniid_units=int(r.n_taeniid_units),
                 nontaeniid_units=int(r.n_nontaeniid_units), source="unit_linkage_components")
            for r in e.itertuples()]
    # finer single-linkage thresholds of round 2 (OAF prototypes only; reference units subtracted)
    b = figio.load("boundary_linkage")
    b = b[b.method.str.match(r"^single_linkage_threshold_\d+$") & (b.cluster_set == "all_prototype_clusters")]
    r2 = {}
    for r in b.itertuples():
        t = float(r.method.rsplit("_", 1)[1])
        comp = {}
        for part in str(r.largest_cluster_composition).split(";"):
            k, v = part.split(":")
            comp[k] = int(v)
        tae = sum(v for k, v in comp.items() if not k.startswith("ref_") and _is_taeniid(k))
        non = sum(v for k, v in comp.items() if not k.startswith("ref_") and not _is_taeniid(k))
        assert tae + non + sum(v for k, v in comp.items() if k.startswith("ref_")) == int(r.largest_cluster_units)
        r2[t] = (tae, non)
    old = {(x["threshold_bits"], x["fam"]): x for x in rows}
    for t, (tae, non) in r2.items():
        if (t, "oaf") in old:      # the two sources must agree where they overlap
            o = old[(t, "oaf")]
            assert (o["taeniid_units"], o["nontaeniid_units"]) == (tae, non), (t, o, tae, non)
        else:
            rows.append(dict(threshold_bits=t, fam="oaf", taeniid_units=tae, nontaeniid_units=non,
                             source="boundary_linkage"))
    a = pd.DataFrame(rows).sort_values(["fam", "threshold_bits"]).reset_index(drop=True)
    # join levels between named types (rug), unordered pairs
    tj = figio.load("type_join_levels")
    named = {"18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"}
    tj = tj[tj.type_a.isin(named) & tj.type_b.isin(named) & (tj.type_a != tj.type_b)]
    pairs = {}
    for r in tj.itertuples():
        pairs.setdefault(tuple(sorted((r.type_a, r.type_b))), float(r.bottleneck_bits))
    rug = pd.DataFrame([dict(type_a=k[0], type_b=k[1], bottleneck_bits=v) for k, v in pairs.items()])
    # join levels and the rule floor
    lo = figio.load("boundary_leave_one_out").set_index("analysis")
    marks = dict(first_outside=float(fs.numbers.value("r2_L_OAF_all_units")),
                 mcorti=float(fs.numbers.value("r2_L_mcorti_without_bridge")),
                 noncestode=float(fs.numbers.value("r2_L_noncestode_without_bridge")))
    assert marks["first_outside"] == float(lo.loc["baseline_all_units", "L_noncestode_bits"])
    assert marks["mcorti"] == float(lo.loc["successive_removal_step1", "L_nontaeniid_cestode_bits"])
    assert marks["noncestode"] == float(lo.loc["successive_removal_step1", "L_noncestode_bits"])
    grid = figio.load("boundary_grid")
    fp = grid[grid.frozen_point.astype(str) == "True"]
    floor = float(fp.floor_bits.unique()[0])
    margin = float(fp.margin_bits.unique()[0])
    return a, rug, marks, floor, margin


def draw_a(ax, a, rug, marks, floor):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(13, 175)
    ax.set_ylim(1, 3.0e4)
    yt = [1, 10, 100, 1000, 10000]
    z = fs.zero_position(ax, axis="y", ticks=yt)      # zero is its own position after a marked break
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: "0" if abs(np.log10(v / z)) < 1e-6 else fs.num(v)))

    def zy(v):
        v = np.asarray(v, float)
        return np.where(v == 0, z, v)
    for fam in ("onca", "oaf"):                 # oncA-like first: below 31.8 bits both lie in one component
        d = a[a.fam == fam]
        c = fs.FAMILY[fam].colour
        ax.plot(d.threshold_bits, zy(d.taeniid_units), color=c, linewidth=fs.LW_DATA, zorder=3)
        ax.plot(d.threshold_bits, zy(d.nontaeniid_units), color=c, linewidth=fs.LW_DATA, linestyle=(0, (4, 2)),
                zorder=3)
        fs.dots(ax, d.threshold_bits, zy(d.taeniid_units), colour=c, size=fs.MS_DENSE, zorder=4)
        fs.dots(ax, d.threshold_bits, zy(d.nontaeniid_units), colour=c, filled=False, size=fs.MS_DENSE, zorder=4)
    ax.xaxis.set_major_locator(FixedLocator([20, floor, 50, 100]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _p: fs.num(v)))
    ax.set_xlabel("Single-linkage threshold, bit score (bits)")
    ax.set_ylabel("Units in the component\nholding the prototypes")
    fs.band(ax, 28, floor, None, orient="v")
    fs.ref_line(ax, floor, None, orient="v")
    # rug row above the axes: join levels of the first outside unit (filled down-pointing triangles)
    tr = fs.geometry.y_points_from_axes(ax, 1.0)
    y_rug = 3.5
    for k in ("first_outside", "mcorti", "noncestode"):
        fs.dots(ax, [marks[k]], [y_rug], colour=fs.INK, marker="v", size=fs.MS, zorder=6,
                clip_on=False).set_transform(tr)
    x_right, x_left = marks["first_outside"], (marks["mcorti"] + marks["noncestode"]) / 2
    lead = dict(arrowstyle="-", linewidth=fs.LW_HAIR, color=fs.N500, shrinkA=1, shrinkB=3)
    t1 = (f"{fs.numbers.num('r2_L_OAF_all_units', decimals=1)} bits: first outside unit,\n"
          "through one bridging unit")
    ax.annotate(t1, (x_right, y_rug), xycoords=tr, xytext=(x_right * 1.10, y_rug + 9), textcoords=tr,
                ha="left", va="center", linespacing=1.05, arrowprops=lead)
    t2 = (f"{fs.numbers.num('r2_L_mcorti_without_bridge', decimals=1)} bits: " + fs.species("mcor") + " group\n"
          f"{fs.numbers.num('r2_L_noncestode_without_bridge', decimals=1)} bits: first non-cestode unit")
    ax.annotate(t2, (x_left, y_rug), xycoords=tr, xytext=(x_left / 1.10, y_rug + 9), textcoords=tr,
                ha="right", va="center", linespacing=1.05, arrowprops=lead)
    # rug: join levels between named types (top of the panel, inside, above the data)
    for v in rug.bottleneck_bits:
        ax.plot([v, v], [-1.5, -8.0], transform=tr, color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt")
    ax.text(float(rug.bottleneck_bits.max()) * 1.06, -4.75, "join levels between\nnamed types", transform=tr,
            ha="left", va="center", linespacing=1.05)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return z


def handles_a():
    """colour = group, line style and fill = taeniid / non-taeniid units (factorised key)"""
    return [Rectangle((0, 0), 1, 1, facecolor=fs.FAMILY["oaf"].colour, edgecolor="none", linewidth=0,
                      label="OAF"),
            Rectangle((0, 0), 1, 1, facecolor=fs.FAMILY["onca"].colour, edgecolor="none", linewidth=0,
                      label="oncA-like FnIII group"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, marker="o", markersize=fs.MS_DENSE,
                   markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5, label="taeniid units"),
            Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, linestyle=(0, (4, 2)), marker="o",
                   markersize=fs.MS_DENSE, markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75,
                   label="non-taeniid units"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0, label="boundary band"),
            Line2D([], [], color=fs.N500, linewidth=fs.LW_AXIS, linestyle=(0, (4, 2)), label="rule floor")]


# ============================================================================================== panel B data
def data_b():
    rc = figio.load("recall_curve")
    rc = rc[rc.type == "all_OAF_core"].sort_values("subs_per_site").reset_index(drop=True)
    st = figio.load("recall_statement")
    st = st[(st.rate_basis == "all_types:within_genus_orthologues") & (st.level == "fnIII_unit")]
    iqr = st[st.interval_kind.str.startswith("IQR_of_pair_rates")]
    out = {}
    for split in ("Taeniidae-Hymenolepididae", "Taeniidae-Mesocestoididae"):
        r = iqr[iqr.split == split].iloc[0]
        lo, hi = (float(x) for x in str(r.expected_subs_per_site_interval).split("-"))
        out[split] = dict(expected=float(r.expected_subs_per_site), iqr_lo=lo, iqr_hi=hi, n_pairs=int(r.n_pairs),
                          recall_lo=float(r.lo), recall_hi=float(r.hi))
    return rc, out


def draw_b(ax, rc, sp):
    c = fs.FAMILY["oaf"].colour
    x, y = rc.subs_per_site.to_numpy(float), 100 * rc.recall.to_numpy(float)
    fs.interval(ax, x, y, 100 * rc.recall_cp95_lo.to_numpy(float), 100 * rc.recall_cp95_hi.to_numpy(float),
                orient="v")
    ax.plot(x, y, color=c, linewidth=fs.LW_DATA, zorder=3)
    fs.class_dots(ax, x, y, "oaf", size=fs.MS_DENSE, zorder=4)
    hym, mes = sp["Taeniidae-Hymenolepididae"], sp["Taeniidae-Mesocestoididae"]
    fs.band(ax, hym["iqr_lo"], hym["iqr_hi"], None, orient="v")
    fs.ref_line(ax, hym["expected"], None, orient="v")
    fs.ref_line(ax, mes["expected"], None, orient="v", second=True)
    tr = fs.geometry.y_points_from_axes(ax, 1.0)
    ax.text(mes["expected"], 2, "Taeniidae–\nMesocestoididae\nsplit", transform=tr, ha="right", va="bottom",
            color=fs.N700, linespacing=1.05)
    ax.text(hym["expected"], 2, "Taeniidae–\nHymenolepididae\nsplit", transform=tr, ha="left", va="bottom",
            color=fs.N700, linespacing=1.05)
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 103)
    ax.set_xticks([0, 1, 2, 3, 4, 5])
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Simulated divergence\n(substitutions per site)")
    ax.set_ylabel("Recall (%)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def handles_b():
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label="inter-quartile range of rates")]


# ============================================================================================== panel C data
TYPE_COLS = [("18k", "genes_18K"), ("16k", "genes_16K"), ("45w", "genes_45W"), ("tso31", "genes_Tso31"),
             ("eg95", "genes_EG95"), ("oncb", "genes_oncB"), ("oaf", "genes_OAF_divergent")]
COLS = [fs.FAMILY[k].label for k, _ in TYPE_COLS] + ["all OAF models", "of which mixed", "oncA-like only",
                                                       "genome search"]
COL_FAMILY = [k for k, _ in TYPE_COLS] + ["oaf", "mixed", "onca", None]
COL_X = [0, 1, 2, 3, 4, 5, 6, 7.35, 8.35, 9.35, 10.7]


def data_c():
    fc = figio.load("family_counts_by_species")
    nt = figio.load("named_type_counts").set_index("assembly_tag")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    loci = figio.load("family_loci_membership", dtype=str, keep_default_na=False)
    version = json.loads(figio.path("freeze_version").read_text())
    comp = figio.load("geneset_completeness").set_index("species_tag")
    mc = figio.load("mcorti_candidates")
    sv = figio.load("structure_verdict").set_index("question")
    cons = figio.load("key_numbers_r2_conservation").set_index("name")

    # --- frozen membership: counts per gene set (tags with zero rows are in the VERSION record)
    frozen = {}
    for tag in version["gene_counts_by_tag"]:
        d = mem[mem.tag == tag]
        frozen[tag] = dict(OAF=int((d.in_OAF == "True").sum()), oncA_like=int((d.in_oncA_like == "True").sum()),
                           mixed=int((d.count_class == "OAF_oncA_mixed").sum()),
                           oncA_like_only=int((d.count_class == "oncA_like_only").sum()))
        rec = version["gene_counts_by_tag"][tag]
        assert frozen[tag]["OAF"] == rec["OAF"] and frozen[tag]["mixed"] == rec["OAF_oncA_mixed"]
    # T. solium, WBPS19: the key number of the paper
    assert frozen["tsol_wbps"]["OAF"] == int(fs.numbers.value("oaf_members__tsol_wbps"))
    assert frozen["tsol_wbps"]["mixed"] == int(fs.numbers.value("oaf_oncA_mixed__tsol_wbps"))

    gs = fc[(fc.row_kind == "gene_set") | ((fc.row_kind == "extra_species_r1") & fc.level.str.startswith("proteome"))]
    gs = gs.set_index("tag")
    # integrated counts must equal the freeze for every frozen gene set (S3-04 consistency test)
    for tag, f in frozen.items():
        r = gs.loc[tag]
        assert int(r.OAF_unit_bearing) == f["OAF"], tag
        assert int(r.OAF_oncA_mixed) == f["mixed"], tag
        assert int(r.oncA_like_only) == f["oncA_like_only"], tag
        assert int(r.oncA_like_unit_bearing) == f["oncA_like"], tag
    # named types: per-type sums equal the frozen OAF count
    for tag in nt.index:
        if tag in frozen:
            s = int(sum(nt.loc[tag, c] for _, c in TYPE_COLS))
            assert s == frozen[tag]["OAF"], (tag, s)

    # --- genome search (presence only): frozen loci of the assemblies, round-1 genome rows of the extra species
    gen = {}
    lo = loci.assign(o=loci.in_OAF == "True").groupby("tag").o.sum()
    for tag, n in lo.items():
        k = S.species_entry(tag).key
        gen[k] = gen.get(k, 0) + int(n)
    gr = fc[(fc.row_kind == "extra_species_r1") & fc.level.str.startswith("genome")]
    for r in gr.itertuples():
        if r.tag == "dcan" and "excluding" not in r.level:
            continue          # D. caninum: the search after removal of the T. multiceps contigs
        k = S.species_entry(r.tag).key
        gen[k] = gen.get(k, 0) + int(r.OAF_unit_bearing)

    # --- rows: species of the registry with a gene set or a genome search, canonical order
    gs_tags = {}
    for tag in gs.index:
        gs_tags.setdefault(S.species_entry(tag).key, []).append(tag)
    rows = [k for k in fs.SPECIES_ORDER if k in gs_tags or k in gen]
    ref_tag = {"tsol": ["tsol_wbps"]}                        # the WBPS19 gene set (GenBank annotation: Table S4)

    n_undecided = int(mc.gene_id.nunique())
    assert "undecided" in str(sv.loc["M_corti_candidates_primary", "verdict"])
    dcan_n = float(cons.loc["dcan_contaminant_contigs_n", "value"])
    dcan_bp = float(cons.loc["dcan_contaminant_contigs_bp", "value"])

    recs = []
    for k in rows:
        tags = ref_tag.get(k, gs_tags.get(k, []))
        has_gs = bool(tags)
        vals = {}
        if has_gs:
            sub = gs.loc[tags]
            for col, src in (("all OAF models", "OAF_unit_bearing"), ("of which mixed", "OAF_oncA_mixed"),
                             ("oncA-like only", "oncA_like_only")):
                v = sub[src].astype(int).unique()
                assert len(v) == 1, (k, src, v)                # two annotations (H. diminuta) must agree
                vals[col] = int(v[0])
            tag0 = tags[0]
            if tag0 in nt.index:
                for key, c in TYPE_COLS:
                    vals[fs.FAMILY[key].label] = int(nt.loc[tag0, c])
            elif vals["all OAF models"] == 0:
                for key, _c in TYPE_COLS:
                    vals[fs.FAMILY[key].label] = 0             # no OAF model, so none of any type
            else:
                for key, _c in TYPE_COLS:
                    vals[fs.FAMILY[key].label] = np.nan        # named types not assigned (T. crassiceps)
        for col in COLS[:-1]:
            if not has_gs:
                state, v = "no_gene_set", np.nan
            elif np.isnan(vals[col]):
                state, v = "not_assessed", np.nan
            elif vals[col] == 0:
                state, v = "not_detected", 0
            else:
                state, v = "count", vals[col]
            if k == "mcor" and col == "all OAF models":
                state = "undecided"
            recs.append(dict(panel="C", species=S.SPECIES[k].full, tag=k, column=col, value=v, state=state))
        if k in gen:
            st = "detected" if gen[k] > 0 else "not_detected"
        else:
            st = "not_assessed"
        recs.append(dict(panel="C", species=S.SPECIES[k].full, tag=k, column="genome search", value=np.nan,
                         state=st + ("_after_contaminant_removal" if k == "dcan" else "")))
        # completeness
        if not has_gs:
            cv, cst = np.nan, "no_gene_set"
        else:
            t0 = tags[0]
            if t0 in comp.index and len(tags) == 1:
                cv, cst = float(comp.loc[t0, "busco_C"]), "value"
            else:
                cv, cst = np.nan, "not_assessed"
        recs.append(dict(panel="C", species=S.SPECIES[k].full, tag=k, column="complete BUSCO (%)", value=cv,
                         state=cst))
    c = pd.DataFrame(recs)
    extra = dict(n_undecided=n_undecided, dcan_n=dcan_n, dcan_bp=dcan_bp)
    return rows, c, extra


X_DIGITS = 0.66                      # right edge of the digits within a column (two digits centre on the block)
COMP_X0, COMP_W = 12.1, 1.6          # completeness column: 0-100 % mapped onto [COMP_X0, COMP_X0 + COMP_W]


def _cx(v):
    return COMP_X0 + 0.08 * COMP_W + 0.84 * COMP_W * v / 100.0


def draw_c(ax, rows, c, extra):
    nr = len(rows)
    ax.set_xlim(-0.05, COMP_X0 + COMP_W + 0.05)
    ax.set_ylim(nr, 0)
    ri = {k: i for i, k in enumerate(rows)}
    na = S.CELL_STATES["not_assessed"]
    for r in c[c.column != "complete BUSCO (%)"].itertuples():
        y = ri[r.tag] + 0.5
        x0 = COL_X[COLS.index(r.column)]
        if r.column == "genome search":         # presence only: a mark, never a number
            if r.state.startswith("detected"):
                fs.dots(ax, [x0 + 0.5], [y], colour=fs.INK, size=fs.MS_DENSE)
            elif r.state.startswith("not_detected"):
                fs.dots(ax, [x0 + 0.5], [y], colour=fs.N500, filled=False, size=fs.MS_DENSE)
                if r.state.endswith("contaminant_removal"):
                    fs.dots(ax, [x0 + 0.84], [y], colour=fs.INK, marker="v", size=fs.MS)
            elif r.state == "not_assessed":
                ax.add_patch(Rectangle((x0 + 0.12, y - 0.36), 0.76, 0.72, **na.patch_kw()))
            else:
                raise ValueError(r.state)
        elif r.state == "count":
            ax.text(x0 + X_DIGITS, y, fs.num(r.value), ha="right", va="center")
        elif r.state in ("not_detected", "undecided"):
            if r.state == "undecided":
                fs.class_dots(ax, [x0 + 0.18], [y], "undecided", size=fs.MS)
            ax.text(x0 + X_DIGITS, y, "0", ha="right", va="center", color=fs.N700)
        elif r.state == "not_assessed":
            ax.add_patch(Rectangle((x0 + 0.12, y - 0.36), 0.76, 0.72, **na.patch_kw()))
        elif r.state == "no_gene_set":
            ax.plot([x0 + 0.38, x0 + 0.62], [y, y], color=fs.N700, linewidth=fs.LW_CTX, solid_capstyle="butt")
        else:
            raise ValueError(r.state)
    # completeness column: dots on a 0-100 % scale with its own baseline and end ticks
    for r in c[c.column == "complete BUSCO (%)"].itertuples():
        y = ri[r.tag] + 0.5
        if r.state == "value":
            fs.dots(ax, [_cx(r.value)], [y], colour=fs.INK, size=fs.MS_DENSE)
        elif r.state == "not_assessed":
            ax.add_patch(Rectangle((_cx(50) - 0.38, y - 0.36), 0.76, 0.72, **na.patch_kw()))
        else:
            ax.plot([_cx(50) - 0.12, _cx(50) + 0.12], [y, y], color=fs.N700, linewidth=fs.LW_CTX,
                    solid_capstyle="butt")
    ax.plot([_cx(0), _cx(100)], [nr, nr], color=fs.INK, linewidth=fs.LW_AXIS, solid_capstyle="butt",
            clip_on=False)
    trb = fs.geometry.y_points(ax, nr)
    for v in (0, 50, 100):
        ax.plot([_cx(v), _cx(v)], [0, -2.5], transform=trb, color=fs.INK, linewidth=fs.LW_AXIS, clip_on=False)
    fs.declare_number(100, source="upper end of the completeness scale (per cent of complete BUSCO genes)")
    fs.declare_number(50, source="middle tick of the completeness scale (per cent)")
    ax.text(_cx(0), -3.5, "0", transform=trb, ha="center", va="top")
    ax.text(_cx(100), -3.5, "100", transform=trb, ha="center", va="top")
    # light guide lines between species groups
    runs = fs.matrix._group_runs(rows)
    for _g, a_, _b in runs[1:]:
        ax.plot([-0.05, COMP_X0 + COMP_W + 0.05], [a_, a_], color=fs.N200, linewidth=fs.LW_HAIR, zorder=0)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0)
    ax.set_yticks(np.arange(nr) + 0.5)
    fs.set_species_labels(ax.yaxis, rows)
    ax.set_xticks([x + 0.5 for x in COL_X] + [COMP_X0 + COMP_W / 2])
    ax.set_xticklabels(COLS + ["completeness (%)"])
    ax.xaxis.tick_top()
    for lab in ax.get_xticklabels():
        lab.set_rotation(45)
        lab.set_ha("left")
        lab.set_va("bottom")
        lab.set_rotation_mode("anchor")
    pos = [x + 0.5 for x, f in zip(COL_X, COL_FAMILY) if f]
    fs.strip_cells(ax, pos, [f for f in COL_FAMILY if f], orient="h", side="top", width_mm=2.0)
    ax.set_xlabel("Annotated gene models per gene set; 0 = not detected", labelpad=3, loc="left")
    labels = fs.group_brackets(ax, rows, orient="rows")
    for t in labels:            # long group names over two lines (a one-row group keeps room above and below)
        if t.get_text() == "trematodes and monogeneans":
            t.set_text("trematodes and\nmonogeneans")
            t.set_linespacing(1.05)


def handles_c(extra):
    na = S.CELL_STATES["not_assessed"]
    dcan_txt = (f"after removal of {fs.num(extra['dcan_n'])} contigs ({fs.kb(extra['dcan_bp'])}) of "
                + fs.species("tmul") + " sequence")
    return [Line2D([], [], linestyle="none", marker="o", markersize=fs.MS_DENSE, markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, label="genome search: detected"),
            Line2D([], [], linestyle="none", marker="o", markersize=fs.MS_DENSE, markerfacecolor=fs.WHITE,
                   markeredgecolor=fs.N500, markeredgewidth=0.75, label="genome search: not detected"),
            Rectangle((0, 0), 1, 1, **na.patch_kw(), label="not assessed"),
            Line2D([], [], color=fs.N700, linewidth=fs.LW_CTX, label="no gene set"),
            Line2D([], [], label=f"undecided by sequence and by predicted structure "
                                 f"({fs.num(extra['n_undecided'])} gene models)", **fs.FAMILY["undecided"].marker_kw()),
            Line2D([], [], linestyle="none", marker="v", markersize=fs.MS, markerfacecolor=fs.INK,
                   markeredgecolor=fs.WHITE, markeredgewidth=0.5, label=dcan_txt)]


# ============================================================================================== panel D data
def data_d():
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
        types = [x for x in str(g.loc[sg, "group_types"]).split("+")]
        fams = []
        for x in types:
            f = fs.family_of(x)
            if f.key not in ("unassigned",) and f.key not in fams:
                fams.append(f.key)
        named = [f for f in fs.FAMILY_ORDER if f in fams and f not in ("oaf",)]
        if named and set(named) <= {"45w", "tso31"}:
            content = "/".join(fs.FAMILY[f].short for f in named) + " array"
        elif named:
            content = "unnamed OAF and " + "/".join(fs.FAMILY[f].short for f in named) + " type loci"
        else:
            content = "array of unnamed OAF loci"
        if genera == ["Taenia"]:
            where = r"shared among $\mathbfit{Taenia}$ species"
        elif set(genera) == {"Taenia", "Echinococcus"}:
            where = r"shared by $\mathbfit{Taenia}$ and $\mathbfit{Echinococcus}$"
        else:
            raise ValueError(f"{sg}: unexpected genera {genera}")
        sm = s.loc[sg]
        out.append(dict(group=sg, tm=tm, hm=hm, heading=content + "\n" + where, genera=";".join(genera),
                        content=content, interval_len=float(sm.interval_len),
                        n_left=int(sm.n_anchors_left), n_right=int(sm.n_anchors_right),
                        n_genes=int(sm.n_genes_overlapping), n_cand=int(sm.n_candidates),
                        n_fn3=int(sm.n_genes_fnIII_like_signal), best6=float(sm.best_interval_6frame_bits)))
        assert out[-1]["n_cand"] == 0 and out[-1]["n_fn3"] == 0
    return out


def draw_d(axes, pairs):
    recs = []
    label_texts = set()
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
            cls = str(r.label).split(":")[-1]
            f = fs.family_of(cls)
            if f.key == "unassigned":
                continue          # loci without an FnIII-like unit (noFnIII) are not family members
            loci.append((bp(r.x_start_kb, Wt, False), bp(r.x_end_kb, Wt, False), f.key))
            recs.append(dict(panel="D", group=P["group"], track="T. multiceps", feature="family locus",
                             id=r.id, family_type=f.label, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb))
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
        # the interval label starts at the left end of the band (array_plot centres it; the bands lie near the
        # left of their windows, so a centred label would run into the neighbouring pair)
        x_left = min(iv.x_start_kb, iv.x_end_kb)
        fs.direct_label(ax, x_left, 1, f"no candidate in {fs.kb(P['interval_len'], 0)}", dx_pt=0,
                        dy_pt=-(2.4 * 72 / 25.4 + 1), ha="left", va="top", secondary=True)
        for rr in rows:
            label_texts.add(fs.species(rr.species, bold=S.species_entry(rr.species).focal) + " "
                            + (" ←" if rr.reversed else ""))
        for txt in list(ax.texts):
            s_ = txt.get_text()
            if not s_.startswith("$\\mathit{"):
                continue
            if j > 0:   # species names once, at the left of the first pair; arrows of reversed rows kept
                txt.remove()
                if s_.rstrip().endswith("←"):
                    fs.direct_label(ax, 0, 1, "←", dx_pt=-3, ha="right")
            elif "Hymenolepis" in s_:   # two lines, so that the three pairs get the width
                txt.set_text(r"$\mathit{Hymenolepis}$" + "\n" + r"$\mathit{microstoma}$"
                             + (" ←" if s_.rstrip().endswith("←") else ""))
                txt.set_linespacing(1.05)
        h = fs.row_heading(ax, P["heading"])
        h.set_linespacing(1.05)
        recs += [dict(panel="D", group=P["group"], track="T. multiceps", feature="anchor", id=r.id,
                      orthogroup=r.orthogroup, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb) for r in ta.itertuples()]
        recs += [dict(panel="D", group=P["group"], track="Hymenolepis microstoma", feature="anchor", id=r.id,
                      orthogroup=r.orthogroup, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb) for r in ha.itertuples()]
        recs += [dict(panel="D", group=P["group"], track="Hymenolepis microstoma", feature="gene in the interval",
                      id=r.id, x_start_kb=r.x_start_kb, x_end_kb=r.x_end_kb)
                 for r in hm[hm.feature == "interval_gene"].itertuples()]
        recs.append(dict(panel="D", group=P["group"], track="Hymenolepis microstoma", feature="bracketed interval",
                         id=iv.id, x_start_kb=iv.x_start_kb, x_end_kb=iv.x_end_kb,
                         interval_len_bp=P["interval_len"], n_anchors_left=P["n_left"],
                         n_anchors_right=P["n_right"], n_anchors=P["n_left"] + P["n_right"], n_genes=P["n_genes"], n_candidates=P["n_cand"],
                         n_genes_fnIII_like_signal=P["n_fn3"], best_six_frame_bits=P["best6"],
                         heading=P["content"], genera_positional=P["genera"], window_kb_tmul=Wt / 1e3,
                         window_kb_hmic=Wh / 1e3, hmic_reversed=rev))
    return pd.DataFrame(recs)


def handles_d():
    return [Line2D([], [], linestyle="none", marker="|", markersize=7, markeredgecolor=fs.INK,
                   markeredgewidth=fs.LW_AXIS, label="anchor gene"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label="gene in the interval"),
            Rectangle((0, 0), 1, 1, facecolor=fs.tint(fs.BLUE, 0.25), edgecolor="none", linewidth=0,
                      label="bracketed interval"),
            fs.family_handle("18k"),
            Rectangle((0, 0), 1, 1, **fs.FAMILY["45w"].patch_kw(), label="45W/Tso31 type"),
            fs.family_handle("oaf")]


# ===================================================================================================== main
def main():
    fs.use()
    a, rug, marks, floor, margin = data_a()
    rc, sp = data_b()
    rows, c, extra = data_c()
    pairs = data_d()
    out = figio.outdir()

    fig, _ = fs.figure(fs.W2, 205, rows=0)
    top, mid, bot = fs.subfigures(fig, 3, 1, height_ratios=[57, 112, 36])
    sfa, sfb = fs.subfigures(top, 1, 2, width_ratios=[2, 1])
    ax_a = sfa.subplots()
    draw_a(ax_a, a, rug, marks, floor)
    fs.legend(sfa, handles_a(), ncol=3)
    ax_b = sfb.subplots()
    draw_b(ax_b, rc, sp)
    fs.legend(sfb, handles_b(), ncol=1)

    ax_c = mid.subplots()
    draw_c(ax_c, rows, c, extra)
    fs.legend(mid, handles_c(extra), ncol=3)

    axes_d = bot.subplots(1, 3)
    d = draw_d(axes_d, pairs)
    fs.legend(bot, handles_d(), ncol=6)

    fs.panel_letters([ax_a, ax_b, mid, bot])

    pa = a.assign(panel="A", group=[fs.FAMILY[f].label for f in a.fam]).drop(columns="fam")
    pr = rug.assign(panel="A", feature="join level between named types")
    pm = pd.DataFrame([dict(panel="A", feature=k, join_bits=v) for k, v in marks.items()]
                      + [dict(panel="A", feature="rule floor", join_bits=floor, margin_bits=margin)])
    pb = rc.assign(panel="B", recall_pct=100 * rc.recall, recall_cp95_lo_pct=100 * rc.recall_cp95_lo,
                   recall_cp95_hi_pct=100 * rc.recall_cp95_hi)
    pbs = pd.DataFrame([dict(panel="B", split=k, expected_subs_per_site=v["expected"],
                             iqr_rates_subs_per_site_lo=v["iqr_lo"], iqr_rates_subs_per_site_hi=v["iqr_hi"],
                             recall_over_iqr_lo=v["recall_lo"], recall_over_iqr_hi=v["recall_hi"],
                             n_pairs=v["n_pairs"])
                        for k, v in sp.items()])
    pce = pd.DataFrame([dict(panel="C", feature="undecided gene models (Mesocestoides corti)",
                             value=extra["n_undecided"]),
                        dict(panel="C", feature="Dipylidium caninum contigs of T. multiceps sequence removed",
                             value=extra["dcan_n"], length_bp=extra["dcan_bp"])])
    plotted = pd.concat([pa, pr, pm, pb, pbs, c, pce, d], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
