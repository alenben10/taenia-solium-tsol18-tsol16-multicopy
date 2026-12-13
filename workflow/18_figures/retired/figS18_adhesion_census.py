#!/usr/bin/env python3
"""FigS18: adhesion-domain repertoire per gene set (permissive layer), with the OAF and oncA-like rows and the
host-interface comparator families below (R2-36).

One matrix, families as rows and gene sets as columns (the matrix has 36 family rows and 15 gene sets; with gene sets
as rows it would be far wider than the page: STYLE_GUIDE 7.5): gene sets of the census in the canonical species order
(consistency_rules section 1; T. solium WBPS19 gene set, then its GenBank annotation) with the species-group strip and
brackets; rows in three blocks: (1) the adhesion-domain families of the census in the order of the census
configuration (config/adhesion_families.tsv, legacy non-adhesion families excluded as in the census) and the derived
family 'FnIII domain proteins without OAF units'; (2) OAF and oncA-like FnIII group (census rows, asserted against the
frozen membership loader); (3) the host-interface families of the comparator panel (tier host_interface). Cell
colour: annotated gene models per 10,000 genes of the gene set on seq_blue (log10(x + 1), tick labels in plain
numbers); printed: the number of annotated gene models (cells 6.5 x 3.6 mm, at most 4 characters); 0 = not detected
(white cell, n300 edge, '0' in n700). Completeness of the gene set (complete BUSCO, %) as one dot row under the matrix.
Permissive layer only (strict cross-species values are in Table S19 only); no call, ranking, test or bar.

Inputs (figio): census_counts (results/integrated/family_counts_by_species_canonical.tsv), adhesion_families_config,
host_panel_counts, geneset_completeness, adhesome_counts_canonical (denominator check), family_membership (frozen;
cross-checked with workflow/lib/family_membership.py). Display names of OAF / oncA-like / derived family and of the
host-interface families are imported from tables/tableS19.py and tables/tableS20.py (import has no side effect), so the
figure and Tables S19 / S20 use the same names and the same rows (definition 'permissive', count_mode 'multilabel';
panel definition 'signature').
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent  # workflow/18_figures (CONTRIBUTING 6.1: no machine path)
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE / "tables"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import tableS19  # noqa: E402
import tableS20  # noqa: E402
import _suppB as B  # noqa: E402

sys.path.insert(0, str(figio.REPO / "workflow" / "lib"))
import family_membership as FMEM  # noqa: E402

FIG = "FigS18"
DEFINITION, COUNT_MODE = "permissive", "multilabel"
PANEL_DEFINITION, PANEL_TIER = "signature", "host_interface"
STUDY_ROWS = {"taeniid_onco_antigen": "oaf", "oncA_like_FnIII_group": "onca"}     # census family -> FAMILY key
PANEL_REFERENCE = {"oncosphere_antigen_family_OAF": "taeniid_onco_antigen",
                   "oncA_like_FnIII_group": "oncA_like_FnIII_group"}
CELL = (6.5, 3.6)                    # mm, every cell
TOP_MM = 1.0
HEADS_MM = 25.0                      # gene-set heads above the matrix, turned up-left from their column
GAP_STUDY_MM, GAP_PANEL_MM = 2.0, 6.5
COMP_GAP_MM, COMP_H_MM = 2.5, 7.0
GROUPS_MM = 33.0                     # group strip, brackets and turned group names under the completeness row
RIGHT_MM = 1.5


# ============================================================================================ display names
def display_name(label: str) -> str:
    """figure label from the census configuration label: bracketed qualifiers ('[Prokaryotic]') kept as a word,
    parenthetical domain lists dropped (the full label is in the plotted-data table and Table S19)"""
    s = str(label).strip()
    m = re.match(r"^\[([^\]]+)\]\s*(.*)$", s)
    if m:
        s = m.group(1) + " " + m.group(2)[:1].lower() + m.group(2)[1:]
    s = re.sub(r"\s*\([^()]*\)", "", s).strip()
    return s if s.startswith("von ") else s[:1].upper() + s[1:]       # 'von Willebrand' keeps its lower case


FIGURE_OVERRIDE = {
    # the Table S19 label 'Fibronectin type III domain proteins without OAF units' does not fit the label column at 8 pt
    "fn3_excl_onco_antigen": "FnIII domain proteins without OAF units",
    # function words ('adhesion molecule', 'adhesin') are refused on every figure (consistency_rules 6): the domain or
    # route that defines the family is named instead (full configuration label in the plotted data and Table S19)
    "icam": "ICAM N-terminal domain proteins",
    "cam_named": "CAM proteins (by name)",
    "prok_adhesin": "Bacterial fimbrial, TAA, MSCRAMM, FadA domains",
    "lectin_other": "Other lectins (by name)",
}


def sentence(s: str) -> str:
    return s if s[:1].isupper() or s[:1].isdigit() or s.startswith("oncA") else s[:1].upper() + s[1:]


# ================================================================================================== data
def data():
    cnt = figio.load("census_counts")
    cfg = figio.load("adhesion_families_config")
    host = figio.load("host_panel_counts")
    comp = figio.load("geneset_completeness").set_index("species_tag")
    tot = figio.load("adhesome_counts_canonical", usecols=["species_tag", "n_genes"]).set_index("species_tag")
    mem = figio.load("family_membership")

    c = cnt[(cnt.definition == DEFINITION) & (cnt.count_mode == COUNT_MODE)]
    tags = sorted(c.species_tag.unique(), key=B.species_key)
    legacy = set(cfg.loc[cfg.tier == "legacy_not_adhesion", "family_id"])
    cfg_order = [f for f in cfg.family_id if f not in legacy]
    in_counts = [f for f in c.family_id.unique() if f != "ALL_ADHESOME"]
    extra = [f for f in in_counts if f not in cfg_order]
    if set(extra) - {"fn3_excl_onco_antigen", "oncA_like_FnIII_group"}:
        raise ValueError(f"census families outside the configuration: {extra}")
    missing = [f for f in cfg_order if f not in in_counts]
    if missing:
        raise ValueError(f"configured adhesion families without census rows: {missing}")
    census_rows = [f for f in cfg_order + extra if f not in STUDY_ROWS] + list(STUDY_ROWS)
    labels = dict(zip(cfg.family_id, cfg.family_label))
    labels.update(tableS19.FAMILY_OVERRIDE)                       # the Table S19 names

    recs = []
    for fam in census_rows:
        for t in tags:
            x = c[(c.family_id == fam) & (c.species_tag == t)]
            if len(x) != 1:
                raise ValueError(f"census: {len(x)} rows for {fam} {t}")
            x = x.iloc[0]
            recs.append(dict(block="adhesion-domain families" if fam not in STUDY_ROWS else "OAF and oncA-like group",
                             family_id=fam, family_label_table=labels[fam],
                             family_label=FIGURE_OVERRIDE.get(fam, labels[fam] if fam in tableS19.FAMILY_OVERRIDE
                                                              else display_name(labels[fam])),
                             family_label_census_config=labels[fam] if fam not in tableS19.FAMILY_OVERRIDE else
                             dict(zip(cfg.family_id, cfg.family_label)).get(fam, ""),
                             family_class=STUDY_ROWS.get(fam, ""), species_tag=t, n_genes=x.n_genes,
                             gene_set_size=int(x.proteome_genes), per_10k_genes=x.per_10k_genes,
                             source="census_counts (definition permissive, multilabel)"))
    h = host[(host.definition == PANEL_DEFINITION)]
    for fam in dict.fromkeys(h.loc[h.tier == PANEL_TIER, "family_id"]):
        for t in tags:
            x = h[(h.family_id == fam) & (h.species_tag == t)]
            if len(x) != 1:
                raise ValueError(f"host panel: {len(x)} rows for {fam} {t}")
            x = x.iloc[0]
            recs.append(dict(block="host-interface comparator families", family_id=fam,
                             family_label_table=tableS20.NAMES[fam], family_label=sentence(tableS20.NAMES[fam]),
                             family_class="", species_tag=t, n_genes=x.n_genes, gene_set_size=int(x.proteome_genes),
                             per_10k_genes=x.per_10k_genes, source="host_panel_counts (definition signature)"))
    d = pd.DataFrame(recs)
    d["n_genes"] = d.n_genes.astype(float)

    # ------------------------------------------------------------------ consistency with the other tables
    if d.n_genes.isna().any():
        raise ValueError("a drawn cell has no count (not assessed): not expected for the census gene sets")
    calc = d.n_genes / d.gene_set_size * 1e4
    if (calc - d.per_10k_genes).abs().max() > 0.01:
        raise ValueError("per_10k_genes != n_genes / gene-set size x 10,000")
    for t in tags:
        sizes = {int(v) for v in d.loc[d.species_tag == t, "gene_set_size"]}
        ref = {int(tot.loc[t, "n_genes"]), int(comp.loc[t, "n_genes"])}
        if len(sizes | ref) != 1:
            raise ValueError(f"{t}: gene-set sizes differ between census, panel and completeness: {sizes | ref}")
    # OAF and oncA-like rows = the frozen membership (loader and registry row)
    fmc = FMEM.counts().set_index("tag")
    reg = mem.assign(o=mem.in_OAF.astype(str) == "True", a=mem.in_oncA_like.astype(str) == "True") \
             .groupby("tag")[["o", "a"]].sum()
    for fam, col, rcol in (("taeniid_onco_antigen", "OAF", "o"), ("oncA_like_FnIII_group", "oncA_like", "a")):
        for t in tags:
            v = int(d.loc[(d.family_id == fam) & (d.species_tag == t), "n_genes"].iloc[0])
            want = int(fmc.loc[t, col]) if t in fmc.index else 0
            want_reg = int(reg.loc[t, rcol]) if t in reg.index else 0
            if not (v == want == want_reg):
                raise ValueError(f"{fam} {t}: census {v}, frozen loader {want}, registry {want_reg}")
    # the panel's reference rows equal the census rows (Table S20 and Table S19 show the same OAF / oncA-like counts)
    for pf, cf in PANEL_REFERENCE.items():
        for t in tags:
            a = h[(h.family_id == pf) & (h.species_tag == t)].n_genes
            b = d.loc[(d.family_id == cf) & (d.species_tag == t), "n_genes"]
            if len(a) and not np.isnan(a.iloc[0]) and int(a.iloc[0]) != int(b.iloc[0]):
                raise ValueError(f"{pf} {t}: panel {int(a.iloc[0])}, census {int(b.iloc[0])}")
    d["n_genes"] = d.n_genes.astype(int)
    d["state"] = np.where(d.n_genes == 0, "not_detected", "count")
    d["colour_value_log10_per10k_plus_1"] = np.where(d.n_genes > 0, np.log10(d.per_10k_genes + 1), np.nan)
    d["printed"] = d.n_genes.astype(str)
    d["species"] = [S.species_entry(t).full for t in d.species_tag]
    d["gene_set"] = [B.gene_set_label(t) for t in d.species_tag]
    cp = pd.DataFrame(dict(block="completeness", family_id="", family_label_table="complete BUSCO (%)",
                           family_label="complete BUSCO (%)", family_class="", species_tag=tags,
                           busco_C=[float(comp.loc[t, "busco_C"]) for t in tags],
                           species=[S.species_entry(t).full for t in tags],
                           gene_set=[B.gene_set_label(t) for t in tags], state="value",
                           source="geneset_completeness (busco_C)"))
    return d, cp, tags


# ================================================================================================== drawing
def head_label(tag: str) -> str:
    sp = S.species_entry(tag)
    if tag in ("tsol_wbps", "tsol_gb"):
        return fs.species(tag, bold=sp.focal) + (", WBPS19" if tag == "tsol_wbps" else ", GenBank")
    return fs.species(tag, bold=sp.focal)


def draw_cells(ax, sub, rows, tags, norm):
    nr, nc = len(rows), len(tags)
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)
    v = sub.set_index(["family_id", "species_tag"])
    for r, fam in enumerate(rows):
        for c, t in enumerate(tags):
            x = v.loc[(fam, t)]
            if x.n_genes == 0:
                ax.add_patch(Rectangle((c + 0.04, r + 0.07), 0.92, 0.86, facecolor=fs.WHITE, edgecolor=fs.N300,
                                       linewidth=fs.LW_HAIR))
                ax.text(c + 0.5, r + 0.5, x.printed, ha="center", va="center", color=fs.N700)
            else:
                fc = fs.palette.map_colour("seq_blue", norm, x.colour_value_log10_per10k_plus_1)
                ax.add_patch(Rectangle((c + 0.04, r + 0.07), 0.92, 0.86, facecolor=fc, edgecolor="none",
                                       linewidth=0))
                ax.text(c + 0.5, r + 0.5, x.printed, ha="center", va="center", color=fs.palette.text_on(fc))
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0)
    ax.set_xticks([])
    ax.set_yticks(np.arange(nr) + 0.5)
    labs = sub.drop_duplicates("family_id").set_index("family_id").family_label
    ax.set_yticklabels([labs[f] for f in rows])
    for lab in sub.family_label.unique():                    # numbers that are part of a family name
        for n_ in re.findall(r"\d+", lab):
            fs.declare_number(int(n_), source=f"part of the family name '{lab}' (Pfam / InterPro name of the "
                                              "census or panel definition)")


def block_heading(fig, ax, text):
    """bold heading at the left edge of the figure, 1.6 mm above the block"""
    from matplotlib.transforms import ScaledTranslation, blended_transform_factory
    yt = G.pt_transform(fig) + ScaledTranslation(0, 1.0, ax.transAxes)
    tr = blended_transform_factory(fig.transFigure, yt)
    t = ax.text(1.0 / (fs.W2 / fs.MM), 1.6 / 25.4 * 72, text, transform=tr, ha="left", va="bottom")
    t.set_fontweight("bold")
    return t


def main():
    fs.use()
    d, cp, tags = data()
    out = figio.outdir()
    blocks = [b for b in dict.fromkeys(d.block)]
    rows = {b: list(dict.fromkeys(d.loc[d.block == b, "family_id"])) for b in blocks}
    nc = len(tags)
    gaps = {"adhesion-domain families": 0.0, "OAF and oncA-like group": GAP_STUDY_MM,
            "host-interface comparator families": GAP_PANEL_MM}
    height_used = (TOP_MM + HEADS_MM + sum(len(rows[b]) * CELL[1] + gaps[b] for b in blocks) + COMP_GAP_MM
                   + COMP_H_MM + GROUPS_MM)
    height = int(np.ceil(height_used / 5.0) * 5)
    fig, _ = fs.figure(fs.W2, height, rows=0)
    fig.set_layout_engine("none")
    W = fs.W2 / fs.MM
    x0 = W - RIGHT_MM - nc * CELL[0]

    def rect(xl, yt, w, h):
        return [xl / W, 1 - (yt + h) / height, w / W, h / height]

    vmax = float(np.nanmax(d.colour_value_log10_per10k_plus_1))
    norm = fs.seq_norm(0, vmax)
    y = TOP_MM + HEADS_MM
    axes = {}
    for b in blocks:
        y += gaps[b]
        h = len(rows[b]) * CELL[1]
        ax = fig.add_axes(rect(x0, y, nc * CELL[0], h))
        draw_cells(ax, d[d.block == b], rows[b], tags, norm)
        axes[b] = ax
        y += h
    # FAMILY blocks beside the OAF and oncA-like rows (STYLE_GUIDE 7.5); every label of the matrix gets the same pad
    ax_s = axes["OAF and oncA-like group"]
    fs.strip_cells(ax_s, np.arange(len(rows["OAF and oncA-like group"])) + 0.5,
                   [STUDY_ROWS[f] for f in rows["OAF and oncA-like group"]], orient="v", width_mm=2.0)
    pad = ax_s.yaxis.get_major_ticks()[0].get_pad()
    for b, ax in axes.items():
        ax.tick_params(axis="y", pad=pad)
    block_heading(fig, axes["host-interface comparator families"], "host-interface comparator families")
    # turned gene-set heads above the first block
    a0 = axes["adhesion-domain families"]
    a0.set_xticks(np.arange(nc) + 0.5)
    a0.xaxis.tick_top()
    # heads end at their column and rise to the left (into the empty top of the label column); turned to the right
    # they would need about 20 mm right of the matrix, taken from the family labels
    a0.set_xticklabels([head_label(t) for t in tags], rotation=-45, ha="right", va="bottom", rotation_mode="anchor")
    block_heading(fig, a0, "adhesion-domain families")

    # completeness: one dot per gene set on a 0-100 % scale
    y += COMP_GAP_MM
    axc = fig.add_axes(rect(x0, y, nc * CELL[0], COMP_H_MM))
    axc.set_xlim(0, nc)
    axc.set_ylim(-8, 108)            # room for the dot radius at 0 and 100 %
    for c, t in enumerate(tags):
        fs.dots(axc, [c + 0.5], [float(cp.set_index("species_tag").busco_C[t])], colour=fs.INK, size=fs.MS_DENSE)
    for s_ in ("top", "right", "bottom"):
        axc.spines[s_].set_visible(False)
    axc.set_xticks([])
    axc.set_yticks([0, 100])
    axc.set_yticklabels(["0", "100"])
    for v_ in (0, 100):
        axc.plot([0, nc], [v_, v_], color=fs.N200, linewidth=fs.LW_HAIR, zorder=0)
    axc.set_ylabel("completeness (%)", rotation=0, ha="right", va="center", labelpad=4)
    groups = fs.group_brackets(axc, tags, orient="columns")

    # key at the lower left, beside the turned group names: colour bar, zero cell, what the numbers are
    ytop = y + COMP_H_MM + 3.0
    kax = fig.add_axes(rect(2.0, ytop, 58.0, GROUPS_MM - 5.0))
    kax.set_axis_off()
    ticks = [t for t in (1, 10, 100) if np.log10(t + 1) <= vmax]
    fs.colourbar(fig, kax, cmap="seq_blue", norm=norm, label="Per 10,000 annotated gene models",
                 ticks=[np.log10(t + 1) for t in ticks], tick_labels=[fs.text._plain(t) for t in ticks],
                 orient="h", length_mm=30.0, at_mm=(30.0, -1.0), at_from=(0.0, 1.0))
    zero = Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.N300, linewidth=fs.LW_HAIR,
                     label="0 = not detected")
    leg = kax.legend(handles=[zero], loc="upper left", bbox_to_anchor=(0.0, 0.50), handler_map=fs.marks.HANDLER_MAP,
                     borderaxespad=0.0)
    leg.set_in_layout(False)
    kax.text(0.0, 0.31, "Numbers in cells: annotated gene models", transform=kax.transAxes, ha="left", va="top")

    plotted = pd.concat([d.assign(panel="A"), cp.assign(panel="A")], ignore_index=True)
    plotted["row_order"] = plotted.family_id.map({f: i for i, f in enumerate(sum(rows.values(), []))})
    plotted["column_order"] = plotted.species_tag.map({t: i for i, t in enumerate(tags)})
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY", allow_raster=False)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
