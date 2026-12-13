#!/usr/bin/env python3
"""Fig1: study design and material (plan rows Fig1 A-C; FIGURE_PLAN section 4, Fig 1).

A  concept schematic in three tracks, drawn from the hand-written specification table fig1_concept_spec (not a
   result): genome with n near-identical copies of a unit (three arrows and an ellipsis, one copy with a difference
   mark); the assembly with one locus; reads mapped on that locus (depth as a filled step at n x single-copy depth
   over the dashed single-copy depth, the difference on a minority of reads, one read joined head to tail).
   No integer, no real locus order, nothing specific to one gene, no software, no result.
B  species x evidence-layer marker matrix: the 28 species of consistency_rules section 1 in canonical order with the
   seven group brackets; filled ink dot = the layer uses data of the species; runs printed beside the dot for the
   read layers. Read from the generated accession table (public_data_accessions, S3-25) with the module tables that
   say which runs were actually used (xsp_kmer_qc, tmul_pacbio_read_stats) and cross-checked against the manifests.
C  T. solium material: genomic libraries in the fixed library order grouped by genotype (registry markers and
   GENOTYPE colours; the two Zambian egg RNA-seq libraries, mostly genomic DNA, at the end), single-copy depth as a
   bar on a true-zero scale with the value at the bar end (hollow = not interpretable for depth), tick columns for
   'used for depth', 'read counts at variant sites' and one column per assembly built from the reads (the four
   assemblies by their display names); RNA-seq libraries per stage group, grouped by study. The same libraries,
   labels and counts as Table 1 (data logic of tables/table1.py, same registry inputs; counts asserted).

Inputs (figio): fig1_concept_spec, public_data_accessions, proteome_summary, outgroup_manifest, absence_statement,
synteny_groups, positional_absence_summary, xsp_kmer_qc, tmul_pacbio_read_stats, xsp_rnaseq_qc, rnaseq_samples,
reads_runs, reads_provenance, sample_baselines, tsol18_locus_variants, published_variant_read_support.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG = "Fig1"
HEIGHT_MM = 160
A_HEIGHT_MM = 36
B_C_RATIO = [44, 68]
INK, N700, N500, N300, N200, N100, WHITE = fs.INK, fs.N700, fs.N500, fs.N300, fs.N200, fs.N100, fs.WHITE

# ------------------------------------------------------------------------------------------------ panel B layers
LAYERS = [  # key, column head (plan row Fig1 B, fixed order), counts printed beside the dot
    ("published", "published antigen sequences", False),
    ("census", "gene set in the census", False),
    ("search_geneset", "family search, gene set", False),
    ("search_genome", "family search, genome", False),
    ("positional", "positional comparison", False),
    ("short_reads", "genomic short reads (runs)", True),
    ("long_reads", "long reads (runs)", True),
    ("rnaseq", "RNA-seq (runs)", True),
    ("heldout", "held-out specificity only", False),
]
GROUP_WRAP = {"other Taeniidae": "other\nTaeniidae", "other cestodes": "other\ncestodes",
              "trematodes and monogeneans": "trematodes and\nmonogeneans",
              "free-living flatworms": "free-living\nflatworms"}


def org_key(organism: str):
    """species key of an organism string of the manifests ('Magallana gigas (Crassostrea gigas)' -> mgig); None
    for organisms outside the 28 species of the registry"""
    o = re.sub(r"\s*\(.*\)\s*$", "", str(organism)).strip()
    if not o:
        return None
    try:
        return S.species_entry(o).key
    except KeyError:
        return None


def check(cond: bool, what: str) -> None:
    if not cond:
        raise ValueError(f"Fig1 consistency check failed: {what}")


def species_layers(acc, proteomes, outg, absence, syn, pos_abs, kqc, pacbio, xrq, rna):
    """tidy frame: one row per (species, layer) with used (bool), n (runs, read layers only) and the source"""
    yes = acc.included.str.strip().eq("yes")
    used = {k: {} for k, _h, _c in LAYERS}
    outside = set()

    # 1 published antigen sequences: GenBank CDS records and UniProt seed records of the family step
    pub = acc[acc.data_type.isin(["nucleotide_record", "protein_record"]) & (acc.consuming_stage == "10_antigen_family")
              & yes]
    for o in pub.organism:
        k = org_key(o)
        if k is None:
            outside.add(re.sub(r"\s*\(.*\)$", "", o))
        else:
            used["published"][k] = None
    # 2 gene sets of the census (15 gene sets; T. solium twice)
    census_reg = {S.species_entry(t).key for t in proteomes.species_tag}
    gs = acc[acc.data_type.isin(["annotation_proteins", "reference_proteome"]) & yes]
    census_acc = {org_key(o) for o in gs[gs.consuming_stage == "01_data"].organism}
    check(census_reg == census_acc, f"census gene sets: manifest {sorted(census_reg)} vs accession table "
                                    f"{sorted(census_acc)}")
    check(len(proteomes) == len(gs[gs.consuming_stage == "01_data"]), "number of census gene sets")
    for k in census_reg:
        used["census"][k] = None
    # 3 family search of gene sets: the census gene sets and the round-1 gene sets of the family step
    for k in {org_key(o) for o in gs[gs.consuming_stage.isin(["01_data", "10_antigen_family"])].organism}:
        used["search_geneset"][k] = None
    # 4 family search of genomes (incl. the four T. solium assemblies)
    gen = acc[(acc.data_type == "genome_assembly") & yes]
    for k in {org_key(o) for o in gen.organism}:
        used["search_genome"][k] = None
    for r in absence.itertuples():      # cross-check: every species with a genome-level statement is searched
        if "genome" in str(r.data_level):
            check(S.species_entry(r.tag).key in used["search_genome"], f"genome search of {r.tag}")
        if "proteome" in str(r.data_level):
            check(S.species_entry(r.tag).key in used["search_geneset"], f"gene-set search of {r.tag}")
    # 5 positional comparison: assemblies placed in synteny groups, outgroup intervals bracketed by anchors
    for t in syn.tag.dropna().unique():
        used["positional"][S.species_entry(t).key] = None
    for t in pos_abs.loc[pos_abs.interval_status == "bracketed", "target"].unique():
        used["positional"][S.species_entry(t).key] = None
    # 6 genomic short reads: the T. solium genomic runs of the read module; cross-species runs actually used
    tsol_runs = acc[(acc.data_type == "genomic_run") & (acc.organism == "Taenia solium")
                    & (acc.consuming_stage == "12_reads") & yes]
    used["short_reads"]["tsol"] = len(tsol_runs)
    xs = acc[(acc.data_type == "genomic_run") & (acc.organism != "Taenia solium") & yes]
    xs_used = xs[xs.accession.isin(set(kqc.run))]
    check(set(kqc.run) <= set(xs.accession), "cross-species k-mer runs missing from the accession table")
    for o, g in xs_used.groupby("organism"):
        used["short_reads"][org_key(o)] = len(g)
    not_used_short = xs[~xs.accession.isin(set(kqc.run))]
    # 7 long reads: PacBio runs listed and mapped
    lr = acc[(acc.data_type == "long_read_run") & yes]
    lr_used = lr[lr.accession.isin(set(pacbio.run))]
    for o, g in lr_used.groupby("organism"):
        used["long_reads"][org_key(o)] = len(g)
    # 8 RNA-seq runs
    rs = acc[(acc.data_type == "rnaseq_run") & yes]
    for o, g in rs.groupby("organism"):
        used["rnaseq"][org_key(o)] = len(g)
    check(used["rnaseq"]["tsol"] == int((rna.included == "yes").sum()), "T. solium RNA-seq runs: accession "
                                                                         "table vs rnaseq_samples")
    for t, g in xrq.groupby("species_tag"):
        check(used["rnaseq"].get(S.species_entry(t).key) == len(g), f"comparator RNA-seq runs of {t}")
    # 9 held-out specificity only
    held = {S.species_entry(t).key for t in outg.tag.unique()}
    check(held == set(S.HELDOUT), f"held-out gene sets {sorted(held)} vs registry {S.HELDOUT}")
    for k in held:
        used["heldout"][k] = None
    for k, _h, _c in LAYERS:
        bad = [x for x in used[k] if x is None or x not in S.SPECIES]
        check(not bad, f"layer {k}: unknown species {bad}")

    rows = []
    for sp in S.SPECIES_ORDER:
        e = S.SPECIES[sp]
        for j, (k, head, counts) in enumerate(LAYERS):
            u = sp in used[k]
            n = used[k][sp] if (u and counts) else np.nan
            rows.append(dict(panel="B", species_key=sp, species=e.full, group=S.GROUP[e.group].label, row=e.order,
                             layer=k, layer_label=head, column=j, used=u, n_runs=n))
    return pd.DataFrame(rows), sorted(outside), not_used_short


# ---------------------------------------------------------------------------------------------- panel C material
def study_label(paper: str) -> str:
    """'Castaneda-Carpio D et al. 2025 Sci Data 12:808' -> 'Castaneda-Carpio et al. 2025'"""
    m = re.match(r"^(\S+)\s+\S+\s+et al\.\s+(\d{4})", str(paper))
    if not m:
        raise ValueError(f"cannot read first author and year from {paper!r}")
    return f"{m.group(1)} et al. {m.group(2)}"


def material(acc, rna, runs, prov, base, var, pvs):
    """libraries (fixed order) with single-copy depth and use flags; RNA-seq runs per stage group and study.
    The data logic of tables/table1.py (same registry inputs) - the counts are asserted against each other."""
    tsol = acc[acc.organism == "Taenia solium"]
    yes = tsol.included.str.strip().eq("yes")
    genomic = [a for a in S.LIBRARY_ORDER if S.LIBRARY[a].kind == "genomic"]
    acc_runs = set(tsol[(tsol.data_type == "genomic_run") & (tsol.consuming_stage == "12_reads") & yes].accession)
    check(acc_runs == set(genomic), f"genomic libraries: accession table {sorted(acc_runs)} vs registry")
    check(set(runs.run) == set(genomic), "genomic libraries: reads_runs vs registry")
    check(set(base.sample_id) == set(genomic), "genomic libraries: sample_baselines vs registry")
    base = base.set_index("sample_id")
    prov = prov.set_index("run")
    var_libs = set(var["library"].astype(str))
    pvs_libs = {a for a in S.LIBRARY_ORDER if f"{a}_q0_depth" in pvs.columns
                and (pd.to_numeric(pvs[f"{a}_q0_depth"], errors="coerce") > 0).any()}
    check(var_libs == {a for a in genomic if a in pvs_libs},
          f"read counts at variant sites: tsol18_locus_variants {sorted(var_libs)} vs published_variant_read_support")
    rows = []
    for a in S.LIBRARY_ORDER:
        lib = S.LIBRARY[a]
        d = dict(panel="C", block="libraries", accession=a, order=lib.order, genotype=lib.genotype_label,
                 platform=lib.platform_label, label=lib.label, kind=lib.kind)
        if lib.kind == "genomic":
            b = base.loc[a]
            u = str(b.usable_for_depth)
            usable = u == "True"
            check(usable == lib.usable_for_depth, f"{a}: usable_for_depth {u!r} vs registry")
            d.update(single_copy_depth=float(b.baseline_all), depth_lo=float(b.baseline_all_boot_lo),
                     depth_hi=float(b.baseline_all_boot_hi), used_for_depth=usable)
            linked = str(prov.loc[a, "assembly_linked"])
            accs = re.findall(r"GCA_\d+\.\d", linked)
            built = [t for t in S.ASSEMBLY_ORDER if S.ASSEMBLY[t].label in accs]
            if "WBPS19" in linked:                      # Table 1: WBPS19 first for the libraries it lists
                built = ["tsol_wbps"] + [t for t in built if t != "tsol_wbps"]
        else:
            d.update(single_copy_depth=np.nan, depth_lo=np.nan, depth_hi=np.nan, used_for_depth=False)
            built = []
        d["variant_read_counts"] = a in pvs_libs
        for t in S.ASSEMBLY_ORDER:
            d[f"built__{t}"] = t in built
        rows.append(d)
    lib_df = pd.DataFrame(rows)

    inc = rna[rna.included == "yes"]
    rs = tsol[(tsol.data_type == "rnaseq_run") & yes]
    check(set(rs.accession) == set(inc.run), "T. solium RNA-seq runs: accession table vs rnaseq_samples")
    srows = []
    for sg in S.stages("tsol"):
        g = inc[inc.stage_group == sg.value]
        check(len(g) > 0, f"no included RNA-seq run for stage group {sg.value}")
        n_acc = int(rs.accession.isin(set(g.run)).sum())
        check(n_acc == len(g), f"stage group {sg.value}: {len(g)} runs in rnaseq_samples, {n_acc} in accession table")
        papers = sorted(set(g.paper))
        check(len(papers) == 1, f"stage group {sg.value} from more than one study")
        srows.append(dict(panel="C", block="rnaseq", stage_group=sg.value, stage_label=sg.label, stage_note=sg.note,
                          order=sg.order, study=g.study.iloc[0], study_label=study_label(papers[0]), n_runs=len(g)))
    st_df = pd.DataFrame(srows)
    # studies must be contiguous in the stage order (they are drawn as groups)
    seen = []
    for s in st_df.study:
        if not seen or seen[-1] != s:
            check(s not in seen, f"study {s} is not contiguous in the stage order")
            seen.append(s)
    totals = dict(n_genomic_libraries=len(genomic), n_interpretable=int(lib_df.used_for_depth.sum()),
                  n_rnaseq_runs=int(st_df.n_runs.sum()), n_stage_groups=len(st_df), n_studies=len(seen),
                  n_assemblies=len(S.ASSEMBLY_ORDER))
    check(totals["n_interpretable"] == len(S.FIVE_INTERPRETABLE), "interpretable libraries vs registry")
    return lib_df, st_df, totals


# ================================================================================================== drawing: A
def _arrow(ax, x0, x1, y, h, *, colour=N300, head=None):
    """block arrow pointing right (a copy of the unit), opaque fill, no outline"""
    head = head if head is not None else min(2.2, (x1 - x0) * 0.3)
    xs = [x0, x1 - head, x1, x1 - head, x0]
    ys = [y - h / 2, y - h / 2, y, y + h / 2, y + h / 2]
    ax.add_patch(Polygon(list(zip(xs, ys)), closed=True, facecolor=colour, edgecolor="none", linewidth=0, zorder=2))


def _connector(ax, x, y0, y1):
    path = MPath([(x, y0), (x, y1)], [MPath.MOVETO, MPath.LINETO])
    ax.add_patch(FancyArrowPatch(path=path, arrowstyle="-|>,head_length=3.5,head_width=1.8", color=INK,
                                 linewidth=fs.LW_CTX, shrinkA=0, shrinkB=0, joinstyle="miter", mutation_scale=1,
                                 zorder=3))


def draw_concept(ax, spec: pd.DataFrame) -> None:
    for c in ("x0", "x1", "y", "h"):
        spec[c] = spec[c].astype(float)
    ax.set_xlim(-17, 100)
    ax.set_ylim(spec.y.min() - spec.loc[spec.kind == "junction_arc", "h"].max() - 1.0, spec.y.max() + 2.0)
    ax.axis("off")
    tick_h = 2.0                                    # height of a difference mark on a read (drawing units)
    for r in spec.itertuples():
        k = r.kind
        if k == "flank":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=INK, linewidth=fs.LW_CTX, solid_capstyle="butt", zorder=2)
        elif k in ("copy", "locus"):
            _arrow(ax, r.x0 + 0.25, r.x1 - 0.25, r.y, r.h)          # white gap between touching copies
        elif k == "variant":
            ax.plot([r.x0, r.x0], [r.y - r.h / 2, r.y + r.h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt", zorder=4)
        elif k == "ellipsis":
            for dx in (-1.4, 0.0, 1.4):
                ax.plot([(r.x0 + r.x1) / 2 + dx], [r.y], marker="o", markersize=2.5, markerfacecolor=INK,
                        markeredgecolor=INK, markeredgewidth=0, linestyle="none", zorder=3)
        elif k == "bracket":
            ax.plot([r.x0, r.x0, r.x1, r.x1], [r.y - 0.9, r.y, r.y, r.y - 0.9], color=INK, linewidth=fs.LW_AXIS,
                    solid_joinstyle="miter", zorder=2)
            ax.text((r.x0 + r.x1) / 2, r.y + 0.5, r.label, ha="center", va="bottom")
        elif k == "connector":
            _connector(ax, r.x0, r.y, r.y - r.h)
        elif k == "guide":
            ax.plot([r.x0, r.x0], [r.y, r.y - r.h], color=N300, linewidth=fs.LW_HAIR, linestyle=(0, (1, 1.5)),
                    zorder=1)
        elif k == "depth":
            ax.add_patch(Rectangle((r.x0, r.y), r.x1 - r.x0, r.h, facecolor=N200, edgecolor="none", linewidth=0,
                                   zorder=1))
        elif k == "reference":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=N500, linewidth=fs.LW_AXIS, linestyle=(0, (4, 2)), zorder=1.6)
            ax.text(r.x1 + 1.0, r.y, r.label, ha="left", va="center", color=N700)
        elif k == "reference2":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=N500, linewidth=fs.LW_AXIS, linestyle=(0, (1, 1.5)), zorder=1.6)
            ax.text(r.x1 + 1.0, r.y, r.label, ha="left", va="center", color=N700)
        elif k == "read":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=N500, linewidth=fs.LW_CTX, solid_capstyle="butt", zorder=2)
        elif k == "read_variant":
            ax.plot([r.x0, r.x0], [r.y - tick_h / 2, r.y + tick_h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt", zorder=4)
        elif k == "split_read":
            ax.plot([r.x0, r.x1], [r.y, r.y], color=INK, linewidth=fs.LW_DATA, solid_capstyle="butt", zorder=3)
        elif k == "junction_arc":
            a, b = r.x0, r.x1                         # from the end of the unit back to its start
            t = np.linspace(0, np.pi, 60)
            xs = (a + b) / 2 + (a - b) / 2 * np.cos(t)
            ys = r.y - r.h * np.sin(t)
            ax.plot(xs, ys, color=INK, linewidth=fs.LW_CTX, zorder=3)
            ax.text(max(a, b) + 1.2, r.y - r.h * 0.55, r.label, ha="left", va="center")
        elif k == "key":
            ax.plot([r.x0, r.x0], [r.y - tick_h / 2, r.y + tick_h / 2], color=INK, linewidth=fs.LW_EMPH,
                    solid_capstyle="butt")
            ax.text(r.x0 + 1.2, r.y, r.label, ha="left", va="center")
        elif k == "annotation":
            ax.text(r.x0, r.y, r.label, ha="left", va="center")
        elif k == "note":
            ax.text(r.x0, r.y, r.label, ha="right", va="top", color=N700)
        else:
            raise ValueError(f"unknown element kind {k!r} in fig1_concept_spec")
    # outline of the depth step (one step line over the three depth segments)
    dep = spec[spec.kind == "depth"].sort_values("x0")
    xs, ys = [], []
    for r in dep.itertuples():
        xs += [r.x0, r.x1]
        ys += [r.y + r.h, r.y + r.h]
    ax.plot(xs, ys, color=INK, linewidth=fs.LW_AXIS, solid_joinstyle="miter", zorder=1.7)
    # track labels at the left (three rows: genome, assembly, reads)
    yt = {t: spec.loc[(spec.track == t) & spec.kind.isin(["copy", "locus", "depth"]), "y"] for t in
          ("genome", "assembly", "reads")}
    ax.text(-17, float(yt["genome"].mean()), "genome", ha="left", va="center", fontweight="bold")
    ax.text(-17, float(yt["assembly"].mean()), "assembly", ha="left", va="center", fontweight="bold")
    rd = spec[(spec.track == "reads") & spec.kind.isin(["read", "split_read"])]
    ax.text(-17, float(rd.y.mean()), "reads mapped\nto the assembly", ha="left", va="center", fontweight="bold",
            linespacing=1.05)


# ================================================================================================== drawing: B
def draw_matrix(ax, df: pd.DataFrame) -> None:
    widths = [1.55 if c else 1.0 for _k, _h, c in LAYERS]
    edges = np.concatenate([[0], np.cumsum(widths)])
    centres = {k: edges[j] + 0.5 for j, (k, _h, _c) in enumerate(LAYERS)}
    nrow = len(S.SPECIES_ORDER)
    ax.set_xlim(0, edges[-1])
    ax.set_ylim(nrow - 0.5, -0.5)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0)
    # light guides along the rows (STYLE_GUIDE 5.7 exception for dot rows) - n200 hairlines
    for i in range(nrow):
        ax.plot([0.15, edges[-1] - 0.15], [i, i], color=N200, linewidth=fs.LW_HAIR, zorder=1)
    for r in df[df.used].itertuples():
        y = S.SPECIES[r.species_key].order - 1
        x = centres[r.layer]
        fs.dots(ax, [x], [y], colour=INK)
        if not np.isnan(r.n_runs):
            ax.annotate(fs.num(r.n_runs), (x, y), xytext=(3.6, 0), textcoords="offset points", ha="left",
                        va="center")
    ax.set_yticks(np.arange(nrow))
    fs.set_species_labels(ax.yaxis, S.SPECIES_ORDER)
    ax.set_xticks([centres[k] for k, _h, _c in LAYERS])
    ax.set_xticklabels([h for _k, h, _c in LAYERS])
    ax.xaxis.tick_top()
    for lab in ax.get_xticklabels():
        lab.set_rotation(45)
        lab.set_ha("left")
        lab.set_va("bottom")
        lab.set_rotation_mode("anchor")
    texts = fs.group_brackets(ax, [S.SPECIES[k].tag for k in S.SPECIES_ORDER], orient="rows")
    for t in texts:
        t.set_text(GROUP_WRAP.get(t.get_text(), t.get_text()))
        t.set_linespacing(1.05)


# ================================================================================================== drawing: C
def c_columns(width_mm: float) -> dict:
    """x positions (mm from the left edge of the axes): label column at the left, tick columns and the depth bar
    aligned to the right edge"""
    pitch = 4.2
    bar_len, val = 8.0, 6.5
    bar0 = width_mm - val - bar_len
    ticks = [bar0 - 2.8 - pitch * (5 - i) for i in range(6)]
    return dict(marker=1.3, label=3.2, head=0.0, depth_use=ticks[0], variant=ticks[1],
                asm=dict(zip(S.ASSEMBLY_ORDER, ticks[2:])), bar0=bar0, bar_len=bar_len, right=width_mm - 0.3)


def c_rows(lib: pd.DataFrame, st: pd.DataFrame) -> tuple[list, float, int]:
    rows = []                                  # (y, kind, payload)
    rows.append((0, "block", "Genomic reads"))
    y = 1
    for gt in S.GENOTYPE_ORDER:
        libs = lib[lib.accession.map(lambda a: S.LIBRARY[a].genotype) == gt]
        if libs.empty:
            continue
        rows.append((y, "genotype", S.GENOTYPE_REG[gt].label))
        y += 1
        for r in libs.itertuples():
            rows.append((y, "library", r))
            y += 1
    bar_caption_y = y
    y += 1.6
    rna_head_y = y
    y += 1
    for _study, g in st.groupby("study", sort=False):
        rows.append((y, "study", g.study_label.iloc[0]))
        y += 1
        for r in g.itertuples():
            rows.append((y, "stage", r))
            y += 1
    return rows, rna_head_y, bar_caption_y, y


def draw_material(ax, lib: pd.DataFrame, st: pd.DataFrame, totals: dict, width_mm: float) -> None:
    """one axes in mm x units (width_mm = the axes width after layout); rows top to bottom"""
    ax.cla()
    X = c_columns(width_mm)
    rows, rna_head_y, cap_y, nrow = c_rows(lib, st)
    ax.set_ylim(nrow - 0.5, -0.5)
    ax.set_xlim(0, width_mm)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_yticks([])
    ax.tick_params(length=0)
    dmax = float(np.nanmax(lib.single_copy_depth))
    scale = X["bar_len"] / dmax
    heads_x = [X["depth_use"], X["variant"]] + [X["asm"][t] for t in S.ASSEMBLY_ORDER]
    heads = ["used for depth", "read counts at variant sites"] + [S.ASSEMBLY[t].label for t in S.ASSEMBLY_ORDER]
    ax.set_xticks(heads_x)
    ax.set_xticklabels(heads)
    ax.xaxis.tick_top()
    for lab in ax.get_xticklabels():
        lab.set_rotation(45)
        lab.set_ha("left")
        lab.set_va("bottom")
        lab.set_rotation_mode("anchor")
        lab.set_linespacing(1.05)
    for yy, k, p in rows:
        if k == "library":
            ax.plot([X["depth_use"] - 2.0, X["right"]], [yy, yy], color=N200, linewidth=fs.LW_HAIR, zorder=0.5)
    for yy, k, p in rows:
        if k in ("genotype", "study"):
            ax.text(X["head"], yy, p, ha="left", va="center")
        elif k == "block":
            ax.text(X["head"], yy, p, ha="left", va="center", fontweight="bold")
            # the four assembly columns: one caption with a hairline bracket below it
            a0, a1 = X["asm"][S.ASSEMBLY_ORDER[0]] - 1.6, X["asm"][S.ASSEMBLY_ORDER[-1]] + 1.6
            cap = ax.text((a0 + a1) / 2, yy - 0.2, "assembly built from the reads", ha="center", va="center")
            fig_ = ax.get_figure(root=True)
            fig_.draw_without_rendering()
            bb = cap.get_window_extent().transformed(ax.transData.inverted())
            if bb.x1 > X["right"]:
                cap.set_x((a0 + a1) / 2 - (bb.x1 - X["right"]))
            ax.plot([a0, a0, a1, a1], [yy + 0.47, yy + 0.36, yy + 0.36, yy + 0.47], color=N500,
                    linewidth=fs.LW_HAIR, solid_joinstyle="miter")
        elif k == "library":
            ax.plot([X["marker"]], [yy], zorder=4, **fs.library_style(p.accession))
            ax.text(X["label"], yy, p.platform, ha="left", va="center")
            if p.used_for_depth:
                fs.dots(ax, [X["depth_use"]], [yy], colour=INK)
            if p.variant_read_counts:
                fs.dots(ax, [X["variant"]], [yy], colour=INK)
            for t in S.ASSEMBLY_ORDER:
                if getattr(p, f"built__{t}"):
                    fs.dots(ax, [X["asm"][t]], [yy], colour=INK)
            if p.kind == "genomic":
                w = p.single_copy_depth * scale
                c = S.LIBRARY[p.accession].colour
                if p.used_for_depth:
                    ax.add_patch(Rectangle((X["bar0"], yy - 0.3), w, 0.6, facecolor=c, edgecolor="none",
                                           linewidth=0, zorder=2))
                else:
                    ax.add_patch(Rectangle((X["bar0"], yy - 0.3), w, 0.6, facecolor=WHITE, edgecolor=N500,
                                           linewidth=fs.LW_CTX, zorder=2))
                ax.text(X["bar0"] + w + 0.8, yy, fs.num(p.single_copy_depth, 1), ha="left", va="center")
            else:
                ax.text(X["bar0"] + 0.8, yy, "RNA-seq", ha="left", va="center", color=N700)
        elif k == "stage":
            lab = p.stage_label + ("; mostly genomic DNA" if p.stage_group == "egg" else "")
            ax.text(X["label"], yy, lab, ha="left", va="center")
            ax.text(X["right"], yy, fs.num(p.n_runs), ha="right", va="center")
    lib_rows = [yy for yy, k, p in rows if k == "library" and p.kind == "genomic"]
    ax.plot([X["bar0"], X["bar0"]], [min(lib_rows) - 0.45, max(lib_rows) + 0.45], color=INK, linewidth=fs.LW_AXIS,
            zorder=3)
    ax.text(X["right"], cap_y, "single-copy depth (reads per base)", ha="right", va="center", color=N700)
    ax.text(X["head"], rna_head_y, "RNA-seq libraries", ha="left", va="center", fontweight="bold")
    ax.text(X["right"], rna_head_y, f"n = {fs.num(totals['n_rnaseq_runs'])}", ha="right", va="center")
    for t in [*ax.texts, *ax.get_xticklabels()]:
        t.set_in_layout(False)
    ax.xaxis.set_in_layout(False)


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    spec = figio.load("fig1_concept_spec", keep_default_na=False)
    acc = figio.load("public_data_accessions", dtype=str, keep_default_na=False)
    proteomes = figio.load("proteome_summary")
    outg = figio.load("outgroup_manifest")
    absence = figio.load("absence_statement")
    syn = figio.load("synteny_groups")
    pos_abs = figio.load("positional_absence_summary")
    kqc = figio.load("xsp_kmer_qc")
    pacbio = figio.load("tmul_pacbio_read_stats")
    xrq = figio.load("xsp_rnaseq_qc")
    rna = figio.load("rnaseq_samples")
    runs = figio.load("reads_runs")
    prov = figio.load("reads_provenance")
    base = figio.load("sample_baselines")
    var = figio.load("tsol18_locus_variants")
    pvs = figio.load("published_variant_read_support", low_memory=False)
    out = figio.outdir()

    pacbio = pacbio[pacbio.run.str.match(r"^[SED]RR\d+$")]
    layers, outside, not_used_short = species_layers(acc, proteomes, outg, absence, syn, pos_abs, kqc, pacbio, xrq,
                                                     rna)
    lib, st, totals = material(acc, rna, runs, prov, base, var, pvs)
    # panel B and C agree on T. solium
    tsol_b = layers[layers.species_key == "tsol"].set_index("layer")
    check(int(tsol_b.loc["short_reads", "n_runs"]) == totals["n_genomic_libraries"], "T. solium genomic runs B vs C")
    check(int(tsol_b.loc["rnaseq", "n_runs"]) == totals["n_rnaseq_runs"], "T. solium RNA-seq runs B vs C")
    if outside:
        print(f"Fig1 B: published records of organisms outside the species set (not rows): {outside}", file=sys.stderr)
    if len(not_used_short):
        print("Fig1 B: cross-species runs in the accession table not used by the read module: "
              + ", ".join(f"{r.accession} ({r.organism})" for r in not_used_short.itertuples()), file=sys.stderr)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    top, bottom = fs.subfigures(fig, 2, 1, height_ratios=[A_HEIGHT_MM, HEIGHT_MM - A_HEIGHT_MM])
    ax_a = top.subplots()
    draw_concept(ax_a, spec.copy())
    gs = bottom.add_gridspec(1, 2, width_ratios=B_C_RATIO)
    ax_b = bottom.add_subplot(gs[0, 0])
    ax_c = bottom.add_subplot(gs[0, 1])
    draw_matrix(ax_b, layers)
    # C is drawn in mm of its axes; its texts stay out of the layout (the width ratio reserves its room; the column
    # heads of B reserve the height above both panels), so the width is measured once and stays fixed
    draw_material(ax_c, lib, st, totals, 60.0)
    fig.draw_without_rendering()
    w = G.axes_size_mm(ax_c)[0]
    draw_material(ax_c, lib, st, totals, w)

    # plotted data (every printed number is here)
    spec_out = spec.assign(panel="A")
    tot = pd.DataFrame([dict(panel="C", block="totals", item=k, value=v) for k, v in totals.items()])
    plotted = pd.concat([spec_out, layers.rename(columns={"n_runs": "runs"}),
                         lib.rename(columns={"single_copy_depth": "depth"}), st.rename(columns={"n_runs": "runs"}), tot],
                        ignore_index=True)
    fs.panel_letters([ax_a, ax_b, ax_c])
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
