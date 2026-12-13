#!/usr/bin/env python3
"""`s_material`: the material behind every claim (supplementary; 170 mm wide, GENOTYPE). Moved whole from the former
Fig 1 panels B and C (declutter round, DECLUTTER.md): drawing code, data logic and the Table 1 assertions unchanged.

A  species x evidence-layer matrix (former Fig 1B): the 28 species in canonical order, species-group strip between the
   names and the first column; the seven group names stand under the matrix as category labels beside their strip
   swatch (no key: rule 5 of DECLUTTER allows five key entries); filled dot = data of the species used, runs printed
   beside the dot for the three read layers; hatched cell = not assessed; no mark = not used.
B  T. solium material (former Fig 1C): genomic libraries by genotype with the assemblies built from them (brackets),
   single-copy depth, use for depth and for variant-site read counts; RNA-seq libraries as one square per library per
   stage group, study brackets. Counts and depths asserted equal to Table 1 (tables/t_material.py outputs).
A and B stand side by side with an 8-mm gutter between the last cell column of A and the first text of B.

Data only through figio (read-based inputs: the reads_locus report gate); drawing through figstyle; layout in mm.
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B figS_material.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import semantics as S  # noqa: E402

FIG_KEY = "s_material"
FIG_ID = figio.product_id(FIG_KEY)
INK, N700, N500, N300, N200, N100, WHITE = fs.INK, fs.N700, fs.N500, fs.N300, fs.N200, fs.N100, fs.WHITE

# ------------------------------------------------------------------------------------------- layout (mm, page)
W_MM, H_MM = 170.0, 180.0             # H_MM is set from the rows in main() (multiple of 5 mm)
ROW2_TOP = 4.0                       # top of the head area of A and B (the letters stand in it)
HEAD_MM = 18.5                       # head area of B and C (rotated heads of B; two-line heads of C)
ROW_MM = 3.72                        # one labelled row in B and C (>= 3.6 mm; see the lint note in the report)
Y0 = ROW2_TOP + HEAD_MM              # top of the first row of B and of C (aligned)
B_AX_LEFT = 34.0                     # left edge of the B cell axes; species names right-aligned before it
STRIP = (0.6, 2.8)                   # group strip inside the B axes (mm from its left edge)
B_CELL0 = 4.0                        # first column starts here (mm from the B axes left edge)
COL_W, COL_W_COUNT = 5.2, 6.4        # column pitch; read layers carry the run count beside the dot
GUTTER_MM = 8.0                      # DECLUTTER rule 2: >= 8 mm between panels
C_LEFT = B_AX_LEFT + (B_CELL0 + 6 * COL_W + 3 * COL_W_COUNT) + 0.4 + GUTTER_MM   # left edge of panel B (material)
C_RIGHT = 168.8                      # right end of C's text (>= 1 mm inside the page)

# ------------------------------------------------------------------------------------------------ panel B layers
LAYERS = [  # key, column head (short), runs printed beside the dot
    ("published", "published antigens", False),
    ("census", "census gene set", False),
    ("search_geneset", "gene-set search", False),
    ("search_genome", "genome search", False),
    ("positional", "synteny position", False),
    ("short_reads", "short reads", True),
    ("long_reads", "long reads", True),
    ("rnaseq", "RNA-seq", True),
    ("heldout", "held-out test", False),
]


def check(cond: bool, what: str) -> None:
    if not cond:
        raise ValueError(f"{FIG_ID} consistency check failed: {what}")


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


# ================================================================================================ data: panel B
def species_layers(acc, proteomes, outg, absence, syn, pos_abs, kqc, thyd, pacbio, xrq, rna):
    """tidy frame: one row per (species, layer) with state used | not_assessed | not_used, n (runs, read layers)"""
    yes = acc.included.str.strip().eq("yes")
    used = {k: {} for k, _h, _c in LAYERS}
    not_assessed = {k: set() for k, _h, _c in LAYERS}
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
    # 2 gene sets of the census
    census_reg = {S.species_entry(t).key for t in proteomes.species_tag}
    gs = acc[acc.data_type.isin(["annotation_proteins", "reference_proteome"]) & yes]
    census_acc = {org_key(o) for o in gs[gs.consuming_stage == "01_data"].organism}
    check(census_reg == census_acc, f"census gene sets: manifest {sorted(census_reg)} vs accession table "
                                    f"{sorted(census_acc)}")
    check(len(proteomes) == len(gs[gs.consuming_stage == "01_data"]), "number of census gene sets")
    for k in census_reg:
        used["census"][k] = None
    # 3 family search of gene sets: the census gene sets and the gene sets of the family step
    for k in {org_key(o) for o in gs[gs.consuming_stage.isin(["01_data", "10_antigen_family"])].organism}:
        used["search_geneset"][k] = None
    # 4 family search of genomes (incl. the four T. solium assemblies)
    gen = acc[(acc.data_type == "genome_assembly") & yes]
    for k in {org_key(o) for o in gen.organism}:
        used["search_genome"][k] = None
    for r in absence.itertuples():      # every species with a genome-level statement is searched
        if "genome" in str(r.data_level):
            check(S.species_entry(r.tag).key in used["search_genome"], f"genome search of {r.tag}")
        if "proteome" in str(r.data_level):
            check(S.species_entry(r.tag).key in used["search_geneset"], f"gene-set search of {r.tag}")
    # 5 positional comparison: assemblies in synteny groups; outgroup intervals bracketed by anchors. A species whose
    #   intervals could not be tested (anchors reach contig ends) is 'not assessed' (S-049), not an empty cell
    for t in syn.tag.dropna().unique():
        used["positional"][S.species_entry(t).key] = None
    for t in pos_abs.loc[pos_abs.interval_status == "bracketed", "target"].unique():
        used["positional"][S.species_entry(t).key] = None
    for t, g in pos_abs.groupby("target"):
        k = S.species_entry(t).key
        if k not in used["positional"] and (g.interval_status != "bracketed").all():
            not_assessed["positional"].add(k)
    # 6 genomic short reads: T. solium runs of the read module; cross-species runs used (k-mer copy number of
    #   S2-06, and the T. hydatigena run of the haplotig test, S-020)
    tsol_runs = acc[(acc.data_type == "genomic_run") & (acc.organism == "Taenia solium")
                    & (acc.consuming_stage == "12_reads") & yes]
    used["short_reads"]["tsol"] = len(tsol_runs)
    xs = acc[(acc.data_type == "genomic_run") & (acc.organism != "Taenia solium") & yes]
    runs_used = set(kqc.run) | set(thyd.loc[thyd.usable.astype(str) == "True", "run"])
    check(runs_used <= set(xs.accession), "cross-species runs used but missing from the accession table")
    xs_used = xs[xs.accession.isin(runs_used)]
    for o, g in xs_used.groupby("organism"):
        used["short_reads"][org_key(o)] = len(g)
    not_used_short = xs[~xs.accession.isin(runs_used)]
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
            state = "used" if u else ("not_assessed" if sp in not_assessed[k] else "not_used")
            n = used[k][sp] if (u and counts) else np.nan
            rows.append(dict(panel="B", species_key=sp, species=e.full, group=S.GROUP[e.group].label, row=e.order,
                             layer=k, layer_label=head, column=j, used=u, state=state, n_runs=n))
    return pd.DataFrame(rows), sorted(outside), not_used_short


# ================================================================================================ data: panel C
def study_label(code: str) -> str:
    """the one registry form of a study ('Sadlowski2021_egg' -> 'Sadlowski et al. 2021'; STYLE_AMENDMENTS 25a)"""
    return fs.names.study(code)


def built_assemblies(linked: str) -> list[str]:
    """assemblies built from a library: the logic of tables/t_material.py (Table 1 B, column 'used')"""
    accs = re.findall(r"GCA_\d+\.\d", str(linked))
    built = [t for t in S.ASSEMBLY_ORDER if S.ASSEMBLY[t].label in accs]
    if "WBPS19" in str(linked):
        built = ["tsol_wbps"] + [t for t in built if t != "tsol_wbps"]
    return built


def material(acc, rna, runs, prov, base, var, pvs):
    """libraries (fixed order) with single-copy depth, use flags and the assemblies built from their reads; RNA-seq
    runs per stage group and study. The data logic of tables/t_material.py (same registry inputs)."""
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
        d = dict(panel="C", block="libraries", accession=a, order=lib.order, genotype_key=lib.genotype,
                 genotype=lib.genotype_label, platform=lib.platform_label, label=lib.label, kind=lib.kind)
        if lib.kind == "genomic":
            b = base.loc[a]
            u = str(b.usable_for_depth)
            usable = u == "True"
            check(usable == lib.usable_for_depth, f"{a}: usable_for_depth {u!r} vs registry")
            d.update(single_copy_depth=float(b.baseline_all), depth_printed=fs.num(float(b.baseline_all), 1),
                     used_for_depth=usable)
            built = built_assemblies(prov.loc[a, "assembly_linked"])
        else:
            d.update(single_copy_depth=np.nan, depth_printed="RNA-seq", used_for_depth=False)
            built = []
        d["variant_read_counts"] = a in pvs_libs
        d["assemblies"] = ";".join(built)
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
                          order=sg.order, study=g.study.iloc[0], paper=papers[0], study_label=study_label(g.study.iloc[0]),
                          n_runs=len(g)))
    st_df = pd.DataFrame(srows)
    seen = []
    for s in st_df.study:                 # studies must be contiguous in the stage order (drawn as brackets)
        if not seen or seen[-1] != s:
            check(s not in seen, f"study {s} is not contiguous in the stage order")
            seen.append(s)
    totals = dict(n_genomic_libraries=len(genomic), n_interpretable=int(lib_df.used_for_depth.sum()),
                  n_rnaseq_runs=int(st_df.n_runs.sum()), n_stage_groups=len(st_df), n_studies=len(seen))
    check(totals["n_interpretable"] == len(S.FIVE_INTERPRETABLE), "interpretable libraries vs registry")
    return lib_df, st_df, totals


def assembly_groups(lib: pd.DataFrame) -> list[dict]:
    """brackets: one per distinct set of libraries an assembly was built from (assemblies with the same set share a
    bracket), in assembly order; each bracket must span consecutive genomic libraries"""
    gen = lib[lib.kind == "genomic"]
    sets = {}
    for t in S.ASSEMBLY_ORDER:
        libs = tuple(a for a in gen.accession if t in str(gen.set_index("accession").loc[a, "assemblies"]).split(";"))
        check(len(libs) > 0, f"assembly {t}: no library built it")
        sets.setdefault(libs, []).append(t)
    groups = []
    order = list(gen.accession)
    for libs, asms in sets.items():
        idx = sorted(order.index(a) for a in libs)
        check(idx == list(range(idx[0], idx[-1] + 1)), f"assemblies {asms}: libraries not consecutive")
        groups.append(dict(libraries=list(libs), assemblies=asms))
    # outer brackets first (more libraries), then by first library
    groups.sort(key=lambda g: (order.index(g["libraries"][0]), -len(g["libraries"])))
    return groups


def table1_checks(lib: pd.DataFrame, st: pd.DataFrame, groups: list[dict]) -> list[str]:
    """the figure shows the values of Table 1 (t_material): genomic libraries, single-copy depth, uses, assemblies
    and the RNA-seq libraries per stage group; reported, not papered over"""
    def part(stem):
        for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
            p = d / f"{stem}.tsv"
            if p.exists():
                return p
        return None
    pa, pb, pc = part("Table1_A"), part("Table1_B"), part("Table1_C")
    if pb is None or pc is None or pa is None:
        return ["Table1 not rendered: equality not checked"]
    msgs = []
    tb = pd.read_csv(pb, sep="\t", dtype=str, keep_default_na=False)
    gen = lib[lib.kind == "genomic"].set_index("accession")
    runs_t = [re.sub(r"[^\w].*$", "", r) for r in tb.run]
    if runs_t != list(gen.index):
        raise AssertionError(f"Table 1 B libraries {runs_t} vs Fig 1C {list(gen.index)}")
    for r, run in zip(tb.itertuples(), runs_t):
        g = gen.loc[run]
        t_depth = float(str(r.depth).split("\n")[0].replace(",", ""))
        if abs(t_depth - g.single_copy_depth) > 0.0051:
            raise AssertionError(f"{run}: single-copy depth Table 1 {t_depth} vs Fig 1C {g.single_copy_depth:.3f}")
        used = str(r.used)
        if ("read depth" in used.split("; not used")[0]) != bool(g.used_for_depth):
            raise AssertionError(f"{run}: 'read depth' use differs between Table 1 and Fig 1C")
        if ("read counts at variant sites" in used) != bool(g.variant_read_counts):
            raise AssertionError(f"{run}: variant-site read counts differ between Table 1 and Fig 1C")
        m = re.search(r"assemblies ([^;]+)", used)
        t_asm = [x.strip() for x in m.group(1).split(", ")] if m else []
        f_asm = [S.ASSEMBLY[t].label for t in str(g.assemblies).split(";") if t]
        if t_asm != f_asm:
            raise AssertionError(f"{run}: assemblies Table 1 {t_asm} vs Fig 1C {f_asm}")
    msgs.append(f"{len(runs_t)} genomic libraries, depths, uses and assemblies equal to {figio.rel(pb)}")
    ta = pd.read_csv(pa, sep="\t", dtype=str, keep_default_na=False).set_index("assembly")
    for g in groups:
        for t in g["assemblies"]:
            t_runs = [x.strip() for x in ta.loc[S.ASSEMBLY[t].label, "reads"].split(",")]
            if t_runs != g["libraries"]:
                raise AssertionError(f"{t}: built from {t_runs} (Table 1 A) vs bracket {g['libraries']}")
    msgs.append(f"{len(S.ASSEMBLY_ORDER)} assembly brackets equal to {figio.rel(pa)}")
    tc = pd.read_csv(pc, sep="\t", dtype=str, keep_default_na=False)
    for r in st.itertuples():
        # Table 1 prints the registry form of the study (textlib.study_name), as the figure does
        row = tc[(tc.stage == r.stage_label) & (tc.study == r.study_label)]
        if len(row) != 1 or int(row.iloc[0].n) != int(r.n_runs):
            raise AssertionError(f"RNA-seq {r.stage_label}: Table 1 C {row.n.tolist()} vs Fig 1C {r.n_runs}")
    msgs.append(f"{len(st)} RNA-seq stage groups (n per group) equal to {figio.rel(pc)}")
    return msgs


# ================================================================================================== drawing: A
def mm_axes(fig, x0, y0_top, x1, y1_top, *, ylim_down=True):
    """an axes placed in page mm (x from the left, y from the top) whose data units are mm of that box (x to the
    right, y downward)"""
    ax = fig.add_axes([x0 / W_MM_of(fig), 1 - y1_top / H_MM_of(fig), (x1 - x0) / W_MM_of(fig),
                       (y1_top - y0_top) / H_MM_of(fig)])
    ax.set_xlim(0, x1 - x0)
    ax.set_ylim(y1_top - y0_top, 0) if ylim_down else ax.set_ylim(0, y1_top - y0_top)
    return ax


def W_MM_of(fig):
    return fig.get_figwidth() * 25.4


def H_MM_of(fig):
    return fig.get_figheight() * 25.4


# ================================================================================================== drawing: B
def b_columns() -> tuple[dict, dict, float]:
    """x (mm from the B axes left edge) of each column centre and of the dot inside it; right edge of the cells"""
    x = B_CELL0
    centre, dot = {}, {}
    for k, _h, counts in LAYERS:
        w = COL_W_COUNT if counts else COL_W
        centre[k] = x + COL_W / 2                    # heads at a constant 5.2-mm pitch within a run of columns
        dot[k] = x + COL_W / 2
        x += w
    return centre, dot, x


def draw_matrix(fig, df: pd.DataFrame):
    centre, dot, right = b_columns()
    nrow = len(S.SPECIES_ORDER)
    ax = mm_axes(fig, B_AX_LEFT, Y0, B_AX_LEFT + right + 0.4, Y0 + nrow * ROW_MM)
    ax.axis("on")
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.tick_params(length=0, pad=2.0)
    ax.set_xticks([])
    yc = {sp: (S.SPECIES[sp].order - 0.5) * ROW_MM for sp in S.SPECIES_ORDER}
    ax.set_yticks([yc[sp] for sp in S.SPECIES_ORDER])
    fs.set_species_labels(ax.yaxis, S.SPECIES_ORDER)
    # group strip between the names and the first column; a white gap between runs of a group
    prev = None
    for sp in S.SPECIES_ORDER:
        g = S.GROUP[S.SPECIES[sp].group]
        y = yc[sp]
        top = y - ROW_MM / 2 + (0.45 if prev != g.key else 0.0)
        bottom = y + ROW_MM / 2
        nxt = S.SPECIES_ORDER.index(sp) + 1
        if nxt == nrow or S.SPECIES[S.SPECIES_ORDER[nxt]].group != g.key:
            bottom -= 0.45
        ax.add_patch(Rectangle((STRIP[0], top), STRIP[1] - STRIP[0], bottom - top, facecolor=g.colour,
                               edgecolor=g.edge, linewidth=g.edge_lw, zorder=3))
        prev = g.key
    # marks; row guides (n200 hairlines) broken where a count label or a hatched cell sits
    gaps = {sp: [] for sp in S.SPECIES_ORDER}
    na = S.CELL_STATES["not_assessed"]
    for r in df.itertuples():
        y = yc[r.species_key]
        x = dot[r.layer]
        if r.state == "used":
            fs.dots(ax, [x], [y], colour=INK)
            if not np.isnan(r.n_runs):
                ax.text(x + 1.25, y, fs.num(r.n_runs), ha="left", va="center")
                gaps[r.species_key].append((x + 0.9, x + 1.25 + 3.6))
        elif r.state == "not_assessed":
            x0c = centre[r.layer] - COL_W / 2 + 0.5
            ax.add_patch(Rectangle((x0c, y - 1.25), COL_W - 1.0, 2.5, **na.patch_kw(), zorder=3))
            gaps[r.species_key].append((x0c - 0.4, x0c + COL_W - 0.6))
    for sp in S.SPECIES_ORDER:
        segs, x = [], B_CELL0 + 0.3
        for a, b in sorted(gaps[sp]):
            if a > x:
                segs.append((x, a))
            x = max(x, b)
        if right - 0.3 > x:
            segs.append((x, right - 0.3))
        for a, b in segs:
            ax.plot([a, b], [yc[sp], yc[sp]], color=N200, linewidth=fs.LW_HAIR, zorder=1)
    heads = fs.column_heads(ax, [centre[k] for k, _h, _c in LAYERS], [h for _k, h, _c in LAYERS])
    return ax, heads


def key_b(fig, df: pd.DataFrame):
    """under the matrix: the key of the three cell states (one row, three entries) and the seven species groups as
    category labels beside their strip swatch (DECLUTTER rule 5: a key has at most five entries; the groups are the
    names of the strip, not key entries)"""
    na = S.CELL_STATES["not_assessed"]
    present = set(df.state)
    hs = [Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS), markerfacecolor=INK,
                 markeredgecolor=WHITE, markeredgewidth=0.5, label="used (number: runs)")]
    if "not_assessed" in present:
        hs.append(Rectangle((0, 0), 1, 1, **na.patch_kw(), label=na.label))
    hs.append(Line2D([], [], linestyle="none", label="blank: not used"))
    top = Y0 + len(S.SPECIES_ORDER) * ROW_MM + 0.6
    split = top + 4.6
    gs = fig.add_gridspec(3, 2, height_ratios=[top, split - top, H_MM - split],
                          width_ratios=[C_LEFT - GUTTER_MM, W_MM - C_LEFT + GUTTER_MM], hspace=0, wspace=0,
                          left=0, right=1, top=1, bottom=0)
    sf = fig.add_subfigure(gs[1, 0])
    out = [fs.geometry.legend_outside(sf, hs, where="lower left", ncol=len(hs), handler_map=fs.marks.HANDLER_MAP,
                                      handlelength=1.2, handletextpad=0.4, columnspacing=0.8)]
    # the group names: swatch + name, three columns in registry order (category labels of the strip)
    groups = [S.GROUP[g] for g in S.GROUP_ORDER if any(S.SPECIES[k].group == g for k in S.SPECIES_ORDER)]
    ax = mm_axes(fig, 1.3, split + 1.0, C_LEFT - GUTTER_MM, split + 1.0 + 3 * ROW_MM)
    ax.axis("off")
    col_x = (0.0, 26.0, 70.0)
    per_col = -(-len(groups) // len(col_x))
    for i, g in enumerate(groups):
        x, y = col_x[i // per_col], (i % per_col + 0.5) * ROW_MM
        ax.add_patch(Rectangle((x, y - 0.9), 3.0, 1.8, facecolor=g.colour, edgecolor=g.edge, linewidth=g.edge_lw))
        t = ax.text(x + 4.0, y, g.label, ha="left", va="center", fontstyle="italic" if g.italic else "normal")
        t._fs_category = True                  # the name of a strip category (not a key entry)
    out.append(ax)
    return out


# ================================================================================================== drawing: C
# x positions in mm from C_LEFT
CX = dict(bracket_outer=0.4, bracket_inner=1.9, geno=3.8, marker=5.3, label=6.9, bar0=31.0, bar_len=6.0, value=44.5,
          used=51.0, variant=63.0, squares=57.4, square=1.7, square_pitch=2.25)


def c_rows(lib: pd.DataFrame, st: pd.DataFrame, groups: list[dict]) -> list[tuple]:
    """rows top to bottom: (kind, payload); kinds: asm (bracket label), genotype, library, rna_head, study, stage"""
    rows = []
    gen = lib[lib.kind == "genomic"]
    starts = {}
    for g in groups:
        starts.setdefault(g["libraries"][0], []).append(g)
    last_gt = None
    for r in lib.itertuples():
        if r.kind == "genomic" and r.accession in starts:
            for g in starts[r.accession]:
                rows.append(("asm", g))
        if r.genotype_key != last_gt:
            rows.append(("genotype", r.genotype))
            last_gt = r.genotype_key
        rows.append(("library", r))
    check(len(gen) + sum(1 for k, _ in rows if k == "asm") > 0, "panel C rows")
    rows.append(("rna_head", "RNA-seq libraries"))
    for _study, g in st.groupby("study", sort=False):
        rows.append(("study", g.iloc[0]))
        for r in g.itertuples():
            rows.append(("stage", r))
    return rows


def asm_text(g: dict) -> str:
    """bracket label: the assemblies built from the reads of the bracketed libraries (registry display names)"""
    # "built into": the bracket says which way the link runs (QA editor pass: nested brackets read without the legend)
    return "built into " + ", ".join(S.ASSEMBLY[t].label
                                                                                   for t in g["assemblies"])


def draw_material(fig, lib: pd.DataFrame, st: pd.DataFrame, groups: list[dict]):
    rows = c_rows(lib, st, groups)
    n = len(rows)
    ax = mm_axes(fig, C_LEFT, ROW2_TOP, C_RIGHT + 0.6, Y0 + n * ROW_MM)
    ax.axis("off")
    y_of = lambda i: HEAD_MM + (i + 0.5) * ROW_MM          # noqa: E731  (row centre, mm from the axes top)
    dmax = float(np.nanmax(lib.single_copy_depth))
    scale = CX["bar_len"] / dmax
    nest = {}                                                # bracket x per group (outer / inner)
    for g in groups:
        inside = [h for h in groups if h is not g and set(g["libraries"]) < set(h["libraries"])]
        nest[id(g)] = CX["bracket_inner"] if inside else CX["bracket_outer"]
    lib_row = {p.accession: i for i, (k, p) in enumerate(rows) if k == "library"}
    texts = []
    # brackets: from the bracket label row down to the last library of the group
    for i, (k, p) in enumerate(rows):
        if k == "asm":
            x = nest[id(p)]
            last = lib_row[p["libraries"][-1]]
            y_top, y_bot = y_of(i) - 1.0, y_of(last) + 1.0
            ax.plot([x + 0.9, x, x, x + 0.9], [y_top, y_top, y_bot, y_bot], color=INK, linewidth=fs.LW_AXIS,
                    solid_joinstyle="miter")
            texts.append(ax.text(x + 1.3, y_of(i), asm_text(p), ha="left", va="center"))
        elif k == "study":
            j = i + 1
            while j < n and rows[j][0] == "stage":
                j += 1
            y_top, y_bot = y_of(i) - 1.0, y_of(j - 1) + 1.0
            x = CX["bracket_outer"]
            ax.plot([x + 0.9, x, x, x + 0.9], [y_top, y_top, y_bot, y_bot], color=INK, linewidth=fs.LW_AXIS,
                    solid_joinstyle="miter")
            texts.append(ax.text(x + 1.3, y_of(i), p.study_label, ha="left", va="center"))
    for i, (k, p) in enumerate(rows):
        y = y_of(i)
        if k == "genotype":
            texts.append(ax.text(CX["geno"], y, p, ha="left", va="center"))
        elif k == "library":
            ax.plot([CX["marker"]], [y], zorder=4, **S.library_style(p.accession, filled=True))
            texts.append(ax.text(CX["label"], y, p.platform, ha="left", va="center"))
            # n200 guide from the value column to the last dot column (STYLE_GUIDE 5.7 exception for dot rows)
            ax.plot([CX["value"] + 1.2, CX["variant"] + 2.0], [y, y], color=N200, linewidth=fs.LW_HAIR, zorder=1)
            if p.used_for_depth:
                fs.dots(ax, [CX["used"]], [y], colour=INK)
            if p.variant_read_counts:
                fs.dots(ax, [CX["variant"]], [y], colour=INK)
            if p.kind == "genomic" and p.used_for_depth:
                w = p.single_copy_depth * scale
                ax.add_patch(Rectangle((CX["bar0"], y - 0.8), w, 1.6, facecolor=S.LIBRARY[p.accession].colour,
                                       edgecolor="none", linewidth=0, zorder=2))
                ax.plot([CX["bar0"], CX["bar0"]], [y - 1.2, y + 1.2], color=INK, linewidth=fs.LW_AXIS, zorder=3)
            texts.append(ax.text(CX["value"], y, p.depth_printed, ha="right", va="center",
                                 color=INK if p.kind == "genomic" else N700))
        elif k == "rna_head":
            texts.append(ax.text(0.0, y, p, ha="left", va="center", fontweight="bold"))
            ax.add_patch(Rectangle((CX["squares"] - 14.0, y - CX["square"] / 2), CX["square"], CX["square"],
                                   facecolor=INK, edgecolor="none", linewidth=0))
            texts.append(ax.text(CX["squares"] - 14.0 + CX["square"] + 1.0, y, "one library", ha="left", va="center"))
        elif k == "stage":
            lab = p.stage_label + (f"; {p.stage_note.split('; ')[-1]}" if p.stage_note and p.stage_group == "egg"
                                   else "")
            texts.append(ax.text(CX["geno"], y, lab, ha="left", va="center"))
            for j in range(int(p.n_runs)):
                ax.add_patch(Rectangle((CX["squares"] + j * CX["square_pitch"], y - CX["square"] / 2), CX["square"],
                                       CX["square"], facecolor=INK, edgecolor="none", linewidth=0))
    # heads: block head, bar column title (ink, above the column, right-aligned on the values), two dot columns
    y_head = HEAD_MM - 1.0
    texts.append(ax.text(0.0, y_head + 0.4, "Genomic libraries", ha="left", va="bottom", fontweight="bold"))
    texts.append(ax.text(CX["value"], y_head, "single-copy\ndepth", ha="right", va="bottom",
                         linespacing=1.05))
    texts.append(ax.text(CX["used"], y_head, "used for\ndepth", ha="center", va="bottom", linespacing=1.05))
    texts.append(ax.text(CX["variant"], y_head, "variant\nsites", ha="center", va="bottom",
                         linespacing=1.05))
    # names of rows, brackets and columns are category labels (DECLUTTER rule 3: not counted); the column heads
    for t in texts:
        if t.get_fontweight() != "bold" and t.get_text() != "one library":
            t._fs_category = True
    return ax, rows


# ================================================================================================== main
def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    acc = figio.load("public_data_accessions", dtype=str, keep_default_na=False)
    proteomes = figio.load("proteome_summary")
    outg = figio.load("outgroup_manifest")
    absence = figio.load("absence_statement")
    syn = figio.load("synteny_groups")
    pos_abs = figio.load("positional_absence_summary")
    kqc = figio.load("xsp_kmer_qc")
    thyd = figio.load("thyd_kmer_qc")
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
    layers, outside, not_used_short = species_layers(acc, proteomes, outg, absence, syn, pos_abs, kqc, thyd, pacbio,
                                                     xrq, rna)
    lib, st, totals = material(acc, rna, runs, prov, base, var, pvs)
    groups = assembly_groups(lib)
    tsol_b = layers[layers.species_key == "tsol"].set_index("layer")
    check(int(tsol_b.loc["short_reads", "n_runs"]) == totals["n_genomic_libraries"], "T. solium genomic runs B vs C")
    check(int(tsol_b.loc["rnaseq", "n_runs"]) == totals["n_rnaseq_runs"], "T. solium RNA-seq runs B vs C")
    for m in table1_checks(lib, st, groups):
        print(f"{FIG_ID} B: {m}", file=sys.stderr)
    if outside:
        print(f"{FIG_ID} A: published records of organisms outside the species set (not rows): {outside}", file=sys.stderr)
    if len(not_used_short):
        print(f"{FIG_ID} A: cross-species runs in the accession table not used by the read module: "
              + ", ".join(f"{r.accession} ({r.organism})" for r in not_used_short.itertuples()), file=sys.stderr)

    global H_MM
    n_c = len(c_rows(lib, st, groups))
    need = max(Y0 + n_c * ROW_MM, Y0 + len(S.SPECIES_ORDER) * ROW_MM + 0.6 + 4.6 + 1.0 + 3 * ROW_MM) + 2.0
    H_MM = float(5 * int(np.ceil(need / 5.0)))
    fig, _ = fs.figure(fs.W2, int(H_MM), rows=0)
    fig.set_layout_engine("none")
    # A (letter frame over the head area; the cell axes is part of that panel)
    ax_bh = mm_axes(fig, 1.3, ROW2_TOP, C_LEFT - GUTTER_MM, Y0)
    ax_bh.axis("off")
    ax_b, _heads = draw_matrix(fig, layers)
    fs.subpanel(ax_b, of=ax_bh)
    key_b(fig, layers)
    # B
    ax_c, crow = draw_material(fig, lib, st, groups)

    # plotted data (every printed number is here)
    asm_rows = pd.DataFrame([dict(panel="B", block="assembly brackets", label=asm_text(g),
                                  assemblies=";".join(S.ASSEMBLY[t].label for t in g["assemblies"]),
                                  libraries=";".join(g["libraries"])) for g in groups])
    tot = pd.DataFrame([dict(panel="B", block="totals", item=k, value=v) for k, v in totals.items()])
    plotted = pd.concat([layers.rename(columns={"n_runs": "runs"}).assign(panel="A"),
                         lib.rename(columns={"single_copy_depth": "depth"}).assign(panel="B"), asm_rows,
                         st.rename(columns={"n_runs": "runs"}).assign(panel="B"), tot], ignore_index=True)
    fs.panel_letters([ax_bh, ax_c])
    fs.save(fig, FIG_ID, data=plotted, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG_ID)


if __name__ == "__main__":
    figio.main_guard(main, FIG_ID)
