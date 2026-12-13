#!/usr/bin/env python3
"""Exercises every figstyle primitive that demo_sample2.py / demo_sample3.py do not, through the public API only.
ALL VALUES ARE SYNTHETIC; names only show the typographic rules. One categorical scale per figure (STYLE_GUIDE 4.8.1):

    FigS904  FAMILY    dot plot, array / synteny rows with a 'no candidate' interval, gene structures with splice
                       arcs (two libraries, a 0-read junction) and a rival open model, strip plot with n, FAMILY key
                       (12 levels, mixed split swatch, divergent tint)
    FigS905  FAMILY    study-design flow diagram
    FigS906  FAMILY    species x family matrix (all 28 species as rows, printed counts, group brackets, not-assessed
                       cells)
    FigS907  GENOTYPE  locus tracks with junction arcs below the axis and allele-fraction lollipops (0/n open),
                       k-mer spectrum rows, depth versus k-mer dumbbell (METHOD), binomial rows; GENOTYPE key
    FigS908  none      nested bars, ranked dots, step histogram with an overflow bin, 2-D density with highlighted
                       points, axis break, zero position on a log axis, heat map with zero / not detected / not
                       assessed cells
    FigS909  none      keys of every remaining scale (EVIDENCE, EGG_EVIDENCE, MODEL_EVIDENCE, GROUP, STAGE,
                       STAGE_CALL, JUNCTION, READ_TYPE, METHOD, CELL)
    FigS910  FAMILY    expression blocks of three species (equal cells, stage heads with n = k, excluded run hatched)

    python demo_misc.py [--draft]     -> tests/out/FigS904.* ... FigS909.*
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np            # noqa: E402
import pandas as pd           # noqa: E402

import figstyle as fs         # noqa: E402

OUT = HERE / "out"


def frame(panel, rows):
    return pd.DataFrame([dict(panel=panel, **r) for r in rows])


# ======================================================================================================== FigS904
def s904_dotplot(ax):
    matches = [(0, 0, 1650, 1580, False), (1700, 1650, 3050, 2950, False), (3100, 3050, 5360, 5100, False),
               (4200, 900, 4800, 300, True)]
    fs.dot_plot(ax, matches, x_label=fs.species("tsol", bold=True) + " unit (kb)", y_label=fs.species("tmul") + " unit (kb)",
                x_features=[(1840, 3000, "18k"), (0, 600, "flank")], y_features=[(1780, 2900, "18k")],
                x_len_bp=5360, y_len_bp=5100)
    return frame("dotplot", [dict(x0_bp=a, y0_bp=b, x1_bp=c, y1_bp=d, reverse=e) for a, b, c, d, e in matches])


def s904_array(ax):
    rows = [fs.ArrayRow("tsol", "contig_01408", 0, 700000, anchors=(40000, 260000, 610000),
                        loci=((150000, 172000, "18k"), (300000, 318000, "16k"), (380000, 392000, "mixed")),
                        other_genes=((80000, 100000), (450000, 470000))),
            fs.ArrayRow("tmul", "chromosome 3", 1000000, 1720000, reversed=True, anchors=(1050000, 1270000, 1600000),
                        loci=((1400000, 1424000, "18k"), (1460000, 1474000, "divergent_18k")),
                        other_genes=((1120000, 1150000),)),
            fs.ArrayRow("egra", "chromosome 5", 20000, 700000, anchors=(60000, 210000, 650000),
                        loci=((300000, 318000, "eg95"),)),
            fs.ArrayRow("hmic", "scaffold 2", 0, 690000, anchors=(30000, 660000), loci=())]
    links = [(0, 40000, 1, 1600000), (0, 260000, 1, 1270000), (0, 610000, 1, 1050000), (1, 1600000, 2, 60000),
             (1, 1270000, 2, 210000), (1, 1050000, 2, 650000), (2, 60000, 3, 30000), (2, 650000, 3, 660000)]
    interval = (3, 48000, 652000)
    fs.array_plot(ax, rows, links, scale_bar_bp=100000,
                  interval=(*interval, "no candidate in " + fs.text.kb(interval[2] - interval[1], 0)))
    return frame("array", [dict(row=r.species, start_bp=r.start_bp, end_bp=r.end_bp) for r in rows] +
                 [dict(row="interval", start_bp=interval[1], end_bp=interval[2],
                       length_bp=interval[2] - interval[1])])


def s904_structures(ax):
    curated = fs.GeneModel("TSOL16", "16k", "+", ((1000, 1120), (1400, 1700), (2100, 2190)), cds=(1030, 2160))
    rival = fs.GeneModel("TsM_000390400", "16k", "+", ((1000, 1120), (1400, 1950)), cds=(1030, 1900))
    gs = fs.GeneStructure(ax, 900, 2350)
    gs.model(curated, 1.0, style="supported", row_label="curated", evidence="RNA_supported")
    gs.model(rival, 0.0, style="rival", row_label="WBPS19")
    lib1 = [(1120, 1400, 1165), (1700, 2100, 3114)]
    lib2 = [(1120, 1400, 412), (1700, 2100, 0)]
    gs.splice_arcs(lib1, 1.0, side="above", library_label="egg library 1")
    gs.splice_arcs(lib2, 1.0, side="below", library_label="egg library 2")
    ax.set_ylim(-0.5, 2.1)
    return frame("splice_arcs", [dict(library=lib, donor_bp=d, acceptor_bp=a, unique_spliced_fragments=n)
                                 for lib, js in (("egg library 1", lib1), ("egg library 2", lib2)) for d, a, n in js])


def s904_strip(ax, rng):
    groups = [("OAF,\nheld out", "oaf", 0.13, 26), ("generic\nFnIII", "generic", -0.15, 22),
              ("oncA-like\ngroup", "onca", -0.11, 24), ("mixed", "mixed", 0.02, 6), ("undecided", "undecided", -0.01, 5)]
    fs.zero_line(ax)
    fs.ref_line(ax, 0.078, "upper\nthreshold")
    fs.ref_line(ax, -0.073, "lower\nthreshold")
    rows = []
    for i, (lab, fam, mu, n) in enumerate(groups):
        v = np.round(rng.normal(mu, 0.026, n), 3)
        fs.strip(ax, i, v, colour=fam)
        rows += [dict(group=fam, tm_score_difference=x) for x in v]
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, len(groups) - 0.5)
    ax.set_ylim(-0.27, 0.27)
    ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    ax.set_ylabel("TM-score difference\n(OAF − generic references)")
    return frame("strip", rows)


def fig_s904():
    fs.use()
    rng = fs.RNG()
    fig, _ = fs.figure(fs.W2, 200, rows=0)
    top, mid, bot = fs.subfigures(fig, 3, 1, height_ratios=[1.15, 0.85, 1.1])
    a, b = top.subplots(1, 2, width_ratios=[1, 1.6])
    d1 = s904_dotplot(a)
    d2 = s904_array(b)
    c = mid.subplots()
    d3 = s904_structures(c)
    d = bot.subplots()
    d4 = s904_strip(d, rng)
    # the key shows exactly the classes drawn (one entry per colour: 45W/Tso31 type, EG95/oncB type)
    fs.key(bot, "FAMILY", present=["18k", "16k", "eg95", "oaf", "mixed", "onca", "generic", "undecided",
                                   "divergent_18k"], ncol=5, extra=[fs.reversed_handle()])
    fs.synthetic_note(fig)
    fs.panel_letters([a, b, c, d])
    return fig, pd.concat([d1, d2, d3, d4], ignore_index=True)


# ======================================================================================================== FigS905
def fig_s905():
    fs.use()
    fig, axes = fs.figure(fs.W2, 85)
    ax = axes[0]
    n_sets = 15
    fs.declare_number(n_sets, source="synthetic: number of gene sets in the design sketch")
    lo, hi = 4, 5
    fs.declare_number(lo, source="synthetic: lower end of the unit range in the design sketch")
    fs.declare_number(hi, source="synthetic: upper end of the unit range in the design sketch")
    boxes = [fs.Box("gs", 0, 0, ("Gene sets of", f"{n_sets} species"), "source"),
             fs.Box("rna", 0, 1, ("RNA-seq of four stages",), "source"),
             fs.Box("reads", 0, 2, ("Genomic libraries of", "three genotypes"), "source"),
             fs.Box("rule", 1, 0, ("Rule-based family", "assignment"), "analysis", colour="oaf"),
             fs.Box("expr", 1, 1, ("Stage expression",), "analysis"),
             fs.Box("depth", 1, 2, ("Depth relative to", "single-copy depth"), "analysis"),
             fs.Box("c1", 2, 0, ("Found only in taeniid", "gene sets"), "claim"),
             fs.Box("c2", 2, 1, ("Transcribed in eggs",), "claim"),
             fs.Box("c3", 2, 2, (fs.rng_text(lo, hi) + " complete units per", "haploid genome"), "claim")]
    arrows = [("gs", "rule"), ("rna", "expr"), ("reads", "depth"), ("rule", "c1"), ("expr", "c2"), ("depth", "c3"),
              ("rule", "expr")]
    fs.flow(ax, boxes, arrows)
    fs.synthetic_note(fig)
    return fig, frame("flow", [dict(box=b.key, column=b.column, row=b.row, n_gene_sets=n_sets) for b in boxes])


# ======================================================================================================== FigS906
def s906_matrix(sf, rng):
    cols = ["18k", "16k", "45w", "tso31", "eg95", "oncb", "oaf", "onca", "generic"]
    rows = {}
    for sp in fs.SPECIES_ORDER:
        g = fs.SPECIES[sp].group
        if sp in ("tovi", "thyd", "tpis"):                  # published sequences / genome search only: not assessed
            rows[sp] = [np.nan] * len(cols)
            continue
        if g in ("taenia", "taeniidae_other"):
            v = rng.integers(0, 30, len(cols))
            if g == "taenia":
                v[[4, 5]] = 0
            else:
                v[[0, 1]] = rng.integers(0, 3, 2)
        else:
            v = np.zeros(len(cols), int)
            v[-1] = rng.integers(5, 60)
            v[-2] = rng.integers(0, 3) if g == "cestode_other" else 0
        rows[sp] = list(v)
    counts = pd.DataFrame(rows, index=cols).T
    res = fs.species_matrix(sf, counts, species_as="rows", vmax=60, cb_ticks=[0, 20, 40, 60],
                            labels={"oaf": "OAF, unnamed", "generic": "generic FnIII"}, cell_mm=(7.0, 3.6),
                            note="Annotated gene models per gene set; 0 = not detected")
    long = counts.reset_index(names="species").melt(id_vars="species", var_name="family", value_name="n")
    return res["matrix"], frame("matrix", long.to_dict("records"))


def s906_expression(sf, rng):
    genes = {"tmul": ["Tm18", "Tm16", "TmJ_000412"], "emul": ["EM95", "EmuJ_000851", "EmuJ_000302"],
             "egra": ["EG95", "EgrG_000763"]}
    fam = {"Tm18": "18k", "Tm16": "16k", "TmJ_000412": "onca", "EM95": "eg95", "EmuJ_000851": "oaf",
           "EmuJ_000302": "generic", "EG95": "eg95", "EgrG_000763": "onca"}
    blocks, nlib, rows = {}, {}, []
    for sp, gl in genes.items():
        stages = [st.value for st in fs.semantics.stages(sp)]
        if sp == "tmul":
            stages = stages[:4]
        V = np.round(rng.uniform(0, 9, (len(gl), len(stages))), 1)
        if sp == "emul":
            V[:, stages.index("metacestode_4wk_in_vivo")] = np.nan        # excluded run -> hatch
        blocks[sp] = pd.DataFrame(V, index=gl, columns=stages)
        for st in stages:
            nlib[(sp, st)] = 0 if (sp == "emul" and st == "metacestode_4wk_in_vivo") else (2 if sp == "emul" and
                                                                                          st == stages[0] else 1)
            for g, v in zip(gl, blocks[sp][st]):
                rows.append(dict(species=sp, gene=g, stage=st, log2_tpm_plus_1=v, n_libraries=nlib[(sp, st)]))
    out = fs.expression_blocks(sf, blocks, row_family=fam, row_names={g: g for g in fam}, n_libraries=nlib, vmax=10,
                               cb_ticks=[0, 5, 10])
    return out[list(genes)[0]], frame("expression", rows)


def fig_s906():
    fs.use()
    rng = fs.RNG()
    fig, _ = fs.figure(fs.W2, 195, rows=0)
    a, d1 = s906_matrix(fig, rng)
    fs.synthetic_note(fig)
    fs.panel_letters([a])
    return fig, d1


def fig_s910():
    fs.use()
    rng = fs.RNG()
    fig, _ = fs.figure(fs.W2, 80, rows=0)
    a, d1 = s906_expression(fig, rng)
    fs.synthetic_note(fig)
    fs.panel_letters([a])
    return fig, d1


# ======================================================================================================== FigS907
def s907_locus(sf, rng):
    loc = fs.LocusFigure(sf, 0, 30000)
    x = np.arange(0, 30000, 250) + 125
    rows = []
    for acc, cn in (("SRR524725", 4.6), ("SRR646564", 4.2)):
        unit = (x >= 8000) & (x < 18720)
        dep = np.round(np.where(unit, cn, 1.0) * np.exp(rng.normal(0, 0.1, x.size)), 2)
        loc.depth(acc, x, dep, window_bp=250)
        rows += [dict(panel="depth", library=acc, position_bp=int(p), depth_ratio=v) for p, v in zip(x, dep)]
    loc.genes([fs.GeneModel("TSOL18", "18k", "+", ((9840, 11000),))], colour_by_family=False)
    pairs = [(18720, 8000, 37, "head_to_tail"), (2500, 8000, 21, "unit_to_flank"), (18720, 26000, 14, "inverted"),
             (29200, None, 6, "other_contig")]
    loc.junctions(pairs, heading="Reads across\nthe junction")
    sites = [fs.VariantSite(10500, "H69Y", {"SRR522869": (21, 86), "SRR524725": (34, 131), "SRR646564": (38, 152),
                                            "SRR650708": (19, 90), "SRR644531": (0, 13)}),
             fs.VariantSite(22000, "T37M", {"SRR522869": (40, 80), "SRR524725": (0, 60), "SRR646564": (12, 70),
                                            "SRR650708": (10, 52), "SRR644531": (6, 11)})]
    loc.lollipops(sites)
    axes = loc.finish()
    rows += [dict(panel="junctions", from_bp=a, to_bp=b, reads=n, kind=k) for a, b, n, k in pairs]
    rows += [dict(panel="lollipops", site=s.label, library=a, k=k, n=n) for s in sites for a, (k, n) in s.counts.items()]
    return axes[0], pd.DataFrame(rows)


def s907_kmers(sf, rng):
    spectra, units, single = {}, {}, {}
    for acc, sc in (("SRR524725", 38.0), ("SRR646564", 52.0)):
        m = np.arange(1, 300)
        cnt = 40e6 * np.exp(-0.5 * ((m - sc) / (0.22 * sc)) ** 2) + 400e6 * np.exp(-m / 2.5) + \
            6e6 * np.exp(-0.5 * ((m - 2 * sc) / (0.3 * sc)) ** 2)
        spectra[acc] = (m, np.round(cnt))
        units[acc] = np.round(rng.normal(4.5 * sc, 0.12 * sc, 60))
        single[acc] = sc
    axes = fs.kmer_rows(sf, spectra, units, single)
    for ax_ in axes:
        fs.compact(ax_, reason="demo: k-mer rows in a 65-mm column beside the locus panel")
    rows = [dict(panel="kmer", library=a, multiplicity=int(mm), distinct_kmers=int(c))
            for a, (m, cnt) in spectra.items() for mm, c in zip(m, cnt)]
    rows += [dict(panel="kmer_unit", library=a, multiplicity=float(v)) for a, u in units.items() for v in u]
    return axes[0], pd.DataFrame(rows)


def s907_dumbbell(ax):
    loci = ["TSOL18", "TSOL16", "Tso31"]
    depth, kmer = [4.6, 4.1, 1.05], [4.3, 3.9, 1.2]
    fs.dumbbell(ax, range(len(loci)), depth, kmer, labels=("read depth", "k-mers"))
    ax.set_yticks(range(len(loci)))
    fs.set_tick_labels(ax.yaxis, loci, kind="gene")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(loci) - 0.5, -0.5)
    ax.set_xlim(0, 6)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_xlabel("Copies per haploid genome")
    return pd.DataFrame([dict(panel="method", locus=l, read_depth=d, kmers=k) for l, d, k in zip(loci, depth, kmer)])


def s907_binomial(ax):
    rows = [("SRR524725", 34, 131), ("SRR522869", 21, 86), ("SRR644531", 0, 13)]
    for i, (acc, k, n) in enumerate(rows):
        fs.binomial_row(ax, i, k, n, accession=acc, scale=100)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([fs.library_label(r[0], two_lines=True) for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(0, 60)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Reads with Y69 (%)")
    ax.spines["left"].set_visible(False)
    return pd.DataFrame([dict(panel="binomial", library=a, k=k, n=n) for a, k, n in rows])


def fig_s907():
    fs.use()
    rng = fs.RNG()
    fig, _ = fs.figure(fs.W2, 200, rows=0)
    top, bot = fs.subfigures(fig, 2, 1, height_ratios=[1.35, 1])
    left, right = fs.subfigures(top, 1, 2, width_ratios=[1.15, 1])
    a, d1 = s907_locus(left, rng)
    b, d2 = s907_kmers(right, rng)
    c, d = bot.subplots(1, 2, width_ratios=[1, 1.3])
    d3 = s907_dumbbell(c)
    d4 = s907_binomial(d)
    fs.compact(c, reason="demo: dumbbell beside the binomial rows")
    drawn = ["SRR522869", "SRR524725", "SRR646564", "SRR650708", "SRR644531"]
    fs.key(bot, "GENOTYPE", present=drawn, where="lower center", ncol=3,
           extra=fs.key_handles("METHOD") + fs.key_handles("JUNCTION"))
    fs.synthetic_note(fig)
    fs.panel_letters([a, b, c, d])
    return fig, pd.concat([d1, d2, d3, d4], ignore_index=True)


# ======================================================================================================== FigS908
def fig_s908():
    fs.use()
    rng = fs.RNG()
    fig, axes = fs.figure(fs.W2, 200, rows=3, cols=3, independent_rows=True)
    (a, b, c), (d, e, f), (g, h, i) = axes
    out = []
    # A nested bars (strict within permissive)
    labs = ["OAF", "oncA-like group", "generic FnIII"]
    outer, inner = [74, 15, 30], [52, 11, 9]
    fs.nested_bars(a, labs, outer, inner)
    a.set_xlabel("Annotated gene models")
    out.append(frame("nested", [dict(group=l, permissive=o, strict=n) for l, o, n in zip(labs, outer, inner)]))
    # B ranked dots
    names = [f"TsM_0003{k:02d}00" for k in range(20)]
    vals = np.round(rng.gamma(2, 20, 20), 1)
    fs.ranked_dots(b, names, vals, max_rows=8, open_mask=vals < 20)
    b.set_xlabel("Unique spliced fragments")
    out.append(frame("ranked", [dict(gene=n_, fragments=v) for n_, v in zip(names, vals)]))
    # C step histogram with an overflow bin
    v = np.round(rng.gamma(3, 6, 400), 1)
    fs.declare_number(40, source="overflow bin threshold of the histogram")
    fs.step_hist(c, v, np.arange(0, 41, 4), overflow=40)
    c.set_xlabel("Exon length (aa)")
    c.set_ylabel("Gene models")
    out.append(frame("histogram", [dict(value=x) for x in v]))
    # D 2-D density with highlighted points
    x, y = rng.normal(0, 1, 6000), rng.normal(0, 1, 6000)
    pc = fs.density(d, x, y)
    hx, hy = np.round(rng.normal(1.5, 0.4, 12), 2), np.round(rng.normal(1.5, 0.4, 12), 2)
    fs.dots(d, hx, hy, colour=fs.colour("evidence.ev4"))
    d.set_xlabel("Egg exon coverage (z)")
    d.set_ylabel("Cyst exon coverage (z)")
    fs.colourbar(d.get_figure(), d, cmap=pc.get_cmap(), norm=pc.norm, label="Genes per bin", ticks=[1, 10, 100],
                 length_mm=20)
    out.append(frame("density", [dict(x=a_, y=b_) for a_, b_ in zip(np.round(x, 3), np.round(y, 3))] +
                     [dict(hx=a_, hy=b_) for a_, b_ in zip(hx, hy)]))
    # E axis break: truncated linear axis
    vals_e = [118.0, 121.5, 124.0, 119.0]
    fs.dots(e, range(4), vals_e)
    e.set_ylim(110, 130)
    e.set_yticks([110, 120, 130])
    fs.axis_break(e, 111.5, axis="y")
    e.set_xticks(range(4))
    e.set_xticklabels(["egg", "cyst", "scolex", "wall"])
    e.tick_params(axis="x", length=0)
    e.set_xlim(-0.5, 3.5)
    e.set_ylabel("Exon length (aa)")
    out.append(frame("axis_break", [dict(sample=k, length=v_) for k, v_ in enumerate(vals_e)]))
    # F zero position on a log axis
    counts = [0, 3, 12, 140, 0, 1200]
    pos = np.arange(len(counts))
    f.set_xscale("log")
    f.set_xlim(1, 2000)
    z = fs.zero_position(f, axis="x", ticks=[1, 10, 100, 1000])
    xs = [c_ if c_ > 0 else z for c_ in counts]
    fs.dots(f, xs, pos, filled=True)
    f.set_yticks(pos)
    f.set_yticklabels([f"gene {k}" for k in "ABCDEF"])
    f.tick_params(axis="y", length=0)
    f.set_ylim(len(counts) - 0.5, -0.5)
    f.set_xlabel("Unique spliced fragments")
    out.append(frame("zero_log", [dict(gene=k, fragments=c_) for k, c_ in zip("ABCDEF", counts)]))
    # G-I heat map with zero, not detected and not assessed
    H = np.array([[3.1, 0.0, 1.2, np.nan], [2.2, 4.2, 0.0, 0.3], [0.0, 4.8, 1.5, np.nan]])
    nd = np.array([[False, False, False, False], [False, False, True, False], [True, False, False, False]])
    gs = g.get_subplotspec().get_gridspec()
    for ax_ in (h, i):
        ax_.remove()
    g.set_subplotspec(gs[0, 0:2])
    norm = fs.seq_norm(0, 5)
    fs.heatmap(g, H, norm=norm, fmt="{:.1f}", not_detected=nd, row_labels=["tsol", "tsag", "tmul"],
               col_labels=["egg", "oncosphere", "metacestode", "adult"], row_kind="species", cell_mm=(12, 5))
    fs.colourbar(g.get_figure(), g, cmap="seq_blue", norm=norm, label="log2(TPM + 1)", ticks=[0, 1, 2, 3, 4, 5],
                 length_mm=15)
    fs.legend(g.get_figure(), fs.cell_handles(), where="right center")
    out.append(frame("heatmap", [dict(species=s_, stage=st, value=H[r, c_], not_detected=bool(nd[r, c_]))
                                 for r, s_ in enumerate(["tsol", "tsag", "tmul"])
                                 for c_, st in enumerate(["egg", "oncosphere", "metacestode", "adult"])]))
    fs.synthetic_note(fig)
    fs.panel_letters([a, b, c, d, e, f, g])
    return fig, pd.concat(out, ignore_index=True)


# ======================================================================================================== FigS909
def fig_s909():
    """every remaining key; each entry's mark is drawn once in a strip above its key (a key shows only marks that
    occur in the figure: lint 8 key-handles)"""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    fs.use()
    fig, _ = fs.figure(fs.W2, 150, rows=0)
    rows = fs.subfigures(fig, 3, 1, height_ratios=[1.0, 1.15, 0.8])
    layout = [([("EVIDENCE", "Evidence ramp"), ("EGG_EVIDENCE", "Egg RNA evidence class"),
                ("MODEL_EVIDENCE", "Gene-model evidence class")], [1, 1.15, 1.15]),
              ([("GROUP", "Species group"), ("STAGE", "Stage"), ("STAGE_CALL", "Stage call")], [1.1, 0.6, 1.3]),
              ([("JUNCTION", "Junction class"), ("READ_TYPE", "Read type at a site"), ("METHOD", "Method")],
               [1, 1.1, 0.6])]
    done = []
    for row_sf, (scales, ratios) in zip(rows, layout):
        cells = fs.subfigures(row_sf, 1, len(scales), width_ratios=ratios)
        for sf, (sc, title) in zip(cells, scales):
            ax = sf.subplots()
            ax.set_axis_off()
            hs = fs.key_handles(sc)
            for k, h in enumerate(hs):
                if isinstance(h, Line2D):
                    if h.get_marker() not in (None, "None", "none", ""):
                        ax.plot([k], [0], linestyle="none", marker=h.get_marker(), markersize=h.get_markersize(),
                                markerfacecolor=h.get_markerfacecolor(), markeredgecolor=h.get_markeredgecolor(),
                                markeredgewidth=h.get_markeredgewidth())
                    else:
                        ax.plot([k - 0.3, k + 0.3], [0, 0], color=h.get_color(), linewidth=h.get_linewidth(),
                                linestyle=h.get_linestyle())
                elif isinstance(h, Rectangle):
                    r = Rectangle((k - 0.3, -0.3), 0.6, 0.6)
                    r.update_from(h)
                    ax.add_patch(r)
            ax.set_xlim(-0.6, len(hs) - 0.4)
            ax.set_ylim(-0.5, 0.5)
            fs.key(sf, sc, where="lower center", title=title)
            done.append((sc, title))
    fs.synthetic_note(fig)
    return fig, pd.DataFrame([dict(scale=s_, title=t_) for s_, t_ in done])


FIGURES = {"FigS904": (fig_s904, "FAMILY"), "FigS905": (fig_s905, "FAMILY"), "FigS906": (fig_s906, "FAMILY"),
           "FigS907": (fig_s907, "GENOTYPE"), "FigS908": (fig_s908, None), "FigS909": (fig_s909, None),
           "FigS910": (fig_s910, "FAMILY")}


def main(strict=True, only=None):
    OUT.mkdir(exist_ok=True)
    paths = {}
    for fid, (fn, scale) in FIGURES.items():
        if only and fid not in only:
            continue
        fig, df = fn()
        paths[fid] = fs.save(fig, fid, data=df, outdir=OUT, colour_scale=scale, strict=strict, inputs=[])
    return paths


if __name__ == "__main__":
    only = [a for a in sys.argv[1:] if a.startswith("Fig")]
    main(strict="--draft" not in sys.argv, only=only or None)
