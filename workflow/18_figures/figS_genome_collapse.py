#!/usr/bin/env python3
"""`s_genome_collapse` - the general collapse of the reference assembly and the genome size (W2, GENOTYPE scale).

Old Fig S10 D, E and the 21-mer spectra (A-072, A-074, S-005, S-052, ruling 13; brief redesign/WP-5.md).
  A  window depth relative to single-copy depth (genome-wide 1-kb windows, GC-corrected, all alignments): one row per
     interpretable library (never overlaid; A-072), n300 filled step with an ink outline, shared axes, library at the
     right; the last histogram bin (all windows from 4.98 on; the read team's bin '>= 5') as a separate bar after a
     marked break, labelled '>= 5'; the collapse threshold; the collapsed share of the assembly per library printed in
     its row (collapsed_summary). The range sentence (four libraries other than GA IIx; GA IIx on its own, S-052) is in
     the legend, from the plotted data.
  B  21-mer spectra (STYLE_GUIDE 7.7) of the three Illumina libraries: the complete Peruvian genotype 1 paired-end
     run, GA IIx and the mate-pair subsample; one row each, n300 filled step with an ink outline, distinct 21-mers in
     millions against the multiplicity relative to each library's single-copy peak (so the copy multiples line up
     between rows; deviation from 7.7, which plots raw multiplicity); reference lines at 1, 2, 4 and 5 times the peak;
     error k-mers cut by the y limit with a break. Why the GA IIx and mate-pair fits are not used is printed in their
     row labels (team_reads_locus.md section 8). Under the spectra, the genome sizes of ruling 13 side by side on one
     Mb axis: 21-mer spectrum of the complete Peruvian run (model-free, two peak definitions) and its GenomeScope2 fit
     (ploidy 1 and 2), the read-depth-implied size (range of the four interpretable libraries other than GA IIx,
     median tick, GA IIx as its diamond) and the assembled size. No single size is drawn as true.
  C  collapsed sequence by annotation class (exclusive classes of r2_collapsed_composition): share of the collapsed
     sequence and share of the class at or above 1.5 times single-copy depth; per row the range of the four libraries
     other than GA IIx, their median tick and the GA IIx diamond (A-074); x from -2 % so nothing sits on the axis line.
Targets: genome-wide windows and whole-read k-mers; not the TSOL18 unit.
# HANDOVER: genome-size keys - the sizes are read from the read team's tables (kmer_spectrum_summary, genomescope_fits,
#   collapsed_summary) and asserted equal to its key numbers r2read_headline_genome_size_kmer_Mb,
#   r2read_headline_genome_size_genomescope2_Mb, r2read_depth_implied_genome_five and r2read_assembly_size_Mb (status
#   'range' / 'ok'; figstyle.numbers prints only 'ok') and to the table t_copy_number part C; switch to the integration
#   lead's canonical keys when FIGURE_INPUTS_HANDOVER.md names them.
# HANDOVER: collapsed-share keys - per-library collapsed shares from collapsed_summary (frac_assembly_ge1.5), asserted
#   equal to the key r2read_frac_assembly_ge1_5_five (range of the five) and to t_copy_number part B ('Assembly' row).
Inputs: window_ratio_hist, collapsed_summary, collapsed_by_class, kmer_spectrum_histo, kmer_spectrum_summary,
genomescope_fits, key_numbers_r2_reads.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "s_genome_collapse"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_genome_collapse"
S = fs.semantics
NM = fs.names
FIVE = list(S.FIVE_INTERPRETABLE)
THREE = list(S.THREE_ILLUMINA)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
FOUR = [a for a in FIVE if a != GAIIX]
PE = next(a for a in THREE if S.LIBRARY[a].genotype == "peru_1" and S.LIBRARY[a].marker == "o")
MP = next(a for a in THREE if S.LIBRARY[a].genotype == "peru_1" and S.LIBRARY[a].marker == "s")
THRESHOLD = 1.5
OVERFLOW = 5.0                        # the read team's last bin holds every window from its lower edge on
HIST_YMIN, HIST_YMAX = 3.0, 30000.0
SPEC_XMAX = 5.6
SHARE_X = 4.15                         # x of the collapsed-share column in panel A
COPIES = (1, 2, 4, 5)
MEDIAN_KW = dict(linestyle="none", marker="|", markersize=4.3, markeredgewidth=fs.LW_EMPH, color=fs.INK)
CLASS_LABEL = {"unannotated": "unannotated", "softmasked_repeat": "soft-masked repeat",
               "genes_OG_2_9": "genes, orthogroups of 2–9", "genes_OG_1": "genes, one-gene orthogroups",
               "genes_OG_ge10": "genes, orthogroups ≥ 10", "genes_no_OG": "genes without orthogroup",
               "OAF_loci": "OAF loci", "oncA_like_loci": "oncA-like loci", "TE_Pfam_genes": "TE-domain genes",
               "mito_like_NUMT": "mitochondrion-like", "rDNA_rRNA_like": "rDNA-like"}


# ================================================================================================ data
def _key_raw(keys: pd.DataFrame, name: str) -> list[float]:
    r = keys[keys.name == name]
    if len(r) != 1:
        raise figio.PendingInput("key_numbers_r2_reads", f"key {name} absent")
    raw = r.iloc[0].value_raw
    txt = str(raw) if isinstance(raw, str) and raw.strip() else str(r.iloc[0].value)
    return [float(x.replace(",", "")) for x in re.findall(r"\d[\d,]*\.?\d*", txt)]


def data():
    hist = figio.load("window_ratio_hist")
    coll = figio.load("collapsed_summary")
    bycls = figio.load("collapsed_by_class")
    spec = figio.load("kmer_spectrum_histo")
    summ = figio.load("kmer_spectrum_summary")
    gsc = figio.load("genomescope_fits")
    keys = figio.load("key_numbers_r2_reads")
    out = []
    # ---- A: window-depth histograms, one row per library
    h = hist[(hist.ratio_type == "all_gc") & (hist.window_set == "all_windows") & hist.sample_id.isin(FIVE)]
    for acc in FIVE:
        s = h[h.sample_id == acc].sort_values("bin_lo")
        last = s.iloc[-1]
        if abs(float(last.bin_hi) - OVERFLOW) > 1e-9 or "includes" not in str(last.note):
            raise ValueError(f"{acc}: last histogram bin is not the overflow bin ending at {OVERFLOW}")
        out.append(pd.DataFrame(dict(panel="A", library=acc, bin_lo=s.bin_lo, bin_hi=s.bin_hi, n_windows=s.n_windows,
                                     overflow_bin=s.index == last.name)))
    cs = coll.set_index("sample_id")
    shares = pd.DataFrame(dict(panel="A_collapsed", library=FIVE,
                               share_collapsed_pct=[round(100 * float(cs.loc[a, "frac_assembly_ge1.5"]), 1) for a in FIVE],
                               Mb_collapsed=[float(cs.loc[a, "Mb_ge1.5"]) for a in FIVE],
                               in_range=[a != GAIIX for a in FIVE]))
    four = shares[shares.in_range].share_collapsed_pct
    shares["range_four_lo_pct"], shares["range_four_hi_pct"] = four.min(), four.max()
    shares["gaiix_pct"] = float(shares[shares.library == GAIIX].share_collapsed_pct.iloc[0])
    out.append(shares)
    # HANDOVER: collapsed-share keys
    k5 = _key_raw(keys, "r2read_frac_assembly_ge1_5_five")
    if abs(min(k5) - shares.share_collapsed_pct.min()) > 0.051 or abs(max(k5) - shares.share_collapsed_pct.max()) > 0.051:
        raise AssertionError(f"collapsed shares {shares.share_collapsed_pct.tolist()} vs key range {k5}")
    # ---- B: 21-mer spectra of the three Illumina libraries
    sm = summ.set_index("library")
    for acc in THREE:
        lam = float(sm.loc[acc, "peak_lambda"])
        s = spec[(spec.library == acc) & spec.bin_complete.astype(str).isin(["True", "true"])].sort_values("multiplicity")
        s = s[s.multiplicity / lam <= SPEC_XMAX + 0.2]
        out.append(pd.DataFrame(dict(panel="B_spectrum", library=acc, multiplicity=s.multiplicity,
                                     relative_multiplicity=s.multiplicity / lam, distinct_kmers=s.n_distinct,
                                     distinct_kmers_millions=s.n_distinct / 1e6, peak_lambda=lam,
                                     error_trough=float(sm.loc[acc, "error_trough"]), k=int(sm.loc[acc, "k"]))))
    out.append(pd.DataFrame([dict(panel="B_spectrum_summary", library=a, peak_lambda=float(sm.loc[a, "peak_lambda"]),
                                  error_trough=float(sm.loc[a, "error_trough"]),
                                  expected_lambda_25mer=float(sm.loc[a, "expected_lambda_from_25mer_baseline"]),
                                  mass_frac_1x=float(sm.loc[a, "mass_frac_1x"]),
                                  mass_frac_ge4x=float(sm.loc[a, "mass_frac_ge4x"]),
                                  fit_used=a == PE, description=sm.loc[a, "description"]) for a in THREE]))
    # ---- B: genome sizes (ruling 13)
    g_mode, g_busco = float(sm.loc[PE, "genome_size_excl_ctl_Mb_lambda_mode"]), float(
        sm.loc[PE, "genome_size_excl_ctl_Mb_lambda_busco25"])
    gp = gsc[(gsc.library == PE)]
    gs_lo, gs_hi = float(gp.haploid_length_Mb_min.min()), float(gp.haploid_length_Mb_max.max())
    dep = {a: float(cs.loc[a, "read_implied_nuclear_Mb_gc"]) for a in FIVE}
    dep4 = [dep[a] for a in FOUR]
    asm = float(cs.loc[FIVE[0], "assembly_Mb_WBPS"])
    if cs.assembly_Mb_WBPS.nunique() != 1:
        raise ValueError("collapsed_summary: assembly size differs between rows")
    sizes = pd.DataFrame([
        dict(panel="B_genome_size", estimate="21-mer spectrum, model-free", material=S.library_label(PE) + ", complete run",
             lo_Mb=min(g_mode, g_busco), hi_Mb=max(g_mode, g_busco), row=0,
             definition="k-mer mass above the error trough / single-copy peak; peak = mode or BUSCO 25-mer value"),
        dict(panel="B_genome_size", estimate="21-mer spectrum, GenomeScope2", material=S.library_label(PE) + ", complete run",
             lo_Mb=gs_lo, hi_Mb=gs_hi, row=1, definition="haploid length, ploidy 1 and 2 (min-max)"),
        dict(panel="B_genome_size", estimate="read depth", material="four interpretable libraries other than GA IIx",
             lo_Mb=min(dep4), hi_Mb=max(dep4), median_Mb=float(np.median(dep4)), gaiix_Mb=dep[GAIIX], row=2,
             definition="read-depth-implied nuclear size of the assembled sequence"),
        dict(panel="B_genome_size", estimate="assembled", material="WBPS19", lo_Mb=asm, hi_Mb=asm, row=3,
             definition="assembly size")])
    for a in FIVE:
        sizes = pd.concat([sizes, pd.DataFrame([dict(panel="B_genome_size_library", estimate="read depth", library=a,
                                                     value_Mb=dep[a])])], ignore_index=True)
    # HANDOVER: genome-size keys
    for name, lo, hi in (("r2read_headline_genome_size_kmer_Mb", g_mode, g_busco),
                         ("r2read_headline_genome_size_genomescope2_Mb", gs_lo, gs_hi),
                         ("r2read_depth_implied_genome_five", min(dep.values()), max(dep.values())),
                         ("r2read_assembly_size_Mb", asm, asm)):
        kv = _key_raw(keys, name)
        if abs(min(kv) - round(min(lo, hi), 2 if name.endswith("_Mb") else 0)) > 0.51 or \
                abs(max(kv) - round(max(lo, hi), 2 if name.endswith("_Mb") else 0)) > 0.51:
            raise AssertionError(f"{name}: key {kv} vs table values {lo}, {hi}")
    if (min(dep4), max(dep4)) != (min(dep.values()), max(dep.values())):
        raise AssertionError("the depth-implied range of the five ends at GA IIx: the figure would differ from the key")
    out.append(sizes)
    # ---- C: collapsed sequence by annotation class
    e = bycls[bycls.sample_id.isin(FIVE) & bycls.exclusive.astype(str).isin(["True", "true"]) &
              (bycls.annotation_class != "TOTAL (all used windows)")].copy()
    unknown = set(e.annotation_class) - set(CLASS_LABEL)
    if unknown:
        raise ValueError(f"collapsed_by_class: exclusive classes without a display label: {unknown}")
    e["share_pct"] = 100 * e.share_of_assembly_ge1_5
    e["frac_pct"] = 100 * e.frac_of_class_ge1_5
    out.append(e.assign(panel="C", library=e.sample_id, class_label=e.annotation_class.map(CLASS_LABEL))[
        ["panel", "library", "annotation_class", "class_label", "Mb_in_class", "share_pct", "frac_pct"]])
    rows = []
    for cls, g in e.groupby("annotation_class"):
        nb = g[g.sample_id.isin(FOUR)]
        ga = g[g.sample_id == GAIIX]
        rows.append(dict(panel="C_range", annotation_class=cls, class_label=CLASS_LABEL[cls], library=";".join(FOUR),
                         Mb_in_class=float(g.Mb_in_class.iloc[0]),
                         share_lo=nb.share_pct.min(), share_hi=nb.share_pct.max(), share_median=nb.share_pct.median(),
                         share_gaiix=float(ga.share_pct.iloc[0]), frac_lo=nb.frac_pct.min(), frac_hi=nb.frac_pct.max(),
                         frac_median=nb.frac_pct.median(), frac_gaiix=float(ga.frac_pct.iloc[0])))
    out.append(pd.DataFrame(rows))
    return pd.concat(out, ignore_index=True)


def check_table(df: pd.DataFrame) -> str:
    """genome sizes = t_copy_number part C; collapsed shares = its part B 'Assembly' row (where rendered)"""
    tid = fs.text.ref("t_copy_number").replace("Table ", "Table")
    msgs = []
    pc = next((d / f"{tid}_C.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
               if (d / f"{tid}_C.tsv").exists()), None)
    if pc is not None:
        t = pd.read_csv(pc, sep="\t", dtype=str)
        bad = []
        gs = df[df.panel == "B_genome_size"].set_index("row")
        want = [("21-mer spectrum, model-free", gs.loc[0, "lo_Mb"], gs.loc[0, "hi_Mb"]),
                ("21-mer spectrum, GenomeScope2", gs.loc[1, "lo_Mb"], gs.loc[1, "hi_Mb"]),
                ("Read depth, mapping-based", gs.loc[2, "lo_Mb"], gs.loc[2, "hi_Mb"]),
                ("Assembled", gs.loc[3, "lo_Mb"], gs.loc[3, "hi_Mb"])]
        for est, lo, hi in want:
            r = t[(t.estimate == est) & ~t.material.str.startswith(S.LIBRARY[GAIIX].genotype_label)]
            nums = [float(x.replace(",", "")) for x in re.findall(r"\d[\d,]*\.?\d*", r.iloc[0]["size"])]
            if abs(min(nums) - lo) > 0.51 or abs(max(nums) - hi) > 0.51:
                bad.append(f"{est}: figure {lo:.2f}-{hi:.2f} vs {r.iloc[0]['size']}")
        r = t[t.material.str.startswith(S.LIBRARY[GAIIX].genotype_label)]
        if abs(float(r.iloc[0]["size"]) - gs.loc[2, "gaiix_Mb"]) > 0.51:
            bad.append(f"GA IIx depth size: figure {gs.loc[2, 'gaiix_Mb']} vs {r.iloc[0]['size']}")
        msgs.append(table_disagrees(pc, bad) if bad else f"genome sizes equal to {figio.rel(pc)}")
    pb = pc.with_name(f"{tid}_B.tsv") if pc is not None else None
    if pb is not None and pb.exists():
        t = pd.read_csv(pb, sep="\t", dtype=str)
        r = t[t.measure == "Assembly"].iloc[0]
        sh = df[df.panel == "A_collapsed"].set_index("library").share_collapsed_pct
        bad = [f"collapsed share {a}: figure {sh[a]} vs {r[a]}" for a in FIVE if abs(float(r[a]) - sh[a]) > 0.051]
        lo, hi = [float(x) for x in re.findall(r"[\d.]+", r["range"])]
        if abs(lo - sh[FOUR].min()) > 0.051 or abs(hi - sh[FOUR].max()) > 0.051:
            bad.append(f"collapsed range: figure {sh[FOUR].min()}-{sh[FOUR].max()} vs {r['range']}")
        msgs.append(table_disagrees(pb, bad) if bad else f"collapsed shares equal to {figio.rel(pb)}")
    return "; ".join(msgs) or "t_copy_number not rendered: equality not checked"


def table_disagrees(p: Path, bad: list[str]) -> str:
    """a table that disagrees with the figure: an error when the table is newer than every input of the figure;
    when it predates an input (the table has not been rebuilt on the new data), the disagreement is reported"""
    newest = max(pd.Timestamp(u["mtime"]) for u in figio.used())
    tt = pd.Timestamp(p.stat().st_mtime, unit="s", tz="UTC")
    msg = f"{len(bad)} values differ from {figio.rel(p)}: " + "; ".join(bad[:5])
    if tt >= newest:
        raise AssertionError(msg)
    msg = f"DISAGREEMENT (table older than the inputs, not rebuilt): {msg}"
    figio.note(msg)
    return msg


# ================================================================================================ drawing
def right_label(ax, text: str) -> None:
    t = ax.text(1.0, 0.5, text, transform=fs.geometry.x_points_from_axes(ax, 1.0, y_data=False), ha="left",
                va="center", linespacing=1.05, clip_on=False)
    t.set_x(5.0)
    t._fs_row_label = True


def draw_a(axes, df) -> None:
    a = df[df.panel == "A"]
    sh = df[df.panel == "A_collapsed"].set_index("library")
    for i, (ax, acc) in enumerate(zip(axes, FIVE)):
        s = a[a.library == acc].sort_values("bin_lo")
        body, over = s[~s.overflow_bin.astype(bool)], s[s.overflow_bin.astype(bool)]
        xs = np.r_[body.bin_lo.values, body.bin_hi.values[-1]]
        ys = np.clip(np.r_[body.n_windows.values, body.n_windows.values[-1]], HIST_YMIN, None)
        ax.fill_between(xs, HIST_YMIN, ys, step="post", color=fs.N300, linewidth=0, zorder=2)
        ax.step(xs, ys, where="post", color=fs.INK, linewidth=fs.LW_AXIS, zorder=3)
        x0 = OVERFLOW + 0.2
        ax.add_patch(Rectangle((x0, HIST_YMIN), 0.3, float(over.n_windows.iloc[0]) - HIST_YMIN, facecolor=fs.N300,
                               edgecolor=fs.INK, linewidth=fs.LW_AXIS, zorder=3))
        ax.set_yscale("log")
        ax.set_ylim(HIST_YMIN, HIST_YMAX)
        fs.text.plain_log_axis(ax.yaxis, ticks=[10, 1000])
        ax.set_xlim(0, x0 + 0.3)
        ax.axvline(THRESHOLD, color=fs.N500, linewidth=fs.LW_AXIS, linestyle=fs.marks.DASH_REF, zorder=1.5)
        ax.text(SHARE_X, 1500, f"{fs.num(sh.loc[acc, 'share_collapsed_pct'], 1)}%", ha="center", va="center")
        right_label(ax, S.library_label(acc, two_lines=True))
        fs.marks.axis_break(ax, OVERFLOW + 0.1, axis="x")
        if i < len(FIVE) - 1:
            ax.tick_params(axis="x", labelbottom=False)
        if i:
            fs.subpanel(ax, of=axes[0])
    tr = fs.geometry.y_points_from_axes(axes[0], 1.0)
    fs.declare_number(THRESHOLD, source="collapse threshold of the study (consistency_rules section 4)")
    axes[0].text(THRESHOLD, 2, fs.ref_label("collapse").replace(" ", "\n"), transform=tr, ha="center", va="bottom",
                 color=fs.N700)
    axes[0].text(SHARE_X, 2, "collapsed", transform=tr, ha="center", va="bottom")
    fs.declare_number(OVERFLOW, source="lower edge of the overflow bar: the read team's histogram ends at 5")
    axes[-1].set_xticks([0, 1, 2, 3, 4, OVERFLOW + 0.35])
    axes[-1].set_xticklabels(["0", "1", "2", "3", "4", f"≥ {fs.num(OVERFLOW)}"])
    axes[-1].set_xlabel(NM.COPY_AXES["depth"])
    axes[2].set_ylabel("Windows (1 kb)")


def nice_tick(top: float) -> float:
    """the largest 1-2-5 value below 80 % of the axis top"""
    cands = [m * 10 ** e for e in range(-2, 4) for m in (1, 2, 5)]
    return max(c for c in cands if c <= 0.8 * top)


def spectrum_label(acc: str, lam: float) -> str:
    """library (two lines) + why its fit is (not) used (team_reads_locus.md section 8)"""
    lib = S.LIBRARY[acc]
    if acc == PE:
        return f"{lib.genotype_label}\n{lib.platform_label},\ncomplete run"
    if acc == GAIIX:
        return f"{lib.genotype_label}\n{lib.platform_label}: GC-biased,\nno usable fit"
    return f"{lib.genotype_label}\n{lib.platform_label} subsample\nat {fs.num(lam)}×: no usable fit"


def draw_b(axes, ax_g, df) -> None:
    sp = df[df.panel == "B_spectrum"]
    for i, (ax, acc) in enumerate(zip(axes, THREE)):
        s = sp[sp.library == acc].sort_values("relative_multiplicity")
        x, y = s.relative_multiplicity.values, s.distinct_kmers_millions.values
        ax.fill_between(x, 0, y, step="mid", color=fs.N300, linewidth=0, zorder=2)
        ax.step(x, y, where="mid", color=fs.INK, linewidth=fs.LW_AXIS, zorder=3)
        top = float(np.max(y[x > 0.5]) * 1.3)
        ax.set_ylim(0, top)
        fs.marks.axis_break(ax, top * 0.9, axis="y")
        ax.set_xlim(0, SPEC_XMAX)
        for c in COPIES:
            ax.axvline(c, color=fs.N500, linewidth=fs.LW_AXIS, linestyle=fs.marks.DASH_REF, zorder=1.5)
        right_label(ax, spectrum_label(acc, float(s.peak_lambda.iloc[0])))
        ax.set_yticks([0, nice_tick(top)])
        ax.set_yticklabels(["0", fs.num(nice_tick(top))])
        if i < len(THREE) - 1:
            ax.tick_params(axis="x", labelbottom=False)
        if i:
            fs.subpanel(ax, of=axes[0])
    tr = fs.geometry.y_points_from_axes(axes[0], 1.0)
    for c in COPIES:
        fs.declare_number(c, source="reference multiples of the single-copy k-mer multiplicity")
        axes[0].text(c, 2, "1 copy" if c == 1 else fs.num(c), transform=tr, ha="center", va="bottom", color=fs.N700)
    axes[-1].set_xticks([0, 1, 2, 3, 4, 5])
    axes[-1].set_xlabel("21-mer multiplicity / single-copy peak")
    axes[1].set_ylabel("Distinct 21-mers\n(millions)")
    # genome sizes (ruling 13): one Mb axis, four rows
    gs = df[df.panel == "B_genome_size"].set_index("row")
    labels = []
    for row, r in gs.iterrows():
        if row in (0, 1):                     # 21-mer estimates: open bar (two definitions of one estimate)
            ax_g.add_patch(Rectangle((r.lo_Mb, row - 0.2), r.hi_Mb - r.lo_Mb, 0.4, facecolor=fs.WHITE, edgecolor=fs.INK,
                                     linewidth=fs.LW_AXIS, zorder=3))
            txt = f"{fs.num(r.lo_Mb)}–{fs.num(r.hi_Mb)} Mb"
        elif row == 2:
            fs.range_bar(ax_g, row, r.lo_Mb, r.hi_Mb, width=0.4, orient="h", colour=fs.N300)
            ax_g.plot([r.median_Mb], [row], zorder=3.5, **MEDIAN_KW)
            ax_g.plot([r.gaiix_Mb], [row], zorder=4, **fs.library_style(GAIIX, size=fs.MS_DENSE))
            txt = f"{fs.num(r.lo_Mb)}–{fs.num(r.hi_Mb)} Mb"
        else:
            ax_g.plot([r.lo_Mb], [row], zorder=4, **ASSEMBLED_KW)
            txt = f"{fs.num(r.lo_Mb, 1)} Mb"
        ax_g.annotate(txt, (r.hi_Mb, row), xytext=(5, 0), textcoords="offset points", ha="left", va="center")
        labels.append({0: "21-mers, complete run", 1: "GenomeScope2, same run",
                       2: "read depth", 3: "assembled"}[row])
    ax_g.set_ylim(3.5, -1.5)
    ax_g.set_yticks(range(len(labels)))
    ax_g.set_yticklabels(labels)
    ax_g.tick_params(axis="y", length=0)
    ax_g.spines["left"].set_visible(False)
    ax_g.text(-0.03, -1, "Genome size", transform=blended_transform_factory(ax_g.transAxes, ax_g.transData),
              ha="right", va="center", fontweight="bold")
    ax_g.set_xlim(100, 330)
    ax_g.set_xticks([100, 200, 300])
    ax_g.set_xlabel("Genome size (Mb)")
    fs.subpanel(ax_g, of=axes[0])


ASSEMBLED_KW = dict(linestyle="none", marker="x", markersize=4.5, markeredgewidth=fs.LW_DATA, color=fs.INK)


def draw_c(axes, df) -> None:
    r = df[df.panel == "C_range"].copy().sort_values("share_median", ascending=False).reset_index(drop=True)
    for ax, col, xlab, xmax in ((axes[0], "share", "Share of the collapsed sequence (%)", 65),
                                (axes[1], "frac", "Share of the class collapsed (%)", 100)):
        for i, x in r.iterrows():
            fs.range_bar(ax, i, getattr(x, f"{col}_lo"), getattr(x, f"{col}_hi"), width=0.5, orient="h", colour=fs.N300)
            ax.plot([getattr(x, f"{col}_median")], [i], zorder=3.5, **MEDIAN_KW)
            ax.plot([getattr(x, f"{col}_gaiix")], [i], zorder=4, **fs.library_style(GAIIX, size=fs.MS_DENSE))
        ax.set_xlim(-2, xmax + 2)
        ax.set_xlabel(xlab)
        ax.set_ylim(len(r) - 0.5, -0.5)
        ax.set_yticks(range(len(r)))
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    axes[0].set_yticklabels([f"{x.class_label} ({fs.num(x.Mb_in_class, 2 if x.Mb_in_class < 1 else 1)} Mb)"
                             for x in r.itertuples()])
    axes[1].tick_params(axis="y", labelleft=False)
    fs.subpanel(axes[1], of=axes[0])


def key_handles() -> list:
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label="range, four interpretable libraries other than GA IIx"),
            Line2D([], [], label="their median", **MEDIAN_KW),
            Line2D([], [], label=S.library_label(GAIIX), **fs.library_style(GAIIX, size=fs.MS_DENSE)),
            Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_AXIS,
                      label="21-mer estimates (range: two peak definitions; ploidy 1 and 2)"),
            Line2D([], [], label="assembled", **ASSEMBLED_KW)]


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    df = data()
    out = figio.outdir()
    msg = check_table(df)
    figio.note(msg)
    print(msg, file=sys.stderr)
    fs.declare_number(1, source="window size (1 kb) of the read team's genome-wide windows")
    fs.declare_number(21, source="k of the read team's whole-read spectra (kmer_spectrum_summary column k)")
    fig, _ = fs.figure(fs.W2, 170, rows=0)
    top, mid, keyrow = fs.subfigures(fig, 3, 1, height_ratios=[95, 58, 17])
    fa, fb = fs.subfigures(top, 1, 2, width_ratios=[1, 1])
    axes_a = fa.subplots(len(FIVE), 1, sharex=True)
    fbs, fbg = fs.subfigures(fb, 2, 1, height_ratios=[64, 32])
    axes_b = fbs.subplots(len(THREE), 1, sharex=True)
    ax_g = fbg.subplots()
    axes_c = mid.subplots(1, 2, sharey=True)
    draw_a(axes_a, df)
    draw_b(axes_b, ax_g, df)
    draw_c(axes_c, df)
    fs.legend(keyrow, key_handles(), where="lower center", ncol=2)
    fs.panel_letters([axes_a[0], axes_b[0], axes_c[0]])
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
