#!/usr/bin/env python3
"""`s_copy_number_named_oaf` - copies per haploid genome of the named and OAF-only loci (W2, GENOTYPE scale).

Old Fig S9 split in two (A-069, A-070; brief redesign/WP-5.md): this figure holds the named loci and the other OAF-only
loci of T. solium WBPS19 (88 rows, two columns), `figS_copy_number_onca.py` the 38 oncA-like loci with the same code.
One row per locus of the membership freeze (loci asserted equal to the read team's re-join S1-18 and to the one
membership loader). Per row, all on the coding sequence of the locus (union of the CDS of its members):
  - read depth relative to single-copy depth: n300 range bar over the four interpretable libraries other than GA IIx
    (CONTRIBUTING 6.4) with a 1.5-pt ink tick at their median; GA IIx as its own filled diamond (registry mark);
  - 25-mers: open bar over the two Peruvian genotype 1 libraries (the GA IIx 25-mer values fail the read team's GC
    check and are not drawn; they stay in ts_locus_copy_number);
  - an n100 row band where the libraries are discordant beyond the technical interval (read team's flag).
Per-library values are not drawn (A-069): they are in the plotted data and in ts_locus_copy_number, asserted equal.
Rows: block 'Named loci' first, then 'OAF-only loci'; within a block by the median, highest first. Row labels: gene
name (italic) of a named locus with its WormBase ParaSite gene id or contig position where the name repeats; WormBase
ParaSite gene id of the member gene; else contig and start position; '(mixed gene)' for loci inside a gene with OAF
and oncA-like units. No locus identifiers (A-009, A-069); the data table carries them as the key to the table.
Target of every value: the locus coding sequence (CDS union), never the TSOL18 unit (whole or body).
Inputs: family_loci_depth_summary, kmer_copy_number_loci_tsol, family_loci_membership, family_membership.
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

FIG_KEY = "s_copy_number_named_oaf"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_copy_number_named_oaf"
S = fs.semantics
NM = fs.names
FIVE = list(S.FIVE_INTERPRETABLE)
THREE = list(S.THREE_ILLUMINA)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
FOUR = [a for a in FIVE if a != GAIIX]
PERU1 = [a for a in THREE if S.LIBRARY[a].genotype == "peru_1"]
DEPTH_SET = "four interpretable libraries other than GA IIx"
KMER_SET = "two Peruvian genotype 1 libraries"
ROW_MM = 3.8                        # minimum row pitch of this figure (A-069)
XMIN, XMAX = 0.1, 60.0
DEPTH_Y, KMER_Y = -0.13, 0.25        # offsets within a row (row units): depth bar above, 25-mer bar below
DEPTH_H, KMER_H = 0.40, 0.26
# minimum drawn width of the open 25-mer bar (a ratio on the log axis, about 1 mm at the ~40-mm data width): two equal
# library values would otherwise draw a hairline that reads as the median tick (QA editor pass)
KMER_MIN_RATIO = 10 ** 0.07
# median tick: a vertical 1.5-pt ink mark as tall as the depth bar (drawn as a marker, so the key shows the same mark)
MEDIAN_KW = dict(linestyle="none", marker="|", markersize=DEPTH_H * ROW_MM / 25.4 * 72, markeredgewidth=fs.LW_EMPH,
                 color=fs.INK)
BLOCKS = {"named": "Named loci", "OAF": "OAF-only loci", "oncA_like": "oncA-like loci"}


# ================================================================================================ data
def load():
    """per-locus depth summary (S1-18 re-join), per-locus 25-mers (S1-03 a), membership freeze (loci and genes)"""
    return (figio.load("family_loci_depth_summary"), figio.load("kmer_copy_number_loci_tsol"),
            figio.load("family_loci_membership"), figio.load("family_membership"))


def _short_contig(c: str) -> str:
    """'pathogen_TSM_contig_00365' -> 'contig_00365'; scaffolds -> 'scaffold 03105' (the wording check refuses
    snake_case other than contig names)"""
    m = re.search(r"(contig|scaffold)_(\d+)", str(c))
    if not m:
        raise ValueError(f"contig name without contig/scaffold number: {c!r}")
    return m.group(0) if m.group(1) == "contig" else f"scaffold {m.group(2)}"


def _name_math(antigen: str) -> str:
    """'TSOL18' -> italic gene name; 'TSO45-type' / 'Tso31-like' -> italic stem with the suffix inside the mathtext"""
    stem, _sep, suffix = antigen.partition("-")
    fs.gene(stem)                                     # checks the stem against the nomenclature table
    return r"$\mathit{%s}$" % stem if not suffix else r"$\mathit{%s}\text{-%s}$" % (stem, suffix)


def tidy(summ, km, loci, genes) -> pd.DataFrame:
    """one block of rows per locus: per-library depth and 25-mers, the ranges drawn, the median, labels"""
    sys.path.insert(0, str(HERE / "tables"))
    import _tablesA as A              # the locus table's display helpers (same antigen names)
    cds = summ[summ.feature_type == "CDS_union"].copy()
    lw = loci[(loci.tag == "tsol_wbps") & ~loci.r1_status.astype(str).str.startswith("r1_supplement_selfmap")]
    want = {"OAF": set(lw[lw.count_class == "OAF_only"].locus), "oncA_like": set(lw[lw.count_class == "oncA_like_only"].locus)}
    for fc, ids in want.items():          # the read team's loci = the membership classes
        got = set(cds[cds.family_class == fc].locus)
        if got != ids:
            raise AssertionError(f"{fc}: read-team loci differ from the membership: {sorted(got ^ ids)[:10]}")
    try:                                  # and the one membership loader (CONTRIBUTING 6.2)
        sys.path.insert(0, str(figio.REPO / "workflow" / "lib"))
        import family_membership as fm
        L = fm.loci("tsol_wbps")
        assert set(L[L.count_class == "OAF_only"].locus) == want["OAF"], "OAF-only loci differ from fm.loci()"
        assert set(L[L.count_class == "oncA_like_only"].locus) == want["oncA_like"], "oncA-like loci differ"
        loader = "equal to workflow/lib/family_membership.py"
    except ImportError as e:
        loader = f"loader not importable ({e})"
    figio.note(f"{FIG}: loci {len(want['OAF'])} OAF-only, {len(want['oncA_like'])} oncA-like; membership {loader}")
    freeze = str(lw.freeze_id.iloc[0]) if "freeze_id" in lw else ""
    gw = genes[genes.tag == "tsol_wbps"]
    mixed_genes = set(gw[gw.count_class == "OAF_oncA_mixed"].gene_id)
    kc = km[(km.species == "tsol") & (km.feature == "CDS")].set_index(["locus", "run"])
    bad = [(i, r) for (i, r), x in kc.iterrows() if r in PERU1 and str(x.run_usable) != "True"]
    if bad:
        raise AssertionError(f"25-mer values of the Peruvian genotype 1 libraries marked unusable: {bad[:5]}")
    # display names; a name that repeats gets the gene id / contig position after it
    names = {r.locus: A.translate(r.named_antigen) for r in cds.itertuples() if isinstance(r.named_antigen, str)}
    repeats = {n for n in names.values() if list(names.values()).count(n) > 1}
    # a gene model holding two loci of one class: the loci are told apart by their order along the contig
    gl = cds.assign(g=cds.member_genes.astype(str)).query("g != 'nan'")
    nth = {}
    for (_c, _g), grp in gl.groupby(["family_class", "g"]):
        if len(grp) > 1:
            for j, loc in enumerate(grp.sort_values("start0").locus):
                nth[loc] = ("first", "second", "third", "fourth")[j] + " locus"
    rows = []
    for r in cds.itertuples():
        genes_here = [g for g in str(r.member_genes).replace(";", ",").split(",") if g and g != "nan"]
        if len(genes_here) > 1:
            raise ValueError(f"{r.locus}: {len(genes_here)} member genes; the label takes one")
        in_mixed = any(g in mixed_genes for g in genes_here)
        start1 = int(r.start0) + 1
        where = genes_here[0] if genes_here else f"{_short_contig(r.contig)}:{fs.num(start1)}"
        if r.locus in nth:
            where += f", {nth[r.locus]}"
        if r.locus in names:
            nm = names[r.locus]
            label = _name_math(nm) + (f", {where}" if nm in repeats else "")
            block = "named"
        else:
            label, block = where, r.family_class
        label += " (mixed gene)" if in_mixed else ""
        d = {a: float(getattr(r, f"ratio_{a}")) for a in FIVE}
        k = {}
        for a in THREE:
            if (r.locus, a) not in kc.index:
                raise ValueError(f"{r.locus}: no 25-mer row for {a}")
            k[a] = float(kc.loc[(r.locus, a)].estimate)
        four = [d[a] for a in FOUR]
        kp = [k[a] for a in PERU1]
        base = dict(locus_key=r.locus.split(":")[-1], target_id=r.target_id, row_label=label, block=block,
                    family_class=r.family_class, named_antigen=names.get(r.locus, ""), member_gene=";".join(genes_here),
                    contig=r.contig, contig_number=int(re.search(r"_(\d+)$", r.contig).group(1)), start_bp=start1, mixed_gene=in_mixed,
                    discordant=str(r.discordant_between_libraries) == "True", membership_freeze=freeze,
                    depth_median_four=float(np.median(four)), depth_lo_four=min(four), depth_hi_four=max(four),
                    depth_gaiix=d[GAIIX], kmer_lo_peru1=min(kp), kmer_hi_peru1=max(kp), target="CDS union of the locus")
        for a in FIVE:
            rows.append(dict(base, library=a, method="read depth", value=d[a]))
        for a in THREE:
            x = kc.loc[(r.locus, a)]
            rows.append(dict(base, library=a, method="25-mers", value=k[a], interval_lo=float(x.interval_lo),
                             interval_hi=float(x.interval_hi), kmer_run_usable=str(x.run_usable) == "True",
                             drawn=a in PERU1))
    df = pd.DataFrame(rows)
    df["drawn"] = df["drawn"].where(df.method == "25-mers", df.library != "")
    df["panel"] = "A"
    df["range_depth_set"] = DEPTH_SET
    df["range_kmer_set"] = KMER_SET
    return df


def check_table(df: pd.DataFrame) -> str:
    """per-library depth and 25-mer values equal ts_locus_copy_number (two decimals), when the table is rendered"""
    tid = fs.text.ref("ts_locus_copy_number").replace("Table ", "Table")
    p = next((d / f"{tid}.tsv" for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft")
              if (d / f"{tid}.tsv").exists()), None)
    if p is None:
        return f"{tid}.tsv not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str).set_index("locus")
    n, bad = 0, []
    for x in df.drop_duplicates(["locus_key", "library", "method"]).itertuples():
        cell = t.loc[x.locus_key, ("d_" if x.method == "read depth" else "k_") + x.library]
        m = re.match(r"\s*(-?[\d,]+\.\d+)", str(cell))
        if not m or abs(float(m.group(1).replace(",", "")) - round(x.value, 2)) > 0.0051:
            bad.append(f"{x.locus_key} {x.method} {x.library}: figure {x.value:.4f} vs table {cell}")
        n += 1
    if bad:
        return table_disagrees(p, bad)
    return f"{n} per-library values equal to {figio.rel(p)}"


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


# ================================================================================================ layout
def layout(df: pd.DataFrame, blocks: list[str]) -> list[tuple]:
    """[(kind, text, locus_key)] in drawing order: block head, then loci by median (highest first)"""
    order = []
    for b in blocks:
        sub = df[df.block == b].drop_duplicates("locus_key").sort_values(["depth_median_four", "row_label"],
                                                                          ascending=[False, True])
        if sub.empty:
            continue
        df.loc[df.block == b, "n_block"] = len(sub)
        order.append(("head", f"{BLOCKS[b]} ({fs.n_label(len(sub))})", None))
        order += [("locus", x.row_label, x.locus_key) for x in sub.itertuples()]
    return order


def split(order: list[tuple]) -> tuple[list, list]:
    """two columns of (nearly) equal length; a block cut by the column break repeats its head as 'continued'"""
    cut = int(np.ceil(len(order) / 2))
    if cut < len(order) and order[cut][0] != "head":
        cut = int(np.ceil((len(order) + 1) / 2))
        head = [x for x in order[:cut] if x[0] == "head"][-1]
        return order[:cut], [("cont", head[1].split(" (")[0] + " (continued)", None)] + order[cut:]
    return order[:cut], order[cut:]


# ================================================================================================ drawing
def draw_rows(ax, rows: list[tuple], df: pd.DataFrame, nrows: int) -> None:
    ax.set_xscale("log")
    ax.set_xlim(XMIN, XMAX)
    z = fs.zero_position(ax, axis="x", ticks=[0.1, 1, 10])      # values of exactly 0 (no read, no read 25-mer)
    pos = lambda v: v if v > 0 else z                           # noqa: E731
    one = df.drop_duplicates("locus_key").set_index("locus_key")
    for i, (kind, text, key) in enumerate(rows):
        if kind != "locus":
            continue
        r = one.loc[key]
        if r.discordant:
            ax.axhspan(i - 0.5, i + 0.5, facecolor=fs.N100, edgecolor="none", linewidth=0, zorder=0.5)
        lo, hi = pos(r.depth_lo_four), pos(r.depth_hi_four)
        fs.range_bar(ax, i + DEPTH_Y, lo, hi, width=DEPTH_H, orient="h", colour=fs.N300)
        ax.plot([pos(r.depth_median_four)], [i + DEPTH_Y], zorder=3.5, **MEDIAN_KW)
        ax.plot([pos(r.depth_gaiix)], [i + DEPTH_Y], zorder=4, **fs.library_style(GAIIX, size=fs.MS_DENSE))
        klo, khi = pos(r.kmer_lo_peru1), pos(r.kmer_hi_peru1)
        if khi / klo < KMER_MIN_RATIO:      # drawing only: a range narrower than ~1 mm stays a visible open box
            mid = np.sqrt(klo * khi)
            klo, khi = mid / np.sqrt(KMER_MIN_RATIO), mid * np.sqrt(KMER_MIN_RATIO)
        ax.add_patch(Rectangle((klo, i + KMER_Y - KMER_H / 2), khi - klo, KMER_H, facecolor=fs.WHITE,
                               edgecolor=fs.INK, linewidth=fs.LW_AXIS, zorder=3))
    # labels in two lines: one-line labels would reach past the axes and narrow the data area of both columns
    fs.ref_line(ax, 1.0, fs.ref_label("single_copy").replace(" ", "\n", 1), orient="v", ha="right")
    fs.declare_number(1.5, source="collapse threshold of the study (consistency_rules section 4)")
    fs.ref_line(ax, 1.5, fs.ref_label("collapse").replace(" ", "\n", 1), orient="v", second=True, ha="left")
    ax.set_ylim(nrows - 0.5, -0.5)
    ax.set_yticks([i for i, (k, *_x) in enumerate(rows) if k == "locus"])
    ax.set_yticklabels([t for k, t, _ in rows if k == "locus"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    for i, (kind, text, _k) in enumerate(rows):         # block heads: bold text artists left of the axes
        if kind != "locus":
            ax.text(-0.012, i, text, transform=tr, ha="right", va="center", fontweight="bold")
    ax.set_xlabel(NM.COPY_AXES["copies"])


def key_handles(two_lines: bool = False) -> list:
    """the five marks of the figure; two_lines=True breaks the long entries for the 85-mm figure"""
    br = "\n" if two_lines else " "
    tick = Line2D([], [], label="median of the four (rows ordered by it)", **MEDIAN_KW)
    return [Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                      label=f"read depth, range of the four interpretable{br}libraries other than GA IIx"),
            tick,
            Line2D([], [], label=f"{S.library_label(GAIIX)}, read depth", **fs.library_style(GAIIX, size=fs.MS_DENSE)),
            Rectangle((0, 0), 1, 1, facecolor=fs.WHITE, edgecolor=fs.INK, linewidth=fs.LW_AXIS,
                      label=f"25-mers, range of the two Peruvian{br}genotype 1 libraries"),
            Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                      label=f"libraries discordant{br}(beyond the technical interval)")]


def row_pitch_mm(ax, nrows: int) -> float:
    return fs.axes_size_mm(ax)[1] / nrows


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    summ, km, loci, genes = load()
    df = tidy(summ, km, loci, genes)
    df = df[df.block.isin(["named", "OAF"])].reset_index(drop=True)
    n = df.drop_duplicates("locus_key").block.value_counts()
    if int(n.sum()) != 88:          # freeze-2 locus list: 10 named + 78 other OAF-only loci (A-069)
        raise AssertionError(f"{FIG}: {int(n.sum())} named + OAF-only loci, expected the 88 of the membership")
    out = figio.outdir()
    msg = check_table(df)
    figio.note(msg)
    print(msg, file=sys.stderr)
    left, right = split(layout(df, ["named", "OAF"]))
    nrows = max(len(left), len(right))
    fig, _ = fs.figure(fs.W2, 210, rows=0)
    body, keyrow = fs.subfigures(fig, 2, 1, height_ratios=[197, 13])
    cl, cr = fs.subfigures(body, 1, 2)
    axes = [cl.subplots(), cr.subplots()]
    draw_rows(axes[0], left, df, nrows)
    draw_rows(axes[1], right, df, nrows)
    fs.subpanel(axes[1], of=axes[0])
    fs.legend(keyrow, key_handles(), where="lower center", ncol=2)
    fig.draw_without_rendering()
    pitch = min(row_pitch_mm(a, nrows) for a in axes)
    if pitch < ROW_MM:
        raise AssertionError(f"{FIG}: row pitch {pitch:.2f} mm < {ROW_MM} mm")
    figio.note(f"{FIG}: row pitch {pitch:.2f} mm")
    print(f"row pitch {pitch:.2f} mm", file=sys.stderr)
    df["row_pitch_mm"] = round(pitch, 2)
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
