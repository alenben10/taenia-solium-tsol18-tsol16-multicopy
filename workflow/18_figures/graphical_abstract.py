#!/usr/bin/env python3
"""`graphical_abstract` (170 x 60 mm, FAMILY; plus 920 x 300 px and 1,328 x 531 px PNG renderings).
Rewrite of 2026-12-13 (WP-1, lead's ruling 3); the version judged by the reviews is retired/graphical_abstract_r1.py.

Left  'Generic case': the schematic of collapse drawn by fig1_design.draw_concept from its own specification table
      (ga_concept_spec): n near-identical copies as separate unit glyphs on separate stretches of genome (no drawn
      order or orientation, never one array between two single-copy flanks), one locus in the assembly, reads at
      n x single-copy depth over that locus, a difference on a minority of reads, one read joined head to tail.
Right 'TSOL18, T. solium': one real depth step: depth relative to single-copy depth (GC-corrected, 200-bp windows)
      along contig_01408 in one interpretable library (Peruvian genotype 1, HiSeq paired-end), drawn by
      LocusFigure.depth (label outside right) with the unit band, the flank bracket ('flank: about two copies', from
      the flank copies of the four libraries other than GA IIx), the H69Y site with the Y69 read fraction of this
      library ('about one read in four', k/n printed), the TSOL18 exon-intron glyph and both halves of the ruling-10
      statement in two lines (joint estimate and the companion Illumina-only sets).
Every value from the registry tables or the read team's key numbers; no typed number, no single integer for TSOL18.

Pixel renderings: the 170 x 60 mm figure rendered at the largest dpi that fits each box, centred on white
(920 x 300 px: height-limited, 850 x 300 drawn; 1,328 x 531 px: width-limited, 1,328 x 469 drawn).
Output: figures/graphical_abstract/ (an extras.tsv product).
Run from workflow/18_figures:  FIG_DRAFT=1 nice -n 10 python -B graphical_abstract.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent          # workflow/18_figures (no machine path)
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from PIL import Image  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from fig1_design import draw_concept, mm_axes  # noqa: E402

FIG_KEY = "graphical_abstract"
FIG_ID = figio.product_id(FIG_KEY)
PID = FIG_ID
KEY = FIG_KEY
S = fs.semantics
W_MM, H_MM = 170.0, 60.0
PX = ((920, 300), (1328, 531))
LIBRARY = "SRR646564"                  # Peruvian genotype 1, HiSeq paired-end (one interpretable library)
CONTIG = "pathogen_TSM_contig_01408"
FLANK_ROW = "UNIT|TSOL18_downstream|"   # flank row of the copy-number table (the input of Fig 2's flank bracket)
Y69_SITE = "a_H69Y"
PRIMARY_TAU = "empirical excess (primary)"
RULED = "depth + allele fraction | five libraries"
ALONE = "k-mers | three Illumina libraries"
NO_GAIIX = "k-mers | two Illumina libraries (without GA IIx)"
# HANDOVER: canonical key for the ruled joint estimate (CONTRIBUTING 7.1); until FIGURE_INPUTS_HANDOVER.md names it,
# the estimate is the row RULED of joint_copy_number_supported_sets, asserted equal to the read team's key below
RULED_KEY = "r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N"
WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
# layout (mm, page; y from the top)
LEFT_W = 60.0                           # schematic area
R_TEXT = 63.0                           # left edge of the right half's texts
R_AX = (72.0, 141.0)                    # x of the locus axes (library label outside at the right)
ROWS = dict(depth=(11.5, 29.5), sites=(29.5, 33.7), genes=(33.7, 39.5))
STATEMENT_Y = (50.0, 54.1)


def parse_set(s: str) -> tuple[int, int]:
    nums = [int(x) for x in re.findall(r"\d+", str(s))]
    if not nums:
        raise ValueError(f"supported set {s!r} has no number")
    return min(nums), max(nums)


def set_text(lo: int, hi: int) -> str:
    return fs.num(lo) if lo == hi else f"{fs.num(lo)}–{fs.num(hi)}"


def statement(j: pd.DataFrame) -> tuple[list[str], list[dict]]:
    """the two halves of the ruling-10 statement from the supported-sets table (the Fig 4 / Table 2 source)"""
    j = j[(j.target == "TSOL18_unit_body") & (j.tau_mode == PRIMARY_TAU)]
    rows = {}
    for v in (RULED, ALONE, NO_GAIIX):
        r = j[j.variant == v]
        if len(r) != 1:
            raise ValueError(f"supported set {v}: {len(r)} rows")
        rows[v] = r.iloc[0]
    ru = rows[RULED]
    kv = str(fs.numbers.value(RULED_KEY))
    want = [round(float(x), 1) for x in re.findall(r"\d+(?:\.\d+)?", kv)]
    got = [round(float(ru.continuous_N_ml), 1), round(float(ru.continuous_N_lo95), 1),
           round(float(ru.continuous_N_hi95), 1)]
    if want != got:
        raise AssertionError(f"ruled joint estimate {got} differs from key {RULED_KEY} = {kv!r}")
    a, b = parse_set(ru.supported_set_within_1p92)
    c, d = parse_set(rows[ALONE].supported_set_within_1p92)
    e, f = parse_set(rows[NO_GAIIX].supported_set_within_1p92)
    if a == b:
        raise AssertionError("the ruled supported set is a single integer: the statement form does not apply")
    lines = [f"{set_text(a, b)} complete units per haploid genome (joint estimate, five libraries: "
             f"{fs.num(got[0], 1)}, {fs.num(got[1], 1)}–{fs.num(got[2], 1)});",   # ';': one statement in two lines
             f"the three Illumina libraries alone give {set_text(c, d)} ({set_text(e, f)} without GC-biased "
             f"GA IIx)"]
    words = {RULED: "read depth and Y69 read fraction, five interpretable libraries",
             ALONE: "k-mers, three Illumina libraries", NO_GAIIX: "k-mers, two Illumina libraries without GA IIx"}
    data = [dict(panel="right", element="statement", estimate=words[v], supported_set=rows[v].supported_set_within_1p92,
                 set_lo=parse_set(rows[v].supported_set_within_1p92)[0],
                 set_hi=parse_set(rows[v].supported_set_within_1p92)[1], value=float(rows[v].continuous_N_ml),
                 interval_lo=float(rows[v].continuous_N_lo95), interval_hi=float(rows[v].continuous_N_hi95),
                 libraries=rows[v].libraries_used) for v in (RULED, ALONE, NO_GAIIX)]
    data[0].update(value_printed=got[0], interval_lo_printed=got[1], interval_hi_printed=got[2])
    return lines, data


def flank_words(cn: pd.DataFrame) -> tuple[str, list[dict]]:
    """'about two copies': the flank copies of the four interpretable libraries other than GA IIx (the values of
    Fig 2's flank bracket), rounded to the nearest whole number only when every library lies within 0.75 of it"""
    # HANDOVER: flank range key (canonical key of the integration lead); until then the flank row of the copy-number
    # table that Fig 2 and Table 2 read
    r = cn[cn.target_id.astype(str).str.startswith(FLANK_ROW)]
    if len(r) != 1:
        raise ValueError(f"{len(r)} flank rows in copy_number_named_loci")
    r = r.iloc[0]
    four = [a for a in S.FIVE_INTERPRETABLE if not S.LIBRARY[a].note.startswith("GC-linked")]
    vals = {a: float(r[f"ratio_{a}"]) for a in four}
    k = int(round(float(np.median(list(vals.values())))))
    if not all(abs(v - k) < 0.75 for v in vals.values()):
        raise AssertionError(f"flank copies {vals} are not all near {k}: 'about {k}' would misstate them")
    data = [dict(panel="right", element="flank copies", library=a, copies_per_haploid_genome=v,
                 start=int(r.start0) + 1, end=int(r.end), about=k) for a, v in vals.items()]
    return f"flank: about {WORDS[k]} copies", data


def y69_words(vf: pd.DataFrame) -> tuple[str, dict]:
    """'Y69 on about one read in four (22/78)': the nearest 1-in-k of this library's fragment fraction (base quality
    >= 20, duplicates excluded: the one counting rule), checked against the five interpretable libraries pooled"""
    # HANDOVER: canonical Y69 counts (lead's ruling 5); until then the read team's figure table
    v = vf[(vf.site_class == Y69_SITE) & (vf.fragment_class == "all")]
    one = v[v.library == LIBRARY]
    if len(one) != 1:
        raise ValueError(f"Y69 count of {LIBRARY}: {len(one)} rows")
    one = one.iloc[0]
    f = int(one.alt) / int(one.total)
    k = min(range(2, 11), key=lambda q: abs(f - 1 / q))
    five = v[v.library.isin(S.FIVE_INTERPRETABLE)]
    fp = five.alt.astype(int).sum() / five.total.astype(int).sum()
    kp = min(range(2, 11), key=lambda q: abs(fp - 1 / q))
    if kp != k:
        raise AssertionError(f"Y69: one in {k} in {LIBRARY} but one in {kp} over the five libraries")
    txt = f"Y69 on about one read in {WORDS[k]} ({fs.frac(int(one.alt), int(one.total))})"
    return txt, dict(panel="right", element="Y69 fraction", library=LIBRARY, alt=int(one.alt),
                     total=int(one.total), fraction=f, one_in=k, five_library_fraction=fp, filter=one["filter"])


def place(fig, ax, y_top, y_bot):
    ax.set_position([R_AX[0] / W_MM, 1 - y_bot / H_MM, (R_AX[1] - R_AX[0]) / W_MM, (y_bot - y_top) / H_MM])


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    spec = figio.load("ga_concept_spec", keep_default_na=False)
    depth = figio.load("tsol18_locus_depth")
    feat = figio.load("tsol18_locus_features")
    cn = figio.load("copy_number_named_loci")
    vf = figio.load("variant_fractions_r2")
    joint = figio.load("joint_copy_number_supported_sets")
    out = figio.REPO / "figures" / "graphical_abstract"

    lines, st_data = statement(joint)
    flank_txt, fl_data = flank_words(cn)
    y69_txt, y69_data = y69_words(vf)

    fig, _ = fs.figure(fs.W2, int(H_MM), rows=0)
    fig.set_layout_engine("none")
    # left: the generic schematic
    ax_l = mm_axes(fig, 0.0, 0.0, LEFT_W, H_MM)
    drawn = draw_concept(ax_l, spec)
    fs.declare_number(1, source="single-copy level of the generic schematic ('1 x', beside 'n x')")

    # right: one real depth step
    d = depth[(depth.contig == CONTIG) & (depth.library == LIBRARY)].sort_values("bin_start1")
    clen = int(d.bin_end.max())
    gs = fig.add_gridspec(1, 1)
    sf = fig.add_subfigure(gs[0, 0])
    loc = fs.LocusFigure(sf, 0, clen)
    mid = (d.bin_start1.to_numpy() + d.bin_end.to_numpy()) / 2.0
    y = d.ratio_gc_corrected.to_numpy()
    x = np.r_[d.bin_start1.iloc[0] - 1, mid, d.bin_end.iloc[-1]]
    yy = np.r_[y[0], y, y[-1]]
    win = int(d.bin_end.iloc[1] - d.bin_start1.iloc[1] + 1)
    ymax = float(np.ceil(y.max())) + 1.0
    ax_d = loc.depth(LIBRARY, x, yy, ymax=ymax, window_bp=win)
    unit = feat[feat.feature_type == "unit"].iloc[0]
    flank = feat[feat.feature_type == "flank_segment"]
    loc.band(int(unit.start1), int(unit.end), fs.text.kb(int(unit.end) - int(unit.start1) + 1, 2).replace(" kb", "-kb")
             + " unit", colour=fs.N100)
    loc.bracket(int(flank.start1.min()), int(flank.end.max()), flank_txt)
    cds = feat[feat.feature_type == "CDS_exon"].sort_values("start1")
    exons = tuple(zip(cds.start1.astype(int), cds.end.astype(int)))
    ax_g = loc.genes([fs.GeneModel("TSOL18", "18k", "+", exons)])
    axes = loc.finish()
    # the H69Y site in a row of its own between depth and gene rows (as in Fig 2)
    ax_s = sf.add_subplot(gs[0, 0], sharex=ax_d)
    ax_s.set_ylim(0, 1)
    ax_s.set_yticks([])
    for sp_ in ax_s.spines.values():
        sp_.set_visible(False)
    ax_s.tick_params(axis="x", bottom=False, labelbottom=False)
    h = feat[feat.feature_type == "variant_site"].iloc[0]
    hx = int(h.start1) / 1e3
    fs.dots(ax_s, hx, 0.5, marker="v", colour=fs.INK, size=fs.MS)
    fs.direct_label(ax_s, hx, 0.5, y69_txt, dx_pt=4)
    fs.subpanel(ax_s, of=ax_d)
    place(fig, ax_d, *ROWS["depth"])
    place(fig, ax_s, *ROWS["sites"])
    place(fig, ax_g, *ROWS["genes"])
    # heads and the statement (both halves of ruling 10, two lines)
    fig.text(R_TEXT / W_MM, 1 - 3.0 / H_MM, fs.gene("TSOL18").replace(r"\mathit", r"\mathbfit") + ", " + fs.species("tsol", bold=True),
             ha="left", va="center", fontweight="bold")
    for yl, txt in zip(STATEMENT_Y, lines):
        fig.text(R_TEXT / W_MM, 1 - yl / H_MM, txt, ha="left", va="center")

    plotted = pd.concat([
        pd.DataFrame(drawn).assign(panel="left"),
        pd.DataFrame([dict(panel="right", element="depth", library=LIBRARY, library_label=S.library_label(LIBRARY),
                           start=int(r.bin_start1), end=int(r.bin_end), window_bp=win,
                           depth_relative_to_single_copy=float(r.ratio_gc_corrected)) for r in d.itertuples()]),
        pd.DataFrame([dict(panel="right", element="unit", start=int(unit.start1), end=int(unit.end),
                           length_bp=int(unit.end) - int(unit.start1) + 1),
                      dict(panel="right", element="H69Y site", start=int(h.start1), end=int(h.end))]),
        pd.DataFrame([dict(panel="right", element="TSOL18 exon", start=a, end=b) for a, b in exons]),
        pd.DataFrame(fl_data), pd.DataFrame([y69_data]), pd.DataFrame(st_data)], ignore_index=True)

    # pixel renderings from the live figure (before save() closes it)
    out.mkdir(parents=True, exist_ok=True)
    renders = []
    for wpx, hpx in PX:
        dpi = min(wpx / fig.get_figwidth(), hpx / fig.get_figheight())
        tmp = out / f"{PID}_{wpx}x{hpx}.tmp.png"
        fig.savefig(tmp, format="png", dpi=dpi, metadata={"Software": None})
        renders.append((tmp, wpx, hpx, dpi))
    fs.save(fig, PID, data=plotted, outdir=out, colour_scale="FAMILY", extra_product=True)
    for tmp, wpx, hpx, dpi in renders:
        im = Image.open(tmp).convert("RGB")
        if im.width > wpx or im.height > hpx:
            raise ValueError(f"pixel render {im.size} exceeds {wpx} x {hpx}")
        canvas = Image.new("RGB", (wpx, hpx), (255, 255, 255))
        canvas.paste(im, ((wpx - im.width) // 2, (hpx - im.height) // 2))
        canvas.save(out / f"{PID}_{wpx}x{hpx}.png", optimize=True, dpi=(round(dpi), round(dpi)))
        tmp.unlink()
        print(f"{PID}: {wpx} x {hpx} px rendering (drawn {im.width} x {im.height} at {dpi:.0f} dpi)", file=sys.stderr)
    figio.report_extra(PID, out)


if __name__ == "__main__":
    figio.main_guard(main, PID)
