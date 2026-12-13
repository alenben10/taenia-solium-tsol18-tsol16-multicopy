#!/usr/bin/env python3
"""Re-creates figures/style/samples/sample_2_* through the public figstyle API only. ALL VALUES ARE SYNTHETIC.

The samples put FAMILY-coloured strip points (panel B) next to GENOTYPE-coloured library markers (panels A, C), which
STYLE_GUIDE 4.8.1 forbids in one figure; the demos therefore keep the GENOTYPE panels here (copy number, read
fractions, heat map) and draw the structure-score strip in demo_misc.py (FigS904, panel D). See figures/DEVIATIONS.md.

    python demo_sample2.py            -> tests/out/FigS901.* (170 mm) and FigS902.* (85 mm)
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np            # noqa: E402
import pandas as pd           # noqa: E402

import figstyle as fs         # noqa: E402

OUT = HERE / "out"
LOCI = ["TSOL18", "TSOL16", "Tso31", "TSO45-1", "TSO45-4"]
CENTRE = [4.6, 4.1, 1.05, 2.3, 1.9]
FRACTION_ROWS = [("SRR524725", 34, 131), ("SRR522869", 21, 86), ("SRR646564", 38, 152), ("SRR650708", 19, 90),
                 ("SRR644531", 0, 13)]
HEAT_SPECIES = ["tsol", "tsag", "tmul", "egra", "hmic", "sman"]
HEAT_STAGES = ["egg", "oncosphere", "metacestode", "adult"]
HEAT = np.array([[3.1, np.nan, 1.2, np.nan], [np.nan, 4.2, 0.8, 0.3], [np.nan, 4.8, 1.5, 0.6],
                 [np.nan, 3.9, 0.0, 0.4], [0.0, 0.0, 0.0, 0.0], [0.0, np.nan, np.nan, 0.0]])


def copy_number_data(rng):
    rows = []
    for locus, c in zip(LOCI, CENTRE):
        v = c * np.exp(rng.normal(0, 0.16, len(fs.semantics.FIVE_INTERPRETABLE)))
        for acc, x in zip(fs.semantics.FIVE_INTERPRETABLE, v):
            rows.append(dict(panel="copy_number", locus=locus, library=acc, depth_ratio=round(float(x), 3)))
    return pd.DataFrame(rows)


def panel_copy_number(ax, df):
    fs.band(ax, 0.6, 1.5, "single-copy band")
    fs.ref_line(ax, 1.0, None)
    for i, locus in enumerate(LOCI):
        sub = df[df.locus == locus]
        fs.library_points(ax, i, dict(zip(sub.library, sub.depth_ratio)))
    ax.set_yscale("log")
    ax.set_ylim(0.4, 12)
    fs.text.plain_log_axis(ax.yaxis, ticks=[1, 10])
    ax.set_xticks(range(len(LOCI)))
    fs.set_tick_labels(ax.xaxis, LOCI, kind="gene")
    ax.set_xlim(-0.6, len(LOCI) - 0.4)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Depth relative to\nsingle-copy depth")


def panel_read_fraction(ax):
    for i, (acc, k, n) in enumerate(FRACTION_ROWS):
        fs.binomial_row(ax, i, k, n, accession=acc, scale=100)
    fs.declare_number(1, source="reference label: expected fraction of one copy in four / five")
    fs.declare_number(4, source="reference label: one copy in four")
    fs.declare_number(5, source="reference label: one copy in five")
    fs.ref_line(ax, 25, fs.ref_label("one_in_four"), orient="v", ha="left")
    fs.ref_line(ax, 20, "1 in 5", orient="v", second=True, ha="right")
    ax.set_yticks(range(len(FRACTION_ROWS)))
    ax.set_yticklabels([fs.library_label(r[0], two_lines=True) for r in FRACTION_ROWS])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(FRACTION_ROWS) - 0.5, -0.6)
    ax.set_xlim(0, 60)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("Reads with Y69 (%)")
    ax.spines["left"].set_visible(False)


def panel_heatmap(sf, ax):
    norm = fs.seq_norm(0, 5)
    fs.heatmap(ax, HEAT, norm=norm, fmt="{:.1f}", row_labels=HEAT_SPECIES, col_labels=HEAT_STAGES,
               row_kind="species", annotate=True, cell_mm=(14, 6.5))
    fs.colourbar(sf, ax, cmap="seq_blue", norm=norm, label="log2(TPM + 1)", ticks=[0, 1, 2, 3, 4, 5], length_mm=25)


def data_frame(cn):
    fr = pd.DataFrame([dict(panel="read_fraction", library=a, k=k, n=n) for a, k, n in FRACTION_ROWS])
    hm = pd.DataFrame([dict(panel="heatmap", species=s, stage=st, log2_tpm_plus_1=HEAT[i, j])
                       for i, s in enumerate(HEAT_SPECIES) for j, st in enumerate(HEAT_STAGES)])
    return pd.concat([cn, fr, hm], ignore_index=True)


def build_double():
    fs.use()
    rng = fs.RNG()
    cn = copy_number_data(rng)
    fig, _ = fs.figure(fs.W2, 130, rows=0)
    top, bottom = fs.subfigures(fig, 2, 1, height_ratios=[1.15, 1])
    a, b = top.subplots(1, 2, width_ratios=[1.6, 1])
    panel_copy_number(a, cn)
    panel_read_fraction(b)
    fs.key(top, "GENOTYPE", present=fs.semantics.FIVE_INTERPRETABLE + ["SRR644531"], ncol=2,
           range_label="range across the five interpretable libraries")
    c = bottom.subplots()
    panel_heatmap(bottom, c)
    fs.legend(bottom, fs.cell_handles(zero=True, not_detected=False, not_assessed=True,
                                      labels={"zero": "0 = measured zero", "not_assessed": "no library for this stage"}),
              where="right center")
    fs.synthetic_note(fig)
    fs.panel_letters([a, b, c])
    return fig, data_frame(cn)


def build_single():
    fs.use()
    rng = fs.RNG()
    cn = copy_number_data(rng)
    fig, _ = fs.figure(fs.W1, 150, rows=0)
    s1, s2 = fs.subfigures(fig, 2, 1, height_ratios=[1.45, 1])
    a = s1.subplots()
    panel_copy_number(a, cn)
    fs.key(s1, "GENOTYPE", present=fs.semantics.FIVE_INTERPRETABLE + ["SRR644531"],
           range_label="range across the five interpretable libraries")
    b = s2.subplots()
    panel_read_fraction(b)
    fs.synthetic_note(fig)
    fs.panel_letters([a, b])
    fr = pd.DataFrame([dict(panel="read_fraction", library=x, k=k, n=n) for x, k, n in FRACTION_ROWS])
    return fig, pd.concat([cn, fr], ignore_index=True)


def main(strict=True):
    OUT.mkdir(exist_ok=True)
    fig, df = build_double()
    p1 = fs.save(fig, "FigS901", data=df, outdir=OUT, colour_scale="GENOTYPE", strict=strict, inputs=[])
    fig, df = build_single()
    p2 = fs.save(fig, "FigS902", data=df, outdir=OUT, colour_scale="GENOTYPE", strict=strict, inputs=[])
    return p1, p2


if __name__ == "__main__":
    main(strict="--draft" not in sys.argv)
