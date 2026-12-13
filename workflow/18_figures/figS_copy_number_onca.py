#!/usr/bin/env python3
"""`s_copy_number_onca` - copies per haploid genome of the 38 oncA-like loci (W1, GENOTYPE scale).

Second half of the old Fig S9 (A-069, A-070; brief redesign/WP-5.md): one row per oncA-like locus of T. solium WBPS19,
with the data, encodings, labels and assertions of `figS_copy_number_named_oaf.py` (whose functions are used here):
range of the four interpretable libraries other than GA IIx with a median tick, GA IIx as its diamond, 25-mer range of
the two Peruvian genotype 1 libraries as an open bar, discordant rows shaded; rows by the median, highest first.
Target of every value: the locus coding sequence (CDS union).
Inputs: family_loci_depth_summary, kmer_copy_number_loci_tsol, family_loci_membership, family_membership.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
import figS_copy_number_named_oaf as S5  # noqa: E402

FIG_KEY = "s_copy_number_onca"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_copy_number_onca"


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    summ = figio.load("family_loci_depth_summary")
    km = figio.load("kmer_copy_number_loci_tsol")
    loci = figio.load("family_loci_membership")
    genes = figio.load("family_membership")
    df = S5.tidy(summ, km, loci, genes)
    df = df[df.block == "oncA_like"].reset_index(drop=True)
    n = df.locus_key.nunique()
    if n != 38:                     # freeze-2 locus list: 38 oncA-like loci
        raise AssertionError(f"{FIG}: {n} oncA-like loci, expected the 38 of the membership")
    out = figio.outdir()
    msg = S5.check_table(df)
    figio.note(msg)
    print(msg, file=sys.stderr)
    rows = S5.layout(df, ["oncA_like"])
    fig, _ = fs.figure(fs.W1, 195, rows=0)
    body, keyrow = fs.subfigures(fig, 2, 1, height_ratios=[171, 24])
    ax = body.subplots()
    S5.draw_rows(ax, rows, df, len(rows))
    fs.legend(keyrow, S5.key_handles(two_lines=True), where="lower center", ncol=1)
    fig.draw_without_rendering()
    pitch = S5.row_pitch_mm(ax, len(rows))
    if pitch < S5.ROW_MM:
        raise AssertionError(f"{FIG}: row pitch {pitch:.2f} mm < {S5.ROW_MM} mm")
    figio.note(f"{FIG}: row pitch {pitch:.2f} mm")
    print(f"row pitch {pitch:.2f} mm", file=sys.stderr)
    df["row_pitch_mm"] = round(pitch, 2)
    fs.save(fig, FIG, data=df, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
