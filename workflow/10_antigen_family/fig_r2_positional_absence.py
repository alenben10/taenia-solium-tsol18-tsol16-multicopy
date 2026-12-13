#!/usr/bin/env python3
"""Figure H (round 2, S1-11): the three taeniid array positions and the bracketed H. microstoma interval.
One panel per position (SG001, SG023, SG129).  Upper track: T. multiceps reference window (anchors = grey boxes,
family loci = blue ticks above, the array span = blue bar); lower track: H. microstoma window (anchors found
there = grey boxes; genes inside the bracketed interval = light boxes, orange when the gene has a DeepSig signal
peptide or is Pfam-less and <= 250 aa; the interval = light band).  Grey lines join the same anchor orthogroup.
Input: results/antigen_family/figH_positional_absence_data.tsv (written by 55_r2_synteny_positional.py).
Output: results/antigen_family/figH_positional_absence.{pdf,png}.  No figure title (legend + panel labels only).
Run: nice -n 10 python3 -I workflow/10_antigen_family/fig_r2_positional_absence.py
"""
import importlib.util as _u
from pathlib import Path
import pandas as pd
import matplotlib.patches as mp

_s = _u.spec_from_file_location("figstyle", Path(__file__).with_name("figstyle.py"))
S = _u.module_from_spec(_s); _s.loader.exec_module(S)
plt = S.plt
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
BLUE = S.COL["OAF18"]; ORANGE = S.COL["OAF31"]; ANCH = S.TEXT2; LIGHT = S.COL["other"]; NOFN = S.COL["generic"]
PANEL = {"SG001": "45W/Tso31 array, shared among Taenia species",
         "SG023": "unnamed OAF array, Taenia + Echinococcus",
         "SG129": "unnamed OAF array (+ solitary 18K), Taenia + Echinococcus"}


def main():
    S.setup()
    d = pd.read_csv(RES / "figH_positional_absence_data.tsv", sep="\t")
    ab = pd.read_csv(RES / "r2_synteny_positional_absence.tsv", sep="\t")
    ab = ab[ab.target == "hmic"].set_index("group")
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 8.2))
    YT, YH, H = 1.0, 0.0, 0.16
    for k, (ax, sg) in enumerate(zip(axes, ["SG001", "SG023", "SG129"])):
        p = d[d.panel == sg]
        t = p[p.track == "taeniid_reference"]; h = p[p.track == "hmic"]
        # connectors (same orthogroup)
        ta = t[t.feature == "anchor"]; ha = h[h.feature == "anchor"]
        for og, x in ha.groupby("orthogroup"):
            y = ta[ta.orthogroup == og]
            for r1 in y.itertuples():
                for r2 in x.itertuples():
                    ax.plot([(r1.x_start_kb + r1.x_end_kb) / 2, (r2.x_start_kb + r2.x_end_kb) / 2], [YT - H / 2, YH + H / 2],
                            color=S.GRID, lw=0.8, zorder=1)
        # tracks
        for y0, w in [(YT, t), (YH, h)]:
            ax.plot([0, w.x_end_kb.max()], [y0, y0], color=S.TEXT2, lw=0.6, zorder=2)
        iv = h[h.feature == "interval"].iloc[0]
        ax.add_patch(mp.Rectangle((iv.x_start_kb, YH - 0.22), iv.x_end_kb - iv.x_start_kb, 0.44, color="#eef3fb", zorder=0, lw=0))
        for r in ta.itertuples():
            ax.add_patch(mp.Rectangle((r.x_start_kb, YT - H / 2), max(r.x_end_kb - r.x_start_kb, 1.5), H, color=ANCH, zorder=3, lw=0))
        for r in t[t.feature == "array"].itertuples():
            ax.add_patch(mp.Rectangle((r.x_start_kb, YT + 0.12), r.x_end_kb - r.x_start_kb, 0.05, color=BLUE, zorder=3, lw=0))
        for r in t[t.feature == "family_locus"].itertuples():
            col = NOFN if str(r.label).startswith("noFnIII") else BLUE
            ax.plot([(r.x_start_kb + r.x_end_kb) / 2] * 2, [YT + 0.19, YT + 0.30], color=col, lw=0.9, zorder=3)
        for r in ha.itertuples():
            ax.add_patch(mp.Rectangle((r.x_start_kb, YH - H / 2), max(r.x_end_kb - r.x_start_kb, 1.5), H, color=ANCH, zorder=3, lw=0))
        for r in h[h.feature == "interval_gene"].itertuples():
            col = ORANGE if r.flag in ("signal_peptide", "no_pfam_le250aa") else LIGHT
            ax.add_patch(mp.Rectangle((r.x_start_kb, YH - H / 2), max(r.x_end_kb - r.x_start_kb, 1.5), H, color=col, zorder=3, lw=0))
        a = ab.loc[sg]
        nl = t[(t.feature == "family_locus")]
        ax.text(0, YT + 0.42, f"T. multiceps {t.contig.iloc[0]}:{int(t.win_start.iloc[0]):,}-{int(t.win_end.iloc[0]):,}  "
                f"({len(nl)} family loci in the array; {len(ta)} anchors)", fontsize=7, color=S.TEXT, va="bottom")
        ax.text(0, YH - 0.30, f"H. microstoma {iv.contig}:{int(iv.start):,}-{int(iv.end):,} (bracketed interval, "
                f"{int(a.length_bp) / 1000:.0f} kb, {int(a.n_anchors_left)}+{int(a.n_anchors_right)} anchors)\n"
                f"{int(a.n_genes_overlapping)} genes, 0 FnIII-like, 0 family loci, best six-frame hit {a.best_interval_6frame_bits:g} bits"
                + ("  [track reversed]" if bool(h.flipped.iloc[0]) else ""),
                fontsize=7, color=S.TEXT, va="top")
        ax.text(-0.02, 1.02, "abc"[k], transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
        ax.text(0.0, 1.02, f"{sg}: {PANEL[sg]}", transform=ax.transAxes, fontsize=8, color=S.TEXT, va="bottom")
        ax.set_ylim(-0.75, 1.55)
        ax.set_xlim(-5, max(t.x_end_kb.max(), h.x_end_kb.max()) * 1.02)
        ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xlabel("kb from window start (each track)", fontsize=7, color=S.TEXT2)
    handles = [mp.Patch(color=ANCH, label="anchor gene (low-copy orthogroup; grey lines join the same orthogroup)"),
               mp.Patch(color=BLUE, label="T. multiceps OAF-class locus / array span"),
               mp.Patch(color=NOFN, label="FnIII-less family-associated locus"),
               mp.Patch(color=LIGHT, label="H. microstoma gene in the interval"),
               mp.Patch(color=ORANGE, label="... with signal peptide, or Pfam-less and <= 250 aa (structure predicted; none confident)"),
               mp.Patch(color="#eef3fb", label="bracketed H. microstoma interval")]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=6.5, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(h_pad=1.6)
    S.save(fig, str(RES / "figH_positional_absence"))


if __name__ == "__main__":
    main()
