#!/usr/bin/env python3
"""Figure G (R1-18): array synteny of the named OAF types across taeniid genomes, with flanking anchors and the
syntenic intervals in Echinococcus, H. microstoma and M. corti.

Data: results/antigen_family/synteny_arrays.tsv, data/antigen_family/synteny/projections.tsv (42_synteny.py),
data/antigen_family/loci/all_loci.tsv (all locus classes), annotation genes + OrthoFinder orthogroups.
Panels (generic, re-runnable on a new unit set): for each panel a reference array is chosen in the reference
assembly (largest count of the panel's type); rows = the reference, every other assembly's array in the same
synteny group, otherwise the projection of the reference array into that assembly (anchor-defined syntenic interval;
'bracketed' or 'one_sided'), otherwise the assembly is listed under the panel as 'not placeable'.
Markers: family loci coloured by named type (squares; grey = divergent OAF, light grey = generic-FnIII/weak loci of
all_loci.tsv), low-copy anchor genes as black ticks; anchors whose orthogroup occurs in the neighbouring row are
connected.  Rows are flipped when most shared anchors run in reverse order relative to the row above.
Outputs: results/antigen_family/figG_array_synteny.{pdf,png}, figG_array_synteny_data.tsv
Run: nice -n 10 python3 -I workflow/10_antigen_family/fig_synteny.py
"""
import collections, importlib.util as _u, sys
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)
sys.path.insert(0, str(Path(__file__).parent))
import figstyle as FS  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

TCOL = {"18K": FS.COL["OAF18"], "16K": FS.COL["OAF16"], "45W": FS.COL["OAF45W"], "Tso31": FS.COL["OAF31"],
        "EG95": FS.COL["OAF95"], "oncB": FS.COL["OAFhtB"], "oncA_like": FS.COL["oncA-like"],
        # final (round-1) classes via 49_r1_lib.loci_table: named types = A1's named_type_call
        "OAF_divergent": "#7a7a7a", "noFnIII": "#b3a6f0", "weak_core_like": "#c4c4c4", "generic_FnIII": "#c4c4c4",
        "weak": "#c4c4c4"}
TLAB = {"18K": "18K (TSOL18/To18/TSA-18)", "16K": "16K (TSOL16/To16)", "45W": "45W (TSO45/To45W/TSA-9)",
        "Tso31": "Tso31", "EG95": "EG95/EM95", "oncB": "oncB", "oncA_like": "oncA-like",
        "OAF_divergent": "OAF, unnamed (divergent)", "noFnIII": "family-associated, no FnIII unit",
        "weak_core_like": "generic-FnIII / ambiguous / no-call locus"}
ORDER = ["tmul", "tsag", "tasi", "tsol_wbps", "tsol_mex", "htae", "egra", "emul", "hmic", "mcor"]
SHORT = {"tmul": "T. multiceps", "tsag": "T. saginata", "tasi": "T. asiatica", "tsol_wbps": "T. solium WBPS",
         "tsol_mex": "T. solium GCA Mex", "tsol_hua": "T. solium Huancayo", "tsol_pun": "T. solium pooled Peru",
         "htae": "H. taeniaeformis", "egra": "E. granulosus", "emul": "E. multilocularis", "hmic": "H. microstoma",
         "mcor": "M. corti"}
# (panel title, selector column in synteny_arrays, reference assembly)
PANELS = [("45W/Tso31 array", "n_45W", "tmul"), ("18-kDa type (To18 array)", "n_18K", "tmul"),
          ("16-kDa type", "n_16K", "tmul"), ("round-0 'EG95-type' clade: Taenia arrays", "r0:EG95_type_r0", "tmul"),
          ("round-0 'EG95-type' clade: Echinococcus arrays", "r0:EG95_type_r0", "egra"),
          ("EG95 vaccine-antigen genes (E. granulosus)", "r0:EG95_sensu_stricto", "egra")]
PAD = 120_000


def count(arrays, sel):
    if sel.startswith("r0:"):
        c = sel[3:]
        return arrays.r0_tree_clades.fillna("NA").map(
            lambda v: sum(int(x.split(":")[1]) for x in str(v).split(";") if x.split(":")[0] == c) if v != "NA" else 0)
    return arrays[sel]


def main():
    FS.setup()
    arrays = pd.read_csv(L.RES / "synteny_arrays.tsv", sep="\t", keep_default_na=False, na_values=[""])
    proj = pd.read_csv(L.SYN / "projections.tsv", sep="\t", keep_default_na=False, na_values=[""])
    loci = L.loci_table()
    g2 = pd.read_csv(L.ROOT / "data/orthology/gene2hog.tsv", sep="\t")
    g2["tag"] = g2.of_id.str.split("|").str[0]; g2["gene"] = g2.of_id.str.split("|", n=1).str[1]
    ogof = {t: dict(zip(d.gene, d.hog_N0)) for t, d in g2.groupby("tag")}
    gc = pd.read_csv(L.OF_DIR / "Orthogroups/Orthogroups.GeneCount.tsv", sep="\t", index_col=0)[L.OF_SPECIES]
    lowcopy = set(gc[(gc <= 2).all(axis=1) & ((gc >= 1).sum(axis=1) >= 4)].index)
    anc = pd.read_csv(L.RES / "synteny_anchors.tsv", sep="\t", keep_default_na=False, na_values=[""])

    def win(ids, s0, e0):
        """window = arrays + their 6 innermost anchors per side, at most array +/- 400 kb (min PAD)."""
        a = anc[anc.array_id.isin(ids) & (anc["rank"] <= 6)]
        lo = min([s0 - PAD] + list(a.start)); hi = max([e0 + PAD] + list(a.end))
        return max(1, max(lo, s0 - 400_000)), min(hi, e0 + 400_000)

    genes = {}
    rows_out, panels = [], []
    for title, sel, ref in PANELS:
        arrays["_n"] = count(arrays, sel)
        cand = arrays[(arrays.tag == ref) & (arrays._n > 0)].sort_values(["_n", "n_anchors"], ascending=False)
        if not len(cand):
            continue
        ra = cand.iloc[0]
        near = cand[(cand.contig == ra.contig) & (cand.start <= ra.end + 500_000) & (cand.end >= ra.start - 500_000)]
        w0, w1 = win(list(near.array_id), int(near.start.min()), int(near.end.max()))
        rows = [dict(tag=ref, contig=ra.contig, start=w0, end=w1,
                     label=f"{SHORT[ref]} {ra.contig}", kind="array " + ",".join(near.array_id))]
        notplaced = []
        sg = ra.synteny_group
        for t in [x for x in ORDER if x != ref]:
            same = arrays[(arrays.tag == t) & (arrays.synteny_group == sg)] if str(sg).startswith("SG") else arrays.iloc[0:0]
            if len(same):
                b = same.sort_values("n_loci", ascending=False).iloc[0]
                w0, w1 = win([b.array_id], int(b.start), int(b.end))
                rows.append(dict(tag=t, contig=b.contig, start=w0, end=w1,
                                 label=f"{SHORT[t]} {b.contig}", kind=f"array {b.array_id} ({b.placement})"))
                continue
            pr = proj[(proj.array_id.isin(near.array_id)) & (proj.target == t) &
                      proj.status.isin(["bracketed", "one_sided"])].sort_values("n_cluster", ascending=False)
            if len(pr):
                p = pr.iloc[0]
                s0, e0 = int(float(p.interval_start)), int(float(p.interval_end))
                if e0 - s0 > 1_000_000:
                    m = (s0 + e0) // 2; s0, e0 = m - 500_000, m + 500_000
                rows.append(dict(tag=t, contig=p.contig, start=max(1, s0 - 50_000), end=e0 + 50_000,
                                 label=f"{SHORT[t]} {p.contig}", kind=f"interval ({p.status}, {int(float(p.n_cluster))} anchors)"))
            else:
                own = arrays[(arrays.tag == t) & (count(arrays, sel) > 0)]
                if len(own):
                    notplaced.append(f"{SHORT[t]}: {len(own)} array(s), {int(own.n_anchors.sum())} anchors")
        panels.append((title, rows, notplaced))

    fig_h = sum(0.42 * len(r) + 0.9 for _, r, _ in panels) + 0.8
    fig, axes = plt.subplots(len(panels), 1, figsize=(7.2, fig_h),
                             gridspec_kw=dict(height_ratios=[len(r) + 1.6 for _, r, _ in panels]))
    used_types = set()
    for ax, (title, rows, notplaced) in zip(axes, panels):
        width = max(r["end"] - r["start"] for r in rows)
        prev = None
        for i, r in enumerate(rows):
            y = -i
            t = r["tag"]
            if t not in genes and L.ASM[t][2] is not None:
                genes[t] = L.genes(t)
            gg = genes.get(t, pd.DataFrame(columns=["gene_id", "contig", "start", "end", "strand"]))
            gg = gg[(gg.contig == r["contig"]) & (gg.end >= r["start"]) & (gg.start <= r["end"])].copy()
            gg["og"] = gg.gene_id.map(ogof.get(t, {}))
            gg = gg[gg.og.isin(lowcopy)]
            lo = loci[(loci.tag == t) & (loci.contig == r["contig"]) & (loci.end >= r["start"]) & (loci.start <= r["end"])]
            lo = lo[~lo.locus.isin([])]
            pos = {o: (s + e) / 2 for o, s, e in zip(gg.og, gg.start, gg.end)}
            flip = False
            if prev is not None:
                sh = [o for o in pos if o in prev[0]]
                if len(sh) >= 2:
                    import itertools
                    c = sum(1 if (pos[a] - pos[b]) * (prev[0][a] - prev[0][b]) > 0 else -1 for a, b in itertools.combinations(sh, 2))
                    flip = c < 0 if not prev[1] else c > 0
            x = (lambda p, r=r, flip=flip: ((r["end"] - p) if flip else (p - r["start"])) / 1000.0)
            ax.plot([0, (r["end"] - r["start"]) / 1000], [y, y], color=FS.GRID, lw=2, solid_capstyle="butt", zorder=1)
            for o, p in pos.items():
                ax.plot([x(p)], [y], marker="|", ms=7, mew=1.2, color=FS.TEXT, zorder=3)
                rows_out.append(dict(panel=title, row=i, row_label=r["label"], row_kind=r["kind"], tag=t, contig=r["contig"],
                                     win_start=r["start"], win_end=r["end"], flipped=flip, feature="anchor_gene", id=o,
                                     start=int(p), end=int(p), type="anchor", x_kb=round(x(p), 2)))
            if prev is not None:
                for o, p in pos.items():
                    if o in prev[0]:
                        ax.plot([x(p), prev[2](prev[0][o])], [y + 0.12, y + 0.88], color=TEXT_CONN, lw=0.5, zorder=0)
            for lr in lo.sort_values("named_type", key=lambda s: s.map({"generic_FnIII": 0, "weak": 0, "weak_core_like": 0}).fillna(1)).itertuples():
                ty = lr.named_type if lr.named_type in TCOL else "weak_core_like"
                big = ty not in ("weak_core_like", "generic_FnIII", "weak", "noFnIII")
                ax.plot([x((lr.start + lr.end) / 2)], [y], marker="s", ms=6.5 if big else 4, color=TCOL[ty],
                        mec="white", mew=0.6, zorder=4 if big else 2)
                used_types.add(ty if (big or ty == "noFnIII") else "weak_core_like")
                rows_out.append(dict(panel=title, row=i, row_label=r["label"], row_kind=r["kind"], tag=t, contig=r["contig"],
                                     win_start=r["start"], win_end=r["end"], flipped=flip, feature="locus", id=lr.locus,
                                     start=lr.start, end=lr.end, type=lr.named_type, x_kb=round(x((lr.start + lr.end) / 2), 2)))
            ax.text(-0.012 * width / 1000, y, f"{r['label']}" + (" (rev)" if flip else ""), ha="right", va="center",
                    fontsize=6.5, color=FS.TEXT)
            ax.text((r["end"] - r["start"]) / 1000 + 0.012 * width / 1000, y, r["kind"], ha="left", va="center",
                    fontsize=5.5, color=FS.TEXT2)
            prev = (pos, flip, x)
        ax.set_title(title, loc="left", fontsize=8, color=FS.TEXT, pad=3)
        ax.set_ylim(-len(rows) + 0.4 - (0.6 if notplaced else 0), 0.6)
        ax.set_xlim(0, width / 1000)
        ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.tick_params(axis="x", labelsize=6)
        ax.set_xlabel("kb from window start", fontsize=6, color=FS.TEXT2, labelpad=1)
        if notplaced:
            ax.text(0, -len(rows) + 0.15, "not placeable (no/too few anchors): " + "; ".join(notplaced), fontsize=5.5,
                    color=FS.TEXT2, va="top")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="s", ls="", color=TCOL[t], label=TLAB[t], ms=6) for t in TCOL if t in used_types and t in TLAB]
    hs.append(Line2D([], [], marker="|", ls="", color=FS.TEXT, label="low-copy anchor gene (orthogroup)", ms=7))
    fig.legend(handles=hs, loc="lower center", ncol=3, fontsize=6, bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(left=0.24, right=0.80, hspace=0.75, bottom=0.07, top=0.98)
    FS.save(fig, str(L.RES / "figG_array_synteny"))
    pd.DataFrame(rows_out).to_csv(L.RES / "figG_array_synteny_data.tsv", sep="\t", index=False, na_rep="NA")
    print("panels", len(panels), "features", len(rows_out))


TEXT_CONN = "#9c9c9c"

if __name__ == "__main__":
    main()
