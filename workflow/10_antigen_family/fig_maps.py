#!/usr/bin/env python3
"""Figures (b) locus / tandem-array map per T. solium assembly, (c) gene-structure comparison curated vs
annotated with egg RNA-seq support, (d) variant map on the vaccine-antigen proteins.
Plotted data are written next to each figure (*_data.tsv).

Round 1: figure B shows the FINAL (frozen domain-level rule) OAF loci: rows of family_loci.tsv with in_final_OAF_set
(colour = named_type_call_r1, hatching = not canonical_small_antigen_r1) plus family_loci_r1_additions.tsv, so it
needs 28_locus_tables_r1.py to have run.  Figures C and D show fixed, named T. solium loci (curated models, RNA-seq,
isolate variation) and do not depend on membership.
Run: nice -n 10 python3 -I workflow/10_antigen_family/fig_maps.py [b] [c] [d]   (default all; 1 thread, < 1 min)"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import re, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import figstyle as fs
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

ROOT = Path(__file__).resolve().parents[2]; RES = ROOT / "results/antigen_family"; D = ROOT / "data/antigen_family"
SAM = _ap.env_tool("samtools", "adhesome-antigen")
fs.setup()
F = pd.read_csv(RES / "family_loci.tsv", sep="\t")
ASM = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
ASM_LAB = {"tsol_wbps": "WBPS19 TsM (Mexico)", "tsol_mex": "GCA_001870725.1 TsM (Mexico)",
           "tsol_hua": "GCA_002082475.1 Huancayo (Peru)", "tsol_pun": "GCA_002221735.1 pooled Peru"}
NAMES = {"OG020": "TSOL18", "OG030": "TSOL16", "OG004": "Tso31", "OG003": "TSO45-4-type", "OG045": "TSO45-1A-like",
         "OG006": "TSO45-like (TsM_000794200)", "OG018": "TSO45-like (TsM_001089600)", "OG005": "Tso31-like"}
COMP_COL = {"complete": "#257de0", "partial_contig_edge": "#f2a600", "disrupted": "#ec4647",
            "incomplete_alignment": "#9c9c9c", "ORF_fragment": "#cfcfcf"}


# Figure B uses the FINAL (round-1) classes: family_loci.tsv rows with in_final_OAF_set (columns family_class_r1,
# canonical_small_antigen_r1, named_type_call_r1 written by 28_locus_tables_r1.py) + the final-OAF loci that are not
# rows of family_loci.tsv (family_loci_r1_additions.tsv).  Round-0 rows that are not OAF any more are drawn as
# outlines on the tracks (none on the plotted contigs at the time of writing) and are not counted in b1.
TYPE_GROUP = {"18K": "18K", "16K": "16K", "45W_d1": "45W", "45W_d2": "45W", "Tso31_d1": "Tso31", "Tso31_d2": "Tso31",
              "EG95": "EG95", "oncB": "oncB", "divergent_unnamed": "unnamed"}
# categorical slots 1-6 of the module palette (validated: adjacent CVD dE >= 11.8; labels give the relief for the
# < 3:1 contrast slots); unnamed OAF loci in neutral grey; loci that are not OAF under the final rule: outline only
TYPE_COL = {"18K": "#257de0", "16K": "#f47230", "45W": "#00b894", "Tso31": "#f2a600", "EG95": "#ee7fac",
            "oncB": "#008a17", "unnamed": "#9c9c9c", "not_OAF": "none"}
TYPE_LAB = {"18K": "18K type", "16K": "16K type", "45W": "45W type (d1/d2)", "Tso31": "Tso31 type (d1/d2)",
            "EG95": "EG95 type", "oncB": "oncB type", "unnamed": "OAF, no named-type call (divergent)",
            "not_OAF": "round-0 core locus, not OAF under the final rule"}
STATUS = {"complete": "complete", "complete_alignment": "complete", "partial_contig_edge": "partial_contig_edge",
          "disrupted": "disrupted", "incomplete_alignment": "incomplete_alignment", "ORF_fragment": "ORF_fragment"}


def final_loci():
    """All loci of the 4 T. solium assemblies for figure B, one row per locus, with the final class columns."""
    t = F[F.assembly_tag.isin(ASM)].copy()
    t = t.assign(tag=t.assembly_tag, in_family_loci_tsv=True, family_class=t.family_class_r1,
                 named_type_call=t.named_type_call_r1, canonical_small_antigen=t.canonical_small_antigen_r1.astype(str),
                 final_OAF=t.in_final_OAF_set.astype(str).eq("True"))
    A = pd.read_csv(RES / "family_loci_r1_additions.tsv", sep="\t")
    A = A[A.tag.isin(ASM)].assign(in_family_loci_tsv=False, final_OAF=True, orthogroup=np.nan,
                                  canonical_small_antigen=lambda d: d.canonical_small_antigen.astype(str))
    cols = ["tag", "locus", "source", "contig", "contig_len", "start", "end", "strand", "completeness", "family_class",
            "named_type_call", "canonical_small_antigen", "orthogroup", "in_family_loci_tsv", "final_OAF"]
    X = pd.concat([t[cols], A[cols]], ignore_index=True)
    assert X.locus.is_unique, "a locus is both a row of family_loci.tsv and of family_loci_r1_additions.tsv"
    X["status"] = X.completeness.map(STATUS)
    X["type_group"] = [TYPE_GROUP.get(c, "unnamed") if o else "not_OAF" for c, o in zip(X.named_type_call, X.final_OAF)]
    return X


def fig_b():
    X = final_loci()
    t = X[X.final_OAF]
    cnt = t.groupby(["tag", "status"]).size().unstack(fill_value=0).reindex(ASM).fillna(0).astype(int)
    cnt = cnt[[c for c in COMP_COL if c in cnt.columns]]
    extra = t.groupby("tag").in_family_loci_tsv.agg(lambda s: int((~s).sum())).reindex(ASM)
    cnt.assign(total=cnt.sum(axis=1), of_which_not_in_round0_family_loci=extra.values).to_csv(RES / "figB_counts_data.tsv", sep="\t")
    # array tracks: Tso31/TSO45 array contig per assembly + TSOL18 and TSOL16 contigs (located by the round-0 isolate
    # orthogroups of the curated reference genes; the loci drawn on them are ALL loci of the contig)
    tracks = []
    for a in ASM:
        x = X[X.tag == a]
        for og in ["OG004", "OG020", "OG030"]:
            r = x[x.orthogroup == og]
            if len(r):
                c = r.iloc[0].contig
                tracks.append((a, og, c, int(r.iloc[0].contig_len), x[x.contig == c].sort_values("start")))
    fig = plt.figure(figsize=(9.5, 10.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 4.2], hspace=0.3)
    ax = fig.add_subplot(gs[0])
    left = np.zeros(len(cnt))
    for c in cnt.columns:
        ax.barh(range(len(cnt)), cnt[c], left=left, color=COMP_COL[c], edgecolor="white", lw=1, label=c.replace("_", " "), height=0.6)
        for i, v in enumerate(cnt[c]):
            if v >= 4:
                ax.text(left[i] + v / 2, i, str(v), ha="center", va="center", fontsize=6.5,
                        color="white" if c in ("complete", "disrupted") else fs.TEXT)
        left += cnt[c].values
    for i, a in enumerate(cnt.index):
        ax.text(left[i] + 1, i, f"{int(left[i])}  ({int(extra[a])} not in round-0 family_loci)", va="center", fontsize=6.3, color=fs.TEXT2)
    ax.set_xlim(0, left.max() * 1.42)
    ax.set_yticks(range(len(cnt))); ax.set_yticklabels([ASM_LAB[a] for a in cnt.index], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel("OAF loci under the final rule (OAF_member + OAF_oncA_mixed; genome search)")
    ax.legend(fontsize=6.5, loc="center left", bbox_to_anchor=(1.01, 0.5), ncol=1)
    ax.set_title("b1  final-rule OAF loci per assembly by model status", loc="left", fontsize=9)
    ax2 = fig.add_subplot(gs[1])
    rows = []
    y = 0
    labels = []
    for a, og, c, L, loci in tracks:
        ax2.plot([0, L / 1000], [y, y], color=fs.TEXT2, lw=1.2, solid_capstyle="butt")
        ax2.plot([0, 0], [y - 0.18, y + 0.18], color=fs.TEXT2, lw=1); ax2.plot([L / 1000] * 2, [y - 0.18, y + 0.18], color=fs.TEXT2, lw=1)
        level_end = {}
        for r in loci.itertuples():
            s, e = r.start / 1000, r.end / 1000
            col = TYPE_COL[r.type_group]
            dx = (e - s) if r.strand == "+" else -(e - s)
            x0 = s if r.strand == "+" else e
            canon = r.canonical_small_antigen == "True"
            ax2.add_patch(FancyArrow(x0, y, dx, 0, width=0.32, head_width=0.32, head_length=min(0.6, abs(dx) * 0.5),
                                     length_includes_head=True, facecolor=col, alpha=1 if r.source == "miniprot" else 0.45,
                                     edgecolor=fs.TEXT if (r.type_group == "not_OAF" or not canon) else "none",
                                     lw=0.6 if (r.type_group == "not_OAF" or not canon) else 0,
                                     hatch="////" if (r.final_OAF and not canon) else None))
            nm = NAMES.get(str(r.orthogroup), "")
            if not nm and r.type_group not in ("unnamed", "not_OAF"):
                nm = str(r.named_type_call).replace("_", " ")
            if nm and r.completeness == "disrupted":
                nm += " ψ"
            if nm and r.completeness == "partial_contig_edge":
                nm += " (edge)"
            if not r.in_family_loci_tsv:
                nm = (nm + " +").strip()
            if nm:
                xm = (s + e) / 2
                half = 0.24 * len(nm) + 0.4  # approx. half label width in kb at fontsize 6 (axis 66 kb ~ 8 in)
                # lowest label level whose previous label ends left of this one (no overlapping labels)
                lvl = next(k for k in range(10) if level_end.get(k, -1e9) < xm - half)
                level_end[lvl] = xm + half
                ax2.text(xm, y + 0.22 + 0.34 * lvl, nm, ha="center", va="bottom", fontsize=6, color=fs.TEXT)
            rows.append(dict(assembly=a, track=og, contig=c, contig_len=L, locus=r.locus, start=r.start, end=r.end, strand=r.strand,
                             orthogroup=r.orthogroup, completeness=r.completeness, source=r.source,
                             in_family_loci_tsv=r.in_family_loci_tsv, family_class_r1=r.family_class,
                             named_type_call_r1=r.named_type_call, canonical_small_antigen_r1=r.canonical_small_antigen,
                             type_group=r.type_group, label=nm))
        labels.append((y, f"{ASM_LAB[a]}  |  {c}  ({L / 1000:.0f} kb)"))
        y -= 1.45
    for yy, lab in labels:
        ax2.text(0, yy - 0.42, lab, ha="left", va="center", fontsize=6, color=fs.TEXT2)
    ax2.set_xlim(-0.5, 66); ax2.set_ylim(y + 0.2, 1.1)
    ax2.set_yticks([]); ax2.spines["left"].set_visible(False); ax2.set_xlabel("contig position (kb)")
    ax2.set_title("b2  contigs carrying the Tso31/TSO45 array, TSOL18 and TSOL16: every locus on the contig\n"
                  "(colour = final named-type label, a similarity label, not a clade; hatched = OAF but not a canonical small antigen;\n"
                  " pale = ORF-only exon hits; ψ = frameshift/stop; + = final-rule OAF locus not in round-0 family_loci)",
                  loc="left", fontsize=8.5)
    present = [g for g in TYPE_COL if g in {q["type_group"] for q in rows}]
    handles = [Rectangle((0, 0), 1, 1, facecolor=TYPE_COL[g], edgecolor=fs.TEXT if g == "not_OAF" else "none", lw=0.6)
               for g in present]
    handles.append(Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=fs.TEXT, lw=0.6, hatch="////"))
    ax2.legend(handles, [TYPE_LAB[g] for g in present] + ["OAF, not canonical small antigen (> 2 units, > 300 aa or non-OAF unit)"],
               fontsize=6.3, loc="upper left", bbox_to_anchor=(0.0, -0.06), ncol=3, handlelength=1.4, columnspacing=1.2)
    pd.DataFrame(rows).to_csv(RES / "figB_tracks_data.tsv", sep="\t", index=False, na_rep="NA")
    fs.save(fig, RES / "figB_tsol_locus_map")


def depth(bam, ctg, s, e):
    if not Path(str(bam) + ".bai").exists():
        return None
    out = subprocess.run(f"{SAM} depth -a -r {ctg}:{s}-{e} {bam}", shell=True, capture_output=True, text=True).stdout
    v = np.zeros(e - s + 1)
    for l in out.splitlines():
        x = l.split("\t"); v[int(x[1]) - s] = int(x[2])
    return v


def fig_c():
    cur = pd.read_csv(D / "curation/tsol_models.tsv", sep="\t").set_index("locus")
    rna = pd.read_csv(RES / "rnaseq_locus_support.tsv", sep="\t")
    loci = [("tsol_wbps:L050", "TSOL18"), ("tsol_wbps:L079", "TSOL16A"), ("tsol_wbps:L012", "Tso31a"),
            ("tsol_wbps:L014", "TSO45-like TsM_000794200"), ("tsol_wbps:L047", "TSO45-like TsM_001089600"),
            ("tsol_wbps:L084", "egg-expressed OAF TsM_000120000")]
    fig, axes = plt.subplots(len(loci), 1, figsize=(9, 1.55 * len(loci)))
    rows = []
    for ax, (lid, nm) in zip(axes, loci):
        c = cur.loc[lid]
        cds = [tuple(map(int, x.split("-"))) for x in c.exons.split(",")]
        ann = [tuple(map(int, x.split("-"))) for x in str(c.existing_model_cds).split(",") if "-" in x]
        s = min([a for a, b in cds + ann]) - 600; e = max([b for a, b in cds + ann]) + 600
        s = max(1, s)
        tot = None
        for run in ["SRR14668032", "SRR14668033"]:
            v = depth(D / f"rnaseq/{run}.tsol_wbps.bam", c.contig, s, e)
            if v is not None:
                tot = v if tot is None else tot + v
        if tot is not None:
            mx = max(tot.max(), 1)
            ax.fill_between(np.arange(s, e + 1), 2.2, 2.2 + 1.6 * tot / mx, color="#9c9c9c", lw=0, step="mid")
            ax.text(e, 3.85, f"egg depth max {int(mx)}", ha="right", fontsize=6, color=fs.TEXT2)
        for yy, ex, col, lab in [(1.4, cds, "#257de0", "curated"), (0.5, ann, "#f47230", f"WBPS19 {c.existing_model if isinstance(c.existing_model, str) else 'none'}")]:
            if ex:
                ax.plot([ex[0][0], ex[-1][1]], [yy, yy], color=fs.TEXT2, lw=0.8)
            for a, b in ex:
                ax.add_patch(Rectangle((a, yy - 0.25), b - a + 1, 0.5, color=col, lw=0))
            ax.text(s - (e - s) * 0.01, yy, lab, ha="right", va="center", fontsize=6.5)
        rr = rna[rna.locus == lid]
        sup = ";  ".join(f"{r.library}: introns {r.curated_introns_supported}/{r.curated_introns} [{r.curated_intron_reads}] reads; "
                         f"WBPS model introns {r.annotated_introns_supported}/{r.annotated_introns}; exon RPM {r.exon_rpm}"
                         for r in rr.itertuples() if r.library.startswith("egg"))
        ax.set_title(f"{nm}  ({lid}, {c.contig}:{c.start}-{c.end} {c.strand}; WBPS model: {c.existing_model_class})", loc="left", fontsize=7.5)
        ax.text(s, -0.35, sup, fontsize=5.6, color=fs.TEXT2, va="top")
        ax.set_xlim(s, e); ax.set_ylim(-0.9, 4.0); ax.set_yticks([])
        ax.spines["left"].set_visible(False); ax.tick_params(axis="x", labelsize=6)
        rows.append(dict(locus=lid, name=nm, contig=c.contig, curated_exons=c.exons, annotated_model=c.existing_model,
                         annotated_exons=c.existing_model_cds, class_=c.existing_model_class, rnaseq=sup))
    fig.tight_layout(h_pad=0.6)
    pd.DataFrame(rows).to_csv(RES / "figC_gene_structures_data.tsv", sep="\t", index=False)
    fs.save(fig, RES / "figC_gene_structure_rnaseq")


def fig_d():
    iv = pd.read_csv(RES / "isolate_variation.tsv", sep="\t")
    cur = pd.read_csv(D / "curation/tsol_models.tsv", sep="\t").set_index("locus")
    ft = pd.read_csv(D / "curation/tsol_protein_features.tsv", sep="\t").set_index("id")
    prots = [("tsol_wbps:L050", "TSOL18"), ("tsol_wbps:L079", "TSOL16A"), ("tsol_wbps:L012", "Tso31a"), ("tsol_mex:L094", "TSO45-4-type two-FnIII product (mex; WBPS copy at contig edge)")]
    fig, axes = plt.subplots(len(prots), 1, figsize=(9, 1.25 * len(prots)))
    rows = []
    for ax, (lid, nm) in zip(axes, prots):
        f = ft.loc[lid]; L = int(f.length)
        ax.add_patch(Rectangle((0.5, -0.2), L, 0.4, color="#e6e6e6", lw=0))
        sp = int(f.sp_deepsig_cleave_after) if str(f.sp_deepsig_cleave_after) not in ("nan", "") else 0
        if sp:
            ax.add_patch(Rectangle((0.5, -0.2), sp, 0.4, color="#f2a600", lw=0)); ax.text(sp / 2, -0.45, "SP", ha="center", fontsize=6)
        for d in str(f.fn3_oaf_domains).split(";"):
            if "-" in d:
                a, b = map(int, d.split("-"))
                ax.add_patch(Rectangle((a, -0.2), b - a + 1, 0.4, facecolor="#00b894", edgecolor="white", lw=1.5))
                ax.text((a + b) / 2, -0.45, "FnIII", ha="center", fontsize=6)
        for p in str(f.nglyc_sequons).split(";"):
            if p not in ("nan", ""):
                ax.plot(int(p), 0.32, marker="v", color="#6a4ce2", ms=4)
        for p in str(f.cysteines).split(";"):
            if p not in ("nan", ""):
                ax.plot(int(p), -0.3, marker="|", color=fs.TEXT, ms=6)
        og = cur.loc[lid].orthogroup if "orthogroup" in cur.columns else None
        ogid = pd.read_csv(D / "variation/orthogroups.tsv", sep="\t").set_index("locus").loc[lid, "orthogroup"]
        v = iv[(iv.orthogroup == ogid)]
        k = 0
        for r in v.itertuples():
            if not isinstance(r.aa_changes, str):
                continue
            for ch in r.aa_changes.split(";"):
                m = re.match(r"([A-Z*])(\d+)([A-Z*])", ch)
                if not m:
                    continue
                pos = int(m.group(2))
                src = "assembly" if r.compared_assembly != "published GenBank" else r.compared.split()[0]
                ax.plot(pos, 0.62 + 0.18 * (k % 3), marker="o", color="#ec4647", ms=4)
                ax.text(pos + 1.5, 0.62 + 0.18 * (k % 3), f"{ch.split('(')[0]} {src}", fontsize=5.8, va="center")
                rows.append(dict(protein=nm, locus=lid, change=ch, source=src, comparison=r.comparison_type))
                k += 1
        n_ident = int(((v.snv == 0) & (v.indel_columns == 0)).sum())
        ax.text(L + 3, 0, f"{n_ident}/{len(v)} comparisons identical\n(3 assemblies + published)", fontsize=6, va="center", color=fs.TEXT2)
        ax.set_xlim(0, 330); ax.set_ylim(-0.6, 1.2); ax.set_yticks([])
        ax.spines["left"].set_visible(False); ax.tick_params(axis="x", labelsize=6)
        ax.set_title(f"{nm} ({L} aa)  ▼ N-glyc sequon  | Cys  ● aa difference", loc="left", fontsize=7.5)
    axes[-1].set_xlabel("amino-acid position")
    fig.tight_layout(h_pad=0.5)
    pd.DataFrame(rows).to_csv(RES / "figD_variant_map_data.tsv", sep="\t", index=False)
    fs.save(fig, RES / "figD_variant_map")


if __name__ == "__main__":
    # usage: fig_maps.py [b] [c] [d]   (default: all three; only b depends on family membership)
    want = sys.argv[1:] or ["b", "c", "d"]
    for k, f in (("b", fig_b), ("c", fig_c), ("d", fig_d)):
        if k in want:
            f()
    print("ok")
