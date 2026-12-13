#!/usr/bin/env python
"""59_collapsed_composition.py - what the collapsed (>= 1.5x) part of the assembly consists of (round 2, S1-07 ii).

Each ACGT base of the 1-kb windows used by 13_genomewide_scan.py (>= 500 ACGT bases; the mitochondrial contig
NC_004022.1 excluded) carries the GC-corrected all-alignment ratio of its window (same values as collapsed_summary.tsv,
from data/reads/depth/<RUN>/target_depth_all.tsv.gz) and ONE annotation class, assigned in this priority order
(a base in several classes gets the first):
  1 mito_like_NUMT      WBPS sequence aligned to the mitogenome (targets.tsv class mito_like_wbps)
  2 rDNA_rRNA_like      rDNA control contigs + rRNA-like contigs (targets.tsv classes rDNA, rRNA_like_other)
  3 OAF_loci            spans of the 88 final OAF loci (frozen membership, freeze1)
  4 oncA_like_loci      spans of the 38 final oncA-like loci
  5 TE_Pfam_genes       WBPS genes (CDS extent incl. introns) with a transposon-type Pfam domain (GA-thresholded
                        results/domains/tsol_wbps.pfam.tsv): RVT_*, rve, RNase_H, DDE_*, Transposase*, Tnp_*, HTH_Tnp*,
                        Retrotrans_gag, Integrase_H2C2, RVP, Exo_endo_phos_2, Peptidase_A17, MULE, Phage_integrase
  6 genes_OG_ge10       other WBPS genes in orthogroups with >= 10 T. solium members (results/orthology)
  7 genes_OG_2_9        ... 2-9 members
  8 genes_OG_1          ... 1 member (single-copy orthogroup in T. solium)
  9 genes_no_OG         ... genes without an orthogroup
 10 softmasked_repeat   WBPS soft-masked repeat outside the classes above (data/reads/targets/repeat_mask.npy)
 11 unannotated         none of the above (non-repeat, non-genic)
plus non-exclusive rows 'softmasked_repeat_any' (all soft-masked bases, whatever their class) and
'host_like_reference_contigs' (contigs >= 50 % aligned to pig / human at >= 95 % identity, 05_host_screen.sh refcheck).
No repeat classification (RepeatMasker / RepeatModeler classes: transposon families, satellites) was done - those
tools are not installed and RepeatModeler2 is excluded by the orchestrator (ruling 7).
Per library (five interpretable; SRR644531 listed, flagged) and class: Mb in the class, Mb at >= 1.5x and >= 2x, Mb
implied by depth (sum of ratio x bases; for the whole class and for its part at >= 1.5x), the class's share of all
assembly sequence at >= 1.5x, excess Mb at >= 1.5x (sum of (ratio - 1) over bases with ratio >= 1.5, the
definition of collapsed_summary.tsv excess_Mb_ge1.5) and its share of the genome-wide excess.
Outputs: results/read_based/r2_collapsed_composition.tsv
Usage  : nice -n 10 python workflow/12_reads/59_collapsed_composition.py     (1 thread; ~3 min)
"""
from __future__ import annotations

import importlib.util
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("dc", HERE / "19_depth_common.py")
dc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(dc)
sys.path.insert(0, str(dc.REPO / "workflow" / "lib"))
import family_membership as fm  # noqa: E402

RES, DEPTH, TGT = dc.RES, dc.DEPTH, dc.TGT
RUNS = dc.USABLE
CLASSES = ["mito_like_NUMT", "rDNA_rRNA_like", "OAF_loci", "oncA_like_loci", "TE_Pfam_genes", "genes_OG_ge10",
           "genes_OG_2_9", "genes_OG_1", "genes_no_OG", "softmasked_repeat", "unannotated"]
TE_RE = re.compile(r"^(RVT_\d|rve$|RNase_H$|DDE_|Transposase|Tnp_|HTH_Tnp|Retrotrans_gag|Integrase_H2C2|RVP$|"
                   r"Exo_endo_phos_2|Peptidase_A17|MULE$|Phage_integrase)")


def main():
    fai = pd.read_csv(TGT / "genome_offsets.tsv", sep="\t")
    off = dict(zip(fai.contig, fai.offset))
    N = int(fai.offset.iloc[-1] + fai.length.iloc[-1] + 1)
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False,
                    usecols=["target_id", "class", "contig", "start0", "end", "parent", "feature_type", "blocks",
                             "length", "frac_N"])
    cls = np.full(N, len(CLASSES) - 1, dtype=np.int8)      # unannotated by default
    rm = np.load(TGT / "repeat_mask.npy", mmap_mode="r")
    cls[np.asarray(rm, dtype=bool)[:N]] = CLASSES.index("softmasked_repeat")

    def paint(iv, name):
        k = CLASSES.index(name)
        for c, a, e in iv:
            o = off[c]
            seg = cls[o + int(a): o + int(e)]
            seg[seg > k] = k           # lower index = higher priority
    # genes (lowest priority first is irrelevant: paint keeps the higher priority)
    orth = pd.read_csv(dc.REPO / "results/orthology/tsol_gene_orthology.tsv", sep="\t",
                       usecols=["gene_id", "n_tsol_wbps", "og"]).set_index("gene_id")
    pf = pd.read_csv(dc.REPO / "results/domains/tsol_wbps.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_name"])
    te_genes = set(pf[pf.pfam_name.astype(str).str.match(TE_RE)].gene_id)
    G = T[T["class"] == "wbps_gene"].copy()
    G["n"] = G.parent.map(orth.n_tsol_wbps)
    G["og"] = G.parent.map(orth.og)
    H = G[G.og.notna()]     # genes without an orthogroup carry n_tsol_wbps = 1 in the orthology table: kept apart
    for name, sub in (("genes_no_OG", G[G.og.isna()]), ("genes_OG_1", H[H.n == 1]),
                      ("genes_OG_2_9", H[(H.n >= 2) & (H.n <= 9)]), ("genes_OG_ge10", H[H.n >= 10]),
                      ("TE_Pfam_genes", G[G.parent.isin(te_genes)])):
        paint(zip(sub.contig, sub.start0, sub.end), name)
    L = fm.loci("tsol_wbps")
    paint(zip(L[L.in_oncA_like].contig, L[L.in_oncA_like].start - 1, L[L.in_oncA_like].end), "oncA_like_loci")
    paint(zip(L[L.in_OAF].contig, L[L.in_OAF].start - 1, L[L.in_OAF].end), "OAF_loci")
    rd = T[T["class"].isin(["rDNA", "rRNA_like_other"])]
    paint([(c, a, b) for c, bl in zip(rd.contig, rd.blocks) for a, b in dc.str_to_blocks(bl)], "rDNA_rRNA_like")
    mt = T[T["class"] == "mito_like_wbps"]
    paint([(c, a, b) for c, bl in zip(mt.contig, mt.blocks) for a, b in dc.str_to_blocks(bl)], "mito_like_NUMT")
    codes, _ = dc.load_concat(dc.REF)
    acgt = codes > 0
    del codes
    # windows exactly as 13_genomewide_scan.py
    mito = set(T[T["class"] == "mito"].contig)
    W = T[(T["class"] == "window_1kb") & (~T.contig.isin(mito))].copy()
    W["acgt"] = (W.length * (1 - W.frac_N)).round()
    W = W[W.acgt >= 500]
    gs = W.contig.map(off).values + W.start0.values.astype(np.int64)
    ge = W.contig.map(off).values + W.end.values.astype(np.int64)
    widx = np.full(N, -1, dtype=np.int32)
    for i, (a, b) in enumerate(zip(gs, ge)):
        widx[a:b] = i
    use = (widx >= 0) & acgt
    pos_w = widx[use]
    pos_c = cls[use]
    rmany = np.asarray(rm, dtype=bool)[:N][use]
    nC = len(CLASSES)
    # per window x class base counts (sparse via bincount on combined key)
    key = pos_w.astype(np.int64) * nC + pos_c
    wc = np.bincount(key, minlength=len(W) * nC).reshape(len(W), nC).astype(float)
    wrep = np.bincount(pos_w, weights=rmany.astype(float), minlength=len(W))
    # non-exclusive: reference contigs flagged host-like (>= 50 % aligned to pig or human at >= 95 % identity;
    # 05_host_screen.sh refcheck) - where pig reads could be mistaken for collapsed T. solium sequence
    hl = pd.read_csv(dc.REPO / "data/reads/host/screen/reference_host_like_contigs.tsv", sep="\t")
    hlc = set(hl[hl.flag_host_like_ge50pct.astype(str) == "yes"].contig)
    whost = np.where(W.contig.isin(hlc).values, W.acgt.values, 0.0)
    rows = []
    host_iv = None
    hf = dc.REPO / "data/reads/host/screen/reference_host_like_contigs.tsv"
    if hf.exists():
        host_iv = pd.read_csv(hf, sep="\t")
    for run in RUNS:
        A = pd.read_csv(DEPTH / run / "target_depth_all.tsv.gz", sep="\t", usecols=["target_id", "norm_all_gc"]).set_index("target_id")
        r = A.norm_all_gc.reindex(W.target_id).to_numpy()
        ok = np.isfinite(r)
        rr = np.where(ok, r, 0.0)
        tot_bases = wc[ok].sum()
        ex_w = np.where(ok & (rr >= 1.5), rr - 1, 0.0)
        tot_ex = float((wc.sum(1) * ex_w).sum())
        tot_ge = float(wc.sum(1)[ok & (rr >= 1.5)].sum())
        for j, name in enumerate(CLASSES + ["softmasked_repeat_any", "host_like_reference_contigs"]):
            b = wc[:, j] if j < nC else (wrep if name == "softmasked_repeat_any" else whost)
            rec = dict(sample_id=run, library_set_member=("interpretable" if run in dc.INTERPRETABLE else
                                                          "NOT interpretable (uneven coverage)"),
                       annotation_class=name, exclusive=(j < nC),
                       Mb_in_class=float(b[ok].sum()) / 1e6,
                       frac_of_assembly=float(b[ok].sum()) / tot_bases,
                       Mb_ge1_5=float(b[ok & (rr >= 1.5)].sum()) / 1e6, Mb_ge2=float(b[ok & (rr >= 2)].sum()) / 1e6,
                       Mb_implied_by_depth=float((b * rr)[ok].sum()) / 1e6,
                       Mb_implied_by_depth_ge1_5=float((b * rr)[ok & (rr >= 1.5)].sum()) / 1e6,
                       excess_Mb_ge1_5=float((b * ex_w).sum()) / 1e6)
            rec["share_of_assembly_ge1_5"] = rec["Mb_ge1_5"] * 1e6 / tot_ge if tot_ge else np.nan
            rec["frac_of_class_ge1_5"] = rec["Mb_ge1_5"] / rec["Mb_in_class"] if rec["Mb_in_class"] else np.nan
            rec["share_of_genome_excess_ge1_5"] = rec["excess_Mb_ge1_5"] * 1e6 / tot_ex if tot_ex else np.nan
            rec["implied_over_assembled"] = rec["Mb_implied_by_depth"] / rec["Mb_in_class"] if rec["Mb_in_class"] else np.nan
            rows.append(rec)
        rows.append(dict(sample_id=run, annotation_class="TOTAL (all used windows)", exclusive=True,
                         Mb_in_class=tot_bases / 1e6, Mb_ge1_5=float(wc.sum(1)[ok & (rr >= 1.5)].sum()) / 1e6,
                         Mb_ge2=float(wc.sum(1)[ok & (rr >= 2)].sum()) / 1e6,
                         Mb_implied_by_depth=float((wc.sum(1) * rr)[ok].sum()) / 1e6,
                         Mb_implied_by_depth_ge1_5=float((wc.sum(1) * rr)[ok & (rr >= 1.5)].sum()) / 1e6,
                         excess_Mb_ge1_5=tot_ex / 1e6, share_of_genome_excess_ge1_5=1.0, share_of_assembly_ge1_5=1.0,
                         frac_of_assembly=1.0, frac_of_class_ge1_5=tot_ge / tot_bases))
        print(run, f"total {tot_bases/1e6:.1f} Mb, implied {rows[-1]['Mb_implied_by_depth']:.1f}, excess {tot_ex/1e6:.1f}",
              file=sys.stderr)
    out = pd.DataFrame(rows)
    out["note"] = ("window ratio = GC-corrected all-alignment ratio of the 1-kb window (13_genomewide_scan.py windows); "
                   "classes exclusive in the priority order of the script header except softmasked_repeat_any; no "
                   "RepeatMasker classification was done")
    out.to_csv(RES / "r2_collapsed_composition.tsv", sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
