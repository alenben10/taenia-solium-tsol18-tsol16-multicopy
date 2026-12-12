"""22_masks.py (agent C1) -- static per-base masks and annotation classes for genome-wide variant statistics.

Output: data/reads/variants/genomewide/masks/ (numpy arrays in the concatenated coordinate system of
data/reads/targets/genome_offsets.tsv: contigs in .fai order, each followed by one separator position)

  nuclear_acgt.npy   bool  reference base is A/C/G/T and contig is nuclear (not NC_004022.1 / contig_02247 /
                           contig_03534 / contig_03831)
  host_like.npy      bool  contig flagged >= 50 % pig-like at >= 95 % identity
                           (data/reads/host/screen/reference_host_like_contigs.tsv)
  numt.npy           bool  pathogen_TSM_scaffold_01048:15835-20377 (88 % identical to mtDNA; reference_notes.tsv)
  winratio_<RUN>.npy uint8 per-base code of the GC-corrected 1-kb window depth ratio of <RUN> (agent B,
                           target_depth_all.tsv.gz norm_all_gc of class window_1kb): 0 = no ratio (window with
                           < 500 ACGT bases, or not covered by a window), else bin index into RATIO_EDGES
  window_single.npy  bool  window ratio finite and < 1.5 in ALL three Illumina runs (SRR524725, SRR646564,
                           SRR650708). Zambia SRR14668031 is not used (0.43x, 41 % of windows >= 1.5 by noise).
  mapp74_100.npy     bool  per-base k=74 mappability == 100 % (every 74-mer overlapping the base that lies fully in
                           the contig occurs once in the genome, both strands; agent B's mapp_k74.npy).
                           k=74 (the shortest read length) is used for all runs: stricter than k=100 for the Peru
                           runs, identical masks for all runs.
  static_callable.npy bool nuclear_acgt & ~host_like & ~numt & window_single & mapp74_100
  siteclass.npy      uint8 0 intergenic, 1 CDS, 2 exon not CDS (UTR), 3 intron  (WBPS19 GFF, one mRNA per gene)
  fourfold.npy       bool  third codon position of a fourfold-degenerate codon (first two bases CT,GT,TC,CC,AC,GC,
                           CG,GG on the coding strand; CDS phase honoured)
"""
from __future__ import annotations

import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib  # noqa: E402

dc = importlib.import_module("19_depth_common")

REPO = dc.REPO
OUT = REPO / "data/reads/variants/genomewide/masks"
RUNS = ["SRR524725", "SRR646564", "SRR650708"]
MITO = {"NC_004022.1", "pathogen_TSM_contig_02247", "pathogen_TSM_contig_03534", "pathogen_TSM_contig_03831"}
RATIO_EDGES = np.array([0, 0.5, 0.8, 1.2, 1.5, 2.0, 3.0, 5.0, 1e9])  # bin i (1-based code) = [E[i-1], E[i])
FOURFOLD = {"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"}
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    codes, fai = dc.load_concat()
    G = len(codes)
    off = dict(zip(fai.contig, fai.offset))
    nuclear = codes > 0
    for c in MITO:
        r = fai[fai.contig == c].iloc[0]
        nuclear[int(r.offset):int(r.offset) + int(r.length)] = False
    np.save(OUT / "nuclear_acgt.npy", nuclear)

    host = np.zeros(G, bool)
    H = pd.read_csv(REPO / "data/reads/host/screen/reference_host_like_contigs.tsv", sep="\t")
    for c in H[H.flag_host_like_ge50pct == "yes"].contig:
        r = fai[fai.contig == c].iloc[0]
        host[int(r.offset):int(r.offset) + int(r.length)] = True
    np.save(OUT / "host_like.npy", host)
    print("host-like contigs", int((H.flag_host_like_ge50pct == "yes").sum()), "bp", int(host.sum()))

    numt = np.zeros(G, bool)
    o = off["pathogen_TSM_scaffold_01048"]
    numt[o + 15834:o + 20377] = True
    np.save(OUT / "numt.npy", numt)

    # window ratios
    T = pd.read_csv(dc.RES / "targets.tsv", sep="\t", usecols=["target_id", "class", "contig", "start0", "end",
                                                                  "length", "frac_N"], low_memory=False)
    W = T[(T["class"] == "window_1kb") & (~T.contig.isin(MITO))].copy()
    W["acgt"] = (W.length * (1 - W.frac_N)).round()
    W["g_s"] = W.contig.map(off).values + W.start0.values
    W["g_e"] = W.contig.map(off).values + W.end.values
    single = np.ones(G, bool)
    covered = np.zeros(G, bool)
    for run in RUNS:
        A = pd.read_csv(dc.DEPTH / run / "target_depth_all.tsv.gz", sep="\t", usecols=["target_id", "norm_all_gc"])
        A = A.set_index("target_id")
        w = W.join(A, on="target_id")
        ratio = np.where(w.acgt.values >= 500, w.norm_all_gc.values, np.nan)
        code = np.zeros(len(w), np.uint8)
        ok = np.isfinite(ratio)
        code[ok] = np.searchsorted(RATIO_EDGES, ratio[ok], side="right").astype(np.uint8)
        arr = np.zeros(G, np.uint8)
        # expand windows to bases (vectorised: repeat codes over lengths)
        lens = (w.g_e.values - w.g_s.values).astype(np.int64)
        idx = np.repeat(w.g_s.values.astype(np.int64), lens) + (np.arange(lens.sum()) - np.repeat(np.cumsum(lens) - lens, lens))
        arr[idx] = np.repeat(code, lens)
        np.save(OUT / f"winratio_{run}.npy", arr)
        single &= (arr >= 1) & (arr <= 4)  # ratio < 1.5
        covered[idx] = True
        print(run, "windows", len(w), "with ratio", int(ok.sum()), "Mb ratio>=1.5",
              round(float(lens[ok & (ratio >= 1.5)].sum()) / 1e6, 2), flush=True)
    single &= covered
    np.save(OUT / "window_single.npy", single)

    mapp = np.load(dc.TGT / "mapp_k74.npy", mmap_mode="r")
    m100 = np.asarray(mapp) >= 100
    np.save(OUT / "mapp74_100.npy", m100)
    static = nuclear & ~host & ~numt & single & m100
    np.save(OUT / "static_callable.npy", static)

    # annotation classes
    sc = np.zeros(G, np.uint8)
    ff = np.zeros(G, bool)
    tx = defaultdict(lambda: {"exon": [], "CDS": [], "strand": "+", "contig": None})
    genes = []
    with gzip.open(dc.WBPS_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[1] != "WormBase_imported":
                continue
            if f[2] not in ("mRNA", "exon", "CDS"):
                continue
            attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            c, s, e = f[0], int(f[3]) - 1, int(f[4])
            if c not in off:
                continue
            if f[2] == "mRNA":
                t = tx[attr["ID"]]
                t["contig"], t["strand"], t["span"] = c, f[6], (s, e)
            else:
                t = tx[attr["Parent"]]
                t[f[2]].append((s, e, f[7]))
    n4 = 0
    # introns first (span), then exon (2), then CDS (1) so that CDS wins
    for t in tx.values():
        if t["contig"] is None:
            continue
        o = off[t["contig"]]
        s, e = t["span"]
        sc[o + s:o + e] = np.where(sc[o + s:o + e] == 0, 3, sc[o + s:o + e])
    for t in tx.values():
        if t["contig"] is None:
            continue
        o = off[t["contig"]]
        for s, e, _ in t["exon"]:
            sub = sc[o + s:o + e]
            sc[o + s:o + e] = np.where((sub == 0) | (sub == 3), 2, sub)
    for t in tx.values():
        if t["contig"] is None or not t["CDS"]:
            continue
        o = off[t["contig"]]
        for s, e, _ in t["CDS"]:
            sc[o + s:o + e] = 1
        cds = sorted(t["CDS"], key=lambda x: x[0], reverse=(t["strand"] == "-"))
        pos = []
        for s, e, _ in cds:
            r = np.arange(o + s, o + e)
            pos.append(r if t["strand"] == "+" else r[::-1])
        pos = np.concatenate(pos)
        ph = cds[0][2]
        ph = int(ph) if ph in ("0", "1", "2") else 0
        pos = pos[ph:]
        ncod = len(pos) // 3
        pos = pos[:ncod * 3].reshape(ncod, 3)
        b = codes[pos]  # 1..4 = A,C,G,T
        if t["strand"] == "-":
            b = np.where(b > 0, 5 - b, 0)
        lut = np.array(list("NACGT"))
        d = np.char.add(lut[b[:, 0]], lut[b[:, 1]])
        is4 = np.isin(d, list(FOURFOLD)) & (b[:, 2] > 0)
        ff[pos[is4, 2]] = True
        n4 += int(is4.sum())
    np.save(OUT / "siteclass.npy", sc)
    np.save(OUT / "fourfold.npy", ff)
    rows = []
    for lab, m in [("nuclear_acgt", nuclear), ("host_like", nuclear & host), ("numt", nuclear & numt),
                   ("window_single_all3", nuclear & single), ("mapp74_100", nuclear & m100),
                   ("static_callable", static)]:
        rows.append(dict(mask=lab, bp=int(m.sum())))
    for k, lab in [(1, "CDS"), (2, "UTR_noncoding_exon"), (3, "intron"), (0, "intergenic")]:
        rows.append(dict(mask=f"class_{lab}_nuclear", bp=int((nuclear & (sc == k)).sum())))
        rows.append(dict(mask=f"class_{lab}_static", bp=int((static & (sc == k)).sum())))
    rows.append(dict(mask="fourfold_nuclear", bp=int((nuclear & ff).sum())))
    rows.append(dict(mask="fourfold_static", bp=int((static & ff).sum())))
    pd.DataFrame(rows).to_csv(OUT / "mask_bp.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(), "\nfourfold codons", n4)


if __name__ == "__main__":
    main()
