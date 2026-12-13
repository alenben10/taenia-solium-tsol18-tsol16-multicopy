#!/usr/bin/env python3
"""Round 2, evidence layer, step 5 (added in the round-2 fix-back): assembly colinearity of the family contigs.

tsol_mex (GenBank MIEF01) is another assembly version of the same Mexican isolate as tsol_wbps; most tsol_wbps contigs
are contained in a tsol_mex contig at ~100 % identity, and the tsol_mex contig often continues beyond a tsol_wbps contig
end. It is the arbiter for cross-contig links (tsol_hua / tsol_pun secondary). This step aligns whole contigs:

1. Query set (tsol_wbps contigs): every contig that carries a family unit / final-family locus (bundle regions.tsv),
   every contig of a candidate cross-contig junction proposed by an EST / GenBank record (candidate_junctions.tsv),
   every contig carrying a primary >= 95 % alignment block of a family query (alignment_blocks.tsv), every mate contig
   of a read-pair group that reaches the minimum of the grading rule (>= 5 unique fragments, MAPQ >= 10, >= 2 non-egg
   libraries, not a repeat hub reached from >= 5 contigs) and every contig hit by a clipped part (>= 2 reads, unique
   best hit >= 98 %, e-value <= 1e-5).
2. minimap2 -x asm10 -c --cs --secondary=no -t 1 (env adhesome-quant) of these contigs against tsol_mex, tsol_hua and
   tsol_pun ("wbps_vs_other"), then every hit contig (alignment >= 500 bp, >= 90 % identity) back against tsol_wbps
   ("other_vs_wbps").
3. Bundle files (inputs_round2/): contig_colinearity.tsv (one row per alignment, 1-based inclusive coordinates, cs tag
   kept so that the grading layer can compute identity in any window) and other_assembly_segments.fa (sequence of the
   other-assembly contigs that a tsol_wbps family contig with a unit model end within 300 bp of a contig end aligns to
   at >= 99 % over >= 300 bp: used to build completed models). MANIFEST.tsv rows of these files are updated in place.
Working files: data/gene_models_r2/colinearity/. One CPU thread, nice -n 10.
"""
import datetime
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

D = G.ROOT / "data/gene_models_r2/colinearity"
ASM = {a: G.ROOT / f"data/antigen_family/genomes_tsol/{a}.fa" for a in L.ASSEMBLIES}
OTHERS = ("tsol_mex", "tsol_hua", "tsol_pun")
ENV_MM2 = "adhesome-quant"
ONE = {"OMP_NUM_THREADS": "1"}
MATE_MIN_FRAG, MATE_MIN_MAPQ, HUB_MIN_CONTIGS = 5, 10, 5
BACK_MIN_ALEN, BACK_MIN_ID = 500, 0.90
SEG_EDGE, SEG_MIN_ALEN, SEG_MIN_ID = 300, 300, 0.99
COLS = ["direction", "query_assembly", "query", "qlen", "q1", "q2", "strand", "target_assembly", "target", "tlen", "t1",
        "t2", "nmatch", "alen", "identity", "mapq", "tp", "cs"]


def query_contigs():
    BU = L.BUNDLE
    R = G.read_tsv(BU / "regions.tsv")
    cs = set(R.contig)
    CJ = G.read_tsv(BU / "candidate_junctions.tsv")
    cs |= set(CJ.contig_a) | set(CJ.contig_b)
    B = G.read_tsv(BU / "alignment_blocks.tsv")
    cs |= set(B[(B.assembly == "tsol_wbps") & (B.tp == "P") & (B.block_ident >= 0.95)].contig)
    LB = G.read_tsv(BU / "rnaseq_libraries.tsv")
    full = set(LB[LB.depth == "full_depth_existing_bam"].run)
    sub10 = set(LB[(LB.depth == "first_10M_pairs") & LB.run.isin(full)].library)
    egg = set(LB[LB.stage_group == "egg"].library)
    M = G.read_tsv(BU / "rnaseq_mate_links.tsv")
    M = M[~M.library.isin(sub10)].copy()
    M["mb"] = M.mate_pos // 1000
    hub = M.groupby(["mate_contig", "mb"]).contig.nunique()
    hub = set(hub[hub >= HUB_MIN_CONTIGS].index)
    u = M[M.read_mapq >= MATE_MIN_MAPQ].copy()
    u["fk"] = u.library + "|" + u.fragment
    for (c, mc, mb), g in u.groupby(["contig", "mate_contig", "mb"]):
        g = g.drop_duplicates("fk")
        if (mc, mb) not in hub and len(g) >= MATE_MIN_FRAG and g[~g.library.isin(egg)].library.nunique() >= 2:
            cs.add(mc)
    SC, SH = G.read_tsv(BU / "rnaseq_softclip_groups.tsv"), G.read_tsv(BU / "softclip_hits.tsv")
    for r in SC[(SC.n_reads >= 2) & (SC.features.astype(str) != "NA")].itertuples():
        h = SH[SH.clip_id == f"{r.contig}|{r.clip_pos}|{r.clip_side}"]
        h = h[h.contig != r.contig]
        if h.empty:
            continue
        top = h.sort_values(["bitscore", "contig"], ascending=[False, True]).iloc[0]
        if (h.bitscore == top.bitscore).sum() == 1 and top.pident >= 98 and top.evalue <= 1e-5:
            cs.add(top.contig)
    return sorted(cs)


def mm2(target_fa, query_fa, out):
    if out.exists():
        return out
    G.run_in_env(ENV_MM2, f"nice -n 10 minimap2 -x asm10 -c --cs --secondary=no -t 1 '{target_fa}' '{query_fa}' "
                          f"> '{out}.part' && mv '{out}.part' '{out}'", extra_env=ONE, log=str(out) + ".log")
    return out


def rows_of(paf, direction, qasm, tasm):
    out = []
    for a in L.read_paf(paf):
        out.append(dict(direction=direction, query_assembly=qasm, query=a["qname"], qlen=a["qlen"], q1=a["q1"],
                        q2=a["q2"], strand=a["strand"], target_assembly=tasm, target=a["tname"], tlen=a["tlen"],
                        t1=a["t1"], t2=a["t2"], nmatch=a["nmatch"], alen=a["alen"], identity=a["ident"],
                        mapq=a["mapq"], tp=a.get("tp", "NA"), cs=a.get("cs", "NA")))
    return out


def main():
    D.mkdir(parents=True, exist_ok=True)
    qc = query_contigs()
    gw = G.Genome(ASM["tsol_wbps"])
    qfa = D / "wbps_family_contigs.fa"
    body = {c: gw.fetch(c, 1, gw.length(c)) for c in qc}
    if not qfa.exists() or G.read_fasta(qfa) != body:
        G.write_fasta(body, qfa)
        for p in D.glob("*.paf"):
            p.unlink()
    rows = []
    for a in OTHERS:
        rows += rows_of(mm2(ASM[a], qfa, D / f"wbps_vs_{a}.paf"), "wbps_vs_other", "tsol_wbps", a)
    hits = {}
    for r in rows:
        if r["alen"] >= BACK_MIN_ALEN and r["identity"] >= BACK_MIN_ID:
            hits.setdefault(r["target_assembly"], set()).add(r["target"])
    for a in OTHERS:
        g = G.Genome(ASM[a])
        fa = D / f"{a}_hit_contigs.fa"
        body = {c: g.fetch(c, 1, g.length(c)) for c in sorted(hits.get(a, ()))}
        if not fa.exists() or G.read_fasta(fa) != body:
            G.write_fasta(body, fa)
            p = D / f"{a}_vs_wbps.paf"
            if p.exists():
                p.unlink()
        rows += rows_of(mm2(ASM["tsol_wbps"], fa, D / f"{a}_vs_wbps.paf"), "other_vs_wbps", a, "tsol_wbps")
    C = pd.DataFrame(rows, columns=COLS)
    G.write_tsv(C, L.BUNDLE / "contig_colinearity.tsv",
                sort=["direction", "query_assembly", "query", "target_assembly", "q1", "q2", "target", "t1"])
    # sequences of other-assembly contigs needed to complete contig-edge models
    MS = G.read_round1("model_selection.tsv")
    edge_contigs = set()
    for r in MS.itertuples():
        ex = G.exons_from_str(r.cds_exons)
        if ex[0][0] - 1 <= SEG_EDGE or gw.length(r.contig) - ex[-1][1] <= SEG_EDGE:
            edge_contigs.add(r.contig)
    seg = {}
    for r in C[(C.direction == "wbps_vs_other") & C["query"].isin(edge_contigs) & (C.alen >= SEG_MIN_ALEN) &
               (C.identity >= SEG_MIN_ID)].itertuples():
        seg[(r.target_assembly, r.target)] = 1
    out = {}
    for (a, c) in sorted(seg):
        g = G.Genome(ASM[a])
        out[f"{a}|{c}"] = g.fetch(c, 1, g.length(c))
    G.write_fasta(out, L.BUNDLE / "other_assembly_segments.fa")
    # manifest: update the rows of the files written here
    man = G.read_tsv(L.BUNDLE / "MANIFEST.tsv", dtype=str)
    man = man[~man.file.isin(["contig_colinearity.tsv", "other_assembly_segments.fa", "(colinearity_frozen_utc)"])]
    body = man[~man.file.str.startswith("(")]
    tail = man[man.file.str.startswith("(")]
    new = pd.DataFrame([dict(file=n, bytes=str((L.BUNDLE / n).stat().st_size), md5=G.md5(L.BUNDLE / n))
                        for n in ("contig_colinearity.tsv", "other_assembly_segments.fa")])
    stamp = pd.DataFrame([dict(file="(colinearity_frozen_utc)", bytes="0",
                               md5=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))])
    man = pd.concat([body, new], ignore_index=True).sort_values("file", kind="mergesort")
    G.write_tsv(pd.concat([man, tail, stamp], ignore_index=True), L.BUNDLE / "MANIFEST.tsv")
    print(f"{len(qc)} tsol_wbps contigs; {len(C)} alignments; {len(out)} other-assembly contigs frozen", file=sys.stderr)


if __name__ == "__main__":
    main()
