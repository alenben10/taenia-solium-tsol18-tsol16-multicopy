#!/usr/bin/env python3
"""Phase 2b item 2: final union members (results/antigen_family/family_union_genes.tsv, all classes) without a
locus in the 13 original genomes, and supplementary loci for them.

* Each member protein is aligned to its own genome with miniprot (production indexes
  data/antigen_family/genome_search/<assembly>.mpi; -G 20k, --gff --trans, -N 5); T. solium members (WBPS and
  GenBank annotations) are aligned to all four T. solium assemblies (tsol_wbps, tsol_mex, tsol_hua, tsol_pun).
  Member locus = best alignment with identity >= 0.95 and query coverage >= 0.8 (highest identity, then AS).
* has_locus = the member locus overlaps (same contig and strand, >= 1 bp) any locus of
  data/antigen_family/loci/all_loci.tsv (any class) of that assembly.
* Supplementary loci: member loci without such an overlap; overlapping ones (same contig/strand) are merged
  into one supplementary locus (the member alignment with the highest identity, then AS, is the model). New
  ids <assembly>:S001, S002, ... (existing loci use L/O, so ids cannot collide; existing ids unchanged).
  The translated model is classified with the frozen classifier (22_classify_units.py, unmodified; tag =
  assembly, i.e. same-species reference units excluded as in production).
Outputs: results/antigen_family/members_without_locus.tsv, locus_membership_r1_supplement.tsv;
         work: data/antigen_family/r1_recall/member_selfmap_final/
Run:  nice -n 10 python3 -I workflow/10_antigen_family/33b_members_without_locus.py [--cpu 1]
"""
import argparse, importlib, importlib.util, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, RES = C.ROOT, C.RES
spec = importlib.util.spec_from_file_location("cls22", Path(__file__).resolve().parent / "22_classify_units.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
O = C.RW / "member_selfmap_final"; O.mkdir(parents=True, exist_ok=True)
GS0 = ROOT / "data/antigen_family/genome_search"
TSOL = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
ASSEMBLIES = {"tsol_wbps": TSOL, "tsol_gb": TSOL, "tsag": ["tsag"], "tasi": ["tasi"], "tmul": ["tmul"], "htae": ["htae"],
              "emul": ["emul"], "egra": ["egra"], "hmic": ["hmic"], "mcor": ["mcor"]}


def parse_mp(gff):
    rows, paf, sta = [], None, None
    for l in open(gff):
        if l.startswith("##PAF"):
            paf = l.rstrip("\n").split("\t"); continue
        if l.startswith("##STA"):
            sta = l.rstrip("\n").split("\t")[1]; continue
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        if len(x) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        if x[2] == "mRNA":
            q, qs, qe = a["Target"].split()
            tg = {t.split(":")[0]: t.split(":")[-1] for t in paf[12:] if t.count(":") >= 2}
            rows.append(dict(query=q, contig=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], qcov=(int(qe) - int(qs) + 1) / int(paf[2]),
                             identity=float(a.get("Identity", 0)), AS=int(tg.get("AS", 0)), frameshift=int(a.get("Frameshift", 0)),
                             stopcodon=int(a.get("StopCodon", 0)), mid=a["ID"], protein=(sta or "").rstrip("*"), cds=[]))
        elif x[2] == "CDS" and rows:
            rows[-1]["cds"].append(f"{x[3]}-{x[4]}")
    for r in rows:
        r["exons"] = ",".join(sorted(r.pop("cds"), key=lambda e: int(e.split("-")[0])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cpu", default="1"); a = ap.parse_args()
    U = pd.read_csv(RES / "family_union_genes.tsv", sep="\t")
    loci = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t")
    rows = []
    for tag, g in U.groupby("tag"):
        sq = C.read_fasta(ROOT / f"data/proteomes/{tag}.longest_isoform.faa")
        fa = O / f"{tag}.members.faa"
        C.write_fasta({p: sq[p].rstrip("*") for p in g.protein if p in sq}, fa)
        for asm in ASSEMBLIES.get(tag, []):
            gff = O / f"{tag}__{asm}.gff"
            if not gff.exists():
                C.sh(f"miniprot -t 1 -G 20k --gff --trans -N 5 {GS0}/{asm}.mpi {fa} > {gff}.tmp 2> /dev/null && mv {gff}.tmp {gff}")
            m = parse_mp(gff)
            m = m[(m.identity >= 0.95) & (m.qcov >= 0.8)] if len(m) else m
            best = m.sort_values(["identity", "AS"], ascending=False).drop_duplicates("query").set_index("query") if len(m) else m
            lt = loci[loci.tag == asm]
            for r in g.itertuples():
                row = dict(gene_id=r.gene_id, protein=r.protein, proteome_tag=tag, assembly=asm, family_class=r.family_class,
                           length=r.length, longer_than_450aa=r.length > 450, selfmap=r.protein in best.index)
                if row["selfmap"]:
                    x = best.loc[r.protein]
                    ov = lt[(lt.contig == x.contig) & (lt.strand == x.strand) & (lt.end >= x.start) & (lt.start <= x.end)]
                    row.update(contig=x.contig, start=int(x.start), end=int(x.end), strand=x.strand, exons=x.exons,
                               selfmap_identity=x.identity, selfmap_qcov=round(x.qcov, 3), selfmap_frameshift=int(x.frameshift),
                               selfmap_stopcodon=int(x.stopcodon), model_protein=x.protein,
                               overlapping_loci=";".join(ov.locus) or "NA", overlapping_locus_classes=";".join(sorted(set(ov["class"]))) or "NA",
                               has_locus=len(ov) > 0)
                else:
                    row.update(has_locus=False, overlapping_loci="NA",
                               reason="no alignment with identity >= 0.95 and coverage >= 0.8 (gene model spans a gap / differs from the assembly, or allele/paralogue absent)")
                rows.append(row)
        print("mapped", tag, flush=True)
    M = pd.DataFrame(rows)
    # supplementary loci
    sup, mem2s = [], {}
    for asm, g in M[M.selfmap & ~M.has_locus.astype(bool)].groupby("assembly"):
        g = g.sort_values(["contig", "strand", "start"])
        clusters = []
        for r in g.itertuples():
            if clusters and clusters[-1][-1].contig == r.contig and clusters[-1][-1].strand == r.strand and \
                    r.start <= max(x.end for x in clusters[-1]):
                clusters[-1].append(r)
            else:
                clusters.append([r])
        for k, cl in enumerate(clusters, 1):
            rep = sorted(cl, key=lambda x: (-x.selfmap_identity, -len(x.model_protein)))[0]
            sid = f"{asm}:S{k:03d}"
            for x in cl:
                mem2s[(x.protein, asm)] = sid
            sup.append(dict(locus=sid, tag=asm, source="member_selfmap_miniprot", contig=rep.contig, start=min(x.start for x in cl),
                            end=max(x.end for x in cl), strand=rep.strand, exons=rep.exons, model_query=rep.protein,
                            model_identity=rep.selfmap_identity, model_qcov=rep.selfmap_qcov, frameshift=rep.selfmap_frameshift,
                            stopcodon=rep.selfmap_stopcodon, members=";".join(sorted(set(x.gene_id for x in cl))),
                            member_classes=";".join(sorted(set(x.family_class for x in cl))), model_protein=rep.model_protein))
    M["supplementary_locus"] = [mem2s.get((p, a_), "NA") for p, a_ in zip(M.protein, M.assembly)]
    S = pd.DataFrame(sup)
    if len(S):
        Pall = []
        for asm, g in S.groupby("tag"):
            fa = O / f"supp_{asm}.faa"
            C.write_fasta({r.locus: r.model_protein.replace("*", "X") for r in g.itertuples() if len(r.model_protein) >= 20}, fa)
            out = O / f"supp_{asm}"
            if not Path(str(out) + ".proteins.tsv").exists():
                K.classify(fa, asm, out, a.cpu, None)
            Pall.append(pd.read_csv(str(out) + ".proteins.tsv", sep="\t"))
        P = pd.concat(Pall, ignore_index=True).rename(columns={"protein": "locus"}).drop(columns=["tag", "gene_id"])
        S = S.merge(P, on="locus", how="left")
        S["family_class"] = S.family_class.fillna("none")
        S["model_protein_length"] = S.model_protein.str.len()
    M.drop(columns=[c for c in ["model_protein"] if c in M]).to_csv(RES / "members_without_locus.tsv", sep="\t", index=False, na_rep="NA")
    S.to_csv(RES / "locus_membership_r1_supplement.tsv", sep="\t", index=False, na_rep="NA")
    summ = M.groupby("assembly").agg(n_union_members=("protein", "nunique"), n_selfmapped=("selfmap", "sum"),
                                     n_with_locus=("has_locus", "sum"), n_over450aa_without_locus=("longer_than_450aa", lambda s: int((s & ~M.loc[s.index, "has_locus"].astype(bool)).sum())))
    summ["n_supplementary_loci_added"] = S.groupby("tag").size().reindex(summ.index).fillna(0).astype(int) if len(S) else 0
    summ.to_csv(O / "summary_by_assembly.tsv", sep="\t")
    print(summ.to_string())
    if len(S):
        print(pd.crosstab(S.tag, S.family_class).to_string())


if __name__ == "__main__":
    main()
