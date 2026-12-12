#!/usr/bin/env python3
"""Phase 2b preparation: input FASTAs for the uniform classifier (22_classify_units.py) on the extra
species, and the member-without-locus check of the 13 original genomes. Classifier NOT run here.

Writes data/antigen_family/genome_search_r1/phase2b/:
  <tag>.proteome.faa            annotated proteins (tcra, hdim [GCA], hdim_wbps, hnan), ids unchanged
  <tag>.genome_candidates.faa   every miniprot translation (id <tag>|mp|<aln_id>|<contig>:<start>-<end><strand>)
                                + every six-frame ORF with a domain hit >= 5 bits (id <tag>|orf|<orf_id>|<contig>:<from>-<to><strand>),
                                exact duplicates once; D. caninum contigs flagged as T. multiceps-derived are
                                written to dcan.genome_candidates.contaminant.faa instead
  commands.sh                   the classifier calls to run once the final classifier is announced
  members_without_locus.tsv     (only if --members is given) members of the 13 original genomes whose
                                self-alignment does not overlap any locus of data/antigen_family/loci/all_loci.tsv
Usage: python3 -I 31b_phase2b_inputs.py [--members results/antigen_family/proteome_family_members.tsv]
"""
import argparse, collections, importlib, re, sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT = C.ROOT
G = ROOT / "data/antigen_family/genome_search_r1"
O = G / "phase2b"; O.mkdir(parents=True, exist_ok=True)
SPECIES = {"dcan": "Dipylidium caninum", "mexp": "Moniezia expansa", "tpis": "Taenia pisiformis", "thyd": "Taenia hydatigena",
           "tcra": "Taenia crassiceps", "hdim": "Hymenolepis diminuta", "hnan": "Hymenolepis nana", "hdim_wbps": "Hymenolepis diminuta"}
GENOME_TAGS = ["dcan", "mexp", "tpis", "thyd", "tcra", "hdim", "hnan"]
PROT_TAGS = ["tcra", "hdim", "hdim_wbps", "hnan"]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--members", default=None); a = ap.parse_args()
    bad = set()
    ex = ROOT / "data/antigen_family/r1_recall/bridging/dcan_excluded_contigs.txt"
    if ex.exists():
        bad = set(ex.read_text().split())
    cmds = ["#!/usr/bin/env bash", "# phase 2b: run after the final classifier is announced (repo root, env adhesome)",
            "set -euo pipefail", "W=workflow/10_antigen_family; I=data/antigen_family/genome_search_r1/phase2b; O=data/antigen_family/genome_search_r1/phase2b/classified",
            "mkdir -p $O"]
    for t in PROT_TAGS:
        p = C.read_fasta(G / f"{t}.proteins.fa")
        C.write_fasta({k: v.rstrip("*") for k, v in p.items()}, O / f"{t}.proteome.faa")
        cmds.append(f'nice -n 10 python3 -I $W/22_classify_units.py --faa $I/{t}.proteome.faa --tag {t} --species "{SPECIES[t]}" --out $O/{t}.proteome --cpu 1')
    for t in GENOME_TAGS:
        seqs, cont, seen = collections.OrderedDict(), collections.OrderedDict(), set()
        m = pd.read_csv(G / f"{t}.miniprot_raw.tsv", sep="\t")
        pr = {k.split("|")[1]: v for k, v in C.read_fasta(G / f"{t}.miniprot_proteins.faa").items()}
        for r in m.itertuples():
            s = pr.get(r.aln_id, "").replace("*", "X")
            k = f"{t}|mp|{r.aln_id}|{r.contig}:{r.start}-{r.end}{r.strand}"
            if len(s) >= 20 and s not in seen:
                seen.add(s); (cont if r.contig in bad else seqs)[k] = s
        hdr = {}
        for l in open(G / f"{t}.orf.hits.faa"):
            if l.startswith(">"):
                mm = re.search(r"^>(\S+) .*source=(\S+) coords=(\d+)\.\.(\d+)", l)
                c1, c2 = int(mm.group(3)), int(mm.group(4))
                hdr[mm.group(1)] = (mm.group(2), min(c1, c2), max(c1, c2), "+" if c1 <= c2 else "-")
        for k, s in C.read_fasta(G / f"{t}.orf.hits.faa").items():
            ctg, a_, b_, st = hdr[k]
            nm = f"{t}|orf|{k}|{ctg}:{a_}-{b_}{st}"
            if s not in seen:
                seen.add(s); (cont if ctg in bad else seqs)[nm] = s
        C.write_fasta(seqs, O / f"{t}.genome_candidates.faa")
        if cont:
            C.write_fasta(cont, O / f"{t}.genome_candidates.contaminant.faa")
        cmds.append(f'nice -n 10 python3 -I $W/22_classify_units.py --faa $I/{t}.genome_candidates.faa --tag {t} --species "{SPECIES[t]}" --out $O/{t}.genome --cpu 1')
        print(t, "genome candidates", len(seqs), "contaminant-contig candidates", len(cont))
    (O / "commands.sh").write_text("\n".join(cmds) + "\n")
    if a.members:
        # members of the 13 original genomes: self-alignment (miniprot, identity >= 0.95, coverage >= 0.8) on the
        # production indexes, overlap (same contig/strand) with any locus of loci/all_loci.tsv
        GS0 = ROOT / "data/antigen_family/genome_search"
        P2G = {"tsol_gb": "tsol_mex"}
        mem = pd.read_csv(a.members, sep="\t")
        loci = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t")
        L = importlib.import_module("33_recall_genome_logo")
        rows = []
        for tag, g in mem.groupby("tag"):
            gt = P2G.get(tag, tag)
            if not (GS0 / f"{gt}.mpi").exists():
                continue
            sq = C.read_fasta(ROOT / f"data/proteomes/{tag}.longest_isoform.faa")
            fa = O / f"selfmap_{tag}.members.faa"
            C.write_fasta({p_: sq[p_].rstrip("*") for p_ in g.protein if p_ in sq}, fa)
            gff = O / f"selfmap_{tag}.gff"
            if not gff.exists():
                C.sh(f"miniprot -t 1 -G 20k --gff -N 5 {GS0}/{gt}.mpi {fa} > {gff}.tmp 2> /dev/null && mv {gff}.tmp {gff}")
            sm = L.parse_miniprot(gff)
            sm = sm[(sm.identity >= 0.95) & (sm.qcov >= 0.8)].sort_values("identity").drop_duplicates("query", keep="last").set_index("query") if len(sm) else sm
            lt = loci[loci.tag == gt]
            for r in g.itertuples():
                row = dict(protein=r.protein, tag=tag, genome_tag=gt, length=r.length, longer_than_450=r.length > 450,
                           family_class=getattr(r, "family_class", "NA"), selfmap=r.protein in sm.index)
                if row["selfmap"]:
                    x = sm.loc[r.protein]
                    ov = lt[(lt.contig == x.contig) & (lt.strand == x.strand) & (lt.end >= x.start) & (lt.start <= x.end)]
                    row.update(contig=x.contig, start=x.start, end=x.end, strand=x.strand, overlapping_loci=";".join(ov.locus),
                               overlapping_classes=";".join(sorted(set(ov["class"]))), has_locus=len(ov) > 0)
                else:
                    row.update(has_locus=False)
                rows.append(row)
        M = pd.DataFrame(rows)
        M.to_csv(O / "members_without_locus.tsv", sep="\t", index=False, na_rep="NA")
        print(M.groupby("tag").agg(n=("protein", "size"), selfmap=("selfmap", "sum"), with_locus=("has_locus", "sum"),
                                   over450=("longer_than_450", "sum")).to_string())

if __name__ == "__main__":
    main()
