#!/usr/bin/env python3
"""R1-03 (b, genome level): leave-one-GENUS-out recall of the annotation-independent genome search,
and genome-level recall of the genome search itself (full profiles) against annotated members.

For genus G in Taenia (tsol_wbps, tsag, tasi, tmul), Echinococcus (emul, egra), Hydatigera (htae):
  (1) miniprot with the production query set data/antigen_family/search/family_queries.fa minus every
      query from genus G (UniProt seeds by organism, proteome-derived queries by species tag), same
      parameters as 05_genome_search.sh (-G 10k --outs=0.3 -p 0.3 -N 100 --outc=0.3), on the existing
      miniprot index data/antigen_family/genome_search/<tag>.mpi (read only);
  (2) six-frame ORFs >= 20 aa (esl-translate -W -l 20, ORFs <= 30,000 aa) + hmmsearch with the
      LOGO_<G> profiles built by 32_recall_leave_out.py (domain model FN3__LOGO_<G> + the per-type
      HMMs without genus G), fixed -Z/--domZ 12000, domain reporting >= 5 bits.
  Known loci = results/antigen_family/family_loci.tsv of that assembly (type = subfamily_bestseed).
  A locus is recovered when a miniprot alignment (query coverage >= 0.3, as in 06_call_loci.py) or an
  ORF domain hit >= threshold bits overlaps it on the same contig and strand.
Annotated-member recall of the genome approach (full profiles, production run): round-0 proteome members
self-aligned to their own genome (miniprot, >= 95 % identity, >= 80 % coverage) and checked for overlap with
the production loci (family_loci.tsv; loci/all_loci.tsv) and raw production miniprot / six-frame ORF hits.
Member lists and loci: round-0 snapshot by default (39_r1_common.MEMBERS / LOCI; env overrides).
Outputs: data/antigen_family/r1_recall/genome_logo/<G>/<tag>.{miniprot.gff,orf.domtbl,orf.hits.faa}
         data/antigen_family/r1_recall/genome_logo_locus_scores.tsv
         genome-level rows appended to results/antigen_family/recall_leave_one_out.tsv
Run after 32:  nice -n 10 python3 -I workflow/10_antigen_family/33_recall_genome_logo.py [THREADS]
"""
import collections, importlib, re, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, S, RES, RW = C.ROOT, C.PROF, C.SRCH, C.RES, C.RW
TH = sys.argv[1] if len(sys.argv) > 1 else "1"
GS = ROOT / "data/antigen_family/genome_search"
GEN = {"Taenia": ["tsol_wbps", "tsag", "tasi", "tmul"], "Echinococcus": ["emul", "egra"], "Hydatigera": ["htae"]}


def genome(tag):
    g = ROOT / f"data/antigen_family/genomes_tsol/{tag}.fa"
    return g if g.exists() else ROOT / f"data/antigen_family/genomes/{tag}.fa"


def parse_miniprot(p):
    out, paf = [], None
    for l in open(p):
        if l.startswith("##PAF"):
            paf = l.rstrip("\n").split("\t"); continue
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        if len(x) < 9 or x[2] != "mRNA":
            continue
        a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        q, qs, qe = a["Target"].split()
        out.append(dict(contig=x[0], start=int(x[3]), end=int(x[4]), strand=x[6], query=q, qlen=int(paf[2]),
                        qcov=(int(qe) - int(qs) + 1) / int(paf[2]), identity=float(a.get("Identity", 0))))
    return pd.DataFrame(out)


def parse_orf_hits(domtbl, faa):
    hdr = {}
    for l in open(faa):
        if l.startswith(">"):
            m = re.search(r"^>(\S+) .*source=(\S+) coords=(\d+)\.\.(\d+)", l)
            hdr[m.group(1)] = (m.group(2), int(m.group(3)), int(m.group(4)))
    rows = []
    for r in C.domtbl(domtbl):
        ctg, c1, c2 = hdr[r["target"]]
        ef, et = r["env_from"], r["env_to"]
        if c1 <= c2:
            gs, ge, st = c1 + 3 * (ef - 1), c1 + 3 * et - 1, "+"
        else:
            gs, ge, st = c1 - 3 * et + 1, c1 - 3 * (ef - 1), "-"
        rows.append(dict(orf=r["target"], model=r["model"], dbits=r["dbits"], contig=ctg, gstart=gs, gend=ge, strand=st))
    return pd.DataFrame(rows)


def query_genus(q, acc_genus):
    if "~" in q:
        return C.TAG2GENUS.get(q.split("~")[0], "other")
    return acc_genus.get(q.split("|")[0], "other")


def main():
    seedtab = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    acc_genus = dict(zip(seedtab.accession, seedtab.organism.str.split().str[0]))
    Q = C.read_fasta(S / "family_queries.fa")
    loci = pd.read_csv(C.LOCI, sep="\t")
    loci["type"] = loci.subfamily_bestseed.map(C.SUB2TYPE)
    det = []
    for G, tags in GEN.items():
        O = RW / "genome_logo" / G; O.mkdir(parents=True, exist_ok=True)
        q = {k: v for k, v in Q.items() if query_genus(k, acc_genus) != G}
        C.write_fasta(q, O / "queries.fa")
        # held-out profiles from 32 (domain model + per-type HMMs that contain no genus-G seed)
        sc = f"LOGO_{G}"
        pt = [s for s in C.ALL_SUBS if not set(C.read_fasta(P / f"{s}.seed.fa")) <= set(seedtab[seedtab.organism.str.startswith(G)].accession)]
        hm = [RW / f"models/FN3__{sc}.hmm"] + [P / f"{s}.hmm" for s in pt]
        C.sh(f"cat {' '.join(map(str, hm))} > {O}/profiles.hmm")
        print(G, "queries", len(q), "of", len(Q), "profiles", ["FN3__" + sc] + pt, flush=True)
        for t in tags:
            gff, dt, hits = O / f"{t}.miniprot.gff", O / f"{t}.orf.domtbl", O / f"{t}.orf.hits.faa"
            if not gff.exists():
                C.sh(f"miniprot -t {TH} -G 10k --gff --trans --outs=0.3 -p 0.3 -N 100 --outc=0.3 -P {t} {GS}/{t}.mpi {O}/queries.fa > {gff}.tmp 2> {O}/{t}.miniprot.log && mv {gff}.tmp {gff}")
            if not hits.exists():
                orf = O / f"{t}.orf.faa"
                C.sh(f"esl-translate -W -l 20 {genome(t)} | seqkit seq -j 1 -M 30000 > {orf}")
                C.sh(f"{C.HMMSEARCH.replace('--cpu 0', '--cpu ' + ('0' if TH == '1' else str(int(TH) - 1)))} -T 5 --domT 5 --noali -o /dev/null --domtblout {dt} {O}/profiles.hmm {orf}")
                C.sh(f"grep -v '^#' {dt} | awk '{{print $1}}' | sort -u > {O}/{t}.orf.hit_ids")
                C.sh(f"esl-sfetch --index {orf} > /dev/null && esl-sfetch -f {orf} {O}/{t}.orf.hit_ids > {hits}.tmp && mv {hits}.tmp {hits}")
                C.sh(f"rm -f {orf} {orf}.ssi")
            mp = parse_miniprot(gff)
            mp = mp[mp.qcov >= 0.3] if len(mp) else mp
            orf = parse_orf_hits(dt, hits)
            L = loci[loci.assembly_tag == t]
            for r in L.itertuples():
                m = mp[(mp.contig == r.contig) & (mp.strand == r.strand) & (mp.end >= r.start) & (mp.start <= r.end)] if len(mp) else mp
                o = orf[(orf.contig == r.contig) & (orf.strand == r.strand) & (orf.gend >= r.start) & (orf.gstart <= r.end)] if len(orf) else orf
                dom = o[o.model.str.startswith("FN3__")].dbits.max() if len(o) else np.nan
                det.append(dict(held_out=G, tag=t, locus=r.locus, type=r.type, subfamily=r.subfamily_bestseed, source=r.source,
                                completeness=r.completeness, best_core_bits_full=r.best_core_bits,
                                miniprot_n=len(m), miniprot_best_identity=m.identity.max() if len(m) else np.nan,
                                miniprot_best_query=m.sort_values("identity")["query"].iloc[-1] if len(m) else "",
                                orf_domain_bits=dom, orf_any_bits=o.dbits.max() if len(o) else np.nan,
                                orf_best_model=o.sort_values("dbits").model.iloc[-1] if len(o) else ""))
            print("done", G, t, len(L), "loci", flush=True)
    D = pd.DataFrame(det)
    D.to_csv(RW / "genome_logo_locus_scores.tsv", sep="\t", index=False, na_rep="NA")
    rec = []
    for (G, t, ty), g in list(D.groupby(["held_out", "tag", "type"])) + [((G, t, "all"), g) for (G, t), g in D.groupby(["held_out", "tag"])]:
        base = dict(level="genome", design="leave_one_genus_out", scenario=f"LOGO_{G}", held_out=G, target_set="genome_locus",
                    stratum=f"tag:{t};type:{ty}", genome_tag=t, locus_type=ty)
        n = len(g)
        k = int((g.miniprot_n > 0).sum())
        rec.append(dict(base, search_mode="miniprot", threshold_kind="qcov>=0.3", threshold=0.3, n_held_out=n, n_detected=k,
                        recall=round(k / n, 4), best_score=g.miniprot_best_identity.max(), median_score=g.miniprot_best_identity.median()))
        for mode, col in (("orf_domain_hmm", "orf_domain_bits"), ("orf_any_hmm", "orf_any_bits")):
            for th in C.BIT_GRID:
                k = int((g[col].fillna(-1) >= th).sum())
                rec.append(dict(base, search_mode=mode, threshold_kind="bits", threshold=th, n_held_out=n, n_detected=k,
                                recall=round(k / n, 4), best_score=g[col].max(), median_score=g[col].median()))
        for th in C.BIT_GRID:
            k = int(((g.miniprot_n > 0) | (g.orf_any_bits.fillna(-1) >= th)).sum())
            rec.append(dict(base, search_mode="miniprot_or_orf_any", threshold_kind="bits", threshold=th, n_held_out=n,
                            n_detected=k, recall=round(k / n, 4), best_score=np.nan, median_score=np.nan))
    # genome approach (full profiles, production run in data/antigen_family/genome_search) vs annotated
    # proteome members: each member protein is self-aligned to its own genome (miniprot, best alignment with
    # identity >= 0.95 and query coverage >= 0.8 = the member's locus); recovered if overlapped (same contig and
    # strand) by (i) a core/core_fragment locus of family_loci.tsv, (ii) any locus of loci/all_loci.tsv (any
    # class), (iii) a production miniprot alignment (qcov >= 0.3; own-species queries were excluded in 05),
    # (iv) a production six-frame ORF domain hit >= threshold bits (any OAF model).
    mem = pd.read_csv(C.MEMBERS, sep="\t")
    mem["type"] = C.member_type(mem)
    allL = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t")
    O = RW / "member_selfmap"; O.mkdir(parents=True, exist_ok=True)
    mrows = []
    for t, g in mem.groupby("tag"):
        if not (GS / f"{t}.mpi").exists():
            continue
        sq = C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa")
        C.write_fasta({p_: sq[p_].rstrip("*") for p_ in g.protein}, O / f"{t}.members.fa")
        gff = O / f"{t}.selfmap.gff"
        if not gff.exists():
            C.sh(f"miniprot -t {TH} -G 20k --gff -N 5 {GS}/{t}.mpi {O}/{t}.members.fa > {gff}.tmp 2> {O}/{t}.log && mv {gff}.tmp {gff}")
        sm = parse_miniprot(gff)
        sm = sm[(sm.identity >= 0.95) & (sm.qcov >= 0.8)].sort_values("identity").drop_duplicates("query", keep="last").set_index("query")
        pm = parse_miniprot(GS / f"{t}.miniprot.gff"); pm = pm[pm.qcov >= 0.3]
        po = parse_orf_hits(GS / f"{t}.orf.domtbl", GS / f"{t}.orf.hits.faa")
        po = po[po.model != "fn3"]
        fl, al = loci[loci.assembly_tag == t], allL[allL.tag == t]
        for r in g.itertuples():
            row = dict(tag=t, protein=r.protein, gene_id=r.gene_id, type=r.type, selfmap=r.protein in sm.index)
            if row["selfmap"]:
                x = sm.loc[r.protein]
                ov = lambda d, s_="start", e_="end": d[(d.contig == x.contig) & (d.strand == x.strand) & (d[e_] >= x.start) & (d[s_] <= x.end)]
                row.update(contig=x.contig, start=x.start, end=x.end, strand=x.strand,
                           family_locus=";".join(ov(fl).locus), any_locus_class=";".join(sorted(set(ov(al)["class"]))),
                           miniprot_n=len(ov(pm)), orf_best_bits=ov(po, "gstart", "gend").dbits.max() if len(po) else np.nan)
            mrows.append(row)
    Mm = pd.DataFrame(mrows)
    Mm.to_csv(RW / "annotated_member_genome_recall.tsv", sep="\t", index=False, na_rep="NA")
    for (t, ty), gg in list(Mm.groupby(["tag", "type"])) + [((t, "all"), g) for t, g in Mm.groupby("tag")]:
        n = len(gg)
        tests = [("selfmap_located", "identity>=0.95,qcov>=0.8", np.nan, gg.selfmap.astype(bool)),
                 ("genome_pipeline_core_locus", "production_rule", C.PROD_E, gg.family_locus.fillna("").astype(str).str.len() > 0),
                 ("genome_pipeline_any_locus", "any_class", np.nan, gg.any_locus_class.fillna("").astype(str).str.len() > 0),
                 ("miniprot", "qcov>=0.3", 0.3, gg.miniprot_n.fillna(0) > 0)]
        tests += [("orf_any_hmm", "bits", th, gg.orf_best_bits.fillna(-1) >= th) for th in C.BIT_GRID]
        tests += [("miniprot_or_orf_any", "bits", th, (gg.miniprot_n.fillna(0) > 0) | (gg.orf_best_bits.fillna(-1) >= th)) for th in C.BIT_GRID]
        for mode, tk, th, hit in tests:
            rec.append(dict(level="genome", design="annotated_member_recall", scenario="full", held_out="none",
                            target_set="annotated_member", stratum=f"tag:{t};type:{ty}", genome_tag=t, locus_type=ty,
                            search_mode=mode, threshold_kind=tk, threshold=th, n_held_out=n, n_detected=int(hit.sum()),
                            recall=round(hit.mean(), 4), best_score=np.nan, median_score=np.nan))
    R0 = pd.read_csv(RES / "recall_leave_one_out.tsv", sep="\t")
    R0 = R0[R0.level != "genome"]
    R = pd.concat([R0, pd.DataFrame(rec)], ignore_index=True)
    R.to_csv(RES / "recall_leave_one_out.tsv", sep="\t", index=False, na_rep="NA")
    x = pd.DataFrame(rec)
    y = x[(x.locus_type == "all") & (x.threshold.isin([0.3, 20, C.PROD_E]) | x.threshold.isna())]
    print(y[["design", "held_out", "genome_tag", "search_mode", "threshold", "n_held_out", "n_detected", "recall"]].to_string())


if __name__ == "__main__":
    main()
