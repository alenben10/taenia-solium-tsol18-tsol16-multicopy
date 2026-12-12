#!/usr/bin/env python3
"""R1-18 (d), follow-up: where do individual outgroup FnIII genes lie relative to the family synteny groups?

For each query gene (M. corti / H. microstoma, or any annotated assembly) the script reports: position, protein
length, CDS exons, DeepSig signal peptide, Pfam domains; other query genes within 50 kb (tandem); every outgroup
interval of synteny_outgroup_intervals.tsv on the same contig (any status) and the distance to it; and a REVERSE
projection: the 10 nearest low-copy anchor genes on each side of the gene (same anchor definition as 42_synteny.py:
<= 2 copies in each of 9 species, present in >= 4) are looked up in T. multiceps (reference frame of the synteny
groups) and E. granulosus; the largest same-contig cluster (gap <= 1 Mb) gives the syntenic position, which is
compared with the synteny-group intervals (data/antigen_family/synteny/synteny_group_intervals.tsv) and the
egra arrays.
Usage: nice -n 10 python3 -I workflow/10_antigen_family/46_outgroup_fn3_gene_check.py TAG:GENE [TAG:GENE ...]
       (default: the 7 M. corti MCU genes named by the lead + every H. microstoma gene listed in the
        fnIII_domain_genes column of synteny_outgroup_intervals.tsv)
Output: results/antigen_family/synteny_outgroup_fn3_genes.tsv
"""
import collections, importlib.util as _u, re, sys
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)
_s2 = _u.spec_from_file_location("ogi", Path(__file__).with_name("44_outgroup_intervals.py"))
OGI = _u.module_from_spec(_s2); _s2.loader.exec_module(OGI)
DEFAULT_MCOR = ["MCU_013283", "MCU_013284", "MCU_013220", "MCU_005641", "MCU_005639", "MCU_014664", "MCU_000941"]


def main():
    oi = pd.read_csv(L.RES / "synteny_outgroup_intervals.tsv", sep="\t", keep_default_na=False)
    q = [a.split(":") for a in sys.argv[1:]]
    if not q:
        q = [("mcor", g) for g in DEFAULT_MCOR]
        for v in oi[oi.target == "hmic"].fnIII_domain_genes:
            q += [("hmic", g) for g in v.split(";") if g not in ("none", "NA", "")]
    q = list(dict.fromkeys(map(tuple, q)))
    gc = pd.read_csv(L.OF_DIR / "Orthogroups/Orthogroups.GeneCount.tsv", sep="\t", index_col=0)[L.OF_SPECIES]
    low = set(gc[(gc <= 2).all(axis=1) & ((gc >= 1).sum(axis=1) >= 4)].index)
    g2 = pd.read_csv(L.ROOT / "data/orthology/gene2hog.tsv", sep="\t")
    g2["tag"] = g2.of_id.str.split("|").str[0]; g2["gene"] = g2.of_id.str.split("|", n=1).str[1]
    ogof = {t: dict(zip(d.gene, d.hog_N0)) for t, d in g2.groupby("tag")}
    sgi = pd.read_csv(L.SYN / "synteny_group_intervals.tsv", sep="\t")
    arr = pd.read_csv(L.RES / "synteny_arrays.tsv", sep="\t", keep_default_na=False)
    cache = {}
    rows = []
    for t, gid in q:
        if t not in cache:
            g = L.genes(t); g["og"] = g.gene_id.map(ogof.get(t, {}))
            pf = pd.read_csv(L.ROOT / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_name", "protein_length", "domain_score"])
            sp = set()
            for l in open(L.ROOT / f"data/topology/deepsig/{t}.deepsig.gff3"):
                x = l.split("\t")
                if len(x) > 2 and x[2] == "Signal peptide":
                    sp.add(x[0].split("|")[1])
            gm = pd.read_csv(L.ROOT / f"data/proteomes/{t}.gene_map.tsv", sep="\t")
            plen = dict(zip(gm[gm.selected == 1].gene_id, gm[gm.selected == 1].protein_length))
            cache[t] = (g, pf, sp, OGI.gene_models(t), plen)
        g, pf, sp, ncds, plen = cache[t]
        r = g[g.gene_id == gid]
        if not len(r):
            rows.append(dict(tag=t, gene=gid, note="gene not in annotation")); continue
        r = r.iloc[0]
        p = pf[pf.gene_id == gid]
        others = [x for tt, x in q if tt == t and x != gid]
        og_ = g[g.gene_id.isin(others) & (g.contig == r.contig)]
        tand = [f"{o.gene_id}({min(abs(o.start - r.end), abs(r.start - o.end))}bp)" for o in og_.itertuples()
                if min(abs(o.start - r.end), abs(r.start - o.end)) <= 50_000]
        iv = []
        for x in oi[(oi.target == t) & oi.interval.str.startswith(r.contig + ":")].itertuples():
            m = re.match(r".+:(\d+)-(\d+)$", x.interval)
            s0, e0 = int(m.group(1)), int(m.group(2))
            d = 0 if (r.start <= e0 and r.end >= s0) else min(abs(r.start - e0), abs(s0 - r.end))
            iv.append(f"{x.query}[{x.query_types}]:{x.interval_status}:{x.interval}:dist{d}")
        # reverse projection
        cg = g[(g.contig == r.contig) & g.og.isin(low) & (g.gene_id != gid)]
        left = cg[cg.end < r.start].sort_values("end", ascending=False).head(10)
        right = cg[cg.start > r.end].sort_values("start").head(10)
        anc = pd.concat([left.assign(side="L"), right.assign(side="R")])
        proj = {}
        for tgt in ["tmul", "egra"]:
            tg = L.genes(tgt); tg["og"] = tg.gene_id.map(ogof.get(tgt, {}))
            tg = tg[tg.og.isin(set(anc.og))]
            hits = tg.merge(anc[["og", "side"]], on="og")
            best = None
            for c, d in hits.groupby("contig"):
                d = d.sort_values("start"); cur = [d.iloc[0]]
                for _, h in d.iloc[1:].iterrows():
                    if h.start - cur[-1].end > 1_000_000:
                        if best is None or len(cur) > len(best): best = cur
                        cur = [h]
                    else:
                        cur.append(h)
                if best is None or len(cur) > len(best): best = cur
            if best is None:
                proj[tgt] = ("not_found", 0, "NA", "none"); continue
            c = best[0].contig; s0 = min(h.start for h in best); e0 = max(h.end for h in best)
            nset = len({h.og for h in best})
            sides = "".join(sorted({h.side for h in best}))
            if tgt == "tmul":
                ov = sgi[(sgi.ref_contig == c) & (sgi.ref_start <= e0 + 200_000) & (sgi.ref_end >= s0 - 200_000)]
                near = ";".join(f"{x.synteny_group}({x.ref_start}-{x.ref_end})" for x in ov.itertuples()) or "none"
            else:
                ov = arr[(arr.tag == "egra") & (arr.contig.astype(str) == str(c)) & (arr.start <= e0 + 200_000) & (arr.end >= s0 - 200_000)]
                near = ";".join(f"{x.array_id}[{x.member_types[:40]}|{x.synteny_group}]" for x in ov.itertuples()) or "none"
            proj[tgt] = (f"{c}:{s0}-{e0}", nset, sides, near)
        rows.append(dict(tag=t, gene=gid, contig=r.contig, contig_len=L.fai(t)[r.contig], start=r.start, end=r.end,
                         strand=r.strand, protein_length=plen.get(gid, "NA"),
                         n_cds_exons=ncds.get(gid, 0), signal_peptide=gid in sp,
                         pfam=",".join(f"{a}({b})" for a, b in zip(p.pfam_name, p.domain_score)) or "none",
                         tandem_query_genes_50kb=";".join(tand) or "none",
                         outgroup_intervals_same_contig=";".join(iv) or "none",
                         n_flank_anchors=len(anc), flank_anchor_sides=f"L{len(left)}/R{len(right)}",
                         tmul_position=proj["tmul"][0], tmul_n_anchors=proj["tmul"][1], tmul_anchor_sides=proj["tmul"][2],
                         tmul_synteny_groups_within_200kb=proj["tmul"][3],
                         egra_position=proj["egra"][0], egra_n_anchors=proj["egra"][1],
                         egra_arrays_within_200kb=proj["egra"][3]))
    out = pd.DataFrame(rows)
    out.to_csv(L.RES / "synteny_outgroup_fn3_genes.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
    print(out.drop(columns=["outgroup_intervals_same_contig"]).to_string())
    print(out[["gene", "outgroup_intervals_same_contig"]].to_string())


if __name__ == "__main__":
    main()
