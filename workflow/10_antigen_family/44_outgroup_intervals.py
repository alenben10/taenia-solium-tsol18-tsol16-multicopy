#!/usr/bin/env python3
"""R1-18 (d): test of absence where homology search has no power.  For every synteny group (output of
42_synteny.py) the syntenic interval in H. microstoma (hmic, chromosome-level) and M. corti (mcor, scaffolds) is
located with the same anchors, and everything in it is listed.  The same listing is made for the cross-genus
intervals of the arrays that carry named types / round-0 tree-clade loci (Taenia array -> Echinococcus interval and
vice versa), because an empty projected interval is the positional test of the tree-based orthology.

Interval of a synteny group in a target = projection (42_synteny.py, data/antigen_family/synteny/projections.tsv)
of the group's T. multiceps arrays (else of its other arrays) with the most anchors in the cluster; status
'bracketed' (anchors on both sides) or 'one_sided' (predicted from the direction of the two innermost anchors,
+/- 25 kb); 'one_sided_beyond_contig_end' = the predicted position lies off the target contig.
Contents of an interval:
  * annotated genes: Pfam domains (results/domains/<tag>.pfam.tsv), DeepSig signal peptide
    (data/topology/deepsig/<tag>.deepsig.gff3), protein length, number of CDS exons (GFF3);
  * all_loci.tsv loci of ANY class (incl. weak / generic FnIII);
  * genome-wide six-frame ORF hits of 05_genome_search.sh (<tag>.orf.domtbl, family HMMs, reported at E <= 10);
  * a new six-frame search restricted to the interval: esl-translate -l 20 (ORFs >= 20 aa) | hmmsearch with
    OAF_all.hmm (7 subfamily HMMs + OAF_FN3) and Pfam fn3, -Z 1000000 --domZ 1000000 (fixed, ~ genome-wide ORF
    count), -E 1000 --domE 1000 (very permissive reporting); best hits reported with score and E;
  * candidate = annotated gene <= 300 aa with signal peptide and <= 4 CDS exons, and any FnIII-like signal
    (Pfam fn3/FnIII-clan domain, or overlap with an ORF/interval HMM hit with domain score >= 10 bits);
    'secreted_small_unknown' = <= 300 aa, signal peptide, no Pfam domain (listed for structure prediction).
Output: results/antigen_family/synteny_outgroup_intervals.tsv (one row per synteny group x target),
        data/antigen_family/synteny/interval_contents.tsv (one row per item in an interval).
Run: nice -n 10 python3 -I workflow/10_antigen_family/44_outgroup_intervals.py   (~2 min, 1 thread)
"""
import collections, gzip, importlib.util as _u, re
from pathlib import Path
import pandas as pd

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)
W = L.SYN / "intervals"
NAMED = ["18K", "16K", "45W", "Tso31", "EG95", "oncB"]
FN3_PFAM = re.compile(r"fn3|FN3|Fn3|fibronectin|Fibronectin|FNIII|Interfer-bind|Ig|EGF", re.I)


def gene_models(tag):
    gff = L.ASM[tag][2]
    ncds = collections.Counter(); par = {}
    with gzip.open(gff, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
            if x[2] == "mRNA":
                par[a["ID"]] = a.get("Parent", "").replace("gene:", "")
            elif x[2] == "CDS":
                ncds[a.get("Parent")] += 1
    best = collections.defaultdict(int)
    for t, n in ncds.items():
        g = par.get(t)
        if g:
            best[g] = max(best[g], n)
    return best


def main():
    W.mkdir(parents=True, exist_ok=True)
    arrays = pd.read_csv(L.RES / "synteny_arrays.tsv", sep="\t", keep_default_na=False, na_values=[""])
    proj = pd.read_csv(L.SYN / "projections.tsv", sep="\t")
    loci = L.loci_table()
    targets = ["hmic", "mcor"]
    # requests: (group/array label, kind, source array ids, target)
    req = []
    for sg, d in arrays[arrays.synteny_group.str.startswith("SG")].groupby("synteny_group"):
        src = list(d[d.tag == "tmul"].array_id) or list(d.array_id)
        for t in targets:
            req.append((sg, "synteny_group", d.synteny_group_types.iloc[0], src, t))
    named = arrays[(arrays[[f"n_{t}" for t in NAMED]].sum(axis=1) > 0) | (arrays.r0_tree_clades != "NA")]
    for ar in named.itertuples():
        if ar.tag in ("tmul", "tsag", "tasi", "htae", "tsol_wbps", "tsol_mex"):
            cross = ["egra", "emul"]
        elif ar.tag in ("egra", "emul"):
            cross = ["tmul", "tsag", "tasi"]
        else:
            continue
        lab = ";".join(f"{t}:{getattr(ar, 'n_' + t)}" for t in NAMED if getattr(ar, "n_" + t) > 0)
        lab = (lab + ("|r0:" + ar.r0_tree_clades if ar.r0_tree_clades != "NA" else "")).strip("|")
        for t in cross + targets:
            req.append((ar.array_id, "named_array", lab, [ar.array_id], t))
    rows, items = [], []
    cache = {}
    for t in ["hmic", "mcor", "egra", "emul", "tmul", "tsag", "tasi"]:
        g = L.genes(t)
        pf = pd.read_csv(L.ROOT / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_name", "protein_length"])
        dom = pf.groupby("gene_id").pfam_name.apply(lambda v: ",".join(sorted(set(v)))).to_dict()
        plen = pf.groupby("gene_id").protein_length.max().to_dict()
        gm = pd.read_csv(L.ROOT / f"data/proteomes/{t}.gene_map.tsv", sep="\t")
        plen.update({k: v for k, v in zip(gm[gm.selected == 1].gene_id, gm[gm.selected == 1].protein_length) if k not in plen})
        sp = set()
        dsp = L.ROOT / f"data/topology/deepsig/{t}.deepsig.gff3"
        if dsp.exists():
            for l in open(dsp):
                x = l.split("\t")
                if len(x) > 2 and x[2] == "Signal peptide":
                    sp.add(x[0].split("|")[1])
        orf = []
        od = L.AF / f"genome_search/{t}.orf.domtbl"
        if od.exists():
            hdr = {}
            for l in open(L.AF / f"genome_search/{t}.orf.hits.headers"):
                m = re.match(r"(\S+) source=(\S+) coords=(\d+)\.\.(\d+)", l)
                if m:
                    hdr[m.group(1)] = (m.group(2), int(m.group(3)), int(m.group(4)))
            for l in open(od):
                if l.startswith("#"):
                    continue
                x = l.split()
                c, a_, b_ = hdr[x[0]]
                orf.append((c, min(a_, b_), max(a_, b_), x[0], x[3], float(x[12]), float(x[13])))
        cache[t] = dict(genes=g, dom=dom, plen=plen, sp=sp, ncds=gene_models(t),
                        orf=pd.DataFrame(orf, columns=["contig", "start", "end", "orf", "hmm", "ievalue", "score"]))
    done = {}
    for label, kind, types, src, t in req:
        pr = proj[proj.array_id.isin(src) & (proj.target == t)].copy()
        base = dict(query=label, query_kind=kind, query_types=types, source_arrays=";".join(src), target=t,
                    target_species=L.ASM[t][0])
        pr = pr[pr.status != "not_found"]
        if not len(pr):
            rows.append(dict(base, interval_status="not_found", interval="NA", n_anchors=0)); continue
        pr = pr.sort_values(["n_cluster", "status"], ascending=[False, True])
        b = pr.iloc[0]
        st = b.status
        if "beyond_contig_end" in st or "below_k" in st or "single_anchor" in st:
            rows.append(dict(base, interval_status=st, interval=f"{b.contig}:{int(b.interval_start)}-{int(b.interval_end)}",
                             n_anchors=int(b.n_cluster), anchors_left_right=f"{int(b.n_left)}/{int(b.n_right)}",
                             verdict="interval not found (anchors insufficient or predicted position off the target contig)"))
            continue
        c, s0, e0 = b.contig, int(b.interval_start), int(b.interval_end)
        key = (t, c, s0, e0)
        if key not in done:
            done[key] = interval_contents(t, c, s0, e0, cache[t], loci)
        info, its = done[key]
        for it in its:
            items.append(dict(query=label, target=t, interval=f"{c}:{s0}-{e0}", **it))
        rows.append(dict(base, interval_status=st, interval=f"{c}:{s0}-{e0}", interval_len=e0 - s0 + 1,
                         n_anchors=int(b.n_cluster), anchors_left_right=f"{int(b.n_left)}/{int(b.n_right)}", **info))
    out = pd.DataFrame(rows)
    out.to_csv(L.RES / "synteny_outgroup_intervals.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(items).to_csv(L.SYN / "interval_contents.tsv", sep="\t", index=False, na_rep="NA")
    print(out.groupby(["query_kind", "target", "interval_status"]).size().to_string())
    print(out[out.get("n_candidates", pd.Series(0, index=out.index)).fillna(0) > 0][["query", "target", "interval", "candidates"]].to_string())


def interval_contents(t, c, s0, e0, C, loci):
    g = C["genes"]; g = g[(g.contig == c) & (g.end >= s0) & (g.start <= e0)]
    its = []
    # interval six-frame search
    fa = W / f"{t}_{c}_{s0}_{e0}.fa"
    L.faidx(t, [(c, s0, e0)], fa)
    orf = W / "orf.faa"
    L.sh(f"esl-translate -W -l 20 {fa} > {orf}")
    hits = []
    for h in ["search/OAF_all.hmm", "profiles/pfam_fn3.hmm"]:
        dt = W / "x.domtbl"
        L.sh(f"nice -n 10 hmmsearch --cpu 0 -Z 1000000 --domZ 1000000 -E 1000 --domE 1000 --noali -o /dev/null "
             f"--domtblout {dt} {L.AF / h} {orf}")
        hdr = {}
        for l in open(orf):
            if l.startswith(">"):
                m = re.match(r">(\S+) source=\S+ coords=(\d+)\.\.(\d+)", l)
                if m:
                    hdr[m.group(1)] = (int(m.group(2)), int(m.group(3)))
        for l in open(dt):
            if l.startswith("#"):
                continue
            x = l.split()
            a_, b_ = hdr[x[0]]
            hits.append(dict(kind="interval_6frame_hmm", id=x[0], hmm=x[3], start=s0 + min(a_, b_) - 1,
                             end=s0 + max(a_, b_) - 1, dom_ievalue=float(x[12]), dom_score=float(x[13]),
                             orf_len=int(x[2])))
    fa.unlink(); orf.unlink()
    hits = sorted(hits, key=lambda h: -h["dom_score"])
    for h in hits[:10]:
        its.append(h)
    o = C["orf"]; o = o[(o.contig == c) & (o.end >= s0) & (o.start <= e0)]
    for r in o.itertuples():
        its.append(dict(kind="genome_orf_hmm_hit", id=r.orf, hmm=r.hmm, start=r.start, end=r.end,
                        dom_ievalue=r.ievalue, dom_score=r.score))
    lo = loci[(loci.tag == t) & (loci.contig == c) & (loci.end >= s0) & (loci.start <= e0)]
    for r in lo.itertuples():
        its.append(dict(kind="all_loci_locus", id=r.locus, hmm=r.best_subfamily_hmm if isinstance(r.best_subfamily_hmm, str) else "NA",
                        start=r.start, end=r.end, locus_class=lo.loc[r.Index, "class"]))
    cands, sec = [], []
    good_hits = [h for h in hits if h["dom_score"] >= 10] + [dict(start=r.start, end=r.end) for r in o.itertuples() if r.score >= 10]
    for r in g.itertuples():
        d = C["dom"].get(r.gene_id, ""); pl = C["plen"].get(r.gene_id, 0); spp = r.gene_id in C["sp"]
        nc = C["ncds"].get(r.gene_id, 0)
        fn3 = bool(re.search(r"fn3|FN3|Fn3|fibronectin", d, re.I)) or any(h["start"] <= r.end and h["end"] >= r.start for h in good_hits)
        small_sec = spp and 0 < pl <= 300 and 0 < nc <= 4
        flag = "candidate" if (small_sec and fn3) else "secreted_small_unknown" if (small_sec and not d) else \
            "fnIII_domain_gene" if fn3 else "NA"
        its.append(dict(kind="annotated_gene", id=r.gene_id, start=r.start, end=r.end, protein_length=pl,
                        n_cds_exons=nc, signal_peptide=spp, pfam=d or "none", flag=flag))
        if flag == "candidate":
            cands.append(r.gene_id)
        if flag == "secreted_small_unknown":
            sec.append(r.gene_id)
    best = hits[0] if hits else None
    info = dict(n_genes=len(g), genes=";".join(g.gene_id) or "none",
                n_genes_with_signal_peptide=int(sum(x in C["sp"] for x in g.gene_id)),
                fnIII_domain_genes=";".join(x["id"] for x in its if x.get("flag") in ("fnIII_domain_gene", "candidate")) or "none",
                n_all_loci_any_class=len(lo), all_loci=";".join(f"{r.locus}({lo.loc[r.Index, 'class']})" for r in lo.itertuples()) or "none",
                n_genome_orf_hits=len(o), genome_orf_hits=";".join(f"{r.orf}:{r.hmm}:{r.score}bits:E{r.ievalue:.2g}" for r in o.itertuples()) or "none",
                interval_6frame_best=f"{best['hmm']}:{best['dom_score']}bits:iE{best['dom_ievalue']:.2g}:{best['start']}-{best['end']}" if best else "none",
                n_interval_6frame_hits_ge10bits=sum(1 for h in hits if h["dom_score"] >= 10),
                n_candidates=len(cands), candidates=";".join(cands) or "none",
                secreted_small_unknown=";".join(sec) or "none",
                verdict=("interval found; contains candidate(s)" if cands else
                         "interval found; no candidate (no small secreted gene with FnIII-like signal; "
                         f"best permissive 6-frame hit {best['dom_score'] if best else 0} bits)"))
    return info, its


if __name__ == "__main__":
    main()
