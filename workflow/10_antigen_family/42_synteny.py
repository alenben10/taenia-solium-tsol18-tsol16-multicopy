#!/usr/bin/env python3
"""R1-18: positional orthology of OAF and oncA-like arrays across taeniid genomes, using flanking
single-copy orthogroup anchors (independent of the FnIII alignment).

Usage (from the repo root):
  nice -n 10 python3 -I workflow/10_antigen_family/42_synteny.py [--loci data/antigen_family/loci/all_loci.tsv]
       [--gap 50000] [--nflank 10] [--k 3] [--threads 1]

Steps
 1. Loci: every locus of the input locus table (default all_loci.tsv; must have locus, tag, contig, start, end,
    strand, class) whose class is core, core_fragment, oncA_like or weak_core_like ('weak' and
    'generic_FnIII' are excluded).  Named type: family_loci.subfamily (>= 100 bits to a labelled prototype seed;
    18K/16K/45W/Tso31/EG95/oncB), OAF_divergent otherwise; oncA_like and weak_core_like kept as classes.
    Round-0 tree clade of the locus (if any) from results/antigen_family/phylogeny_tip_loci.tsv (script 41).
 2. Arrays: loci on one contig, single-linkage with gaps <= --gap (50 kb); an array must contain >= 1 locus of
    class core, core_fragment or oncA_like.
 3. Anchor orthogroups: OrthoFinder orthogroups (Results_ultrasens) with <= 1 gene in each of tsol_wbps, tsag,
    tasi, tmul, htae, egra, emul, hmic, mcor and present in >= 6 of them.  Family genes (annotated genes
    overlapping ANY all_loci locus incl. generic/weak, and proteome family/oncA-like members) are never anchors.
    Anchors of an array = the first --nflank anchor genes on each side (walking outward from the array ends)
    plus anchor genes inside the array span.  How located: 'annotation' (GFF + OrthoFinder), 'annotation_crosswalk'
    (tsol_mex GenBank genes -> validated WBPS gene -> orthogroup), 'miniprot' (T. solium contigs carrying arrays;
    query = the T. multiceps (else T. saginata, T. asiatica) protein of every anchor orthogroup; hit kept at
    query coverage >= 0.4 and identity >= 0.5, best-scoring query per 1-kb-overlap cluster, not overlapping a
    family locus; added only where no annotated gene of the same orthogroup is present).
 4. Pairwise array synteny (different assemblies): shared anchor orthogroups (n_shared) and order conservation
    (fraction of concordant anchor pairs, either orientation).  Projection: the anchors of array A are looked up
    in assembly Y; the largest same-contig cluster (gap <= 1 Mb) defines the syntenic interval: between the
    innermost left and innermost right anchors if both sides are present ('bracketed'), otherwise 'one_sided'
    (interval = cluster span +/- 100 kb).  Arrays of Y overlapping the interval (+/- gap) are recorded.
    Edge rule (for synteny groups): n_shared >= k (default 3) OR (projection bracketed with >= k anchors and B
    inside the interval).  Weak links (n_shared == 2) are reported, not used.
    T. solium assemblies are additionally linked by (a) the isolate orthogroups of variation/orthogroups.tsv
    (same locus in two assemblies) and (b) contig-to-genome alignment (minimap2 -x asm20 of the whole T. solium
    contig, family loci masked, to T. saginata and T. multiceps; edge if >= 2 kb of the contig aligns within
    200 kb of an array of the target, on the target contig that receives most aligned bases).
 5. Synteny groups = connected components of the edge graph (union-find); group labels = types present.
Outputs: results/antigen_family/synteny_{arrays,anchors,groups,type_positions}.tsv;
         data/antigen_family/synteny/{array_pairs,projections,array_loci}.tsv (input for 44_* and fig_synteny.py)
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import argparse, collections, importlib.util as _u, itertools, re, subprocess
from pathlib import Path
import pandas as pd
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

_s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
L = _u.module_from_spec(_s); _s.loader.exec_module(L)

# round 1 (frozen classes, locus_membership_r1.tsv via 49_r1_lib.loci_table): OAF, OAF_oncA_mixed, oncA_like and
# family_associated_noFnIII loci are kept; an array needs >= 1 OAF / mixed / oncA_like locus.
KEEP_CLASSES = ["OAF", "OAF_oncA_mixed", "oncA_like", "noFnIII"]
SEED_CLASSES = ["OAF", "OAF_oncA_mixed", "oncA_like"]
GENUS = {"tsol_wbps": "Taenia", "tsol_mex": "Taenia", "tsol_hua": "Taenia", "tsol_pun": "Taenia", "tsag": "Taenia",
         "tasi": "Taenia", "tmul": "Taenia", "htae": "Hydatigera", "egra": "Echinococcus", "emul": "Echinococcus"}
ANNOT_TAGS = ["tsol_wbps", "tsol_mex", "tsag", "tasi", "tmul", "htae", "egra", "emul", "hmic", "mcor"]
PROJ_TARGETS = ["tsol_wbps", "tsol_mex", "tsag", "tasi", "tmul", "htae", "egra", "emul", "hmic", "mcor"]
MINIMAP2 = _ap.env_tool("minimap2", "adhesome-antigen")
CLUSTER_GAP = 1_000_000


class UF:
    def __init__(self): self.p = {}
    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def u(self, a, b): self.p[self.f(a)] = self.f(b)


def anchor_ogs(max_copies=2, min_species=4):
    """Low-copy anchor orthogroups: <= max_copies genes in EACH of the 9 species and present in >= min_species.
    (A strict single-copy rule (<= 1 everywhere, >= 6 species) leaves the gene-dense, paralogue-rich regions
    that carry the family arrays with a median of 0 anchors per T. saginata array; see docs.)
    Returns {og: max copies over the 9 species}."""
    gc = pd.read_csv(L.OF_DIR / "Orthogroups/Orthogroups.GeneCount.tsv", sep="\t", index_col=0)[L.OF_SPECIES]
    ok = gc[(gc <= max_copies).all(axis=1) & ((gc >= 1).sum(axis=1) >= min_species)]
    return ok.max(axis=1).to_dict()


def gene_og():
    g = pd.read_csv(L.ROOT / "data/orthology/gene2hog.tsv", sep="\t")
    g["tag"] = g.of_id.str.split("|").str[0]; g["gene_id"] = g.of_id.str.split("|", n=1).str[1]
    out = {t: dict(zip(d.gene_id, d.hog_N0)) for t, d in g.groupby("tag")}
    cw = pd.read_csv(L.ROOT / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", sep="\t")
    cw = cw[cw.validated_relation.isin(["identical", "confirmed_variant", "new_link", "relinked"])]
    out["tsol_mex"] = {r.tsol_gb_gene: out["tsol_wbps"].get(r.validated_wbps_gene) for r in cw.itertuples()
                       if r.validated_wbps_gene in out["tsol_wbps"]}
    return out


def family_gene_ids(all_loci):
    fam = collections.defaultdict(set)
    for f in ["proteome_family_members.tsv", "proteome_oncA_like.tsv"]:
        m = pd.read_csv(L.RES / f, sep="\t")
        for r in m.itertuples():
            fam["tsol_mex" if r.tag == "tsol_gb" else r.tag].add(r.gene_id)
    for t in ANNOT_TAGS:
        g = L.genes(t)
        for gid in L.overlap_map(g, all_loci[all_loci.tag == t]):
            fam[t].add(gid)
    return fam


def run_miniprot(arrays, aog, threads):
    """Anchor proteins vs the T. solium contigs that carry arrays (all four assemblies)."""
    W = L.SYN / "miniprot"; W.mkdir(parents=True, exist_ok=True)
    tgt = W / "tsol_array_contigs.fa"; q = W / "anchor_queries.faa"; out = W / "anchors_vs_tsol.paf"
    tmpt = W / "tsol_array_contigs.fa.new"
    with open(tmpt, "w") as f:
        for tag in L.TSOL:
            cs = sorted(set(arrays[arrays.tag == tag].contig))
            reg = W / "tmp.fa"
            L.faidx(tag, [(c, 1, L.fai(tag)[c]) for c in cs], reg)
            for k, s in L.fasta(reg).items():
                c = re.sub(r"_\d+-\d+:.*$", "", k)
                f.write(f">{tag}@@{c}\n{s}\n")
            reg.unlink()
    g2 = pd.read_csv(L.ROOT / "data/orthology/gene2hog.tsv", sep="\t")
    g2 = g2[g2.hog_N0.isin(aog)]
    g2["tag"] = g2.of_id.str.split("|").str[0]; g2["gene_id"] = g2.of_id.str.split("|", n=1).str[1]
    qs = {}
    prot = {}
    for t in ["tmul", "tsag", "tasi"]:
        gm = pd.read_csv(L.ROOT / f"data/proteomes/{t}.gene_map.tsv", sep="\t")
        gm = gm[gm.selected == 1]; p2g = dict(zip(gm.protein_id, gm.gene_id))
        fa = L.fasta(L.ROOT / f"data/proteomes/{t}.longest_isoform.faa")
        prot[t] = {}
        for k, s in fa.items():
            pid = k.split("|")[-1] if "|" in k else k
            gid = p2g.get(pid, k.split("|")[1] if k.count("|") >= 2 else pid)
            prot[t][gid] = s
    for og, d in g2.groupby("hog_N0"):
        for t in ["tmul", "tsag", "tasi"]:
            r = d[d.tag == t]
            if len(r) and r.gene_id.iloc[0] in prot[t]:
                qs[f"{og}|{t}|{r.gene_id.iloc[0]}"] = prot[t][r.gene_id.iloc[0]].replace("*", ""); break
    newq = "".join(f">{k}\n{v}\n" for k, v in qs.items())
    if not q.exists() or q.read_text() != newq:   # rewrite (and re-run miniprot) only if the queries changed
        q.write_text(newq)
    if not tgt.exists() or tgt.read_text() != tmpt.read_text():
        tmpt.replace(tgt)
    else:
        tmpt.unlink()
    if not out.exists() or out.stat().st_mtime < max(q.stat().st_mtime, tgt.stat().st_mtime):
        L.sh(f"nice -n 10 miniprot -t {threads} -p 0.5 -N 3 {tgt} {q} > {out} 2> {W}/miniprot.log")
    rows = []
    for l in open(out):
        x = l.rstrip("\n").split("\t")
        if len(x) < 12:
            continue
        qlen, qs_, qe = int(x[1]), int(x[2]), int(x[3])
        cov = (qe - qs_) / qlen; ident = int(x[9]) / max(1, int(x[10]))  # col10 = matching nt, col11 = aligned nt (miniprot PAF)
        sc = int(next((t[5:] for t in x[12:] if t.startswith("AS:i:")), 0))
        tag, contig = x[5].split("@@")
        rows.append(dict(tag=tag, contig=contig, start=int(x[7]) + 1, end=int(x[8]), strand=x[4],
                         og=x[0].split("|")[0], query=x[0], qcov=round(cov, 3), identity=round(ident, 3), score=sc))
    h = pd.DataFrame(rows)
    # deterministic order (ties broken on explicit keys) before the greedy de-duplication
    h = h[(h.qcov >= 0.4) & (h.identity >= 0.5)].sort_values(["score", "tag", "contig", "start", "end", "og", "query"],
                                                              ascending=[False, True, True, True, True, True, True],
                                                              kind="mergesort")
    keep = []
    for (t, c), d in h.groupby(["tag", "contig"]):
        acc = []
        for r in d.itertuples():
            if any(min(r.end, a.end) - max(r.start, a.start) > 1000 or (a.og == r.og) for a in acc):
                continue
            acc.append(r)
        keep.extend(acc)
    return pd.DataFrame(keep, columns=["Index"] + list(h.columns)).drop(columns=["Index"])


def concordance(pos_a, pos_b):
    """fraction of concordant pairs (same order) among shared anchors; returns max(conc, 1-conc) and orientation."""
    ks = [k for k in pos_a if k in pos_b]
    if len(ks) < 3:
        return "NA", "NA"
    c = d = 0
    for i, j in itertools.combinations(ks, 2):
        s = (pos_a[i] - pos_a[j]) * (pos_b[i] - pos_b[j])
        c += s > 0; d += s < 0
    f = c / max(1, c + d)
    return round(max(f, 1 - f), 3), ("same" if f >= 0.5 else "inverted")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", default=str(L.AF / "loci/all_loci.tsv"))
    ap.add_argument("--gap", type=int, default=50_000)
    ap.add_argument("--nflank", type=int, default=10)
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--anchor-max-copies", type=int, default=2)
    ap.add_argument("--anchor-min-species", type=int, default=4)
    a = ap.parse_args()
    L.SYN.mkdir(parents=True, exist_ok=True)

    loci_all = L.loci_table() if a.loci == str(L.AF / "loci/all_loci.tsv") else _custom_loci(a.loci)
    loci = loci_all[loci_all["class"].isin(KEEP_CLASSES) & loci_all.tag.isin(L.TAENIID)].copy()
    # round-0 tree clade per locus
    tl = pd.read_csv(L.RES / "phylogeny_tip_loci.tsv", sep="\t")
    r0 = collections.defaultdict(set)
    for r in tl.itertuples():
        if isinstance(r.r0_reference_clades, str) and r.r0_reference_clades != "NA" and isinstance(r.overlapping_genome_loci, str):
            labs = [re.sub(r"\(.*", "", x) for x in r.r0_reference_clades.split(";")]
            for lo in r.overlapping_genome_loci.split(";"):
                r0[lo].update(labs)
    loci["r0_tree_clade"] = loci.locus.map(lambda x: ",".join(sorted(r0[x])) if x in r0 else "NA")
    # arrays
    arr_rows, loc2arr = [], {}
    for tag, d in loci.groupby("tag"):
        n = 0
        for g in L.cluster_positions(d, a.gap):
            dd = d.loc[g]
            if not dd["class"].isin(SEED_CLASSES).any():
                continue
            n += 1; aid = f"{tag}:A{n:03d}"
            for lo in dd.locus:
                loc2arr[lo] = aid
            tc = dd.named_type.value_counts()
            r0c = collections.Counter(x for v in dd.r0_tree_clade if v != "NA" for x in v.split(","))
            cl = L.fai(tag)[dd.contig.iloc[0]]
            cc = dd["class"].value_counts()
            arr_rows.append(dict(array_id=aid, tag=tag, species=L.ASM[tag][0], contig=dd.contig.iloc[0], contig_len=cl,
                                 start=int(dd.start.min()), end=int(dd.end.max()), n_loci=len(dd),
                                 **{f"n_class_{c}": int(cc.get(c, 0)) for c in KEEP_CLASSES},
                                 **{f"n_{t}": int(tc.get(t, 0)) for t in L.TYPE_ORDER},
                                 r0_tree_clades=";".join(f"{k}:{v}" for k, v in sorted(r0c.items())) or "NA",
                                 dist_to_contig_start=int(dd.start.min()) - 1, dist_to_contig_end=cl - int(dd.end.max()),
                                 member_loci=";".join(dd.locus),
                                 member_types=";".join(dd.named_type),
                                 member_architectures=";".join(str(x) for x in dd.get("architecture", pd.Series(["NA"] * len(dd))))))
    arrays = pd.DataFrame(arr_rows)
    loci["array_id"] = loci.locus.map(loc2arr).fillna("NA")
    loci[["locus", "tag", "contig", "start", "end", "strand", "class", "named_type", "r0_tree_clade", "array_id",
          "subfamily_fl", "completeness", "existing_model"]].to_csv(L.SYN / "array_loci.tsv", sep="\t", index=False, na_rep="NA")
    print("arrays", len(arrays), arrays.groupby("tag").size().to_dict())

    # anchors
    aogc = anchor_ogs(a.anchor_max_copies, a.anchor_min_species); aog = set(aogc); g2o = gene_og(); fam = family_gene_ids(loci_all)
    print("anchor orthogroups", len(aog))
    genes = {t: L.genes(t) for t in ANNOT_TAGS}
    for t in ANNOT_TAGS:
        genes[t]["og"] = genes[t].gene_id.map(g2o.get(t, {}))
        genes[t]["is_anchor"] = genes[t].og.isin(aog) & ~genes[t].gene_id.isin(fam[t])
        genes[t]["how"] = "annotation_crosswalk" if t == "tsol_mex" else "annotation"
    mp = run_miniprot(arrays, aog, a.threads)
    mp.to_csv(L.SYN / "miniprot_anchor_hits_tsol.tsv", sep="\t", index=False)
    floc = loci_all[loci_all.tag.isin(L.TSOL)]
    feat = {}
    for t in L.TAENIID:
        g = genes[t][genes[t].is_anchor][["gene_id", "contig", "start", "end", "strand", "og", "how"]] if t in genes else \
            pd.DataFrame(columns=["gene_id", "contig", "start", "end", "strand", "og", "how"])
        if t in L.TSOL and len(mp):
            m = mp[mp.tag == t].copy()
            fl = floc[floc.tag == t]
            m = m.loc[pd.Series([not ((fl.contig == r.contig) & (fl.start <= r.end) & (fl.end >= r.start)).any()
                                 for r in m.itertuples()], index=m.index, dtype=bool)]
            have = set(zip(g.contig, g.og))
            m = m.loc[pd.Series([(r.contig, r.og) not in have for r in m.itertuples()], index=m.index, dtype=bool)]
            m = m.assign(gene_id=m["query"].str.split("|").str[2].radd("mp:"), how="miniprot")
            g = pd.concat([g, m[["gene_id", "contig", "start", "end", "strand", "og", "how"]]], ignore_index=True)
        feat[t] = g.sort_values(["contig", "start"]).reset_index(drop=True)

    anc_rows = []
    for ar in arrays.itertuples():
        g = feat[ar.tag]; g = g[g.contig == ar.contig]
        left = g[g.end < ar.start].sort_values("end", ascending=False).head(a.nflank)
        right = g[g.start > ar.end].sort_values("start").head(a.nflank)
        inside = g[(g.start >= ar.start) & (g.end <= ar.end)]
        allg = genes[ar.tag] if ar.tag in genes else None
        for side, d in [("left", left), ("right", right), ("inside", inside)]:
            for rank, r in enumerate(d.itertuples(), 1):
                raw = "NA"
                if allg is not None and r.how != "miniprot":
                    gg = allg[allg.contig == ar.contig]
                    raw = int(((gg.end < ar.start) & (gg.end >= r.start)).sum()) if side == "left" else \
                        int(((gg.start > ar.end) & (gg.start <= r.end)).sum()) if side == "right" else "NA"
                anc_rows.append(dict(array_id=ar.array_id, tag=ar.tag, side=side, rank=rank, raw_gene_rank=raw,
                                     gene=r.gene_id, orthogroup=r.og, contig=r.contig, start=int(r.start),
                                     end=int(r.end), strand=r.strand,
                                     distance_to_array=(ar.start - int(r.end)) if side == "left" else
                                     (int(r.start) - ar.end) if side == "right" else 0, how_located=r.how,
                                     og_max_copies_9sp=int(aogc.get(r.og, 0))))
    anchors = pd.DataFrame(anc_rows)
    anchors.to_csv(L.RES / "synteny_anchors.tsv", sep="\t", index=False, na_rep="NA")
    na = anchors.groupby("array_id").size()
    arrays["n_anchors"] = arrays.array_id.map(na).fillna(0).astype(int)
    arrays["n_anchors_left"] = arrays.array_id.map(anchors[anchors.side == "left"].groupby("array_id").size()).fillna(0).astype(int)
    arrays["n_anchors_right"] = arrays.array_id.map(anchors[anchors.side == "right"].groupby("array_id").size()).fillna(0).astype(int)

    # pairwise
    aset = {k: d for k, d in anchors.groupby("array_id")}
    pos = {k: dict(zip(d.orthogroup, (d.start + d.end) / 2)) for k, d in aset.items()}
    side = {k: dict(zip(d.orthogroup, d.side)) for k, d in aset.items()}
    pairs = []
    ids = list(arrays.array_id)
    tag_of = dict(zip(arrays.array_id, arrays.tag))
    for i, j in itertools.combinations(ids, 2):
        if tag_of[i] == tag_of[j] or i not in pos or j not in pos:
            continue
        sh = set(pos[i]) & set(pos[j])
        if len(sh) < 2:
            continue
        conc, ori = concordance(pos[i], pos[j])
        pairs.append(dict(array_a=i, array_b=j, tag_a=tag_of[i], tag_b=tag_of[j], n_shared_anchors=len(sh),
                          order_concordance=conc, orientation=ori, shared_orthogroups=";".join(sorted(sh))))
    pairs = pd.DataFrame(pairs, columns=["array_a", "array_b", "tag_a", "tag_b", "n_shared_anchors",
                                         "order_concordance", "orientation", "shared_orthogroups"])

    # projections
    og_pos = {}
    for t in PROJ_TARGETS:
        gg = genes[t][genes[t].is_anchor]
        og_pos[t] = collections.defaultdict(list)
        for r in gg.itertuples():
            og_pos[t][r.og].append((r.gene_id, r.contig, int(r.start), int(r.end)))
    arr_by_tag = {t: d for t, d in arrays.groupby("tag")}
    proj = []
    for ar in arrays.itertuples():
        if ar.array_id not in aset:
            continue
        an = aset[ar.array_id]
        for t in PROJ_TARGETS:
            if t == ar.tag:
                continue
            hits = [(gp, s, rk, o, dq) for o, s, rk, dq in zip(an.orthogroup, an.side, an["rank"], an.distance_to_array)
                    for gp in og_pos[t].get(o, [])]
            base = dict(array_id=ar.array_id, tag=ar.tag, target=t, n_anchors_query=len(an),
                        n_anchors_found=len({h[3] for h in hits}))
            if not hits:
                proj.append(dict(base, status="not_found")); continue
            # largest same-contig cluster
            best = None
            for c in sorted(set(h[0][1] for h in hits)):   # sorted: deterministic tie-break
                hh = sorted([h for h in hits if h[0][1] == c], key=lambda h: h[0][2])
                cur = [hh[0]]
                for h in hh[1:]:
                    if h[0][2] - cur[-1][0][3] > CLUSTER_GAP:
                        if best is None or len(cur) > len(best): best = cur
                        cur = [h]
                    else:
                        cur.append(h)
                if best is None or len(cur) > len(best): best = cur
            nl = len({h[3] for h in best if h[1] == "left"}); nr = len({h[3] for h in best if h[1] == "right"})
            ni = len({h[3] for h in best if h[1] == "inside"}); ncl = len({h[3] for h in best})
            c = best[0][0][1]
            if nl and nr:
                il = min((h for h in best if h[1] == "left"), key=lambda h: h[2])[0]
                ir = min((h for h in best if h[1] == "right"), key=lambda h: h[2])[0]
                s_, e_ = min(il[3], ir[3]), max(il[2], ir[2])
                st = "bracketed"
            else:
                # one side only: direction from the two innermost anchors of that side (array lies beyond the
                # innermost one, away from the second); predicted interval = innermost anchor + its query
                # distance + array length (+/- 25 kb).  With a single anchor: anchor +/- 100 kb.
                sd = sorted({h[2]: h for h in best if h[1] in ("left", "right")}.values(), key=lambda h: h[2])
                if len(sd) >= 2:
                    p1 = (sd[0][0][2] + sd[0][0][3]) / 2; p2 = (sd[1][0][2] + sd[1][0][3]) / 2
                    dr = 1 if p1 > p2 else -1
                    c0 = p1 + dr * (sd[0][4] + (ar.end - ar.start) / 2)
                    hw = (ar.end - ar.start) / 2 + 25_000
                    s_, e_ = int(c0 - hw), int(c0 + hw)
                    st = "one_sided"
                else:
                    s_, e_ = min(h[0][2] for h in best) - 100_000, max(h[0][3] for h in best) + 100_000
                    st = "one_sided_single_anchor"
            clen = L.fai(t)[c]
            if st == "one_sided" and (e_ < 1 or s_ > clen):
                st = "one_sided_beyond_contig_end"   # predicted position lies off this target contig
            s_, e_ = max(1, min(s_, clen)), max(1, min(e_, clen))
            if ncl < a.k:
                st = st + "_below_k"
            tarr = arr_by_tag.get(t)
            ov = [] if tarr is None else list(tarr[(tarr.contig == c) & (tarr.start <= e_ + a.gap) & (tarr.end >= s_ - a.gap)].array_id)
            proj.append(dict(base, status=st, contig=c, interval_start=s_, interval_end=e_,
                             interval_len=e_ - s_ + 1, n_cluster=ncl, n_left=nl, n_right=nr, n_inside=ni,
                             contig_len=L.fai(t)[c] if t in L.ASM else "NA", target_arrays=";".join(ov) or "none"))
    proj = pd.DataFrame(proj)
    proj.to_csv(L.SYN / "projections.tsv", sep="\t", index=False, na_rep="NA")

    # T. solium: isolate orthogroups + contig alignment
    extra = []
    og = pd.read_csv(L.AF / "variation/orthogroups.tsv", sep="\t")
    for o, d in og.groupby("orthogroup"):
        aa = sorted(set(loc2arr[x] for x in d.locus if x in loc2arr))
        for i, j in itertools.combinations(aa, 2):
            if tag_of[i] != tag_of[j]:
                extra.append(dict(array_a=i, array_b=j, evidence="tsol_isolate_orthogroup", detail=o))
    dna = dna_placements(arrays, loci_all, a)
    dna.to_csv(L.SYN / "dna_alignment_placements.tsv", sep="\t", index=False)
    ts_arr = arrays[arrays.tag == "tsag"]
    for r in dna[dna.target == "tsag"].itertuples():
        near = ts_arr[(ts_arr.contig == r.contig) & (ts_arr.start <= r.end + a.gap) & (ts_arr.end >= r.start - a.gap)]
        for b in near.itertuples():
            extra.append(dict(array_a=r.array_id, array_b=b.array_id, evidence="dna_alignment_tsag",
                              detail=f"{r.contig}:{r.start}-{r.end}:{r.matched_bp}bp"))
    extra = pd.DataFrame(extra).drop_duplicates(["array_a", "array_b", "evidence"]) if extra else \
        pd.DataFrame(columns=["array_a", "array_b", "evidence", "detail"])

    # ---- synteny groups in a T. multiceps reference frame --------------------------------------------
    # Every array is placed on T. multiceps (chromosome-level) coordinates: tmul arrays by their own position;
    # other arrays by their projection into tmul (status bracketed or one_sided, >= k anchors in the cluster,
    # interval <= MAX_INTERVAL); otherwise by DNA alignment of the masked array region to tmul.  Arrays still
    # without a placement inherit one through (in this order) a T. solium isolate orthogroup, shared anchors >= k
    # with a placed array, or DNA alignment of a T. solium region to a placed T. saginata array.
    # Groups = overlapping placed intervals on one tmul contig (single linkage, tolerance --gap).
    pairs.to_csv(L.SYN / "array_pairs.tsv", sep="\t", index=False, na_rep="NA")
    REF = "tmul"; MAX_INTERVAL = 1_500_000
    BLOCK_EDGE = 1_000_000   # evidence_strength 'block_edge_only' when every array's nearest anchor is farther
    place = {}
    for ar in arrays[arrays.tag == REF].itertuples():
        place[ar.array_id] = (ar.contig, ar.start, ar.end, "self", "NA")
    pr = proj[(proj.target == REF) & proj.status.isin(["bracketed", "one_sided"]) & (proj.n_cluster >= a.k)]
    # cross-validation of anchor projection vs DNA alignment (arrays with both)
    cv = pr.merge(dna[dna.target == REF], on="array_id", suffixes=("_anc", "_dna"))
    if len(cv):
        cv["same_contig"] = cv.contig_anc == cv.contig_dna
        cv["center_distance_bp"] = ((cv.interval_start + cv.interval_end) / 2 - (cv.start + cv.end) / 2).abs().where(cv.same_contig)
        cv.to_csv(L.SYN / "placement_crossvalidation.tsv", sep="\t", index=False, na_rep="NA")
        print("anchor vs DNA placement: n", len(cv), "same contig", int(cv.same_contig.sum()),
              "center within 250 kb", int((cv.center_distance_bp <= 250_000).sum()))
    for r in pr.itertuples():
        if r.interval_len <= MAX_INTERVAL:
            place[r.array_id] = (r.contig, int(r.interval_start), int(r.interval_end), f"projection_{r.status}",
                                 f"{int(r.n_cluster)}anchors(L{int(r.n_left)}/R{int(r.n_right)}/I{int(r.n_inside)})")
    # DNA-alignment placements are NOT used (diagnostic only): anchor projection and DNA alignment agreed on the
    # tmul chromosome for only 4/22 arrays with both; taeniid intergenic DNA is too divergent for minimap2 asm20 and
    # the masked array regions align to repeats/paralogous family regions (see docs).
    for r in dna[dna.target == REF].iloc[0:0].itertuples():
        if r.array_id not in place:
            place[r.array_id] = (r.contig, r.start, r.end, "dna_alignment_tmul",
                                 f"{r.flank_status}:{r.matched_bp}bp_matched/{r.n_blocks}blocks")
    inh = []
    for r in extra[extra.evidence == "tsol_isolate_orthogroup"].itertuples():
        inh.append((r.array_a, r.array_b, "via_tsol_isolate_orthogroup", r.detail))
    for r in pairs[pairs.n_shared_anchors >= a.k].itertuples():
        inh.append((r.array_a, r.array_b, "via_shared_anchors", f"{r.n_shared_anchors}shared"))
    # (dna_alignment_tsag links are likewise reported in array_edges/dna_alignment_placements.tsv but not used)
    for _ in range(4):
        changed = False
        for x, y, ev, det in inh:
            for s_, t_ in [(x, y), (y, x)]:
                if s_ not in place and t_ in place:
                    c, st, en, how, _d = place[t_]
                    place[s_] = (c, st, en, ev, f"{t_}:{det}"); changed = True
        if not changed:
            break
    arrays["ref_contig"] = arrays.array_id.map(lambda x: place[x][0] if x in place else "NA")
    arrays["ref_start"] = arrays.array_id.map(lambda x: place[x][1] if x in place else "NA")
    arrays["ref_end"] = arrays.array_id.map(lambda x: place[x][2] if x in place else "NA")
    arrays["placement"] = arrays.array_id.map(lambda x: place[x][3] if x in place else "unplaced")
    arrays["placement_detail"] = arrays.array_id.map(lambda x: place[x][4] if x in place else "NA")
    pl = arrays[arrays.placement != "unplaced"].copy()
    pl["ref_start"] = pl.ref_start.astype(int); pl["ref_end"] = pl.ref_end.astype(int)
    sg_of, sg_iv = {}, {}
    n = 0
    for c, d in sorted(pl.groupby("ref_contig"), key=lambda x: (len(x[0]), x[0])):
        d = d.sort_values("ref_start"); cur, cend = [], None
        for r in d.itertuples():
            if cur and r.ref_start > cend + a.gap:
                n += 1; sg_iv[f"SG{n:03d}"] = (c, min(pl.loc[cur].ref_start), cend)
                for x in pl.loc[cur].array_id: sg_of[x] = f"SG{n:03d}"
                cur, cend = [], None
            cur.append(r.Index); cend = r.ref_end if cend is None else max(cend, r.ref_end)
        if cur:
            n += 1; sg_iv[f"SG{n:03d}"] = (c, min(pl.loc[cur].ref_start), cend)
            for x in pl.loc[cur].array_id: sg_of[x] = f"SG{n:03d}"
    # unplaced arrays: union-find among themselves on shared anchors >= k, otherwise singletons
    uf = UF()
    unpl = set(arrays.array_id) - set(sg_of)
    for r in pairs[pairs.n_shared_anchors >= a.k].itertuples():
        if r.array_a in unpl and r.array_b in unpl:
            uf.u(r.array_a, r.array_b)
    comp = collections.defaultdict(list)
    for x in sorted(unpl):
        comp[uf.f(x)].append(x)
    for k_, v in enumerate(sorted(comp.values(), key=lambda v: (-len(v), v[0])), 1):
        for x in v:
            sg_of[x] = f"U{k_:03d}"
    arrays["synteny_group"] = arrays.array_id.map(sg_of)
    tl_types = arrays.groupby("synteny_group")[[f"n_{t}" for t in L.TYPE_ORDER]].sum()
    lab = {sg: "+".join(t for t in L.TYPE_ORDER if tl_types.loc[sg, f"n_{t}"] > 0) for sg in tl_types.index}
    arrays["synteny_group_types"] = arrays.synteny_group.map(lab)
    arrays["synteny_group_ref_interval"] = arrays.synteny_group.map(
        lambda g: f"{REF}:{sg_iv[g][0]}:{sg_iv[g][1]}-{sg_iv[g][2]}" if g in sg_iv else "NA")
    arrays.to_csv(L.RES / "synteny_arrays.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame([dict(synteny_group=k, ref_tag=REF, ref_contig=v[0], ref_start=v[1], ref_end=v[2]) for k, v in sg_iv.items()]
                 ).to_csv(L.SYN / "synteny_group_intervals.tsv", sep="\t", index=False)

    # group x species table
    grows = []
    sh_lookup = {}
    for r in pairs.itertuples():
        sh_lookup[(r.array_a, r.array_b)] = sh_lookup[(r.array_b, r.array_a)] = (r.n_shared_anchors, r.order_concordance, r.orientation)
    for sg, d in arrays.groupby("synteny_group"):
        ref_ids = list(d[d.tag == REF].array_id)
        others = set(d.array_id)
        for t, dt in d.groupby("tag"):
            best, conc, ori, partner = 0, "NA", "NA", "NA"
            for x in dt.array_id:
                for y in (ref_ids if t != REF else sorted(others - set(dt.array_id))):
                    v = sh_lookup.get((x, y))
                    if v and v[0] > best:
                        best, conc, ori, partner = v[0], v[1], v[2], y
            hows = sorted(set(dt.placement))
            # anchor desert: the innermost anchor of every array of this assembly lies > BLOCK_EDGE bp away on every
            # side that has anchors -> the shared anchors only flank an anchor-free block containing the arrays
            inner = [int(anchors[(anchors.array_id == x) & (anchors.side == sd) & (anchors["rank"] == 1)].distance_to_array.iloc[0])
                     for x in dt.array_id for sd in ("left", "right")
                     if len(anchors[(anchors.array_id == x) & (anchors.side == sd) & (anchors["rank"] == 1)])]
            in_arr = int(anchors[anchors.array_id.isin(dt.array_id) & (anchors.side == "inside")].shape[0])
            min_inner = min(inner) if inner else "NA"
            desert = bool(inner) and in_arr == 0 and min(inner) > BLOCK_EDGE
            strength = ("reference" if t == REF else
                        "block_edge_only" if desert else
                        "strong" if best >= 5 else "moderate" if best >= a.k else
                        "projection_only" if any(h.startswith("projection") for h in hows) else
                        "inherited" if any(h.startswith("via_") for h in hows) else
                        "weak" if best == 2 else "unplaced")
            grows.append(dict(synteny_group=sg, group_types=lab[sg],
                              ref_interval=f"{REF}:{sg_iv[sg][0]}:{sg_iv[sg][1]}-{sg_iv[sg][2]}" if sg in sg_iv else "NA",
                              n_assemblies_in_group=d.tag.nunique(), tag=t, species=L.ASM[t][0],
                              array_ids=";".join(dt.array_id), n_arrays=len(dt), n_loci=int(dt.n_loci.sum()),
                              types=";".join(f"{x}:{int(dt[f'n_{x}'].sum())}" for x in L.TYPE_ORDER if dt[f"n_{x}"].sum() > 0),
                              placement=";".join(hows),
                              max_shared_anchors_with_ref_array=int(best), best_ref_partner=partner,
                              order_concordance=conc, orientation=ori, evidence_strength=strength,
                              min_distance_array_to_nearest_anchor_bp=min_inner,
                              n_anchors_total=int(dt.n_anchors.sum()),
                              span=";".join(f"{r.contig}:{r.start}-{r.end}" for r in dt.itertuples())))
    groups_df = pd.DataFrame(grows)
    gsum = {}
    for sg, d in arrays.groupby("synteny_group"):
        oaf = d[(d.n_class_OAF + d.n_class_OAF_oncA_mixed) > 0].tag.map(GENUS)
        onc = d[(d.n_class_oncA_like + d.n_class_OAF_oncA_mixed) > 0].tag.map(GENUS)
        gsum[sg] = (";".join(sorted(set(oaf))) or "none", ";".join(sorted(set(onc))) or "none")
    groups_df["genera_with_OAF"] = groups_df.synteny_group.map(lambda g: gsum[g][0])
    groups_df["genera_with_oncA_like"] = groups_df.synteny_group.map(lambda g: gsum[g][1])
    groups_df.to_csv(L.RES / "synteny_groups.tsv", sep="\t", index=False, na_rep="NA")
    sgx = {g: v for g, v in gsum.items() if g.startswith("SG")}
    no = sum(1 for v in sgx.values() if len(v[0].split(";")) >= 2 and v[0] != "none")
    na_ = sum(1 for v in sgx.values() if len(v[1].split(";")) >= 2 and v[1] != "none")
    nb = sum(1 for v in sgx.values() if len(v[0].split(";")) >= 2 and v[0] != "none" and len(v[1].split(";")) >= 2 and v[1] != "none")
    print(f"placed groups {len(sgx)}: OAF in >=2 genera {no}; oncA-like in >=2 genera {na_}; both {nb}")

    # named type positions
    trow = []
    lx = loci[loci.array_id != "NA"].copy(); lx["synteny_group"] = lx.array_id.map(sg_of)
    defs = [(t, lx.named_type == t) for t in ["18K", "16K", "45W", "Tso31", "EG95", "oncB", "oncA_like", "noFnIII"]]
    defs.append(("OAF_oncA_mixed", lx["class"] == "OAF_oncA_mixed"))
    for c in ["18K", "16K", "45W_Tso31", "45W_Tso31_d1", "45W_Tso31_d2", "EG95_type_r0", "EG95_sensu_stricto", "oncB", "Tsol_only_partial"]:
        defs.append((f"r0clade:{c}", lx.r0_tree_clade.str.split(",").apply(lambda v, c=c: c in v)))
    for name, mask in defs:
        for t in L.TAENIID:
            d = lx[mask & (lx.tag == t)]
            if not len(d):
                trow.append(dict(named_type=name, tag=t, species=L.ASM[t][0], n_loci=0, synteny_groups="none",
                                 placements="NA", arrays="none", loci="NA")); continue
            sgs = d.groupby("synteny_group").locus.count()
            plc = arrays.set_index("array_id").loc[sorted(set(d.array_id)), "placement"]
            trow.append(dict(named_type=name, tag=t, species=L.ASM[t][0], n_loci=len(d),
                             synteny_groups=";".join(f"{k}:{v}" for k, v in sgs.items()),
                             placements=";".join(f"{k}:{v}" for k, v in plc.items()),
                             arrays=";".join(sorted(set(d.array_id))), loci=";".join(d.locus)))
    pd.DataFrame(trow).to_csv(L.RES / "synteny_type_positions.tsv", sep="\t", index=False, na_rep="NA")
    neighbourhoods(arrays, loci, genes, fam, g2o)
    print("placed arrays", (arrays.placement != "unplaced").sum(), "of", len(arrays))
    print(arrays.groupby(["tag", "placement"]).size().unstack(fill_value=0).to_string())
    print(groups_df[groups_df.n_assemblies_in_group > 1].groupby(["synteny_group", "group_types"]).tag.apply(",".join).to_string())


def dna_placements(arrays, loci_all, a, pad=100_000):
    """Annotation-free placement: the array region +/- pad (all all_loci loci of every class masked to N) of every
    T. solium, T. saginata and T. asiatica array is aligned with minimap2 -x asm20 to T. multiceps (all), and the
    T. solium regions also to T. saginata.  Alignments with MAPQ >= 5 and >= 500 bp; target contig = most matched
    bases; blocks within 300 kb of the best block are clustered; placement interval = cluster span; kept if
    >= 2,000 matched bases and span <= 1.5 Mb."""
    W = L.SYN / "dna_alignment"; W.mkdir(parents=True, exist_ok=True)
    rows = []
    for target, qtags in [("tmul", L.TSOL + ["tsag", "tasi"]), ("tsag", L.TSOL)]:
        q = W / f"queries_vs_{target}.fa"
        out = W / f"regions_vs_{target}.paf"
        if not out.exists():
            with open(q, "w") as f:
                for tag in qtags:
                    d = arrays[arrays.tag == tag]
                    cl = L.fai(tag)
                    reg = [(r.contig, max(1, r.start - pad), min(cl[r.contig], r.end + pad)) for r in d.itertuples()]
                    tmp = W / "tmp.fa"; L.faidx(tag, reg, tmp)
                    seqs = list(L.fasta(tmp).values()); tmp.unlink()
                    for r, (c, s0, e0), sq in zip(d.itertuples(), reg, seqs):
                        sq = list(sq)
                        for lo in loci_all[(loci_all.tag == tag) & (loci_all.contig == c) & (loci_all.end >= s0) &
                                           (loci_all.start <= e0)].itertuples():
                            a0, b0 = max(lo.start, s0) - s0, min(lo.end, e0) - s0 + 1
                            sq[a0:b0] = "N" * (b0 - a0)
                        f.write(f">{r.array_id}\n{''.join(sq)}\n")
            L.sh(f"nice -n 10 {MINIMAP2} -x asm20 -t {a.threads} --secondary=no {L.ASM[target][1]} {q} > {out} "
                 f"2> {W}/minimap2_{target}.log")
            q.unlink()
        p = pd.read_csv(out, sep="\t", header=None, usecols=range(12),
                        names=["q", "ql", "qs", "qe", "st", "t", "tl", "ts", "te", "nm", "al", "mq"])
        p = p[(p.mq >= 5) & (p.al >= 500)]
        qa = {}
        for tag in qtags:
            cl = L.fai(tag)
            for r in arrays[arrays.tag == tag].itertuples():
                s0 = max(1, r.start - pad)
                qa[r.array_id] = (r.start - s0, r.end - s0 + 1)
        for qn, d in p.groupby("q"):
            bt = d.groupby("t").nm.sum().sort_values(ascending=False)
            dd = d[d.t == bt.index[0]]
            m = int(dd.nm.sum())
            if m < 2000:
                continue
            a0, a1 = qa[qn]
            lb = dd[dd.qe <= a0 + 1000]; rb = dd[dd.qs >= a1 - 1000]
            lb = lb.loc[lb.qe.idxmax()] if len(lb) else None
            rb = rb.loc[rb.qs.idxmin()] if len(rb) else None
            tmap = lambda b, x: (b.ts + (x - b.qs)) if b.st == "+" else (b.te - (x - b.qs))
            alen = a1 - a0
            if lb is not None and rb is not None and lb.st == rb.st and abs(tmap(lb, lb.qe) - tmap(rb, rb.qs)) <= 1_500_000:
                x, y = tmap(lb, lb.qe), tmap(rb, rb.qs); s_, e_ = int(min(x, y)), int(max(x, y)); how = "bracketed"
            elif lb is not None:
                x = tmap(lb, lb.qe); s_, e_ = (int(x), int(x + alen)) if lb.st == "+" else (int(x - alen), int(x)); how = "left_flank_only"
            elif rb is not None:
                x = tmap(rb, rb.qs); s_, e_ = (int(x - alen), int(x)) if rb.st == "+" else (int(x), int(x + alen)); how = "right_flank_only"
            else:
                continue
            rows.append(dict(array_id=qn, target=target, contig=bt.index[0], start=max(1, s_), end=max(1, e_) + 1,
                             flank_status=how, matched_bp=m, n_blocks=len(dd), query_len=int(dd.ql.iloc[0]),
                             second_contig_matched_bp=int(bt.iloc[1]) if len(bt) > 1 else 0))
    return pd.DataFrame(rows)


def neighbourhoods(arrays, loci, genes, fam, g2o, win=150_000):
    """Targeted micro-synteny for arrays carrying a named type (18K, 16K, 45W, Tso31, EG95, oncB) or a round-0
    tree-clade locus: ALL non-family annotated genes within +/- win of the array (any orthogroup copy number) and,
    for every pair of such arrays in different assemblies, the orthogroups they share with the copy numbers of the
    shared orthogroups (multi-copy shared orthogroups are weak evidence).  Output: data/antigen_family/synteny/
    named_array_neighbourhoods.tsv, named_array_neighbour_pairs.tsv."""
    gc = pd.read_csv(L.OF_DIR / "Orthogroups/Orthogroups.GeneCount.tsv", sep="\t", index_col=0)[L.OF_SPECIES]
    mx = gc.max(axis=1).to_dict()
    named = arrays[(arrays[[f"n_{t}" for t in ["18K", "16K", "45W", "Tso31", "EG95", "oncB"]]].sum(axis=1) > 0) |
                   (arrays.r0_tree_clades != "NA")]
    rows, sets = [], {}
    for ar in named.itertuples():
        if ar.tag not in genes:
            continue
        g = genes[ar.tag]
        g = g[(g.contig == ar.contig) & (g.end >= ar.start - win) & (g.start <= ar.end + win) & ~g.gene_id.isin(fam[ar.tag])]
        sets[ar.array_id] = set(g.og.dropna())
        for r in g.itertuples():
            rows.append(dict(array_id=ar.array_id, tag=ar.tag, array_types=ar.member_types, gene=r.gene_id,
                             orthogroup=r.og if isinstance(r.og, str) else "NA",
                             og_max_copies_9sp=int(mx.get(r.og, 0)) if isinstance(r.og, str) else "NA",
                             contig=r.contig, start=r.start, end=r.end,
                             offset=(r.start - ar.end) if r.start > ar.end else (r.end - ar.start) if r.end < ar.start else 0))
    pd.DataFrame(rows).to_csv(L.SYN / "named_array_neighbourhoods.tsv", sep="\t", index=False, na_rep="NA")
    pr = []
    ids = sorted(sets)
    tag = dict(zip(arrays.array_id, arrays.tag)); ty = dict(zip(arrays.array_id, arrays.member_types))
    r0 = dict(zip(arrays.array_id, arrays.r0_tree_clades))
    for i, j in itertools.combinations(ids, 2):
        if tag[i] == tag[j]:
            continue
        sh = sets[i] & sets[j]
        if not sh:
            continue
        pr.append(dict(array_a=i, array_b=j, types_a=";".join(sorted(set(ty[i].split(";")))),
                       types_b=";".join(sorted(set(ty[j].split(";")))), r0_a=r0[i], r0_b=r0[j], n_shared_og=len(sh),
                       n_shared_og_lowcopy=sum(1 for o in sh if mx.get(o, 99) <= 2),
                       shared=";".join(f"{o}(max{int(mx.get(o, 0))})" for o in sorted(sh))))
    pd.DataFrame(pr).to_csv(L.SYN / "named_array_neighbour_pairs.tsv", sep="\t", index=False)


def _custom_loci(path):
    """A user-supplied locus/unit table (e.g. the final round-1 unit set): needs locus, tag, contig, start, end,
    strand, class; named_type optional (derived as in loci_table otherwise)."""
    d = pd.read_csv(path, sep="\t", dtype={"contig": str})
    if "named_type" not in d.columns:
        base = L.loci_table().set_index("locus")
        d["named_type"] = d.locus.map(base.named_type).fillna(d["class"])
    for c in ["subfamily_fl", "completeness", "existing_model"]:
        if c not in d.columns:
            d[c] = "NA"
    return d


if __name__ == "__main__":
    main()
