#!/usr/bin/env python3
"""Brief B, step 21 (rebuilt in fix-back B for the revised family definition of 12 Dec, 02:30): one
coordinate-keyed locus list (union of all OAF / oncA-like sources on WBPS19) and every exon / intron of every gene
model that will be tested at those loci.

Sources (read-only membership files; every path is a command-line option, so a later revision is one re-run; md5
and rows used are written to inputs_used.tsv). The `sources` column of loci.tsv names each source explicitly:
  family_loci                   --family-loci results/antigen_family/family_loci.tsv, assembly_tag == tsol_wbps
                                (71 loci; family_class_r1, in_final_OAF_set, in_final_oncA_like_set carried).
                                Model: `curated:<locus>` = column `exons`, asserted identical to tsol_curated.gff3;
                                the `O` loci (source orf_only) are ORF fragments without a gene model whose `exons`
                                field lists overlapping alternative ORF hits -> `ORF:<locus>` = union of the hits,
                                no introns (coverage / EST overlap only).
  family_loci_r1_additions      --additions results/antigen_family/family_loci_r1_additions.tsv, tag == tsol_wbps
                                (22 loci; column family_class carried as r1_additions_family_class). Model:
                                `locus_model:<locus>` = column `exons`, tested like a gene model. The 3 orf_only
                                additions have overlapping alternative ORF hits in `exons`, exactly like the O loci
                                above, so they enter as `ORF:<locus>` (union of hits, no introns).
  family_union_genes            frozen gene membership (config/frozen/family_membership.tsv through
                                workflow/lib/family_membership.py, S3-04; = module-10 family_union_genes.tsv, all
                                classes), tag == tsol_wbps (60 WBPS genes; family_class carried). Coordinates from the
                                WBPS19 GFF3.
  prerevision_v1_locus          --prerevision results/expression/splice_evidence/loci_v1.tsv = the locus list of
  prerevision_v1_WBPS_OAF_gene  the first run (built before the revision from family_loci.tsv, the 34 WBPS OAF genes
  prerevision_v1_WBPS_oncA_like_gene   of proteome_family_members.tsv and the 18 oncA-like genes of
                                proteome_oncA_like.tsv; frozen copy). Every v1 locus interval and every v1 gene is
                                kept; a locus supported only by these is flagged prerevision_only.
Coordinates and exons of WBPS genes: data/rnaseq/ref/...WBPS19.annotations.gff3.gz, exon features of every mRNA and
every nontranslating_CDS transcript (column model_biotype; WBPS19 T. solium models are CDS-only, exon == CDS).
Loci = source intervals merged by any coordinate overlap on the same contig (strand ignored for merging; member
strands listed). Tested models per locus = the curated / locus / ORF models of the family loci and additions inside it
plus EVERY WBPS transcript whose gene span overlaps the merged locus span (any strand, any biotype), whether or not it
is a family member. window = min/max over locus span and all tested models.
locus_key (contig:start-end of the merged span) is the stable key; locus_id (SE###) is a run-local row label.
locus_id_map_v1_v2.tsv relates every v1 locus to the current loci (by overlap) and vice versa.

Coordinates: 1-based inclusive. Intron start/end = first/last intronic base (as in
results/antigen_family/rnaseq_intron_support.tsv).
Outputs (results/expression/splice_evidence/):
  loci.tsv, model_exons.tsv, model_introns.tsv, locus_id_map_v1_v2.tsv, inputs_used.tsv,
  wbps_introns_genomewide.tsv.gz (all introns of all WBPS19 transcripts, protein_coding and nontranslating_CDS)
Usage: python3 -I 21_loci_models.py [REPO_ROOT] [--family-loci F] [--additions F]
                                    [--prerevision F] [--curated-gff F]
"""
import argparse, collections, gzip, hashlib, io, re
from pathlib import Path
import pandas as pd
import pysam

RC = str.maketrans("ACGTacgtN", "TGCAtgcaN")
OAF_CLASSES = {"OAF_member", "OAF_oncA_mixed"}
ONCA_CLASSES = {"oncA_like", "OAF_oncA_mixed"}


def args():
    here = Path(__file__).resolve().parents[2]
    ap = argparse.ArgumentParser()
    ap.add_argument("root", nargs="?", default=str(here))
    ap.add_argument("--family-loci", default="results/antigen_family/family_loci.tsv")
    ap.add_argument("--additions", default="results/antigen_family/family_loci_r1_additions.tsv")
    ap.add_argument("--prerevision", default="results/expression/splice_evidence/loci_v1.tsv")
    ap.add_argument("--curated-gff", default="results/antigen_family/tsol_curated.gff3")
    a = ap.parse_args()
    a.root = Path(a.root).resolve()
    for k in ("family_loci", "additions", "prerevision", "curated_gff"):
        p = Path(getattr(a, k)); setattr(a, k, p if p.is_absolute() else a.root / p)
    return a


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def wbps_models(gff):
    """transcript -> dict(gene, contig, strand, biotype, exons[sorted]); gene -> (contig, start, end, strand, desc, biotype).
    Transcripts = mRNA and nontranslating_CDS features (the 111 nontranslating_CDS genes of WBPS19 have one each)."""
    tx, genes = {}, {}
    with gzip.open(gff, "rt") as f:
        for l in f:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
            if x[2] == "gene":
                g = a["ID"].replace("gene:", "")
                genes[g] = (x[0], int(x[3]), int(x[4]), x[6], a.get("description", ""), a.get("biotype", ""))
            elif x[2] in ("mRNA", "nontranslating_CDS"):
                t = a["ID"].replace("transcript:", "")
                tx[t] = dict(gene=a["Parent"].replace("gene:", ""), contig=x[0], strand=x[6], exons=[],
                             biotype="protein_coding" if x[2] == "mRNA" else "nontranslating_CDS")
            elif x[2] == "exon":
                for p in a["Parent"].split(","):
                    p = p.replace("transcript:", "")
                    if p in tx:
                        tx[p]["exons"].append((int(x[3]), int(x[4])))
    for t in tx.values():
        t["exons"].sort()
    return tx, genes


def introns_of(exons):
    return [(exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1)
            if exons[i + 1][0] - exons[i][1] > 1]


def merge_iv(ex):
    mg = []
    for a, b in sorted(ex):
        if mg and a <= mg[-1][1] + 1:
            mg[-1] = (mg[-1][0], max(mg[-1][1], b))
        else:
            mg.append((a, b))
    return mg


def dinuc(fa, contig, s, e):
    """genome-forward donor..acceptor dinucleotides of intron [s,e] (1-based) and strand-aware motif."""
    d = fa.fetch(contig, s - 1, s + 1).upper(); a = fa.fetch(contig, e - 2, e).upper()
    return f"{d}-{a}", f"{a.translate(RC)[::-1]}-{d.translate(RC)[::-1]}"


def jl(xs):
    return ",".join(sorted(set(xs)))


def main():
    A = args(); ROOT = A.root
    OUT = ROOT / "results/expression/splice_evidence"; OUT.mkdir(parents=True, exist_ok=True)
    GFF = ROOT / "data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
    FA = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"   # verified identical to WBPS19 genomic.fa.gz
    fa = pysam.FastaFile(str(FA))
    tx, genes = wbps_models(GFF)

    # genome-wide WBPS intron table (all transcripts incl. nontranslating_CDS; column biotype)
    rows = []
    for t, m in sorted(tx.items()):
        ints = introns_of(m["exons"]); n = len(ints)
        for k, (s, e) in enumerate(ints):
            fwd, rev = dinuc(fa, m["contig"], s, e)
            rows.append(dict(contig=m["contig"], intron_start=s, intron_end=e, strand=m["strand"], gene=m["gene"],
                             transcript=t, intron_index_genomic=k + 1,
                             intron_index_5p=(k + 1) if m["strand"] == "+" else (n - k), n_introns=n,
                             length=e - s + 1, dinuc=fwd if m["strand"] != "-" else rev, biotype=m["biotype"]))
    gw = pd.DataFrame(rows).sort_values(["contig", "intron_start", "intron_end", "transcript"])
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        gz.write(gw.to_csv(sep="\t", index=False).encode())
    (OUT / "wbps_introns_genomewide.tsv.gz").write_bytes(buf.getvalue())

    # --- membership inputs
    fl = pd.read_csv(A.family_loci, sep="\t"); fl = fl[fl.assembly_tag == "tsol_wbps"].set_index("locus", drop=False)
    ad = pd.read_csv(A.additions, sep="\t"); ad = ad[ad.tag == "tsol_wbps"].set_index("locus", drop=False)
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "lib"))
    import family_membership as fmem   # frozen family membership (S3-04)
    ug = fmem.load("tsol_wbps").set_index("gene_id", drop=False)
    ug_prov = fmem.provenance()
    v1 = pd.read_csv(A.prerevision, sep="\t")
    split = lambda s: [x for x in str(s).split(",") if x and x != "nan"]
    v1_oaf = sorted({g for s in v1.wbps_oaf_genes for g in split(s)})
    v1_onc = sorted({g for s in v1.wbps_oncA_like_genes for g in split(s)})
    assert not set(fl.locus) & set(ad.locus), "a locus id is in both family_loci and the additions"
    pd.DataFrame([
        dict(role="family_loci", path=str(A.family_loci.relative_to(ROOT)), md5=md5(A.family_loci), rows_used=len(fl),
             filter="assembly_tag == tsol_wbps"),
        dict(role="family_loci_r1_additions", path=str(A.additions.relative_to(ROOT)), md5=md5(A.additions),
             rows_used=len(ad), filter="tag == tsol_wbps"),
        dict(role="family_union_genes", path=ug_prov["path"], md5=f"sha256:{ug_prov['sha256']} ({ug_prov['freeze_id']})",
             rows_used=len(ug), filter="tag == tsol_wbps (frozen membership, all classes)"),
        dict(role="prerevision_v1 (locus list of the first run; frozen)", path=str(A.prerevision.relative_to(ROOT)),
             md5=md5(A.prerevision), rows_used=len(v1),
             filter=f"all loci; {len(v1_oaf)} WBPS OAF genes, {len(v1_onc)} oncA-like genes"),
        dict(role="curated models", path=str(A.curated_gff.relative_to(ROOT)), md5=md5(A.curated_gff), rows_used="",
             filter="CDS of tsol_wbps_* transcripts"),
        dict(role="WBPS19 annotation", path=str(GFF.relative_to(ROOT)), md5=md5(GFF), rows_used=len(tx),
             filter="mRNA + nontranslating_CDS transcripts"),
    ]).to_csv(OUT / "inputs_used.tsv", sep="\t", index=False)

    src = []  # contig, start, end, strand, source, id
    for r in fl.itertuples():
        src.append((r.contig, int(r.start), int(r.end), r.strand, "family_loci", r.locus))
    for r in ad.itertuples():
        src.append((r.contig, int(r.start), int(r.end), r.strand, "family_loci_r1_additions", r.locus))
    for g in ug.gene_id:
        c, s, e, st, _, _ = genes[g]
        src.append((c, s, e, st, "family_union_genes", g))
    for r in v1.itertuples():
        src.append((r.contig, int(r.start), int(r.end), ".", "prerevision_v1_locus", r.locus_key))
    for lst, kind in ((v1_oaf, "prerevision_v1_WBPS_OAF_gene"), (v1_onc, "prerevision_v1_WBPS_oncA_like_gene")):
        for g in lst:
            c, s, e, st, _, _ = genes[g]
            src.append((c, s, e, st, kind, g))
    # curated gff3 cross-check
    gffex = collections.defaultdict(list)
    for l in open(A.curated_gff):
        x = l.rstrip("\n").split("\t")
        if len(x) >= 9 and x[2] == "CDS" and "Parent=tsol_wbps_" in x[8]:
            lid = re.search(r"Parent=(tsol_wbps_\w+)\.t1", x[8]).group(1).replace("tsol_wbps_", "tsol_wbps:")
            gffex[lid].append((int(x[3]), int(x[4])))
    # --- merge by overlap
    src.sort()
    groups = []
    for s in src:
        if groups and groups[-1]["contig"] == s[0] and s[1] <= groups[-1]["end"]:
            g = groups[-1]; g["end"] = max(g["end"], s[2]); g["members"].append(s)
        else:
            groups.append(dict(contig=s[0], start=s[1], end=s[2], members=[s]))
    union_cls = ug.family_class.to_dict()
    loci, exrows, inrows = [], [], []
    for i, g in enumerate(groups):
        uid = f"SE{i + 1:03d}"
        mem = g["members"]
        ids = lambda kind: sorted({m[5] for m in mem if m[4] == kind})
        oaf, add, uni = ids("family_loci"), ids("family_loci_r1_additions"), ids("family_union_genes")
        pv_loc, pv_oaf, pv_onc = ids("prerevision_v1_locus"), ids("prerevision_v1_WBPS_OAF_gene"), ids("prerevision_v1_WBPS_oncA_like_gene")
        models = []  # (source_label, model_id, strand, exons, note, biotype)
        for lid, tab, kind in [(l, fl, "family_loci") for l in oaf] + [(l, ad, "r1_addition") for l in add]:
            r = tab.loc[lid]
            ex = sorted(tuple(map(int, x.split("-"))) for x in r.exons.split(","))
            if r.source == "orf_only":
                tier = r.model_tier if kind == "family_loci" else r.completeness
                models.append((f"ORF:{lid}", lid, r.strand, merge_iv(ex), f"orf_fragment_no_gene_model:{tier}", "orf_fragment"))
            elif kind == "family_loci":
                assert lid in gffex and sorted(gffex[lid]) == ex, lid
                models.append((f"curated:{lid}", lid, r.strand, ex, "curated_gff3", "curated"))
            else:
                assert merge_iv(ex) == ex, f"overlapping exons in locus model {lid}"
                models.append((f"locus_model:{lid}", lid, r.strand, ex, f"r1_addition_locus_model:{r.completeness}", "locus_model"))
        wb = sorted({t for t, m in tx.items() if m["contig"] == g["contig"]
                     and genes[m["gene"]][1] <= g["end"] and genes[m["gene"]][2] >= g["start"]})
        for t in wb:
            m = tx[t]
            note = ("family_member" if m["gene"] in union_cls else
                    "prerevision_member_only" if m["gene"] in set(v1_oaf) | set(v1_onc) else "overlapping_non_member")
            models.append((f"WBPS:{m['gene']}", t, m["strand"], m["exons"], note, m["biotype"]))
        ws = min([g["start"]] + [m[3][0][0] for m in models]); we = max([g["end"]] + [m[3][-1][1] for m in models])
        strands = sorted({m[3] for m in mem if m[3] in "+-"})
        cls_u = [union_cls[x] for x in uni]
        cls_r1 = [str(fl.loc[x, "family_class_r1"]) for x in oaf]
        cls_ad = [str(ad.loc[x, "family_class"]) for x in add]
        fin_oaf = [bool(fl.loc[x, "in_final_OAF_set"]) for x in oaf]
        fin_onc = [bool(fl.loc[x, "in_final_oncA_like_set"]) for x in oaf]
        cur_oaf = any(fin_oaf) or any(c in OAF_CLASSES for c in cls_u + cls_ad)
        cur_onc = any(fin_onc) or any(c in ONCA_CLASSES for c in cls_u + cls_ad)
        current = bool(oaf or add or uni)
        loci.append(dict(
            contig=g["contig"], start=g["start"], end=g["end"], locus_id=uid,
            locus_key=f"{g['contig']}:{g['start']}-{g['end']}", strands=",".join(strands),
            window_start=ws, window_end=we, sources=jl(m[4] for m in mem),
            oaf_loci=",".join(oaf), r1_addition_loci=",".join(add),
            wbps_oaf_genes=",".join(x for x in uni if union_cls[x] in OAF_CLASSES),
            wbps_oncA_like_genes=",".join(x for x in uni if union_cls[x] in ONCA_CLASSES),
            wbps_noFnIII_genes=",".join(x for x in uni if union_cls[x] == "family_associated_noFnIII"),
            union_genes_family_class=";".join(f"{x}:{union_cls[x]}" for x in uni),
            family_class_r1=",".join(cls_r1), in_final_OAF_set=(any(fin_oaf) if oaf else ""),
            in_final_oncA_like_set=(any(fin_onc) if oaf else ""), r1_additions_family_class=",".join(cls_ad),
            current_OAF_locus=cur_oaf, current_oncA_like_locus=cur_onc,
            current_family_classes=jl(cls_u + cls_ad + cls_r1),
            in_current_membership=current, prerevision_only=(not current),
            prerevision_v1_locus_keys=",".join(pv_loc), prerevision_wbps_oaf_genes=",".join(pv_oaf),
            prerevision_wbps_oncA_like_genes=",".join(pv_onc),
            prerevision_only_genes=",".join(x for x in pv_oaf + pv_onc if x not in union_cls),
            wbps_models_tested=jl(tx[t]["gene"] for t in wb),
            wbps_nontranslating_models=jl(tx[t]["gene"] for t in wb if tx[t]["biotype"] == "nontranslating_CDS"),
            family_loci_existing_model=";".join(str(fl.loc[l, "existing_model"]) for l in oaf),
            n_models=len(models)))
        # introns of models; set membership of identical introns computed per locus
        mint = {(m[0], m[1]): set(introns_of(m[3])) if not m[0].startswith("ORF:") else set() for m in models}
        sets_of = collections.defaultdict(set)
        for (lab, _), ints in mint.items():
            for iv in ints:
                sets_of[iv].add(lab.split(":")[0])
        for lab, mid, st, ex, note, bt in models:
            for k, (a, b) in enumerate(ex):
                exrows.append(dict(locus_id=uid, contig=g["contig"], model_source=lab, model_id=mid, model_strand=st,
                                   exon_index_genomic=k + 1, exon_start=a, exon_end=b, model_note=note, model_biotype=bt))
            ints = [] if lab.startswith("ORF:") else introns_of(ex); n = len(ints)
            for k, (a, b) in enumerate(ints):
                fwd, rev = dinuc(fa, g["contig"], a, b)
                inrows.append(dict(locus_id=uid, contig=g["contig"], intron_start=a, intron_end=b, model_strand=st,
                                   length=b - a + 1, model_source=lab, model_id=mid, model_note=note,
                                   intron_index_genomic=k + 1, intron_index_5p=(k + 1) if st == "+" else (n - k),
                                   n_introns_model=n, dinuc_fwd=fwd, dinuc_model_strand=fwd if st != "-" else rev,
                                   shared_wbps_curated={"WBPS", "curated"} <= sets_of[(a, b)],
                                   intron_in_sets="+".join(sorted(sets_of[(a, b)])), model_biotype=bt))
    L = pd.DataFrame(loci); L.to_csv(OUT / "loci.tsv", sep="\t", index=False)
    pd.DataFrame(exrows).to_csv(OUT / "model_exons.tsv", sep="\t", index=False)
    I = pd.DataFrame(inrows); I.to_csv(OUT / "model_introns.tsv", sep="\t", index=False)

    # --- v1 -> current map (by overlap of the merged spans on the same contig)
    mp = []
    for r in v1.itertuples():
        o = L[(L.contig == r.contig) & (L.start <= r.end) & (L.end >= r.start)]
        for q in o.itertuples():
            mp.append(dict(locus_id_v1=r.locus_id, locus_key_v1=r.locus_key, locus_id_v2=q.locus_id, locus_key_v2=q.locus_key,
                           same_interval=(r.locus_key == q.locus_key),
                           relation=("identical_interval" if r.locus_key == q.locus_key else
                                     "v2_contains_v1" if q.start <= r.start and q.end >= r.end else "partial_overlap"),
                           oaf_loci_v1=r.oaf_loci if isinstance(r.oaf_loci, str) else "", oaf_loci_v2=q.oaf_loci,
                           r1_addition_loci_v2=q.r1_addition_loci, prerevision_only_v2=q.prerevision_only))
        assert len(o) >= 1, r.locus_key
    seen = {m["locus_id_v2"] for m in mp}
    for q in L[~L.locus_id.isin(seen)].itertuples():
        mp.append(dict(locus_id_v1="", locus_key_v1="", locus_id_v2=q.locus_id, locus_key_v2=q.locus_key, same_interval=False,
                       relation="new_in_v2", oaf_loci_v1="", oaf_loci_v2=q.oaf_loci, r1_addition_loci_v2=q.r1_addition_loci,
                       prerevision_only_v2=q.prerevision_only))
    M = pd.DataFrame(mp); M.to_csv(OUT / "locus_id_map_v1_v2.tsv", sep="\t", index=False)
    print(f"sources: {len(src)} intervals ({dict(sorted(collections.Counter(s[4] for s in src).items()))})")
    print(f"merged loci: {len(L)}; models: {sum(L.n_models)}; introns: {len(I)} "
          f"({I.model_source.str.split(':').str[0].value_counts().to_dict()}); WBPS genome-wide introns: {len(gw)} "
          f"({gw.biotype.value_counts().to_dict()})")
    print("v1->v2:", M.relation.value_counts().to_dict(), "; prerevision_only loci:", int(L.prerevision_only.sum()))


if __name__ == "__main__":
    main()
