#!/usr/bin/env python3
"""Critical validation of one finished dataset (written for the WBPS genome, which has gene models and a
Pfam scan of its proteome) + the documented `high_confidence` flag.

  python workflow/07_run/validate_loci.py --dataset tsol_wbps --lib-tag c50 --outdir results/loci --prefix wbps

Reads  data/loci/<ds>/<ds>.{loci_annotated,chains,qc,genes_hit}.tsv, data/search/<ds>_<lib>/<..>.saturation.tsv,
       data/search/<ds>_self/..., library metadata, config/adhesion_families.tsv, the GFF3 and the Pfam table.
Writes (results/loci/<prefix>_*.tsv, small and tidy):
  saturation        search saturation table (main + self) + per-step timing
  filter_counts     HSPs -> anchors -> chains -> loci -> clean -> annotated/novel -> high_confidence
  family_counts     loci per assigned family (all / clean / high_confidence x annotation status) + tier
  tier_counts       loci per tier
  distributions     quantiles of support / coverage / exon counts / identity (all, clean, novel, hc)
  flags             count and fraction per QC flag
  controls          oncosphere-antigen genes: loci, coordinates vs gene model, self + non-self support
  pfam_sensitivity  per Pfam-defined family: domain-bearing genes overlapped by a locus of that family
  pfam_specificity  per family: annotated loci whose gene(s) carry the family's Pfam domain(s)
  pfam_discordant   gene-level examples of disagreement (for the five headline families)
  novel             all novel loci with support columns + high_confidence + automatic class hint
  taxon             loci per taxon group of the best non-self target
  bacterial         loci whose best non-self target is bacterial (details)
  loci_slim         one row per locus, key columns + high_confidence (the table to use downstream)
and data/loci/<ds>/<ds>.loci_final.tsv (= loci_annotated + tier + high_confidence + hc_fail_reasons).

high_confidence (locus-level credibility; documented in workflow/07_run/README.md and wbps_validation.md):
  not mito_contig / self_only / repeat_like; not low_complexity unless the locus encodes its family's
  Pfam domain (collagens are low-complexity by nature); best chain E <= --hc-evalue (1e-20);
  best chained target coverage over all targets (best_tcov) >= --hc-tcov (0.30);
  and, for novel loci only: >= --hc-min-targets (3) non-self targets, no transposon Pfam domain
  (RVT/rve/RT_RNaseH/integrase/transposase...) and not antisense to an annotated gene.
family_confirmed (label-level; from locus_domains.py): the translated locus encodes a GA-passing Pfam
  domain of its assigned family. Recommended adhesome set = high_confidence AND
  (family_confirmed OR the family has no Pfam signature).
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]

CONTROLS = [
    ("TSOL18", "TsM_000390400"),
    ("TSOL16", "TsM_000130200"),
    ("TSOL45 family", "TsM_000794200"),
    ("TSOL45 family", "TsM_001089600"),
    ("TSOL45 family", "TsM_001089500"),
    ("Tso31", "TsM_000203200"),
]
# headline Pfam domain -> (strict family set, lenient family set)
HEADLINE = {
    "PF00041": ("fn3", {"fn3"}, {"fn3", "igsf", "cam_named", "protocadherin", "cadherin", "adhesion_gpcr", "laminin",
                                 "taeniid_onco_antigen", "fibronectin_matrix", "icam"}),
    "PF00028": ("Cadherin", {"cadherin"}, {"cadherin", "protocadherin"}),
    "PF01391": ("Collagen", {"collagen"}, {"collagen"}),
    "PF00059": ("Lectin_C", {"lectin_ctype"}, {"lectin_ctype", "selectin"}),
    "PF00362": ("Integrin_beta", {"integrin"}, {"integrin"}),
}
BACT = re.compile(r"bacteri|archae", re.I)
TE_RX = re.compile(r"reverse transcriptase|transposase|transposon|retrotranspos|integrase|gag|pol polyprotein|RNase H|"
                   r"endonuclease.?reverse|LINE-1|ORF2|piggyBac|tigger|mariner|helitron|DDE", re.I)


def q(x):
    x = pd.Series(x).dropna()
    if not len(x):
        return {}
    return dict(n=len(x), min=x.min(), q10=x.quantile(.1), q25=x.quantile(.25), median=x.median(),
                q75=x.quantile(.75), q90=x.quantile(.9), max=x.max(), mean=round(x.mean(), 4))


def gff_genes(path):
    genes, mrna2gene, cds = {}, {}, {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] == "gene":
                genes[a["ID"]] = dict(gene_id=a["ID"], name=a.get("Name"), contig=f[0], start=int(f[3]), end=int(f[4]),
                                      strand=f[6], description=unquote(a.get("description", "")))
            elif f[2] in ("mRNA", "transcript"):
                mrna2gene[a["ID"]] = a.get("Parent")
            elif f[2] == "CDS":
                cds.setdefault(a.get("Parent"), []).append((int(f[3]), int(f[4])))
    gcds = {}
    for m, ivs in cds.items():
        g = mrna2gene.get(m, m)
        gcds.setdefault(g, []).extend(ivs)
    for g, ivs in gcds.items():
        if g in genes:
            genes[g]["cds_bp"] = sum(e - s + 1 for s, e in merge(ivs))
            genes[g]["n_cds"] = len(merge(ivs))
    return genes


def merge(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def best_of(c, tag, meta):
    """best chain (by summed bits) of a subset -> flat dict with prefix"""
    if not len(c):
        return {f"best_{tag}_target": None, f"best_{tag}_desc": None, f"best_{tag}_organism": None,
                f"best_{tag}_pident": None, f"best_{tag}_tcov": None, f"best_{tag}_evalue": None, f"n_{tag}_targets": 0}
    b = c.sort_values("sum_bits", ascending=False).iloc[0]
    return {f"best_{tag}_target": b.target, f"best_{tag}_desc": meta.protein_name.get(b.target),
            f"best_{tag}_organism": meta.organism_name.get(b.target), f"best_{tag}_pident": b.pident_w,
            f"best_{tag}_tcov": b.chain_tcov, f"best_{tag}_evalue": b.best_evalue, f"n_{tag}_targets": c.target.nunique()}


def split_list(x):
    if not isinstance(x, str) or not x:
        return []
    return [t for t in re.split(r"[;,]", x) if t]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="tsol_wbps")
    ap.add_argument("--lib-tag", default="c50")
    ap.add_argument("--loci-dir")
    ap.add_argument("--search-root", default=str(REPO / "data/search"))
    ap.add_argument("--gff3", default=str(REPO / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"))
    ap.add_argument("--pfam", default=str(REPO / "results/domains/tsol_wbps.pfam.tsv"))
    ap.add_argument("--pfam-subga", default=str(REPO / "results/domains/tsol_wbps.pfam.subGA_adhesion.tsv"))
    ap.add_argument("--metadata", action="append", default=None)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    ap.add_argument("--outdir", default=str(REPO / "results/loci"))
    ap.add_argument("--prefix", default="wbps")
    ap.add_argument("--hc-evalue", type=float, default=1e-20)
    ap.add_argument("--hc-tcov", type=float, default=0.30)
    ap.add_argument("--hc-min-targets", type=int, default=3)
    a = ap.parse_args()
    ds = a.dataset
    ldir = Path(a.loci_dir or REPO / "data/loci" / ds)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    P = lambda name: out / f"{a.prefix}_{name}.tsv"  # noqa: E731
    summary = {}

    loci = pd.read_csv(ldir / f"{ds}.loci_annotated.tsv", sep="\t", low_memory=False)
    chains = pd.read_csv(ldir / f"{ds}.chains.tsv", sep="\t", low_memory=False)
    qc = pd.read_csv(ldir / f"{ds}.qc.tsv", sep="\t", names=["metric", "value"], header=0)
    fam = pd.read_csv(a.families, sep="\t")
    fam_tier = dict(zip(fam.family_id, fam.tier))
    fam_pfam = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}

    # ---- metadata of the targets we need ----
    need = set(loci.best_nonself_target.dropna()) | set(loci.best_target.dropna()) | set(chains.target)
    metas = a.metadata or [str(REPO / "data/library/library_metadata.tsv.gz"), str(REPO / "data/library/self_set_metadata.tsv")]
    cols = ["accession", "protein_name", "organism_name", "taxid", "taxon_group", "primary_family", "primary_tier", "length", "pfam"]
    md = []
    for m in metas:
        for ch in pd.read_csv(m, sep="\t", usecols=cols, chunksize=500000, dtype=str):
            md.append(ch[ch.accession.isin(need)])
    meta = pd.concat(md).drop_duplicates("accession").set_index("accession")

    # ---- derived columns ----
    flags = ["low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"]
    for f in flags:
        loci[f] = loci[f].astype(str).str.lower().isin(["true", "1"])
    loci["clean"] = ~(loci.low_complexity | loci.mito_contig | loci.self_only | loci.repeat_like)
    ldom = ldir / f"{ds}.locus_domains.tsv"  # from locus_domains.py (Pfam scan of the translated locus)
    if ldom.exists():
        dd = pd.read_csv(ldom, sep="\t")[["locus_id", "pfam_architecture", "pfam_accessions", "adhesion_families_with_domain", "domain_family",
                                          "family_domain_status"]]
        loci = loci.merge(dd, on="locus_id", how="left")
    else:
        for c in ("pfam_architecture", "pfam_accessions", "adhesion_families_with_domain", "domain_family", "family_domain_status"):
            loci[c] = None
    loci["family_confirmed"] = loci.family_domain_status.eq("confirmed")
    loci["tier"] = loci.family.map(fam_tier).fillna("unassigned")
    loci["te_domain"] = loci.pfam_architecture.fillna("").str.split(";").map(lambda l: any(TE_PFAM.match(x) for x in l if x))
    reasons = []
    for r in loci.itertuples(index=False):
        rs = [f for f in ("mito_contig", "self_only", "repeat_like") if getattr(r, f)]
        if r.low_complexity and not r.family_confirmed:  # collagens etc. are LC by nature: excused if domain-confirmed
            rs.append("low_complexity")
        if not (r.best_chain_evalue <= a.hc_evalue):
            rs.append(f"evalue>{a.hc_evalue:g}")
        if not (r.best_tcov >= a.hc_tcov):  # best chained coverage over all targets of the locus
            rs.append(f"tcov<{a.hc_tcov:g}")
        if r.annotation_status == "novel":
            if not (r.n_nonself_targets >= a.hc_min_targets):
                rs.append(f"novel_with_<{a.hc_min_targets}_nonself_targets")
            if r.te_domain:
                rs.append("novel_te_domain")
            if isinstance(r.antisense_genes, str) and r.antisense_genes:
                rs.append("novel_antisense_to_gene")
        reasons.append(";".join(rs))
    loci["hc_fail_reasons"] = reasons
    loci["high_confidence"] = loci.hc_fail_reasons == ""
    loci["adhesome_set"] = loci.high_confidence & (loci.family_confirmed | loci.family_domain_status.eq("no_pfam_signature"))
    loci.to_csv(ldir / f"{ds}.loci_final.tsv", sep="\t", index=False)

    # ---- 1. saturation ----
    rows = []
    for sid in (f"{ds}_{a.lib_tag}", f"{ds}_self"):
        sd = Path(a.search_root) / sid
        s = pd.read_csv(sd / f"{sid}.saturation.tsv", sep="\t")
        for m, v in zip(s.metric, s.value):
            rows.append(dict(search=sid, metric=m, value=v))
        t = pd.read_csv(sd / "logs/timing.tsv", sep="\t")
        tt = t[t.step != "disk_bytes_total"].copy()
        tt["seconds"] = tt.seconds.astype(float)
        grp = tt.step.str.replace(r"_chunk_\d+$", "_chunks", regex=True)
        for g, sec in tt.groupby(grp).seconds.sum().items():
            rows.append(dict(search=sid, metric=f"seconds_{g}", value=int(sec)))
        rows.append(dict(search=sid, metric="seconds_total_wall", value=int(tt.end.astype(int).max() - tt.start.astype(int).min())))
        disk = t[t.step == "disk_bytes_total"]
        if len(disk):
            rows.append(dict(search=sid, metric="disk_bytes_total", value=disk.start.iloc[0]))
    sat = pd.DataFrame(rows)
    sat.to_csv(P("saturation"), sep="\t", index=False)

    # ---- 2. filter counts ----
    qd = dict(zip(qc.metric, qc.value))
    fc = [(k, qd.get(k)) for k in ["main.hsps_total", "main.hsps_anchor", "main.hsps_fail_evalue", "main.hsps_fail_pident",
                                    "main.hsps_fail_alnlen", "main.chains", "main.hsps_in_chains", "self.hsps_total",
                                    "self.hsps_anchor", "self.chains", "chains_total", "loci_total"]]
    fc += [("loci_clean", int(loci.clean.sum())),
           ("loci_clean_annotated", int((loci.clean & (loci.annotation_status == "annotated")).sum())),
           ("loci_clean_partially_annotated", int((loci.clean & (loci.annotation_status == "partially_annotated")).sum())),
           ("loci_clean_novel", int((loci.clean & (loci.annotation_status == "novel")).sum())),
           ("loci_high_confidence", int(loci.high_confidence.sum())),
           ("loci_high_confidence_novel", int((loci.high_confidence & (loci.annotation_status == "novel")).sum())),
           ("loci_family_domain_confirmed", int(loci.family_confirmed.sum())),
           ("loci_clean_family_domain_confirmed", int((loci.clean & loci.family_confirmed).sum())),
           ("loci_family_without_pfam_signature", int(loci.family_domain_status.eq("no_pfam_signature").sum())),
           ("loci_adhesome_set(hc & (confirmed | no_signature))", int(loci.adhesome_set.sum())),
           ("loci_adhesome_set_novel", int((loci.adhesome_set & (loci.annotation_status == "novel")).sum())),
           ("loci_te_domain", int(loci.te_domain.sum())),
           ("genes_hit_by_clean_locus_cds", None)]
    gh = pd.read_csv(ldir / f"{ds}.genes_hit.tsv", sep="\t")
    clean_ids = set(loci.locus_id[loci.clean])
    hc_ids = set(loci.locus_id[loci.high_confidence])
    gh["loci_l"] = gh.loci.map(split_list)
    gh_cds = gh[gh.n_loci_cds_overlap > 0]
    fc[-1] = ("genes_with_cds_overlapped_by_clean_locus", int(gh_cds.loci_l.map(lambda l: bool(set(l) & clean_ids)).sum()))
    fc.append(("genes_with_cds_overlapped_by_hc_locus", int(gh_cds.loci_l.map(lambda l: bool(set(l) & hc_ids)).sum())))
    fc.append(("genes_with_cds_overlapped_by_>=2_clean_loci", int(gh_cds.loci_l.map(lambda l: len(set(l) & clean_ids) >= 2).sum())))
    fc.append(("clean_loci_overlapping_cds_of_>=2_genes", int((loci.clean & (loci.n_genes_cds_overlap.fillna(0) >= 2)).sum())))
    pd.DataFrame(fc, columns=["metric", "value"]).to_csv(P("filter_counts"), sep="\t", index=False)
    summary["filter_counts"] = dict(fc)

    # ---- 3. family / tier counts ----
    def fam_table(by):
        g = loci.groupby(by)
        t = pd.DataFrame({
            "n_loci": g.size(),
            "n_clean": g.clean.sum(),
            "n_high_confidence": g.high_confidence.sum(),
            "n_adhesome_set": g.adhesome_set.sum(),
            "n_adhesome_set_novel": g.apply(lambda d: int((d.adhesome_set & (d.annotation_status == "novel")).sum())),
            "n_clean_annotated": g.apply(lambda d: int((d.clean & (d.annotation_status == "annotated")).sum())),
            "n_clean_partially_annotated": g.apply(lambda d: int((d.clean & (d.annotation_status == "partially_annotated")).sum())),
            "n_clean_novel": g.apply(lambda d: int((d.clean & (d.annotation_status == "novel")).sum())),
            "n_hc_novel": g.apply(lambda d: int((d.high_confidence & (d.annotation_status == "novel")).sum())),
            "n_clean_family_domain_confirmed": g.apply(lambda d: int((d.clean & d.family_confirmed).sum())),
            "n_hc_family_domain_confirmed": g.apply(lambda d: int((d.high_confidence & d.family_confirmed).sum())),
            "n_clean_no_pfam_signature": g.apply(lambda d: int((d.clean & d.family_domain_status.eq("no_pfam_signature")).sum())),
            "n_self_only": g.self_only.sum(),
            "n_repeat_like": g.repeat_like.sum(),
            "n_low_complexity": g.low_complexity.sum(),
            "median_tcov_clean": g.apply(lambda d: d.best_chain_tcov[d.clean].median()),
            "median_nonself_targets_clean": g.apply(lambda d: d.n_nonself_targets[d.clean].median()),
        })
        return t
    ft = fam_table("family").reset_index()
    ft.insert(1, "tier", ft.family.map(fam_tier).fillna("unassigned"))
    ft.sort_values("n_clean", ascending=False).to_csv(P("family_counts"), sep="\t", index=False)
    tt = fam_table("tier").reset_index().sort_values("n_clean", ascending=False)
    tt.to_csv(P("tier_counts"), sep="\t", index=False)
    # domain-based census: clean / hc loci per family whose Pfam signature is encoded by the locus
    rows = []
    for f in fam.sort_values("precedence").family_id:
        has = loci.adhesion_families_with_domain.fillna("").str.split(";").map(lambda l: f in l)
        rows.append(dict(family=f, tier=fam_tier.get(f), has_pfam_signature=bool(fam_pfam.get(f)),
                         n_clean_loci_encoding_signature=int((loci.clean & has).sum()),
                         n_hc_loci_encoding_signature=int((loci.high_confidence & has).sum()),
                         n_clean_loci_domain_family=int((loci.clean & loci.domain_family.eq(f)).sum()),
                         n_clean_loci_labelled=int((loci.clean & loci.family.eq(f)).sum()),
                         n_clean_labelled_and_confirmed=int((loci.clean & loci.family.eq(f) & loci.family_confirmed).sum())))
    pd.DataFrame(rows).to_csv(P("family_domain_census"), sep="\t", index=False)

    # ---- 4. distributions ----
    rows = []
    subsets = {"all": loci, "clean": loci[loci.clean], "clean_annotated": loci[loci.clean & (loci.annotation_status == "annotated")],
               "clean_novel": loci[loci.clean & (loci.annotation_status == "novel")], "high_confidence": loci[loci.high_confidence]}
    for sname, d in subsets.items():
        for col in ["n_supporting_targets", "n_nonself_targets", "best_chain_tcov", "best_tcov", "n_exons_best_chain",
                    "best_chain_pident", "best_pident", "length_nt", "best_chain_bits", "lc_fraction"]:
            r = q(d[col])
            if r:
                rows.append(dict(subset=sname, variable=col, **r))
    pd.DataFrame(rows).to_csv(P("distributions"), sep="\t", index=False)

    # ---- 5. flags ----
    n = len(loci)
    fl = [dict(flag=f, n=int(loci[f].sum()), frac=round(loci[f].mean(), 4),
               n_among_clean=int(loci[f][loci.clean].sum())) for f in flags + ["te_domain", "family_confirmed", "high_confidence", "adhesome_set"]]
    for st in ("annotated", "partially_annotated", "novel"):
        fl.append(dict(flag=f"status_{st}", n=int((loci.annotation_status == st).sum()),
                       frac=round((loci.annotation_status == st).mean(), 4),
                       n_among_clean=int((loci.clean & (loci.annotation_status == st)).sum())))
    pd.DataFrame(fl).to_csv(P("flags"), sep="\t", index=False)

    # ---- 6. controls ----
    genes = gff_genes(a.gff3)
    ch = chains.copy()
    ch["pident_w"] = ch.pident_w.astype(float)
    rows = []
    for label, gid in CONTROLS:
        g = genes[f"gene:{gid}"]
        on = ch[(ch.contig == g["contig"]) & (ch.strand == g["strand"]) & (ch.gstart <= g["end"]) & (ch.gend >= g["start"])]
        lids = sorted(set(on.locus_id.dropna()))
        lc = loci[loci.locus_id.isin(lids)]
        selfc = on[on.source == "self"].sort_values("sum_bits", ascending=False)
        mainc = on[on.source == "main"].sort_values("sum_bits", ascending=False)
        bs = selfc.iloc[0] if len(selfc) else None
        bm = mainc.iloc[0] if len(mainc) else None
        rows.append(dict(
            control=label, gene=gid, gene_coords=f"{g['contig']}:{g['start']}-{g['end']}({g['strand']})",
            gene_description=g.get("description", ""), gene_cds_bp=g.get("cds_bp"),
            loci=",".join(lids), locus_coords=";".join(f"{r.contig}:{r.start}-{r.end}({r.strand})" for r in lc.itertuples()),
            locus_family=",".join(lc.family.astype(str)), locus_status=",".join(lc.annotation_status.astype(str)),
            locus_flags=",".join(";".join(f for f in flags if getattr(r, f)) or "none" for r in lc.itertuples()),
            locus_high_confidence=",".join(lc.high_confidence.astype(str)),
            delta_start_nt=";".join(str(r.start - g["start"]) for r in lc.itertuples()),
            delta_end_nt=";".join(str(r.end - g["end"]) for r in lc.itertuples()),
            n_self_targets=on[on.source == "self"].target.nunique(), n_nonself_targets=on[on.source == "main"].target.nunique(),
            best_self_target=None if bs is None else bs.target,
            best_self_desc=None if bs is None else (meta.protein_name.get(bs.target) if bs.target in meta.index else bs.theader),
            best_self_pident=None if bs is None else bs.pident_w, best_self_tcov=None if bs is None else bs.chain_tcov,
            best_self_evalue=None if bs is None else bs.best_evalue,
            best_nonself_target=None if bm is None else bm.target,
            best_nonself_desc=None if bm is None else meta.protein_name.get(bm.target),
            best_nonself_organism=None if bm is None else meta.organism_name.get(bm.target),
            best_nonself_family=None if bm is None else meta.primary_family.get(bm.target),
            best_nonself_pident=None if bm is None else bm.pident_w, best_nonself_tcov=None if bm is None else bm.chain_tcov,
            best_nonself_evalue=None if bm is None else bm.best_evalue,
            nonself_anchor_chain=bool(len(mainc) and (mainc.n_anchor > 0).any()),
            **best_of(selfc[selfc.target.map(meta.primary_family).eq("taeniid_onco_antigen")], "onco_self", meta),
            **best_of(mainc[mainc.target.map(meta.primary_family).eq("taeniid_onco_antigen")], "onco_nonself", meta),
        ))
    ctl = pd.DataFrame(rows)
    ctl.to_csv(P("controls"), sep="\t", index=False)

    # ---- 7. Pfam concordance ----
    pf = pd.read_csv(a.pfam, sep="\t", usecols=["gene_id", "pfam_acc", "pfam_name"])
    gene_dom = pf.groupby("gene_id").pfam_acc.apply(set).to_dict()
    gene_loci = {}  # gene (TsM) -> list of (locus_id, family, clean, hc) for loci with CDS overlap (same strand)
    lk = loci.set_index("locus_id")
    for r in gh_cds.itertuples():
        gid = r.gene_id.replace("gene:", "")
        gene_loci[gid] = [(l, lk.family.get(l), bool(lk.clean.get(l)), bool(lk.high_confidence.get(l))) for l in r.loci_l if l in lk.index]
    locus_accs = {r.locus_id: set(str(r.pfam_accessions).split(";")) for r in loci.itertuples() if isinstance(r.pfam_accessions, str)}
    sens_rows, disc_rows = [], []
    fam_with_pfam = {f: s for f, s in fam_pfam.items() if s}
    targets = [(acc, name, strict, lenient) for acc, (name, strict, lenient) in HEADLINE.items()]
    for f, accs in fam_with_pfam.items():  # all Pfam-defined families, strict = that family
        if not any(f in t[2] for t in targets):
            targets.append(("|".join(sorted(accs)), f, {f}, {f}))
    for acc, name, strict, lenient in targets:
        accs = set(acc.split("|"))
        gset = sorted(g for g, d in gene_dom.items() if d & accs)
        if not gset:
            continue
        any_l = [g for g in gset if any(c for _, _, c, _ in gene_loci.get(g, []))]
        st_l = [g for g in gset if any(c and fm in strict for _, fm, c, _ in gene_loci.get(g, []))]
        le_l = [g for g in gset if any(c and fm in lenient for _, fm, c, _ in gene_loci.get(g, []))]
        hc_l = [g for g in gset if any(h and fm in strict for _, fm, _, h in gene_loci.get(g, []))]
        dom_l = [g for g in gset if any(c and (locus_accs.get(l, set()) & accs) for l, _, c, _ in gene_loci.get(g, []))]
        famdist = pd.Series([fm for g in gset for _, fm, c, _ in gene_loci.get(g, []) if c]).value_counts()
        sens_rows.append(dict(pfam=acc, label=name, families_strict=",".join(sorted(strict)), families_lenient=",".join(sorted(lenient)),
                              n_genes_with_domain=len(gset), n_overlapped_by_any_clean_locus=len(any_l),
                              n_overlapped_by_strict_family_clean_locus=len(st_l), n_overlapped_by_lenient_family_clean_locus=len(le_l),
                              n_overlapped_by_strict_family_hc_locus=len(hc_l),
                              n_overlapped_by_clean_locus_encoding_domain=len(dom_l), sens_locus_domain=round(len(dom_l) / len(gset), 3),
                              sens_any=round(len(any_l) / len(gset), 3), sens_strict=round(len(st_l) / len(gset), 3),
                              sens_lenient=round(len(le_l) / len(gset), 3),
                              families_of_overlapping_clean_loci=";".join(f"{k}:{v}" for k, v in famdist.items())))
        if acc in HEADLINE:
            for g in gset:
                ls = gene_loci.get(g, [])
                if not any(c and fm in strict for _, fm, c, _ in ls):
                    gg = genes.get(f"gene:{g}", {})
                    disc_rows.append(dict(direction="domain_gene_without_strict_family_locus", pfam=acc, label=name, gene=g,
                                          gene_pfams=",".join(sorted(gene_dom.get(g, []))),
                                          gene_cds_bp=gg.get("cds_bp"), loci=",".join(f"{l}:{fm}:{'clean' if c else 'flagged'}" for l, fm, c, _ in ls) or "none"))
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(P("pfam_sensitivity"), sep="\t", index=False)

    pfname = pf.drop_duplicates("pfam_acc").set_index("pfam_acc").pfam_name.to_dict()
    sub = None
    if a.pfam_subga and Path(a.pfam_subga).exists():
        sub = pd.read_csv(a.pfam_subga, sep="\t", usecols=["gene_id", "pfam_acc"]).groupby("gene_id").pfam_acc.apply(set).to_dict()
    spec_rows = []
    ann = loci[loci.clean & (loci.annotation_status == "annotated")]
    for f in sorted(set(ann.family)):
        accs = fam_pfam.get(f, set())
        if f in ("fn3",):
            accs = accs | {"PF00041"}
        d = ann[ann.family == f]
        if not accs or not len(d):
            continue
        hit = sub_hit = 0
        dom_counter = {}
        for r in d.itertuples():
            gl = [x.replace("gene:", "") for x in split_list(r.gene_ids)]
            doms = set().union(*[gene_dom.get(x, set()) for x in gl]) if gl else set()
            if doms & accs:
                hit += 1
            elif sub and any(sub.get(x, set()) & accs for x in gl):
                sub_hit += 1
            else:
                for dd in doms:
                    dom_counter[dd] = dom_counter.get(dd, 0) + 1
                if f in HEADLINE_FAM:
                    disc_rows.append(dict(direction="family_label_without_domain", pfam=",".join(sorted(accs)), label=f, gene=",".join(gl),
                                          gene_pfams=",".join(sorted(doms)), gene_cds_bp=None,
                                          loci=f"{r.locus_id}:{r.best_target}:{r.best_target_description}:tcov={r.best_chain_tcov}"))
        top = sorted(dom_counter.items(), key=lambda kv: -kv[1])[:8]
        spec_rows.append(dict(family=f, pfam=",".join(sorted(accs)), n_clean_annotated_loci=len(d), n_gene_has_domain_GA=hit,
                              n_gene_has_domain_subGA_only=sub_hit, spec_GA=round(hit / len(d), 3),
                              spec_GA_or_subGA=round((hit + sub_hit) / len(d), 3),
                              top_domains_of_discordant_genes=";".join(f"{k}({pfname.get(k, '?')}):{v}" for k, v in top)))
    pd.DataFrame(spec_rows).sort_values("n_clean_annotated_loci", ascending=False).to_csv(P("pfam_specificity"), sep="\t", index=False)
    pd.DataFrame(disc_rows).to_csv(P("pfam_discordant"), sep="\t", index=False)

    # ---- 8. novel loci ----
    nov = loci[loci.annotation_status == "novel"].copy()
    nov["best_nonself_desc"] = nov.best_nonself_target.map(meta.protein_name)
    nov["best_nonself_organism"] = nov.best_nonself_target.map(meta.organism_name)
    nov["te_like_description"] = nov.best_target_description.fillna("").str.contains(TE_RX)
    ncols = ["locus_id", "contig", "start", "end", "strand", "length_nt", "family", "tier", "n_supporting_targets", "n_nonself_targets",
             "n_exons_best_chain", "best_chain_tcov", "best_chain_pident", "best_chain_evalue", "best_chain_bits", "best_target",
             "best_target_description", "best_target_organism", "best_nonself_desc", "best_nonself_organism", "taxon_group_best",
             "low_complexity", "repeat_like", "self_only", "mito_contig", "frame_shift_or_stop", "partial_at_contig_edge",
             "antisense_genes", "dist_prev_same_strand", "dist_next_same_strand", "n_loci_same_best_target", "te_like_description",
             "clean", "te_domain", "best_tcov", "high_confidence", "hc_fail_reasons", "adhesome_set", "pfam_architecture", "family_domain_status"]
    nov[ncols].sort_values(["high_confidence", "best_chain_bits"], ascending=False).to_csv(P("novel"), sep="\t", index=False)

    # ---- 9. taxon ----
    tx = loci.groupby(loci.taxon_group_best.fillna("self_only/none")).agg(
        n_loci=("locus_id", "size"), n_clean=("clean", "sum"), n_high_confidence=("high_confidence", "sum"),
        n_novel=("annotation_status", lambda s: int((s == "novel").sum()))).reset_index().sort_values("n_loci", ascending=False)
    tx.to_csv(P("taxon"), sep="\t", index=False)
    bac = loci[loci.taxon_group_best.fillna("").str.contains(BACT)].copy()
    bac["best_nonself_desc"] = bac.best_nonself_target.map(meta.protein_name)
    bac["best_nonself_organism"] = bac.best_nonself_target.map(meta.organism_name)
    # second-best non-self target that is NOT bacterial: how far behind?
    alt = []
    for r in bac.itertuples():
        c = ch[(ch.locus_id == r.locus_id) & (ch.source == "main")].copy()
        c["tg"] = c.target.map(meta.taxon_group)
        c = c.sort_values("sum_bits", ascending=False)
        nb = c[~c.tg.fillna("").str.contains(BACT)]
        alt.append(dict(locus_id=r.locus_id, n_main_targets=c.target.nunique(),
                        n_bacterial_targets=int(c.drop_duplicates("target").tg.fillna("").str.contains(BACT).sum()),
                        best_eukaryotic_target=nb.target.iloc[0] if len(nb) else None,
                        best_eukaryotic_desc=meta.protein_name.get(nb.target.iloc[0]) if len(nb) else None,
                        best_eukaryotic_taxon=nb.tg.iloc[0] if len(nb) else None,
                        best_eukaryotic_bits=nb.sum_bits.iloc[0] if len(nb) else None))
    bac = bac.merge(pd.DataFrame(alt, columns=["locus_id", "n_main_targets", "n_bacterial_targets", "best_eukaryotic_target",
                                               "best_eukaryotic_desc", "best_eukaryotic_taxon", "best_eukaryotic_bits"]), on="locus_id", how="left")
    bcols = ["locus_id", "contig", "start", "end", "strand", "contig_len", "family", "annotation_status", "gene_ids", "best_nonself_target",
             "best_nonself_desc", "best_nonself_organism", "best_nonself_bits", "best_chain_pident", "best_chain_tcov", "n_exons_best_chain",
             "n_nonself_targets", "n_main_targets", "n_bacterial_targets", "best_eukaryotic_target", "best_eukaryotic_desc",
             "best_eukaryotic_taxon", "best_eukaryotic_bits", "clean", "high_confidence", "low_complexity", "repeat_like"]
    bac[bcols].to_csv(P("bacterial"), sep="\t", index=False)

    # ---- 10. slim table ----
    slim = ["locus_id", "contig", "start", "end", "strand", "length_nt", "family", "tier", "family_vote_frac", "best_target_family",
            "annotation_status", "gene_ids", "n_supporting_targets", "n_nonself_targets", "n_exons_best_chain", "best_target",
            "best_target_description", "best_nonself_target", "taxon_group_best", "best_chain_tcov", "best_chain_pident",
            "best_chain_evalue", "best_chain_bits", "best_tcov"] + flags + ["clean", "te_domain", "high_confidence", "hc_fail_reasons", "adhesome_set", "pfam_architecture",
            "adhesion_families_with_domain", "domain_family", "family_domain_status"]
    loci[slim].to_csv(P("loci_slim"), sep="\t", index=False)

    summary.update(n_loci=n, n_clean=int(loci.clean.sum()), n_hc=int(loci.high_confidence.sum()),
                   n_novel=int((loci.annotation_status == "novel").sum()),
                   n_novel_clean=int((loci.clean & (loci.annotation_status == "novel")).sum()),
                   n_novel_hc=int((loci.high_confidence & (loci.annotation_status == "novel")).sum()),
                   n_adhesome_set=int(loci.adhesome_set.sum()),
                   n_bacterial_best=len(bac), hc_params=dict(evalue=a.hc_evalue, tcov=a.hc_tcov, min_targets_novel=a.hc_min_targets))
    (out / f"{a.prefix}_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, indent=1, default=str))


TE_PFAM = re.compile(r"^(RVT_\d|rve|RT_RNaseH|Integrase_H2C2|DDE_|Transposase|Tnp_|HTH_Tnp|Retrotrans_gag|gag-asp_proteas|Exo_endo_phos|DUF4371|Dimer_Tnp|MULE|Phage_integrase)")
HEADLINE_FAM = {"fn3", "cadherin", "protocadherin", "collagen", "lectin_ctype", "integrin"}

if __name__ == "__main__":
    main()
