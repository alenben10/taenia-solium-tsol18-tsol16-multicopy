#!/usr/bin/env python3
"""[04_loci_next revision copy of workflow/07_run/validate_loci.py]
Changes: inputs/outputs fully path-configurable (never writes into data/loci: loci_final goes to --outdir),
optional search/Pfam/controls sections (synthetic test set), plain or gzipped GFF3, tolerant metadata columns,
three versions of the novel-locus support rule and of high_confidence (v0/v1/v2, see --hc-support-rule),
E criterion on the standardised E-value (best_chain_evalue_std) when present, and every summary split by
region (pilot contigs vs rest of genome, --pilot-contigs).

Critical validation of one finished dataset (written for the WBPS genome, which has gene models and a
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

REBASED (12 Dec) onto the production version of 12 Dec 02:18 (workflow/07_run/validate_loci.py): every
production change is kept (LC excused when the family is domain-confirmed, best_tcov, te_domain, antisense
block for novel loci, adhesome_set, family_confirmed, new count columns); with --hc-support-rule v0,
--hc-evalue-column best_chain_evalue and the production domain tables, high_confidence / hc_fail_reasons /
adhesome_set are identical to production (results/loci_validation/classes_production_equivalence_tsol_wbps.tsv).

high_confidence (documented in workflow/07_run/README.md and results/loci/wbps_validation.md section 6):
  not mito_contig / self_only / repeat_like
  AND not low_complexity unless family_confirmed (the translated locus encodes a GA-passing Pfam domain of its
      assigned family, from <ds>.locus_domains.tsv; collagens are low-complexity by nature)
  AND best chain E <= --hc-evalue (1e-20; on --hc-evalue-column, default best_chain_evalue_std = per-ORF E
      rescaled to the c50 search space when the column exists, else best_chain_evalue; production = per-ORF E)
  AND best chained target coverage over ALL targets of the locus (--hc-tcov-column best_tcov) >= --hc-tcov (0.30)
  AND, for novel loci only: no transposon Pfam domain (te_domain), not antisense to an annotated gene, and the
      novel-locus support rule, which is
      v0  n_nonself_targets >= --hc-min-targets (3)                     [original = production]
      v1  n_nonself_clusters >= --hc-min-clusters (3)                   [support clusters, 50 % id incl. flatworms]
      v2  n_nonself_taxon_groups_platy_merged >= --hc-min-taxon-groups (2) OR
          n_nonself_nonplaty_targets >= --hc-min-nonplaty (1)
  All three are written (high_confidence_v0/v1/v2, hc_fail_reasons_v*, adhesome_set_v*); high_confidence =
  --hc-support-rule (default v1; see README).
adhesome_set = high_confidence AND (family_confirmed OR family_domain_status == no_pfam_signature).
i.e. loci on an existing gene model need only be clean + well aligned; loci without a gene model must
in addition be supported by several independent library proteins and must not look like a TE / antisense ORF.
te_like_description (novel table only, informational, never used in high_confidence): --te-desc-regex bounded
(default; word boundaries around gag/DDE/ORF2 as in validation/bench_lib.py) or production (unbounded, matched
e.g. "hidden" or "Gag" inside other words).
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
# description regex for the informational te_like_description column. Production (07_run) pattern kept verbatim as
# TE_RX_PRODUCTION; the default is bounded (\bgag\b, \bDDE\b, \bORF2\b) because the unbounded pattern matched substrings
# of ordinary words (e.g. "hidden" via dde). Neither influences high_confidence (that uses TE_PFAM on the locus domains).
TE_RX_PRODUCTION = re.compile(r"reverse transcriptase|transposase|transposon|retrotranspos|integrase|gag|pol polyprotein|RNase H|"
                              r"endonuclease.?reverse|LINE-1|ORF2|piggyBac|tigger|mariner|helitron|DDE", re.I)
TE_RX = re.compile(r"reverse transcriptase|transposase|transposon|retrotranspos|integrase|\bgag\b|pol polyprotein|RNase H|"
                   r"endonuclease.?reverse|LINE-1|\bORF2\b|piggyBac|tigger|mariner|helitron|\bDDE\b", re.I)


def q(x):
    x = pd.Series(x).dropna()
    if not len(x):
        return {}
    return dict(n=len(x), min=x.min(), q10=x.quantile(.1), q25=x.quantile(.25), median=x.median(),
                q75=x.quantile(.75), q90=x.quantile(.9), max=x.max(), mean=round(x.mean(), 4))


def gff_genes(path):
    genes, mrna2gene, cds = {}, {}, {}
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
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


def load_meta(metas, need):
    """metadata rows for the accessions in `need`; tolerant to missing columns (synthetic set)."""
    want = {"accession": "accession", "protein_name": "protein_name|description", "organism_name": "organism_name|organism",
            "taxid": "taxid", "taxon_group": "taxon_group", "primary_family": "primary_family",
            "primary_tier": "primary_tier", "length": "length", "pfam": "pfam"}
    md = []
    for m in metas:
        head = pd.read_csv(m, sep="\t", nrows=0).columns
        src = {}
        for k, spec in want.items():
            for c in spec.split("|"):
                if c in head:
                    src[k] = c
                    break
        for ch in pd.read_csv(m, sep="\t", usecols=sorted(set(src.values())), chunksize=500000, dtype=str):
            ch = ch[ch[src["accession"]].isin(need)]
            md.append(pd.DataFrame({k: (ch[c].values if c else None) for k, c in
                                    ((k, src.get(k)) for k in want)}))
    meta = pd.concat(md).drop_duplicates("accession").set_index("accession")
    return meta


def as_bool(s):
    return s.astype(str).str.lower().isin(["true", "1"])


def te_domain_flags(pfam_architecture):
    """True where the translated locus carries a transposon Pfam domain (production TE_PFAM on pfam_architecture)."""
    return pfam_architecture.fillna("").astype(str).str.split(";").map(lambda l: any(TE_PFAM.match(x) for x in l if x))


def hc_versions(loci, a):
    """three versions of the novel-locus support rule and of high_confidence (see module docstring).

    Rebased on the production definition (07_run, 12 Dec 02:18). Columns it needs beyond the locus table:
    family_confirmed / family_domain_status (locus_domains.py; absent -> False / None), te_domain (absent ->
    computed from pfam_architecture, else False), antisense_genes (absent -> not antisense)."""
    ecol = a.hc_evalue_column
    if ecol == "auto":
        ecol = "best_chain_evalue_std" if "best_chain_evalue_std" in loci and loci.best_chain_evalue_std.notna().any() \
            else "best_chain_evalue"
    tcol = getattr(a, "hc_tcov_column", "best_tcov")
    ev = loci[ecol].astype(float)
    tcov = pd.to_numeric(loci[tcol], errors="coerce")
    novel = loci.annotation_status.eq("novel")
    if "family_domain_status" not in loci:
        loci["family_domain_status"] = None
    if "family_confirmed" not in loci:
        loci["family_confirmed"] = loci.family_domain_status.eq("confirmed")
    if "te_domain" not in loci:
        loci["te_domain"] = te_domain_flags(loci["pfam_architecture"]) if "pfam_architecture" in loci else False
    anti = loci["antisense_genes"] if "antisense_genes" in loci else pd.Series(None, index=loci.index, dtype=object)
    antisense = anti.map(lambda x: isinstance(x, str) and bool(x))
    num = lambda c: pd.to_numeric(loci[c], errors="coerce") if c in loci else pd.Series(np.nan, index=loci.index)  # noqa
    support = {
        "v0": (loci.n_nonself_targets >= a.hc_min_targets, f"novel_with_<{a.hc_min_targets}_nonself_targets"),
        "v1": (num("n_nonself_clusters") >= a.hc_min_clusters, f"novel_with_<{a.hc_min_clusters}_nonself_support_clusters"),
        "v2": ((num("n_nonself_taxon_groups_platy_merged") >= a.hc_min_taxon_groups) |
               (num("n_nonself_nonplaty_targets") >= a.hc_min_nonplaty),
               f"novel_with_<{a.hc_min_taxon_groups}_taxon_groups_and_<{a.hc_min_nonplaty}_nonplaty_targets"),
    }
    # reason order = production order: mito/self_only/repeat_like, LC, E, tcov, [novel: support, TE, antisense]
    base, tail = [], []
    for r, e, t, fc, te, asn, nv in zip(loci.itertuples(index=False), ev, tcov, loci.family_confirmed.fillna(False),
                                        loci.te_domain.fillna(False), antisense, novel):
        rs = [f for f in ("mito_contig", "self_only", "repeat_like") if getattr(r, f)]
        if r.low_complexity and not fc:  # collagens etc. are LC by nature: excused if domain-confirmed
            rs.append("low_complexity")
        if not (e <= a.hc_evalue):
            rs.append(f"evalue>{a.hc_evalue:g}")
        if not (t >= a.hc_tcov):
            rs.append(f"tcov<{a.hc_tcov:g}")
        base.append(rs)
        tail.append((["novel_te_domain"] if (nv and te) else []) + (["novel_antisense_to_gene"] if (nv and asn) else []))
    adh_ok = loci.family_confirmed.fillna(False).astype(bool) | loci.family_domain_status.eq("no_pfam_signature")
    for v, (ok, msg) in support.items():
        reasons = [";".join(rs + ([msg] if (nv and not o) else []) + tl)
                   for rs, nv, o, tl in zip(base, novel, ok.fillna(False), tail)]
        loci[f"novel_support_{v}"] = ok.fillna(False).values
        loci[f"hc_fail_reasons_{v}"] = reasons
        loci[f"high_confidence_{v}"] = loci[f"hc_fail_reasons_{v}"] == ""
        loci[f"adhesome_set_{v}"] = loci[f"high_confidence_{v}"] & adh_ok
    loci["hc_fail_reasons"] = loci[f"hc_fail_reasons_{a.hc_support_rule}"]
    loci["high_confidence"] = loci[f"high_confidence_{a.hc_support_rule}"]
    loci["adhesome_set"] = loci[f"adhesome_set_{a.hc_support_rule}"]
    loci["hc_rule"] = (f"{a.hc_support_rule};E({ecol})<={a.hc_evalue:g};{tcol}>={a.hc_tcov:g};"
                       "LC_excused_if_domain_confirmed;novel:no_te_domain,no_antisense")
    return ecol


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", default="tsol_wbps", help="file prefix inside --loci-dir")
    ap.add_argument("--lib-tag", default="c50")
    ap.add_argument("--loci-dir")
    ap.add_argument("--search-root", default=str(REPO / "data/search"))
    ap.add_argument("--search-dirs", default="", help="main=DIR,self=DIR (search output dirs with *.saturation.tsv "
                    "and logs/timing.tsv); default <search-root>/<ds>_<lib-tag>, <search-root>/<ds>_self; 'none' skips")
    ap.add_argument("--gff3", default=str(REPO / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"))
    ap.add_argument("--pfam", default=str(REPO / "results/domains/tsol_wbps.pfam.tsv"), help="'none' skips Pfam concordance")
    ap.add_argument("--pfam-subga", default=str(REPO / "results/domains/tsol_wbps.pfam.subGA_adhesion.tsv"))
    ap.add_argument("--metadata", action="append", default=None)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    ap.add_argument("--controls", default="default", help="'default' (TSOL18/16/45/Tso31 genes), 'none', or "
                    "'label:gene_id,label:gene_id' (gene ids without the 'gene:' prefix)")
    ap.add_argument("--outdir", default=str(REPO / "results/loci"))
    ap.add_argument("--prefix", default="wbps")
    ap.add_argument("--final-out", help="loci_final table (default <outdir>/<prefix>_loci_final.tsv)")
    ap.add_argument("--pilot-contigs", help="contig ids of the pilot slice: every summary split pilot/rest")
    ap.add_argument("--hc-evalue", type=float, default=1e-20)
    ap.add_argument("--hc-evalue-column", default="auto", help="auto = best_chain_evalue_std if present")
    ap.add_argument("--hc-tcov", type=float, default=0.30)
    ap.add_argument("--hc-tcov-column", default="best_tcov", help="best_tcov (production since 12 Dec: best chained "
                    "coverage over all targets) or best_chain_tcov (coverage of the best chain's target; pre-12 Dec)")
    ap.add_argument("--locus-domains", help="locus_domains.tsv from locus_domains.py (default <loci-dir>/<ds>.locus_domains.tsv)")
    ap.add_argument("--te-desc-regex", choices=["bounded", "production"], default="bounded",
                    help="pattern for the informational te_like_description column (never used in high_confidence)")
    ap.add_argument("--hc-min-targets", type=int, default=3, help="v0 rule")
    ap.add_argument("--hc-min-clusters", type=int, default=3, help="v1 rule")
    ap.add_argument("--hc-min-taxon-groups", type=int, default=2, help="v2 rule")
    ap.add_argument("--hc-min-nonplaty", type=int, default=1, help="v2 rule")
    ap.add_argument("--hc-support-rule", choices=["v0", "v1", "v2"], default="v1")
    a = ap.parse_args(argv)
    ds = a.dataset
    ldir = Path(a.loci_dir or REPO / "data/loci" / ds)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    P = lambda name: out / f"{a.prefix}_{name}.tsv"  # noqa: E731
    summary = {}

    lf = ldir / f"{ds}.loci_annotated.tsv"
    if lf.exists():
        loci = pd.read_csv(lf, sep="\t", low_memory=False)
    else:  # no gene models (other assemblies): every locus counts as novel, as in 11_integration/join_loci.py
        loci = pd.read_csv(ldir / f"{ds}.loci.tsv", sep="\t", low_memory=False)
        loci["annotation_status"] = "novel"
        for c in ("gene_ids", "antisense_genes"):
            loci[c] = ""
        loci["n_genes_cds_overlap"] = 0
    chains = pd.read_csv(ldir / f"{ds}.chains.tsv", sep="\t", low_memory=False)
    qc = pd.read_csv(ldir / f"{ds}.qc.tsv", sep="\t", names=["metric", "value"], header=0)
    fam = pd.read_csv(a.families, sep="\t")
    fam_tier = dict(zip(fam.family_id, fam.tier))
    fam_pfam = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}
    pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip()) if a.pilot_contigs else None
    if pilot is not None:
        loci["region"] = np.where(loci.contig.isin(pilot), "pilot", "rest")
    elif "region" not in loci or loci.region.isna().all():
        loci["region"] = "all"
    loci["region"] = loci["region"].fillna("all").replace("", "all")

    # ---- metadata of the targets we need ----
    need = set(loci.best_nonself_target.dropna()) | set(loci.best_target.dropna()) | set(chains.target)
    metas = a.metadata or [str(REPO / "data/library/library_metadata.tsv.gz"), str(REPO / "data/library/self_set_metadata.tsv")]
    meta = load_meta(metas, need)

    # ---- derived columns ----
    flags = ["low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"]
    for f in flags:
        loci[f] = as_bool(loci[f])
    loci["clean"] = ~(loci.low_complexity | loci.mito_contig | loci.self_only | loci.repeat_like)
    ldom = Path(a.locus_domains) if a.locus_domains else ldir / f"{ds}.locus_domains.tsv"  # locus_domains.py output
    if ldom.exists():
        dd = pd.read_csv(ldom, sep="\t")[["locus_id", "pfam_architecture", "pfam_accessions", "adhesion_families_with_domain", "domain_family",
                                          "family_domain_status"]]
        loci = loci.merge(dd, on="locus_id", how="left")
    else:
        print(f"[validate_loci] WARNING: no locus domain table {ldom} (run locus_domains.py first): family_confirmed, "
              "te_domain = False for every locus; LC loci are never excused and adhesome_set is empty")
        for c in ("pfam_architecture", "pfam_accessions", "adhesion_families_with_domain", "domain_family", "family_domain_status"):
            loci[c] = None
    summary["locus_domains"] = str(ldom) if ldom.exists() else None
    loci["family_confirmed"] = loci.family_domain_status.eq("confirmed")
    loci["tier"] = loci.family.map(fam_tier).fillna("unassigned")
    loci["te_domain"] = te_domain_flags(loci.pfam_architecture)
    ecol = hc_versions(loci, a)
    summary["v1_support_clusters_available"] = bool("n_nonself_clusters" in loci and loci.n_nonself_clusters.notna().any())
    if not summary["v1_support_clusters_available"]:
        print("[validate_loci] WARNING: no n_nonself_clusters column (hsp_to_loci without --support-clusters): "
              "v1 novel support is False for every locus")
    final = Path(a.final_out) if a.final_out else out / f"{a.prefix}_loci_final.tsv"
    loci.to_csv(final, sep="\t", index=False)

    # ---- 1. saturation (optional) ----
    rows = []
    if a.search_dirs != "none":
        sdirs = dict(kv.split("=", 1) for kv in a.search_dirs.split(",") if kv) if a.search_dirs else \
            {"main": str(Path(a.search_root) / f"{ds}_{a.lib_tag}"), "self": str(Path(a.search_root) / f"{ds}_self")}
        for tag, sd in sdirs.items():
            sd = Path(sd)
            sid = sd.name
            st = sd / f"{sid}.saturation.tsv"
            if not st.exists():
                rows.append(dict(search=sid, metric="saturation_table_missing", value=str(st)))
                continue
            s = pd.read_csv(st, sep="\t")
            for m, v in zip(s.metric, s.value):
                rows.append(dict(search=sid, metric=m, value=v))
            tf = sd / "logs/timing.tsv"
            if tf.exists():
                t = pd.read_csv(tf, sep="\t")
                tt = t[t.step != "disk_bytes_total"].copy()
                tt["seconds"] = tt.seconds.astype(float)
                grp = tt.step.str.replace(r"_chunk_\d+$", "_chunks", regex=True)
                for g, sec in tt.groupby(grp).seconds.sum().items():
                    rows.append(dict(search=sid, metric=f"seconds_{g}", value=int(sec)))
                rows.append(dict(search=sid, metric="seconds_total_wall", value=int(tt.end.astype(int).max() - tt.start.astype(int).min())))
                disk = t[t.step == "disk_bytes_total"]
                if len(disk):
                    rows.append(dict(search=sid, metric="disk_bytes_total", value=disk.start.iloc[0]))
    sat = pd.DataFrame(rows, columns=["search", "metric", "value"])
    sat.to_csv(P("saturation"), sep="\t", index=False)

    # ---- 2. filter counts (all, and per region if --pilot-contigs) ----
    qd = dict(zip(qc.metric, qc.value))
    hsp_rows = [(k, qd.get(k)) for k in ["main.hsps_total", "main.hsps_anchor", "main.hsps_fail_evalue", "main.hsps_fail_bits",
                                         "main.hsps_fail_pident", "main.hsps_fail_alnlen", "main.chains", "main.hsps_in_chains",
                                         "self.hsps_total", "self.hsps_anchor", "self.hsps_fail_bits", "self.chains",
                                         "chains_total", "loci_total"]]
    ghf = ldir / f"{ds}.genes_hit.tsv"
    gh = pd.read_csv(ghf, sep="\t") if ghf.exists() else pd.DataFrame(columns=["gene_id", "loci", "n_loci_cds_overlap"])
    gh["loci_l"] = gh.loci.map(split_list)
    gh_cds = gh[gh.n_loci_cds_overlap > 0]

    def counts(L):
        st = L.annotation_status
        r = [("loci", len(L)), ("loci_clean", int(L.clean.sum())),
             ("loci_self_only", int(L.self_only.sum())), ("loci_repeat_like", int(L.repeat_like.sum())),
             ("loci_low_complexity", int(L.low_complexity.sum())), ("loci_mito_contig", int(L.mito_contig.sum())),
             ("loci_clean_annotated", int((L.clean & (st == "annotated")).sum())),
             ("loci_clean_partially_annotated", int((L.clean & (st == "partially_annotated")).sum())),
             ("loci_clean_novel", int((L.clean & (st == "novel")).sum())),
             ("loci_high_confidence", int(L.high_confidence.sum())),
             ("loci_high_confidence_novel", int((L.high_confidence & (st == "novel")).sum())),
             ("loci_family_domain_confirmed", int(L.family_confirmed.sum())),
             ("loci_clean_family_domain_confirmed", int((L.clean & L.family_confirmed).sum())),
             ("loci_family_without_pfam_signature", int(L.family_domain_status.eq("no_pfam_signature").sum())),
             ("loci_adhesome_set(hc & (confirmed | no_signature))", int(L.adhesome_set.sum())),
             ("loci_adhesome_set_novel", int((L.adhesome_set & (st == "novel")).sum())),
             ("loci_te_domain", int(L.te_domain.sum()))]
        for v in ("v0", "v1", "v2"):
            r += [(f"loci_high_confidence_{v}", int(L[f"high_confidence_{v}"].sum())),
                  (f"loci_high_confidence_novel_{v}", int((L[f"high_confidence_{v}"] & (st == "novel")).sum())),
                  (f"loci_adhesome_set_{v}", int(L[f"adhesome_set_{v}"].sum())),
                  (f"loci_adhesome_set_novel_{v}", int((L[f"adhesome_set_{v}"] & (st == "novel")).sum())),
                  (f"loci_clean_novel_with_support_{v}", int((L.clean & (st == "novel") & L[f"novel_support_{v}"]).sum()))]
        clean_ids = set(L.locus_id[L.clean])
        hc_ids = set(L.locus_id[L.high_confidence])
        r += [("genes_with_cds_overlapped_by_clean_locus", int(gh_cds.loci_l.map(lambda l: bool(set(l) & clean_ids)).sum())),
              ("genes_with_cds_overlapped_by_hc_locus", int(gh_cds.loci_l.map(lambda l: bool(set(l) & hc_ids)).sum())),
              ("genes_with_cds_overlapped_by_>=2_clean_loci", int(gh_cds.loci_l.map(lambda l: len(set(l) & clean_ids) >= 2).sum())),
              ("clean_loci_overlapping_cds_of_>=2_genes", int((L.clean & (L.n_genes_cds_overlap.fillna(0) >= 2)).sum()))]
        return r
    fc = hsp_rows + counts(loci)
    fcd = pd.DataFrame(fc, columns=["metric", "value"])
    fcd["value"] = pd.to_numeric(fcd["value"], errors="coerce").round().astype("Int64")
    regions = [r for r in ("pilot", "rest") if (loci.region == r).any()] if pilot is not None else []
    if pilot is not None:
        for r in ("pilot", "rest"):
            cr = dict(counts(loci[loci.region == r]))
            fcd[f"value_{r}"] = fcd.metric.map(cr).astype("Int64")
    fcd.to_csv(P("filter_counts"), sep="\t", index=False)
    summary["filter_counts"] = dict(fc)
    summary["hc_evalue_column"] = ecol

    # ---- 3. family / tier counts ----
    def fam_table(by):
        if loci.empty:  # zero loci (a RESULT): header-only table with the columns of a non-empty run
            return pd.DataFrame(columns=FAM_TABLE_COLS, index=pd.Index([], name=by, dtype=object))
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
    pd.DataFrame(rows, columns=["subset", "variable", "n", "min", "q10", "q25", "median", "q75", "q90", "max", "mean"]) \
        .to_csv(P("distributions"), sep="\t", index=False)

    # ---- 5. flags ----
    n = len(loci)
    fl = [dict(flag=f, n=int(loci[f].sum()), frac=round(loci[f].mean(), 4),
               n_among_clean=int(loci[f][loci.clean].sum()))
          for f in flags + ["te_domain", "family_confirmed", "high_confidence", "adhesome_set"]]
    for st in ("annotated", "partially_annotated", "novel"):
        fl.append(dict(flag=f"status_{st}", n=int((loci.annotation_status == st).sum()),
                       frac=round((loci.annotation_status == st).mean(), 4),
                       n_among_clean=int((loci.clean & (loci.annotation_status == st)).sum())))
    pd.DataFrame(fl).to_csv(P("flags"), sep="\t", index=False)

    # ---- 6. controls ----
    genes = gff_genes(a.gff3) if a.gff3 != "none" else {}
    ch = chains.copy()
    ch["pident_w"] = ch.pident_w.astype(float)
    rows = []
    if a.controls == "none":
        controls = []
    elif a.controls == "default":
        controls = CONTROLS
    else:
        controls = [tuple(x.split(":", 1)) for x in a.controls.split(",") if x]
    for label, gid in controls:
        if f"gene:{gid}" not in genes:
            rows.append(dict(control=label, gene=gid, gene_coords="gene_not_in_gff3"))
            continue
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
            **{f"locus_high_confidence_{v}": ",".join(lc[f"high_confidence_{v}"].astype(str)) for v in ("v0", "v1", "v2")},
            locus_region=",".join(lc.region.astype(str)),
        ))
    ctl = pd.DataFrame(rows)
    ctl.to_csv(P("controls"), sep="\t", index=False)

    # ---- 7. Pfam concordance ----
    if a.pfam != "none" and Path(a.pfam).exists():
        pf = pd.read_csv(a.pfam, sep="\t", usecols=["gene_id", "pfam_acc", "pfam_name"])
    else:
        pf = pd.DataFrame(columns=["gene_id", "pfam_acc", "pfam_name"])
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
    spec = pd.DataFrame(spec_rows)
    (spec.sort_values("n_clean_annotated_loci", ascending=False) if len(spec) else spec).to_csv(P("pfam_specificity"), sep="\t", index=False)
    pd.DataFrame(disc_rows).to_csv(P("pfam_discordant"), sep="\t", index=False)

    # ---- 8. novel loci ----
    nov = loci[loci.annotation_status == "novel"].copy()
    nov["best_nonself_desc"] = nov.best_nonself_target.map(meta.protein_name)
    nov["best_nonself_organism"] = nov.best_nonself_target.map(meta.organism_name)
    nov["te_like_description"] = nov.best_target_description.fillna("").str.contains(
        TE_RX_PRODUCTION if a.te_desc_regex == "production" else TE_RX)
    ncols = ["locus_id", "contig", "start", "end", "strand", "length_nt", "family", "tier", "n_supporting_targets", "n_nonself_targets",
             "n_exons_best_chain", "best_chain_tcov", "best_chain_pident", "best_chain_evalue", "best_chain_bits", "best_target",
             "best_target_description", "best_target_organism", "best_nonself_desc", "best_nonself_organism", "taxon_group_best",
             "low_complexity", "repeat_like", "self_only", "mito_contig", "frame_shift_or_stop", "partial_at_contig_edge",
             "antisense_genes", "dist_prev_same_strand", "dist_next_same_strand", "n_loci_same_best_target", "te_like_description",
             "clean", "te_domain", "best_tcov", "high_confidence", "hc_fail_reasons", "adhesome_set", "pfam_architecture",
             "family_domain_status"]
    ncols += [c for c in V2_COLS if c in nov.columns]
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
            "best_chain_evalue", "best_chain_bits", "best_tcov"] + flags + ["clean", "te_domain", "high_confidence", "hc_fail_reasons",
            "adhesome_set", "pfam_architecture", "adhesion_families_with_domain", "domain_family", "family_domain_status"]
    slim += [c for c in V2_COLS if c in loci.columns and c not in slim]
    loci[slim].to_csv(P("loci_slim"), sep="\t", index=False)

    summary.update(n_loci=n, n_clean=int(loci.clean.sum()), n_hc=int(loci.high_confidence.sum()),
                   n_novel=int((loci.annotation_status == "novel").sum()),
                   n_novel_clean=int((loci.clean & (loci.annotation_status == "novel")).sum()),
                   n_novel_hc=int((loci.high_confidence & (loci.annotation_status == "novel")).sum()),
                   n_adhesome_set=int(loci.adhesome_set.sum()),
                   n_bacterial_best=len(bac), hc_params=dict(evalue=a.hc_evalue, evalue_column=ecol, tcov=a.hc_tcov,
                                                             tcov_column=a.hc_tcov_column,
                                                             min_targets_novel_v0=a.hc_min_targets,
                                                             min_clusters_novel_v1=a.hc_min_clusters,
                                                             min_taxon_groups_v2=a.hc_min_taxon_groups,
                                                             min_nonplaty_v2=a.hc_min_nonplaty,
                                                             default_rule=a.hc_support_rule),
                   loci_final=str(final))
    for v in ("v0", "v1", "v2"):
        summary[f"n_hc_{v}"] = int(loci[f"high_confidence_{v}"].sum())
        summary[f"n_novel_hc_{v}"] = int((loci[f"high_confidence_{v}"] & (loci.annotation_status == "novel")).sum())
        summary[f"n_adhesome_set_{v}"] = int(loci[f"adhesome_set_{v}"].sum())
        for r in regions:
            m = loci.region == r
            summary[f"n_novel_hc_{v}_{r}"] = int((m & loci[f"high_confidence_{v}"] & (loci.annotation_status == "novel")).sum())
    (out / f"{a.prefix}_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps(summary, indent=1, default=str))


TE_PFAM = re.compile(r"^(RVT_\d|rve|RT_RNaseH|Integrase_H2C2|DDE_|Transposase|Tnp_|HTH_Tnp|Retrotrans_gag|gag-asp_proteas|Exo_endo_phos|DUF4371|Dimer_Tnp|MULE|Phage_integrase)")
V2_COLS = ["region", "high_confidence_v0", "high_confidence_v1", "high_confidence_v2",
           "adhesome_set_v0", "adhesome_set_v1", "adhesome_set_v2", "hc_rule", "best_chain_evalue_db",
           "best_chain_evalue_std", "best_chain_best_hsp_bits", "n_nonself_clusters", "n_nonself_taxon_groups",
           "n_nonself_taxon_groups_platy_merged", "n_nonself_nonplaty_targets", "n_nonself_platy_targets",
           "family_cluster", "family_vote_frac_cluster"]
FAM_TABLE_COLS = ["n_loci", "n_clean", "n_high_confidence", "n_adhesome_set", "n_adhesome_set_novel", "n_clean_annotated",
                  "n_clean_partially_annotated", "n_clean_novel", "n_hc_novel", "n_clean_family_domain_confirmed",
                  "n_hc_family_domain_confirmed", "n_clean_no_pfam_signature", "n_self_only", "n_repeat_like",
                  "n_low_complexity", "median_tcov_clean", "median_nonself_targets_clean"]
HEADLINE_FAM = {"fn3", "cadherin", "protocadherin", "collagen", "lectin_ctype", "integrin"}

if __name__ == "__main__":
    main()
