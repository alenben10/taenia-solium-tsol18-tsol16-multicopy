#!/usr/bin/env python3
"""Module 13, step 8: per-species stage tables, family / adhesome stage expression, genome-wide baseline,
published-pattern sanity check (E. multilocularis), and the map back to T. solium through HOGs.

All statistics here are DESCRIPTIVE (n = 1 per stage for tmul and egra and for 3 of 4 emul stages). Only
hmic (n = 4 per stage) has an inferential test (DESeq2, from 05_tximport.R), joined as separate columns.

Definitions (also written to results/xspecies_expression/definitions.tsv)
  stage mean TPM   mean over the runs of a stage that are not excluded (qc_summary.tsv exclude_from_calls)
  onc_tpm          max over the oncosphere stages (is_oncosphere = yes) of the stage mean
  other_max_tpm    max over all non-oncosphere stages of the stage mean (other_max_stage = that stage)
  log2_onc_enrichment = log2((onc_tpm + 1) / (other_max_tpm + 1))                     [DESCRIPTIVE]
  log2_onc_enrichment_excl_egg_libs: same, other stages restricted to libraries that do not contain eggs
                   (tmul: gravid proglottids and whole adult excluded; egra: adult excluded -> NA)
  call (EXPR_MIN = 1 TPM, FC = 1 i.e. 2-fold):
    not_expressed                     every stage mean < 1 TPM
    oncosphere_enriched               onc_tpm >= 1 and log2_onc_enrichment >= 1
    oncosphere_expressed_not_enriched onc_tpm >= 1 and -1 < log2_onc_enrichment < 1
    other_stage_max:<stage>           log2_onc_enrichment <= -1, or onc_tpm < 1 while another stage >= 1
  Sensitivity: the same call at 4-fold (FC = 2) and 8-fold (FC = 3) is reported in family_vs_baseline.tsv.

Usage: python3 -I 08_stage_analysis.py <repo_root> [--membership current|round0]
       [--adhesome all_species_adhesome_genes.tsv] [--loci family_loci.tsv] [--loci-additions family_loci_r1_additions.tsv]
(gene membership is read ONLY through the frozen-membership loader workflow/lib/family_membership.py (config/frozen,
S3-04); a revised list is applied by re-running this script after a new freeze. Gene sets follow the counting rule:
OAF_all = OAF unit-bearing genes (OAF_only + OAF_oncA_mixed), oncA_like_all = oncA-like unit-bearing genes
(oncA_like_only + mixed), family_union_all = each gene once; OAF_only_all / OAF_oncA_mixed_all / oncA_like_only_all
are the exclusive classes.)
Fix-back C wave 2 additions: revised-class columns (family_class, canonical_small_antigen, nearest_named_type,
named_type_call of the membership tables) appended to family_members_by_stage.tsv; family_calls_by_revised_class.tsv
(genes by revised class with the genome baseline); family_vs_baseline.tsv rows '2-fold_excl_egg_libs' (tmul);
tsol_named_orthogroup_comembers.tsv and family_orthogroups_by_species.tsv (OrthoFinder orthogroups, not HOGs).
"""
import argparse, gzip, re, sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("root", nargs="?", default=str(Path(__file__).resolve().parents[2]))
ap.add_argument("--membership", default="current", choices=("current", "round0"),
                help="family membership version (frozen loader; round0 = named baseline)")
ap.add_argument("--adhesome", default=None); ap.add_argument("--loci", default=None)
ap.add_argument("--loci-additions", dest="loci_additions", default=None)
A = ap.parse_args()
root = Path(A.root)
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "lib"))
import family_membership as fmem  # noqa: E402  (frozen family membership, S3-04)
ADH = Path(A.adhesome or root / "data/interpro/adhesome_work/all_species_adhesome_genes.tsv")
LOCI = Path(A.loci or root / "results/antigen_family/family_loci.tsv")
LOCI_ADD = Path(A.loci_additions or root / "results/antigen_family/family_loci_r1_additions.tsv")
R1_COLS = ["family_class", "canonical_small_antigen", "nearest_named_type", "named_type_call"]   # revised membership columns
EGRA_NOTE = ("egra: the only comparator library (adult, SRR15522579) contains eggs and has ~6 % salmon mapping; egra "
             "supports 'expressed in activated oncospheres', not 'oncosphere-enriched'")
OUT = root / "results/xspecies_expression"
TAGS = ["tmul", "emul", "egra", "hmic"]
EXPR_MIN, FC = 1.0, 1.0
EGG_LIBS = {"tmul": {"adult_gravid_proglottids", "adult_whole"}, "egra": {"adult"}}
HOG_LEVEL = {"tmul": "N10", "emul": "N7", "egra": "N7", "hmic": "N6"}   # smallest clade with T. solium + species
HOG_NAME = {"N10": "Taenia", "N7": "Taeniidae", "N6": "Hymenolepis+Taeniidae (Cyclophyllidea in this sample)"}
OF = root / "data/orthology/orthofinder/run/Results_ultrasens"

man = pd.read_csv(root / "manifests/xspecies_samples.tsv", sep="\t", dtype=str)
qc = pd.read_csv(OUT / "qc_summary.tsv", sep="\t", dtype=str)
excl = set(qc.loc[qc.exclude_from_calls == "yes", "run"])
STAGE_ORDER = {
    "tmul": ["oncosphere", "protoscolex", "cyst_wall", "adult_scolex_neck", "adult_immature_mature_proglottids",
             "adult_gravid_proglottids", "adult_whole"],
    "emul": ["oncosphere_nonactivated", "oncosphere_activated", "metacestode_4wk_in_vivo", "metacestode_cultured"],
    "egra": ["oncosphere_activated", "adult"],
    "hmic": ["oncosphere_in_egg", "cysticercoid", "adult"]}


def call_of(onc, oth, any_expr, fc=FC):
    if not any_expr:
        return "not_expressed"
    e = np.log2((onc + 1) / (oth[0] + 1))
    if onc >= EXPR_MIN and e >= fc:
        return "oncosphere_enriched"
    if onc >= EXPR_MIN and e > -fc:
        return "oncosphere_expressed_not_enriched"
    return f"other_stage_max:{oth[1]}"


def stage_summary(tag):
    tpm = pd.read_csv(OUT / f"{tag}_gene_tpm.tsv", sep="\t", index_col=0)
    m = man[man.species_tag == tag].set_index("run")
    runs = [r for r in m.index if r in tpm.columns]
    st = {r: m.loc[r, "stage"] for r in runs}
    stages = [s for s in STAGE_ORDER[tag] if any(st[r] == s for r in runs)]
    onc_st = [s for s in stages if m[m.stage == s].is_oncosphere.iloc[0] == "yes"]
    oth_st = [s for s in stages if s not in onc_st]
    used = {s: [r for r in runs if st[r] == s and r not in excl] for s in stages}
    if not any(used[s] for s in oth_st) or not any(used[s] for s in onc_st):
        raise ValueError(f"{tag}: needs >= 1 usable oncosphere and >= 1 usable other-stage run")
    df = pd.DataFrame(index=tpm.index); df.index.name = "gene_id"
    df.insert(0, "species_tag", tag)
    for s in stages:
        df[f"mean_tpm__{s}"] = tpm[used[s]].mean(axis=1).round(4) if used[s] else np.nan
        df[f"n__{s}"] = len(used[s])
    for r in runs:
        df[f"tpm__{r}"] = tpm[r].round(4)
    for r in runs:  # percentile of the gene within each library (all genes of the species)
        df[f"pct__{r}"] = (tpm[r].rank(pct=True, method="average") * 100).round(2)
    means = df[[f"mean_tpm__{s}" for s in stages]]
    means.columns = stages
    df["stage_of_max"] = means.idxmax(axis=1).where(means.max(axis=1) > 0, "none")
    df["max_stage_mean_tpm"] = means.max(axis=1).round(4)
    df["onc_tpm"] = means[onc_st].max(axis=1).round(4)
    df["onc_stage"] = means[onc_st].idxmax(axis=1)
    om = means[[s for s in oth_st if used[s]]]
    df["other_max_tpm"] = om.max(axis=1).round(4); df["other_max_stage"] = om.idxmax(axis=1)
    df["log2_onc_enrichment"] = np.log2((df.onc_tpm + 1) / (df.other_max_tpm + 1)).round(4)
    noegg = [s for s in oth_st if used[s] and s not in EGG_LIBS.get(tag, set())]
    if noegg:
        df["log2_onc_enrichment_excl_egg_libs"] = np.log2((df.onc_tpm + 1) / (means[noegg].max(axis=1) + 1)).round(4)
    else:
        df["log2_onc_enrichment_excl_egg_libs"] = np.nan
    anyx = means.max(axis=1) >= EXPR_MIN
    for fc, col in [(1.0, "call"), (2.0, "call_fc4"), (3.0, "call_fc8")]:
        df[col] = [call_of(o, (x, s), a, fc) for o, x, s, a in zip(df.onc_tpm, df.other_max_tpm, df.other_max_stage, anyx)]
    if noegg and set(noegg) != set(s for s in oth_st if used[s]):
        x = means[noegg]
        df["call_excl_egg_libs"] = [call_of(o, (a_, b_), a, 1.0) for o, a_, b_, a in zip(df.onc_tpm, x.max(axis=1), x.idxmax(axis=1), anyx)]
    else:
        df["call_excl_egg_libs"] = df["call"] if noegg else "NA (no non-egg comparator library)"
    df["onc_pct_mean"] = df[[f"pct__{r}" for r in runs if st[r] in onc_st and r not in excl]].mean(axis=1).round(2)
    if tag == "emul":
        df["log2_activation_DESCRIPTIVE"] = np.log2((means["oncosphere_activated"] + 1) / (means["oncosphere_nonactivated"] + 1)).round(4)
        a, b = [r for r in runs if st[r] == "oncosphere_nonactivated"][:2]
        df["log2_nonactivated_rep_ratio"] = np.log2((tpm[a] + 1) / (tpm[b] + 1)).round(4)
    if tag == "hmic" and (OUT / "hmic_deseq2.tsv").exists():
        de = pd.read_csv(OUT / "hmic_deseq2.tsv", sep="\t")
        for c in de.contrast.unique():
            d = de[de.contrast == c].set_index("gene_id")
            df[f"deseq2_log2FC__{c}"] = d.log2FC; df[f"deseq2_padj__{c}"] = d.padj
        c1, c2 = [f"deseq2_padj__oncosphere_in_egg_vs_{o}" for o in ("cysticercoid", "adult")]
        l1, l2 = [f"deseq2_log2FC__oncosphere_in_egg_vs_{o}" for o in ("cysticercoid", "adult")]
        df["deseq2_onc_up_vs_both"] = np.where((df[c1] < 0.05) & (df[c2] < 0.05) & (df[l1] > 1) & (df[l2] > 1), "yes", "no")
    df["excluded_runs"] = ",".join(sorted(r for r in runs if r in excl)) or ""
    df["stage_verified"] = ";".join(f"{s}:{m[m.stage == s].stage_verified.iloc[0]}" for s in stages)
    df["n_per_stage"] = ";".join(f"{s}={len(used[s])}" for s in stages)
    df["inference"] = ("DESCRIPTIVE (n = 1 per stage)" if tag in ("tmul", "egra") else
                       "DESCRIPTIVE (n = 2 non-activated oncosphere, n = 1 other stages)" if tag == "emul" else
                       "DESCRIPTIVE calls; DESeq2 columns inferential (n = 4 per stage)")
    return df, stages, runs, used


def read_membership():
    """Read the membership input tables. Two schemas are supported:
    round-0 (columns best_subfamily_hmm, confidence; every row of a table is a member of that table's set) and
    round-1 (column family_class in {OAF_member, OAF_oncA_mixed, oncA_like}; subfamily = full_hmm_best; mixed-architecture
    proteins appear in both tables and get member_set 'OAF_oncA_mixed'). Returns (OAF table, oncA-like table) with
    columns tag, gene_id, member_set, best_subfamily_hmm, confidence, length."""
    import hashlib
    mem = fmem.oaf_members_frame(version=A.membership); onca = fmem.onca_like_frame(version=A.membership)
    if "family_class" in mem.columns:
        lab = {"OAF_member": "OAF", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like"}
        for t in (mem, onca):
            t["member_set"] = t.family_class.map(lab).fillna(t.family_class)
            t["best_subfamily_hmm"] = t.full_hmm_best.fillna(t.get("old_best_subfamily_hmm")).fillna("none")
            t["confidence"] = "architecture=" + t.architecture.astype(str) + "; integrity=" + t.integrity_flags.astype(str)
        schema = "round-1 (family_class)"
    else:
        mem["member_set"] = "OAF"; onca["member_set"] = "oncA_like"
        schema = "round-0 (best_subfamily_hmm)"
    with open(OUT / "inputs_used.tsv", "w") as o:
        o.write("input\tpath\tmd5\tschema\n")
        prov = fmem.provenance(A.membership)
        o.write(f"family_membership\t{prov['path']}\t{prov['sha256']}\t{schema}; freeze {prov['freeze_id']} "
                f"(sha256, frozen-membership loader)\n")
        for nm, p in [("adhesome", ADH), ("loci", LOCI), ("loci_r1_additions", LOCI_ADD)]:
            o.write(f"{nm}\t{p.relative_to(root) if p.is_relative_to(root) else p}\t{hashlib.md5(open(p, 'rb').read()).hexdigest()}\t"
                    f"{schema if nm in ('members', 'oncA_like') else ''}\n")
    return mem, onca


def gff_genes(tag):
    sp = {"tmul": "taenia_multiceps.PRJNA307624", "egra": "echinococcus_granulosus.PRJNA754835",
          "emul": "echinococcus_multilocularis.PRJEB122", "hmic": "hymenolepis_microstoma.PRJEB124"}[tag]
    rec = {}
    for l in gzip.open(root / f"data/annotation/raw/wbps/{sp}/{sp}.WBPS19.annotations.gff3.gz", "rt"):
        p = l.split("\t")
        if len(p) > 8 and p[2] == "gene":
            a = dict(kv.split("=", 1) for kv in p[8].strip().split(";") if "=" in kv)
            gid = a.get("ID", "")[5:]
            rec[gid] = dict(contig=p[0], gene_start=int(p[3]), gene_end=int(p[4]), gene_strand=p[6],
                            description=a.get("description", "").replace("%20", " "))
    return pd.DataFrame.from_dict(rec, orient="index")


def main():
    summaries, info = {}, {}
    for tag in TAGS:
        if not (OUT / f"{tag}_gene_tpm.tsv").exists():
            print(f"WARNING: no TPM matrix for {tag}", file=sys.stderr); continue
        try:
            df, stages, runs, used = stage_summary(tag)
        except ValueError as e:
            print(f"WARNING: {e}; species skipped", file=sys.stderr); continue
        g = gff_genes(tag)
        df = df.join(g[["description"]], how="left")
        df.to_csv(OUT / f"{tag}_gene_stage_summary.tsv", sep="\t")
        summaries[tag] = df; info[tag] = (stages, runs, used)

    # ---------------- membership (input files) ----------------
    mem, onca = read_membership()
    fam = pd.concat([mem, onca]).drop_duplicates(["tag", "gene_id"])
    r1 = {(t, g): {f"{c}_r1": v.get(c, "") for c in R1_COLS} for t, g, v in
          zip(fam.tag, fam.gene_id, fam.reindex(columns=R1_COLS).fillna("").astype(str).to_dict("records"))}
    fam = fam[["tag", "gene_id", "member_set", "best_subfamily_hmm", "confidence", "length"]]
    fam = fam.rename(columns={"tag": "species_tag", "length": "protein_length"})
    # HOG tables
    im = pd.read_csv(root / "data/orthology/id_map.tsv", sep="\t", usecols=["of_id", "species_tag", "gene_id"])
    ofid2gene = dict(zip(im.of_id, im.gene_id))
    g2h = pd.read_csv(root / "data/orthology/gene2hog.tsv", sep="\t").merge(im, on="of_id")
    tsol_oaf = set(mem[mem.tag == "tsol_wbps"].gene_id); tsol_onca = set(onca[onca.tag == "tsol_wbps"].gene_id)
    hm = {}
    for nm, ts in [("OAF", tsol_oaf), ("oncA_like", tsol_onca)]:
        hogs = set(g2h[(g2h.species_tag == "tsol_wbps") & g2h.gene_id.isin(ts)].hog_N0)
        for _, r in g2h[(g2h.species_tag == "hmic") & g2h.hog_N0.isin(hogs)].iterrows():
            hm.setdefault((r.gene_id, r.hog_N0), []).append(nm)
    hmic_rows = [dict(species_tag="hmic", gene_id=g, member_set="hmic_in_N0_HOG_of_tsol_" + "_or_".join(v),
                      best_subfamily_hmm=f"none (no hmic member; N0 HOG {h})", confidence="orthogroup co-member only")
                 for (g, h), v in hm.items()]
    fam = pd.concat([fam, pd.DataFrame(hmic_rows)], ignore_index=True)
    # loci overlapping each comparator gene (via the locus 'existing_model' field of module 10)
    loci = pd.read_csv(LOCI, sep="\t", dtype=str)
    lc = pd.read_csv(OUT / "locus_counts.tsv", sep="\t") if (OUT / "locus_counts.tsv").exists() else pd.DataFrame()
    gene_loci = {}
    for _, L in loci[loci.assembly_tag.isin(["tmul", "egra", "emul"])].iterrows():
        for gid in str(L.existing_model).split(","):
            if gid and gid != "nan":
                gene_loci.setdefault((L.assembly_tag, gid), []).append(L)
    # addition loci (family_loci_r1_additions.tsv) overlapping each comparator gene, by coordinates (gene span)
    ladd = pd.read_csv(LOCI_ADD, sep="\t", dtype=str)
    ladd = ladd[ladd.tag.isin(["tmul", "egra", "emul"])]
    gspan = {t: gff_genes(t) for t in ("tmul", "egra", "emul")}
    add_loci = {}
    for _, L in ladd.iterrows():
        g = gspan[L.tag]
        hit = g[(g.contig == L.contig) & (g.gene_start <= int(L.end)) & (g.gene_end >= int(L.start))]
        for gid in hit.index:
            add_loci.setdefault((L.tag, gid), []).append(L.locus)
    collapsed = {}
    for tag in TAGS:
        p = OUT / f"{tag}_salmon_collapsed_identical.tsv"
        if p.exists():
            for _, c in pd.read_csv(p, sep="\t", dtype=str).iterrows():
                if c.collapsed_gene_absent_from_matrix == "TRUE":
                    collapsed[(tag, c.collapsed_gene_id)] = c.retained_gene_id
    out_rows = []
    for _, f in fam[fam.species_tag.isin(TAGS)].iterrows():
        tag = f.species_tag
        if tag not in summaries:
            continue
        s = summaries[tag]
        row = dict(f)
        Ls = gene_loci.get((tag, f.gene_id), [])
        row["loci"] = ",".join(L.locus for L in Ls)
        row["locus_subfamily"] = ",".join(sorted({L.subfamily for L in Ls}))
        row["locus_completeness"] = ",".join(L.completeness for L in Ls)
        row["locus_model_class"] = ",".join(L.existing_model_class for L in Ls)
        flag = ("hmic_orthogroup_comember" if tag == "hmic" else "no_OAF_locus_overlap" if not Ls else
                "split_locus" if any(L.existing_model_class == "split" for L in Ls) else
                "locus_disrupted" if all(L.completeness == "disrupted" for L in Ls) else "model_unverified")
        row["model_flag"] = flag
        row["model_unreliable"] = "yes" if flag in ("split_locus", "locus_disrupted") else "unverified"
        if f.gene_id in s.index:
            g = s.loc[f.gene_id]
            for c in s.columns:
                if c != "species_tag":
                    row[c] = g[c]
            row["in_tpm_matrix"] = "yes"
        else:
            row["in_tpm_matrix"] = "no"
            row["collapsed_into"] = collapsed.get((tag, f.gene_id), "")
        if len(lc) and Ls:
            sub = lc[lc.locus.isin([L.locus for L in Ls])]
            for st_, d in sub.groupby("stage"):
                row[f"locus_exon_fpm_mean__{st_}"] = round(d.groupby("run").exon_fpm.sum().mean(), 3)
                row[f"locus_junction_fragments_sum__{st_}"] = int(d.junction_fragments_total.sum())
        out_rows.append(row)
    fm = pd.DataFrame(out_rows)
    first = ["species_tag", "gene_id", "member_set", "best_subfamily_hmm", "confidence", "loci", "locus_subfamily", "model_flag",
             "model_unreliable", "call", "log2_onc_enrichment", "onc_tpm", "onc_stage", "other_max_tpm", "other_max_stage", "stage_of_max",
             "call_excl_egg_libs", "onc_pct_mean", "n_per_stage", "stage_verified", "inference"]
    fm = fm[first + [c for c in fm.columns if c not in first]]
    # appended columns (fix-back C wave 2): revised membership classes, addition loci overlapping the gene and their counts
    for c in R1_COLS:
        fm[f"{c}_r1"] = [r1.get((t, g), {}).get(f"{c}_r1", "") for t, g in zip(fm.species_tag, fm.gene_id)]
    fm["loci_r1_additions"] = [",".join(add_loci.get((t, g), [])) for t, g in zip(fm.species_tag, fm.gene_id)]
    if len(lc):
        stages_all = sorted(set(lc.stage))
        for st_ in stages_all:
            vals = []
            for t, g in zip(fm.species_tag, fm.gene_id):
                ids = add_loci.get((t, g), [])
                d = lc[lc.locus.isin(ids) & (lc.stage == st_)] if ids else lc.iloc[0:0]
                vals.append(round(d.groupby("run").exon_fpm.sum().mean(), 3) if len(d) else np.nan)
            if any(v == v for v in vals):
                fm[f"r1_additions_exon_fpm_mean__{st_}"] = vals
    fm["interpretation_note"] = np.where(fm.species_tag == "egra", EGRA_NOTE, "")
    fm.to_csv(OUT / "family_members_by_stage.tsv", sep="\t", index=False)

    # ---------------- adhesome ----------------
    ad = pd.read_csv(ADH, sep="\t", dtype=str)
    ad = ad[ad.species_tag.isin(TAGS)][["species_tag", "gene_id", "primary_family", "primary_tier", "architecture_class", "families"]]
    arows = []
    for _, a in ad.iterrows():
        s = summaries.get(a.species_tag)
        row = dict(a)
        if s is not None and a.gene_id in s.index:
            g = s.loc[a.gene_id]
            for c in ["call", "log2_onc_enrichment", "onc_tpm", "onc_stage", "other_max_tpm", "other_max_stage", "stage_of_max",
                      "call_excl_egg_libs", "onc_pct_mean", "n_per_stage", "stage_verified", "inference"] + \
                     [c for c in s.columns if c.startswith(("mean_tpm__", "n__", "tpm__", "deseq2_"))]:
                row[c] = g.get(c, np.nan)
            row["in_tpm_matrix"] = "yes"
        else:
            row["in_tpm_matrix"] = "no"
        arows.append(row)
    pd.DataFrame(arows).to_csv(OUT / "adhesome_by_stage.tsv", sep="\t", index=False)

    # ---------------- answer: subfamily x call, and family vs genome-wide baseline ----------------
    calls = ["oncosphere_enriched", "oncosphere_expressed_not_enriched", "other_stage_max", "not_expressed"]
    def bucket(c):
        return "other_stage_max" if str(c).startswith("other_stage_max") else c
    sub_rows = []
    fmd = fm[fm.in_tpm_matrix == "yes"].copy(); fmd["call_bucket"] = fmd.call.map(bucket)
    for (tag, ms, sf), d in fmd.groupby(["species_tag", "member_set", "best_subfamily_hmm"]):
        r = dict(species_tag=tag, member_set=ms, subfamily_hmm=sf, n_members=len(d),
                 n_per_stage=summaries[tag].n_per_stage.iloc[0], stage_verified=summaries[tag].stage_verified.iloc[0])
        for c in calls:
            r[f"n_{c}"] = int((d.call_bucket == c).sum())
        r["other_stage_max_detail"] = ";".join(f"{k.split(':', 1)[1]}={v}" for k, v in d.call[d.call_bucket == "other_stage_max"].value_counts().items())
        r["n_enriched_excl_egg_libs"] = ("NA (no non-egg comparator library)" if d.call_excl_egg_libs.astype(str).str.startswith("NA").all()
                                         else int((d.call_excl_egg_libs == "oncosphere_enriched").sum()))
        r["n_model_unreliable"] = int((d.model_unreliable == "yes").sum())
        r["members_enriched"] = ",".join(d.gene_id[d.call == "oncosphere_enriched"])
        sub_rows.append(r)
    pd.DataFrame(sub_rows).to_csv(OUT / "family_calls_by_subfamily.tsv", sep="\t", index=False)
    # same, grouped by the gene-model-independent locus label of module 10 (named prototype group at >= 100 bits to a
    # core seed, else 'divergent'; 'no_OAF_locus' = member gene overlapping no OAF locus)
    lrows = []
    fmd["locus_group"] = fmd.locus_subfamily.fillna("").replace("", "no_OAF_locus")
    for (tag, ms, lg), d in fmd[fmd.member_set.isin(["OAF", "OAF_oncA_mixed"])].groupby(["species_tag", "member_set", "locus_group"]):
        r = dict(species_tag=tag, member_set=ms, locus_subfamily=lg, n_members=len(d), n_per_stage=summaries[tag].n_per_stage.iloc[0])
        for c in calls:
            r[f"n_{c}"] = int((d.call_bucket == c).sum())
        r["other_stage_max_detail"] = ";".join(f"{k.split(':', 1)[1]}={v}" for k, v in d.call[d.call_bucket == "other_stage_max"].value_counts().items())
        r["members_enriched"] = ",".join(d.gene_id[d.call == "oncosphere_enriched"])
        r["members_other_stage"] = ",".join(d.gene_id[d.call_bucket == "other_stage_max"])
        lrows.append(r)
    pd.DataFrame(lrows).to_csv(OUT / "family_calls_by_locus_subfamily.tsv", sep="\t", index=False)

    base_rows = []
    for tag, s in summaries.items():
        allg = s; expr = s[s.max_stage_mean_tpm >= EXPR_MIN]
        sets = {"genome_all_genes": allg.index, "genome_expressed_genes": expr.index}
        fmt = fm[(fm.species_tag == tag) & (fm.in_tpm_matrix == "yes")]
        # counting rule (one gene = one class; mixed genes once in each unit-bearing set and once in the union)
        cls = fmt.member_set
        sets["OAF_all"] = fmt[cls.isin(["OAF", "OAF_oncA_mixed"])].gene_id
        sets["oncA_like_all"] = fmt[cls.isin(["oncA_like", "OAF_oncA_mixed"])].gene_id
        sets["OAF_only_all"] = fmt[cls == "OAF"].gene_id
        sets["OAF_oncA_mixed_all"] = fmt[cls == "OAF_oncA_mixed"].gene_id
        sets["oncA_like_only_all"] = fmt[cls == "oncA_like"].gene_id
        sets["family_union_all"] = fmt[cls.isin(["OAF", "OAF_oncA_mixed", "oncA_like"])].gene_id.drop_duplicates()
        for ms in fmt.member_set.unique():
            if ms not in ("OAF", "OAF_oncA_mixed", "oncA_like"):
                sets[f"{ms}_all"] = fmt[fmt.member_set == ms].gene_id
            for sf in fmt[fmt.member_set == ms].best_subfamily_hmm.unique():
                sets[f"{ms}:{sf}"] = fmt[(fmt.member_set == ms) & (fmt.best_subfamily_hmm == sf)].gene_id
        adt = ad[(ad.species_tag == tag) & ad.gene_id.isin(s.index)]
        sets["adhesome_all"] = adt.gene_id
        thr = [("call", "2-fold"), ("call_fc4", "4-fold"), ("call_fc8", "8-fold")]
        if tag in EGG_LIBS and not str(s.call_excl_egg_libs.iloc[0]).startswith("NA"):
            thr.append(("call_excl_egg_libs", "2-fold_excl_egg_libs"))   # egg-containing comparator libraries removed
        for fcol, lab in thr:
            gw = (s[fcol] == "oncosphere_enriched")
            for nm, ids in sets.items():
                ids = [i for i in ids if i in s.index]
                k = int((s.loc[ids, fcol] == "oncosphere_enriched").sum()); n = len(ids)
                ke = int(((s.loc[ids, fcol] == "oncosphere_enriched") & (s.loc[ids, "max_stage_mean_tpm"] >= EXPR_MIN)).sum())
                ne = int((s.loc[ids, "max_stage_mean_tpm"] >= EXPR_MIN).sum())
                bg_k, bg_n = int(gw.sum()), len(s)
                bg_ke = int((gw & (s.max_stage_mean_tpm >= EXPR_MIN)).sum()); bg_ne = int((s.max_stage_mean_tpm >= EXPR_MIN).sum())
                base_rows.append(dict(species_tag=tag, threshold=lab, gene_set=nm, n_genes=n, n_enriched=k,
                                      frac_enriched=round(k / n, 4) if n else np.nan, n_expressed=ne, n_enriched_expressed=ke,
                                      frac_enriched_of_expressed=round(ke / ne, 4) if ne else np.nan,
                                      genome_frac_enriched_of_expressed=round(bg_ke / bg_ne, 4),
                                      ratio_to_genome=round((ke / ne) / (bg_ke / bg_ne), 3) if ne and bg_ke else np.nan,
                                      n_per_stage=s.n_per_stage.iloc[0],
                                      note=("counts of DESCRIPTIVE per-gene calls (no test; round 2, S3-18); they do not model "
                                            "biological replication (n per stage above)")))
    pd.DataFrame(base_rows).to_csv(OUT / "family_vs_baseline.tsv", sep="\t", index=False)
    revised_class_genes(fm, summaries)

    # ---------------- figure data (tidy) ----------------
    fig_rows = []
    lowq = qc[qc.low_mapping == "yes"].merge(man[["run", "stage"]], on="run", suffixes=("", "_m"))
    lowm = {}
    for _, q_ in lowq.iterrows():
        lowm.setdefault((q_.species_tag, q_.stage), []).append(q_.run)
    for _, r in fm[fm.in_tpm_matrix == "yes"].iterrows():
        tag = r.species_tag; stages = info[tag][0]
        for st_ in stages:
            flagged = [x for x in info[tag][1] if man.set_index("run").loc[x, "stage"] == st_ and x in excl]
            fig_rows.append(dict(species_tag=tag, gene_id=r.gene_id, member_set=r.member_set, subfamily=r.best_subfamily_hmm,
                                 call=r.call, stage=st_, mean_tpm=r.get(f"mean_tpm__{st_}"), n=r.get(f"n__{st_}"),
                                 stage_flag=";".join(([("excluded_run:" + ",".join(flagged))] if flagged else []) +
                                                     ([("low_mapping:" + ",".join(lowm[(tag, st_)]))] if lowm.get((tag, st_)) else [])),
                                 stage_verified=man[(man.species_tag == tag) & (man.stage == st_)].stage_verified.iloc[0],
                                 model_unreliable=r.model_unreliable))
    pd.DataFrame(fig_rows).to_csv(OUT / "fig_family_stage_data.tsv", sep="\t", index=False)

    # ---------------- E. multilocularis sanity check vs Huang et al. 2016 Table 3 ----------------
    if "emul" in summaries:
        pub = published_emul()
        s = summaries["emul"]; m = man[man.species_tag == "emul"]
        lab2run = dict(zip(m.paper_sample_label, m.run))
        rows = []
        for gid, vals in pub.items():
            r = dict(gene_id=gid, **{f"published_RPKM__{k}": v for k, v in vals.items()})
            for k in vals:
                run = lab2run.get(k)
                if run and gid in s.index:
                    r[f"our_TPM__{k}"] = s.loc[gid, f"tpm__{run}"]; r[f"our_pct__{k}"] = s.loc[gid, f"pct__{run}"]
            if gid in s.index:
                r.update(our_call=s.loc[gid, "call"], our_log2_onc_enrichment=s.loc[gid, "log2_onc_enrichment"],
                         our_log2_activation=s.loc[gid, "log2_activation_DESCRIPTIVE"])
            rows.append(r)
        pc = pd.DataFrame(rows)
        def ok(g, cond):
            return "yes" if cond else "no"
        chk = []
        x = pc.set_index("gene_id")
        if {"EmuJ_000328500", "EmuJ_000710400"} <= set(x.index):
            for g in ("EmuJ_000328500", "EmuJ_000710400"):
                pcts = [x.loc[g, f"our_pct__{k}"] for k in ("Nonc1", "Nonc2", "Aonc")]
                chk.append(dict(check=f"{g} among the top 1 % of genes in all three oncosphere libraries (published 4,060-11,241 RPKM)",
                                observed=";".join(f"{p:.2f}" for p in pcts), reproduced=ok(g, min(pcts) >= 99)))
                chk.append(dict(check=f"{g} oncosphere-enriched (published: Nonc/Aonc >> 4Wmet/Cmet)",
                                observed=x.loc[g, "our_call"], reproduced=ok(g, x.loc[g, "our_call"] == "oncosphere_enriched")))
        if "EmuJ_000368620" in x.index:
            a = x.loc["EmuJ_000368620"]
            chk.append(dict(check="EmuJ_000368620 induced on activation (published RPKM 17/40 non-activated vs 6,843 activated)",
                            observed=f"log2((Aonc+1)/(Nonc+1)) = {a.our_log2_activation}", reproduced=ok(0, a.our_log2_activation >= 3)))
        if "EmuJ_000368610" in x.index:
            a = x.loc["EmuJ_000368610"]
            mx = max(a[f"our_TPM__{k}"] for k in ("Nonc1", "Nonc2", "Aonc", "4Wmet", "Cmet"))
            chk.append(dict(check="EmuJ_000368610 silent (published 0 RPKM in all 5 libraries)", observed=f"max TPM = {mx}",
                            reproduced=ok(0, mx < EXPR_MIN)))
        pc.to_csv(OUT / "emul_published_check_genes.tsv", sep="\t", index=False)
        pd.DataFrame(chk).to_csv(OUT / "emul_published_check.tsv", sep="\t", index=False)

    tsol_mapping(summaries, fm, im, ofid2gene, mem, onca, ad)
    orthogroup_comembers(summaries, fm, mem, onca)
    write_definitions()
    print("stage analysis written", file=sys.stderr)


def revised_class_genes(fm, summaries):
    """family_calls_by_revised_class.tsv: comparator members by call per species and revised class (family_class over all
    members; canonical_small_antigen / nearest_named_type / named_type_call over OAF_member + OAF_oncA_mixed), with the
    genome baseline (salmon TPM, same rule) next to each group, and the same counts without egg-containing comparator
    libraries. DESCRIPTIVE."""
    rows = []
    for tag in ("tmul", "emul", "egra"):
        if tag not in summaries:
            continue
        s = summaries[tag]
        expr = s.max_stage_mean_tpm >= EXPR_MIN
        g_frac = ((s.call == "oncosphere_enriched") & expr).sum() / expr.sum()
        has_ne = not str(s.call_excl_egg_libs.iloc[0]).startswith("NA")
        g_frac_ne = ((s.call_excl_egg_libs == "oncosphere_enriched") & expr).sum() / expr.sum() if has_ne else np.nan
        x = fm[(fm.species_tag == tag)].copy()
        x["fc"] = x.family_class_r1.replace("", "(not in revised tables)")
        oaf = x[x.fc.isin(["OAF_member", "OAF_oncA_mixed"])]
        groupings = [("all_members", x, None), ("family_class", x, "fc")] + \
                    [(f"OAF:{c}", oaf, f"{c}_r1") for c in ("canonical_small_antigen", "named_type_call", "nearest_named_type")]
        for gname, d0, col in groupings:
            parts = [("all", d0)] if col is None else [(k if k else "(empty)", d) for k, d in d0.groupby(d0[col].astype(str))]
            for val, d in parts:
                dm = d[d.in_tpm_matrix == "yes"]
                ex = dm[dm.max_stage_mean_tpm >= EXPR_MIN]
                cb = dm.call.astype(str).str.replace(r"^other_stage_max:.*", "other_stage_max", regex=True)
                ne = len(ex); ke = int((ex.call == "oncosphere_enriched").sum())
                r = dict(species_tag=tag, grouping=gname, group=val, n_members=len(d), n_in_tpm_matrix=len(dm), n_expressed=ne,
                         n_oncosphere_enriched=int((cb == "oncosphere_enriched").sum()),
                         n_oncosphere_expressed_not_enriched=int((cb == "oncosphere_expressed_not_enriched").sum()),
                         n_other_stage_max=int((cb == "other_stage_max").sum()), n_not_expressed=int((cb == "not_expressed").sum()),
                         frac_enriched_of_expressed=round(ke / ne, 4) if ne else np.nan,
                         genome_frac_enriched_of_expressed=round(g_frac, 4),
                         ratio_to_genome=round((ke / ne) / g_frac, 3) if ne and g_frac else np.nan,
                         n_enriched_excl_egg_libs=(int((ex.call_excl_egg_libs == "oncosphere_enriched").sum()) if has_ne
                                                   else "NA (no non-egg comparator library)"),
                         genome_frac_enriched_excl_egg_libs=round(g_frac_ne, 4) if has_ne else np.nan,
                         ratio_to_genome_excl_egg_libs=(round(((ex.call_excl_egg_libs == "oncosphere_enriched").sum() / ne) / g_frac_ne, 3)
                                                        if has_ne and ne and g_frac_ne else np.nan),
                         other_stage_max_detail=";".join(f"{k.split(':', 1)[1]}={v}" for k, v in
                                                         dm.call[cb == "other_stage_max"].value_counts().sort_index().items()),
                         n_per_stage=s.n_per_stage.iloc[0], inference="DESCRIPTIVE",
                         interpretation_note=EGRA_NOTE if tag == "egra" else "")
                rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "family_calls_by_revised_class.tsv", sep="\t", index=False)


# TsM_001089500: label of module 11 (workflow/11_integration/intlib.py NAMED_ANTIGENS); 'TSO45-4B' names only the
# 152-aa cDNA record (Q9BKD7 / AF267124), never this gene (S3-04 / R2-19; tested in tests/v2/test_family_membership.py)
NAMED_TSOL = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16", "TsM_000203200": "Tso31", "TsM_001089500": "TSO45-4-type two-FnIII product (contig-edge model)",
              "TsM_001089600": "TSO45-like", "TsM_000794200": "TSO45-like pseudogene"}


def orthogroup_comembers(summaries, fm, mem, onca):
    """tsol_named_orthogroup_comembers.tsv: for each named T. solium antigen, every comparator gene in the same OrthoFinder
    ORTHOGROUP (Orthogroups/Orthogroups.tsv; not a HOG), with its HOG at the level used for the map back, whether that HOG
    contains the T. solium gene, its revised class / named type and its stage call (starting point for the round-2
    clade-based transfer). family_orthogroups_by_species.tsv: every orthogroup holding a T. solium or comparator family
    member, with member counts per species and the named T. solium antigens it contains."""
    ogt = pd.read_csv(OF / "Orthogroups" / "Orthogroups.tsv", sep="\t", dtype=str).set_index("Orthogroup")
    im = pd.read_csv(root / "data/orthology/id_map.tsv", sep="\t", usecols=["of_id", "gene_id"])
    o2g = dict(zip(im.of_id, im.gene_id))
    sp_cols = [c for c in ("tsol_wbps", "tmul", "emul", "egra", "hmic") if c in ogt.columns]
    g2og = {}
    for og, r in ogt.iterrows():
        for sp in sp_cols:
            v = r.get(sp)
            if isinstance(v, str) and v:
                for x in v.split(", "):
                    g2og[(sp, o2g.get(x, x.split("|")[-1]))] = og
    hogs = {t: hog_members(HOG_LEVEL[t]) for t in ("tmul", "emul", "egra", "hmic")}
    g2hog = {}
    for t, hm in hogs.items():
        for h, d in hm.items():
            for sp, xs in d.items():
                for x in xs:
                    g2hog[(t, sp, o2g.get(x, x.split("|")[-1]))] = h
    allm = pd.concat([mem, onca]).drop_duplicates(["tag", "gene_id"])
    memcls = {(t, g): (ms, fc_, sf, nn, nt, ca) for t, g, ms, fc_, sf, nn, nt, ca in
              zip(allm.tag, allm.gene_id, allm.member_set, allm.get("family_class", allm.member_set), allm.best_subfamily_hmm,
                  allm.get("nearest_named_type", pd.Series([""] * len(allm))).fillna(""),
                  allm.get("named_type_call", pd.Series([""] * len(allm))).fillna(""),
                  allm.get("canonical_small_antigen", pd.Series([""] * len(allm))).fillna(""))}
    rows = []
    for tg, name in NAMED_TSOL.items():
        og = g2og.get(("tsol_wbps", tg), "")
        for sp in ("tmul", "emul", "egra", "hmic"):
            v = ogt.loc[og, sp] if og and sp in ogt.columns else np.nan
            comp = [o2g.get(x, x.split("|")[-1]) for x in v.split(", ")] if isinstance(v, str) and v else []
            th = g2hog.get((sp, "tsol_wbps", tg), "")
            if not comp:
                rows.append(dict(tsol_gene_id=tg, name=name, orthogroup=og, species_tag=sp, comparator_gene_id="",
                                 n_species_genes_in_orthogroup=0, hog_level=HOG_LEVEL[sp], tsol_hog=th))
            for c in comp:
                ms, fc_, sf, nn, nt, ca = memcls.get((sp, c), ("not_a_member", "", "", "", "", ""))
                ch = g2hog.get((sp, sp, c), "")
                r = dict(tsol_gene_id=tg, name=name, orthogroup=og, species_tag=sp, comparator_gene_id=c,
                         n_species_genes_in_orthogroup=len(comp), hog_level=HOG_LEVEL[sp], tsol_hog=th, comparator_hog=ch,
                         same_hog_as_tsol_gene="yes" if th and ch == th else "no", comparator_member_set=ms,
                         comparator_family_class=fc_, comparator_subfamily_hmm=sf, comparator_nearest_named_type=nn,
                         comparator_named_type_call=nt, comparator_canonical_small_antigen=ca)
                s = summaries.get(sp)
                if s is not None and c in s.index:
                    x = s.loc[c]
                    r.update(call=x.call, log2_onc_enrichment=x.log2_onc_enrichment, onc_tpm=x.onc_tpm,
                             other_max_tpm=x.other_max_tpm, other_max_stage=x.other_max_stage,
                             call_excl_egg_libs=x.call_excl_egg_libs, n_per_stage=x.n_per_stage)
                else:
                    r.update(call="not_in_tpm_matrix")
                r["interpretation_note"] = EGRA_NOTE if sp == "egra" else ""
                rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "tsol_named_orthogroup_comembers.tsv", sep="\t", index=False)
    # orthogroups of the family, per species
    ogs = {}
    for t, g in zip(allm.tag, allm.gene_id):
        og = g2og.get((t, g))
        if og and t in sp_cols:
            ogs.setdefault(og, {}).setdefault(t, set()).add(g)
    orows = []
    for og in sorted(ogs):
        r = dict(orthogroup=og)
        for sp in sp_cols:
            v = ogt.loc[og, sp]
            r[f"n_genes__{sp}"] = len(v.split(", ")) if isinstance(v, str) and v else 0
            r[f"n_family_members__{sp}"] = len(ogs[og].get(sp, ()))
        r["named_tsol_antigens"] = ",".join(f"{n}({g})" for g, n in NAMED_TSOL.items() if g2og.get(("tsol_wbps", g)) == og)
        for sp in ("emul", "egra"):
            nn = [memcls[(sp, g)][3] for g in sorted(ogs[og].get(sp, ())) if (sp, g) in memcls]
            r[f"nearest_named_types__{sp}"] = ";".join(f"{k}={v}" for k, v in sorted(pd.Series(nn).replace("", "none").value_counts().items())) if nn else ""
        orows.append(r)
    pd.DataFrame(orows).to_csv(OUT / "family_orthogroups_by_species.tsv", sep="\t", index=False)


def published_emul():
    """Huang et al. 2016 Table 3 rows (RPKM Nonc1, Nonc2, Aonc, 4Wmet, Cmet) parsed from the PMC full-text XML."""
    x = ET.parse(root / "data/xspecies_expression/meta/papers/PMC4836691.xml").getroot()
    want = ["EmuJ_000328500", "EmuJ_000710400", "EmuJ_000368620", "EmuJ_000368610", "EmuJ_000375200"]
    res = {}
    for tr in x.iter("tr"):
        cells = [" ".join("".join(td.itertext()).split()) for td in tr if td.tag in ("td", "th")]
        if cells and cells[0] in want:
            # columns: accession, subject, description, species, identity, E-value, RPKM x 5, FDR x 3
            nums = [float(c.replace(",", "")) for c in cells[6:11]]
            res[cells[0]] = dict(zip(["Nonc1", "Nonc2", "Aonc", "4Wmet", "Cmet"], nums))
    return res


def hog_members(level):
    t = pd.read_csv(OF / "Phylogenetic_Hierarchical_Orthogroups" / f"{level}.tsv", sep="\t", dtype=str)
    mem = {}
    for _, r in t.iterrows():
        for sp in ("tsol_wbps", "tmul", "egra", "emul", "hmic"):
            v = r.get(sp)
            if isinstance(v, str) and v:
                mem.setdefault(r.HOG, {}).setdefault(sp, []).extend(x.strip() for x in v.split(","))
    return mem


def tsol_mapping(summaries, fm, im, ofid2gene, mem, onca, ad):
    tg = pd.read_csv(root / "results/orthology/tsol_gene_orthology.tsv", sep="\t", dtype=str, usecols=["gene_id"])
    tsol_genes = list(tg.gene_id)
    tsol_set = {}
    for t in (mem, onca):   # member_set: OAF / OAF_oncA_mixed / oncA_like (round-1 schema) or OAF / oncA_like (round 0)
        for g, ms in zip(t[t.tag == "tsol_wbps"].gene_id, t[t.tag == "tsol_wbps"].member_set):
            if ms not in tsol_set.get(g, []):
                tsol_set.setdefault(g, []).append(ms)
    adt = pd.read_csv(ADH, sep="\t", dtype=str)
    adt = adt[adt.species_tag == "tsol_wbps"]
    for g, f in zip(adt.gene_id, adt.primary_family):
        tsol_set.setdefault(g, []).append(f"adhesome:{f}")
    tsub = dict(zip(mem[mem.tag == "tsol_wbps"].gene_id, mem[mem.tag == "tsol_wbps"].best_subfamily_hmm))
    for g in onca[onca.tag == "tsol_wbps"].gene_id:
        tsub[g] = tsub[g] + "+oncA_like" if g in tsub else "OAFhtA(oncA_like)"
    # T. solium model class (module 10, WBPS loci)
    loci = pd.read_csv(LOCI, sep="\t", dtype=str)
    tl = loci[loci.assembly_tag == "tsol_wbps"]
    tcls = {}
    for _, L in tl.iterrows():
        for g in str(L.existing_model).split(","):
            if g and g != "nan":
                tcls.setdefault(g, set()).add(f"{L.locus}:{L.existing_model_class}")
    # pairwise OrthoFinder orthologs for cross-check
    pw = {}
    with gzip.open(OF / "Orthologs" / "tsol_wbps.tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            og, sp, a, b = l.rstrip("\n").split("\t")
            if sp in TAGS:
                for x in a.split(", "):
                    for y in b.split(", "):
                        pw[(ofid2gene.get(x, x.split("|")[-1]), sp, ofid2gene.get(y, y.split("|")[-1]))] = 1
    fmi = fm.set_index(["species_tag", "gene_id"])
    pair_rows, dig = [], {g: dict(gene_id=g, tsol_sets=";".join(tsol_set.get(g, [])), tsol_subfamily=tsub.get(g, ""),
                                  tsol_model_class_module10=";".join(sorted(tcls.get(g, [])))) for g in tsol_genes}
    for tag in TAGS:
        if tag not in summaries:
            continue
        s = summaries[tag]; lvl = HOG_LEVEL[tag]
        hm = hog_members(lvl)
        t2h = {}
        for h, d in hm.items():
            for x in d.get("tsol_wbps", []):
                t2h[ofid2gene.get(x, x.split("|")[-1])] = h
        stages = summaries[tag]
        for g in tsol_genes:
            h = t2h.get(g)
            comp = [ofid2gene.get(x, x.split("|")[-1]) for x in hm.get(h, {}).get(tag, [])] if h else []
            nt = len(hm.get(h, {}).get("tsol_wbps", [])) if h else 0
            otype = ("" if not comp else "1:1" if nt == 1 and len(comp) == 1 else "1:many" if nt == 1 else
                     "many:1" if len(comp) == 1 else "many:many")
            withdata = [c for c in comp if c in s.index]
            d = dig[g]
            d[f"{tag}__hog"] = f"{h}" if h else ""; d[f"{tag}__orthology_type"] = otype
            d[f"{tag}__n_orthologues"] = len(comp); d[f"{tag}__n_with_data"] = len(withdata)
            for c in comp:
                r = dict(tsol_gene_id=g, tsol_sets=d["tsol_sets"], tsol_subfamily=d["tsol_subfamily"], species_tag=tag,
                         hog_level=f"{lvl} ({HOG_NAME[lvl]})", hog_id=h, n_tsol_in_hog=nt, n_species_in_hog=len(comp),
                         orthology_type=otype, orthofinder_pairwise_ortholog="yes" if (g, tag, c) in pw else "no",
                         comparator_gene_id=c, in_tpm_matrix="yes" if c in s.index else "no")
                if (tag, c) in fmi.index:
                    fr = fmi.loc[(tag, c)]
                    fr = fr.iloc[0] if isinstance(fr, pd.DataFrame) else fr
                    r.update(comparator_member_set=fr.member_set, comparator_subfamily=fr.best_subfamily_hmm,
                             comparator_model_flag=fr.model_flag, comparator_model_unreliable=fr.model_unreliable)
                if c in s.index:
                    x = s.loc[c]
                    r.update(call=x.call, log2_onc_enrichment=x.log2_onc_enrichment, onc_tpm=x.onc_tpm, other_max_tpm=x.other_max_tpm,
                             other_max_stage=x.other_max_stage, stage_of_max=x.stage_of_max, call_excl_egg_libs=x.call_excl_egg_libs,
                             onc_pct_mean=x.onc_pct_mean, n_per_stage=x.n_per_stage, stage_verified=x.stage_verified)
                    for st_ in STAGE_ORDER[tag]:
                        if f"mean_tpm__{st_}" in s.columns:
                            r[f"mean_tpm__{st_}"] = x[f"mean_tpm__{st_}"]
                pair_rows.append(r)
            # aggregated call over the orthologue set: stage means summed over orthologues with data
            if not comp:
                d[f"{tag}__call"] = "no_orthologue"
            elif not withdata:
                d[f"{tag}__call"] = "no_orthologue_with_data"
            else:
                sub = s.loc[withdata]
                means = sub[[c for c in s.columns if c.startswith("mean_tpm__")]].sum()
                st_names = [c[len("mean_tpm__"):] for c in means.index]
                onc_st = [x for x in st_names if man[(man.species_tag == tag) & (man.stage == x)].is_oncosphere.iloc[0] == "yes"]
                oth = [x for x in st_names if x not in onc_st and not np.isnan(means[f"mean_tpm__{x}"])]
                onc = max(means[f"mean_tpm__{x}"] for x in onc_st)
                om = max(oth, key=lambda x: means[f"mean_tpm__{x}"])
                anyx = means.max() >= EXPR_MIN
                cexpr = call_of(onc, (means[f"mean_tpm__{om}"], om), anyx)
                flags = [fmi.loc[(tag, c)].model_unreliable if (tag, c) in fmi.index else "not_family" for c in withdata]
                flags = [f.iloc[0] if isinstance(f, pd.Series) else f for f in flags]
                d[f"{tag}__call_ignoring_model_flag"] = cexpr
                d[f"{tag}__call"] = "unreliable_model" if all(f == "yes" for f in flags) else cexpr
                d[f"{tag}__log2_onc_enrichment_summed"] = round(float(np.log2((onc + 1) / (means[f"mean_tpm__{om}"] + 1))), 4)
                d[f"{tag}__orthologue_calls"] = ";".join(f"{c}={s.loc[c, 'call']}" for c in withdata)
                d[f"{tag}__n_orthologues_enriched"] = int(sum(s.loc[c, "call"] == "oncosphere_enriched" for c in withdata))
            d[f"{tag}__n_per_stage"] = s.n_per_stage.iloc[0]
    pd.DataFrame(pair_rows).to_csv(OUT / "tsol_orthologue_stage_evidence.tsv", sep="\t", index=False)
    dg = pd.DataFrame(dig.values())
    cc = [f"{t}__call" for t in TAGS if f"{t}__call" in dg.columns]
    dg["n_species_with_orthologue_data"] = dg[cc].apply(lambda r: sum(not str(x).startswith("no_orthologue") for x in r), axis=1)
    dg["n_species_oncosphere_enriched"] = dg[cc].apply(lambda r: sum(x == "oncosphere_enriched" for x in r), axis=1)
    dg["caveats"] = ("descriptive calls; n per stage in <species>__n_per_stage; comparator OAF gene models unverified; outside "
                     "the 18-kDa and 16-kDa clades family relations are many:many, so a call transfers to a T. solium subfamily, "
                     "not to a single gene; transfer through supported tree clades is planned for round 2")
    dg.to_csv(OUT / "tsol_stage_evidence_digest.tsv", sep="\t", index=False)


def write_definitions():
    rows = [
        ("stage mean TPM", "mean TPM over the runs of a stage, excluding runs with < 1,000,000 salmon-assigned fragments (qc_summary.tsv exclude_from_calls)"),
        ("onc_tpm", "max over oncosphere stages (manifest is_oncosphere = yes) of the stage mean TPM"),
        ("other_max_tpm / other_max_stage", "max over non-oncosphere stages of the stage mean TPM, and that stage"),
        ("log2_onc_enrichment", "log2((onc_tpm + 1) / (other_max_tpm + 1)); DESCRIPTIVE"),
        ("log2_onc_enrichment_excl_egg_libs", "as above with egg-containing comparator libraries removed (tmul gravid proglottids and whole adult; egra adult -> NA)"),
        ("call: not_expressed", "every stage mean < 1 TPM"),
        ("call: oncosphere_enriched", "'oncosphere-enriched': onc_tpm >= 1 and log2_onc_enrichment >= 1, i.e. two-fold over every other stage (pseudocount 1); one library per stage (emul: two non-activated oncosphere libraries); descriptive, not a tested difference. For egra the same rule compares the activated-oncosphere library with the only (egg-containing adult) library and is written 'expressed in activated oncospheres'; the tmul oncosphere library is hatched oncospheres (activation not stated)"),
        ("call: oncosphere_expressed_not_enriched", "onc_tpm >= 1 and -1 < log2_onc_enrichment < 1"),
        ("call: other_stage_max:<stage>", "log2_onc_enrichment <= -1, or onc_tpm < 1 while another stage mean >= 1 TPM"),
        ("call_fc4 / call_fc8", "same rule at 4-fold / 8-fold (sensitivity)"),
        ("digest call per species", "the rule above applied to the stage means summed over all orthologues of the T. solium gene that have data in that species (gene-set level transfer)"),
        ("digest call: no_orthologue", "no gene of the species in the T. solium gene's HOG at the level used"),
        ("digest call: no_orthologue_with_data", "orthologues exist but none is in the species' TPM matrix"),
        ("digest call: unreliable_model", "every orthologue with data is a comparator family gene whose model is known to be broken (overlaps a split or frameshift/stop-disrupted OAF locus); the expression call is kept in <species>__call_ignoring_model_flag"),
        ("model_flag", "split_locus: the OAF locus overlaps >1 gene model; locus_disrupted: all overlapping OAF loci carry frameshifts/stops; model_unverified: overlaps an intact locus, exon boundaries not checked; no_OAF_locus_overlap: member gene without a module-10 locus; hmic_orthogroup_comember: H. microstoma gene in the N0 HOG of a T. solium OAF/oncA-like gene (no hmic member exists)"),
        ("HOG level used", "tmul: N10 (Taenia); emul, egra: N7 (Taeniidae); hmic: N6 (H. microstoma + Taeniidae): the smallest node containing T. solium and the species (OrthoFinder Results_ultrasens Phylogenetic_Hierarchical_Orthogroups)"),
        ("orthology_type", "from the counts of T. solium and comparator genes in the HOG: 1:1, 1:many (1 T. solium : n comparator), many:1, many:many"),
        ("orthofinder_pairwise_ortholog", "yes if the pair is also listed in OrthoFinder Orthologs/tsol_wbps.tsv.gz (gene-tree orthology)"),
        ("expression percentile (pct__<run>)", "percentile rank (0-100) of the gene's TPM among all genes of the species in that library"),
        ("locus exon_fpm", "fragments (pairs counted once; primary alignments) overlapping the locus exons per million genome-mapped fragments; first 10 M pairs; HISAT2 --max-intronlen 20000"),
        ("locus set (locus_counts.tsv)", "union of results/antigen_family/family_loci.tsv (round-0 rows, with the round-1 class columns) and family_loci_r1_additions.tsv (final-OAF loci not in family_loci.tsv), keyed on coordinates (locus_key = tag:contig:start-end:strand); counted on the genome-wide HISAT2 BAMs"),
        ("locus_call_excl_egg_libs / call_excl_egg_libs", "the same rule with egg-containing comparator libraries removed (tmul: gravid proglottids, whole adult); egra: NA (its only comparator library, adult, contains eggs)"),
        ("genome_genes_hisat2_stage_summary.tsv", "genome-wide gene baseline for the locus counts: featureCounts (-p --countReadPairs -O -M --primary -s 0) fragments over each protein-coding gene's exons on the same BAMs, per million genome-mapped fragments, same rule as loci"),
        ("revised classes", "family_class (OAF_member / OAF_oncA_mixed / oncA_like), canonical_small_antigen, nearest_named_type and named_type_call from the round-1 membership tables (genes) or family_loci*.tsv (loci, columns *_r1); grouped in family_calls_by_revised_class.tsv and locus_calls_by_revised_class.tsv"),
        ("egra interpretation", "the only egra comparator library (adult) contains eggs and has ~6 % salmon mapping: egra calls support 'expressed in activated oncospheres', not 'oncosphere-enriched'"),
        ("orthogroup vs HOG", "tsol_named_orthogroup_comembers.tsv uses OrthoFinder orthogroups (Orthogroups.tsv); the map back uses HOGs at the level in 'HOG level used', which split orthogroups further"),
        ("locus junction_fragments_unique", "fragments with a primary, NH = 1 alignment whose N operation spans exactly the intron (1-based inclusive), >= 8 aligned bases each side; pair counted once"),
    ]
    pd.DataFrame(rows, columns=["term", "definition"]).to_csv(OUT / "definitions.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
