#!/usr/bin/env python
"""Assemble the deliverables in results/adhesome/:
  tsol_adhesome_genes.tsv        master per-gene table (WBPS T. solium, permissive adhesome)
  all_species_adhesome_genes.tsv  same core columns for all 15 gene sets (comparative input)
  positive_controls.tsv          status of the validated oncosphere antigens
  claims_check.tsv               numbers behind the three claims of the 2024 abstract
  lectin_domains_by_species.tsv  all lectin-type Pfam domains (beyond the config families)
  tsol_class_counts.tsv          T. solium adhesome by tier / family / architecture / topology
  summary_numbers.json           headline numbers used in SUMMARY.md
"""
import json, re, gzip
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[2]
W = R / "data/interpro/adhesome_work"; O = R / "results/adhesome"
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
EVLAB = {"pfam_ga": "Pfam-GA", "ipr_other": "InterPro-other-member-DB",
         "oaf_canonical": "OAF unit rule (module 10 round 1) only",     # frozen membership (S3-04); module-11 wording
         "pfam_subga": "Pfam-sub-GA only"}
g = pd.read_csv(W / "all_species_adhesome_genes.tsv", sep="\t", dtype={"gene_id": str})
g["evidence_level"] = g.best_evidence.map(EVLAB)
cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
cand["gene_id"] = cand.seq_id.str.split("|").str[1]
g = g.merge(cand[["species_tag", "gene_id", "reasons"]].rename(columns={"reasons": "ips_candidate_reason"}),
            on=["species_tag", "gene_id"], how="left")
# genes whose only route into InterProScan was the T. solium-only secretome rule are flagged so that
# cross-species counts stay uniform
only_sp = (g.ips_candidate_reason == "deepsig_sp") & (g.best_evidence == "ipr_other")
g["uniform_pipeline"] = np.where(only_sp, 0, 1)

# ---- tandem neighbour / split-model flag per gene (T. solium WBPS)
def gff_genes(path):
    rec = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 8 and f[2] == "gene":
                rec.append((re.search(r"ID=gene:([^;]+)", f[8]).group(1), f[0], int(f[3]), int(f[4]), f[6]))
    d = pd.DataFrame(rec, columns=["gene_id", "contig", "start", "end", "strand"]).sort_values(["contig", "start"])
    d["rank"] = d.groupby("contig").cumcount()
    return d.set_index("gene_id")
gff = gff_genes(next((R / "data/annotation/raw/wbps/taenia_solium.PRJNA170813").glob("*.gff3.gz")))
t = g[g.species_tag == "tsol_wbps"].copy()
t["contig"] = t.gene_id.map(gff.contig); t["gene_start"] = t.gene_id.map(gff.start)
t["gene_end"] = t.gene_id.map(gff.end); t["strand"] = t.gene_id.map(gff.strand)
rank = t.gene_id.map(gff["rank"])
nb = []
for i, r in t.iterrows():
    fams = set(r.families.split(";"))
    same = t[(t.contig == r.contig) & ((rank - rank[i]).abs() == 1) &
             t.families.str.split(";").apply(lambda s: bool(fams & set(s)))]
    gap = np.maximum(same.gene_start - r.gene_end, r.gene_start - same.gene_end)
    same = same[gap <= 20000]
    nb.append(";".join(same.gene_id))
t["adjacent_same_family_genes"] = nb
t["nterm_complete"] = np.where(t.starts_with_met == 1, "yes", "no (no initiator Met)")
fl = []
for _, r in t.iterrows():
    f = []
    if r.starts_with_met == 0: f.append("no_initiator_Met")
    if r.contains_X: f.append("contains_X")
    if isinstance(r.crosswalk_status, str) and "identical" not in r.crosswalk_status: f.append(f"tsol_gb_model_{r.crosswalk_status}")
    if not isinstance(r.tsol_gb_gene, str): f.append("no_tsol_gb_counterpart_in_crosswalk")
    if r.adjacent_same_family_genes: f.append("adjacent_same_family_neighbour(possible_split_model)")
    fl.append(";".join(f))
t["completeness_flags"] = fl

# ---- UniProt cross-check
def xc(r):
    if not isinstance(r.uniprot_acc, str): return "no UniProt counterpart"
    a = []
    if r.sp_call == "yes" and r.up_sp == "yes": a.append("SP agree")
    elif r.sp_call == "yes": a.append("SP local only")
    elif r.up_sp == "yes": a.append("SP UniProt(SignalP) only")
    else: a.append("no SP both")
    a.append("TM agree" if (r.n_tm > 0) == (r.up_n_tm > 0) else f"TM differ (local {r.n_tm}, Phobius {int(r.up_n_tm)})")
    if r.up_gpi == "yes": a.append("UniProt GPI-anchor")
    if isinstance(r.crosswalk_status, str) and "identical" not in r.crosswalk_status: a.append("tsol_gb model differs")
    return "; ".join(a)
t["uniprot_crosscheck"] = t.apply(xc, axis=1)

# ---- positive controls
PC = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16", "TsM_000794200": "TSO45 family",
      "TsM_001089600": "TSO45 family", "TsM_001089500": "TSO45 family", "TsM_000203200": "Tso31"}
t["positive_control"] = t.gene_id.map(PC).fillna("")
ag = pd.read_csv(O / "onco_antigen_homology.tsv", sep="\t")
agt = ag[ag.species_tag == "tsol_wbps"].set_index("gene_id")
t["onco_best_control"] = t.gene_id.map(agt.control_label)
t["onco_full_evalue"] = t.gene_id.map(agt.full_evalue)
t["onco_control_cov"] = t.gene_id.map(agt.control_cov)

# ---- expression
ex = pd.read_csv(W / "tsol_expression_join.tsv", sep="\t", dtype={"gene_id": str})
t = t.merge(ex, on="gene_id", how="left")

cols = ["gene_id", "seq_id", "protein_length", "nterm_complete", "starts_with_met", "contains_X", "completeness_flags",
        "contig", "gene_start", "gene_end", "strand", "adjacent_same_family_genes",
        "positive_control", "in_strict", "in_permissive", "in_strict_uniform", "architecture_class_uniform", "topology_class_uniform", "families", "family_evidence", "primary_family", "primary_tier",
        "primary_evidence", "evidence_level", "high_conf_families", "legacy_families",
        "family_count_class", "onco_homology_label", "onco_best_control", "onco_full_evalue", "onco_control_cov",
        "architecture", "architecture_class", "uncertain_reason", "catalytic_domains",
        "sp_deepsig", "sp_deepsig_end", "sp_tmbed", "n_sp_tools", "sp_call", "n_tm", "tm_segments", "tm_source",
        "predgpi_score", "predgpi_omega", "gpi_call", "topology_class", "surface_candidate",
        "sp_call_conservative", "topology_class_conservative", "surface_candidate_conservative",
        "tsol_gb_gene", "n_tsol_gb_genes", "crosswalk_status", "uniprot_acc", "up_sp", "up_n_tm", "up_gpi", "up_secreted",
        "uniprot_crosscheck", "ips_available", "ips_candidate_reason", "uniform_pipeline"]
excols = [c for c in ex.columns if c != "gene_id"]
master = t[cols + excols].sort_values(["in_strict", "architecture_class", "primary_family", "gene_id"], ascending=[False, True, True, True])
master.to_csv(O / "tsol_adhesome_genes.tsv", sep="\t", index=False)

core = ["species_tag", "gene_id", "seq_id", "protein_length", "starts_with_met", "in_strict", "in_permissive",
        "in_strict_uniform", "architecture_class_uniform", "topology_class_uniform", "families",
        "family_evidence", "primary_family", "primary_tier", "evidence_level", "high_conf_families", "architecture",
        "architecture_class", "sp_deepsig", "sp_tmbed", "sp_call", "n_tm", "tm_source", "gpi_call", "topology_class",
        "surface_candidate", "ips_available", "uniform_pipeline", "family_count_class"]
g[core].to_csv(O / "all_species_adhesome_genes.tsv", sep="\t", index=False)

# ---- positive controls table
pc = master[master.positive_control != ""][["gene_id", "positive_control", "protein_length", "in_strict", "evidence_level",
     "onco_best_control", "onco_full_evalue", "architecture", "architecture_class", "sp_deepsig", "sp_tmbed", "up_sp",
     "topology_class", "surface_candidate", "egg_mean_TPM_not_evidence", "egg_rna_evidence", "activation_responsive",
     "expression_note"]]
pc.to_csv(O / "positive_controls.tsv", sep="\t", index=False)

# ---- T. solium composition
rows = []
for d, sub in (("permissive", t), ("strict", t[t.in_strict == 1])):
    for dim in ("primary_tier", "primary_family", "architecture_class", "topology_class", "evidence_level", "surface_candidate"):
        for k, n in sub[dim].value_counts().items():
            rows.append(dict(definition=d, dimension=dim, category=k, n_genes=n))
    rows.append(dict(definition=d, dimension="total", category="all", n_genes=len(sub)))
pd.DataFrame(rows).to_csv(O / "tsol_class_counts.tsv", sep="\t", index=False)

# ---- lectin-type Pfam domains (sensitivity for the 'abundant lectins' claim)
LECT = {"PF00059": "C-type lectin (Lectin_C)", "PF00337": "galectin (Gal-bind_lectin)", "PF00652": "R-type (Ricin_B_lectin)",
        "PF03388": "L-type (Lectin_leg-like)", "PF09458": "H-type (H_lectin)", "PF02140": "SUEL (Gal_Lectin)",
        "PF01419": "Jacalin", "PF00754": "F5/8 type C (discoidin)"}
psum = pd.read_csv(R / "manifests/data_proteome_summary.tsv", sep="\t").set_index("species_tag").n_longest_isoform
lr = []
for tag in TAGS:
    pf = pd.read_csv(R / f"results/domains/{tag}.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_acc"], dtype=str)
    pf = pf[pf.pfam_acc.isin(LECT)]
    for a, lab in LECT.items():
        n = pf[pf.pfam_acc == a].gene_id.nunique()
        lr.append(dict(species_tag=tag, pfam_acc=a, lectin_type=lab, n_genes=n, per_10k_genes=round(1e4 * n / psum[tag], 2)))
    n = pf.gene_id.nunique()
    lr.append(dict(species_tag=tag, pfam_acc="any", lectin_type="any lectin-type Pfam (GA)", n_genes=n, per_10k_genes=round(1e4 * n / psum[tag], 2)))
pd.DataFrame(lr).to_csv(O / "lectin_domains_by_species.tsv", sep="\t", index=False)

# ---- claims check: secreted FnIII, lectins, aGPCRs per species
cl = []
for tag in TAGS:
    s = g[(g.species_tag == tag) & (g.uniform_pipeline == 1)]
    fn = s[s.families.str.contains(r"\bfn3\b|taeniid_onco_antigen", regex=True)]
    fnh = fn[fn.high_conf_families.fillna("").str.contains("fn3|taeniid_onco_antigen")]
    sec = fnh[fnh.topology_class_uniform.isin(["secreted", "gpi_anchored"])]     # uniform topology
    secS = fnh[fnh.topology_class.isin(["secreted", "gpi_anchored"])]             # best available topology
    lec = s[s.high_conf_families.fillna("").str.contains("galectin|lectin_ctype|selectin")]
    agp = s[s.high_conf_families.fillna("").str.contains("adhesion_gpcr")]
    cl.append(dict(species_tag=tag, proteome_genes=psum[tag],
                   fnIII_genes_any_evidence=len(fn), fnIII_genes_high_conf=len(fnh),
                   fnIII_high_conf_secreted_or_GPI_uniform=len(sec), fnIII_high_conf_secreted_or_GPI_best_topology=len(secS),
                   fnIII_secreted_that_are_onco_antigen_family=int(sec.families.str.contains("taeniid_onco_antigen").sum()),
                   lectin_genes_high_conf=len(lec), lectin_genes_surface_candidate=int((lec.surface_candidate == "yes").sum()),
                   adhesion_gpcr_genes=len(agp), adhesion_gpcr_with_7tm2_domain=int(agp.architecture.str.contains("7tm_2").sum()),
                   adhesion_gpcr_surface_candidate=int((agp.surface_candidate == "yes").sum())))
pd.DataFrame(cl).to_csv(O / "claims_check.tsv", sep="\t", index=False)

# ---- topology method concordance (uniform KD/DeepSig vs best available)
TMC = {"type_I_single_pass", "other_single_pass", "multi_pass"}
cc = []
for tag in TAGS:
    s_ = g[g.species_tag == tag]
    for src in ("TMbed", "UniProt"):
        x = s_[s_.tm_source == src]
        if x.empty: continue
        u = x.topology_class_uniform.isin(TMC); b = x.n_tm > 0
        cc.append(dict(species_tag=tag, reference=src, n=len(x), both_TM=int((u & b).sum()), uniform_only=int((u & ~b).sum()),
                       reference_only=int((~u & b).sum()), neither=int((~u & ~b).sum()),
                       sp_deepsig_yes_tmbed_yes=int(((x.sp_deepsig == "yes") & (x.sp_tmbed == "yes")).sum()),
                       sp_deepsig_only=int(((x.sp_deepsig == "yes") & (x.sp_tmbed != "yes")).sum()),
                       sp_tmbed_only=int(((x.sp_deepsig != "yes") & (x.sp_tmbed == "yes")).sum()),
                       strict_agree=int((x.in_strict == x.in_strict_uniform).sum())))
pd.DataFrame(cc).to_csv(O / "topology_method_concordance.tsv", sep="\t", index=False)

# ---- headline numbers
st = t[t.in_strict == 1]
H = dict(permissive=len(t), strict=len(st),
         strict_by_tier=st.primary_tier.value_counts().to_dict(), permissive_by_tier=t.primary_tier.value_counts().to_dict(),
         strict_by_class=st.architecture_class.value_counts().to_dict(), permissive_by_class=t.architecture_class.value_counts().to_dict(),
         strict_by_primary_family=st.primary_family.value_counts().to_dict(),
         permissive_by_primary_family=t.primary_family.value_counts().to_dict(),
         permissive_by_evidence=t.evidence_level.value_counts().to_dict(),
         topology_permissive=t.topology_class.value_counts().to_dict(), topology_strict=st.topology_class.value_counts().to_dict(),
         surface_candidates_permissive=int((t.surface_candidate == "yes").sum()),
         surface_candidates_strict=int((st.surface_candidate == "yes").sum()),
         surface_unknown_permissive=int((t.surface_candidate == "unknown").sum()),
         surface_conservative_permissive=int((t.surface_candidate_conservative == "yes").sum()),
         surface_conservative_strict=int((st.surface_candidate_conservative == "yes").sum()),
         uncertain_reasons=t.uncertain_reason.value_counts().to_dict(),
         no_met_permissive=int((t.starts_with_met == 0).sum()), no_met_strict=int((st.starts_with_met == 0).sum()),
         adjacent_same_family_permissive=int((t.adjacent_same_family_genes != "").sum()),
         tsol_gb_model_differs_permissive=int(t.crosswalk_status.fillna("").str.contains("differ").sum()),
         no_tsol_gb_counterpart=int(t.tsol_gb_gene.isna().sum()))
# expression: flags READ from the expression module (60_expression_join.py); the round-0 flag egg_detected
# (TPM >= 1) and the 5-contrast activation rule were retired in round 1 (results/expression/SUMMARY.md)
sc = t[t.surface_candidate == "yes"]
scs = st[st.surface_candidate == "yes"]
for lab, sub in (("surface", sc), ("surface_strict", scs)):
    H[f"{lab}_egg_rna_evidence"] = int((sub.egg_rna_evidence_use == "yes").sum())
    H[f"{lab}_egg_rna_evidence_replicated"] = int((sub.egg_rna_evidence_replicated == "yes").sum())
    H[f"{lab}_activation_responsive"] = int((sub.activation_responsive == "yes").sum())
egg_all = pd.read_csv(R / "results/expression/egg_evidence_genes.tsv", sep="\t", usecols=["gene_id", "egg_rna_evidence"])
egg_use = pd.read_csv(R / "results/expression/egg_rna_evidence_definitions.tsv", sep="\t").set_index("egg_rna_evidence").recommended_use
H["background_egg_rna_evidence_fraction_all_genes"] = round(float((egg_all.egg_rna_evidence.map(egg_use) == "yes").mean()), 3)
act_all = pd.read_csv(R / "results/expression/activation_response.tsv", sep="\t", usecols=["gene_id", "activation_responsive"])
act_all = act_all[act_all.activation_responsive.isin(["yes", "no"])]
H["background_activation_responsive_fraction_tested_genes"] = round(float((act_all.activation_responsive == "yes").mean()), 3)
for lab, sub in (("permissive", t), ("strict", st), ("surface_permissive", sc), ("surface_strict", scs)):
    H[f"egg_rna_evidence_fraction_{lab}"] = round(float((sub.egg_rna_evidence_use == "yes").mean()), 3)
    H[f"activation_responsive_fraction_{lab}"] = round(float((sub.activation_responsive == "yes").mean()), 3)
H["sp_agreement_deepsig_tmbed"] = pd.crosstab(t.sp_deepsig, t.sp_tmbed).to_dict()
H["sp_local_vs_uniprot"] = pd.crosstab(t.sp_call, t.up_sp.fillna("NA")).to_dict()
H["tm_local_vs_uniprot"] = pd.crosstab(t.n_tm > 0, t.up_n_tm.fillna(-1) > 0).to_dict()
json.dump(H, open(O / "summary_numbers.json", "w"), indent=1, default=str)
print(json.dumps({k: H[k] for k in ("permissive", "strict", "strict_by_class", "surface_candidates_permissive",
                                     "surface_candidates_strict", "surface_egg_rna_evidence", "surface_activation_responsive")}, indent=1, default=str))
