#!/usr/bin/env python3
"""Check the numbers quoted in results/antigen_family/SUMMARY.md against the result tables.

Every check recomputes a value from a TSV, formats it the way SUMMARY.md quotes it, and asserts that this exact
text occurs in SUMMARY.md. All rows of the headline table are covered, plus the counts of sections 1, 3 and 5.
At the end the script lists the SUMMARY lines whose integers were not covered by any check (for manual review;
sections 2 and 4 were not re-analysed in round 1 and are only partly covered).

Round 2 (2026-12-12): the statements replaced in SUMMARY.md by the round-2 results are checked against the round-2
tables (held-out specificity, recall with intervals, boundary band, synteny count from positional rows, positional
absence in H. microstoma, stable bipartitions, predicted structure of module 15); the obsolete round-1 checks were
replaced, not deleted (docs/r2_summary_changelog.md).

Run (repository root; reads files only, < 10 s):
    source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate adhesome
    nice -n 10 python3 -I workflow/10_antigen_family/tests/check_summary_numbers.py [path/to/SUMMARY.md]
The optional argument checks another copy of SUMMARY.md against the same tables (default:
results/antigen_family/SUMMARY.md). Exit status 1 if any check fails.
"""
import re, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
R = ROOT / "results/antigen_family"
OLD = ROOT / "data/antigen_family/round0_snapshot/results_antigen_family"
SUMMARY = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else R / "SUMMARY.md"
S = SUMMARY.read_text()
SN = " ".join(S.split())          # whitespace-normalised (line wrapping does not matter)
FAILS, CHECKED = [], []


def t(name, **k):
    return pd.read_csv(R / name, sep="\t", low_memory=False, **k)


def claim(text, label):
    """text = the string as recomputed from the tables; it must occur verbatim in SUMMARY.md."""
    CHECKED.append(text)
    if " ".join(text.split()) not in SN:
        FAILS.append(f"{label}: expected text not in SUMMARY.md -> {text!r}")


def fmt(n):
    return f"{int(n):,}"


# ---------------------------------------------------------------- unit catalogue / clustering (headline, §1)
u = t("fn3_units.tsv")
claim(f"{fmt(len(u))} units in {fmt(u.protein.nunique())} proteins: {fmt((u.source == 'proteome').sum())} units in the 15 "
      f"proteomes + {fmt((u.source != 'proteome').sum())} units of reference sequences; "
      f"{fmt((u.detected_by == 'hmm').sum())} found by HMM detectors, {fmt((u.detected_by == 'homology_sweep').sum())} by one "
      "homology sweep", "unit catalogue")
ts = u[u.unit_id == "ref_uniprot|O96346|O96346/22-118"].iloc[0]
det = dict(x.split(":") for x in ts.detectors.split(";"))
claim(f"U_OAF18 {det['U_OAF18']} bits, OAF_FN3 {det['OAF_FN3']}", "TSOL18 detectors")
claim(f"Pfam fn3 only at {det['fn3']} bits", "TSOL18 Pfam fn3")
claim(f"{fmt(t('fn3_unit_clusters.tsv', usecols=['rep_unit']).rep_unit.nunique())} distinct unit sequences", "unique units")
b = t("fn3_type_bottlenecks.tsv")
O8 = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
x = b[b.type_a.isin(O8) & b.type_b.isin(O8)].bottleneck_bits
y = b[b.type_a.isin(O8) & ~b.type_b.isin(O8 + ["other_OAF_types"])].bottleneck_bits
assert y.nunique() == 1
claim(f"join each other at {x.min():.1f}-{x.max():.1f} bits and join anything else", "OAF type join levels (headline)")
claim(f"only at {y.iloc[0]:.1f} bits", "OAF outer join level")
fn = b[(b.type_a == "oncA") & (b.type_b == "generic_FN1")].bottleneck_bits.iloc[0]
claim(f"joins those\n    generic units already at {fn:.1f} bits", "oncA-FN1 join")
cs = t("fn3_cluster_summary.tsv")
oaf_sl = {g: int(cs[(cs.granularity == f"single_linkage_{g}bits") & cs.named_types.fillna("").str.contains("18K")
                    & cs.named_types.fillna("").str.contains("EG95")].n_units.iloc[0]) for g in (35, 40, 50)}
for g in (35, 40, 50):
    r = cs[(cs.granularity == f"single_linkage_{g}bits") & cs.named_types.fillna("").str.contains("18K")].iloc[0]
    assert r.n_nontaeniid_cestode_units == 0 and r.n_noncestode_units == 0, g
claim(f"{min(oaf_sl.values())}-{max(oaf_sl.values())} units with no non-taeniid unit", "SL 35-50 component (headline)")
claim(f"one OAF component of {oaf_sl[35]}, {oaf_sl[40]} and {oaf_sl[50]} units", "SL 35/40/50")
m14 = cs[(cs.granularity == "mcl_I1.4") & cs.named_types.fillna("").str.contains("18K")].iloc[0]
claim(f"one cluster of {m14.n_units} units ({m14.n_noncestode_units} of them non-cestode)", "MCL 1.4")
m2 = cs[(cs.granularity == "mcl_I2.0") & (cs.named_types == "18K")].iloc[0]
claim(f"the 18K type separates ({m2.n_units} units)", "MCL 2.0 18K")
n4 = cs[(cs.granularity == "mcl_I4.0") & cs.named_types.fillna("").str.contains("|".join(O8))].shape[0]
claim(f"at 4.0 the types fall into {n4} clusters", "MCL 4.0")
g = t("fn3_group_discreteness.tsv").set_index("group")
o = g.loc["OAF"]
claim(f"OAF ({o.n_prototype_units} prototype units): L = {o.L_G_bits} bits; component {o.n_component_units} units "
      f"({o.n_taeniid} taeniid proteome units + {o.n_reference_units} reference\n    units), {o.n_nontaeniid_cestode} "
      f"non-taeniid cestode, {o.n_noncestode} non-cestode units", "OAF component")
n = g.loc["oncA_N"]
claim(f"L = {n.L_G_bits} bits, {n.n_component_units} units\n    ({n.n_taeniid} taeniid)", "oncA N/C component")
mm = g.loc["oncA_M"]
claim(f"L = {mm.L_G_bits} bits, {mm.n_component_units} units ({mm.n_taeniid} taeniid, {mm.n_mcor} M. corti)", "oncA M component")
claim(f"OAF {int(o.min_score_bits)}, oncA N/C {int(n.min_score_bits)}, oncA middle {int(mm.min_score_bits)}", "floors")
det_models = pd.read_csv(ROOT / "data/antigen_family/r1/detectors/detector_models.tsv", sep="\t")
claim(f"{int(((det_models.source == 'Pfam-A 39.0') & det_models.used).sum())} Pfam-A 39.0 FnIII-type models", "Pfam detectors")
claim(f"and {int((det_models.source == 'this study (r1)').sum())} unit\n    models of the named types", "unit HMMs")

# ---------------------------------------------------------------- rule sensitivity (§1)
lm = t("locus_membership_r1.tsv")
dep = lm.call_depends_on_same_species_exclusion.dropna().astype(str)
un = t("family_union_genes.tsv")
claim(f"19 of the {fmt(len(dep))} genome loci with a call", "same-species loci n")
assert (dep == "True").sum() == 19 and (un.call_depends_on_same_species_exclusion.astype(str) == "True").sum() == 0
claim(f"none of the {len(un)} union genes", "union genes n")
ms = t("membership_margin_sweep.tsv")
ms = ms[ms.same_species_reference_excluded.astype(str) == "True"].pivot(index="tag", columns="margin_bits",
                                                                        values="n_OAF_sensu_stricto_incl_mixed")
for tag in ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul"]:
    assert ms.loc[tag].nunique() == 1, tag
claim("H. taeniaeformis\n    " + " / ".join(str(v) for v in ms.loc["htae"]), "htae margin sweep")
claim("E. granulosus " + " / ".join(str(v) for v in ms.loc["egra"]), "egra margin sweep")
mo = t("membership_margin_sweep.tsv")
mo = mo[mo.same_species_reference_excluded.astype(str) == "True"].pivot(index="tag", columns="margin_bits",
                                                                        values="n_oncA_like_incl_mixed")
claim(f"T. multiceps oncA-like {mo.loc['tmul', 0]} -> {mo.loc['tmul', 20]} and M. corti oncA-like\n    "
      f"{mo.loc['mcor', 0]} -> {mo.loc['mcor', 20]} at 20 bits", "oncA margin sweep")
md = t("unit_margin_distribution.tsv")
tax = md[(md.top_class == "OAF") & (md.group == "taeniid")]
non = md[(md.top_class == "OAF") & (md.group != "taeniid")]
claim(f"{tax[tax.margin_bin_left >= 20].n_units.sum()} taeniid units have a margin >= 20 bits and "
      f"{tax[tax.margin_bin_left < 20].n_units.sum()} below; all {non.n_units.sum()}", "margin distribution")
assert non[non.margin_bin_left >= 20].n_units.sum() == 0
mn = t("membership_minscore_sweep.tsv")
mn = mn[mn.same_species_reference_excluded.astype(str) == "True"].pivot(index="tag", columns="min_score",
                                                                        values="n_OAF_sensu_stricto_incl_mixed")
claim(f"would call {mn.loc['mcor', '25 bits (all classes)']} M. corti OAF genes", "flat 25-bit floor")
assert mn.loc["mcor", "30 bits (all classes)"] == 0
z = t("membership_Z_effect.tsv")
claim(f"{len(z)} of its calls\n  ({(z.call_per_proteome_Z == 'OAF_member').sum()} OAF, "
      f"{(z.call_per_proteome_Z == 'oncA_like').sum()} oncA-like)", "Z effect")
seed = t("family_seed_set.tsv")
claim(f"{len(seed)} UniProt Cestoda entries, {(seed.seed_subfamily != 'unassigned').sum()} labelled", "seeds")
j = t("jackhmmer_drift.tsv")
jr = j[(j["query"].str.startswith("TSOL18")) & (j["round"] == 2)].iloc[0]
claim(f"takes in {jr.n_noncestode} non-cestode\n  proteins ({jr.n_human_or_pig} human or pig)", "jackhmmer")

# ---------------------------------------------------------------- counts per proteome (headline, §3)
c = t("family_counts_by_species_r1.tsv").set_index("tag")
NAME = {"tsol_wbps": "T. solium WBPS", "tsol_gb": "T. solium GenBank", "tsag": "T. saginata", "tasi": "T. asiatica",
        "tmul": "T. multiceps", "htae": "H. taeniaeformis", "emul": "E. multilocularis", "egra": "E. granulosus"}
claim(", ".join(f"{NAME[k]} {c.loc[k, 'OAF_genes_total']} / {c.loc[k, 'OAF_canonical_small_antigen']}" for k in NAME),
      "headline OAF total / canonical")
for k in ["hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]:
    assert c.loc[k, "OAF_genes_total"] == 0, k
claim(f"T. solium WBPS {c.loc['tsol_wbps', 'oncA_like_genes_total']}, T. saginata {c.loc['tsag', 'oncA_like_genes_total']}, "
      f"T. asiatica {c.loc['tasi', 'oncA_like_genes_total']}, T. multiceps {c.loc['tmul', 'oncA_like_genes_total']}, "
      f"H. taeniaeformis {c.loc['htae', 'oncA_like_genes_total']}, E. multilocularis {c.loc['emul', 'oncA_like_genes_total']}, "
      f"E. granulosus {c.loc['egra', 'oncA_like_genes_total']}, M. corti {c.loc['mcor', 'oncA_like_genes_total']}, "
      f"H. microstoma {c.loc['hmic', 'oncA_like_genes_total']}", "headline oncA-like")
mix = t("oaf_oncA_mixed_architecture.tsv")
claim(f"| {len(mix)} (in both member tables", "headline mixed")
assert c.OAF_oncA_mixed.sum() == len(mix)
noF = c.family_associated_noFnIII
claim(f"| {noF.sum()} (T. solium WBPS {noF['tsol_wbps']}, GenBank {noF['tsol_gb']}, T. multiceps {noF['tmul']}", "headline noFnIII")
for k in NAME:
    r = c.loc[k]
    claim(f"| {NAME[k]} | {r.OAF_genes_total} | {r.OAF_only} | {r.OAF_canonical_small_antigen} | "
          f"{r.OAF_with_generic_FnIII_units} | {r.OAF_oncA_mixed} | {r.oncA_like_genes_total} | {r.final_union_OAF_oncA} | "
          f"{r.OAF_genes_total_per_10k_genes:.2f} | {r.oncA_like_genes_total_per_10k_genes:.2f} |", f"count table {k}")
r = c.loc["mcor"]
claim(f"| M. corti | 0 | 0 | 0 | 0 | 0 | {r.oncA_like_genes_total} | {r.final_union_OAF_oncA} | 0.00 | "
      f"{r.oncA_like_genes_total_per_10k_genes:.2f} |", "count table mcor")
amb = c.final_FnIII_ambiguous
claim(f"{amb['tmul']} in T. multiceps, {amb['htae']} in H. taeniaeformis, {amb['hmic']} each in H. microstoma and M. corti, "
      f"{amb['mlig']} in\n  M. lignano, {amb['hsap']} in human", "FnIII_ambiguous")
assert amb["hmic"] == amb["mcor"]
ad = c[[x for x in c.columns if x.endswith("n_exact_duplicate_proteins")]]
claim(f"T. asiatica {ad.loc['tasi'].iloc[0]} / {ad.loc['tasi'].iloc[1]}, T. multiceps {ad.loc['tmul'].iloc[0]} / "
      f"{ad.loc['tmul'].iloc[1]}, E. granulosus {ad.loc['egra'].iloc[0]} / {ad.loc['egra'].iloc[1]}", "duplicates")
tand = c[["OAF_n_in_tandem_arrays", "oncA_like_n_in_tandem_arrays"]].fillna(-1).astype(int)
claim(f"T. solium WBPS {tand.loc['tsol_wbps'].iloc[0]} / {tand.loc['tsol_wbps'].iloc[1]}, T. saginata\n    "
      f"{tand.loc['tsag'].iloc[0]} / {tand.loc['tsag'].iloc[1]}, T. asiatica {tand.loc['tasi'].iloc[0]} / "
      f"{tand.loc['tasi'].iloc[1]}, T. multiceps {tand.loc['tmul'].iloc[0]} / {tand.loc['tmul'].iloc[1]}", "tandem")
sm = c[["OAF_n_possible_split_model", "OAF_n_possible_merged_model"]]
claim(", ".join(f"{NAME[k]} {sm.loc[k].iloc[0]} / {sm.loc[k].iloc[1]}" for k in ["tsag", "tasi"]), "split/merged")

# extra species proteome
e = t("extra_species_family_counts.tsv")
tc = e[(e.tag == "tcra") & (e.level == "proteome")].iloc[0]
claim(f"T. crassiceps {tc.OAF_total} / {int(tc.OAF_canonical_small_antigen)}", "headline tcra")
claim(f"{tc.OAF_total} OAF ({int(tc.OAF_canonical_small_antigen)} canonical, {int(tc.OAF_oncA_mixed)} mixed), "
      f"{tc.oncA_like_total} oncA-like; {tc.OAF_total_per_10k_genes:.1f} OAF per 10k genes", "tcra detail")
for tag in ["hdim", "hdim_wbps", "hnan"]:
    assert e[(e.assembly_or_annotation == tag) & (e.level == "proteome")].OAF_total.iloc[0] == 0, tag

# membership changes
pm = t("proteome_family_members.tsv")
r0 = pd.read_csv(OLD / "proteome_family_members.tsv", sep="\t")
kept = pm.old_class.eq("OAF_member").sum()
claim(f"{kept} of the {len(r0)} round-0 OAF proteins remain OAF (the other {len(r0) - kept}", "kept members")
mov = t("membership_old_vs_new.tsv")
assert ((mov.old_class == "OAF_member") & (mov.family_class == "family_associated_noFnIII")).sum() == len(r0) - kept
claim(f"{len(pm) - kept} genes are added", "added members")
add = pm[pm.old_class != "OAF_member"]
claim(f"{(add.architecture == 'OAF_plus_generic_FnIII').sum()} are\n  multi-FnIII proteins", "added multi-FnIII")
claim(f"and {add.family_class.eq('OAF_oncA_mixed').sum()} are the mixed", "added mixed")
oo = add[add.architecture == "OAF_only"].old_class.value_counts()
claim(f"The other {oo.sum()} additions are OAF-only proteins: {oo['other']} were below the round-0 profile E-value threshold,\n"
      f"  {oo['profile_hit_closer_to_generic']} was rejected as closer to generic FnIII, {oo['not_in_round0_table']} was not in the round-0 table",
      "added OAF-only")
assert len(add) == (add.architecture == "OAF_plus_generic_FnIII").sum() + add.family_class.eq("OAF_oncA_mixed").sum() + oo.sum()
nt = pm.named_type_call.value_counts()
claim(f"{nt['divergent_unnamed']} of the {len(pm)} OAF genes are\n  `divergent_unnamed`; named: 45W_d2 {nt['45W_d2']}, 18K {nt['18K']},\n"
      f"  16K {nt['16K']}, EG95 {nt['EG95']}, Tso31_d2 {nt['Tso31_d2']}, 45W_d1 {nt['45W_d1']}, Tso31_d1 {nt['Tso31_d1']}, "
      f"oncB {nt['oncB']}", "named types")
cc = t("membership_wbps_gb_concordance.tsv")
claim(f"{cc.concordant.sum()} of {len(cc)} validated\n  gene pairs", "WBPS/GB concordance")
lens = mix.length
claim(f"All 24 are {lens.min()}-{lens.max()} aa", "mixed lengths")
claim(f"All {mix.orthogroup_N0.notna().sum()} that have an OrthoFinder assignment", "mixed in OG")
assert set(mix.orthogroup_N0.dropna()) == {"OG0000011"}
ctx = t("noFnIII_genomic_context.tsv").set_index("gene_id")
assert ctx.loc["TsM_000235800", "verdict"] == "independent gene"
assert "tsol_wbps:L071" in ctx.loc["TsM_000308000", "verdict"] and "tsol_wbps:L004" in ctx.loc["TsM_000501100", "verdict"]

# ---------------------------------------------------------------- genome loci (headline, §3)
cn = t("family_copy_number.tsv")
a = cn[cn.group == "OAF_all"].set_index("assembly_tag")


def loc(tag):
    r = a.loc[tag]
    return f"{r.genome_loci_total} ({r.genome_loci_complete}) + {r.genome_orf_only_fragments}"


claim("T. solium " + " / ".join(loc(x) for x in ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]), "headline T. solium loci")
claim(f"T. saginata {loc('tsag')}, T. asiatica {loc('tasi')}, T. multiceps {loc('tmul')}, E. granulosus {loc('egra')}, "
      f"E. multilocularis {loc('emul')}, H. taeniaeformis {loc('htae')}", "headline other loci")
for k in ["hmic", "mcor", "ssol"]:
    assert a.loc[k, "genome_loci_total"] == 0 and a.loc[k, "genome_orf_only_fragments"] == 0
edge = a.loc[["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"], "genome_loci_partial_contig_edge"]
claim(f"{edge.min()}-{edge.max()} OAF\n    miniprot loci per assembly lie at contig edges", "T. solium edge loci")
fl = t("family_loci.tsv")
claim(f"keeps its {len(fl)} round-0 rows, of which {int(fl.in_final_OAF_set.sum())} are OAF (`in_final_OAF_set`) and "
      f"{int((~fl.in_final_OAF_set).sum())} are not", "family_loci split")
no = t("family_loci_r1_not_OAF.tsv").family_class_r1.value_counts()
claim(f"{no['family_associated_noFnIII']} FnIII-less, {no['FnIII_ambiguous']} FnIII_ambiguous", "not OAF reasons")
fa = t("family_loci_r1_additions.tsv")
rc = fa.round0_class.value_counts()
claim(f"{len(fa)} further final-OAF loci are not rows\n    of it (`family_loci_r1_additions.tsv`; round-0 class generic_FnIII "
      f"{rc['generic_FnIII']}, weak_core_like {rc['weak_core_like']}, weak {rc['weak']})", "additions")
w = fl[(fl.assembly_tag == "tsol_wbps") & (fl.source == "miniprot")]
assert len(w) == 52 and w.in_final_OAF_set.all()
claim(f"the {((fa.tag == 'tsol_wbps') & (fa.source == 'miniprot')).sum()} further final-OAF miniprot loci of\nthe WBPS", "WBPS additions")
eg = w[["rpm_exon_egg_rep1", "rpm_exon_egg_rep2"]].fillna(0)
cy = w[[x for x in w.columns if x.startswith("rpm_exon_") and "egg" not in x]].fillna(0).max(axis=1)
# round-1 integration (summary fixes): the exon-RPM egg statements ("18 egg-expressed loci", "7 cyst-only loci") and
# the round-0 model judgement ("9 wrong exon boundaries") were replaced in SUMMARY.md by the calibrated egg evidence
# (module 06), the spliced cyst reads of the member table and the RNA-graded model comparison (WP-E); checked here.
eg_ = ROOT / "results/expression/egg_evidence_genes.tsv"
ev = pd.read_csv(eg_, sep="\t", usecols=["gene_id", "egg_rna_evidence", "spliced_frag_unique_rep1", "spliced_frag_unique_rep2"]).set_index("gene_id")
oafg = set(pm[pm.tag == "tsol_wbps"].gene_id) if "pm" in dir() else set(t("proteome_family_members.tsv").query("tag == 'tsol_wbps'").gene_id)
oc0 = ev.reindex(sorted(oafg)).egg_rna_evidence.value_counts()        # WBPS19 introns (superseded basis, quoted as old)
# final integration (review S-006, 2026-12-13): family egg statements are counted on the SELECTED gene models (coding +
# UTR introns; module 06 step 31, results/expression/r2_egg_splice_selected_models_classes.tsv)
sc = pd.read_csv(ROOT / "results/expression/r2_egg_splice_selected_models_classes.tsv", sep="\t", dtype=str,
                 keep_default_na=False)
sc = sc[sc.row_type == "gene"].set_index("gene_id")
so = sc.reindex(sorted(oafg))
assert so.egg_rna_evidence_selected_model.notna().all()
oc = so.egg_rna_evidence_selected_model.value_counts()
grp = so.gene_group_id.where(so.gene_group_id != "", pd.Series(so.index, index=so.index))
ng = grp.nunique()
g_strong = grp[so.egg_rna_evidence_selected_model == "spliced_replicated_strong"].nunique()
claim(f"of the {len(oafg)} OAF annotated gene models {oc['spliced_replicated_strong']} are\n    spliced_replicated_strong ({g_strong} genes:", "OAF egg strong")
claim(f"{oc['spliced_replicated']} spliced_replicated (TsM_000130200 TSOL16A, TsM_000955400; both\n    through a 3'-UTR intron), "
      f"{oc['spliced_one_library']} spliced in one library, {oc['no_spliced_read_multiexon']} without a spliced read and "
      f"{oc['not_assessable_single_exon']} single-exon (on the WBPS19\n    introns, superseded: {oc0['spliced_replicated_strong']} / "
      f"{oc0['spliced_replicated']} / {oc0['spliced_one_library']} / {oc0['no_spliced_read_multiexon']} / {oc0['not_assessable_single_exon']})",
      "OAF egg classes")
claim(f"the {len(oafg)} OAF annotated gene models ({ng} distinct genes): {oc['spliced_replicated_strong']} spliced_replicated_strong "
      f"({g_strong} genes), {oc['spliced_replicated']} spliced_replicated, {oc['spliced_one_library']} spliced in one library, "
      f"{oc['no_spliced_read_multiexon']} without a spliced read, {oc['not_assessable_single_exon']} single-exon", "headline OAF egg classes")
t18 = ev.loc["TsM_000390400"]
s18 = sc.loc["TsM_000390400"]
claim(f"TSOL18: {fmt(s18.egg_spliced_coding_plus_utr_unique_rep1)} / {fmt(s18.egg_spliced_coding_plus_utr_unique_rep2)} unique "
      f"spliced fragments on the coding and 3'-UTR introns of its curated 130-aa model ({fmt(s18.egg_spliced_coding_unique_rep1)} / "
      f"{fmt(s18.egg_spliced_coding_unique_rep2)} on the coding introns; sums over the collapsed copies; `spliced_replicated_strong`; "
      f"{fmt(t18.spliced_frag_unique_rep1)} / {fmt(t18.spliced_frag_unique_rep2)} on the WBPS19 introns, superseded)", "headline TSOL18 spliced")
assert s18.egg_rna_evidence_selected_model == "spliced_replicated_strong" and s18.selected_model == "curated:tsol_wbps:L050"
claim(f"spliced egg reads ({fmt(s18.egg_spliced_coding_plus_utr_unique_rep1)} / {fmt(s18.egg_spliced_coding_plus_utr_unique_rep2)} "
      f"unique fragments on\n   the coding and 3'-UTR introns of the curated model; {fmt(s18.egg_spliced_coding_unique_rep1)} / "
      f"{fmt(s18.egg_spliced_coding_unique_rep2)} on its coding introns)", "TSOL18 spliced claim 3")
mt = pd.read_csv(ROOT / "results/integrated/gene_models/family_member_table.tsv", sep="\t", low_memory=False)
e0 = (mt.egg_spliced_selected_model_rep1.astype(int) + mt.egg_spliced_selected_model_rep2.astype(int)) == 0
cz = mt[(mt.spliced_unique_non_egg_libraries_selected_model.astype(int) > 0) & e0]
claim(f"{len(cz)} member-table rows\n    ({(cz.row_type == 'gene').sum()} of them WBPS genes) have spliced reads in non-egg libraries", "cyst spliced rows")
x33 = mt[mt.gene_id == "TsM_001033600"].spliced_unique_non_egg_libraries_selected_model.astype(int).iloc[0]
claim(f"TsM_001033600 (L077; {fmt(x33)} unique\n    fragments", "TsM_001033600 cyst")
wv = pd.read_csv(ROOT / "results/integrated/gene_models/wbps_vs_curated_summary.tsv", sep="\t").set_index("comparison_set").loc["round0_set_15_complete_curated"]
claim(f"WBPS19: {wv.n_identical_models} identical to the curated (homology) model, {wv.n_differ_from_curated} differ; RNA validates the "
      f"correction at {wv.n_correction_of_WBPS_supported_by_RNA}", "15 loci headline")
claim(f"supports the WBPS model against the curated one at {wv.n_RNA_supports_WBPS_against_curated} (L021, L060, L084), contradicts both at "
      f"{wv.n_both_contradicted} (L034, L076) and part of the WBPS model at {wv.n_WBPS_supported_in_part_and_contradicted_in_part}; "
      f"{wv.n_differ_from_homology_model_only} differ without RNA evidence either way", "15 loci classes")
assert wv.loci_RNA_supports_WBPS == "tsol_wbps:L021;tsol_wbps:L060;tsol_wbps:L084" and wv.loci_both_contradicted == "tsol_wbps:L034;tsol_wbps:L076"
claim(f"Of the {wv.n_loci_compared} loci with a complete curated\n   model, {wv.n_differ_from_curated} WBPS19 models differ", "15 loci claim 5")
sup = t("locus_membership_r1_supplement.tsv")
claim(f"{len(sup)} supplementary loci", "supplementary loci")
assert (lm.family_class == "OAF_oncA_mixed").sum() == 0
iv = t("isolate_variation.tsv")
ivl = set(iv.reference_locus) | set(iv[iv.compared_assembly != "published GenBank"].compared)
assert fl.set_index("locus").reindex(sorted(ivl)).family_class_r1.eq("OAF_member").all()
claim(f"all {len(ivl)} T. solium loci it compares are OAF", "variation loci")
cpx = iv[iv.reference_tier.isin(["curated_cDNA_supported", "complete_ORF_homology_model"])]
mp = cpx[cpx.comparison_type == "Mexico_vs_Peru"]
claim(f"{fmt(mp.snv.sum())} SNVs in {fmt(mp.cds_bp_compared.sum())} bp CDS ({int(((mp.snv == 0) & (mp.indel_columns == 0)).sum())}/{len(mp)}",
      "headline isolate variation")
si = cpx[cpx.comparison_type == "same_isolate_control"]
claim(f"same-isolate control {si.snv.sum()} SNVs in {fmt(si.cds_bp_compared.sum())} bp", "same-isolate control")
bl = pd.read_csv(ROOT / "data/antigen_family/wga/baseline.tsv", sep="\t").set_index("query").snv_per_kb
claim(f"{bl['tsol_hua']:.3f} / {bl['tsol_pun']:.3f} SNV/kb (Peru vs WBPS), {bl['tsol_mex']:.3f} SNV/kb", "baseline")
rs = t("rnaseq_locus_support.tsv").set_index(["locus", "library"])
assert (rs.xs("tsol_wbps:L050").loc[lambda d: ~d.index.str.startswith("egg")].exon_rpm == 0).all()
# round-1 integration: TSOL18 intron evidence from the gene-model team's recount (35 libraries), replacing the
# module-10 egg read counts and exon RPM (not evidence in the egg libraries)
mi = pd.read_csv(ROOT / "results/integrated/gene_models/model_intron_evidence.tsv", sep="\t", low_memory=False)
mi = mi[mi.gene_id == "TsM_000390400"]
wb2 = mi[(mi.model_source == "WBPS") & (mi.intron_start == 2394)].iloc[0]
cu2 = mi[(mi.model_source == "curated") & (mi.intron_start == 2394)].iloc[0]
utr = mi[(mi.model_source == "WBPS") & (mi.intron_start == 3007)].iloc[0]
claim(f"WBPS shifts the exon-3 acceptor by {wb2.intron_end - cu2.intron_end} nt (WBPS intron {wb2.intron_start}-{wb2.intron_end} vs the curated "
      f"{cu2.intron_start}-{cu2.intron_end}). The WBPS intron has\n    {wb2.pooled_unique} unique spliced fragments", "TSOL18 acceptor shift")
claim(f"the curated intron has {fmt(cu2.pooled_unique)} (full-depth eggs {fmt(cu2.egg_full_rep1_unique)} / {fmt(cu2.egg_full_rep2_unique)})", "TSOL18 curated intron")
claim(f"3'-UTR intron 3007-3084 ({fmt(utr.pooled_unique)} unique fragments", "TSOL18 UTR intron")
# round 2 (final integration): the joint estimates of module 12 (results/read_based/r2_key_numbers.tsv; ruling 10);
# the round-1 five-library medians of copy_number_cross_library.tsv are no longer quoted
rk = pd.read_csv(ROOT / "results/read_based/r2_key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("name").value
def jl(k):
    return rk[k].replace("[", "(").replace("]", ")")         # '4.3 [3.6-5.2]' -> '4.3 (3.6-5.2)'
u18 = jl("r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N")
c16 = jl("r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N")
t31 = jl("r2read_jl__Tso31_L012_control__depth_five_libraries__continuous_N")
claim(f"TSOL18\n    unit {u18} by read depth and the Y69 read fraction across five libraries", "read-depth copies §3")
claim(f"TSOL16 contig {c16};\n    Tso31 {t31}.", "read-depth copies §3 (TSOL16, Tso31)")
claim(f"reads give TSOL18 unit {u18}, i.e. 4-5 complete units per haploid genome", "read-depth copies headline")
claim(f"and TSOL16 contig {c16} copies per haploid genome", "read-depth copies headline (TSOL16)")

# ---------------------------------------------------------------- 18K / 16K copies (§3)
cp = t("type18_type16_copies_by_species.tsv").set_index(["assembly_tag", "type"])
T4 = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
for tag in T4:
    assert cp.loc[(tag, "18K"), "n_genome_loci"] == 1 and cp.loc[(tag, "16K"), "n_genome_loci"] == 1
c18 = [int(cp.loc[(x, "18K"), "contig_lengths"]) for x in T4]
c16 = [int(cp.loc[(x, "16K"), "contig_lengths"]) for x in T4]
claim(f"on contigs of {min(c18 + c16) / 1000:.1f}-{max(c18 + c16) / 1000:.1f} kb", "headline contigs")
claim(f"{min(c18) / 1000:.1f}-{max(c18) / 1000:.1f} kb (18K) and\n    {min(c16) / 1000:.1f}-{max(c16) / 1000:.1f} kb (16K)", "contigs by type")
dd = t("type18_type16_copies_detail.tsv")
d16 = dd[dd.assembly_tag.isin(T4) & (dd.type == "16K")]
de = d16[["dist_to_contig_start", "dist_to_contig_end"]].min(axis=1)
claim(f"the 16K locus lies {de.min() / 1000:.1f}-{de.max() / 1000:.1f} kb from a contig end", "16K edge distance")
tm = cp.loc[("tmul", "18K")]
claim(f"{tm.n_genome_loci} loci labelled 18K ({tm.n_genome_loci_r0_rule} by the round-0 seed rule)", "tmul 18K")
assert tm.protein_identity_min == 1.0
claim(f"T. multiceps 16K: {cp.loc[('tmul', '16K'), 'n_genome_loci']} loci", "tmul 16K")
ta = cp.loc[("tasi", "18K")]
claim(f"T. asiatica: {ta.n_genome_loci} loci labelled 18K ({ta.n_genome_loci_r0_rule} by the round-0 seed rule)", "tasi 18K")
ar = t("type18_type16_array_structure.tsv")
a18 = ar[(ar.assembly_tag == "tmul") & (ar.type == "18K")].iloc[0]
assert a18.n_loci == 10 and a18.strands == "+++++-----" and a18.n_gap_runs == 2
inv = re.match(r"(\d+)bp@([\d.]+)%", a18.longest_inverted_self_hit)
claim(f"is {float(inv.group(2)):.1f} % identical over {fmt(inv.group(1))} bp", "tmul inverted half")
tl = t("phylogeny_tip_loci.tsv")
claim(f"the tree's {len(tl)} tips stood for {tl.n_units.sum()} units", "tips")
assert tl[tl.tip == "Tmul__Tm5G011555"].n_genes_or_loci.iloc[0] == 4

# named loci per T. solium assembly
nl = pd.concat([fl[fl.in_final_OAF_set].rename(columns={"assembly_tag": "tag", "named_type_call_r1": "nt"})[["tag", "nt"]],
                fa.rename(columns={"named_type_call": "nt"})[["tag", "nt"]]])
w45 = [int(nl[(nl.tag == x) & nl.nt.astype(str).str.startswith("45W")].shape[0]) for x in T4]
claim("45W type " + " / ".join(map(str, w45)), "45W loci per assembly")
for x in T4:
    s = nl[nl.tag == x].nt.astype(str)
    assert (s == "18K").sum() == 1 and (s == "16K").sum() == 1 and s.str.startswith("Tso31").sum() == 1, x

# ---------------------------------------------------------------- outside Taeniidae (headline, §5)
ab = t("absence_statement_by_species.tsv").set_index("tag")
NT = ["hmic", "hdim", "hnan", "dcan", "mexp", "mcor", "ssol", "sman", "smed", "mlig", "hsap", "sscr"]
assert len(NT) == 12 and set(NT) <= set(ab.index)
for k in NT:
    assert str(ab.loc[k, "n_OAF_genes"]) in ("0", "nan", "hdim:0;hdim_wbps:0", "hnan:0"), k
    assert str(ab.loc[k, "n_OAF_loci"]) in ("0.0", "nan"), k
claim(f"On all contigs the search finds {int(ab.loc['dcan', 'n_OAF_loci_including_contaminant_contigs'])} OAF and "
      f"{int(ab.loc['dcan', 'n_oncA_like_loci_including_contaminant_contigs'])} oncA-like loci", "dcan all contigs")
assert "659 contigs (2.50 Mb, 2.3 % of the assembly)" in ab.loc["dcan", "contamination_note"]
claim("659 contigs (2.50 Mb, 2.3 % of the assembly)", "dcan contamination")
claim(f"M. corti {ab.loc['mcor', 'n_oncA_like_genes']} genes and {int(ab.loc['mcor', 'n_oncA_like_loci'])} ORF-level loci, "
      f"S. solidus {int(ab.loc['ssol', 'n_oncA_like_loci'])}\n    disrupted loci", "oncA outside")
xg = e[e.level == "genome"].set_index("tag")
claim(f"T. pisiformis {xg.loc['tpis', 'OAF_total']}, T. hydatigena {xg.loc['thyd', 'OAF_total']}, T. crassiceps "
      f"{xg.loc['tcra', 'OAF_total']}", "new Taenia loci")
claim(f"arrays of\n  up to {int(xg.loc['tpis', 'OAF_largest_array'])}, {int(xg.loc['thyd', 'OAF_largest_array'])} and "
      f"{int(xg.loc['tcra', 'OAF_largest_array'])} loci", "new Taenia arrays")
dl = t("detection_limit.tsv")
fr = dl[dl.rule == "frozen_rule_r1_family_rule"]
lim = fr[(fr.source == "frozen_rule_simulation_limits")].set_index("type")
al = lim.loc["all_OAF_core"]
claim(f"90 % / 50 % recall at {al.subs_per_site_at_recall90:g} / {al.subs_per_site_at_recall50:g} substitutions per site",
      "detection limit")
claim(f"({al.identity_at_recall90:.1f} % /\n    {al.identity_at_recall50:.1f} % identity)", "detection identity")
def dec(v):
    s_ = f"{v:.3f}".rstrip("0")
    return s_ + "0" if s_.endswith(".") else s_


claim(", ".join(f"{k} {dec(lim.loc[k, 'subs_per_site_at_recall50'])}" for k in ["18K", "16K", "45W_d1", "45W_d2+Tso31", "EG95+oncB"]),
      "per-type 50 % points")
fp = fr[fr.source == "frozen_rule_false_positive"].set_index("type")
assert (fp.n_detected == 0).all()
# round 2: "0 / 2,194 generic ... reversed ... shuffled called OAF" (check "false positives") was replaced by the
# held-out specificity of r2_heldout_specificity.tsv; the 2,194 units set the floor (construction, not specificity)
hs = t("r2_heldout_specificity.tsv")
def hrow(an, sub):
    return hs[(hs.analysis == an) & hs.held_out_set.str.contains(sub, regex=False)].iloc[0]
hsi = hrow("i_leave_one_noncestode_species_out", "pooled")
hiii = hrow("iii_outgroup_gene_sets_never_used", "pooled")
hiv = hrow("iv_cestode_outside_Taeniidae_frozen", "pooled 5 non-taeniid")
hhum = hrow("i_leave_one_noncestode_species_out", "hsap")
for r_ in (hsi, hiii, hiv, hhum):
    assert str(r_.n_OAF_calls) == "0"
pc = lambda v: f"{100 * float(v):.2f}"
claim(f"0 / {fmt(hsi.n_units)} units of non-cestode species each held out of the floor derivation (one-sided 95 % upper "
      f"bound {pc(hsi.upper95)} %)", "held-out (i) headline + support 6")
claim(f"0 / {fmt(hiii.n_units)} units of five outgroup gene sets never used to build the rule ({pc(hiii.upper95)} %)", "held-out (iii) headline")
claim(f"0 / {fmt(hiii.n_units)} units of five outgroup gene sets never used ({pc(hiii.upper95)} %)", "held-out (iii) support 6")
claim(f"Non-taeniid cestode proteomes: 0 / {fmt(hiv.n_units)} units ({pc(hiv.upper95)} %;", "held-out (iv) headline")
claim(f"0 / {fmt(hiv.n_units)} units of non-taeniid\n   cestode proteomes ({pc(hiv.upper95)} %;", "held-out (iv) support 6")
claim(f"0 / {fmt(hsi.n_units)} units called OAF (upper bound {pc(hsi.upper95)} %)", "held-out (i) §5")
claim(f"floor\n    (to {int(hhum.floor_used)} bits;", "held-out (i) human floor")
claim(f"0 / {hhum.n_units} human units", "held-out (i) human units")
h200 = hrow("ii_random_half_holdout_200_splits", "200 splits")
assert h200.n_OAF_calls.startswith("median 0, max 0")
fl_ = dict(x.strip().split(":") for x in h200.floor_used.split("(")[1].rstrip(")").split(";")[1:])
claim(f"0 calls\n    in every split (floor re-derived at 30 bits in {fl_['30']} splits, 32 in {fl_['32']};", "held-out (ii)")
claim(f"0 / {fmt(hiii.n_units)} units (upper bound {pc(hiii.upper95)} %); highest OAF score {hiii.max_best_OAF_bits} bits (M. gigas)", "held-out (iii) §5")
assert hrow("iii_outgroup_gene_sets_never_used", "mgig").max_best_OAF_bits == hiii.max_best_OAF_bits
claim(f"0 / {fmt(hiv.n_units)} units (upper bound {pc(hiv.upper95)} %)", "held-out (iv) §5")
lo = fr[fr.source == "frozen_rule_leave_one_type_out"].set_index("type")
claim(", ".join(f"{k} {int(lo.loc[f'LOTO_{k}:all', 'n_detected'])} / {int(lo.loc[f'LOTO_{k}:all', 'n'])}"
                for k in ["18K", "16K", "45W_d1", "45W_d2+Tso31", "EG95+oncB"]), "LOTO")
lg = fr[fr.source == "frozen_rule_leave_one_genus_out"].set_index("type")
claim(", ".join(f"{k} {int(lg.loc[f'LOGO_{k}:all', 'n_detected'])} / {int(lg.loc[f'LOGO_{k}:all', 'n'])}"
                for k in ["Taenia"]) + ",\n    " + ", ".join(
    f"{k} {int(lg.loc[f'LOGO_{k}:all', 'n_detected'])} / {int(lg.loc[f'LOGO_{k}:all', 'n'])}" for k in ["Echinococcus", "Hydatigera"]), "LOGO")
rv = t("recall_vs_identity.tsv")
x = rv[(rv.scenario == "LOTO_18K") & (rv.target_id == "O96346")].iloc[0]
claim(f"TSOL18 scores {x.pertype_seq_bits} bits\n    (E = {x.pertype_seq_E})", "single-type profile")
ex = fr[fr.source == "frozen_rule_expected_orthologue_recall"].set_index(["type", "split"])
th = ex.loc[("all_OAF_core", "Taeniidae-Hymenolepididae")]
tmc = ex.loc[("all_OAF_core", "Taeniidae-Mesocestoididae")]
lo_, hi_ = (float(v) for v in th.predicted_recall_interval.split("-"))
claim(f"{th.expected_subs_per_site:.2f} substitutions per site (IQR {th.expected_interval})", "expected distance")
# round 2: the round-1 point values (5.1 %, IQR 0.4-28.7 %, by type, Mesocestoididae 11.1 %) were replaced by the
# recall statement with uncertainty (r2_recall_statement.tsv); each old check is replaced by the new number
rs2 = t("r2_recall_statement.tsv")
KA = "bootstrap interval, median rate (species-pair cluster bootstrap); sources: all; simulation error: binomial parametric"
KB = "prediction interval, single-pair rate; sources: all; simulation error: binomial parametric"
KI = "IQR_of_pair_rates_through_curve (not a confidence interval)"
def rrow(split, basis, kind):
    return rs2[(rs2.split == split) & (rs2.rate_basis == basis) & (rs2.level == "fnIII_unit") & (rs2.interval_kind == kind)].iloc[0]
TH, TM = "Taeniidae-Hymenolepididae", "Taeniidae-Mesocestoididae"
P0 = "all_types:within_genus_orthologues"
p0 = lambda v: f"{100 * v:.0f}"
ha, hb, hq = rrow(TH, P0, KA), rrow(TH, P0, KB), rrow(TH, P0, KI)
ma = rrow(TM, P0, KA)
claim(f"median of {ha.n_pairs} within-genus unit pairs from {ha.n_species_pairs} species pairs, range {ha.rate_ratio_range}. "
      f"Predicted recall {p0(ha.predicted_recall_point_isotonic)} % at the median rate (95 % bootstrap interval {p0(ha.lo)}-{p0(ha.hi)} %); "
      f"{100 * hq.lo:.1f}-{p0(hq.hi)} % over the inter-quartile range of pair rates (not a confidence interval); "
      f"{p0(hb.lo)}-{p0(hb.hi)} % for a homologue evolving like one randomly drawn pair. Mesocestoididae "
      f"{p0(ma.predicted_recall_point_isotonic)} % (95 % bootstrap interval {p0(ma.lo)}-{p0(ma.hi)} %)",
      "predicted recall headline (round 2; replaces 'predicted recall headline' and 'Mesocestoididae headline')")
claim(f"Predicted recall: {p0(ha.predicted_recall_point_isotonic)} % at the median rate, 95 % bootstrap interval {p0(ha.lo)}-{p0(ha.hi)} %",
      "predicted recall §5 (round 2)")
claim(f"{100 * hq.lo:.1f}-{p0(hq.hi)} % over the\n    inter-quartile range of single-pair rates (not a confidence interval); "
      f"{p0(hb.lo)}-{p0(hb.hi)} % (95 % prediction interval)", "recall IQR / prediction interval §5")
claim(f"(`p_recall_ge_0_30` {hb.p_recall_ge_0_30:.2f})", "P(recall >= 30 %)")
claim(f"would recover about {p0(ha.predicted_recall_point_isotonic)} % (95 % bootstrap interval {p0(ha.lo)}-{p0(ha.hi)} %)", "conclusion recall")
claim(f"probability of {p0(ha.predicted_recall_point_isotonic)} % (95 % bootstrap interval {p0(ha.lo)}-{p0(ha.hi)} %; {100 * hq.lo:.1f}-{p0(hq.hi)} % "
      f"over the inter-quartile range of rates; {p0(hb.lo)}-{p0(hb.hi)} % for\n  a single homologue)", "NOT-allow recall")
claim(f"median of {ha.n_pairs} pairs, IQR {ha.rate_ratio_iqr}; {ha.n_species_pairs} species pairs, range {ha.rate_ratio_range}", "rate basis §5")
bt = {k: rrow(TH, b_, KA) for k, b_ in [("16K", "16K:named_orthologue_set"), ("EG95", "EG95:within_Echinococcus_rbh"),
                                         ("Tso31", "Tso31:named_orthologue_set"), ("18K", "18K:named_orthologue_set")]}
assert bt["EG95"].n_species_pairs == 1 and bt["18K"].n_pairs == 2
claim(f"16K {p0(bt['16K'].predicted_recall_point_isotonic)} % ({p0(bt['16K'].lo)}-{p0(bt['16K'].hi)} %),\n    EG95 (within Echinococcus, one "
      f"species pair) {p0(bt['EG95'].predicted_recall_point_isotonic)} % ({p0(bt['EG95'].lo)}-{p0(bt['EG95'].hi)} %), Tso31 "
      f"{p0(bt['Tso31'].predicted_recall_point_isotonic)} % ({p0(bt['Tso31'].lo)}-{p0(bt['Tso31'].hi)} %), 18K "
      f"{p0(bt['18K'].predicted_recall_point_isotonic)} % ({bt['18K'].n_pairs} pairs)", "by-type recall (round 2)")
claim(f"Taeniidae-Mesocestoididae: {ma.expected_subs_per_site:.2f} substitutions per site, predicted recall "
      f"{p0(ma.predicted_recall_point_isotonic)} % (95 % bootstrap interval {p0(ma.lo)}-{p0(ma.hi)} %)", "Mesocestoididae (round 2)")
assert abs(ma.expected_subs_per_site - tmc.expected_subs_per_site) < 0.005
dv = t("divergence_reference_points.tsv")
rr = dv[(dv.kind == "orthologue_rate_ratio")].set_index(["type", "level"])
wg = rr.loc[("all_types:within_genus_orthologues", "fnIII_unit")]
claim(f"{wg.ratio:.2f} x faster", "rate ratio")
iq = [float(v) for v in wg.ratio_iqr.split("-")]
claim(f"median of {wg.n} pairs, IQR {iq[0]:.2f}-{iq[1]:.2f}", "rate IQR")
claim(f"({wg.ratio:.2f} x genome-wide)", "headline rate")
r18 = rr.loc[("18K:named_orthologue_set", "fnIII_unit")]
claim(f"the 18-kDa type {r18.ratio:.2f} x ({r18.n} pairs only)", "18K rate")
gw = dv[(dv.kind == "genome_wide_sco9_pair") & (dv.split == "hmic-tsol_wbps")].ml_distance_lg_g4_q50.iloc[0]
claim(f"distance ({gw} substitutions per site)", "hmic genome-wide")
nc = t("nontaeniid_OAF_like_candidates.tsv")
mc = nc[(nc.tag == "mcor") & (nc.top_class == "OAF")]
assert len(mc) == 6
claim(f"at {mc.best_OAF_bits.min():.1f}-{mc.best_OAF_bits.max():.1f} bits", "M. corti bits")
assert mc.signal_peptide_deepsig.sum() == 3
claim("six paralogues", "M. corti n")
claim("three have a DeepSig signal peptide", "M. corti SP")
best = ab.best_candidate_OAF_bits
claim(f"{best['hsap']} bits (human COL14A1", "hsap best")
claim(f"{best['mlig']} (M. lignano),\n    {best['sscr']} (pig), {best['hdim']} (H. diminuta), {best['hnan']} (H. nana), {best['hmic']} "
      f"(H. microstoma), {best['dcan']} (D. caninum ORF)", "best non-taeniid scores")
lr = t("tsol_longread_check.tsv")
assert lr[lr.source == "ENA portal API"].n_results.tolist()[0] == 0
claim(f"0 PacBio/ONT runs, {lr[lr['query'].str.contains('genomic')].n_results.iloc[0]} genomic runs", "long reads")
claim(lr.date_checked_utc.iloc[0][:10], "long-read date")

# ---------------------------------------------------------------- round 0 -> round 1 table
O7 = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
claim(" / ".join(str(c.loc[k, "round0_OAF_members"]) for k in O7) + " | " + " / ".join(str(c.loc[k, "OAF_genes_total"]) for k in O7),
      "r0->r1 OAF")
assert (c.round0_OAF_members == pd.read_csv(OLD / "proteome_family_members.tsv", sep="\t").groupby("tag").size()
        .reindex(c.index, fill_value=0)).all()
claim(" / ".join(str(c.loc[k, "round0_oncA_like"]) for k in O7) + f"; {c.loc['mcor', 'round0_oncA_like']} | " +
      " / ".join(str(c.loc[k, "oncA_like_genes_total"]) for k in O7) + f"; {c.loc['mcor', 'oncA_like_genes_total']}", "r0->r1 oncA")
ov = t("family_copy_number_old_vs_new.tsv")
ov = ov[ov.round0_subfamily == "ALL"].set_index("assembly_tag")
claim(" / ".join(str(ov.loc[k, "round0_genome_core_loci_total"]) for k in T4) + " | " +
      " / ".join(str(ov.loc[k, "final_genome_loci_total"]) for k in T4), "r0->r1 T. solium loci")
K6 = ["tsag", "tasi", "tmul", "egra", "emul", "htae"]
claim(" / ".join(str(ov.loc[k, "round0_genome_core_loci_total"]) for k in K6) + " | " +
      " / ".join(str(ov.loc[k, "final_genome_loci_total"]) for k in K6), "r0->r1 other loci")
old_cn = pd.read_csv(OLD / "family_copy_number.tsv", sep="\t")
assert old_cn[(old_cn.assembly_tag == "tmul") & (old_cn.subfamily == "OAF18")].genome_core_loci_total.iloc[0] == 13

# ---------------------------------------------------------------- further section facts
sl30 = cs[(cs.granularity == "single_linkage_30bits")].n_units.max()
assert sl30 > 5000
claim("one component of > 5,000 units", "SL 30 component")
gff = ROOT / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
import gzip
pos = {}
with gzip.open(gff, "rt") as fh:
    for l in fh:
        x_ = l.split("\t")
        if len(x_) > 8 and x_[2] == "gene":
            for gname in ("TsM_000955400", "TsM_000390400"):
                if f"gene:{gname};" in x_[8]:
                    pos[gname] = (x_[0], int(x_[3]), int(x_[4]))
assert pos["TsM_000955400"][0] == pos["TsM_000390400"][0]
gap = (pos["TsM_000955400"][1] - pos["TsM_000390400"][2]) / 1000
r955 = pm[pm.gene_id == "TsM_000955400"].iloc[0]
claim(f"TsM_000955400, {r955.length} aa, {gap:.1f} kb downstream of TSOL18 on the same contig, unit order "
      f"{r955.unit_order.replace('gen', 'generic')}", "TsM_000955400")
r066 = pm[pm.gene_id == "TsM_001066600"].iloc[0]
claim(f"TsM_001066600, {r066.length} aa", "TsM_001066600")
dc = cc[~cc.concordant]
claim(f"TSMEX_008174 ({dc.set_index('tsol_gb_gene').loc['TSMEX_008174', 'len_gb']} aa) and TSMEX_011267 "
      f"({dc.set_index('tsol_gb_gene').loc['TSMEX_011267', 'len_gb']} aa)", "GB discordant lengths")
claim(f"TsM_000085200 ({dc.set_index('tsol_wbps_gene').loc['TsM_000085200', 'len_wbps']} aa) and TsM_001169900 "
      f"({dc.set_index('tsol_wbps_gene').loc['TsM_001169900', 'len_wbps']} aa)", "WBPS discordant lengths")
sp = ctx.loc["TsM_000235800", "spliced_reads"]
r1_ = re.search(r"SRR14668032: own introns (\d+)", sp).group(1); r2_ = re.search(r"SRR14668033: own introns (\d+)", sp).group(1)
claim(f"spliced in both egg libraries ({r1_} and {r2_} reads)", "TsM_000235800 reads")
assert mix.length.min() > 450
hum = lim.loc["generic_FnIII_human"]
claim(f"(0 / {hum.n})", "human control simulation")
# round 2: reworded in §5 (the 2,194 units set the floor; reversed / shuffled units are composition controls)
assert fp.loc['reversed_OAF_oncA_reference_units', 'n'] == fp.loc['shuffled_OAF_oncA_reference_units', 'n']
claim(f"(0 called of {fp.loc['reversed_OAF_oncA_reference_units', 'n']}\n    each, `detection_limit.tsv`)", "reversed+shuffled (round 2)")
claim(f"The {fmt(fp.loc['noncestode_generic_FnIII_units', 'n'])} non-cestode generic FnIII units of round 1 set the floor", "generic negatives (round 2)")

# ---------------------------------------------------------------- round 2: boundary band (headline, §1, §5, support 1)
lv = t("r2_boundary_leave_one_unit_out.tsv")
b0 = lv[lv.analysis == "baseline_all_units"].iloc[0]
br = lv[(lv.analysis == "leave_one_unit_out") & lv.removed_units.astype(str).str.contains("TTAC_0001142401")].iloc[0]
L0, Lm, Ln = b0.L_noncestode_bits, br.L_nontaeniid_cestode_bits, br.L_noncestode_bits
assert "COL14A1" not in str(b0.join_edge_noncestode) and "Q05707" in b0.join_edge_noncestode and "MCU_013283" in br.first_nontaeniid_cestode_unit
claim(f"The first outside unit (human COL14A1) joins at {L0} bits through a single H. taeniaeformis unit that the rule itself "
      f"leaves unassigned; without that unit the M. corti group joins first ({Lm} bits), before any non-cestode unit ({Ln})",
      "boundary join levels headline")
claim(f"({Ln} bits for the first non-cestode unit, {Lm} for M. corti without it;", "boundary join levels §1")
bo_, bm_ = float(br.removed_best_OAF_bits), float(br.removed_margin)
claim(f"(OAF {bo_}, generic {bo_ - bm_:.1f} bits, margin {bm_})", "bridge unit scores")
claim(f"{int(float(br.removed_protein_len))}-aa protein", "bridge protein length")
ch = lv[(lv.analysis == "leave_one_unit_out") & (lv.changes_L_noncestode.astype(str) == "True")]
assert len(ch) == 2 and (ch.L_noncestode_bits == Ln).all() and (ch.L_nontaeniid_cestode_bits == Lm).all()
claim(f"Leave-one-unit-out** over all {(lv.analysis == 'leave_one_unit_out').sum()} boundary units", "leave-one-out n")
claim(f"M. corti MCU_013283 39-130 at {Lm} bits (via T. solium TsM_000383800 32-128), before any\n  non-cestode unit ({Ln} bits); "
      f"the floor would be {int(br.floor_ceil_L_noncestode)}, and the component would hold {ch.component_units.min()}-{ch.component_units.max()} units",
      "without the bridge")
sr_ = lv[lv.analysis.str.startswith("successive_removal_step")].sort_values("analysis")
claim("non-cestode join " + ", ".join(f"{v}" for v in sr_.L_noncestode_bits) + " bits;\n  M. corti "
      f"{sr_.L_nontaeniid_cestode_bits.iloc[1]} from step 1 on", "successive removal")
assert (sr_.L_nontaeniid_cestode_bits.iloc[1:] == Lm).all()
claim(f"free of non-taeniid units at every threshold in ({L0}, 55.0] bits", "SL band")
gr = t("r2_boundary_floor_margin_grid.tsv")
rg = gr.groupby("tag").n_OAF_genes.agg(["min", "max"])
rgs = lambda k: f"{rg.loc[k, 'min']}-{rg.loc[k, 'max']}"
TAE = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "tcra"]
lowf = gr[gr.tag.isin(TAE) & (gr.floor_bits <= 35)]
assert (lowf.groupby("tag").n_OAF_genes.nunique() == 1).all() and (gr[gr.tag.isin(TAE)].groupby(["tag", "floor_bits"]).n_OAF_genes.nunique() == 1).all()
m10 = gr[gr.tag.isin(TAE) & (gr.margin_bits == 10) & (gr.floor_bits >= 40)]
claim(f"Taenia OAF counts constant for floors {int(lowf.floor_bits.min())}-{int(lowf.floor_bits.max())} at every margin, "
      f"{int(-m10.delta_genes_vs_frozen.max())}-{int(-m10.delta_genes_vs_frozen.min())} genes lost per proteome at floors 40-50; "
      f"H. taeniaeformis {rgs('htae')} and E. granulosus {rgs('egra')} genes over the grid", "grid headline")
def g10(tag, fl):
    return int(gr[(gr.tag == tag) & (gr.margin_bits == 10) & (gr.floor_bits == fl)].n_OAF_genes.iloc[0])
claim(f"T. multiceps {g10('tmul', 32)} -> {g10('tmul', 40)}\n  and T. crassiceps {g10('tcra', 32)} -> {g10('tcra', 40)} at 40; "
      f"T. solium WBPS {g10('tsol_wbps', 32)} -> {g10('tsol_wbps', 45)} and GenBank {g10('tsol_gb', 32)} -> {g10('tsol_gb', 45)} at 45; "
      f"T. asiatica {g10('tasi', 32)} -> {g10('tasi', 50)} at\n  50; T. saginata {g10('tsag', 32)} throughout", "grid losses §1")
assert g10("tmul", 35) == g10("tmul", 32) and g10("tsol_wbps", 40) == g10("tsol_wbps", 32) and g10("tasi", 45) == g10("tasi", 32)
claim(f"Over the full grid H. taeniaeformis has {rgs('htae')} OAF genes, E. granulosus {rgs('egra')},\n  E. multilocularis {rgs('emul')}", "grid ranges §1")
claim(f"M. lignano {rgs('mlig')}", "grid M. lignano")
assert rg.loc["mcor", "max"] == 2 and g10("mcor", 28) == 2 and g10("mcor", 30) == 0
mr = t("r2_boundary_member_robustness.tsv")
m15 = mr[mr.frozen_OAF_member.astype(bool) & (mr.tag != "tcra")]
nb = m15.robustness_class.value_counts()
bt_ = m15[m15.robustness_class == "boundary"].tag.value_counts()
claim(f"{nb['robust']} of the {len(m15)} members are OAF throughout floors 28-40 x margins 5-15 ({nb['boundary']} boundary members: "
      f"H. taeniaeformis {bt_['htae']}, E. granulosus {bt_['egra']}, T. multiceps {bt_['tmul']})", "robustness headline")
claim(f"of the {len(m15)}\n  members of the 15 proteomes, {nb['robust']} are OAF at every core point and {nb['boundary']} are boundary members "
      f"(H. taeniaeformis {bt_['htae']},\n  E. granulosus {bt_['egra']}, T. multiceps {bt_['tmul']}, all `divergent_unnamed`)", "robustness §1")
assert (m15[m15.robustness_class == "boundary"].named_type_call == "divergent_unnamed").all()
claim(f"{nb['robust']} of 371 members are OAF throughout floors 28-40 x margins 5-15", "robustness support 1")
tcr = mr[mr.tag == "tcra"].robustness_class.value_counts()
claim(f"T. crassiceps {tcr['robust']} robust, {tcr['boundary']} boundary (KAL5103846.1)", "robustness tcra")
bd = mr[mr.robustness_class == "boundary"]
pts = bd.grid_points_OAF.str.split(";").apply(set)
lost40 = sum("40/10" not in p_ for p_ in pts); lost35 = sum("35/10" not in p_ for p_ in pts)
lostm15 = sum(any(f"{f}/10" in p_ and f"{f}/15" not in p_ for f in (28, 30, 32, 35)) for p_ in pts)
nflag = int((bd.integrity_flags.astype(str) != "none").sum())
assert lost40 == len(bd)
claim(f"All {len(bd)} boundary members are lost at floor 40 ({lost35} also at 35, {lostm15} also at margin 15); {nflag} of the {len(bd)} "
      "carry an integrity\n  flag", "boundary members lost / flags")
og = mr[mr.robustness_class == "outside_gained"].tag.value_counts()
claim(f"M. corti {og['mcor']} (MCU_013283, MCU_000941, only at floor 28), M. lignano {og['mlig']}", "outside gained")
ls = t("r2_boundary_low_scoring_members.tsv")
sm_ = ls[ls.row_type == "species_summary"].set_index(["tag", "threshold_bits"])
a15 = ls[ls.row_type == "all_15_proteomes"].set_index("threshold_bits")
u40, u50 = a15.loc[40.0], a15.loc[50.0]
g40, g50 = sm_.loc[("tsol_gb", 40.0)], sm_.loc[("tsol_gb", 50.0)]
n14 = int(u40.n_OAF_units - g40.n_OAF_units)
b40, b50 = int(u40.n_OAF_units_below - g40.n_OAF_units_below), int(u50.n_OAF_units_below - g50.n_OAF_units_below)
claim(f"{n14 - b40} of {n14} proteome OAF units score >= 40 bits (14 proteomes)", "lower edge headline")
claim(f"{n14 - b40} of {n14}\n   proteome OAF units score >= 40 bits", "lower edge support 1")
claim(f"{n14 - b40} of {n14} proteome OAF units score >= 40 bits ({b40} below\n  40, {b50} below 50) when the GenBank T. solium annotation is "
      f"excluded; with both T. solium annotations {int(u40.n_OAF_units - u40.n_OAF_units_below)} of {int(u40.n_OAF_units)}\n  "
      f"({int(u40.n_OAF_units_below)} below 40, {int(u50.n_OAF_units_below)} below 50)", "lower edge §1")
bel = lambda k, th: int(sm_.loc[(k, th), "n_OAF_units_below"])
claim(f"Below 40 bits: H. taeniaeformis {bel('htae', 40.0)}, E. granulosus {bel('egra', 40.0)}, T. multiceps {bel('tmul', 40.0)} units; below 50:\n  "
      f"H. taeniaeformis {bel('htae', 50.0)}, E. granulosus {bel('egra', 50.0)}, T. multiceps {bel('tmul', 50.0)}, T. solium WBPS {bel('tsol_wbps', 50.0)}, "
      f"GenBank {bel('tsol_gb', 50.0)}, T. asiatica {bel('tasi', 50.0)},\n  E. multilocularis {bel('emul', 50.0)}. All {int(u50.n_OAF_units_below)} units below 50 bits",
      "lower edge per species")
mcc = t("r2_boundary_mcorti_candidates.tsv")
mtop = mcc[mcc.top_class == "OAF"].set_index("gene_id")
assert len(mtop) == 6 and (mcc.status == "undecided_by_sequence").all() and not mtop.passes_floor_32.any()
both_fail = mtop[~mtop.passes_margin_10]
assert len(both_fail) == 3 and mtop.loc["MCU_005641", "best_other_bits"] == 0 and mtop.loc["MCU_005641", "passes_margin_10"]
mcs = (f"MCU_013283 ({mtop.loc['MCU_013283', 'best_OAF_bits']} bits, margin {mtop.loc['MCU_013283', 'margin']}) and MCU_000941 "
       f"({mtop.loc['MCU_000941', 'best_OAF_bits']}, margin {mtop.loc['MCU_000941', 'margin']}) pass the margin and miss the 32-bit floor; "
       f"MCU_005641 ({mtop.loc['MCU_005641', 'best_OAF_bits']} bits, no other hit) passes the margin only for lack of a competing class, "
       "and the other three fail both")
claim(mcs, "M. corti sequence status (headline and §5)")
assert SN.count(" ".join(mcs.split())) == 2

# ---------------------------------------------------------------- round 2: predicted structure (module 15; headline, §3, §5, §8)
SR = ROOT / "results/structure"
pf = pd.read_csv(SR / "plddt_filter_counts.tsv", sep="\t")
def conf(setn):
    d = pf[pf.set.str.startswith(setn)] if setn == "context" else pf[pf.set == setn]
    return f"{int(d.n_confident.sum())} / {int(d.n.sum())}"
nmod = len(pd.read_csv(SR / "model_quality.tsv", sep="\t"))
assert nmod == int(pf.n.sum())
cal = pd.read_csv(SR / "calibration.tsv", sep="\t").set_index("name").value
claim(f"ESMFold v1, {nmod} unit models (confident: OAF {conf('OAF')}, generic FnIII {conf('generic_FnIII')}); ESMFold vs AlphaFold DB "
      f"median TM {cal['esmfold_vs_afdb_median_TM']} ({cal['esmfold_vs_afdb_n_pairs_used']} pairs); calibration AUC {float(cal['AUC']):.3f} "
      f"({cal['n_positives_heldout_OAF']} held-out OAF vs {cal['n_negatives_heldout_generic']} held-out generic units; leave-one-type-out "
      f"{float(cal['AUC_LOTO']):.3f}, {cal['n_positives_LOTO']} units)", "structure headline")
claim(f"Confident (pLDDT >= 70): OAF {conf('OAF')},\n  generic FnIII {conf('generic_FnIII')}, oncA-like {conf('oncA_like')}, M. corti candidates "
      f"{conf('candidate_primary')}, context {conf('context')}", "structure confident sets §8")
claim(f"median TM {cal['esmfold_vs_afdb_median_TM']} over {cal['esmfold_vs_afdb_n_pairs_used']} pairs", "structure TM §8")
claim(f"AUC {float(cal['AUC']):.3f} ({cal['n_positives_heldout_OAF']} held-out OAF vs {cal['n_negatives_heldout_generic']} held-out generic units); "
      f"leave-one-type-out AUC {float(cal['AUC_LOTO']):.3f}\n  ({cal['n_positives_LOTO']} units); t_hi = {cal['t_hi']}, t_lo = {cal['t_lo']}",
      "structure calibration §8")
cu = pd.read_csv(SR / "candidate_units.tsv", sep="\t")
cp_ = cu[(cu.set == "candidate_primary") & cu.confident.astype(bool)]
cun = pd.read_csv(SR / "calibration_units.tsv", sep="\t")
neg = cun[cun.role == "negative_heldout_generic"]; pos = cun[cun.role.str.startswith("positive")]
dr = f"Delta {cp_.Delta.min():.3f} to +{cp_.Delta.max():.3f}"
claim(f"{dr}, above\n  {(neg.Delta < cp_.Delta.min()).sum()} of the {len(neg)} held-out generic units and below every OAF positive "
      f"(minimum {pos.Delta.min():.4f})", "candidate Delta §8")
assert pos.Delta.min() > cp_.Delta.max()
claim(f"generic-like ({dr.replace('Delta ', 'Delta ')})", "candidate Delta §5")
vd = pd.read_csv(SR / "verdict.tsv", sep="\t").set_index("question")
mv, ov = vd.loc["M_corti_candidates_primary"], vd.loc["oncA_like_secondary"]
assert mv.verdict == "undecided by structure" and ov.verdict == "not closer"
claim(f"{mv.n_OAF_like} OAF-like, {mv.n_generic_like} generic-like,\n  {mv.n_undecided} undecided, {mv.n_units - mv.n_confident} without a confident model", "candidate outcomes §8")
claim(f"by predicted structure {mv.n_OAF_like} of {mv.n_confident} confident units OAF-like, {mv.n_generic_like} generic-like", "candidate outcomes headline")
claim(f"{mv.n_confident} of the {mv.n_units} units have a confident model, none OAF-like and none\n    generic-like", "candidate outcomes §5")
assert mv.n_OAF_like == 0 and mv.n_generic_like == 0
wil = re.search(r"generic-like \d+/\d+ \(([\d.]+), ([\d.]+)\)", ov.basis)
claim(f"{ov.n_generic_like} of {ov.n_confident} confident units generic-like (Wilson\n  95 % {100 * float(wil.group(1)):.1f}-{100 * float(wil.group(2)):.1f} %), "
      f"{ov.n_OAF_like} OAF-like", "oncA-like structure §8")
claim(f"oncA-like units: {ov.n_generic_like} of {ov.n_confident} generic-like, {ov.n_OAF_like} OAF-like", "oncA-like structure headline")
claim(f"({ov.n_generic_like} of {ov.n_confident}\n    confident units generic-like, {ov.n_OAF_like} OAF-like; §8)", "oncA-like structure §3")
cm = vd.loc["context_mixed_architecture"]; cg_ = vd.loc["context_candidate_gene_units"]
claim(f"{cm.n_OAF_like} of {cm.n_confident} confident mixed-architecture OAF\n  units are OAF-like; the {cg_.n_generic_like} other units of the "
      "candidate genes are generic-like", "structure context §8")
assert vd.loc["context_hmic_interval", "n_confident"] == 0

# ---------------------------------------------------------------- §6 synteny
sa = t("synteny_arrays.tsv")
sg = t("synteny_groups.tsv")
SGp = sg[sg.synteny_group.str.startswith("SG")]
ng = SGp.synteny_group.nunique()
multi = (SGp.groupby("synteny_group").n_assemblies_in_group.first() >= 2).sum()
nplaced = int(sa.ref_contig.notna().sum())
claim(f"{fmt(len(sa))} arrays", "n arrays")
ts_ = [int((sa.tag == x).sum()) for x in T4]
cnt = sa.tag.value_counts()
claim(f"(T. solium {min(ts_)}-{max(ts_)} per assembly, T. saginata {cnt['tsag']}, T. asiatica {cnt['tasi']}, T. multiceps "
      f"{cnt['tmul']},\n  H. taeniaeformis {cnt['htae']}, E. granulosus {cnt['egra']}, E. multilocularis {cnt['emul']})", "arrays per assembly")
claim(f"{nplaced} placed on T. multiceps coordinates,\n  forming {ng} synteny groups, {multi} of them with arrays from >= 2 assemblies; "
      f"the other {len(sa) - nplaced} arrays stay unplaced", "placed arrays/groups")
tsa = sa[sa.tag.str.startswith("tsol")]
tpl = tsa[tsa.ref_contig.notna()]
claim(f"T. solium: {len(tpl)} of {len(tsa)} arrays ({tpl.n_loci.sum()} of {tsa.n_loci.sum()} loci) placeable", "T. solium placeable")
claim(f"of {ng} groups placed on T. multiceps coordinates", "headline groups")


def genera(v):
    v = str(v)
    return 0 if v in ("nan", "none", "") else len(v.split(";"))


gq = SGp.groupby("synteny_group").agg(o=("genera_with_OAF", "first"), n=("genera_with_oncA_like", "first"))
go = sorted(gq[gq.o.map(genera) >= 2].index); gn = sorted(gq[gq.n.map(genera) >= 2].index)
assert not set(go) & set(gn)
# round 2 (S1-28): the count is taken from positional rows only (evidence reference / strong / moderate);
# "Groups with OAF loci in >= 2 genera: 3" (all rows) is replaced by the strict count of r2_synteny_groups_positional.tsv
GP = t("r2_synteny_groups_positional.tsv").set_index("synteny_group")
assert len(GP) == ng
gp2 = sorted(GP[GP.n_genera_positional_OAF >= 2].index); ga2 = sorted(GP[GP.n_genera_OAF_all_rows >= 2].index)
gpo = sorted(GP[GP.n_genera_positional_oncA_like >= 2].index)
assert ga2 == go and gpo == gn and set(gp2) <= set(ga2)
assert all(GP.loc[g_, "genera_positional_OAF"] == "Taenia;Echinococcus" for g_ in gp2)
extra = sorted(set(ga2) - set(gp2))
assert extra == ["SG001"] and GP.loc["SG001", "Hydatigera_all_rows"].startswith("htae:inherited:2:")
hyd = GP[GP.hydatigera_rows_evidence != "no_row"]
assert not GP.hydatigera_positional.astype(bool).any()
claim(f"Groups with OAF loci at positional rows (evidence reference / strong / moderate) of >= 2 genera: {len(gp2)} ({', '.join(gp2)}; "
      f"Taenia + Echinococcus); counted over all rows {len(ga2)} ({extra[0]} adds H. taeniaeformis, inherited, 2 anchors). No\n"
      f"    group has a positional Hydatigera row ({len(hyd)} of {ng} groups have a Hydatigera row at all: SG001 and SG129 inherited,\n"
      f"    SG049 projection only). With oncA-like loci at positional rows of >= 2 genera: {len(gpo)} ({gpo[0]},", "cross-genus groups (round 2)")
assert sorted(hyd.index) == ["SG001", "SG049", "SG129"] and hyd.loc["SG049", "hydatigera_rows_evidence"] == "projection_only"
ech = lambda g_: [int(x.split(";")[1].rstrip(")")) for x in GP.loc[g_, "Echinococcus_positional_OAF"].split(");")]
e23, e129 = ech("SG023"), ech("SG129")
assert GP.loc["SG129", "Echinococcus_positional_OAF"].startswith("egra(") and len(e129) == 1
claim(f"of {ng} groups placed on T. multiceps coordinates, {len(gp2)} carry OAF loci at a positionally supported site (evidence reference / "
      f"strong / moderate) in two genera, Taenia + Echinococcus (an unnamed OAF array, {min(e23)}-{max(e23)} anchors; the T. multiceps "
      f"solitary-18K region, {e129[0]} anchors, E. granulosus only); no group has positional evidence in Hydatigera", "headline synteny (round 2)")
claim(f"the 45W/Tso31 array is shared among Taenia species ({GP.loc['SG001', 'taenia_species_positional_OAF'].replace(';', ', ')}); "
      f"{len(gpo)} group carries oncA-like loci in Taenia and E. granulosus", "headline SG001 / oncA (round 2)")
assert GP.loc["SG001", "genera_positional_OAF"] == "Taenia"
G = SGp.set_index(["synteny_group", "tag"])
g1 = G.loc["SG001"]
claim(f"T. multiceps array ({g1.loc['tmul', 'n_loci']} loci) and the T. saginata array ({g1.loc['tsag', 'n_loci']} loci) share "
      f"{g1.loc['tsag', 'max_shared_anchors_with_ref_array']} anchors", "SG001 tmul/tsag")
assert g1.loc["tsag", "order_concordance"] == 1.0 and g1.loc["tsag", "orientation"] == "same"
claim(f"(one 45W locus, {g1.loc['tsol_mex', 'max_shared_anchors_with_ref_array']} anchors)", "SG001 tsol_mex")
claim(f"(one\n    unnamed OAF locus, {g1.loc['tsol_wbps', 'max_shared_anchors_with_ref_array']} anchors)", "SG001 wbps")
assert g1.loc["tasi", "max_shared_anchors_with_ref_array"] == 2 and g1.loc["htae", "max_shared_anchors_with_ref_array"] == 2
claim("join only through 2 shared anchors", "SG001 weak")
g23 = G.loc["SG023"]
claim(f"T. multiceps {g23.loc['tmul', 'n_loci']} loci, E. granulosus {g23.loc['egra', 'n_loci']} and E. multilocularis "
      f"{g23.loc['emul', 'n_loci']} loci placed by bracketing\n    anchors ({g23.loc['egra', 'max_shared_anchors_with_ref_array']} and "
      f"{g23.loc['emul', 'max_shared_anchors_with_ref_array']} shared anchors", "SG023")
assert (g23.loc[["egra", "emul"], "placement"] == "projection_bracketed").all() and (g23.loc[["egra", "emul"], "order_concordance"] == 1.0).all()
assert sorted(g23.loc[["egra", "emul"], "max_shared_anchors_with_ref_array"]) == sorted(e23)  # headline SG023 now checked above
g129 = G.loc["SG129"]
claim(f"(three arrays, {g129.loc['egra', 'n_loci']} loci, {g129.loc['egra', 'max_shared_anchors_with_ref_array']} shared anchors, "
      f"order concordance 1.0, inverted)", "SG129 egra")
assert g129.loc["egra", "orientation"] == "inverted" and g129.loc["egra", "array_ids"].count("egra:") == 3
tmA = sa[(sa.synteny_group == "SG129") & (sa.tag == "tmul")]
assert tmA.n_18K.sum() == 1 and tmA.r0_tree_clades.astype(str).str.contains("EG95_type_r0:4").sum() == 1
claim("the 4 T. multiceps loci of clade E", "SG129 clade E loci")
ceg = sa[sa.r0_tree_clades.astype(str).str.contains("EG95_type_r0") & sa.tag.isin(["egra", "emul"])]
assert not (ceg.synteny_group == "SG129").any() and set(ceg.synteny_group) <= {"SG077", "SG078", "U001"}
g118 = G.loc["SG118"]
claim(f"Taenia + E. granulosus, {g118.loc['egra', 'max_shared_anchors_with_ref_array']} shared anchors", "SG118")
both = ((sa.n_class_OAF + sa.n_class_OAF_oncA_mixed > 0) & (sa.n_class_oncA_like > 0)).sum()
oo = ((sa.n_class_OAF + sa.n_class_OAF_oncA_mixed > 0) & (sa.n_class_oncA_like == 0)).sum()
on = ((sa.n_class_OAF + sa.n_class_OAF_oncA_mixed == 0) & (sa.n_class_oncA_like > 0)).sum()
pp = sa[sa.synteny_group.str.startswith("SG")].groupby("synteny_group").agg(o=("n_class_OAF", "sum"), m=("n_class_OAF_oncA_mixed", "sum"), n=("n_class_oncA_like", "sum"))
claim(f"{oo} arrays contain only OAF, {on} only oncA-like\n  and {both} both; of the {ng} placed groups, "
      f"{(((pp.o + pp.m) > 0) & (pp.n == 0)).sum()} contain only OAF, {(((pp.o + pp.m) == 0) & (pp.n > 0)).sum()} only oncA-like and "
      f"{(((pp.o + pp.m) > 0) & (pp.n > 0)).sum()} both", "OAF vs oncA arrays")
tp = t("synteny_type_positions.tsv")
for ty in ["18K", "16K"]:
    x_ = tp[(tp.named_type == ty) & (tp.n_loci > 0)]
    assert (x_[x_.tag != "tmul"].placements.str.contains("unplaced") & ~x_[x_.tag != "tmul"].placements.str.contains("projection|via_")).all(), ty
wb = sa[sa.tag == "tsol_wbps"]
for lc in ["L050", "L079", "L011", "L012", "L013", "L014", "L064", "L076", "L077", "L122"]:
    r_ = wb[wb.member_loci.astype(str).str.contains(f"tsol_wbps:{lc}(?:;|$)", regex=True)]
    assert len(r_) == 1 and r_.n_anchors.iloc[0] == 0 and r_.placement.iloc[0] == "unplaced", lc
e4 = sa[(sa.tag == "egra") & (sa.contig.astype(str) == "4") & (sa.synteny_group == "SG060")]
claim(f"(arrays egra:A017-A027, {e4.start.min() / 1e6:.2f}-{e4.end.max() / 1e6:.2f} Mb, {e4.n_EG95.sum()} EG95-labelled and "
      f"{e4.n_OAF_divergent.sum()} unnamed\n    OAF loci)", "EG95 chr4 array")
anc = t("synteny_anchors.tsv")
a4 = anc[(anc.tag == "egra") & (anc.contig.astype(str) == "4")]
claim(f"the last anchors on chr4 are at {a4[a4.array_id.isin(e4.array_id)].start.min() / 1e6:.2f}-{a4.end.max() / 1e6:.2f} Mb and the\n"
      f"    chromosome is {e4.contig_len.iloc[0] / 1e6:.2f} Mb long", "chr4 block")
assert a4.end.max() < e4.start.min()
eo = sa[(sa.tag == "egra") & (sa.n_EG95 > 0) & (sa.synteny_group != "SG060")]
gsz = SGp.groupby("synteny_group").n_assemblies_in_group.first()
assert (eo[eo.synteny_group.str.startswith("SG")].placement == "projection_one_sided").all()
assert all(gsz[gg_] == 1 for gg_ in eo.synteny_group if gg_.startswith("SG"))
oi = t("synteny_outgroup_intervals.tsv")
oq = oi[oi.query_kind == "synteny_group"]
hm = oq[oq.target == "hmic"].interval_status.value_counts(); mc_ = oq[oq.target == "mcor"].interval_status.value_counts()
OS = t("r2_synteny_outgroup_summary.tsv").set_index(["scope", "target"])
osh, osm = OS.loc[("all_placed_groups", "hmic")], OS.loc[("all_placed_groups", "mcor")]
assert osh.n_bracketed == hm["bracketed"] and osm.n_bracketed == mc_["bracketed"] and osh.n_interval_found == hm.get('bracketed', 0) + hm.get('one_sided', 0)
assert osm.n_beyond_contig_end == mc_[[k for k in mc_.index if 'beyond_contig_end' in k]].sum()
assert osm.n_signal_peptide_genes_bracketed_distinct == 0 and osm.bracketed_with_fnIII_domain_gene == 0 and osm.found_with_family_locus_any_class == 0 and osm.found_with_6frame_hit_ge10 == 0
claim(f"an interval was found for {osh.n_interval_found} of the {ng} groups in H. microstoma ({osh.n_bracketed} bracketed\n  group rows = "
      f"{osh.n_distinct_bracketed_intervals} distinct intervals) and for {osm.n_interval_found} in M. corti ({osm.n_bracketed} bracketed = "
      f"{osm.n_distinct_bracketed_intervals} distinct intervals, all without\n  signal-peptide gene, FnIII-like gene, family locus or hit; "
      f"{osm.n_beyond_contig_end} predicted beyond a scaffold end)", "outgroup intervals (round 2)")
assert oi.n_candidates.fillna(0).sum() == 0 and osh.found_with_family_locus_any_class == 0
assert osh.found_with_6frame_hit_ge10 == (oq[oq.target == 'hmic'].n_interval_6frame_hits_ge10bits > 0).sum()
claim(f"{osh.found_with_6frame_hit_ge10}\n  H. microstoma group intervals have a six-frame hit >= 10 bits (bracketed: {osh.bracketed_with_6frame_hit_ge10} group rows = "
      f"{osh.distinct_bracketed_with_6frame_hit_ge10} distinct intervals,\n  maximum {osh.max_6frame_bits_bracketed} bits)", "hmic 6-frame (round 2)")

# ---------------------------------------------------------------- round 2: positional absence in H. microstoma (§5, §6, headline, support 7)
PA = t("r2_synteny_positional_absence.tsv")
ph = PA[(PA.target == "hmic") & (PA.row_kind == "requested")].set_index("group")
assert (PA.interval_rederived_agrees.astype(bool)).all() and (PA.gene_list_agrees_with_table.dropna().astype(bool)).all()
claim(f"({int(PA.interval_rederived_agrees.astype(bool).sum())} / {len(PA)}\nintervals, {int(PA.gene_list_agrees_with_table.dropna().astype(bool).sum())} / "
      f"{PA.gene_list_agrees_with_table.notna().sum()} gene lists)", "re-derived intervals")
for g_ in ["SG001", "SG023", "SG129"]:
    r_ = ph.loc[g_]
    assert r_.interval_status == "bracketed" and r_.n_candidates == 0 and r_.n_genome_orf_hits == 0 and r_.n_genes_mentioned_in_family_or_candidate_tables == 0
    c_, iv_ = r_.interval.split(":"); a_, b_ = (int(v) for v in iv_.split("-"))
    hit = "none" if r_.best_interval_6frame_bits == 0 else (
        f"{r_.best_interval_6frame_bits} bits ({r_.best_interval_6frame_hit.split(':')[0]}, E = {r_.best_interval_6frame_hit.split(':')[2][2:]}, intergenic)")
    claim(f"| {g_} | {c_}:{a_:,}-{b_:,} | {r_.length_bp / 1e3:.0f} kb | {int(r_.n_anchors)} ({int(r_.n_anchors_left)} + {int(r_.n_anchors_right)}) | "
          f"{int(r_.n_genes_overlapping)} | {int(r_.n_genes_fnIII_like_signal)} | {int(r_.n_family_loci_any_class)} | {hit} | "
          f"{int(r_.structure_n_predicted)} / {int(r_.structure_n_plddt_ge70)} |", f"hmic interval row {g_}")
    assert int(r_.structure_n_predicted) == int(r_.n_genes_no_pfam_le250aa)
P3 = ph.loc[["SG001", "SG023", "SG129"]]
rng = (f"{int(P3.n_anchors.min())}-{int(P3.n_anchors.max())} anchors", f"{P3.length_bp.min() / 1e3:.0f}-{P3.length_bp.max() / 1e3:.0f} kb",
       f"{int(P3.n_genes_overlapping.min())}-{int(P3.n_genes_overlapping.max())} genes")
b6 = f"{P3.best_interval_6frame_bits.max()}"
assert P3.n_genes_fnIII_like_signal.sum() == 0 and P3.n_family_loci_any_class.sum() == 0
claim(f"the bracketed H. microstoma interval ({rng[0]}; {rng[1]}; {rng[2]}) contains\n  no family locus, no gene with an FnIII-like signal and "
      f"no six-frame hit above {b6} bits", "conclusion positional absence §5")
claim(f"the bracketed H. microstoma interval ({rng[0]}, {rng[1]}) contains no family locus and no gene with an FnIII-like signal", "headline positional absence")
claim(f"the bracketed H. microstoma interval ({rng[0]}, {rng[1]}) has no family\n   locus, no FnIII-like gene and no six-frame hit above {b6} bits", "support 7 positional absence")
claim(f"no six-frame hit\n  above {b6} bits. This is positional evidence for absence at these three positions", "§6 reading")
sp_g = IGN = t("r2_synteny_interval_genes.tsv")
spg = IGN[(IGN.target == "hmic") & IGN.signal_peptide.astype(bool)]
assert sorted(spg.group) == ["SG001", "SG001"] and int(ph.loc["SG001", "n_genes_signal_peptide"]) == 2
r1g = spg.set_index("gene_id")
claim(f"SG001 2 (HmN_003018230, {r1g.loc['HmN_003018230', 'protein_length']} aa, Pfam {r1g.loc['HmN_003018230', 'pfam'].split('(')[0]}; HmN_001020800,\n  "
      f"{r1g.loc['HmN_001020800', 'protein_length']} aa, no Pfam domain), SG023 and SG129 0", "hmic signal-peptide genes")
igs = IGN[(IGN.target == "hmic") & IGN.structure_model.notna()]
hpf = pf[pf.set == "context_hmic_interval"].iloc[0]
assert len(igs) == hpf.n == igs.no_pfam_le250aa.astype(bool).sum() == IGN[(IGN.target == "hmic")].no_pfam_le250aa.astype(bool).sum() and hpf.n_confident == 0
claim(f"the {len(igs)} interval genes without a Pfam domain and <= 250 aa are the {hpf.n}\n  `context_hmic_interval` models of module 15; none has mean "
      f"pLDDT >= 70 ({igs.structure_mean_plddt.min():.1f}-{igs.structure_mean_plddt.max():.1f})", "hmic interval structures")
ee = PA[(PA.group == "SG001") & PA.target.isin(["egra", "emul"])].set_index("target")
assert (ee.n_genes_fnIII_like_signal == 0).all() and (ee.n_family_loci_any_class == 0).all() and (ee.n_interval_6frame_hits == 0).all() and (ee.n_genome_orf_hits == 0).all()
claim(f"the E. granulosus ({ee.loc['egra', 'length_bp'] / 1e3:.0f} kb, {int(ee.loc['egra', 'n_anchors'])} anchors, {int(ee.loc['egra', 'n_genes_overlapping'])} genes) and\n  "
      f"E. multilocularis ({ee.loc['emul', 'length_bp'] / 1e3:.0f} kb, {int(ee.loc['emul', 'n_anchors'])} anchors, {int(ee.loc['emul', 'n_genes_overlapping'])} genes)",
      "Echinococcus at SG001")
e129m = PA[(PA.group == "SG129") & (PA.target == "emul")].iloc[0]
assert e129m.n_family_loci_any_class == 0 and e129m.n_genes_pfam_fn3 == 2
claim(f"E. multilocularis interval ({e129m.contig.replace('pathogen_EmW_', '')}, {e129m.length_bp / 1e3:.0f} kb, {int(e129m.n_anchors)} anchors) contains "
      f"no family locus (two genes with a Pfam fn3\n    domain)", "SG129 E. multilocularis interval")
osp = OS.loc[("groups_positional_OAF_ge1_genus", "hmic")]
assert osp.bracketed_with_candidate == 0 and osp.bracketed_with_family_locus_any_class == 0
assert osp.n_queries == (GP.n_genera_positional_OAF >= 1).sum()
claim(f"of the {osp.n_queries} groups with positional\n  OAF evidence in >= 1 genus, {osp.n_bracketed} have a bracketed H. microstoma interval "
      f"({osp.n_distinct_bracketed_intervals} distinct intervals); none contains a\n  candidate or a family locus; {osp.distinct_bracketed_with_6frame_hit_ge10} "
      f"distinct intervals ({osp.bracketed_with_6frame_hit_ge10} group rows) contain a six-frame hit of {b6}-{osp.max_6frame_bits_bracketed} bits",
      "positional groups, all intervals")
MG = t("r2_synteny_mcorti_gene_positions.tsv")
m6 = MG[MG.in_six_subthreshold.astype(bool)]
noa = list(m6[m6.n_anchor_genes_on_contig == 0].gene); ma_ = m6[m6.n_anchor_genes_on_contig > 0]
assert len(noa) == 3 and len(ma_) == 3 and (m6.mcor_intervals_on_same_contig == "none").all()
assert ma_.set_index("gene").loc["MCU_000941", "tmul_synteny_groups_within_200kb"].startswith("SG129")
assert all(PA[(PA.target == "mcor") & (PA.row_kind == "requested")].interval_status == "one_sided_beyond_contig_end")
NOA = ["MCU_013283", "MCU_013220", "MCU_014664"]  # order as quoted
assert set(noa) == set(NOA)
claim(f"three lie on scaffolds without anchor genes ({', '.join(NOA)}) and three map to other\n  positions", "M. corti six genes")

# ---------------------------------------------------------------- round 2: stable bipartitions (headline, §7, support 8)
sp_ = t("phylogeny_r1_splits.tsv"); st_ = sp_[sp_.stable == True]; pt = t("phylogeny_r1_tips.tsv")  # also read in §7 below
SB = t("r2_phylogeny_stable_bipartitions.tsv")
assert len(SB) == len(st_)
OB = SB[SB.role_set == "OAF"]
cc_ = lambda d, k: int((d.composition_class == k).sum())
nO = {k: cc_(OB, k) for k in ["species_specific", "within_Taenia_ge2_species", "Taenia+Hydatigera", "Taenia+Echinococcus",
                              "Taenia+Echinococcus+Hydatigera", "Echinococcus_ge2_species"]}
assert sum(nO.values()) == len(OB) and cc_(OB, "Echinococcus+Hydatigera") == 0
claim(f"{len(SB)} of {len(sp_)} splits stable ({len(OB)} OAF-only: {nO['species_specific']} one species, {nO['within_Taenia_ge2_species']} >= 2 Taenia "
      f"species only, {nO['Taenia+Hydatigera']} Taenia + Hydatigera, {nO['Taenia+Echinococcus+Hydatigera']} Taenia + Echinococcus + Hydatigera, "
      f"{nO['Echinococcus_ge2_species']} E. granulosus + E. multilocularis only)", "stable splits headline")
claim(f"{len(SB)} of {len(sp_)} splits are stable ({len(OB)} OAF-only): {nO['within_Taenia_ge2_species']} span >= 2 Taenia\n   species only, "
      f"{nO['Taenia+Hydatigera'] + nO['Taenia+Echinococcus+Hydatigera']} span genera ({nO['Taenia+Hydatigera']} Taenia + Hydatigera, "
      f"{nO['Taenia+Echinococcus+Hydatigera']} with all three genera), {nO['species_specific']} are species-specific, {nO['Echinococcus_ge2_species']} contain\n"
      "   the two Echinococcus species only", "stable splits support 8")
rl = SB.role_set.value_counts()
claim(f"{len(SB)} stable splits ({int(SB.ge4_tips.sum())} with >= 4 tips; {int(SB.maximal.sum())} not nested in another stable split): "
      f"{rl['OAF']} contain OAF units only, {rl['oncA-like']}\n  oncA-like units only, {rl['generic']} human generic units only; none mixes roles",
      "stable splits §7")
assert "mixed" not in rl.index and int(SB.ge4_tips.sum()) == (st_.n_tips_smaller_side >= 4).sum()
ssp = OB[OB.composition_class == "species_specific"].species_tip_counts.str.split(":").str[0].value_counts()
G4, MX = OB[OB.ge4_tips.astype(bool)], OB[OB.maximal.astype(bool)]
LAB = [("one species", "species_specific"), (">= 2 Taenia species, no other genus", "within_Taenia_ge2_species"),
       ("Taenia + Hydatigera", "Taenia+Hydatigera"), ("Taenia + Echinococcus (without Hydatigera)", "Taenia+Echinococcus"),
       ("Taenia + Echinococcus + Hydatigera", "Taenia+Echinococcus+Hydatigera"), ("E. granulosus + E. multilocularis only", "Echinococcus_ge2_species")]
for lab, k in LAB:
    first = (f"{nO[k]} (T. solium {ssp['tsol']}, H. taeniaeformis {ssp['htae']}, E. granulosus {ssp['egra']}, E. multilocularis {ssp['emul']})"
             if k == "species_specific" else f"{nO[k]}")
    claim(f"| {lab} | {first} | {cc_(G4, k)} | {cc_(MX, k)} |", f"stable table {k}")
claim(f"| total | {len(OB)} | {len(G4)} | {len(MX)} |", "stable table total")
SBi = SB.set_index("split_id")
cgs = OB[OB.composition_class.str.contains(r"\+")]
assert list(cgs.split_id) == ["S004", "S005", "S014", "S028", "S029"] and not cgs.cross_genus_synteny.str.contains("same_group").any()
claim(f"({len(cgs)}: S004 = clade E, {SBi.loc['S004', 'n_tips']} tips; S005, {SBi.loc['S005', 'n_tips']} tips; S014, S028, S029, Taenia + Hydatigera,\n  "
      f"{SBi.loc['S014', 'n_tips']} / {SBi.loc['S028', 'n_tips']} / {SBi.loc['S029', 'n_tips']} tips)", "cross-genus stable clades")
assert all(SBi.loc[s_, "composition_class"] == "Taenia+Hydatigera" for s_ in ["S014", "S028", "S029"])
assert "SG129[tmul:reference" in SBi.loc["S004", "synteny_groups"] and "SG077[egra:block_edge_only" in SBi.loc["S004", "synteny_groups"]
def sup(s_):
    r_ = SBi.loc[s_]
    return f"{r_.min_sh} / {r_.min_ufb:.0f}"
nsp = lambda s_: SBi.loc[s_, "n_species"]
assert SBi.loc["S017", "named_types_tips"] == "16K:7" and nsp("S017") == 5 and nsp("S037") == 4 and nsp("S049") == 4
claim(f"(S017: all {SBi.loc['S017', 'n_tips']} 16-kDa tips, {SBi.loc['S017', 'n_genes_or_loci']} genes/loci,\n  five Taenia species; min SH-aLRT "
      f"{SBi.loc['S017', 'min_sh']} / UFBoot {SBi.loc['S017', 'min_ufb']:.0f})", "16K stable")
claim(f"(S001: {SBi.loc['S001', 'n_tips']} tips incl. To45W,\n  TSA-9, TSO45-1A and the TSO45-4 gene AF267124; min {sup('S001')})", "45W d2 stable")
claim(f"(S037: {SBi.loc['S037', 'n_tips']} tips, four Taenia species;\n  {sup('S037')}) and the second units of Tso31 (S049: "
      f"{SBi.loc['S049', 'n_tips']} tips, four Taenia species; {sup('S049')})", "Tso31 stable")
claim(f"the 45W second units alone form a stable clade ({SBi.loc['S001', 'n_tips']} tips,\n    min {sup('S001')})", "45W d2 stable §7 below threshold")
RCC = t("r2_phylogeny_reference_clade_checks.tsv")
k18 = RCC[RCC.clade == "18K"]
assert k18.recovered.all() and not k18.meets_threshold.all()
claim(f"18-kDa recovered in {int(k18.recovered.sum())} of {len(k18)} runs (minimum UFBoot {k18.ufb.min():.0f}", "18K headline")
claim(f"(recovered in {int(k18.recovered.sum())} of {len(k18)} runs, minimum UFBoot {k18.ufb.min():.0f}, below the pre-set criterion", "18K §7")
eg5 = set(pt[pt.ref_tags.astype(str).str.contains("EG95_vaccine")].tip_id)
assert not any(any(x in s_.split(",") for x in eg5) for s_ in SB.tips)
claim(f"no stable split contains any of the {len(eg5)} EG95/EM95 tips", "EG95/EM95 not in stable splits")
onc = SB[SB.role_set == "oncA-like"]
claim(f"{cc_(onc, 'within_Taenia_ge2_species')} within Taenia, {cc_(onc, 'species_specific')} of one species; {int(onc.has_multispecies_tip.sum())} of the "
      f"{len(onc)} contain tips", "oncA-like stable splits")
oa = RCC[(RCC.clade == "OAF_all") & (RCC.n_foreign > 0)].set_index("run")
assert list(oa.index) == ["famsa_gappyout.mfp", "famsa_gt50.mfp", "muscle_gt50.mfp"]
assert oa.loc["famsa_gt50.mfp", "foreign_tips"] == oa.loc["famsa_gappyout.mfp", "foreign_tips"] == "Tasi__TASs00209g09139_158-224,Tmul__Tm4G010476_335-397"
mfr = dict(x.split(":") for x in oa.loc["muscle_gt50.mfp", "foreign_roles"].split(";"))
assert oa.loc["muscle_gt50.mfp", "foreign_tips"].count("GEN_hsap_HGNC12403") == int(mfr["generic"])
claim(f"in three runs the smallest group\n    containing all {RCC[RCC.clade == 'OAF_all'].n_anchor_tips.iloc[0]} OAF tips also contains context units - "
      f"{oa.loc['famsa_gappyout.mfp', 'n_foreign']} in FAMSA gappyout and in FAMSA gt50", "OAF position foreign tips (FAMSA)")
claim(f"{oa.loc['muscle_gt50.mfp', 'n_foreign']} in MUSCLE gt50 ({mfr['oncA-like']} oncA-like units and {mfr['generic']} human titin (TTN) FnIII units)",
      "OAF position foreign tips (MUSCLE)")
assert len(oa) == 3
for qq in ["SG001", "SG023", "SG129"]:
    r_ = oq[(oq["query"] == qq) & (oq.target == "hmic")].iloc[0]
    assert r_.interval_status == "bracketed" and r_.n_all_loci_any_class == 0 and r_.n_genome_orf_hits == 0, qq
xs = oi[(oi["query"] == "tmul:A001") & oi.target.isin(["egra", "emul"])]
assert (xs.n_all_loci_any_class == 0).all() and (xs.n_genome_orf_hits == 0).all()
og_ = t("synteny_outgroup_fn3_genes.tsv").set_index("gene")
for gname in ["MCU_013283", "MCU_013284", "MCU_013220", "MCU_014664"]:
    assert og_.loc[gname, "n_flank_anchors"] == 0, gname
assert og_.loc["MCU_000941", "tmul_synteny_groups_within_200kb"].startswith("SG129") and og_.loc["MCU_000941", "n_flank_anchors"] == 3
claim(f"({og_.loc['HmN_003039290', 'protein_length']} aa each, signal peptide, {og_.loc['HmN_003039290', 'n_cds_exons']} exons", "hmic near-candidates")



def mb(iv, nd=2):
    c_, r_ = iv.split(":")[-2:]
    a_, b_ = (int(v) for v in r_.split("-"))
    return f"{a_ / 1e6:.{nd}f}-{b_ / 1e6:.{nd}f} Mb"


ri = SGp.groupby("synteny_group").ref_interval.first()
claim(f"T. multiceps LG1 {mb(ri['SG001'])}", "SG001 interval")
claim(f"T. multiceps LG1\n    {mb(ri['SG023'], 1)}", "SG023 interval")
claim(f"T. multiceps LG5 {mb(ri['SG129'])}", "SG129 interval")
claim(f"T. multiceps LG5 {mb(ri['SG118'])}", "SG118 interval")
claim(f"chr9\n    {mb(sa[sa.array_id == 'egra:A046'].assign(iv=lambda d: '9:' + str(int(sa[sa.array_id.isin(['egra:A046', 'egra:A047', 'egra:A048'])].start.min())) + '-' + str(int(sa[sa.array_id.isin(['egra:A046', 'egra:A047', 'egra:A048'])].end.max()))).iv.iloc[0])}", "SG129 egra interval")
iv1 = oi[(oi["query"] == "tmul:A001")].set_index("target")
claim(f"E. granulosus (chr5 {mb(iv1.loc['egra', 'interval'])[:-3]} Mb)", "SG001 egra interval")
claim(f"H. microstoma (HMN_02 {mb(oq[(oq['query'] == 'SG001') & (oq.target == 'hmic')].interval.iloc[0])})", "SG001 hmic interval")
claim(f"(HMN_04 {mb(oq[(oq['query'] == 'SG023') & (oq.target == 'hmic')].interval.iloc[0])}, bracketed)", "SG023 hmic interval")

# ---------------------------------------------------------------- §7 phylogeny
pr = t("phylogeny_r1_runs.tsv")
pt = t("phylogeny_r1_tips.tsv")
role_u = pt.groupby("role").n_units.sum(); role_t = pt.role.value_counts()
claim(f"{fmt(role_u.sum())} FnIII units ({role_u['ingroup']} OAF\n  units incl. published named sequences, {role_u['context_oncA']} oncA-like and "
      f"{role_u['context_generic']} human generic FnIII context units) → {len(pt)} tips", "units to tips")
claim(f"{role_t['ingroup']} OAF tips representing {pt[pt.role == 'ingroup'].n_genes_or_loci.sum()} genes/loci, {role_t['context_oncA']} oncA-like and "
      f"{role_t['context_generic']} generic tips", "tip roles")
claim(f"{pt['flags'].astype(str).str.contains('tsol_non_primary_only').sum()} tips without a WBPS counterpart", "non-primary tsol")
exu = pd.read_csv(ROOT / "data/antigen_family/phylogeny_r1/input_final/excluded_units.tsv", sep="\t").unit_class.value_counts()
claim(f"{exu['OAF']} OAF and {exu['oncA_like']} oncA-like units", "excluded units")
mfp = pr[pr.run.str.endswith(".mfp")]
assert (mfp.model == "JTT+R5").all() and len(pr) == 7 and (pr.constant_columns == 0).all()
claim(f"{pr['columns'].min()}-{pr['columns'].max()} columns, 0 constant", "columns")
claim(f"({fmt(mfp.free_parameters.iloc[0])} free parameters, {pr.params_per_column.min():.2f}-{pr.params_per_column.max():.2f} per\n    column); "
      f"tree length {pr.tree_length.min():.1f}-{pr.tree_length.max():.1f} substitutions per site; {pr.zero_length_terminals.min()}-"
      f"{pr.zero_length_terminals.max()} zero-length terminals; {pr.n_seq_failed_composition_chi2.min()}-{pr.n_seq_failed_composition_chi2.max()} sequences fail",
      "run stats")
rf = t("phylogeny_r1_rf.tsv")
claim(f"between runs {rf.nrf.min():.3f}-{rf.nrf.max():.3f}", "nRF")
sp_ = t("phylogeny_r1_splits.tsv")
st_ = sp_[sp_.stable == True]
claim(f"Of {len(sp_)} distinct splits, {len(st_)} are stable, {(st_.n_tips_smaller_side >= 4).sum()} of them with >= 4 tips", "splits")
cs7 = t("phylogeny_r1_clade_stability.tsv")
ref = cs7[cs7.clade_kind == "reference"].set_index("clade")
assert set(ref[ref.verdict == "stable"].index) == {"16K", "EG95_type_r0", "Tsol_only_partial_r0"}
assert set(ref[ref.verdict == "recovered_in_all_runs_support_below_threshold"].index) == {"18K", "oncB", "45W_Tso31_d2"}
claim(f"the 16-kDa orthogroup ({ref.loc['16K', 'n_anchor_tips']} tips)", "16K tips")
claim(f"({ref.loc['EG95_type_r0', 'n_anchor_tips']} tips", "clade E tips")
ce = pt[pt.ref_tags.astype(str).str.contains("EG95_type_r0")]
cv = pt[pt.ref_tags.astype(str).str.contains("EG95_vaccine")]
assert not set(ce.tip_id) & set(cv.tip_id) and ce.named_types.astype(str).str.startswith("OAF_divergent").all()
assert set(ce.species) == {"tsag", "egra", "tasi", "tmul", "tsol", "htae", "emul"}
tsp = pt[pt.ref_tags.astype(str).str.contains("Tsol_only")]
claim(f"({len(tsp)} tips standing for {tsp.n_genes_or_loci.sum()} loci", "tsol partial clade")
claim(f"the 18-kDa clade ({ref.loc['18K', 'n_anchor_tips']} tips; min SH-aLRT {ref.loc['18K', 'min_sh']} /\n    UFBoot "
      f"{ref.loc['18K', 'min_ufb']:.0f}), the oncB clade (min {ref.loc['oncB', 'min_sh']} / {ref.loc['oncB', 'min_ufb']:.0f}), the 45W/Tso31 "
      f"second-unit (d2) clade (min {ref.loc['45W_Tso31_d2', 'min_sh']} / {ref.loc['45W_Tso31_d2', 'min_ufb']:.0f})", "below threshold")
nr = {k: int(ref.loc[k, "n_runs_recovered"]) for k in ["45W_Tso31", "45W_Tso31_d1", "Tso31", "EG95_vaccine_genes", "OAF_all", "oncA_N+oncA_C", "oncA_M"]}
# round 2 (S1-12): "the OAF as a whole versus the context units (4 of 7)" was removed as evidence; the foreign tips are
# checked above (OAF position foreign tips)
claim(f"the 45W/Tso31 two-domain clade ({nr['45W_Tso31']} of 7), its first-unit (d1) clade ({nr['45W_Tso31_d1']} of 7),\n    Tso31 "
      f"({nr['Tso31']} of 7), the EG95/EM95 vaccine-gene clade ({nr['EG95_vaccine_genes']} of 7), the oncA N/C", "not recovered (round 2)")
assert nr["OAF_all"] == int((RCC[RCC.clade == "OAF_all"].n_foreign == 0).sum())
assert nr["oncA_N+oncA_C"] == nr["oncA_M"] == 5
claim(f"the oncA N/C and middle-unit subclasses ({nr['oncA_M']} of 7 each)", "oncA subclasses")
sr = st_.assign(nsp=st_.species.astype(str).str.split(";").str.len())
sr = sr[(sr.nsp == 1) & (sr.n_tips_smaller_side >= 3)]
spc = sr.species.str.split(":").str[0].value_counts()
claim(f"T. solium {spc['tsol']} (nested,\n  3-{sr[sr.species.str.startswith('tsol')].n_tips_smaller_side.max()} tips), H. taeniaeformis {spc['htae']}, "
      f"E. granulosus {spc['egra']}, E. multilocularis {spc['emul']}", "species-restricted")
ftp = t("phylogeny_r1_flagged_tip_placement.tsv")
ing = set(pt[(pt.role == "ingroup") & pt["flags"].astype(str).str.contains("multi_domain_protein")].tip_id)
fq = ftp[ftp.tip_id.isin(ing)]
assert not fq.sister_named_types.astype(str).str.contains("oncA|generic").any()
stab = fq.groupby("tip_id").split_stable.apply(lambda s_: s_.astype(str).eq("True").all()).sum()
claim(f"({len(ing)} ingroup tips", "multi-domain tips")
claim(f"{stab} have a sister split stable in all runs", "multi-domain stable")
o167 = fq[fq.tip_id == "Tsol__tsol_wbps_O167_14-105"]
core3 = {"Tasi__TASs00375g10204_47-133", "Tasi__TASs00723g11229_17-108", "Tsag__TSAs00136g09226_18-109"}
assert all(core3 <= set(v.split(",")) for v in o167.sister_tips)
n5 = sum("Tmul__Tm5G011556_23-114" in v for v in o167.sister_tips)
claim(f"joined by Tm5G011556 and Tm5G011744 in {n5}", "O167 sisters")
o170 = fq[fq.tip_id == "Tsol__tsol_wbps_O170_18-114"]
assert o170.sister_tips.nunique() == 1 and o170.split_stable.astype(str).eq("True").all() and len(o170) == 7

# headline 18K T. multiceps
claim(f"{tm.n_genome_loci} loci encoding the same protein; {a18.n_loci} of them in one 5 + 5 inverted block", "headline To18")

# ---------------------------------------------------------------- hand-over
bp = t("blast_presence_rethreshold_summary.tsv")
genes = sorted({g for v in bp.union_family_genes_absent_to_present if v != "none" for g in v.split(";")})
claim(f"{len(genes)} union-family T. solium genes change from absent to present", "blast presence")
assert (bp.union_family_genes_present_to_absent == "none").all()

# ---------------------------------------------------------------- report
covered = set()
for txt in CHECKED:
    covered |= {n.rstrip(".,") for n in re.findall(r"\d[\d,.]*", txt)}
unchecked = []
for i, line in enumerate(S.splitlines(), 1):
    nums = [n for n in re.findall(r"(?<![\w.])\d[\d,.]*\d|(?<![\w.])\d(?![\w])", line)]
    rest = [n for n in nums if n.rstrip(".,") not in covered]
    if rest:
        unchecked.append((i, rest))
print(f"checks: {len(CHECKED)}, failed: {len(FAILS)}")
for f in FAILS:
    print("FAIL", f)
print(f"lines with integers not covered by a check (manual review): {len(unchecked)}")
for i, r in unchecked:
    print(f"  line {i}: {', '.join(r)}")
sys.exit(1 if FAILS else 0)
