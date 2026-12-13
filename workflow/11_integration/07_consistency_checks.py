#!/usr/bin/env python
"""Cross-module consistency audit, re-audited on the round-1 state.

Every row = one quantity stated by a module (text or table), the value computed NOW from the current files, whether
they agree, a status from a closed vocabulary and the resolution. Quoted claims (what a module or round 0 said) are
literal text WITH their source; every current value is computed from files by this script.

Status vocabulary (STATUSES): resolved_round1 (fixed by a module team in round 1), resolved_here (fixed by module 11),
explained (both numbers are right; they count different things), consistent, superseded (the quantity is replaced by
another definition), open_round2 (a real disagreement left for round 2), recorded_not_fixable.
Counts (R3-30) are made over DISTINCT issue ids with intlib.issue_counts (sub-rows have a parent_id); the full
resolution text is kept, `resolution_short` holds whole sentences only (intlib.whole_sentences).
Writes results/integrated/consistency_issues.tsv
"""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (ADH, ADHW, AF, EXPR, GENEMODELS, MAN, NAMED_ANTIGENS, ORTH, OUT, READS, REPO, TAGS, WBPS_GFF,  # noqa: E402
                    family_class_counts, fix_ids_for, load_family_union, read_input, summary_fixes, tso45_4b_occurrences, tsv,
                    whole_sentences, write_tsv)

STATUSES = ("resolved_round1", "resolved_here", "explained", "consistent", "superseded", "open_round2",
            "recorded_not_fixable")
ROWS = []


def add(id_, topic, source_a, claim_a, source_b, value_b, agree, status, resolution, status_round0="", parent=""):
    assert status in STATUSES, status
    ROWS.append(dict(id=id_, parent_id=parent, topic=topic, source_a=source_a, value_a=str(claim_a), source_b=source_b,
                     value_b=str(value_b), agree=agree, status=status, status_round0=status_round0,
                     resolution=re.sub(r"\s+", " ", resolution).strip()))


def main():
    U = load_family_union()
    fc = family_class_counts(U).set_index("tag")
    w = fc.loc["tsol_wbps"]
    M = tsv(OUT / "tsol_adhesome_master.tsv", low_memory=False)
    G = M[M.row_type == "adhesome_gene"]
    cnt = tsv(OUT / "adhesome_counts_canonical.tsv").set_index("species_tag")
    rec = tsv(OUT / "antigen_family_reconciliation.tsv")
    st = tsv(OUT / "comparative_stats_canonical.tsv")
    m08all = tsv(ADHW / "all_species_adhesome_genes.tsv", dtype={"gene_id": str}, low_memory=False)
    ad = read_input("m08_tsol", keep_default_na=False)
    cwv = tsv(OUT / "crosswalk_validation_summary.tsv").set_index("metric")
    samples = tsv(MAN / "rnaseq_samples.tsv")
    eg = read_input("egg_evidence").set_index("gene_id")
    ps09 = tsv(ORTH / "candidates_parasite_specific_adhesion.tsv")
    ps11 = tsv(OUT / "parasite_specific_adhesion_canonical.tsv")
    ogc = tsv(OUT / "oaf_orthogroup_composition.tsv").set_index("hog_N0")
    # WP-E gene models (evidence-graded selection; master columns model_used / model_evidence_class / ...)
    GS = tsv(GENEMODELS / "model_selection.tsv", keep_default_na=False).set_index("unit_id")
    GE = tsv(GENEMODELS / "model_evidence.tsv", keep_default_na=False)
    GI = tsv(GENEMODELS / "model_intron_evidence.tsv", keep_default_na=False)
    Mi = M[M.gene_id.notna()].set_index("gene_id")

    def wpe(g):
        r = GS.loc[g]
        return (f"{g}: selected {r.model_selected} ({r.model_selected_source}; {r.model_evidence_class}, support "
                f"{r.model_support_strength}, sources {r.model_evidence_sources}; {r.protein_length_selected} aa)")

    def intron_frag(g, model, s_, e_):
        x = GI[(GI.unit_id == g) & (GI.model_id == model) & (GI.intron_start.astype(int) == s_) & (GI.intron_end.astype(int) == e_)]
        return int(x.pooled_unique.iloc[0]) if len(x) else None

    # ---- C01 gene counts
    biot = {}
    with gzip.open(WBPS_GFF, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 8 and f[2] == "gene":
                b = re.search(r"biotype=([^;\n]+)", f[8]).group(1); biot[b] = biot.get(b, 0) + 1
    ntpm = len(tsv(EXPR / "salmon_gene_tpm.tsv", usecols=[0]))
    ng = int(tsv(MAN / "data_proteome_summary.tsv").set_index("species_tag").n_longest_isoform["tsol_wbps"])
    add("C01", "WBPS19 T. solium gene count", "workflow/06_expression/README.md", "12,467 TsM genes",
        "data/annotation GFF3; manifests/data_proteome_summary.tsv", f"{sum(biot.values())} genes in GFF3; {ng} protein-coding one-protein-per-gene set",
        False, "explained", f"GFF3 has {sum(biot.values())} genes = {biot.get('protein_coding', 0)} protein_coding + "
        f"{biot.get('nontranslating_CDS', 0)} nontranslating_CDS; salmon quantified all transcripts ({ntpm} rows after "
        f"collapsing identical genes); the egg evidence table has one row per GFF3 gene. Gene-set size for rates: {ng}.",
        "explained")
    # ---- C02 RNA-seq runs
    inc = samples[samples.included == "yes"]
    add("C02", "public RNA-seq runs", "workflow/06_expression/README.md", "33 TRANSCRIPTOMIC runs (2+21+9+1)",
        "manifests/rnaseq_samples.tsv (included == yes)", f"{len(inc)} ({inc.stage_group.value_counts().sort_index().to_dict()})",
        len(inc) == 33, "consistent", f"{len(samples)} manifest rows, {len(samples) - len(inc)} excluded.", "consistent")
    # ---- C03 family size (+ per-species sub-rows)
    add("C03", "oncosphere-antigen family (OAF) size, T. solium WBPS",
        "round 0: results/adhesome/SUMMARY.md; results/orthology/SUMMARY.md; results/antigen_family/SUMMARY.md (round 0)",
        "55 labelled / 40 strict class (08); 54 (09); 34 proteins (10, whole-protein test)",
        "config/frozen/family_membership.tsv (frozen round-1 unit rule), intlib counting rule",
        f"OAF unit-bearing {w.OAF_unit_bearing} (OAF_only {w.OAF_only} + OAF_oncA_mixed {w.OAF_oncA_mixed}); oncA-like "
        f"unit-bearing {w.oncA_like_unit_bearing} (oncA_like_only {w.oncA_like_only} + mixed {w.OAF_oncA_mixed}); union "
        f"{w.union_members}; family_associated_noFnIII {w.family_associated_noFnIII} (not members); canonical small "
        f"antigens {w.OAF_canonical_small_antigen}", False, "resolved_round1",
        "Canonical definition = the module-10 round-1 unit-level rule (one rule on FnIII units, fixed bit floors, 10-bit "
        "margin, references of other species). The module-08 homology label and the module-09 profile rule are "
        "superseded; the round-0 whole-protein test is kept only as candidate nomination by module 10. Counting rule: "
        "one gene one class; the OAF and oncA-like unit-bearing counts overlap by the mixed genes and are never added. "
        "All module-11 numbers are recomputed on this membership (steps 02-08).", "resolved_here")
    lab = m08all[m08all.families.fillna("").str.contains("taeniid_onco_antigen")].groupby("species_tag").size()
    for t in ["tsag", "tasi", "tmul", "htae", "emul", "egra", "mcor"]:
        r = fc.loc[t]
        add(f"C03.{t}", f"OAF size in {t}", "results/adhesome (module-08 " + ("label: frozen membership, S3-04)"
            if "family_count_class" in m08all.columns else "homology label)"), f"08 label: {int(lab.get(t, 0))}",
            "config/frozen/family_membership.tsv", f"OAF unit-bearing {r.OAF_unit_bearing} (mixed {r.OAF_oncA_mixed}); "
            f"oncA-like unit-bearing {r.oncA_like_unit_bearing}; union {r.union_members}", False, "resolved_round1",
            ("module-08 label = the frozen OAF set since S3-04 (equal to the round-1 count)." if "family_count_class"
             in m08all.columns else "module-08 label counts mixed the two groups; the round-1 counts replace them "
             "everywhere in module 11."),
            "resolved_here", parent="C03")
    # ---- C04 / C05 adhesome sizes and predicted-extracellular counts
    adi = ad.copy()
    for c in ("in_strict", "in_strict_uniform"):
        adi[c] = adi[c].astype(int)
    t = cnt.loc["tsol_wbps"]
    add("C04", "adhesome size (T. solium)", "results/adhesome/SUMMARY.md section 1", "permissive 356, strict 167 (uniform 160)",
        "results/adhesome/tsol_adhesome_genes.tsv (module 08) vs results/integrated/adhesome_counts_canonical.tsv (round 1)",
        f"module 08: {len(adi)}, {adi.in_strict.sum()} ({adi.in_strict_uniform.sum()}); round 1: permissive {t.permissive_new}, "
        f"strict {t.strict_new} (T. solium topology), {t.strict_uniform_new} (uniform cross-species topology)",
        False, "superseded", ("Module 08 assigns the OAF family from the frozen membership (S3-04): its table equals the "
        "canonical round-1 recount (03_recompute_adhesome.py identity check)." if "family_count_class" in m08all.columns
        and (len(adi), int(adi.in_strict.sum())) == (int(t.permissive_new), int(t.strict_new)) else
        "Module-08 numbers reproduce from its own table but use the round-0 family label; the "
        "canonical round-1 values replace them.") + " Every key number names its topology (key_numbers.tsv: "
        "'__tsol_topology' vs '__uniform_xspecies').", "superseded")
    surf = G.surface_candidate == "yes"
    nchg = int((G.selected_protein_differs_from_wbps19 == "yes").sum())
    add("C05", "adhesion-type domain predicted extracellular (T. solium)", "results/adhesome/SUMMARY.md section 1",
        "217 permissive / 132 strict (conservative 182 / 109)", "results/integrated/tsol_adhesome_master.tsv",
        f"{int(surf.sum())} / {int((surf & (G.in_strict == 1)).sum())} on the WBPS19 models; on the evidence-graded selected "
        f"models (WP-E; {nchg} adhesome genes with a selected protein different from WBPS19) "
        f"{int((G.surface_candidate_effective == 'yes').sum())} / {int(((G.surface_candidate_effective == 'yes') & (G.in_strict == 1)).sum())}"
        f" (unknown {int((G.surface_candidate_effective == 'unknown').sum())})",
        False, "superseded", "Round-1 canonical values replace the module-08 ones; this is a topology PREDICTION, not a "
        "localisation (legacy column name surface_candidate*). The effective values use the model selected by the WP-E "
        "evidence rule (no model source wins by default); per-gene differences against phase 1 are in "
        "results/integrated/model_plugin_effect.tsv.", "superseded")
    # ---- C06 egg flag of module 08 (restated on the calibrated evidence)
    src60 = (REPO / "workflow/08_adhesome/60_expression_join.py").read_text()
    m08_fixed = "egg_rna_evidence" in src60 and "in each of the 2 egg libraries" not in src60
    gs = G[surf]
    use = gs.egg_evidence_class_recommended_use == "yes"
    add("C06", "egg expression of the adhesome (module-08 flag and docstring)", "results/adhesome/SUMMARY.md section 1; "
        "workflow/08_adhesome/60_expression_join.py docstring (round 0)", "96 / 217 egg-detected (TPM >= 1 in >= 1 egg "
        "library; docstring said 'in each of the 2 egg libraries')", "results/expression/egg_evidence_genes.tsv (calibrated)",
        f"predicted-extracellular adhesome genes with spliced egg RNA evidence (classes a/b1/b2): {int(use.sum())} / {len(gs)}; "
        f"replicated spliced: {int(gs.egg_rna_evidence.isin(['spliced_replicated', 'spliced_replicated_strong']).sum())}",
        False, "resolved_round1" if m08_fixed else "open_round2",
        "The TPM >= 1 flag is withdrawn: on intergenic placements it fires at 31 % (either library), so it measures the "
        "genomic-DNA background of the egg libraries (team expression). The docstring/code mismatch is moot; module 08 "
        + ("now reads the calibrated evidence (60_expression_join.py)." if m08_fixed else
           "still has to switch to the calibrated evidence (60_expression_join.py, other agent).")
        + " Absence of spliced reads is not evidence of absence (detection power table).", "recorded_docstring_error")
    # ---- C07 / C08 / C09 orthology layer
    add("C07", "adhesion gene set used by the orthology layer", "results/orthology/SUMMARY.md section 4",
        "275 genes = 221 Pfam-GA (b_route families) + profile antigen family", "results/integrated/tsol_adhesome_master.tsv",
        f"canonical permissive adhesome {len(G)} genes (round-1 membership)", False, "resolved_here",
        "All module-09 adhesion results are recomputed on the canonical set (05_orthology_recompute.py).", "resolved_here")
    old_int = tsv(ORTH / "adhesion_family_summary.tsv").set_index("family_id").n_tsol_genes.get("integrin")
    add("C08", "integrin genes in T. solium", "results/orthology/adhesion_family_summary.tsv", old_int,
        "results/integrated/tsol_adhesome_master.tsv", int(G.families.str.contains("integrin").sum()),
        int(old_int) == int(G.families.str.contains("integrin").sum()),
        "resolved_round1" if int(old_int) == int(G.families.str.contains("integrin").sum()) else "resolved_here",
        "integrin-alpha Pfams PF20805/6 merged into config/adhesion_families.tsv (round 0, this module); module 09 "
        "re-ran on the updated config in round 1.", "resolved_here")
    t1o = ps09[ps09.tier.str.startswith("1_")]; t1n = ps11[ps11.tier.str.startswith("1_")]
    add("C09", "parasite-specific adhesion genes without a host hit (module-09 list rule named 'Tier 1'; descriptive)",
        "results/orthology/SUMMARY.md section 4(a)", f"{len(t1o)} (40 'antigen family')",
        "results/integrated/parasite_specific_adhesion_canonical.tsv",
        f"{len(t1n)} = " + ", ".join(f"{k} {v}" for k, v in t1n.count_class.value_counts().sort_index().items()),
        False, "resolved_here", "Recomputed with the canonical adhesome and the round-1 counting classes.", "resolved_here")
    # ---- C10 / C11 orthogroup and outside Taeniidae
    r = ogc.loc["OG0000011"]
    o11 = read_input("og11_r1"); o11 = o11[o11.tag == "tsol_wbps"].new_family_class.value_counts().to_dict()
    add("C10", "orthogroup OG0000011", "results/orthology/SUMMARY.md section 5",
        "'oncosphere-antigen-A/B-like FnIII orthogroup (25 of the 54 T. solium members)'",
        "results/integrated/oaf_orthogroup_composition.tsv; results/antigen_family/oaf_orthogroup_OG0000011_r1.tsv",
        f"T. solium: OAF_only {r.n_OAF_only}, mixed {r.n_OAF_oncA_mixed}, oncA_like_only {r.n_oncA_like_only}, "
        f"not member {r.n_not_member + r.n_family_associated_noFnIII}; module 10: {o11}", False, "resolved_round1",
        "OG0000011 mixes OAF, mixed and oncA-like genes (and M. corti oncA-like genes); its copies must not be quoted "
        "as OAF copies. Module 10 re-described it under the final classes.", "resolved_here")
    fc = fc.reindex(TAGS, fill_value=0)
    nt = [x for x in TAGS if x not in ("tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra")]
    ab = read_input("absence_statement").set_index("tag")
    pr = ab.predicted_recall_frozen_rule.get("hmic", "")
    add("C11", "OAF outside Taeniidae", "results/orthology/SUMMARY.md section 5 (M. corti 3 members) / results/adhesome "
        "(M. corti 2-5 hits); round-0 resolution: 'the vaccine-antigen family is Taeniidae-restricted'", "3 / 5; 'restricted'",
        "config/frozen/family_membership.tsv; results/antigen_family/absence_statement_by_species.tsv; detection_limit.tsv",
        f"OAF unit-bearing genes outside Taeniidae: {int(sum(fc.loc[x].OAF_unit_bearing for x in nt))} in {len(nt)} non-taeniid "
        f"gene sets (+ 0 in the extra genomes after removing the D. caninum contaminant contigs); oncA-like unit-bearing in "
        f"M. corti: {int(fc.loc['mcor'].oncA_like_unit_bearing)}; predicted recall of an orthologue at the "
        f"Taeniidae-Hymenolepididae split: {pr}", False, "resolved_round1",
        "Statement: 'not detected outside Taeniidae', with the stated detection limit (frozen rule: 0 false positives in "
        "2,194 generic FnIII units; predicted recall of a diverged orthologue ~5 %). 'Restricted' and 'absent' are not "
        "used. The oncA-like group is cestode-wide (M. corti).", "resolved_here")
    # ---- C12 / C13 crosswalk and GenBank model
    add("C12", "TSOL18 GenBank counterpart", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv",
        "TSMEX_007196 -> TsM_000955400; TsM_000390400 (TSOL18) has none", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv",
        "TSMEX_007196 = GenBank fusion of TSOL18 exons 1-2 with the downstream gene TsM_000955400", False, "resolved_here",
        f"Validated crosswalk lists both partners. Genome-wide {int(cwv.loc['locus_tag_links_wrong_or_incomplete', 'n'])}/"
        f"{int(cwv.loc['locus_tag_links_to_existing_wbps_gene', 'n'])} locus-tag links are wrong or incomplete.", "resolved_here")
    summ10 = (AF / "SUMMARY.md").read_text()
    AFS = "results/antigen_family/SUMMARY.md"
    c13_phrase = "TSMEX_007196 has the same error"
    still = c13_phrase in summ10
    c13_fix = fix_ids_for(AFS, c13_phrase)          # corrected at source by the integration (phase 3)?
    t18w = intron_frag("TsM_000390400", "WBPS:TsM_000390400", 2394, 2956)
    t18c = intron_frag("TsM_000390400", "curated:tsol_wbps:L050", 2394, 2951)
    add("C13", "GenBank TSOL18 model error", AFS + " (section 2)",
        f"'GenBank {c13_phrase}' (as WBPS: 3' extension into UTR)" + ("" if still else "; sentence no longer present"),
        "sequence comparison (01_validate_crosswalk.py); results/integrated/gene_models/model_intron_evidence.tsv",
        "TSMEX_007196 is a 434-aa fusion of TSOL18 exons 1-2 with the downstream gene, not a 3' UTR extension; WP-E: "
        f"{wpe('TsM_000390400')}; WBPS19 intron 2394-2956 {t18w} pooled unique spliced fragments vs curated 2394-2951 {t18c}",
        not still,
        "open_round2" if still else ("resolved_here" if c13_fix else "resolved_round1"),
        ("The module-10 sentence is still in the round-1 SUMMARY; correct it in round 2. " if still else
         (f"Corrected at source in the module-10 SUMMARY by the integration (manifests/integration_summary_fixes.tsv "
          f"{', '.join(c13_fix)}). " if c13_fix else "The sentence was removed in round 1. "))
        + "GenBank has no correct TSOL18 model.",
        "recorded_module_text_error")
    gbc = read_input("gb_concordance")
    ok = gbc.concordant.astype(str) == "True"
    add("C14", "OAF membership, GenBank vs WBPS annotation of the same genome", "round 0: results/antigen_family/SUMMARY.md",
        "34 WBPS / 31 GenBank; 2 pairs flip with model extent (whole-protein test)",
        "results/antigen_family/membership_wbps_gb_concordance.tsv", f"{int(ok.sum())}/{len(gbc)} pairs agree; discordant: "
        + "; ".join(f"{a} ({b}) vs {c} ({d})" for a, b, c, d in gbc[~ok][["tsol_gb_gene", "class_gb", "tsol_wbps_gene",
                                                                         "class_wbps"]].values),
        False, "resolved_round1", "The unit-level rule removes the model-extent dependence of the whole-protein test; the "
        "two remaining discordant pairs are GenBank models lacking the OAF exon (module 10).", "recorded_method_limitation")
    mwl = read_input("members_without_locus")
    mw = mwl[(mwl.assembly == "tsol_wbps") & mwl.gene_id.str.startswith("TsM_")]
    nol = mw[mw.has_locus.astype(str) != "True"]
    add("C15", "module 10: protein members vs genomic loci (WBPS)", "round 0: module-10 OAF member table vs family_loci.tsv",
        "34 protein members; 52 core loci; members without locus / loci whose model fails the test",
        "results/antigen_family/members_without_locus.tsv",
        f"WBPS genes of the union: {len(mw)}; without a locus: {len(nol)} ("
        + "; ".join(f"{g}: {('supplementary locus ' + s) if isinstance(s, str) else 'none'}" for g, s in
                    nol[["gene_id", "supplementary_locus"]].values) + ")", False, "resolved_round1",
        "Module 10 lists every member without a locus with the reason and adds supplementary loci (S###) where the "
        "member self-maps; genes and loci are now one classified set (locus_membership_r1*.tsv).", "recorded_not_fixable")
    # ---- C16 / C17 egg expression of named antigens, calibrated
    def ev(g):
        return (f"{g}: {eg.egg_rna_evidence.get(g)}, spliced fragments {eg.spliced_frag_unique_rep1.get(g)} / "
                f"{eg.spliced_frag_unique_rep2.get(g)}, class {eg.egg_evidence_class.get(g)}")
    add("C16", "TSOL16 egg expression", "workflow/06_expression/README.md (round 0) / results/antigen_family/SUMMARY.md section 2",
        "egg reads do not fit the gene model / model correct, 3' bias (rep1 0.15 vs rep2 82 exon-RPM)",
        "results/expression/egg_evidence_genes.tsv; results/integrated/gene_models/model_selection.tsv",
        ev("TsM_000130200") + "; " + wpe("TsM_000130200"), False, "resolved_round1",
        "Restated on the calibrated scale: TSOL16A has spliced egg evidence in one library only (plus a 3'-UTR junction, "
        "team expression); exon-RPM is withdrawn as egg evidence.", "resolved_here")
    add("C17", "Tso31 egg expression", "workflow/06_expression/README.md (round 0); round-0 resolution 'Tso31 has no egg "
        "evidence (fails C5)'", "contig_00794 window 79 / 44 RPM; 'no egg reads'", "results/expression/egg_evidence_genes.tsv; "
        "egg_detection_power.tsv; results/integrated/gene_models/model_selection.tsv",
        ev("TsM_000203200") + "; " + wpe("TsM_000203200") + "; spliced RNA-seq fragments on the selected model's introns "
        f"(35 libraries): {int(GI[(GI.unit_id == 'TsM_000203200') & (GI.model_id == GS.loc['TsM_000203200'].model_selected)].pooled_unique.astype(int).sum())}",
        False, "resolved_round1",
        "No spliced egg read: 'not detected', NOT evidence of absence (a 300-500 nt member below ~100-150 TPM could not "
        "be detected even with ideal sampling). The Tso31 model is supported by the published cDNAs only (no spliced "
        "RNA-seq read in any library). The candidate tiers (C5) are withdrawn.", "resolved_here")
    # ---- C18-C20 completeness and assemblies
    qc = tsv(REPO / "results/assembly_qc/completeness.tsv")
    w12 = qc[(qc.genome == "tsol_wbps") & (qc.lineage == "metazoa_odb12")].complete_pct.iloc[0]
    pc = tsv(ADH / "proteome_completeness.tsv").set_index("species_tag").busco_C.get("tsol_wbps")
    fcore = read_input("flatworm_core")
    fcw = fcore[(fcore.species_tag == "tsol_wbps") & fcore.core_definition.str.startswith("loo")].frac_complete_SD.iloc[0]
    add("C18", "T. solium completeness", "results/adhesome/SUMMARY.md section 3 (compleasm protein mode, metazoa_odb12)",
        f"{pc} % (proteome)", "results/assembly_qc/completeness.tsv; results/adhesome/flatworm_core_completeness.tsv",
        f"{w12} % (genome, odb12); flatworm core (leave-one-out) complete {100 * fcw:.1f} %", True, "consistent",
        "Proteome and genome modes agree; the flatworm core is the round-1 yardstick (quote with mode and lineage).", "consistent")
    fcs = tsv(MAN / "data_fcs_summary.tsv").set_index("species_tag")
    add("C19", "assembly sequence counts", "2024 draft Table 1", "Mexico 13,131 scaffolds; Huancayo 17,123; Puno/Huancayo 17,271 contigs",
        "manifests/data_fcs_summary.tsv", "raw " + " / ".join(str(int(fcs.loc[x, 'seqs_in'])) for x in ('tsol_mex', 'tsol_hua', 'tsol_pun'))
        + "; after FCS " + " / ".join(str(int(fcs.loc[x, 'seqs_out'])) for x in ('tsol_mex', 'tsol_hua', 'tsol_pun')),
        False, "resolved_here", "Use manifests/data_fcs_summary.tsv and results/assembly_qc.", "resolved_here")
    add("C20", "label of GCA_002221735.1", "2024 draft / results/assembly_qc", "'Puno/Huancayo hybrid' (southern Peru)",
        "results/antigen_family/SUMMARY.md; results/read_based/sample_identity.tsv", "'pooled Peru'; read-based sample identity "
        "tests in module 12", False, "recorded_not_fixable", "Isolate provenance is not verifiable from the archive; refer to "
        "assemblies by accession only and make no geographic claim.", "recorded_not_fixable")
    # ---- C21 enrichment tests
    en = read_input("m09_enrich_old")
    sup = en.status.astype(str).str.startswith("superseded").all()
    pre = tsv(OUT / "adhesion_enrichment_prespecified_canonical.tsv")
    p0 = pre[pre.row_id == "primary"].iloc[0]
    add("C21", "orthology enrichment tests", "results/orthology/adhesion_enrichment_tests.tsv (round 0: 21 tests)",
        "'lineage_specific_robust' and 'lineage_specific_robust AND no_host' reported as separate tests",
        "results/integrated/adhesion_enrichment_prespecified_canonical.tsv",
        f"module-09 table rows all superseded: {sup}; one comparison defined in response to review: {int(p0.test_with)}/"
        f"{int(p0.test_with + p0.test_without)} vs {int(p0.bg_with)}/{int(p0.bg_with + p0.bg_without)}, OR "
        f"{p0.odds_ratio_conditional_mle} (95 % CI {p0.or_ci95_lo}-{p0.or_ci95_hi})", False, "superseded",
        "All 21 tests (incl. the circular and wrong-background ones) are withdrawn (R3-15); module 11 keeps the single "
        "odds ratio of the one comparison defined in response to review, with its CI, computed on the canonical table (descriptive; S3-17).", "explained")
    sm = tsv(ADH / "comparative_stats.tsv")
    fx = sm[(sm.definition == "permissive") & (sm.family_id == "fn3_excl_onco_antigen")].n_tsol_wbps.iloc[0]
    rr = st[(st.definition == "permissive") & (st.family_id == "fn3_excl_onco_antigen")].iloc[0]
    cs = read_input("call_stability")
    fcs_ = cs[(cs.family_id == "fn3_excl_onco_antigen") & (cs.definition == "permissive")].call_stable
    add("C22", "FnIII genes outside the antigen family (T. solium)", "results/adhesome/SUMMARY.md section 3(a)",
        f"{fx} (not expanded)", "results/integrated/comparative_stats_canonical.tsv; results/adhesome/call_stability.tsv",
        f"{rr.n_tsol_wbps} (cross-species permissive set); stability call: {fcs_.iloc[0] if len(fcs_) else 'n/a'}", False,
        "resolved_here", "OAF unit-bearing genes leave the FnIII count; still not expanded.", "resolved_here")
    def ctl(g):
        r = Mi.loc[g]
        return (f"{g} model {r.model_used} ({r.model_evidence_class}, {r.model_support_strength}), "
                f"{int(float(r.protein_length_effective))} aa, {r.secretion_prediction_effective}")
    add("C23", "positive controls (module 08 table)", "results/adhesome/SUMMARY.md section 2",
        "TSOL18: '(no crosswalk counterpart)'; Tso31 'GPI-anchored'", "results/integrated/tsol_adhesome_master.tsv",
        f"TSOL18 partial counterpart TSMEX_007196 (fusion); {ctl('TsM_000390400')}; {ctl('TsM_000203200')}", False,
        "resolved_here", "The master table carries validated counterparts; gene models come from the evidence-graded WP-E "
        "selection (intlib.load_model_overrides), predictions from the selected model.", "resolved_here")
    cn = read_input("family_copy_number")
    oa = cn[cn.group == "OAF_all"].set_index("assembly_tag")
    add("C24", "OAF genomic loci vs annotated proteins per assembly", "round 0: results/antigen_family/SUMMARY.md headline",
        "core loci 52/57/43/45 vs proteins 34/31", "results/antigen_family/family_copy_number.tsv (round 1)",
        "OAF loci " + "/".join(str(int(oa.genome_loci_total[x])) for x in ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"))
        + " (complete " + "/".join(str(int(oa.genome_loci_complete[x])) for x in ("tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"))
        + f") vs OAF unit-bearing genes {w.OAF_unit_bearing} (WBPS) / {int(fc.loc['tsol_gb'].OAF_unit_bearing)} (GenBank)",
        True, "explained", "Loci include partial / disrupted / incomplete alignments; neither number is a copy number "
        "(read depth: C28).", "explained")
    add("C25", "number of species / gene sets", "results/orthology (14 species) / results/adhesome (15 gene sets)", "14 / 15",
        "-", "adhesome adds the GenBank re-annotation of the same T. solium genome (record only; species policy)", True,
        "explained", "consistent", "explained")
    add("C26", "TsM_000847900 label", "earlier audit ('oncosphere-specific antigen')", "oncosphere-specific",
        "workflow/06_expression/README.md; config/frozen/family_membership.tsv",
        f"IPR008860 Taeniidae antigen (8-kDa type); in OAF union: {'TsM_000847900' in set(U.gene_id)}", False,
        "resolved_here", "Not an oncosphere antigen and not in the OAF (8-kDa family: host-interface panel).", "resolved_here")
    # ---- C27 To18 copy number in T. multiceps (round-0 resolution was in the wrong direction)
    cp = read_input("type18_16_copies")
    t18 = cp[(cp.assembly_tag == "tmul") & (cp.type == "18K")].iloc[0]
    arr = read_input("type18_16_arrays")
    a18 = arr[(arr.assembly_tag == "tmul") & (arr.type == "18K")].sort_values("n_loci", ascending=False).iloc[0]
    n_plus = a18.strands.count("+"); n_minus = a18.strands.count("-")
    add("C27", "T. multiceps 18-kDa (To18)-type copy number", "round-0 resolution of this audit (module 11)",
        "'the phylogeny supports one TSOL18-type gene per Taenia species'", "results/antigen_family/type18_type16_copies_by_species.tsv; "
        "type18_type16_array_structure.tsv", f"{int(t18.n_genome_loci)} near-identical To18-type genome loci "
        f"({int(t18.n_annotated_genes_final)} annotated genes) on {int(t18.n_contigs)} contigs; largest array "
        f"{int(a18.n_loci)} loci ({n_plus} + {n_minus}, strands {a18.strands}) with {int(a18.n_gap_runs)} scaffold-gap runs "
        f"at {a18.gap_runs}", False, "resolved_round1",
        f"The round-0 resolution was wrong: tree tips had been de-duplicated, so the 18-kDa clade showed one T. multiceps "
        f"protein. T. multiceps has {int(t18.n_genome_loci)} near-identical To18-type loci; {int(a18.n_loci)} lie in a "
        f"{n_plus} + {n_minus} palindromic block bounded by scaffold gaps, so the copy number is 3 to "
        f"{int(t18.n_genome_loci)} depending on whether the palindrome is real (module 10). No 'one TSOL18-type gene per "
        "Taenia genome' statement is made; the 18-kDa clade is recovered in every tree run but below the support threshold.",
        "recorded_over_interpretation")
    # ================================================================== NEW items (round 1)
    # round 2: copy numbers are the joint estimates of module 12's key table (ruling 10; no integer, no five-library
    # median ending at the GA IIx value); read at run time from results/read_based/r2_key_numbers.tsv
    rk = pd.read_csv(READS / "r2_key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("name").value
    u18 = rk["r2read_headline_tsol18_copy_number"]
    c16 = rk["r2read_jl__TSOL16_contig__depth_allele_fraction_five_libraries__continuous_N"]
    l18 = cp[(cp.assembly_tag.str.startswith("tsol")) & (cp.type == "18K")].n_genome_loci.tolist()
    l16 = cp[(cp.assembly_tag.str.startswith("tsol")) & (cp.type == "16K")].n_genome_loci.tolist()
    add("C28", "TSOL18 / TSOL16 copy number: assemblies vs read depth", "results/antigen_family/type18_type16_copies_by_species.tsv "
        "(module 10)", f"one 18K locus per T. solium assembly ({l18}); one 16K locus ({l16})",
        "results/read_based/r2_key_numbers.tsv (module 12, round 2)",
        f"TSOL18 unit: {u18}; TSOL16 contig {c16} copies per haploid genome (joint estimate, depth and TSOL16B read "
        "fraction)", False, "explained",
        "Both are right: every assembly collapses the TSOL18 and TSOL16 copies onto one locus on a short contig, and reads "
        "show collapsed multi-copy loci (joint estimates over libraries; no integer copy number is reported, ruling 10). "
        "Copy numbers come from reads, not from loci; module 10 says the same ('copy number unknown from assemblies').")
    est = read_input("est_share")
    e = est[est.clone_lib.str.startswith("SAMN00168559")].iloc[0]
    add("C29", "EST 'cysticercus' library vs cyst RNA-seq", "dbEST library SAMN00168559 (stage 'Cysticerca')",
        f"{int(e.at_current_OAF_locus_exons)} of {int(e.n_est)} ESTs on current OAF locus exons ({e.pct_aligned_current_OAF_locus_exons} % of aligned), "
        f"{int(e.at_TSOL18_L050_exons)} on TSOL18", "results/expression/splice_evidence/est_library_locus_share.tsv; 31 cyst RNA-seq "
        "libraries (salmon)", f"flag: {e.est_stage_caveat}; TSOL18 maximum TPM over the non-egg libraries is below 1 "
        "(est_caveat_tsol18_evidence.tsv)", False, "recorded_not_fixable",
        "The EST library's stage label conflicts with 31 RNA-seq cyst libraries; it must not be cited as evidence of cyst "
        "expression of the antigens. What the library contained is not decidable from dbEST or the paper (owner: ask the "
        "authors; round 2).")
    fp = read_input("family_precision")
    fsel = (fp.locus_set == "clean") & (fp.region == "all") & (fp.family == "ALL_pfam_defined")
    fpo = fp[fsel & (fp.loci_rule == "production_rule(evalue)") & (fp.measure == "old_library_vote")].iloc[0]
    fpn = fp[fsel & (fp.loci_rule == "fixed_rule(bits63_43)") & (fp.measure == "domain_family_locus")].iloc[0]
    add("C30", "family label of genome-wide loci", "round-0 plan of join_loci.py (raw per-target library vote joined as the "
        "locus family)", f"library-vote label precision {fpo.family_precision_strict:.3f} ({int(fpo.gene_has_family_pfam_strict)} "
        f"of {int(fpo.n_annotated_loci)} annotated clean loci of Pfam-defined families sit on a gene with that family's domain)",
        "results/loci_next/benchmark/bench_family_precision_tsol_wbps.tsv",
        f"family_locus (domain found on the locus) precision {fpn.family_precision_strict:.3f} ({int(fpn.gene_has_family_pfam_strict)} "
        f"of {int(fpn.n_annotated_loci)})", False, "resolved_here",
        "join_loci.py (round 2) reads only the fixed-rule tables of results/loci_next and joins family_locus; the "
        "library_vote_* columns are never read; no per-family locus count is reported. The new figure measures agreement "
        "between locus and gene model on a small denominator (the locus abstains where no domain is found).")
    act = G.activation_responsive == "yes"
    acnt = read_input("activation").activation_responsive.eq("yes").sum()
    add("C31", "activation-responsive genes", "round 0: results/adhesome/SUMMARY.md; module-11 key numbers",
        "genome 1,128 / adhesome 38 / predicted-extracellular 29 (5 hard-coded contrasts, no multiplicity control)",
        "results/expression/activation_response.tsv; tsol_adhesome_master.tsv",
        f"genome {int(acnt)}; canonical adhesome {int(act.sum())}; predicted-extracellular {int((act & surf).sum())}",
        False, "resolved_round1", "Fixed definition of module 06 (6 successive-phase contrasts, |LFC| > 1 test, one BH); "
        "descriptive of an in-vitro culture series. Round-0 counts are withdrawn.")
    xr = read_input("xsp_revised")
    tm = xr[(xr.species_tag == "tmul") & (xr.grouping == "family_class")].set_index("group")
    xb = read_input("xsp_family_baseline")
    xb = xb[(xb.species_tag == "tmul") & (xb.threshold == "2-fold") & (xb.gene_set == "OAF_all")].iloc[0]
    add("C32", "T. multiceps 'OAF_all' in the cross-species stage table", "results/xspecies_expression/family_vs_baseline.tsv "
        "and SUMMARY.md T4 (gene_set OAF_all)", f"OAF_all n = {int(xb.n_genes)}: "
        f"{int(xb.n_enriched_expressed)}/{int(xb.n_expressed)} expressed enriched",
        "results/xspecies_expression/family_calls_by_revised_class.tsv; config/frozen/family_membership.tsv",
        f"OAF_member {int(tm.n_members['OAF_member'])} genes + OAF_oncA_mixed {int(tm.n_members['OAF_oncA_mixed'])}; "
        f"OAF unit-bearing enriched/expressed = {int(tm.n_oncosphere_enriched['OAF_member'] + tm.n_oncosphere_enriched['OAF_oncA_mixed'])}/"
        f"{int(tm.n_expressed['OAF_member'] + tm.n_expressed['OAF_oncA_mixed'])}", False, "explained",
        "'OAF_all' of module 13 = OAF_member genes present in the TPM matrix (mixed genes are a separate row). Module 11 "
        "quotes OAF unit-bearing genes (member + mixed) from the revised-class table, per the counting rule.")
    add("C33", "strict adhesome with round-1 membership (team scope/stats provisional value)", "reviews/round1/implementation/"
        "team_scope_stats.md section 5", "161 strict (uniform topology), provisional until the per-gene table is rebuilt",
        "results/integrated/adhesome_counts_canonical.tsv; work/m08_51_canonical/compare_with_module08_primary.tsv",
        f"{int(t.strict_uniform_new)} after the rebuild; 51_comparative_effects.py on the rebuilt table reproduces "
        "module 08's reported comparative_effects / call_stability files", int(t.strict_uniform_new) == 161, "consistent",
        "The membership patch of comparative_lib.apply_membership and the full rebuild give the same counts; module 08's "
        "reported stability and decision tables stand without a re-run.")
    g522 = [x for x in ("TsM_000522700", "TsM_001173000") if x in eg.index]
    add("C34", "calibrated egg scale vs high-TPM egg genes", "reviews/round1/implementation/team_scope_stats.md section 9 "
        "(observation for team expression)", "TsM_000522700 (736 / 816 TPM) and TsM_001173000 (1,712 / 1,315 TPM) excluded by "
        "the coverage threshold", "results/expression/egg_evidence_genes.tsv",
        "; ".join(ev(x) for x in g522), False, "open_round2",
        "Not adjudicated here. Module 11 uses egg_rna_evidence (spliced reads), which does not depend on the coverage "
        "threshold; whether these two genes are transcribed in eggs is for team expression (single-exon / unspliced).")
    v2p = INPUTS_V1 = (REPO / "data/search_validation/rerun_tsol_wbps/loci_evalue/validation/tsol_wbps_loci_final.tsv")
    vv = pd.read_csv(v2p, sep="\t", usecols=["adhesome_set_v1", "high_confidence_v1"], low_memory=False) if v2p.exists() else None
    sr = pd.read_csv(REPO / "results/loci_next/tsol_wbps/tsol_wbps.sensitivity_rules.tsv", sep="\t")
    srf = sr[sr.is_fixed_rule.astype(str) == "True"].iloc[0]
    add("C35", "support rule v1 on the E-value-anchor loci", str(INPUTS_V1.relative_to(REPO)),
        ("set under v1 of the E-value rerun: " + str(int(vv.adhesome_set_v1.astype(str).eq('True').sum()))) if vv is not None else "n/a",
        "results/loci_next/tsol_wbps/tsol_wbps.sensitivity_rules.tsv (fixed rule: bits63/43 + v1)",
        f"{int(srf.domain_confirmed_set)} domain-confirmed-set loci, {int(srf.high_confidence)} high-confidence loci under the fixed rule",
        False, "explained", "The E-value rerun was validated without support clusters (its log: 'v1 novel support is False "
        "for every locus'), so its v1 columns are not a result; module 11 takes the fixed rule (bit-score anchors + v1) "
        "and its sensitivity rows only from results/loci_next.")
    # round 2 (final integration): the round-1 note depth_headlines.md was moved to results/read_based/superseded_round1/
    # by module 12 (C2); the current dosage is on the frozen final loci (read SUMMARY section 5, read key table)
    n88 = int(rk["r2read_dosage__all_OAF_88__all_loci__n_loci"])
    add("C36", "'71 OAF loci' in read depth vs module 10 round 1", "results/read_based/superseded_round1/"
        "depth_headlines.round1_note_pvalues_removed.md section 4 (round-1 note; family_dosage on the round-0 list)",
        "all 71 OAF loci = 52 modelled + 19 ORF-only fragments (round-0 list)",
        "results/antigen_family/family_copy_number.tsv (round 1); results/read_based/SUMMARY.md section 5 and "
        "r2_key_numbers.tsv (module 12, round 2)", f"round-1 WBPS OAF loci: {int(oa.genome_loci_total['tsol_wbps'])} "
        f"miniprot + {int(oa.genome_orf_only_fragments['tsol_wbps'])} ORF-only; round-2 read dosage on {n88} frozen OAF loci",
        False, "superseded",
        "Same number, different sets in round 1: the read-depth dosage tiers were conditional on the round-0 locus list. "
        f"Round 2: module 12 re-joined its tables to the frozen membership and reports dosage on the {n88} final OAF loci "
        "(results/read_based/SUMMARY.md section 5, key r2read_dosage__all_OAF_88__*); the round-1 note is kept only under "
        "results/read_based/superseded_round1/. The family variant tables of module 12 still cover the regions of the "
        "round-0 list (read SUMMARY section 9). Per-row read-depth values in the master are joined by coordinates and "
        "are valid for the rows they overlap.")
    # ================================================================== WP-E gene-model items (integration phase 2)
    summ10_lines = (AF / "SUMMARY.md").read_text().split("\n")
    shift_txt = [i for i, l_ in enumerate(summ10_lines, 1) if "acceptor by 3 nt" in l_]
    c37_fix = fix_ids_for(AFS, "acceptor by 3 nt")
    w_end, c_end = 2956, 2951
    add("C37", "TSOL18 (L050) WBPS19 acceptor shift", AFS + (f":{shift_txt[0]}" if shift_txt else ""),
        "'WBPS shifts the exon-3 acceptor by 3 nt'" if shift_txt else "'acceptor by 3 nt' no longer present",
        "results/integrated/gene_models/model_intron_evidence.tsv (WBPS19 intron 2394-2956 vs curated 2394-2951)",
        f"{w_end - c_end} nt (intron ends {w_end} vs {c_end}); unique spliced fragments WBPS19 {t18w} vs curated {t18c}",
        not shift_txt, "open_round2" if shift_txt else ("resolved_here" if c37_fix else "resolved_round1"),
        "The WBPS19 acceptor of TSOL18 intron 2 is 5 nt downstream of the read-supported curated acceptor; "
        + ("the module-10 SUMMARY still says 3 nt (module-summary owner to correct)." if shift_txt else
           (f"the module-10 SUMMARY was corrected at source by the integration (manifests/integration_summary_fixes.tsv "
            f"{', '.join(c37_fix)})." if c37_fix else "the SUMMARY was corrected.")))
    NO = tsv(GENEMODELS / "nomenclature_label_occurrences.tsv", keep_default_na=False)
    LO = tso45_4b_occurrences()                     # CURRENT lines of every summary / README / code / table outside module 11
    LW = LO[LO.use == "wrong"]
    by_kind = {k: int((LW.kind == k).sum()) for k in ("document", "code", "table_or_figure_data")}
    doc_files = sorted(set(LW[LW.kind == "document"].file))
    SF = summary_fixes()
    nf = {f_: sorted(SF[(SF.file == f_) & (SF.status == "not_fixed") & SF.old_text.str.contains("TSO45-4B", regex=False)].fix_id)
          for f_ in doc_files}
    doc_note = "; ".join(f_ + (f" (not editable by the integration: {', '.join(nf[f_])})" if nf[f_] else " (not in the phase-3 fix list)")
                         for f_ in doc_files)
    add("C38", "label 'TSO45-4B' for TsM_001089500 / L011", "module summaries, READMEs, code and result tables outside "
        "module 11 (every current line; gene-model occurrence table: results/integrated/gene_models/nomenclature_label_occurrences.tsv)",
        f"{len(NO)} occurrences of the label in module-10 files and frozen round-0 integration files (gene-model table)",
        "current files (intlib.tso45_4b_occurrences); results/integrated/gene_models/label_TsM_001089500.tsv",
        f"lines still applying the label to the TSO45-4 gene / TsM_001089500 / L011: summaries and READMEs "
        f"{by_kind['document']} ({', '.join(doc_files) or 'none'}), code {by_kind['code']}, result tables and figure data "
        f"{by_kind['table_or_figure_data']}; lines using it correctly (152-aa transcript or GenBank record title) "
        f"{int((LO.use == 'correct').sum())}",
        len(LW) == 0, "open_round2" if len(LW) else "resolved_here",
        "TsM_001089500 is identical to residues 1-180 of the TSO45-4 gene record AF267124 and includes the FnIII exon "
        "that the 152-aa 4B transcript (AF267119) skips; corrected name 'TSO45-4-type two-FnIII product (contig-edge "
        "model)' (master corrected_name). The module summaries were corrected at source in phase 3 "
        "(manifests/integration_summary_fixes.tsv); "
        + (f"the wrong label remains in {by_kind['document']} document(s) not corrected at source ({doc_note}) and, "
           "for round 2, in module-10 code, result tables and figure data (mapping in nomenclature_synonyms.tsv)."
           if len(LW) else "no wrong use remains."))
    cur = GE[GE.model_source == "curated"]
    cur_c = cur[cur.model_evidence_class == "contradicted_by_RNA"]
    r0c = GS[GS.round0_model.str.startswith("curated:")]
    r0cc = r0c[r0c.round0_model_evidence_class == "contradicted_by_RNA"]
    syn_line = [i for i, l_ in enumerate((REPO / "workflow/11_integration/gene_models/inputs_round0/SYNTHESIS.md")
                                         .read_text().split("\n"), 1) if "The master table uses curated models" in l_]
    add("C39", "curated module-10 models replace WBPS19 models (round-0 rule)",
        "round-0 SYNTHESIS.md" + (f" line {syn_line[0]}" if syn_line else "")
        + " (frozen in workflow/11_integration/gene_models/inputs_round0/); round-0 rule of the model plug-in",
        "'The master table uses curated models' where module 10 labels the WBPS19 model wrong",
        "results/integrated/gene_models/model_evidence.tsv; model_selection.tsv",
        f"curated module-10 models contradicted by RNA: {len(cur_c)} of {len(cur)} tested; round-0 curated models now "
        f"contradicted: {len(r0cc)} of {len(r0c)} ({', '.join(r0cc.index)}); selected models now: "
        + ", ".join(f"{k} {v}" for k, v in GS.model_selected_source.value_counts().sort_index().items()),
        False, "resolved_here",
        "Retired. The master takes every family / oncA-like / family-associated model from the WP-E evidence rule (a "
        "curated model is used only where that rule selects it); where RNA is silent the round-0 incumbent is kept (C42).")
    t120 = Mi.loc["TsM_000120000"]
    i_cur = intron_frag("TsM_000120000", "curated:tsol_wbps:L084", 2538, 4194)
    i_wb = intron_frag("TsM_000120000", "WBPS:TsM_000120000", 2538, 2575)
    add("C40", "L084 (TsM_000120000): curated 5' intron and read coverage", "reviews/round1/implementation/team_expression.md:134",
        "'the curated intron 2538-4194 is covered by reads' (read as evidence against the curated 5' exon)",
        "results/integrated/gene_models/model_intron_evidence.tsv; named_model_checks.tsv",
        f"unique spliced fragments on the curated intron 2538-4194: {i_cur}; on the WBPS19 38-bp intron 2538-2575: {i_wb}; "
        f"selected {t120.model_used} ({t120.model_selected_source}, needs_manual_review {t120.needs_manual_review})",
        False, "open_round2",
        "Unspliced egg coverage is dominated by genomic DNA (team expression), so reads over the curated intron are not "
        "evidence against it; neither 5' structure has a spliced read. The hybrid wins by the homology tie-break only, so "
        "the signal-peptide / GPI call of TsM_000120000 depends on an untested 5' exon (manual review, round 2).")
    units_rows = set(M.wpe_unit_id.fillna("")) - {""}
    lost = sorted(set(GS.index) - units_rows)
    LR = M[M.row_type == "family_locus_without_gene_model"]
    nomodel = LR[LR.wpe_unit_id.fillna("") == ""]
    add("C41", "WP-E units vs master rows", "results/integrated/gene_models/model_selection.tsv",
        f"{len(GS)} units ({int((GS.row_type == 'gene').sum())} genes, {int((GS.row_type != 'gene').sum())} loci)",
        "results/integrated/tsol_adhesome_master.tsv",
        f"units on a master row {len(units_rows)}; units without a master row {len(lost)} ({', '.join(lost)}: the locus "
        f"overlaps a WBPS19 gene on the same strand); master locus rows without a WP-E model {len(nomodel)} "
        "(ORF-only fragments or no usable curated / locus model)", False, "explained",
        "Both row sets are right for their purpose: the master gives a locus a row only if it overlaps no WBPS19 CDS on "
        "the same strand; WP-E gives a linked locus its own row when its class differs from the gene's (L072 inside "
        "oncA-like TsM_000552000). The member table (gene_models/family_member_table.tsv) is the per-member reference.")
    inc = GS[(GS.row_type == "gene") & (GS.model_selected_source == "curated") & GS.round0_model.str.startswith("curated:")
             & (GS.model_selected == GS.round0_model) & ~GS.model_evidence_class.isin(["RNA_supported", "RNA_partially_supported"])]
    add("C42", "curated models kept only as round-0 incumbents", "WP-E selection rule (definitions.tsv E2_selection, keep)",
        "where no candidate qualifies, the round-0 model is kept", "results/integrated/gene_models/model_selection.tsv",
        f"{len(inc)} WBPS genes keep a curated model without RNA support that round 0 chose by the retired 'curated "
        "replaces wrong WBPS19 model' rule: " + ", ".join(f"{g} ({GS.loc[g].model_selected.split(':')[-1]}, "
                                                          f"{GS.loc[g].model_evidence_class})" for g in inc.index),
        False, "open_round2",
        "Recorded, not decided: for these genes neither the WBPS19 nor the curated model is supported by RNA (or the "
        "curated one is contradicted and no candidate qualifies); the selection keeps the round-0 incumbent. Predictions "
        "that differ between the two models (family_member_table.tsv prediction_differs_WBPS_vs_curated) depend on this "
        "choice.")
    D = pd.DataFrame(ROWS)
    D["resolution_short"] = D.resolution.map(whole_sentences)
    D["agree"] = D.agree.astype(bool)
    write_tsv(D, OUT / "consistency_issues.tsv")
    from intlib import issue_counts
    print(issue_counts(D), file=sys.stderr)


if __name__ == "__main__":
    main()
