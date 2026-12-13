#!/usr/bin/env python
"""Master table of the T. solium (WBPS19) adhesome and of the oncosphere-antigen family (round 1).

One row per
  * adhesome_gene                     WBPS19 gene of the canonical PERMISSIVE adhesome (03_recompute_adhesome.py; OAF =
                                      OAF unit-bearing genes of the module-10 round-1 unit rule);
  * family_gene_not_in_adhesome       WBPS19 gene of family_union_genes.tsv (OAF_only / OAF_oncA_mixed /
                                      oncA_like_only / family_associated_noFnIII) that is not in the permissive adhesome;
  * family_locus_without_gene_model   module-10 round-1 locus of the WBPS assembly (locus_membership_r1.tsv +
                                      _supplement.tsv) of class OAF_member, OAF_oncA_mixed or oncA_like whose span
                                      overlaps no WBPS19 CDS block on the same strand.
Counting rule: intlib.COUNTING_RULE (column count_class; one gene = one class).

Gene models: ALL model-dependent logic is behind intlib.load_model_overrides() (# WP-E PLUG-IN POINT); this script
only consumes its documented columns (intlib.MODEL_OVERRIDE_COLUMNS). Rule (gene-model sub-module, definitions.tsv
E2_selection): the annotated / round-0 model is kept unless it is contradicted by RNA or a candidate has strictly better
non-marginal RNA support; no model source wins by default. Effective protein properties (length, SP, topology,
secretion / anchor prediction, adhesion-type domain predicted extracellular) come from the selected model. Rows whose
selected protein differs from the WBPS19 protein carry `wbps19_columns_caveat`: expression, host-similarity, orthology
and cross-species columns were computed on the WBPS19 protein / transcript. The phase-1 values (round-0 rule) are compared
in results/integrated/model_plugin_effect.tsv.

Expression (calibrated, round 1): egg evidence from results/expression/egg_evidence_genes.tsv (egg_rna_evidence;
spliced fragments per library; egg_evidence_class only together with recommended_use), activation from
results/expression/activation_response.tsv. The retired round-0 egg flag (TPM >= 1), the exon-RPM egg evidence and the
5-contrast activation rule are not computed any more. Egg TPM columns are raw values, NOT evidence of egg expression.

Locus-level columns of the genome-wide search are placeholders filled by join_loci.py.
Writes results/integrated/tsol_adhesome_master.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (ADH, CROSSWALK_VALID, MODEL_OVERRIDE_COLUMNS, NA_NONFAMILY, NAMED_ANTIGENS, ORTH, OUT,  # noqa: E402
                    REPO, WBPS_GFF, WORK, gff_genes, interval_index, load_family_union, load_model_overrides,
                    load_module08_rules, overlaps, parse_segments, proteome, read_input, tsv, wbps_cds_blocks,
                    wbps19_caveat, write_tsv)

W = "tsol_wbps"
ONCO = "taeniid_onco_antigen"
STAGES = ["egg", "cyst_noncultured", "cyst_activated_6h_nonevaginated", "cyst_evaginated_24-48h",
          "cyst_evaginated_120h", "vesicular_cyst_bladderwall", "scolex", "racemose_cyst_bladderwall",
          "cyst_noncultured_china"]
EVLEVEL = {"pfam_ga": "Pfam-GA", "ipr_other": "InterPro-other-member-DB",
           "oaf_canonical": "OAF unit rule (module 10 round 1) only",
           "antigen_hom_strong": "homology-to-validated-antigen only",
           "antigen_hom_weak": "homology-to-validated-antigen only (weak)", "pfam_subga": "Pfam-sub-GA only"}
LOCUS_DS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
# locus columns filled by join_loci.py (fixed round-2 rule, results/loci_next; placeholders here, same order as
# join_loci.LOCUS_FIELDS; an assembly without a fixed-rule table stays pending_phase_B in an interim run)
LOCUS_COLS = []
for ds in LOCUS_DS:
    LOCUS_COLS += [f"locus_ids__{ds}", f"locus_best__{ds}", f"locus_family__{ds}", f"locus_family_basis__{ds}",
                   f"locus_annotation_status__{ds}", f"locus_n_nonself_targets__{ds}", f"locus_best_tcov__{ds}",
                   f"locus_best_evalue__{ds}", f"locus_high_confidence__{ds}", f"locus_in_domain_confirmed_set__{ds}",
                   f"locus_flags__{ds}", f"locus_overlap__{ds}"]
LOCUS_COLS += [f"locus_presence__{ds}" for ds in LOCUS_DS[1:]]
LOCUS_COLS += ["locus_data_status"]
MAP_COLS = [f"cds_maps_to__{ds}" for ds in LOCUS_DS[1:]] + [f"cds_map_identity__{ds}" for ds in LOCUS_DS[1:]]
FAMILY_LOCUS_ROW_CLASSES = ("OAF_member", "OAF_oncA_mixed", "oncA_like")
NM = "not_measured"
WPE_COLS = [c for c in MODEL_OVERRIDE_COLUMNS if c != "gene_id"]
PHASE1 = REPO / "workflow/11_integration/gene_models/inputs_phase1/master_phase1_model_columns.tsv"
NO_CALL_MARKERS = ("not_called_fragment", "not_presented_unresolved")   # round-2 plug-in: no SP / GPI / TM / topology call
WORDING = {"gpi_anchored": "predicted GPI-anchored (signal peptide + PredGPI omega site)",
           "secreted": "predicted secreted (signal peptide, no TM segment)",
           "type_I_single_pass": "predicted membrane (type I single pass)",
           "other_single_pass": "predicted membrane (other single pass)", "multi_pass": "predicted membrane (multi pass)",
           "unknown_nterm_incomplete": "unknown (N-terminally incomplete model)",
           "no_sp_no_tm": "no signal peptide predicted"}


def nonfamily_model(g, wlen):
    """model columns of a gene outside the WP-E family set: its WBPS19 model, not assessed by WP-E."""
    d = {c: "" for c in WPE_COLS}
    d.update(model_used=f"WBPS:{g}", model_selected_source="WBPS", model_evidence_class="not_assessed",
             model_support_strength="not_assessed", model_evidence_sources="not_assessed",
             needs_manual_review="not_assessed", model_unresolved="not_assessed", model_selection_basis=NA_NONFAMILY,
             protein_length_selected=wlen, selected_protein_differs_from_wbps19="no", integrity_pass="not_assessed")
    return d


def wpe_effective(M8, r):
    """surface_candidate_effective of an adhesome row whose selected protein differs from the WBPS19 protein: module-08
    topo() / surf() (imported verbatim) on the selected protein's SP / GPI / TM calls, adhesion-domain midpoints = its
    OAF / oncA-like FnIII units (protein midpoint if none; Pfam domains of the WBPS19 protein are not transferred)."""
    L = int(r.protein_length_selected)
    segs = parse_segments(r.tm_segments_selected)
    tclass, side = M8["topo"](r.sp_call_selected, r.gpi_call_selected == "yes", segs, L)
    mids = []
    for u in str(r.fn3_units_selected).split(";"):
        p = u.split(":")
        if len(p) >= 2 and p[1] in ("OAF", "oncA_like") and "-" in p[0]:
            a, b = map(int, p[0].split("-"))
            mids.append((a + b) // 2)
    if not mids:
        mids = [L // 2 + 1]
    return tclass, M8["surf"](mids, side, tclass, L)


def I(v):
    return int(float(v)) if str(v) not in ("", "nan", "None", "<NA>") else 0


def fix_architecture(arch, member, sp):
    """Drop the module-08 antigen-homology token for non-members; make sure OAF unit-bearing genes carry 'OncoAg'."""
    if not isinstance(arch, str) or not arch:
        arch = "SP" if sp == "yes" else ""
    toks = [t for t in arch.split("-") if t and t != "none"]
    toks = [t for t in toks if not t.startswith("OncoAg")] if not member else \
        [("OncoAg" + t[6:].replace("~", "") if t.startswith("OncoAg") else t) for t in toks]
    if member and not any(t.startswith("OncoAg") for t in toks):
        toks.insert(1 if toks[:1] in (["SP"], ["?N"]) else 0, "OncoAg")
    return "-".join(toks) if toks else "none"


# ----------------------------------------------------------------------------------------------- expression
def expression_table(genes):
    """Calibrated egg evidence + fixed activation definition (module 06, round 1), keyed on gene_id."""
    gs = read_input("stage_summary")
    coll = read_input("salmon_collapsed")
    collapsed_to = dict(zip(coll.collapsed_identical_gene_id, coll.retained_gene_id))
    x = pd.DataFrame({"gene_id": genes})
    x["expr_gene_id"] = x.gene_id.map(lambda g: collapsed_to.get(g, g))
    keep = ["gene_id"] + [f"mean_TPM__{s}" for s in STAGES] + ["max_stage_group_CROSS_STUDY", "max_mean_TPM"]
    x = x.merge(gs[keep].rename(columns={"gene_id": "expr_gene_id"}), on="expr_gene_id", how="left")
    eg = read_input("egg_evidence").set_index("gene_id")
    cd = read_input("egg_class_defs").set_index("egg_evidence_class")
    x["egg_rna_evidence"] = x.gene_id.map(eg.egg_rna_evidence).fillna(NM)
    x["egg_spliced_unique_frag_rep1"] = x.gene_id.map(eg.spliced_frag_unique_rep1)
    x["egg_spliced_unique_frag_rep2"] = x.gene_id.map(eg.spliced_frag_unique_rep2)
    x["egg_evidence_class"] = x.gene_id.map(eg.egg_evidence_class).fillna(NM)
    x["egg_evidence_class_recommended_use"] = x.egg_evidence_class.map(cd.recommended_use).fillna(NM)
    x["egg_contamination_flag"] = x.gene_id.map(eg.contamination_flag).fillna("")
    x["egg_TPM_rep1_not_evidence"] = x.gene_id.map(eg.salmon_tpm_rep1)
    x["egg_TPM_rep2_not_evidence"] = x.gene_id.map(eg.salmon_tpm_rep2)
    ac = read_input("activation").set_index("gene_id")
    for c in ("activation_responsive", "activation_direction", "activation_up_contrasts", "activation_down_contrasts",
              "activation_min_padj_union", "taurocholate_responsive"):
        x[c] = x.expr_gene_id.map(ac[c])
    x["activation_responsive"] = x.activation_responsive.fillna("not_tested")
    x["taurocholate_responsive"] = x.taurocholate_responsive.fillna("not_tested")
    de = read_input("de_results")
    d = de[de.contrast == "scolex_vs_vesicular"].set_index("gene")
    fc, pj = x.expr_gene_id.map(d.log2FC), x.expr_gene_id.map(d.padj_lfc1)
    x["scolex_vs_bladderwall_lfc1"] = np.where(fc.isna(), "not_tested",
                                               np.where((pj < 0.05) & (fc > 0), "scolex_up",
                                                        np.where(pj < 0.05, "bladderwall_up", "ns")))
    x["salmon_collapsed_onto"] = np.where(x.expr_gene_id != x.gene_id, x.expr_gene_id, "")
    return x.drop(columns=["expr_gene_id"])


# ----------------------------------------------------------------------------------------------- read-based (module 12)
def readbased_columns(M):
    """Copy number (five-library median/min/max, call) and read-backed variable sites by coordinate overlap."""
    cn = read_input("readcn")
    cn["start1"] = cn.start0.astype(int) + 1
    loc = cn[cn["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"])]
    ctx = cn[cn["class"].isin(["tandem_unit", "antigen_contig", "array_window"])]
    i_loc = interval_index((r.target_id, r.contig, r.start1, r.end, ".") for r in loc.itertuples())
    i_ctx = interval_index((r.target_id, r.contig, r.start1, r.end, ".") for r in ctx.itertuples())
    by = cn.set_index("target_id")
    v = read_input("read_variants")
    v = v[v.platform == "illumina"]
    vs = {}
    for c, s in v.groupby("contig"):
        vs[c] = s
    out = []
    for r in M.itertuples():
        c, s, e = r.wbps_contig, r.wbps_start, r.wbps_end
        if not isinstance(c, str) or pd.isna(s):
            out.append({}); continue
        s, e = int(s), int(e)
        hits = overlaps(i_loc, c, s, e)
        d = {}
        if hits:
            best = max(hits, key=lambda k: (min(e, by.end[k]) - max(s, by.start1[k]), k))
            b = by.loc[best]
            d.update(readcn_target=best, readcn_median_5lib=b.median_5, readcn_min_5lib=b.min_5,
                     readcn_max_5lib=b.max_5, readcn_call=b.call,
                     readcn_single_copy_all=b.single_copy_in_all, readcn_ge1_5_all_five=b["ge1.5_in_all_five"])
        else:
            d.update(readcn_target=NM, readcn_call=NM)
        cx = overlaps(i_ctx, c, s, e)
        d["readcn_context"] = ";".join(f"{k.split('|')[1] if '|' in k else k}={by.median_5[k]:.2f}" for k in sorted(cx)) or ""
        sv = vs.get(c)
        if hits and sv is not None:
            w = sv[(sv.pos >= s) & (sv.pos <= e)]
            sites = w.drop_duplicates(["contig", "pos", "class"])
            d["readvar_sites_illumina"] = int(w.drop_duplicates(["contig", "pos"]).shape[0])
            for k in ("PSV_candidate", "polymorphic_single_copy", "fixed_alt", "sample_specific_in_collapsed"):
                d[f"readvar_n_{k}"] = int(sites[sites["class"] == k].drop_duplicates(["contig", "pos"]).shape[0])
            d["readvar_n_fixed_mex_vs_peru"] = int(w[w.site_fixed_mex_vs_peru.fillna("").astype(str) != ""]
                                                   .drop_duplicates(["contig", "pos"]).shape[0])
        elif hits:
            d["readvar_sites_illumina"] = 0
        out.append(d)
    R = pd.DataFrame(out, index=M.index)
    for col in ("readcn_target", "readcn_call"):
        R[col] = R[col].fillna(NM)
    return R


# ----------------------------------------------------------------------------------------------- other modules
def screen_columns(og):
    """Family-agnostic screen (module 09, round 1): the gene's root orthogroup among the Taeniidae-restricted
    multi-copy root orthogroups and among the restricted secretory families."""
    U = read_input("screen_units")
    U = U[U.level == "root_OG"].set_index("unit")
    rl = pd.read_csv(ORTH / "taeniid_expansion_screen_ranks_long.tsv", sep="\t")
    rl = rl[(rl.level == "root_OG") & (rl["class"] == "taeniid_restricted_multicopy") & (rl["filter"] == "all") &
            (rl.key == "a_total_taeniid")].set_index("unit")
    rs = read_input("restricted_secretory")
    rs = rs[rs.level == "root_OG"].set_index("unit")
    restricted = og.map(lambda o: str(U.taeniid_restricted_multicopy.get(o, "")) == "True" if isinstance(o, str) and o else False)
    rank = og.map(lambda o: f"{int(rl['rank'][o])}/{int(rl.n_units_in_ranking[o])}" if o in rl.index else "")
    sec = og.map(lambda o: f"{rs.selection[o]}: {rs.assessment[o]}" if o in rs.index else "")
    return restricted, rank, sec


def main():
    A = tsv(WORK / "all_species_adhesome_canonical.tsv", dtype={"gene_id": str}, keep_default_na=False)
    A = A[(A.species_tag == W) & (A.removed_from_permissive.astype(str) == "0")].copy()
    ad = read_input("m08_tsol", keep_default_na=False).set_index("gene_id")
    U = load_family_union([W]).set_index("gene_id")
    rec = tsv(OUT / "antigen_family_reconciliation.tsv", keep_default_na=False).set_index("gene_id")
    prof = read_input("profile_r1", dtype={"gene_id": str})
    prof = prof[prof.tag == W].set_index("gene_id")
    cw = tsv(CROSSWALK_VALID, dtype=str, keep_default_na=False)
    cwo = tsv(REPO / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.tsv", dtype=str, keep_default_na=False)
    up = tsv(REPO / "data/topology/uniprot/UP001732900.tsv", dtype=str, keep_default_na=False).set_index("Gene Names (ORF)")
    orth = tsv(ORTH / "tsol_gene_orthology.tsv", keep_default_na=False).set_index("gene_id")
    host = tsv(ORTH / "tsol_host_similarity.tsv", keep_default_na=False).set_index("gene_id")
    genes_pos = gff_genes(WBPS_GFF)
    wseq = proteome(W)
    by_gene, by_locus = load_model_overrides()            # WP-E PLUG-IN POINT (only model source of this script)
    mg = by_gene.set_index("gene_id"); ml = by_locus.set_index("locus_id_module10")

    # round-1 family loci of the WBPS assembly and their overlap with WBPS19 CDS blocks (same strand)
    lm = read_input("locus_membership"); sp = read_input("locus_membership_supp")
    keep_l = ["locus", "source", "contig", "start", "end", "strand", "family_class", "architecture",
              "canonical_small_antigen", "unit_order", "integrity_flags"]
    L = pd.concat([lm[lm.tag == W][keep_l], sp[sp.tag == W][keep_l]], ignore_index=True)
    L["start"] = L.start.astype(float).astype(int); L["end"] = L.end.astype(float).astype(int)
    L = L.sort_values("locus").reset_index(drop=True)
    cds = wbps_cds_blocks()
    cidx = interval_index((g, c, s, e, st) for g, bl in cds.items() for c, s, e, st in bl)
    L["overlapping_wbps_genes"] = [";".join(sorted(set(overlaps(cidx, r.contig, r.start, r.end, r.strand))))
                                   for r in L.itertuples()]
    fam_l = L[L.family_class.isin(FAMILY_LOCUS_ROW_CLASSES + ("family_associated_noFnIII",))]
    lidx = interval_index((r.locus, r.contig, r.start, r.end, r.strand) for r in fam_l.itertuples())
    lcls = dict(zip(L.locus, L.family_class))

    def family_loci_of(g):
        hits = set()
        for c, s, e, st in cds.get(g, []):
            hits.update(overlaps(lidx, c, s, e, st))
        return ";".join(f"{x.split(':')[1]}({lcls[x]})" for x in sorted(hits))

    gb_primary, gb_partial = {}, {}
    for r in cw.itertuples():
        for p in filter(None, r.validated_partners.split(";")):
            (gb_primary if p == r.validated_wbps_gene else gb_partial).setdefault(p, []).append((r.tsol_gb_gene, r.validated_relation))
    orig = cwo[cwo.tsol_wbps_gene != ""].groupby("tsol_wbps_gene").tsol_gb_gene.apply(lambda x: ";".join(sorted(x))).to_dict()

    def gene_common(g, sp_call):
        c, s, e, st = genes_pos.get(g, ("", np.nan, np.nan, ""))
        prim = gb_primary.get(g, []); part = gb_partial.get(g, [])
        rel = ";".join(sorted(set(rr for _, rr in prim))) if prim else ""
        acc = ""
        for x, rr in prim:
            if rr != "gb_spans_multiple_wbps_genes" and x in up.index:
                u = up.loc[x]; acc = (u.iloc[0] if isinstance(u, pd.DataFrame) else u)["Entry"]; break
        u = U.loc[g] if g in U.index else None
        cc = u.count_class if u is not None else "not_member"
        mo = mg.loc[g].to_dict() if g in mg.index else nonfamily_model(g, len(wseq.get(g, "")) or np.nan)
        return dict(
            gene_id=g, wbps_contig=c, wbps_start=s, wbps_end=e, wbps_strand=st, named_antigen=NAMED_ANTIGENS.get(g, ""),
            tsol_gb_validated=";".join(x for x, _ in prim), tsol_gb_validated_relation=rel,
            tsol_gb_partial_partner=";".join(f"{x}({rr})" for x, rr in part),
            tsol_gb_original_crosswalk=orig.get(g, ""),
            crosswalk_changed=(";".join(sorted(x for x, _ in prim)) != orig.get(g, "")), uniprot_acc=acc,
            count_class=cc, oaf_unit_bearing=int(cc in ("OAF_only", "OAF_oncA_mixed")),
            oncA_like_unit_bearing=int(cc in ("oncA_like_only", "OAF_oncA_mixed")),
            family_class_r1=(u.family_class if u is not None else
                             prof.family_class.get(g, "no FnIII-like unit") if g in prof.index else "no FnIII-like unit"),
            family_class_r0=rec.round0_class.get(g, "not_called") if g in rec.index else "not_called",
            family_architecture_r1=(u.architecture if u is not None else prof.architecture.get(g, "") if g in prof.index else ""),
            canonical_small_antigen=(bool(u.canonical_small_antigen) if u is not None else False),
            family_unit_order=(u.unit_order if u is not None else ""),
            family_integrity_flags=(u.integrity_flags if u is not None else ""),
            family_named_type_call=(u.named_type_call if u is not None else ""),
            family_loci_r1=family_loci_of(g), **{k: mo[k] for k in WPE_COLS})

    rows = []
    for r in A.itertuples():
        g = r.gene_id
        o = ad.loc[g] if g in ad.index else None
        d = gene_common(g, r.sp_call)
        flags = []
        if not I(r.starts_with_met): flags.append("no_initiator_Met")
        if o is not None and isinstance(o.adjacent_same_family_genes, str) and o.adjacent_same_family_genes:
            flags.append("adjacent_same_family_neighbour(possible_split_model)")
        if d["tsol_gb_validated_relation"] and d["tsol_gb_validated_relation"] != "identical":
            flags.append(f"tsol_gb_model_{d['tsol_gb_validated_relation']}")
        if not d["tsol_gb_validated"]:
            flags.append("no_validated_tsol_gb_counterpart" + ("(only_partial_in_gb_fusion_model)" if d["tsol_gb_partial_partner"] else ""))
        if d["selected_protein_differs_from_wbps19"] == "yes":
            flags.append(f"selected_model_differs_from_WBPS19({d['model_selected_source']})")
        if d["model_unresolved"] == "True":
            flags.append("model_unresolved_by_RNA")
        if d["needs_manual_review"] == "yes":
            flags.append("model_needs_manual_review")
        d.update(row_type="adhesome_gene", protein_length=I(r.protein_length), starts_with_met=I(r.starts_with_met),
                 model_quality_flags=";".join(flags), families=r.families, family_evidence=r.family_evidence,
                 primary_family=r.primary_family, primary_tier=r.primary_tier,
                 evidence_level=EVLEVEL.get(r.best_evidence, r.best_evidence), high_conf_families=r.high_conf_families,
                 architecture=fix_architecture(o.architecture if o is not None else "", d["oaf_unit_bearing"] == 1, r.sp_call),
                 architecture_class=r.architecture_class, uncertain_reason=r.uncertain_reason,
                 catalytic_domains=r.catalytic_domains, in_permissive=1, in_strict=I(r.in_strict),
                 in_strict_uniform=I(r.in_strict_uniform),
                 in_strict_module08=I(o.in_strict) if o is not None else 0, in_permissive_module08=int(o is not None),
                 architecture_class_module08=o.architecture_class if o is not None else "",
                 uniform_pipeline=I(o.uniform_pipeline) if o is not None else 1,
                 sp_deepsig=(o.sp_deepsig if o is not None else ""), sp_tmbed=(o.sp_tmbed if o is not None else ""),
                 n_sp_tools=I(r.n_sp_tools), sp_call=r.sp_call, n_tm=I(r.n_tm), tm_segments=r.tm_segments,
                 tm_source=r.tm_source, gpi_call=r.gpi_call, topology_class=r.topology_class,
                 surface_candidate=r.surface_candidate, sp_call_conservative=r.sp_call_conservative,
                 topology_class_conservative=r.topology_class_conservative,
                 surface_candidate_conservative=r.surface_candidate_conservative,
                 surface_candidate_module08=(o.surface_candidate if o is not None else ""))
        rows.append(d)
    in_adh = set(A.gene_id)
    for g in sorted(set(U.index) - in_adh):
        d = gene_common(g, "")
        d.update(row_type="family_gene_not_in_adhesome", protein_length=len(wseq.get(g, "")) or np.nan,
                 starts_with_met=int(wseq.get(g, "")[:1] == "M"),
                 model_quality_flags=("" if d["tsol_gb_validated"] else "no_validated_tsol_gb_counterpart"),
                 families="", primary_family="", evidence_level="family membership only (no adhesion-family evidence)",
                 in_permissive=0, in_strict=0, in_strict_uniform=0,
                 in_permissive_module08=int(g in ad.index), in_strict_module08=I(ad.in_strict.get(g, 0)) if g in ad.index else 0,
                 architecture_class_module08=ad.architecture_class.get(g, "") if g in ad.index else "")
        rows.append(d)
    nogm = L[L.family_class.isin(FAMILY_LOCUS_ROW_CLASSES) & (L.overlapping_wbps_genes == "")]
    for r in nogm.itertuples():
        mo = ml.loc[r.locus].to_dict() if r.locus in ml.index else None
        if mo is None:
            mo = {c: "" for c in WPE_COLS}
            mo.update(model_used="none (no curated or locus model)", model_selected_source="none",
                      model_evidence_class="not_applicable_no_model", model_support_strength="not_applicable_no_model",
                      model_evidence_sources="not_applicable_no_model", needs_manual_review="no",
                      model_unresolved="not_applicable_no_model",
                      model_selection_basis="no WP-E unit: ORF-only fragment or no usable curated / locus model "
                                            "(results/integrated/gene_models/family_member_unrowed_loci.tsv)",
                      protein_length_selected=np.nan, selected_protein_differs_from_wbps19="no_WBPS19_model",
                      integrity_pass="not_applicable_no_model")
        cc = {"OAF_member": "OAF_only", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like_only"}[r.family_class]
        rows.append(dict(
            row_type="family_locus_without_gene_model", gene_id="", locus_id_module10=r.locus,
            wbps_contig=r.contig, wbps_start=r.start, wbps_end=r.end, wbps_strand=r.strand, protein_length=np.nan,
            model_quality_flags=f"module10_r1:{r.source};{r.integrity_flags}",
            families="", primary_family="", evidence_level="module-10 round-1 genomic locus (miniprot / six-frame unit rule)",
            in_permissive=0, in_strict=0, in_strict_uniform=0, count_class=cc,
            oaf_unit_bearing=int(cc in ("OAF_only", "OAF_oncA_mixed")),
            oncA_like_unit_bearing=int(cc in ("oncA_like_only", "OAF_oncA_mixed")),
            family_class_r1=r.family_class, family_class_r0="", family_architecture_r1=r.architecture,
            canonical_small_antigen=str(r.canonical_small_antigen) == "True", family_unit_order=r.unit_order,
            family_integrity_flags=r.integrity_flags, family_loci_r1=f"{r.locus.split(':')[1]}({r.family_class})",
            **{k: mo[k] for k in WPE_COLS if k != "locus_id_module10"}))
    M = pd.DataFrame(rows)
    used = set(M.wpe_unit_id.fillna("")) - {""}
    lost = sorted((set(by_gene.wpe_unit_id) | set(by_locus.wpe_unit_id)) - used)
    if set(by_gene.gene_id) - set(M.gene_id.fillna("")):
        raise ValueError(f"WP-E genes without a master row: {sorted(set(by_gene.gene_id) - set(M.gene_id.fillna('')))}")
    print(f"WP-E units not on a master row (locus overlapping a WBPS19 gene on the same strand): {lost}", file=sys.stderr)

    # ---------------------------------------------------------- effective protein properties (selected model, WP-E)
    M8 = load_module08_rules()
    wpe = M.wpe_unit_id.fillna("") != ""
    # selected-model features for every WP-E row, except adhesome genes whose selected protein IS the WBPS19 protein:
    # those keep the module-08 calls (GPU TMbed; WP-E re-derivation on CPU reproduces them, checks/check_feature_rederivation*)
    sel = wpe & ~((M.row_type == "adhesome_gene") & (M.selected_protein_differs_from_wbps19 == "no"))
    M["protein_length_effective"] = np.where(wpe, M.protein_length_selected, M.protein_length)
    M["sp_effective"] = np.where(sel, M.sp_call_selected, M.sp_call.fillna(""))
    M["topology_class_effective"] = np.where(sel, M.topology_class_selected, M.topology_class.fillna(""))
    M.loc[~wpe & (M.row_type == "family_locus_without_gene_model"), ["sp_effective", "topology_class_effective"]] = "not_applicable_no_model"
    M["secretion_prediction_effective"] = M.topology_class_effective.map(WORDING).fillna("NA")
    M.loc[M.topology_class_effective == "not_applicable_no_model", "secretion_prediction_effective"] = "not_applicable_no_model"
    # round-2 gene models (plug-in e17): proven fragments (not_called_fragment) and unresolved joined / completed models
    # (not_presented_unresolved) carry NO signal-peptide / anchor / TM call; their wording comes verbatim from the
    # gene-model table (WORDING has no entry for the markers) and wpe_effective() is not called (no topology to test)
    nocall = sel & M.sp_call_selected.isin(NO_CALL_MARKERS)
    M.loc[nocall, "secretion_prediction_effective"] = M.loc[nocall, "secretion_prediction_selected"]

    def surf_eff(r):
        if r.row_type != "adhesome_gene":
            return "not_applicable"
        if r.sp_call_selected in NO_CALL_MARKERS:
            return r.sp_call_selected
        if r.selected_protein_differs_from_wbps19 == "yes":
            tclass, s_ = wpe_effective(M8, r)
            assert tclass == r.topology_class_selected, (r.gene_id, tclass, r.topology_class_selected)
            return s_
        return r.surface_candidate
    M["surface_candidate_effective"] = M.apply(surf_eff, axis=1)
    M["wbps19_columns_caveat"] = [wbps19_caveat(d, rel) for d, rel in
                                  zip(M.selected_protein_differs_from_wbps19, M.wbps19_columns_reliability)]

    # ---------------------------------------------------------- orthology / host similarity
    og_cols = ["hog_N0", "og", "phyletic_class", "phyletic_support", "phyletic_class_blast", "phyletic_class_robust",
               "missing_expected_species", "n_species", "expansion_flag", "expansion_artefact_check",
               "hsap_orthologues", "sscr_orthologues"]
    for col in og_cols:
        M[col] = M.gene_id.map(orth[col]) if col in orth.columns else ""
    M["phyletic_missing_species_flag"] = M.phyletic_support.map(
        {"complete": "", "one_missing": "one_expected_species_missing", "patchy": ">=2_expected_species_missing"})
    hcols = {"host_similarity_class": "host_similarity_class", "host_best_hit": "host_best_hit_acc",
             "host_best_symbol": "host_best_hit_symbol",
             "hsap_best_hit_acc": "hsap_best_hit_acc", "hsap_best_hit_symbol": "hsap_best_hit_symbol",
             "hsap_pident": "hsap_pident", "hsap_qcov": "hsap_qcov", "hsap_scov": "hsap_scov", "hsap_evalue": "hsap_evalue",
             "sscr_best_hit_acc": "sscr_best_hit_acc", "sscr_best_hit_symbol": "sscr_best_hit_symbol",
             "sscr_pident": "sscr_pident", "sscr_qcov": "sscr_qcov", "sscr_scov": "sscr_scov", "sscr_evalue": "sscr_evalue",
             "max_longest_exact_peptide_aa": "max_longest_exact", "max_shared_9mers_complex": "max_shared_9mers_complex",
             "peptide_sharing_beyond_null": "peptide_sharing_beyond_null",
             "flag_high_identity_segment": "flag_high_identity_segment"}
    for new, col in hcols.items():
        M[new] = M.gene_id.map(host[col])

    # ---------------------------------------------------------- family-agnostic screen, panel, cross-species stages
    restricted, rank, sec = screen_columns(M.og.fillna(""))
    gene_row = M.gene_id.fillna("") != ""
    M["screen_root_og_taeniid_restricted_multicopy"] = np.where(gene_row, restricted.map({True: "yes", False: "no"}), "not_applicable")
    M["screen_root_og_rank_by_taeniid_copies"] = np.where(gene_row, rank, "")
    M["screen_restricted_secretory_family"] = np.where(gene_row, sec, "")
    pt = read_input("panel_tsol").set_index("gene_id")
    M["host_interface_panel_families"] = M.gene_id.map(pt.families).fillna("")
    M["host_interface_panel_groups"] = M.gene_id.map(pt.panel_groups).fillna("")
    xs = read_input("xsp_digest").set_index("gene_id")
    for sp_ in ("tmul", "emul", "egra", "hmic"):
        M[f"xspecies_oncosphere_call__{sp_}"] = np.where(gene_row, M.gene_id.map(xs[f"{sp_}__call"]).fillna(NM), "not_applicable")

    # ---------------------------------------------------------- expression (calibrated)
    gids = sorted({g for g in M.gene_id if isinstance(g, str) and g.startswith("TsM_")})
    X = expression_table(gids)
    M = M.merge(X, on="gene_id", how="left")
    locrow = M.row_type == "family_locus_without_gene_model"
    for c in ("egg_rna_evidence", "egg_evidence_class", "egg_evidence_class_recommended_use", "activation_responsive",
              "taurocholate_responsive", "scolex_vs_bladderwall_lfc1"):
        M.loc[locrow, c] = "not_applicable (no gene model; see results/expression/egg_evidence_family_loci.tsv)"
    def expr_flag(r):
        f = []
        if r.row_type == "family_locus_without_gene_model":
            return "no gene model: not quantified by salmon; locus-level evidence in results/expression/egg_evidence_family_loci.tsv"
        if str(r.wbps19_columns_reliability).startswith("unreliable"):
            f.append(f"WP-E: {r.wbps19_columns_reliability.replace('unreliable: ', '')}: salmon TPM unreliable")
        if isinstance(r.salmon_collapsed_onto, str) and r.salmon_collapsed_onto:
            f.append(f"identical sequence collapsed by salmon onto {r.salmon_collapsed_onto}")
        if r.egg_rna_evidence == "no_spliced_read_multiexon":
            f.append("no spliced egg read: NOT evidence of absence (results/expression/egg_detection_power.tsv)")
        return " | ".join(f)
    M["expression_reliability_flag"] = M.apply(expr_flag, axis=1)
    M["expression_note"] = ("egg evidence = spliced fragments in 2 stool-derived egg libraries (2 eggs each; parasite "
                            "signal mostly genomic DNA): absence of spliced reads is uninformative; activation = in-vitro "
                            "culture series of pooled cysts (6 successive-phase contrasts, thresholded test, one BH); "
                            "cross-study TPM maxima are confounded by study/platform/host")

    # ---------------------------------------------------------- read-based copy number / variation (module 12)
    M = pd.concat([M, readbased_columns(M)], axis=1)

    # ---------------------------------------------------------- assembly mapping + locus placeholders (join_loci.py)
    for col in MAP_COLS + LOCUS_COLS:
        M[col] = "pending"
    M["locus_data_status"] = "pending: fill with join_loci.py"
    M["wbps_protein"] = M.gene_id.map(lambda g: wseq.get(g, "") if isinstance(g, str) else "")

    for c in ["wbps_start", "wbps_end", "protein_length", "starts_with_met", "in_permissive", "in_strict",
              "in_strict_uniform", "in_strict_module08", "in_permissive_module08", "uniform_pipeline", "n_sp_tools",
              "n_tm", "oaf_unit_bearing", "oncA_like_unit_bearing", "protein_length_selected", "n_tm_selected",
              "protein_length_effective",
              "n_species", "egg_spliced_unique_frag_rep1", "egg_spliced_unique_frag_rep2", "readvar_sites_illumina",
              "readvar_n_PSV_candidate", "readvar_n_polymorphic_single_copy", "readvar_n_fixed_alt",
              "readvar_n_sample_specific_in_collapsed", "readvar_n_fixed_mex_vs_peru"]:
        M[c] = pd.to_numeric(M[c], errors="coerce").astype("Int64")
    for c in ("in_permissive", "in_strict", "in_strict_uniform", "oaf_unit_bearing", "oncA_like_unit_bearing"):
        M[c] = M[c].fillna(0)
    M["_o"] = M.row_type.map({"adhesome_gene": 0, "family_gene_not_in_adhesome": 1, "family_locus_without_gene_model": 2})
    M = M.sort_values(["_o", "gene_id", "locus_id_module10"], na_position="last", kind="mergesort").drop(columns="_o")
    first = ["row_type", "gene_id", "locus_id_module10", "named_antigen", "count_class"]
    M = M[first + [c for c in M.columns if c not in first]].reset_index(drop=True)
    write_tsv(M, OUT / "tsol_adhesome_master.tsv")
    plugin_effect(M, lost)
    print(M.row_type.value_counts().to_string(), file=sys.stderr)
    print(M.groupby(["row_type", "count_class"]).size().to_string(), file=sys.stderr)
    print(f"strict {int(M.in_strict.sum())}  strict_uniform {int(M.in_strict_uniform.sum())}  "
          f"permissive {int(M.in_permissive.sum())}", file=sys.stderr)


def plugin_effect(M, lost):
    """phase 1 (round-0 rule behind the plug-in) vs the evidence-graded WP-E plug-in, per row; writes
    results/integrated/model_plugin_effect.tsv (every row where a model-dependent value differs, plus every row whose
    model changed). strict membership: in_strict is computed by step 03 on the WBPS19 protein; rows whose selected
    protein differs are checked for an architecture class whose strict status depends on topology."""
    P = pd.read_csv(PHASE1, sep="\t", dtype=str, keep_default_na=False)
    P["rowkey"] = np.where(P.gene_id != "", P.gene_id, P.locus_id_module10)
    P = P.set_index("rowkey")
    N = M.copy()
    N["rowkey"] = np.where(N.gene_id.fillna("") != "", N.gene_id.fillna(""), N.locus_id_module10.fillna(""))
    topo_dep = set(load_module08_rules()["STRICT_CLASSES"]) - {"taeniid_onco_antigen"}
    rows = []
    for r in N.itertuples():
        p = P.loc[r.rowkey] if r.rowkey in P.index else None
        if p is None:
            continue
        old_model = p.model_used
        d = dict(row_type=r.row_type, gene_id=r.gene_id if isinstance(r.gene_id, str) else "",
                 locus_id_module10=r.locus_id_module10 if isinstance(r.locus_id_module10, str) else "",
                 count_class=r.count_class, model_phase1=old_model, model_now=r.model_used,
                 model_selected_source_now=r.model_selected_source, model_evidence_class_now=r.model_evidence_class,
                 protein_length_effective_phase1=p.protein_length_effective,
                 protein_length_effective_now=G_(r.protein_length_effective),
                 sp_effective_phase1=p.sp_effective, sp_effective_now=r.sp_effective,
                 topology_class_wbps19=p.topology_class, topology_class_effective_now=r.topology_class_effective,
                 surface_candidate_effective_phase1=p.surface_candidate_effective,
                 surface_candidate_effective_now=r.surface_candidate_effective,
                 in_strict_phase1=p.in_strict, in_strict_now=G_(r.in_strict),
                 architecture_class=r.architecture_class if isinstance(r.architecture_class, str) else "",
                 strict_status_depends_on_topology=("yes" if (isinstance(r.architecture_class, str) and
                                                              r.architecture_class not in ("taeniid_onco_antigen", "") and
                                                              r.selected_protein_differs_from_wbps19 == "yes") else "no"))
        if r.row_type == "family_locus_without_gene_model":
            norm = "none (locus row; phase 1 used the module-10 locus protein without a model selection)"
            d["model_changed"] = not str(r.model_used).startswith("none")
        else:
            norm = (f"WBPS:{d['gene_id']}" if old_model == "WBPS19" else
                    f"curated:{p.locus_id_module10}" if old_model == "module10_curated" else old_model)
            d["model_changed"] = norm != r.model_used
        d["model_phase1"] = norm
        d["surface_effective_changed"] = d["surface_candidate_effective_phase1"] != str(d["surface_candidate_effective_now"])
        d["sp_effective_changed"] = d["sp_effective_phase1"] != str(d["sp_effective_now"])
        d["strict_changed"] = d["in_strict_phase1"] != d["in_strict_now"]
        if d["model_changed"] or d["surface_effective_changed"] or d["sp_effective_changed"] or d["strict_changed"]:
            rows.append(d)
    E = pd.DataFrame(rows)
    assert not (E.strict_status_depends_on_topology == "yes").any(), "strict membership would need re-derivation"
    write_tsv(E.sort_values(["row_type", "gene_id", "locus_id_module10"]), OUT / "model_plugin_effect.tsv")
    print(f"plug-in effect: {len(E)} rows; surface_effective changed {int(E.surface_effective_changed.sum())}; "
          f"strict changed {int(E.strict_changed.sum())}; WP-E units without master row {lost}", file=sys.stderr)


def G_(v):
    """value as the phase-1 file wrote it (integers without .0, NA as '')."""
    if v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NA:
        return ""
    try:
        f = float(v)
        return str(int(f)) if f.is_integer() else str(v)
    except (TypeError, ValueError):
        return str(v)


if __name__ == "__main__":
    main()
