#!/usr/bin/env python3
"""C4 / R2-05: genome-wide table of egg-specific / egg-enriched T. solium genes, with annotation.

CAVEAT carried by every output: the egg evidence is 2 libraries of stool-derived eggs (~1.5 % parasite reads,
poor replicate agreement); there is no oncosphere-only and no adult sample, so 'egg-specific' means only
'seen in the 2 egg libraries and not in the 31 cyst libraries'. Counts, ranks and shares only; no p-values.

EGG EVIDENCE IS A PARAMETER.
  --egg-evidence <tsv>  CALIBRATED MODE (DEFAULT since S3-04; default = the frozen copy data/orthology/egg_evidence/
                        external/egg_evidence_genes.tsv, --out-suffix .calibrated). External per-gene table (gene_id, egg_evidence_class, free extra columns;
                        the expression team's calibrated scale, results/expression/egg_evidence_genes.tsv). The
                        external class REPLACES the interim TPM / count / spliced evidence for "present in eggs":
                        a gene is egg-specific if its class is one of the egg-evidence classes
                        (--egg-evidence-classes; default = every class with recommended_use == yes in
                        --egg-evidence-definitions, i.e. the spliced-RNA classes a, b1, b2; if the definitions
                        table has no recommended_use column, the same default a, b1, b2) AND it is < 2 TPM in
                        ALL 31 cyst libraries (--max-cyst-tpm; this cyst-side criterion is ours). The class is the
                        tier label (ordered by strength). 'Replicated' classes (a, b1: spliced reads in both
                        egg libraries) play the role of the interim 'strict' tier in the family summary; all
                        egg-evidence classes play the role of strict + lenient.
                        Revision round 1 (2026-12-12): classes c1, c2 and d (unspliced exon coverage, of the order
                        the intergenic null predicts) are NO LONGER egg evidence; before, every class whose
                        evidence_strength was not 'none' (a, b1, b2, c1, c2, d) counted and replicated was
                        a, b1, c1, c2 (results/expression/SUMMARY.md, egg_evidence_class_definitions.tsv).
                        Outputs get --out-suffix
                        (.calibrated); the interim files are not touched. The interim tier is kept beside it
                        (egg_tier_interim_rule) and cross-tabulated (egg_interim_vs_calibrated_crosstab.tsv,
                        egg_named_genes_interim_vs_calibrated.tsv).
  --interim-rule        the WITHDRAWN interim rule (INTERIM_RULE; override with --rule-json; unsuffixed outputs),
                        applied in this order:
    egg_specific_strict   TPM >= 10 in BOTH egg libraries AND salmon NumReads >= 10 in BOTH AND TPM < 2 in ALL 31
                          cyst libraries (reviewer's 123-gene rule + a count floor)
    egg_specific_lenient  TPM >= 10 AND NumReads >= 10 in at least one egg library, TPM < 2 in all 31 cyst libraries
    egg_enriched          mean egg TPM >= 10, sum of egg NumReads >= 10, and mean egg TPM >= 8 x the highest
                          cyst stage-group mean (gene_stage_summary.tsv; 8 cyst groups)
    none                  otherwise
  Why the count floor: at 1.7-1.9 M salmon-assigned fragments per egg library, 10 TPM corresponds to only a few
  fragments for short CDS-only models (egg_count_distribution.tsv); 10 fragments per library is the floor the
  reviewers asked for (R3-17).
SPLICED-READ EVIDENCE (31_egg_bam_evidence.py, HISAT2 genome BAMs): reads on exons, spliced reads matching
  annotated introns, spliced reads at unannotated junctions inside the gene span. egg_spliced_support = yes if
  >= 2 alignments (both libraries summed) match an annotated intron, no if the model has introns but < 2,
  NA for single-exon models (single_exon_model = 1). An evidence column and robustness class, NOT a filter.
model_reads_discordance: >= 5 SPLICED alignments (annotated + unannotated junctions inside the gene span) in an egg
  library but salmon TPM < 1 in that library (e.g. a wrong 2013 CDS-only model), listed in
  egg_bam_salmon_discordant.tsv. Unspliced alignment counts are NOT used: the HISAT2 BAMs hold ~40.7 M primary
  alignments per library on a 122 Mb assembly (~330 per kb, mostly genomic DNA / non-genic; 17 % of read pairs map
  outside gene models), so any exon collects tens of unspliced reads without being transcribed. Reads lying
  entirely outside a wrong model (TSOL16, Tso31) are not seen by this per-gene flag.
OUTPUTS (results/host_interface/): egg_specific_genes.tsv, egg_specific_secreted.tsv, egg_specific_family_summary.tsv,
  egg_named_genes_check.tsv, egg_tier_sensitivity.tsv, egg_count_distribution.tsv, egg_bam_salmon_discordant.tsv,
  egg_table.run.json.
"""
import argparse
import copy
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow/09_orthology"))
import screenlib as sl  # noqa: E402

OUT = REPO / "results/host_interface"
EVID = REPO / "data/orthology/egg_evidence"
L1, L2 = sl.EGG_LIBS
INTERIM_RULE = {
    "name": "interim_round1_agentC",
    "egg_specific_strict": {"min_tpm_each_lib": 10, "min_numreads_each_lib": 10, "max_cyst_tpm_all_libs": 2},
    "egg_specific_lenient": {"min_tpm_one_lib": 10, "min_numreads_same_lib": 10, "max_cyst_tpm_all_libs": 2},
    "egg_enriched": {"min_egg_mean_tpm": 10, "min_numreads_sum": 10, "min_fold_over_max_cyst_stage_mean": 8},
    "spliced_support_min_annotated_junction_reads": 2,
    "discordance": {"min_spliced_reads": 5, "max_salmon_tpm": 1},
}
TIERS = ["egg_specific_strict", "egg_specific_lenient", "egg_enriched"]
# Final integration (freeze 2; membership change requests 19-28): a gene whose FROZEN annotation says its annotated
# protein is a fragment (config/frozen/family_membership.tsv column FRAGMENT_CALL_COL == NOT_CALLED: protein prediction
# status fragment_no_protein_prediction, or unresolved with a transcript-proven fragment flag; written by
# workflow/11_integration/gene_models/e16_r2_freeze_annotation.py) gets NOT_CALLED in every signal-peptide / GPI / TM /
# topology column of the annotation table and is therefore in neither the secreted / GPI nor the TM-flagged subset.
FRAGMENT_CALL_COL = "sp_gpi_topology_call_r2"
NOT_CALLED = "not_called_fragment"
FRAGMENT_MASK_COLS = ["secreted_or_surface_pred", "sp_deepsig", "sp_deepsig_end", "sp_uniform", "predgpi_score",
                      "gpi_uniform", "n_tm_uniform", "tm_segments_uniform", "topology_class_uniform", "secretory_sp"]


def fragment_genes(tag="tsol_wbps"):
    """gene ids whose frozen annotation says: signal peptide / GPI / topology not called (fragment)"""
    fz = sl.fm.load(tag)
    if FRAGMENT_CALL_COL not in fz.columns:
        raise SystemExit(f"frozen membership {sl.fm.freeze_id()} has no column {FRAGMENT_CALL_COL}: cut freeze 2 "
                         f"(workflow/REGENERATE.md section 1) before running this step")
    return sorted(fz.gene_id[fz[FRAGMENT_CALL_COL].astype(str) == NOT_CALLED])


def mask_fragment_calls(a, genes, float_format="%.5g"):
    """NOT_CALLED in FRAGMENT_MASK_COLS for `genes`. Float columns are first written as the strings the output would
    carry (float_format, NaN -> ''); integer columns become object columns of Python ints (written as before, and
    `.eq(1)` still works) - so every other cell keeps its bytes"""
    m = a.gene_id.isin(genes)
    for c in FRAGMENT_MASK_COLS:
        if c not in a.columns or not m.any():
            continue
        col = a[c]
        if pd.api.types.is_float_dtype(col):
            a[c] = ["" if pd.isna(v) else (float_format % v) for v in col]
        elif pd.api.types.is_integer_dtype(col):
            a[c] = pd.Series([int(v) for v in col], index=col.index, dtype=object)
        else:
            a[c] = col.astype(object)
        a.loc[m, c] = NOT_CALLED
    return a
# spliced-RNA classes = recommended_use == yes in results/expression/egg_evidence_class_definitions.tsv (round 1)
CAL_DEFAULT_CLASSES = ["a_spliced_replicated", "b1_spliced_both_exon_not_above_background", "b2_spliced_one_library"]
CAL_REPLICATED = {"a_spliced_replicated", "b1_spliced_both_exon_not_above_background"}
CAL_EXT_COLS = ["spliced_frag_unique_rep1", "spliced_frag_unique_rep2", "exon_frag_unique_rep1",
                "exon_frag_unique_rep2", "t_joint_rep1", "t_joint_rep2", "local_density_ratio_rep1",
                "local_density_ratio_rep2", "above_background_rep1", "above_background_rep2", "egg_class_rep1",
                "egg_class_rep2", "contamination_flag"]


def egg_evidence_classes(definitions_path=None, explicit=None):
    """ordered list of external classes that count as egg evidence: explicit list, else every class of the
    definitions table with recommended_use == yes (sorted = strength order a, b1, b2), else the default (a, b1, b2).
    evidence_strength is no longer used: it is not 'none' for the unspliced classes c1, c2, d, which are not RNA
    evidence (round 1)."""
    if explicit:
        return [x.strip() for x in explicit.split(",") if x.strip()]
    if definitions_path and Path(definitions_path).exists():
        d = pd.read_csv(definitions_path, sep="\t", dtype=str).fillna("")
        if "recommended_use" in d.columns:
            cl = sorted(d.loc[d.recommended_use.str.strip().str.lower() == "yes", "egg_evidence_class"])
            if cl:
                return cl
    return list(CAL_DEFAULT_CLASSES)


def class_selection_method(definitions_path=None, explicit=None):
    if explicit:
        return "explicit --egg-evidence-classes"
    if definitions_path and Path(definitions_path).exists():
        cols = pd.read_csv(definitions_path, sep="\t", dtype=str, nrows=0).columns
        if "recommended_use" in cols:
            return "recommended_use == yes in the definitions table"
    return "default CAL_DEFAULT_CLASSES (a, b1, b2 = recommended_use == yes of the expression team's definitions)"


def selected_model_override(a, args):
    """final integration (review S-006; rule workflow/06_expression/docs/r2_egg_splice_rule.md): the egg-evidence class of
    each WBPS19 family gene counted on its SELECTED gene model (coding + UTR introns) replaces the external class
    (counted on the WBPS19 introns); the external value is kept in egg_evidence_class_wbps19_introns. In place on `a`;
    returns the run.json record."""
    if args.no_selected_models or not args.egg_evidence_selected_models:
        return dict(applied=False, reason="--no-selected-models")
    p = Path(args.egg_evidence_selected_models)
    p = p if p.is_absolute() else REPO / p
    if not p.exists():
        return dict(applied=False, reason=f"file not found: {args.egg_evidence_selected_models}")
    sm = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    sm = sm[sm.row_type == "gene"].set_index("gene_id")
    a["egg_evidence_class_wbps19_introns"] = a.egg_evidence_class
    ov = a.gene_id.map(sm.egg_evidence_class_selected_model)
    a["egg_evidence_class_basis"] = np.where(ov.notna(), "selected_gene_model_coding_plus_utr_introns", "wbps19_introns")
    a["egg_evidence_class"] = ov.fillna(a.egg_evidence_class).astype(str)
    a["egg_rna_evidence_selected_model"] = a.gene_id.map(sm.egg_rna_evidence_selected_model).fillna("not_family_unit")
    ch = a[a.egg_evidence_class != a.egg_evidence_class_wbps19_introns]
    return dict(applied=True, path=str(args.egg_evidence_selected_models), md5=sl.md5(p), n_genes_replaced=int(ov.notna().sum()),
                changed={g: f"{o} -> {n}" for g, o, n in zip(ch.gene_id, ch.egg_evidence_class_wbps19_introns, ch.egg_evidence_class)})


def calibrated_tier(ext_class, cyst_max_tpm, classes, max_cyst_tpm=2.0):
    """calibrated egg-specific call: external class counts as egg evidence AND < max_cyst_tpm in all cyst libraries
    (cyst_max_tpm = max over the 31 libraries). Returns the class (the tier label) or 'none'."""
    if not isinstance(ext_class, str) or ext_class not in classes:
        return "none"
    if pd.isna(cyst_max_tpm) or cyst_max_tpm >= max_cyst_tpm:
        return "none"
    return ext_class
NO_CALL = {"", "none", "no_call", "not_detected", "na", "nan"}
NAMED = {"TsM_000027300": "top egg-specific transcript (reviewer 2)", "TsM_000390400": "TSOL18",
         "TsM_001234300": "Ser/Thr-rich, GPI-tail (reviewer 2)", "TsM_000522700": "Cys/Gly-rich (reviewer 2)",
         "TsM_000187100": "reviewer 2", "TsM_000140700": "paralogous pair (reviewer 2)",
         "TsM_000367600": "paralogous pair (reviewer 2)", "TsM_000647700": "Kunitz",
         "TsM_000342900": "CAP / GLIPR1-like", "TsM_000968800": "cathepsin L", "TsM_000404200": "cathepsin L",
         "TsM_000025400": "tetraspanin", "TsM_000331400": "tetraspanin", "TsM_001046700": "GP50-like",
         "TsM_000277700": "GP50-like", "TsM_000235800": "TSO45-1C-like SP+C-terminus (R2-06)",
         "TsM_000308000": "58-aa OAF Tier-1 fragment (R2-06)", "TsM_000130200": "TSOL16",
         "TsM_000203200": "Tso31"}


def tier_of(r, rule):
    """interim tier of one gene (dict-like with egg TPM / NumReads per library, cyst_max_TPM, egg_mean_TPM,
    cyst_max_stage_mean_TPM)"""
    t1, t2 = r[f"egg_TPM_{L1}"], r[f"egg_TPM_{L2}"]
    n1, n2 = r[f"egg_NumReads_{L1}"], r[f"egg_NumReads_{L2}"]
    cmax, emean, smax = r["cyst_max_TPM"], r["egg_mean_TPM"], r["cyst_max_stage_mean_TPM"]
    if any(pd.isna(x) for x in (t1, t2, n1, n2, cmax)):
        return "none"
    s = rule["egg_specific_strict"]
    if t1 >= s["min_tpm_each_lib"] and t2 >= s["min_tpm_each_lib"] and n1 >= s["min_numreads_each_lib"] and \
            n2 >= s["min_numreads_each_lib"] and cmax < s["max_cyst_tpm_all_libs"]:
        return "egg_specific_strict"
    s = rule["egg_specific_lenient"]
    if ((t1 >= s["min_tpm_one_lib"] and n1 >= s["min_numreads_same_lib"]) or
            (t2 >= s["min_tpm_one_lib"] and n2 >= s["min_numreads_same_lib"])) and cmax < s["max_cyst_tpm_all_libs"]:
        return "egg_specific_lenient"
    s = rule["egg_enriched"]
    if not pd.isna(emean) and not pd.isna(smax) and emean >= s["min_egg_mean_tpm"] and \
            n1 + n2 >= s["min_numreads_sum"] and emean >= s["min_fold_over_max_cyst_stage_mean"] * smax:
        return "egg_enriched"
    return "none"


def spliced_support(n_introns, annot_reads_total, min_reads=2):
    if n_introns == 0 or pd.isna(n_introns):
        return "NA"
    return "yes" if annot_reads_total >= min_reads else "no"


def discordant(spliced_reads, salmon_tpm, min_spliced=5, max_tpm=1):
    """RNA-specific reads (spliced alignments) at the gene but salmon TPM ~0 in the same library"""
    return bool(spliced_reads >= min_spliced and salmon_tpm < max_tpm)


def load_bam_evidence(genes):
    out = pd.DataFrame({"gene_id": genes})
    have = True
    for lib in sl.EGG_LIBS:
        p = EVID / f"{lib}.gene_bam_evidence.tsv"
        if not p.exists():
            have = False
            continue
        b = pd.read_csv(p, sep="\t")
        b = b.rename(columns={c: f"bam_{c}_{lib}" for c in b.columns if c not in ("gene_id", "n_exons",
                                                                                     "n_annotated_introns")})
        b = b.drop(columns=["n_exons"])                 # already in the annotation table (same GFF3)
        if "n_annotated_introns" in out:
            b = b.drop(columns=["n_annotated_introns"])
        out = out.merge(b, on="gene_id", how="left")
    return out, have


def family_summary(t, sec_mask, tiers=TIERS, core=("egg_specific_strict",),
                   allspec=("egg_specific_strict", "egg_specific_lenient"), core_label="strict",
                   all_label="eggspecific"):
    """per family unit: genes per tier, secreted/GPI genes per tier, summed egg TPM of egg-specific
    (all_label: strict + lenient, or all calibrated egg-evidence classes) secreted/GPI genes and its share of the
    total over all such genes; the same for the core tier(s) (core_label: strict, or replicated classes)"""
    eggspec = t.egg_tier.isin(list(allspec))
    strict = t.egg_tier.isin(list(core))
    tot_es = t.loc[eggspec & sec_mask, "egg_mean_TPM"].sum()
    tot_st = t.loc[strict & sec_mask, "egg_mean_TPM"].sum()
    n_es, n_st = int((eggspec & sec_mask).sum()), int((strict & sec_mask).sum())
    groupings = {
        "OAF_membership": t.oaf_member.map({1: "OAF", 0: ""}),
        "oncA_like_membership": t.oncA_like.map({1: "oncA_like", 0: ""}),
        "root_OG": t.hog_N0, "N7_Taeniidae_HOG": t.hog_N7_Taeniidae, "superfamily_SF_strict": t.SF_strict,
        "pfam_host_interface_hint": t.pfam_host_interface_hint, "host_interface_panel": t.host_interface_family,
        "adhesome_primary_family": t.adhesome_primary_family,
        "pfam_architecture": t.pfam_architecture.where(t.pfam_architecture != "", "(no Pfam domain)"),
    }
    rows = []
    for gtype, key in groupings.items():
        key = key.fillna("").astype(str)
        exploded = pd.DataFrame({"fam": key.str.split(";"), "i": t.index}).explode("fam")
        exploded = exploded[exploded.fam != ""]
        for fam, idx in exploded.groupby("fam").i:
            sub = t.loc[idx.values]
            sm = sec_mask.loc[idx.values]
            r = dict(grouping=gtype, family=fam, n_genes_in_table=len(sub))
            for tr in tiers:
                r[f"n_{tr}"] = int((sub.egg_tier == tr).sum())
                r[f"n_{tr}_secreted_or_gpi"] = int(((sub.egg_tier == tr) & sm).sum())
            es = sub.egg_tier.isin(list(allspec)) & sm
            st = sub.egg_tier.isin(list(core)) & sm
            A, C = all_label, core_label
            r[f"sum_egg_mean_TPM_{A}_secreted"] = sub.loc[es, "egg_mean_TPM"].sum()
            r[f"share_of_{A}_secreted_TPM"] = r[f"sum_egg_mean_TPM_{A}_secreted"] / tot_es if tot_es else np.nan
            r[f"share_of_{A}_secreted_genes"] = int(es.sum()) / n_es if n_es else np.nan
            r[f"sum_egg_mean_TPM_{C}_secreted"] = sub.loc[st, "egg_mean_TPM"].sum()
            r[f"share_of_{C}_secreted_TPM"] = r[f"sum_egg_mean_TPM_{C}_secreted"] / tot_st if tot_st else np.nan
            r[f"share_of_{C}_secreted_genes"] = int(st.sum()) / n_st if n_st else np.nan
            r["genes"] = ";".join(sub.sort_values("egg_mean_TPM", ascending=False).gene_id[:15]) + \
                (";..." if len(sub) > 15 else "")
            rows.append(r)
    d = pd.DataFrame(rows)
    d = d[d.n_genes_in_table > 0]
    return d.sort_values(["grouping", f"sum_egg_mean_TPM_{all_label}_secreted", "family"],
                         ascending=[True, False, True])


def sensitivity(a, oaf_flag):
    """tier sizes and the OAF share across a small threshold grid (both / either library)"""
    rows = []
    t1, t2 = a[f"egg_TPM_{L1}"], a[f"egg_TPM_{L2}"]
    n1, n2 = a[f"egg_NumReads_{L1}"], a[f"egg_NumReads_{L2}"]
    sec = a.secreted_or_surface_pred.isin(["secreted", "gpi"])
    em = a.egg_mean_TPM
    for mode in ("both", "either"):
        for tpm in (5, 10, 20):
            for cnt in (0, 5, 10, 20):
                for cy in (1, 2, 5):
                    p1, p2 = (t1 >= tpm) & (n1 >= cnt), (t2 >= tpm) & (n2 >= cnt)
                    m = ((p1 & p2) if mode == "both" else (p1 | p2)) & (a.cyst_max_TPM < cy)
                    ms = m & sec
                    rows.append(dict(libraries=mode, min_tpm=tpm, min_numreads=cnt, max_cyst_tpm=cy,
                                     n_genes=int(m.sum()), n_secreted_or_gpi=int(ms.sum()),
                                     n_secretory_sp=int((m & a.secretory_sp.eq(1)).sum()),
                                     n_adhesome_permissive=int((m & a.adhesome_permissive.eq(1)).sum()),
                                     n_oaf=int((m & oaf_flag).sum()), n_oaf_secreted_or_gpi=int((ms & oaf_flag).sum()),
                                     oaf_share_of_secreted_genes=(ms & oaf_flag).sum() / ms.sum() if ms.sum() else np.nan,
                                     oaf_share_of_secreted_TPM=em[ms & oaf_flag].sum() / em[ms].sum() if ms.sum() else np.nan,
                                     top_secreted_gene=a.loc[ms, "gene_id"][em[ms].idxmax()] if ms.sum() else "",
                                     best_oaf_rank_in_secreted=int(em[ms].rank(ascending=False, method="min")[ms & oaf_flag].min())
                                     if (ms & oaf_flag).any() else np.nan))
    return pd.DataFrame(rows)


def count_distribution(a):
    rows = []
    bins = [(0, 1), (1, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 1e12)]
    for lib in sl.EGG_LIBS:
        t, n = a[f"egg_TPM_{lib}"], a[f"egg_NumReads_{lib}"]
        for lo, hi in bins:
            m = (t >= lo) & (t < hi)
            x = n[m]
            rows.append(dict(kind="numreads_by_tpm_bin", library=lib, tpm_bin=f"[{lo},{hi if hi < 1e12 else 'inf'})",
                             n_genes=int(m.sum()), median_numreads=x.median(), p10_numreads=x.quantile(0.1),
                             frac_numreads_lt10=float((x < 10).mean()) if len(x) else np.nan,
                             median_protein_length=a.protein_length[m].median()))
    for thr in (1, 2, 5, 10, 20):
        a1, a2 = a[f"egg_TPM_{L1}"] >= thr, a[f"egg_TPM_{L2}"] >= thr
        rows.append(dict(kind="replicate_agreement", library="both", tpm_bin=f">={thr}",
                         n_genes=int((a1 | a2).sum()), n_both=int((a1 & a2).sum()),
                         jaccard=(a1 & a2).sum() / (a1 | a2).sum() if (a1 | a2).sum() else np.nan,
                         frac_lib1_calls_seen_in_lib2=(a1 & a2).sum() / a1.sum() if a1.sum() else np.nan,
                         frac_lib2_calls_seen_in_lib1=(a1 & a2).sum() / a2.sum() if a2.sum() else np.nan))
    x1, x2 = a[f"egg_TPM_{L1}"], a[f"egg_TPM_{L2}"]
    for name, e in (("all_genes", x1.notna() & x2.notna()), ("tpm_ge1_either", (x1 >= 1) | (x2 >= 1)),
                    ("tpm_ge1_both", (x1 >= 1) & (x2 >= 1))):
        rows.append(dict(kind=f"replicate_spearman_{name}", library="both", tpm_bin=name, n_genes=int(e.sum()),
                         spearman_rho=x1[e].corr(x2[e], method="spearman")))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--annotation", default=str(sl.RES / "tsol_gene_annotation_genomewide.tsv"))
    ap.add_argument("--superfamilies", default=str(sl.RES / "superfamily_components.tsv"))
    # S3-04: the CALIBRATED scale is the default (it is what module 11 reads: *.calibrated.tsv); the withdrawn interim
    # TPM rule runs only with --interim-rule (unsuffixed files, as before). Defaults = the frozen copy that
    # workflow/09_orthology/run_round1_screens.sh makes (paths relative to the repository root, the working directory).
    ap.add_argument("--egg-evidence", default="data/orthology/egg_evidence/external/egg_evidence_genes.tsv",
                    help="CALIBRATED MODE (default): external per-gene egg evidence table (replaces the egg-side evidence)")
    ap.add_argument("--egg-evidence-definitions",
                    default="data/orthology/egg_evidence/external/egg_evidence_class_definitions.tsv",
                    help="class definitions (evidence_strength column)")
    ap.add_argument("--interim-rule", action="store_true",
                    help="WITHDRAWN interim TPM rule instead of the calibrated scale (sensitivity / record only)")
    ap.add_argument("--egg-evidence-classes", default=None, help="comma list of classes counted as egg evidence")
    ap.add_argument("--egg-evidence-source", default="results/expression/egg_evidence_genes.tsv",
                    help="original (live) path of the external table, recorded with its md5 in the run.json "
                         "when --egg-evidence points to a frozen copy")
    ap.add_argument("--egg-evidence-selected-models", default="results/expression/r2_egg_splice_selected_models_classes.tsv",
                    help="calibrated mode (final integration, review S-006): per family unit, the class on the SELECTED gene "
                         "model (column egg_evidence_class_selected_model of workflow/06_expression/31_egg_splice_selected_models.py) "
                         "REPLACES the external class for the 60 WBPS19 family genes; every other gene keeps the external class "
                         "(WBPS19 introns). Absent file -> no replacement (recorded in the run.json)")
    ap.add_argument("--no-selected-models", action="store_true",
                    help="calibrated mode without the selected-model replacement (reproduces the WBPS19-intron outputs)")
    ap.add_argument("--max-cyst-tpm", type=float, default=2.0,
                    help="calibrated mode: egg-specific only if < this TPM in all 31 cyst libraries")
    ap.add_argument("--out-suffix", default=None,
                    help="suffix for every output file (default .calibrated; '' with --interim-rule)")
    ap.add_argument("--rule-json", default=None, help="JSON overriding INTERIM_RULE")
    ap.add_argument("--membership", default=sl.DEFAULT_MEMBERSHIP, choices=sl.MEMBERSHIP_VERSIONS,
                    help="family membership version (frozen loader; round0 = named baseline)")
    ap.add_argument("--panel-membership", default=str(sl.DEFAULT_PANEL))
    ap.add_argument("--outdir", default=str(OUT))
    ap.add_argument("--focal-only-suffix", default="",
                    help="membership sensitivity run (e.g. .membership_round0): write only the family summary and "
                         "the run.json with this suffix")
    a_ = ap.parse_args()
    if a_.interim_rule:
        a_.egg_evidence = a_.egg_evidence_definitions = a_.egg_evidence_source = None
    if a_.out_suffix is None:
        a_.out_suffix = "" if a_.interim_rule else ".calibrated"
    t0 = time.time()
    out = Path(a_.outdir)
    out.mkdir(parents=True, exist_ok=True)
    sfx = a_.focal_only_suffix
    osfx = a_.out_suffix
    calibrated = bool(a_.egg_evidence)

    def wt(df, path, **kw):
        path = Path(path)
        path = path.with_name(path.name.replace(".tsv", f"{osfx}.tsv", 1)) if osfx and osfx not in path.name else path
        if calibrated and path.name.startswith(("egg_tier_sensitivity", "egg_count_distribution",
                                                 "egg_bam_salmon_discordant")):
            return                       # interim-rule diagnostics only
        if not sfx or path.name.startswith("egg_specific_family_summary"):
            sl.write_tsv(df, path, **kw)
    rule = copy.deepcopy(INTERIM_RULE)
    if a_.rule_json:
        rule.update(json.loads(Path(a_.rule_json).read_text()))

    a = pd.read_csv(a_.annotation, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    for c in ("pfam_architecture", "pfam_host_interface_hint", "host_interface_family", "adhesome_primary_family",
              "hog_N7_Taeniidae", "hog_N0", "expression_reliability_flag", "phyletic_class_robust"):
        a[c] = a[c].astype(object).where(a[c].notna(), "").astype(str)
    # membership from the frozen-membership loader (--membership; overrides the annotation-table flags)
    oaf = sl.load_membership(a_.membership, "OAF", ["tsol_wbps"])
    onc = sl.load_membership(a_.membership, "oncA_like", ["tsol_wbps"])
    a["oaf_member"] = [int(("tsol_wbps", g) in oaf) for g in a.gene_id]
    a["oncA_like"] = [int(("tsol_wbps", g) in onc) for g in a.gene_id]
    frag = fragment_genes()
    a = mask_fragment_calls(a, frag)
    panel = sl.load_panel(a_.panel_membership)
    if panel is not None:
        pt = panel[panel.tag == "tsol_wbps"].groupby("gene_id").panel_family.apply(lambda x: ";".join(sorted(set(x))))
        a["host_interface_family"] = a.gene_id.map(pt).fillna("")
    sfp = Path(a_.superfamilies)
    if sfp.exists():
        sf = pd.read_csv(sfp, sep="\t", dtype=str)
        # SF_strict is the operative L2 unit: the primary rule failed its pre-specified giant-component guard
        # (see workflow/09_orthology/README.md, section "Round-1 genome-wide screens"); SF_primary is kept for reference
        a["SF_strict"] = a.hog_N0.map(dict(zip(sf.root_og, sf.SF_strict))).fillna("")
        a["SF_primary"] = a.hog_N0.map(dict(zip(sf.root_og, sf.SF_primary))).fillna("")
    else:
        a["SF_strict"] = a["SF_primary"] = ""
    # interim tier
    a["egg_tier_interim"] = [tier_of(r, rule) for r in a.to_dict("records")]
    # BAM evidence
    bam, have_bam = load_bam_evidence(list(a.gene_id))
    a = a.merge(bam, on="gene_id", how="left")
    if have_bam:
        tot = sum(a[f"bam_annot_junction_reads_{lib}"].fillna(0) for lib in sl.EGG_LIBS)
        a["single_exon_model"] = (a.n_annotated_introns.fillna(0) == 0).astype(int)
        a["egg_spliced_support"] = [spliced_support(n, x, rule["spliced_support_min_annotated_junction_reads"])
                                    for n, x in zip(a.n_annotated_introns.fillna(0), tot)]
        dc = rule["discordance"]
        for lib in sl.EGG_LIBS:
            a[f"bam_spliced_reads_{lib}"] = a[f"bam_annot_junction_reads_{lib}"] + a[f"bam_unannot_junction_reads_{lib}"]
        a["model_reads_discordance"] = [
            int(any(discordant(r[f"bam_spliced_reads_{lib}"], r[f"egg_TPM_{lib}"], dc["min_spliced_reads"],
                               dc["max_salmon_tpm"])
                    for lib in sl.EGG_LIBS if not pd.isna(r[f"bam_spliced_reads_{lib}"]) and not pd.isna(r[f"egg_TPM_{lib}"])))
            for r in a.to_dict("records")]
    else:
        a["single_exon_model"] = np.nan
        a["egg_spliced_support"] = "not_run"
        a["model_reads_discordance"] = np.nan
    # external evidence (replaces the tier)
    ext_used = None
    if calibrated:
        ext = pd.read_csv(a_.egg_evidence, sep="\t", dtype=str).fillna("")
        keep = ["gene_id", "egg_evidence_class"] + [c for c in CAL_EXT_COLS if c in ext.columns]
        ext = ext[keep].rename(columns={c: f"ext_{c}" for c in keep if c not in ("gene_id", "egg_evidence_class")})
        a = a.merge(ext, on="gene_id", how="left")
        a["egg_evidence_class"] = a.egg_evidence_class.fillna("").astype(str)
        sel = selected_model_override(a, a_)
        cal_classes = egg_evidence_classes(a_.egg_evidence_definitions, a_.egg_evidence_classes)
        a["egg_tier"] = [calibrated_tier(c, m, cal_classes, a_.max_cyst_tpm)
                         for c, m in zip(a.egg_evidence_class, a.cyst_max_TPM)]
        a = a.rename(columns={"egg_tier_interim": "egg_tier_interim_rule"})
        ext_used = a_.egg_evidence
        tiers_run = cal_classes
        core = [c for c in cal_classes if c in CAL_REPLICATED]
        fs_kw = dict(tiers=tiers_run, core=core, allspec=cal_classes, core_label="replicated",
                     all_label="eggevidence")
    else:
        fs_kw = {}
        a["egg_tier"] = a.egg_tier_interim
        a = a.drop(columns=["egg_tier_interim"])
    a["egg_evidence_source"] = "external:" + Path(ext_used).name if ext_used else rule["name"]

    t = a[a.egg_tier != "none"].copy()
    t["rank_by_egg_mean_TPM"] = t.egg_mean_TPM.rank(ascending=False, method="min").astype(int)
    tier_order = {k: i for i, k in enumerate(TIERS)}
    t = t.sort_values(["rank_by_egg_mean_TPM", "gene_id"])
    lead = ["gene_id", "egg_tier"] + (["egg_tier_interim_rule", "egg_evidence_class"] if calibrated else []) + \
           ["rank_by_egg_mean_TPM", "egg_mean_TPM", f"egg_TPM_{L1}", f"egg_TPM_{L2}",
            f"egg_NumReads_{L1}", f"egg_NumReads_{L2}", "cyst_max_TPM", "cyst_max_stage_mean_TPM",
            "egg_spliced_support", "single_exon_model", "model_reads_discordance", "secreted_or_surface_pred",
            "protein_length", "pfam_architecture", "oaf_member", "oncA_like", "adhesome_permissive",
            "adhesome_primary_family", "host_interface_family", "pfam_host_interface_hint", "phyletic_class_robust",
            "host_similarity_class", "hog_N0", "hog_N7_Taeniidae", "SF_strict", "SF_primary",
            "expression_reliability_flag"]
    t = t[lead + [c for c in t.columns if c not in lead]]
    t.insert(1, "caveat", "2 stool-derived egg libraries (~1.5 % parasite reads); egg vs cyst only")
    wt(t, out / "egg_specific_genes.tsv", float_format="%.5g")

    sec_mask = t.secreted_or_surface_pred.isin(["secreted", "gpi"])
    tm_mask = t.secreted_or_surface_pred.isin(["sp_tm", "tm_no_sp"])
    s = t[sec_mask | tm_mask].copy()
    s.insert(2, "secretion_subset", np.where(s.secreted_or_surface_pred.isin(["secreted", "gpi"]),
                                             "secreted_or_gpi", "tm_flagged"))
    sm = s.secretion_subset == "secreted_or_gpi"
    s.insert(3, "rank_in_secreted_or_gpi", np.nan)
    s.loc[sm, "rank_in_secreted_or_gpi"] = s.loc[sm, "egg_mean_TPM"].rank(ascending=False, method="min")
    wt(s, out / "egg_specific_secreted.tsv", float_format="%.5g")

    fs = family_summary(t, sec_mask, **fs_kw)
    fs.insert(0, "caveat", "2 poor egg libraries; egg vs cyst only; no p-values")
    fs.insert(1, "membership", "round0" if "round0" in sfx else ("custom" + sfx if sfx else "round1_frozen"))
    if sfx:   # compact sensitivity table: only the membership-dependent groupings
        fs = fs[fs.grouping.isin(["OAF_membership", "oncA_like_membership"])]
    wt(fs, out / f"egg_specific_family_summary{osfx}{sfx}.tsv", float_format="%.5g")

    named = a[a.gene_id.isin(NAMED)].copy()
    named.insert(1, "reviewer_label", named.gene_id.map(NAMED))
    in_t = t.set_index("gene_id")
    named.insert(2, "rank_by_egg_mean_TPM", named.gene_id.map(in_t.rank_by_egg_mean_TPM))
    named.insert(3, "rank_in_secreted_or_gpi", named.gene_id.map(s.set_index("gene_id").rank_in_secreted_or_gpi))
    wt(named[[c for c in lead[:1]] + ["reviewer_label", "rank_by_egg_mean_TPM", "rank_in_secreted_or_gpi"] +
                       [c for c in lead[1:] if c in named.columns] +
                       [c for c in named.columns if c.startswith("bam_")]], out / "egg_named_genes_check.tsv",
                 float_format="%.5g")

    oaf_flag = a.oaf_member.eq(1)
    wt(sensitivity(a, oaf_flag), out / "egg_tier_sensitivity.tsv", float_format="%.4g")
    wt(count_distribution(a), out / "egg_count_distribution.tsv", float_format="%.4g")
    if have_bam:
        d = a[a.model_reads_discordance == 1]
        dcols = ["gene_id", "protein_length", "n_exons", "egg_mean_TPM", f"egg_TPM_{L1}", f"egg_TPM_{L2}",
                 f"egg_NumReads_{L1}", f"egg_NumReads_{L2}", "cyst_max_TPM"] + \
                [c for c in a.columns if c.startswith("bam_")] + \
                ["oaf_member", "oncA_like", "adhesome_permissive", "secreted_or_surface_pred", "pfam_architecture",
                 "expression_reliability_flag", "salmon_collapsed_onto"]
        d = d[dcols].copy()
        d["max_spliced_reads"] = d[[f"bam_spliced_reads_{x}" for x in sl.EGG_LIBS]].max(axis=1)
        wt(d.sort_values(["max_spliced_reads", "gene_id"], ascending=[False, True]),
                     out / "egg_bam_salmon_discordant.tsv", float_format="%.5g")

    # reviewer reproduction (no count floor)
    tp = a[[f"egg_TPM_{L1}", f"egg_TPM_{L2}"]]
    rv_s = (tp >= 10).all(axis=1) & (a.cyst_max_TPM < 2)
    rv_l = (tp >= 10).any(axis=1) & (a.cyst_max_TPM < 2)
    rep = dict(strict_no_count_floor=int(rv_s.sum()),
               strict_no_count_floor_in_adhesome=int((rv_s & a.adhesome_permissive.eq(1)).sum()),
               lenient_no_count_floor=int(rv_l.sum()),
               lenient_no_count_floor_deepsig_sp=int((rv_l & a.sp_deepsig.eq("yes")).sum()),
               lenient_no_count_floor_deepsig_sp_outside_adhesome=int((rv_l & a.sp_deepsig.eq("yes") &
                                                                       a.adhesome_permissive.eq(0)).sum()))
    shares = {}
    for grp, fam in (("OAF_membership", "OAF"), ("oncA_like_membership", "oncA_like")):
        r_ = fs[(fs.grouping == grp) & (fs.family == fam)]
        if len(r_):
            r_ = r_.iloc[0]
            shares[fam] = {k: (None if pd.isna(r_[k]) else round(float(r_[k]), 4)) for k in r_.index
                           if k.startswith("share_of_") or k.endswith("_secreted_or_gpi")}
    calinfo = {}
    if calibrated:
        src = Path(a_.egg_evidence_source or a_.egg_evidence)
        ev_any = a.egg_evidence_class.isin(cal_classes)
        calinfo = dict(egg_evidence_classes=cal_classes, replicated_classes=core, max_cyst_tpm=a_.max_cyst_tpm,
                       class_selection=class_selection_method(a_.egg_evidence_definitions, a_.egg_evidence_classes),
                       # final integration: no file time (step 17 --loci-only rewrites the source with identical bytes,
                       # so a time made the run.json differ between identical runs); the md5 identifies the version
                       source=dict(path=str(src), md5=sl.md5(src), exists=src.exists(), version="md5 (file time not recorded)"),
                       frozen_copy=dict(path=str(Path(a_.egg_evidence)), md5=sl.md5(a_.egg_evidence)),
                       definitions=dict(path=str(a_.egg_evidence_definitions or ""),
                                        md5=sl.md5(a_.egg_evidence_definitions) if a_.egg_evidence_definitions else ""),
                       n_genes_with_egg_evidence_class=int(ev_any.sum()),
                       n_egg_evidence_but_cyst_ge_max=int((ev_any & ~(a.cyst_max_TPM < a_.max_cyst_tpm)).sum()),
                       external_class_counts={k: int(v) for k, v in a.egg_evidence_class.value_counts().items()},
                       selected_models_override=sel)
        if not sfx:
            ct = []
            for sub, m in (("all_genes", np.ones(len(a), bool)),
                           ("secreted_or_gpi", a.secreted_or_surface_pred.isin(["secreted", "gpi"]).values)):
                x = a[m].assign(cyst_lt=lambda d: d.cyst_max_TPM < a_.max_cyst_tpm)
                g = x.groupby(["egg_tier_interim_rule", "egg_evidence_class", "cyst_lt"]).size().reset_index(name="n_genes")
                g.insert(0, "subset", sub)
                ct.append(g)
            ct = pd.concat(ct, ignore_index=True).rename(columns={"cyst_lt": f"cyst_max_lt_{a_.max_cyst_tpm:g}_TPM"})
            ct["calibrated_egg_specific"] = ct.egg_evidence_class.isin(cal_classes) & ct[f"cyst_max_lt_{a_.max_cyst_tpm:g}_TPM"]
            sl.write_tsv(ct.sort_values(["subset", "egg_tier_interim_rule", "egg_evidence_class"]),
                         out / "egg_interim_vs_calibrated_crosstab.tsv")
            nm = a[a.gene_id.isin(NAMED)].copy()
            nm.insert(1, "reviewer_label", nm.gene_id.map(NAMED))
            cols = ["gene_id", "reviewer_label", "egg_tier_interim_rule", "egg_evidence_class", "egg_tier",
                    f"egg_TPM_{L1}", f"egg_TPM_{L2}", f"egg_NumReads_{L1}", f"egg_NumReads_{L2}", "cyst_max_TPM",
                    "egg_spliced_support"] + [c for c in nm.columns if c.startswith("ext_")] + \
                   ["secreted_or_surface_pred", "protein_length", "oaf_member", "oncA_like", "host_interface_family"]
            sl.write_tsv(nm[cols].rename(columns={"egg_tier": "calibrated_egg_specific_tier"}),
                         out / "egg_named_genes_interim_vs_calibrated.tsv", float_format="%.5g")
    run = dict(script="workflow/14_host_interface/30_egg_specific_table.py", rule=rule, calibrated_mode=calinfo,
               egg_secreted_shares=shares, n_multilabel_oaf_and_oncA_like_tsol=int((a.oaf_member.eq(1) &
                                                                                     a.oncA_like.eq(1)).sum()),
               egg_evidence_source=a.egg_evidence_source.iloc[0], bam_evidence_present=have_bam,
               tier_counts={k: int(v) for k, v in t.egg_tier.value_counts().items()},
               n_secreted_or_gpi=int(sec_mask.sum()), n_tm_flagged=int(tm_mask.sum()),
               fragment_genes_not_called=dict(rule=f"frozen {FRAGMENT_CALL_COL} == {NOT_CALLED}",
                                              freeze_id=sl.fm.freeze_id(), genes=frag,
                                              in_egg_table=sorted(set(frag) & set(t.gene_id))),
               reviewer_reproduction=rep, versions=sl.tool_versions(),
               caveat="2 stool-derived egg libraries (~1.5 % parasite reads, poor replicate agreement); egg vs cyst only",
               inputs=sl.membership_inputs_record(membership=a_.membership,
                                                  annotation=a_.annotation, superfamilies=a_.superfamilies,
                                                  panel_membership=a_.panel_membership,
                                                  egg_evidence=a_.egg_evidence or "none",
                                                  **{f"bam_evidence_{x}": EVID / f"{x}.gene_bam_evidence.tsv"
                                                     for x in sl.EGG_LIBS}))
    sl.write_json(run, out / f"egg_table{osfx}{sfx}.run.json")
    print(f"egg table: {len(t)} genes ({run['tier_counts']}); secreted/GPI {int(sec_mask.sum())}; "
          f"reviewer reproduction {rep}; {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
