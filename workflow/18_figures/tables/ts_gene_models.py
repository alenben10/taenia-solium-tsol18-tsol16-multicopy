"""ts_gene_models - All family gene models: selected model, evidence, integrity, predictions, stage evidence, copy number.

Inputs (registry names):
  family_member_table        95 rows (60 gene rows incl. 3 without an FnIII unit + 35 loci without a gene model)
  model_evidence_classes_r2 (registry row of the round-2 gene-model table) round-2 model, evidence class, fragment flag, protein prediction status (same 95 units)
  model_integrity            ORF integrity per unit
  wbps_vs_curated_summary    WBPS19 versus curated models (footnote)
  family_membership          frozen membership (consistency check of the gene rows)
Rows: annotated gene models (OAF only, mixed, oncA-like only, then the three genes without an FnIII unit, which are
not counted as family members), then loci without a gene model. No ranking: rows are ordered by class, named type
and identifier. Retired columns are not read (integer copy numbers, Mexico-vs-Peru candidates, host similarity).
Predicted topology is printed only for complete round-2 protein models; for TsM_000120000 (3' fragment) there is no
signal-peptide or GPI call.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_gene_models"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["row_type", "gene", "loci", "contig", "family_class", "named_type", "name", "model", "protein_aa",
        "introns", "evidence", "fragment", "integrity", "topology", "egg", "other_stages", "depth_median",
        "variant_forms", "pub_name", "pub_imm", "pub_imm_ref", "pub_loc", "pub_loc_ref"]
LABELS = {"row_type": "Row", "gene": "WBPS19 gene", "loci": "Locus", "contig": "Contig",
          "family_class": "Units carried", "named_type": "Named type (rule-based)", "name": "Name",
          "model": "Model used", "protein_aa": "Protein (aa)",
          "introns": "Introns: RNA-supported, contradicted, total (n)", "evidence": "Gene-model evidence class",
          "fragment": "Fragment flag", "integrity": "Reading frame and integrity",
          "topology": "Predicted signal peptide, GPI anchor and TM segments",
          "egg": "Egg RNA evidence class of the selected model (unique spliced fragments, library 1/2)",
          "other_stages": "Other stage groups with spliced reads",
          "depth_median": "Depth relative to single-copy depth, median",
          "variant_forms": "Published variant forms", "pub_name": "Published name",
          "pub_imm": "Published immunisation result", "pub_imm_ref": "Reference (immunisation)",
          "pub_loc": "Published localisation and stage", "pub_loc_ref": "Reference (localisation)"}


def published(s):
    """a curated published-result statement in the house style: statistical test statements (P values, test names,
    'significant') are left out, as everywhere in the paper; the cited papers carry them"""
    if s is None or (isinstance(s, float) and pd.isna(s)) or str(s) in ("nan", ""):
        return NA
    t = str(s)
    t = re.sub(r";?\s*the paper's significance threshold is [^;.)]*", "", t)
    t = re.sub(r",?\s*\(?P\s*[<>=≤≥]\s*[\d.]+(?:,\s*Mann-Whitney(?: U)?)?\)?", "", t)
    t = re.sub(r"\s*\((?:Mann-Whitney(?: U)?)\)", "", t)
    t = re.sub(r"\s*\(Mann-Whitney\)", "", t)
    t = t.replace("not statistically significant", "no difference reported by the paper")
    t = t.replace("not significant at the paper's threshold", "below the paper's threshold")
    t = t.replace("no significant protection", "no protection")
    t = re.sub(r"\(\s*\)", "", t)
    for a, b in (("absent from adult worms", "not detected in adult worms"),
                 ("apparently absent from the metacestode", "apparently not expressed in the metacestode"),
                 ("transcript stage-specific to the oncosphere", "transcript found only in the oncosphere"),
                 ("oncosphere-stage-specific transcript", "transcript found only in the oncosphere stage"),
                 ("tsol_wbps:", "")):
        t = t.replace(a, b)
    t = re.sub(r"\b(\d+) of (\d+) pigs\b", r"\1/\2 pigs", t)
    t = re.sub(r"\s+([,;.)])", r"\1", t)
    t = re.sub(r"\s{2,}", " ", t).strip()
    return B.retire(t)
CLASS_ORDER = ["OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII"]
R2_TO_DISPLAY = {"RNA_supported_complete": "RNA_supported", "RNA_supported_partial": "RNA_partially_supported",
                 "contradicted": "contradicted_by_RNA", "homology_only": "homology_only",
                 "single_exon_not_assessable": "not_assessable_single_exon"}
FRAGMENT = {"proven_by_transcript": "probable fragment of the same gene (joined by transcript evidence)",
            "probable": "probable fragment of the same gene",
            "possible_contig_edge_only": "possible fragment (model ends at a contig edge)", "none": "no"}
INTEGRITY = {"frameshift_in_module10_curated_locus_alignment": "frameshift in the locus alignment",
             "stop_codon_in_module10_curated_locus_alignment": "stop codon in the locus alignment",
             "probable_pseudogene_module10": "interrupted reading frame at the locus",
             "no_stop_codon": "no stop codon", "no_start_Met": "no start methionine",
             "contig_edge_partial": "model ends at a contig edge", "defining_unit_truncated": "defining FnIII unit truncated",
             "CDS_length_not_multiple_of_3": "coding length not a multiple of 3",
             "no_FnIII_unit_family_associated_class": "no FnIII unit"}


def short_locus(s) -> str:
    return "; ".join(x.split(":", 1)[1] if ":" in x else x for x in str(s).split(";"))


def contig(s) -> str:
    return re.sub(r"^pathogen_TSM_", "", str(s))


def named_type(r) -> str | B._State:
    nt = str(r.named_type)
    if nt.startswith("not_applicable") or nt in ("nan", ""):
        return NA
    if nt == "divergent_unnamed":
        near = str(r.nearest_named_type)
        if near in ("none", "nan", ""):
            return B.sem.FAMILY["oaf"].label
        return f"divergent, nearest type {B.sem.family_of(near).short}"
    lab = B.type_label(nt)
    m = re.search(r"_(d\d)$", nt)
    return f"{lab} ({m.group(1)})" if m else lab


def name(s) -> str:
    s = str(s)
    if s.startswith("TSO45-like"):        # retired label (nomenclature W5): no name of its own
        return "unnamed"
    s = re.sub(r"\s*\(probable pseudogene\)", "", s)
    return re.sub(r"\blocus (L\d+)", r"(\1)", s).replace("type (", "type (").replace("  ", " ")


def model(r2_model: str) -> str:
    src, _, rest = str(r2_model).partition(":")
    if src == "WBPS":
        return "WBPS19 annotation"
    if src == "curated":
        return f"curated homology model ({short_locus(rest)})"
    if src == "locus_model":
        return f"model built at the locus ({short_locus(rest)})"
    if src == "revised":
        if "curated5p_WBPS3p" in rest:
            return "hybrid of the curated 5′ part and the WBPS19 3′ part"
        return "model revised with spliced reads"
    if src == "r2":
        if rest.startswith("joined:"):
            genes = rest.split(":")[1].replace("+", " + ")
            return f"joined across contigs ({genes})"
        if "3prime_fragment" in rest:
            return "3′ fragment of a gene split across contigs"
        if "5prime_fragment" in rest:
            return "5′ fragment of a gene split across contigs"
        m = re.search(r"completed_from_tsol_mex_(\S+)$", rest)
        if m:
            return f"completed from the {B.assembly_label('tsol_mex')} assembly (contig {m.group(1)})"
    raise ValueError(f"unknown model source {r2_model!r}")


def integrity(r) -> str:
    """integrity of the reading frame in words (one rule for every model)"""
    if str(r.integrity_pass) == "True":
        return "complete"
    reasons = []
    for x in str(r.integrity_fail_reasons).split(";"):
        k = re.sub(r":\d+$", "", x.strip())
        if not k or k in ("nan", "NA") or k.startswith("has:"):
            continue
        w = INTEGRITY.get(k)
        if w is None and k.startswith("defining_unit_missing"):
            w = "defining FnIII unit missing from the protein"
        if w is None and k.startswith("round2_protein_prediction_status"):
            w = {"fragment_no_protein_prediction": "fragment of a gene, no protein prediction",
                 "unresolved": "gene model not resolved"}.get(k.split(":", 1)[1], None)
        if w is None and k.startswith("internal_stop_codons"):
            w = "internal stop codon"
        if w is None:
            raise ValueError(f"unknown integrity reason {x!r}")
        if w not in reasons:
            reasons.append(w)
    return "; ".join(reasons) if reasons else "incomplete"


def topology(pred: str, status: str):
    if status == "fragment_no_protein_prediction":
        return "not called: incomplete model (fragment of a gene)"
    p = str(pred)
    if p.startswith("not presented as a protein prediction"):
        return "not called: gene model not resolved"
    if p.startswith("unknown"):
        return "not called: incomplete model (no start codon)"
    if not (p.startswith("predicted") or p.startswith("no signal peptide predicted")):
        raise ValueError(f"topology wording without 'predicted': {p!r}")
    if status == "unresolved":
        p += "; model not resolved"
    return p


def stages(s):
    s = str(s)
    if s in ("none", "nan", ""):
        return "none"
    vals = [B.sem.stage_group(v) for v in s.split(";") if v]
    return "; ".join(g.label for g in sorted(vals, key=lambda g: g.order))


def depth_range(s):
    if s is None or (isinstance(s, float) and pd.isna(s)) or str(s) in ("nan", ""):
        return NS
    a, b = str(s).split("-")
    return (B.Fx(float(a), 2), B.Fx(float(b), 2))


def variant_forms(s):
    """the curated statement of the member table (ruling 12 wording: paralogous sequence variants only in the
    genotypes where they are seen); references to result files in parentheses are left out -- the counts per library
    are in the variant-read table"""
    if s is None or (isinstance(s, float) and pd.isna(s)) or str(s) in ("nan", ""):
        return "none mapped"
    t = re.sub(r"\s*\((?:[^()]*?:\s*)?results/[^()\s]+\)", "", str(s)).strip()
    if "results/" in t or ".tsv" in t:
        raise ValueError(f"published_variant_forms: file reference left in {t!r}")
    return t


def main():
    m = figio.load("family_member_table")
    r2 = figio.load("model_evidence_classes_r2")
    integ = figio.load("model_integrity")
    wvc = figio.load("wbps_vs_curated_summary")
    fm = figio.load("family_membership")

    m = m.copy()
    m["unit_id"] = m["gene_id"].fillna(m["module10_loci"])
    if set(m["unit_id"]) != set(r2["unit_id"]):
        raise ValueError("family_member_table and model_evidence_classes_r2 describe different units")
    r2i = r2.set_index("unit_id")
    integ_i = integ.set_index("unit_id")
    # consistency with the frozen membership (gene rows)
    t = fm[fm["tag"] == "tsol_wbps"]
    union = set(t.loc[t["in_union"].astype(str) == "True", "gene_id"])
    genes = set(m.loc[(m["row_type"] == "gene") & (m["family_class"] != "family_associated_noFnIII"), "gene_id"])
    if union != genes:
        figio.note(f"{TID}: member-table genes differ from the freeze: {sorted(union ^ genes)}")
        print(f"WARNING {TID}: member-table gene rows differ from the frozen union: {sorted(union ^ genes)}",
              file=sys.stderr)
    n_oaf = int((t["in_OAF"].astype(str) == "True").sum())
    n_onca = int((t["in_oncA_like"].astype(str) == "True").sum())
    n_mixed = int(((t["in_OAF"].astype(str) == "True") & (t["in_oncA_like"].astype(str) == "True")).sum())

    m["_rt"] = (m["row_type"] != "gene").astype(int)
    m["_c"] = m["family_class"].map(CLASS_ORDER.index)
    m["_t"] = m["named_type"].map(lambda v: B.type_order(v) if not str(v).startswith(("not_applicable", "divergent"))
                                  else 99)
    m = m.sort_values(["_rt", "_c", "_t", "unit_id"])
    rows = []
    for r in m.itertuples():
        q = r2i.loc[r.unit_id]
        same_model = str(q.r2_model) == str(r.model_selected)
        # HANDOVER (S-006): egg class on the selected model, fragments over its coding and UTR introns
        egg_cls = str(r.egg_rna_evidence_selected_model)
        if egg_cls == "not_assessable_single_exon":
            egg = B.EGG_CLASS[egg_cls]
        else:
            egg = (f"{B.EGG_CLASS[egg_cls]} ({int(r.egg_spliced_selected_coding_plus_utr_unique_rep1):,}/"
                   f"{int(r.egg_spliced_selected_coding_plus_utr_unique_rep2):,})")
        partners = str(q.fragment_partners)
        frag = FRAGMENT[str(q.fragment_flag)]
        if str(q.fragment_flag) != "none" and partners not in ("none", "nan"):
            ps = [p for p in partners.split(";") if p.startswith("TsM_")]
            if ps:
                frag += f"; with {', '.join(ps)}"
        is_gene = r.row_type == "gene"
        rows.append(dict(
            row_type="annotated gene model" if is_gene else "locus without a gene model",
            gene=r.gene_id if is_gene else NA,
            loci=short_locus(r.module10_loci), contig=contig(r.contig),
            family_class=B.FAMILY_CLASS_WORDS[r.family_class], named_type=named_type(r), name=name(r.corrected_name),
            model=model(q.r2_model),
            protein_aa=int(r.protein_length) if same_model and pd.notna(r.protein_length) else NS,
            introns=(f"{int(r.n_introns_supported)}, {int(r.n_introns_contradicted)}, {int(r.n_introns)}"
                     if same_model and not pd.isna(r.n_introns) else NS),
            evidence=B.MODEL_CLASS[R2_TO_DISPLAY[q.r2_within_contig_class]],
            fragment=frag,
            integrity=(integrity(integ_i.loc[r.unit_id]) if r.unit_id in integ_i.index and
                       str(integ_i.loc[r.unit_id, "model_selected"]) == str(q.r2_model) else NS),
            topology=topology(r.secretion_prediction, str(q.protein_prediction_status)),
            egg=egg,
            other_stages=stages(r.non_egg_stage_groups_with_spliced_reads) if is_gene else NS,
            depth_median=fx(r.depth_ratio_median_5lib, 2),
            variant_forms=variant_forms(r.published_variant_forms),
            pub_name=published(r.published_name), pub_imm=published(r.published_immunisation_result),
            pub_imm_ref=published(r.published_immunisation_reference),
            pub_loc=published(r.published_localisation_stage),
            pub_loc_ref=published(r.published_localisation_reference)))
    df = B.frame(rows, COLS)

    # class counts (the counts behind Fig 5C) and the WBPS19 / curated comparison
    ev = r2["r2_evidence_class"].value_counts()
    within = r2["r2_within_contig_class"].map(R2_TO_DISPLAY).map(B.MODEL_CLASS).value_counts()
    ff = r2["fragment_flag"].value_counts()
    counts = "; ".join(f"{lab} {int(within.get(lab, 0))}" for lab in B.MODEL_CLASS.values())
    r2words = dict(RNA_supported_complete=B.MODEL_CLASS["RNA_supported"],
                   RNA_supported_partial=B.MODEL_CLASS["RNA_partially_supported"],
                   contradicted=B.MODEL_CLASS["contradicted_by_RNA"],
                   fragment_of_gene_split_across_contigs="probable fragment of a gene split across contigs",
                   homology_only=B.MODEL_CLASS["homology_only"],
                   single_exon_not_assessable=B.MODEL_CLASS["not_assessable_single_exon"])
    unknown = set(ev.index) - set(r2words)
    if unknown:
        raise ValueError(f"unknown round-2 evidence classes {sorted(unknown)}")
    r2counts = "; ".join(f"{w} {int(ev.get(k, 0))}" for k, w in r2words.items())
    flags = "; ".join(f"{FRAGMENT[k]} {int(ff.get(k, 0))}" for k in FRAGMENT if k != "none")
    w = wvc[wvc["comparison_set"].str.startswith("all_")].iloc[0]
    n_genes = int((m["row_type"] == "gene").sum())
    n_nofn = int((m["family_class"] == "family_associated_noFnIII").sum())
    foot = (
        f"{len(df)} rows: {n_genes} annotated gene models of the WBPS19 gene set ({n_oaf} carry OAF units, "
        f"{n_onca} oncA-like units, {n_mixed} both; {n_nofn} carry no FnIII unit and are not counted) and "
        f"{len(df) - n_genes} loci without a gene model.",
        f"Gene-model classes over all rows ({{ref:gene_models.C}}): {r2counts}. The column gives the class within "
        f"each contig: {counts}. Fragment flags: {flags}.",
        "Gene-model evidence class: RNA-supported, every intron supported by spliced RNA-seq reads, ESTs or published "
        "cDNA; RNA-supported in part, some introns; contradicted by RNA, an intron conflicts with spliced reads; "
        "homology only, no RNA support; single exon, not assessable.",
        f"WBPS19 versus curated homology models at {int(w.n_loci_compared)} loci: {int(w.n_identical_models)} "
        f"identical, {int(w.n_differ_from_curated)} differ; RNA supports the curated model at "
        f"{int(w.n_correction_of_WBPS_supported_by_RNA)} loci ({short_locus(w.loci_correction_supported)}) and the "
        f"WBPS19 model at {int(w.n_RNA_supports_WBPS_against_curated)} loci.",
        "Predicted topology (DeepSig, TMbed, PredGPI) of the protein of the model used; no prediction is given for "
        "fragments or N-terminally incomplete models. TM, transmembrane; GPI, glycosylphosphatidylinositol; aa, amino "
        "acids.",
        "Egg RNA evidence class of the selected model, from unique spliced fragments over its coding and untranslated-region "
        "introns in the two stool-derived egg libraries; no spliced read "
        "does not show that a gene is silent. Other stage groups: T. solium RNA-seq stage groups other than eggs with at least "
        "one unique spliced fragment on the model.",
        "Depth relative to single-copy depth: median over the five interpretable libraries (per library in "
        "{ref:ts_locus_copy_number}).",
        "Loci are identifiers of this study; contigs of the WBPS19 assembly.",
        "Published results as curated from the cited papers (full text or abstract); the statistics of the cited papers are left "
        "out (house style).",
    )
    B.write(TID, df, title="All family gene models: selected model, evidence, integrity, predictions, stage "
                           "evidence, copy number",
            footnotes=foot, column_labels=LABELS,
            number_formats={"depth_median": B.fx_format}, identifier_columns=("contig", "gene", "loci"),
            allow_words=("a novel proposed surface protein with homology to T. ovis 45W antigen, ToW5/7",
                         "no surface staining", "on the surface of activated oncospheres", "no staining on the surface of",
                         "the 152-aa B-type transcript of this gene (TSO45-4B, AF267119.1)"))


if __name__ == "__main__":
    figio.main_guard(main, TID)
