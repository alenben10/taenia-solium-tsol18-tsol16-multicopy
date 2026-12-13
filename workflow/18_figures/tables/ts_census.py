"""ts_census - Adhesion-domain census: family definitions, counts per gene set, the one comparison.

Inputs (registry names):
  adhesion_families_config   family_id, family_label, tier, pfam_accessions, interpro_accessions
  census_counts              family x gene set x definition (permissive / strict) x count_mode; per_10k_genes
  adhesome_counts_canonical  per gene set totals (permissive_new, strict_new; *_old columns are superseded, not read)
  adhesion_comparison        the one comparison (row 'primary'): counts, odds ratio and its exact conditional
                             interval; the p column is never read
  census_call_stability      call of each family per definition over the robustness conditions (effect sizes only)
  adhesome_master            T. solium adhesion-domain genes: in_strict, in_permissive, primary_family, family_class_r1
Parts: A one row per adhesion family (definition, T. solium WBPS19 counts, T. solium classes, call stability);
B all families together per gene set; C the one comparison defined in response to review; D every family x every
other gene set (TSV only: the Markdown/DOCX show parts A-C). Strict cross-species values appear only in this table.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_census"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["part", "family", "definition", "species", "gene_set", "perm_n", "perm_10k", "strict_n", "strict_10k",
        "detail"]
LABELS = {"part": "Part", "family": "Adhesion family", "definition": "Definition (Pfam / InterPro)",
          "species": "Species", "gene_set": "Gene set", "perm_n": "Permissive (n)",
          "perm_10k": "Permissive per 10,000 genes", "strict_n": "Strict (n)", "strict_10k": "Strict per 10,000 genes",
          "detail": "T. solium classes; call stability; comparison"}
PARTS = {"A": "A. Families: definition and T. solium (WBPS19 gene set)",
         "B": "B. All adhesion families, per gene set (genes counted once)",
         "C": "C. The one comparison defined in response to review",
         "D": "D. Families per gene set"}
FAMILY_OVERRIDE = {"taeniid_onco_antigen": "FnIII-like oncosphere-antigen family (OAF)",
                   "fn3_excl_onco_antigen": "Fibronectin type III domain proteins without OAF units",
                   "oncA_like_FnIII_group": "oncA-like FnIII group"}
DEFINITION_OVERRIDE = {"taeniid_onco_antigen": "OAF units under the family rule of this study (bit scores)",
                       "fn3_excl_onco_antigen": "PF00041, OAF genes removed",
                       "oncA_like_FnIII_group": "oncA-like units under the family rule of this study"}
CLASS_WORDS = {"OAF_member": "OAF units", "OAF_oncA_mixed": "OAF and oncA-like units", "oncA_like": "oncA-like units",
               "generic_FnIII": "generic FnIII units", "no FnIII-like unit": "no FnIII-like unit",
               "family_associated_noFnIII": "associated with the family, no FnIII unit"}
CALL_WORDS = {"expanded": "higher per 10,000 genes in taeniid gene sets", "depleted":
              "lower per 10,000 genes in taeniid gene sets", "none": "no difference called"}


def definition(r) -> str:
    if r.family_id in DEFINITION_OVERRIDE:
        return DEFINITION_OVERRIDE[r.family_id]
    acc = [str(x) for x in (r.pfam_accessions, r.interpro_accessions) if isinstance(x, str) and x.strip()]
    return " / ".join(a.replace(";", ", ") for a in acc) if acc else "protein name only (no domain accession)"


def stability(st: pd.DataFrame, fam: str) -> str:
    out = []
    for dfn in ("permissive", "strict"):
        s = st[(st["family_id"] == fam) & (st["definition"] == dfn)]
        if not len(s):
            continue
        s = s.iloc[0]
        n, k = int(s.n_conditions), int(s.n_pass)
        if n == 0:
            out.append(f"{dfn}: not detected in any gene set")
            continue
        call = CALL_WORDS[str(s.candidate_call)]
        if str(s.candidate_call) == "none":
            out.append(f"{dfn}: no difference called under any of {n:,} conditions")
        else:
            out.append(f"{dfn}: {call} under {k:,}/{n:,} conditions")
    return "; ".join(out) if out else B.NS


def main():
    cfg = figio.load("adhesion_families_config")
    cnt = figio.load("census_counts")
    tot = figio.load("adhesome_counts_canonical", usecols=["species_tag", "n_genes", "permissive_new", "strict_new"])
    cmp_ = figio.load("adhesion_comparison", usecols=["row_id", "comparison", "test_with", "test_without", "bg_with",
                                                      "bg_without", "odds_ratio_conditional_mle", "or_ci95_lo",
                                                      "or_ci95_hi"])
    st = figio.load("census_call_stability")
    master = figio.load("adhesome_master")
    asc = figio.load("ips_ascertainment")
    # families the census could not score (S-033): the SAME rule as the census figure (its function, its input)
    import importlib
    fig = importlib.import_module("figS_adhesion_census")
    unscored = fig.unscored_families(cfg, asc)

    fam_order = list(cfg["family_id"]) + [f for f in cnt["family_id"].unique()
                                          if f not in set(cfg["family_id"]) and f != "ALL_ADHESOME"]
    labels = dict(zip(cfg["family_id"], cfg["family_label"]))
    labels.update(FAMILY_OVERRIDE)
    from figstyle import names as N   # the one display name per adhesion family (A-096)
    labels.update({f: N.adhesion_family(f) for f in labels if f in N.ADHESION_FAMILIES})
    ml = cnt[cnt["count_mode"] == "multilabel"]
    legacy = set(cfg.loc[cfg["tier"] == "legacy_not_adhesion", "family_id"])

    def counts(fam, tag):
        out = {}
        if fam in unscored:                         # not assessed, never 0: printed NA where the figure hatches
            return {"permissive": (NS, NS), "strict": (NS, NS)}
        for dfn in ("permissive", "strict"):
            x = ml[(ml["family_id"] == fam) & (ml["species_tag"] == tag) & (ml["definition"] == dfn)]
            if len(x):
                out[dfn] = (B.zero_nd(x.iloc[0].n_genes), fx(x.iloc[0].per_10k_genes, 1))
            elif fam in legacy:
                out[dfn] = (NA, NA)
            else:
                out[dfn] = (NS, NS)
        return out

    defs = {r.family_id: definition(r) for r in cfg.itertuples()}
    defs.update(DEFINITION_OVERRIDE)

    def defn(fam):
        return defs.get(fam, NS)

    rows = []
    tsol = master
    for fam in fam_order:
        c = counts(fam, "tsol_wbps")
        g = tsol[tsol["primary_family"] == fam]
        comp = g[g["in_permissive"] == 1]["family_class_r1"].value_counts()
        cls = (", ".join(f"{CLASS_WORDS.get(k, k)} {int(v)}" for k, v in comp.items()) if len(comp) else "")
        detail = (f"T. solium permissive genes with this primary family by units carried: {cls}. " if cls else "") \
            + (f"not scored in the gene sets: {unscored[fam]}" if fam in unscored else
               f"Call: {stability(st, fam)}" if fam not in legacy else "not counted: not an adhesion family "
               "(kept in the family configuration for completeness)")
        rows.append(dict(part=PARTS["A"], family=labels[fam], definition=defn(fam),
                         species=B.species_name("tsol_wbps"), gene_set=B.gene_set_label("tsol_wbps"),
                         perm_n=c["permissive"][0], perm_10k=c["permissive"][1], strict_n=c["strict"][0],
                         strict_10k=c["strict"][1], detail=detail))
    tot = tot.assign(_k=tot["species_tag"].map(B.species_key)).sort_values("_k")
    for r in tot.itertuples():
        rows.append(dict(part=PARTS["B"], family="all adhesion families", definition=NA,
                         species=B.species_name(r.species_tag), gene_set=B.gene_set_label(r.species_tag),
                         perm_n=int(r.permissive_new), perm_10k=fx(r.permissive_new / r.n_genes * 1e4, 1),
                         strict_n=int(r.strict_new), strict_10k=fx(r.strict_new / r.n_genes * 1e4, 1),
                         detail=f"gene set of {int(r.n_genes):,} annotated gene models"))
    p = cmp_[cmp_["row_id"] == "primary"].iloc[0]
    n_t, n_b = int(p.test_with + p.test_without), int(p.bg_with + p.bg_without)
    rows.append(dict(
        part=PARTS["C"], family="adhesion families with Pfam gathering-threshold evidence, OAF and oncA-like genes "
                                "removed", definition=NA, species=B.species_name("tsol_wbps"),
        gene_set=B.gene_set_label("tsol_wbps"), perm_n=NA, perm_10k=NA, strict_n=NA, strict_10k=NA,
        detail=(f"genes in orthogroups found only in cestode gene sets or narrower: {int(p.test_with)}/{n_t:,} "
                f"adhesion-family genes against {int(p.bg_with):,}/{n_b:,} other genes with Pfam "
                f"gathering-threshold domains; odds ratio {p.odds_ratio_conditional_mle:.2f} (exact conditional 95 % "
                f"interval {p.or_ci95_lo:.2f}–{p.or_ci95_hi:.2f})")))
    disp_n = len(rows)
    tags = sorted(ml["species_tag"].unique(), key=B.species_key)
    for fam in fam_order:
        for tag in tags:
            if tag == "tsol_wbps":
                continue
            c = counts(fam, tag)
            rows.append(dict(part=PARTS["D"], family=labels[fam], definition=defn(fam),
                             species=B.species_name(tag), gene_set=B.gene_set_label(tag),
                             perm_n=c["permissive"][0], perm_10k=c["permissive"][1], strict_n=c["strict"][0],
                             strict_10k=c["strict"][1], detail=NA))
    df = B.frame(rows, COLS)
    disp = df.iloc[:disp_n].reset_index(drop=True)

    strict = master[master["in_strict"] == 1]["family_class_r1"].value_counts()
    strict_txt = "; ".join(f"{CLASS_WORDS.get(k, k)} {int(v)}" for k, v in strict.items())
    allrow = cnt[(cnt["family_id"] == "ALL_ADHESOME") & (cnt["species_tag"] == "tsol_wbps") &
                 (cnt["definition"] == "permissive")]
    foot = (
        "Permissive: at least one adhesion family by any evidence; strict: the genes of the permissive set "
        "with an adhesion-type domain predicted extracellular under one topology rule applied to every gene set "
        "(predicted signal peptide or TM segment). Family counts count a gene in every family it carries; part B "
        "counts each gene once. Per 10,000 genes: per 10,000 annotated gene models of the gene set.",
        f"T. solium strict set: {int(strict.sum())} annotated gene models; by units carried: {strict_txt}.",
        "Call stability: the call of the family (higher or lower per 10,000 genes in taeniid gene sets than in the "
        "other gene sets, or no difference) repeated under every combination of definition, normalisation and "
        "comparison set; the number of conditions giving the call is shown. Descriptive; no inference.",
        "Part C: one comparison defined in response to review, with its odds ratio and exact conditional 95 % "
        "interval; no other comparison was made.",
        "Part D (each family in every other gene set) is in the TSV file. Species are named in full; T. solium gene "
        "sets: WBPS19 gene set (PRJNA170813) and GenBank annotation.",
        "Pfam gathering-threshold evidence: domain hits at or above the Pfam gathering threshold. TM, transmembrane.",
    )
    if len(allrow) and int(allrow.iloc[0].n_genes) != int(tot.loc[tot["species_tag"] == "tsol_wbps",
                                                                    "permissive_new"].iloc[0]):
        print(f"WARNING {TID}: all-family permissive count of T. solium differs between census_counts "
              f"({int(allrow.iloc[0].n_genes)}) and adhesome_counts_canonical", file=sys.stderr)
    B.write(TID, df, display=disp, display_note="Full table (parts A to D) in the TSV file.",
            title="Adhesion-domain census: family definitions, counts per gene set, the one comparison",
            footnotes=foot, column_labels=LABELS, species_columns=("species",),
            number_formats={"perm_10k": B.fx_format, "strict_10k": B.fx_format})


if __name__ == "__main__":
    figio.main_guard(main, TID)
