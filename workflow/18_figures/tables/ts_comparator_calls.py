"""ts_comparator_calls - Stage calls of family genes in comparator species, with the library design.

Inputs (registry names):
  xsp_family_calls       results/xspecies_expression/family_calls_by_revised_class.tsv: species x grouping x group,
                         counts per stage call. The inference columns (frac_enriched_of_expressed, genome fractions,
                         ratio_to_genome*, inference) are not read.
  xsp_rnaseq_qc          runs per stage, low-mapping and exclusion flags (library design)
  xspecies_inputs_used   member lists used by the stage analysis (provenance)
Rows: species (canonical order) x gene group: the rule-based named types (OAF genes), OAF genes without a named
type, then the classes (OAF only, mixed, oncA-like only) and all genes. Descriptive counts, no test.
E. granulosus: its only other library (adult) contains eggs, so no oncosphere enrichment is assessed; genes are
'expressed in activated oncospheres'.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_comparator_calls"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["species", "group_kind", "group", "n_members", "n_matrix", "n_expressed", "n_enriched", "n_onc_not_enriched",
        "n_other", "n_not_expressed"]
LABELS = {"species": "Species", "group_kind": "Grouping", "group": "Gene group", "n_members": "Gene models (n)",
          "n_matrix": "In the expression matrix (n)", "n_expressed": "Expressed (n)",
          "n_enriched": "Oncosphere-enriched (n)", "n_onc_not_enriched": "Expressed in oncospheres, not enriched (n)",
          "n_other": "Maximal in another stage (n)", "n_not_expressed": "Not expressed (n)"}
CLASS_GROUPS = [("family_class", "OAF_member"), ("family_class", "OAF_oncA_mixed"), ("family_class", "oncA_like"),
                ("all_members", "all")]
NO_ENRICHMENT = {"egra"}     # consistency_rules section 5: never 'enriched' for E. granulosus


def type_group(g: str) -> str:
    if g == "divergent_unnamed":
        return f"{B.sem.FAMILY['oaf'].label} (no named type)"
    lab = B.type_label(g)
    m = re.search(r"_(d\d)$", g)
    return f"{lab} ({m.group(1)})" if m else lab


def type_key(g: str):
    if g == "divergent_unnamed":
        return (99, g)
    return (B.type_order(g), g)


def main():
    calls = figio.load("xsp_family_calls", usecols=["species_tag", "grouping", "group", "n_members", "n_in_tpm_matrix",
                                                    "n_expressed", "n_oncosphere_enriched",
                                                    "n_oncosphere_expressed_not_enriched", "n_other_stage_max",
                                                    "n_not_expressed", "n_per_stage"])
    qc = figio.load("xsp_rnaseq_qc")
    used = figio.load("xspecies_inputs_used")
    fm = figio.load("family_membership")

    species = sorted(calls["species_tag"].unique(), key=B.species_key)
    rows = []
    for sp in species:
        c = calls[calls["species_tag"] == sp]
        named = c[c["grouping"] == "OAF:named_type_call"]
        groups = [(r, "OAF genes by named type (rule-based)", type_group(r.group))
                  for r in sorted(named.itertuples(), key=lambda r: type_key(r.group))]
        for kind, g in CLASS_GROUPS:
            sub = c[(c["grouping"] == kind) & (c["group"] == g)]
            if len(sub):
                lab = "all genes carrying family units" if kind == "all_members" else B.FAMILY_CLASS_WORDS[g]
                groups.append((sub.iloc[0], "gene models by units carried", lab))
        for r, kind, lab in groups:
            no_enr = sp in NO_ENRICHMENT
            rows.append(dict(species=B.species_name(sp), group_kind=kind, group=lab,
                             n_members=int(r.n_members), n_matrix=int(r.n_in_tpm_matrix),
                             n_expressed=int(r.n_expressed),
                             n_enriched=NS if no_enr else int(r.n_oncosphere_enriched),
                             n_onc_not_enriched=NS if no_enr else int(r.n_oncosphere_expressed_not_enriched),
                             n_other=int(r.n_other_stage_max), n_not_expressed=int(r.n_not_expressed)))
    df = B.frame(rows, COLS)

    # library design per species (footnotes)
    design = []
    for sp in species:
        q = qc[qc["species_tag"] == sp]
        parts = []
        for st in B.sem.stages(sp):
            runs = q[q["stage"] == st.value]
            used_runs = runs[runs["exclude_from_calls"].astype(str) != "yes"]
            flags = []
            if (runs["low_mapping"].astype(str) == "yes").any():
                flags.append("low mapping rate")
            if (runs["exclude_from_calls"].astype(str) == "yes").any():
                flags.append(f"{int((runs['exclude_from_calls'].astype(str) == 'yes').sum())} run excluded")
            accs = ", ".join(runs["run"])
            parts.append(f"{st.label}, n = {len(used_runs)}" + (f" ({accs}" + (f"; {'; '.join(flags)}" if flags
                                                                                  else "") + ")" if accs else ""))
        design.append(f"{B.species_name(sp)}: " + "; ".join(parts) + ".")
    schemas = sorted(set(used["schema"].dropna().astype(str)))
    member_schema = ("gene lists of the stage analysis" if all(x.startswith("round-1") for x in schemas)
                     else "member lists: " + "; ".join(schemas))
    # OAF gene counts against the frozen membership
    diffs = []
    for sp in species:
        c = calls[(calls["species_tag"] == sp) & (calls["grouping"] == "family_class")]
        n_calls = int(c.loc[c["group"].isin(["OAF_member", "OAF_oncA_mixed"]), "n_members"].sum())
        n_freeze = int(((fm["tag"] == sp) & (fm["in_OAF"].astype(str) == "True")).sum())
        if n_calls != n_freeze:
            diffs.append(f"{B.species_name(sp)} {n_calls} here, {n_freeze} in the membership of this study")
    if diffs:
        print(f"WARNING {TID}: OAF gene counts differ from the freeze: {diffs}", file=sys.stderr)
    agree = ("the counts of OAF gene models equal the membership of this study" if not diffs else
             "OAF gene models differ from the membership of this study: " + "; ".join(diffs))
    foot = (
        "Calls per gene from the libraries of each species (one library per stage unless n is given): expressed, "
        "at least one stage above the expression threshold; oncosphere-enriched, highest in oncospheres and above the "
        "enrichment threshold against every other stage; maximal in another stage, highest outside oncospheres. "
        "Descriptive counts from single libraries; no inference.",
        "Library design (stage, number of libraries used, run accessions): " + " ".join(design),
        "Libraries marked 'contains eggs' hold egg material in adult segments; T. multiceps oncospheres are hatched "
        "oncospheres. E. granulosus: the only other library (adult) contains eggs, so its genes are reported as "
        "expressed in activated oncospheres; oncosphere enrichment cannot be judged (activated oncospheres and adult only).",
        "Named type: rule-based named type of the OAF units of the gene (d1, d2: first or second domain type of the "
        "45W and Tso31 two-domain architecture). Gene models in the expression matrix only can be called.",
        f"Gene lists: annotated gene models of each gene set as used by the stage analysis; "
        f"{agree}.",
    )
    B.write(TID, df, title="Stage calls of family genes in comparator species, with the library design",
            footnotes=foot, column_labels=LABELS, species_columns=("species",))


if __name__ == "__main__":
    figio.main_guard(main, TID)
