"""ts_membership - Frozen family membership: gene models and loci of all gene sets and assemblies.

The single source of truth for which annotated gene model or genome locus is in which class.
Inputs: family_membership (config/frozen/family_membership.tsv, one row per (tag, gene_id)), family_loci_membership
(config/frozen/family_loci_membership.tsv, one row per genome locus), freeze_version (config/frozen/VERSION: freeze
id, sha256 of the two tables, per-tag counts used for the consistency check), model_evidence_classes_r2 (round-2
fragment flags of the T. solium WBPS19 gene models).
Expected for the final version: fragment_flags_freeze2 = freeze 2 of config/frozen/family_membership.tsv with an
annotation column 'fragment_flag' (VERSION annotation_columns). While it is pending the flag is read from the round-2
gene-model table and the table is DRAFT (freeze 1 is not the final freeze).
Rows: species in canonical order (T. solium sub-rows WBPS19 gene set, GenBank annotation, assemblies), annotated gene
models before loci, class order OAF-only, mixed, oncA-like only, family-associated without FnIII unit, then id.
Loci of other classes (not_member, generic_FnIII, FnIII_ambiguous) are not listed.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_membership"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Family membership: gene models and loci of all gene sets and assemblies"


def _units(order) -> str:
    return NA if A.missing(order) or str(order) in ("", "NA") else str(order).replace("gen", "generic FnIII")


def main():
    genes = figio.load("family_membership", dtype={"best_OAF_unit_margin": float})
    loci = figio.load("family_loci_membership")
    gcount, lcount, fid = A.freeze_counts()
    import json
    import re
    ver = json.loads(figio.path("freeze_version").read_text(encoding="utf-8"))
    flags_col = "fragment_flag" if "fragment_flag" in ver.get("annotation_columns", []) else None
    r2 = None
    if flags_col is None:
        r2 = figio.load("model_evidence_classes_r2")
        figio.mark_draft("fragment flags read from the gene-model table: the membership table does not carry them")
    flag_of = {} if r2 is None else {str(g): f for g, f in zip(r2.gene_id, r2.fragment_flag) if not A.missing(g)}

    # consistency with the freeze record (VERSION counts)
    for tag, c in gcount.items():
        g = genes[genes.tag == tag]
        for k in ("OAF_only", "OAF_oncA_mixed", "oncA_like_only", "family_associated_noFnIII"):
            A.check(int((g.count_class == k).sum()) == int(c[k]), f"{tag} {k}: table {(g.count_class == k).sum()} "
                                                                    f"vs VERSION {c[k]}")
        A.check(int(g.in_union.astype(str).eq("True").sum()) == int(c["union"]), f"{tag} union differs from VERSION")
    for tag, c in lcount.items():
        lt = loci[loci.tag == tag]
        A.check(int(lt.in_OAF.astype(str).eq("True").sum()) == int(c["OAF"]), f"{tag} OAF loci differ from VERSION")
        A.check(len(lt) == int(c["loci"]), f"{tag} locus rows differ from VERSION")

    rows = []
    for _, r in genes.iterrows():
        cc = r.count_class
        oaf = cc in ("OAF_only", "OAF_oncA_mixed")
        if r.tag == "tsol_wbps":
            fl = r[flags_col] if flags_col else flag_of.get(str(r.gene_id))
            flag = A.FRAGMENT_FLAG.get(str(fl), str(fl)) if not A.missing(fl) else NS
        else:
            flag = NS
        rows.append(dict(_k=(A.row_key(r.tag), 0, A.COUNT_CLASS_ORDER.index(cc), str(r.gene_id)),
                         species=A.species_name(r.tag), set=A.subrow_label(r.tag), kind="annotated gene model",
                         id=str(r.gene_id), cls=A.COUNT_CLASS[cc],
                         ntype=A.named_type_cell(r.named_type_call, r.nearest_named_type) if oaf else NA,
                         units=_units(r.unit_order), n_oaf=A.integer(r.n_OAF_units), n_onca=A.integer(r.n_oncA_like_units),
                         m_oaf=A.fx(r.best_OAF_unit_margin, 1, NA), m_onca=A.fx(r.best_oncA_like_unit_margin, 1, NA),
                         flag=flag, where=NA))
    lm = loci[loci.count_class.isin(A.COUNT_CLASS_ORDER[:4])]
    for _, r in lm.iterrows():
        cc = r.count_class
        oaf = cc in ("OAF_only", "OAF_oncA_mixed")
        members = str(r.member_genes) if not A.missing(r.member_genes) and str(r.member_genes) else ""
        where = f"{A.contig(r.contig)}:{A.num(r.start)}{A.EN}{A.num(r.end)} ({r.strand})"
        if members:
            where += f"; annotated gene models: {members.replace(';', ', ')}"
        rows.append(dict(_k=(A.row_key(r.tag), 1, A.COUNT_CLASS_ORDER.index(cc), str(r.locus)),
                         species=A.species_name(r.tag),
                         set=A.assembly_label(r.tag) if r.tag in A.sem.ASSEMBLY else "genome assembly", kind="genome locus",
                         id=str(r.locus).split(":")[-1], cls=A.COUNT_CLASS[cc],
                         ntype=A.named_type_cell(r.named_type_call, r.nearest_named_type) if oaf else NA,
                         units=_units(r.unit_order), n_oaf=A.integer(r.n_OAF_units), n_onca=A.integer(r.n_oncA_like_units),
                         m_oaf=NS, m_onca=NS, flag=NA, where=where))
    rows.sort(key=lambda d: d["_k"])
    cols = ["species", "set", "kind", "id", "cls", "ntype", "units", "n_oaf", "n_onca", "m_oaf", "m_onca", "flag",
            "where"]
    df = A.frame(rows, cols)
    labels = {"species": "Species", "set": "Gene set or assembly", "kind": "Record", "id": "Gene model or locus",
              "cls": "Class", "ntype": "Named type (rule-based) or nearest type", "units": "Unit order",
              "n_oaf": "OAF units (n)", "n_onca": "oncA-like units (n)",
              "m_oaf": "Best OAF unit margin (bits)", "m_onca": "Best oncA-like unit margin (bits)",
              "flag": "Fragment flag", "where": "Position; annotated gene models on the locus"}
    sha = ver["tables"]
    n_g, n_l = int((df.kind == "annotated gene model").sum()), int((df.kind == "genome locus").sum())
    foot = (
        f"Membership table of this study (created {ver['created'][:10]}): {A.num(n_g)} annotated gene models and {A.num(n_l)} "
        "genome loci in the OAF, the oncA-like FnIII group or family-associated without FnIII unit; loci with "
        "generic FnIII units only, ambiguous FnIII units or no unit are not listed. sha256 of the "
        f"gene-model table {sha['family_membership.tsv']['sha256']}; of the locus table "
        f"{sha['family_loci_membership.tsv']['sha256']}.",
        "Class: one class per gene model or locus. OAF-only: at least one OAF unit, no oncA-like unit; mixed: units "
        "of both kinds; oncA-like only: oncA-like units, no OAF unit; family-associated, no FnIII unit: listed, "
        "never counted. 'OAF gene models' = OAF-only + mixed; 'oncA-like unit-bearing' = oncA-like only + mixed; the "
        "two numbers overlap by the mixed models and are never added.",
        "Named type: the rule-based named type of the best OAF unit; 'divergent, nearest type X' for OAF units "
        "without a named type (nearest type by bit score), 'OAF, unnamed' where no nearest type is given. Margin: "
        "bit score of the best unit of the class minus that of the best unit of any other class (membership "
        "floor 32 bits, margin 10 bits). OAF, FnIII-like oncosphere-antigen family; FnIII, fibronectin type III.",
        "Fragment flag: T. solium WBPS19 gene models only. Margins are computed for gene models only.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, species_columns=("species",),
            number_formats=A.numeric_formats(df), identifier_columns=("id", "where"),
            allow_words=tuple(sorted({m for v in df["id"].astype(str) for m in re.findall(r"EG95_\d+", v)})))


if __name__ == "__main__":
    figio.main_guard(main, TID)
