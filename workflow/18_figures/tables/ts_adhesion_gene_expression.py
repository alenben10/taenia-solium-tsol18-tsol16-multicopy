"""ts_adhesion_gene_expression - Per-gene TPM of the adhesion-domain genes per T. solium stage group, with the egg
RNA evidence class.

The per-gene values of the former adhesion-expression heat map (A-095); data logic of figS20_adhesion_expression:
the canonical strict adhesion-domain gene set of the WBPS19 gene set (adhesome_master in_strict == 1; size checked
against the canonical count and the key numbers), grouped by primary adhesion-domain family in the census order
(spanner rows), within a family by gene identifier; the egg RNA evidence class (never egg TPM); mean TPM per stage
group in the stage order of consistency_rules section 5; TPM withheld where the gene model is flagged unreliable for
salmon TPM (stated in a note). Long table: XLSX and TSV; the printed form is the column dictionary.
Inputs: adhesome_master, adhesome_counts_canonical, adhesion_families_config, gene_stage_summary, egg_evidence_genes,
rnaseq_samples; key numbers adhesome_strict.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio, sem, textlib  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_adhesion_gene_expression"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

UNRELIABLE = "salmon TPM unreliable"


def _name(n):
    """published or adopted name in the form of the member tables (no retired labels)"""
    n = str(n)
    if n in ("nan", "", "unnamed"):
        return NA
    n = re.sub(r"\s*\((?:probable pseudogene|contig edge)\)", "", n)
    n = n.replace("TSO45-like (contig_01377)", "TSO45 type")
    n = re.sub(r"TSO45-type locus (L\d+)", r"TSO45 type (\1)", n)
    n = re.sub(r"\blocus (L\d+)", r"(\1)", n)
    return B.retire(n)


OAF_FAMILY = "taeniid_onco_antigen"


def oaf_selected_classes(genes):
    """HANDOVER (S-006): the egg RNA evidence class of the oncosphere-antigen family is the class of the SELECTED
    model (coding and UTR introns; family member table); the class counts on the WBPS19 annotation are a superseded
    basis and are not printed. Returns {gene_id: class} for the given OAF genes; counts asserted against the keys."""
    fmt = figio.load("family_member_table", usecols=["gene_id", "row_type", "egg_rna_evidence_selected_model"])
    fmt = fmt[fmt["row_type"] == "gene"].set_index("gene_id")["egg_rna_evidence_selected_model"].astype(str)
    missing = sorted(set(genes) - set(fmt.index))
    if missing:
        raise AssertionError(f"OAF genes without a row in the family member table: {missing[:5]}")
    out = {g: fmt[g] for g in genes}
    counts = pd.Series(out).value_counts()
    for cls in list(B.EGG_CLASS):
        key = int(float(textlib.value(f"egg_class_oaf42_new_{cls}")))
        if int(counts.get(cls, 0)) != key:
            raise AssertionError(f"OAF egg class {cls}: {int(counts.get(cls, 0))} models, key {key}")
    return out


def main():
    master = figio.load("adhesome_master", low_memory=False)
    canon = figio.load("adhesome_counts_canonical")
    cfg = figio.load("adhesion_families_config")
    gss = figio.load("gene_stage_summary")
    egg = figio.load("egg_evidence_genes", usecols=["gene_id", "egg_rna_evidence", "assessable"])
    samples = figio.load("rnaseq_samples")
    from figstyle import names as N   # the one display name per adhesion family
    st = master[master.in_strict.astype(int) == 1].copy()
    n_key = int(float(textlib.value("adhesome_strict")))
    n_can = int(canon.loc[canon.species_tag == "tsol_wbps", "strict_new"].iloc[0])
    if not (len(st) == n_key == n_can):
        raise AssertionError(f"strict set: {len(st)} genes in adhesome_master, key {n_key}, canonical {n_can}")
    stages = [s for s in sem.stages("tsol")]
    tpm_stages = [s for s in stages if s.value != "egg"]
    g = gss.set_index("gene_id")
    e = egg.set_index("gene_id")
    lib = samples[samples.included.astype(str).str.lower() == "yes"]
    n_lib = lib.groupby("stage_group").run.size()
    fam_rank = {f: i for i, f in enumerate(cfg.family_id)}
    st["_r"] = st.primary_family.map(lambda f: fam_rank.get(f, len(fam_rank)))
    oaf_sel = oaf_selected_classes(sorted(st.loc[st.primary_family == OAF_FAMILY, "gene_id"]))
    rows = []
    for r in st.sort_values(["_r", "gene_id"]).itertuples():
        fam = N.adhesion_family(r.primary_family) if r.primary_family in N.ADHESION_FAMILIES else str(r.primary_family)
        withheld = UNRELIABLE in str(r.expression_reliability_flag)
        ev = str(e.loc[r.gene_id, "egg_rna_evidence"])
        if r.primary_family == OAF_FAMILY:
            ev = oaf_sel[r.gene_id]
        egg_cls = B.EGG_CLASS.get(ev, B.EGG_CLASS.get("not_assessable_single_exon") if ev == "not_assessable" else ev)
        row = dict(family=fam, gene=r.gene_id,
                   name=_name(r.corrected_name),
                   egg=egg_cls)
        for s in tpm_stages:
            v = g.loc[r.gene_id, f"mean_TPM__{s.value}"]
            row[s.value] = tablelib.Mark(B.NS, "withheld") if withheld else B.fx(v, 1)
        rows.append(row)
    cols = ["family", "gene", "name", "egg"] + [s.value for s in tpm_stages]
    df = B.frame(rows, cols)
    labels = {"family": "Adhesion-domain family", "gene": "WBPS19 gene", "name": "Name",
              "egg": "Egg RNA evidence class"}
    labels.update({s.value: f"{s.label} (n = {int(n_lib.get(s.value, 0))}), mean TPM" for s in tpm_stages})
    notes = {"family": "primary adhesion-domain family (census order)", "gene": "WBPS19 gene identifier",
             "name": "published name where one exists", "egg": "egg RNA evidence class from unique spliced fragments "
             "in the two stool-derived egg libraries (TPM is not used for eggs); oncosphere-antigen family: class of "
             "the selected model, coding and untranslated-region introns; other families: on the WBPS19 annotation"}
    notes.update({s.value: f"mean TPM over the {int(n_lib.get(s.value, 0))} libraries of the stage group"
                  for s in tpm_stages})
    n_w = int(st.expression_reliability_flag.fillna("").str.contains(UNRELIABLE).sum())
    B.write(TID, df, title="Per-gene TPM of the adhesion-domain genes of Taenia solium per stage group, with the egg "
                           "RNA evidence class",
            notes=() if not n_w else (tablelib.Note(f"TPM withheld for {n_w} gene models whose WBPS19 transcript is contradicted by RNA "
                                 "or differs from the selected model; their spliced-read support per stage is in "
                                 "{ref:stage_tsol}.", key="withheld"),),
            footnotes=("TPM: transcripts per million, mean over the libraries of a stage group; rows are not compared "
                       "between studies.",
                       "Egg RNA evidence class: for the genes of the oncosphere-antigen family, the class of the selected "
                       "model over its coding and untranslated-region introns ({ref:ts_gene_models}); for all other "
                       "genes, the class on the introns of the WBPS19 annotation."),
            column_labels=labels, column_notes=notes, group_column="family",
            number_formats={s.value: B.fx_format for s in tpm_stages}, identifier_columns=("gene",))


if __name__ == "__main__":
    figio.main_guard(main, TID)
