"""ts_egg_evidence - Egg RNA evidence per gene.

Inputs (registry names):
  egg_evidence_genes           all WBPS19 genes: n_exons, n_introns_annotated, unique spliced and exon fragments per
                               egg library, assessable, splicing_assessable, egg_rna_evidence (calibrated class)
  egg_rna_evidence_definitions class rules and parameters (K, S) of the scale
  egg_spliced_ladder           the ladder k = 1 ... behind K (footnote)
Rows: every WBPS19 gene (TSV). The Markdown/DOCX show the genes of the strongest class only, with the per-class
counts in a footnote ('full table in the TSV file'). The calibrated egg-specific list of module 14
(egg_specific_genes_calibrated) is not used: it ranks genes by egg TPM, a measure the wording rules retire (W7).
Membership-independent: no family column (family genes are in Table S16 and Table 3).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_egg_evidence"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["gene", "n_exons", "n_introns", "sp1", "sp2", "ex1", "ex2", "cls", "assess"]
LIB1, LIB2 = "SRR14668032", "SRR14668033"
LABELS = {"gene": "WBPS19 gene", "n_exons": "Exons (n)", "n_introns": "Annotated introns (n)",
          "sp1": f"Unique spliced fragments, egg library 1 ({LIB1})",
          "sp2": f"Unique spliced fragments, egg library 2 ({LIB2})",
          "ex1": "Unique exon fragments, egg library 1", "ex2": "Unique exon fragments, egg library 2",
          "cls": "Egg RNA evidence class, WBPS19 annotation (genome-wide scale)", "assess": "Assessability"}
EXTRA_CLASS = {"not_assessable": "not assessable (gene model identical to another, rDNA- or mtDNA-like region, or exons not "
                                 "uniquely mappable)"}
ASSESS = {"assessable": "assessable", "no_not_uniquely_mappable": "not assessable: exons not uniquely mappable",
          "no_salmon_collapsed_identical": "not assessable: identical to another gene model",
          "no_rDNA_or_mt_region": "not assessable: rDNA- or mtDNA-like region"}


def main():
    e = figio.load("egg_evidence_genes", usecols=["gene_id", "n_exons", "n_introns_annotated",
                                                  "spliced_frag_unique_rep1", "spliced_frag_unique_rep2",
                                                  "exon_frag_unique_rep1", "exon_frag_unique_rep2", "assessable",
                                                  "splicing_assessable", "egg_rna_evidence"])
    defs = figio.load("egg_rna_evidence_definitions")
    lad = figio.load("egg_spliced_ladder")

    labels = dict(B.EGG_CLASS, **EXTRA_CLASS)
    order = list(B.EGG_CLASS) + list(EXTRA_CLASS)
    unknown = sorted(set(e["egg_rna_evidence"]) - set(labels))
    if unknown:
        raise ValueError(f"unknown egg_rna_evidence values {unknown}")
    unknown = sorted(set(e["assessable"]) - set(ASSESS))
    if unknown:
        raise ValueError(f"unknown assessable values {unknown}")
    e = e.assign(_o=e["egg_rna_evidence"].map(order.index)).sort_values(["_o", "gene_id"])

    def assess(r):
        a = ASSESS[r.assessable]
        if a == "assessable" and str(r.splicing_assessable) != "True":
            return "assessable for exon fragments; no annotated intron"
        return a

    rows = [dict(gene=r.gene_id, n_exons=int(r.n_exons), n_introns=int(r.n_introns_annotated),
                 sp1=int(r.spliced_frag_unique_rep1), sp2=int(r.spliced_frag_unique_rep2),
                 ex1=int(r.exon_frag_unique_rep1), ex2=int(r.exon_frag_unique_rep2),
                 cls=labels[r.egg_rna_evidence], assess=assess(r)) for r in e.itertuples()]
    df = B.frame(rows, COLS)
    strong = "spliced_replicated_strong"
    disp = df[e["egg_rna_evidence"].values == strong].reset_index(drop=True)

    # class counts (checked against the definitions table) and the scale parameters
    n = e["egg_rna_evidence"].value_counts()
    dn = dict(zip(defs["egg_rna_evidence"], defs["n_genes"]))
    for k, v in dn.items():
        if int(n.get(k, 0)) != int(v):
            figio.note(f"{TID}: class {k}: {int(n.get(k, 0))} genes in egg_evidence_genes, {v} in the definitions")
            print(f"WARNING {TID}: class {k} count differs between inputs ({int(n.get(k, 0))} vs {v})",
                  file=sys.stderr)
    counts = "; ".join(f"{labels[k]} {int(n.get(k, 0)):,}" for k in order)
    par = str(defs["parameters"].dropna().iloc[0])
    s_val = re.search(r"\bS = (\d+)", par)
    fold = re.search(r">= (\d+)-fold", par)
    if not (s_val and fold):
        raise ValueError(f"parameters of the egg scale not found in: {par!r}")
    kr = lad[lad["chosen_K"].astype(str) == "True"].iloc[0]
    ladder = "; ".join(f"k = {int(r.k)}: {int(r.rep1)}, {int(r.rep2)}, {int(r.both)} "
                       f"(expected {r.expected_both_if_independent:.2f})" for r in lad.itertuples())
    foot = (
        f"Every WBPS19 gene ({len(df):,}) is in the TSV file; this rendering lists the {len(disp)} genes of the class "
        f"'{labels[strong]}'. Genes per class: {counts}.",
        f"Classes (unique spliced fragments on annotated introns): spliced, both libraries, strong, at least K = "
        f"{int(kr.k)} in each library; spliced, both libraries, at least S = {s_val.group(1)} in "
        f"each library and fewer than K in one; spliced, one library, at least S in exactly one library; no spliced "
        f"read, a multi-exon model with no spliced fragment in either library; single exon, not assessable, no "
        f"annotated intron.",
        "Scale: the genome-wide calibrated scale on the WBPS19 annotated introns (all genes). The OAF gene models are "
        "classed on their selected models (coding and UTR introns) in {ref:t_named_members} and {ref:stage_tsol.A}; "
        "where a selected model differs from the annotation the two classes can differ.",
        "No spliced read does not show that a gene is silent: two stool-derived egg libraries of unknown maturity, "
        "mostly genomic DNA, few cells sampled. Exon fragments are given for reference and are not used for the "
        "class.",
        f"K was chosen from the ladder of k (genes with at least k unique spliced fragments in library 1, in library 2 "
        f"and in both, and the number expected in both for two independent gene lists of the same sizes, out of "
        f"{int(lad['n_denominator'].iloc[0]):,} genes with annotated introns): {ladder}. K is the smallest k at "
        f"which the observed number in both libraries exceeds the expected number at least {fold.group(1)}-fold; it was "
        f"chosen "
        f"after inspecting the ladder.",
    )
    B.write(TID, df, display=disp, display_note="Full table (every WBPS19 gene) in the TSV file.",
            title="Egg RNA evidence per gene", footnotes=foot, column_labels=LABELS)


if __name__ == "__main__":
    figio.main_guard(main, TID)
