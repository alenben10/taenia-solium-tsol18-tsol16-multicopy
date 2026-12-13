"""ts_mixed_architecture - Spliced-read check of the mixed-architecture gene models (OAF and oncA-like units in one
gene model).

Content of the former drawn table of the other-gene-structures figure (A-082), now a table. Data logic of
figS14_other_gene_structures.data_b: one row per mixed-architecture gene model (24), grouped by species in the
canonical order (T. solium WBPS19 gene set before the GenBank annotation); unique spliced fragments at each bridge
intron (the intron between the OAF and the oncA-like units), summed over the RNA-seq libraries of the species (for
T. solium the two full-depth egg libraries replace their subsets; EST / cDNA rows are not RNA-seq); fragments joining
the units by the model introns or by another path; libraries summed; the result of the check.
Inputs: mixed_architecture_check_r2, mixed_architecture_introns_r2.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_mixed_architecture"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Spliced-read check of the mixed-architecture gene models"
RESULT = {"verified_single_transcript": "one transcript, verified",
          "partly_supported": "partly supported",
          "untested_no_expression": "not examinable: not expressed",
          "untested_no_transcript_data": "not examinable: no transcript data",
          "contradicted_fused_model": "contradicted: fused gene models"}
EGG_FULL = ("SRR14668032", "SRR14668033")


def main():
    ev = figio.load("mixed_architecture_check_r2")
    iv = figio.load("mixed_architecture_introns_r2")
    order = {k: i for i, k in enumerate(sem.SPECIES_ORDER)}
    ev = ev.copy()
    ev["_sp"] = ev.tag.map(lambda t: order[sem.species_entry(t).key])
    ev["_sub"] = ev.tag.map(lambda t: 1 if t == "tsol_gb" else 0)
    ev = ev.sort_values(["_sp", "_sub", "gene_id"]).reset_index(drop=True)
    br = iv[iv.is_bridge_intron.astype(str).str.lower() == "true"].copy()
    tsol_sub = br.library.isin(EGG_FULL) & br.species.eq("Taenia solium")
    br = br[~tsol_sub & ~br.library.eq("EST_or_cDNA")]
    nl = br.groupby("model_key").library.nunique()
    bsum = br.groupby(["model_key", "intron_index"], as_index=False).fragments_unique.sum()
    unknown = set(ev.mixed_class) - set(RESULT)
    if unknown:
        raise ValueError(f"unknown result classes {sorted(unknown)}")
    rows = []
    for r in ev.itertuples():
        tested = r.mixed_class != "untested_no_transcript_data"
        bb = bsum[bsum.model_key == r.model_key].sort_values("intron_index")
        vals = [int(v) for v in bb.fragments_unique]
        res = RESULT[r.mixed_class]
        if r.mixed_class == "verified_single_transcript" and str(r.bridge_rerouted_A1) not in ("none", "nan"):
            res = "one transcript, verified through an unannotated exon"
        sp = sem.species_entry(r.tag).full + (", GenBank annotation" if r.tag == "tsol_gb" else
                                              (", WBPS19 gene set" if r.tag == "tsol_wbps" else ""))
        row = dict(species=sp, gene=r.gene_id, order=str(r.unit_order).replace(";", ", "),
                   nbridge=int(r.n_bridge_introns))
        for k in (1, 2, 3):
            if k > int(r.n_bridge_introns):
                row[f"b{k}"] = NA
            elif not tested:
                row[f"b{k}"] = NS
            else:
                v = vals[k - 1] if len(vals) >= k else 0
                row[f"b{k}"] = A.zero_nd(v)
        row["join"] = (A.zero_nd(int(r.tie_fragments_model_introns) + int(r.tie_fragments_other_path)) if tested
                       else NS)
        row["nlib"] = int(nl.get(r.model_key, 0)) if tested else NS
        row["result"] = res
        rows.append(row)
    if len(rows) != len(ev):
        raise AssertionError("one row per mixed-architecture gene model")
    df = A.frame(rows, ["species", "gene", "order", "nbridge", "b1", "b2", "b3", "join", "nlib", "result"])
    labels = {"species": "Species and gene set", "gene": "Gene model", "order": "Units, N- to C-terminal",
              "nbridge": "Bridge introns (n)", "b1": "Bridge intron 1", "b2": "Bridge intron 2",
              "b3": "Bridge intron 3", "join": "Fragments joining the units", "nlib": "Libraries summed (n)",
              "result": "Result of the check"}
    notes = (
        tablelib.Note("Unique spliced fragments at the intron between an OAF unit and an oncA-like unit of the model, "
                      "summed over the RNA-seq libraries of the species (Taenia solium: the libraries of the "
                      "stage atlas with the two egg libraries at full depth).", header=("b1", "b2", "b3")),
        tablelib.Note("Fragments that connect the exons of the two kinds of unit, through the model introns or "
                      "through another path.", header="join"),
        tablelib.Note("One transcript, verified: every bridge intron carries spliced fragments; partly supported: "
                      "some do; contradicted: the reads join the units to other genes; not examinable: no reads of "
                      "the gene, or no transcript data for the species.", header="result"),
    )
    A.write(TID, df, title=TITLE, notes=notes, column_labels=labels, group_column="species",
            number_formats=A.numeric_formats(df),
            abbreviations="OAF, unit of the FnIII-like oncosphere-antigen family; gen, generic FnIII unit; oncA, "
                          "oncA-like unit")


if __name__ == "__main__":
    figio.main_guard(main, TID)
