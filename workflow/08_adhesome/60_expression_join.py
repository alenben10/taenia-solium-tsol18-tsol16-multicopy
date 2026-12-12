#!/usr/bin/env python
"""Join stage-resolved expression (workflow/06_expression outputs) to the T. solium (WBPS) adhesome genes.

Revision round 1 (2026-12-12): module 08 no longer defines any expression flag itself. It READS, keyed on gene_id,
  * egg RNA evidence from results/expression/egg_evidence_genes.tsv (calibrated scale of the expression team):
      egg_rna_evidence        spliced_replicated_strong | spliced_replicated | spliced_one_library |
                              no_spliced_read_multiexon | not_assessable_single_exon | not_assessable
      egg_evidence_class      a .. f (results/expression/egg_evidence_class_definitions.tsv)
      egg_rna_evidence_use    `recommended_use` of egg_rna_evidence_definitions.tsv (yes = RNA evidence)
      egg_rna_evidence_replicated  yes for spliced_replicated(_strong) (= classes a, b1), else no
      egg_spliced_unique_rep1/2    unique spliced fragments on annotated introns per egg library
  * activation from results/expression/activation_response.tsv (ONE definition, expression module):
      activation_responsive, activation_direction, activation_up_contrasts, activation_down_contrasts,
      taurocholate_responsive (genes not in that table: not_tested).
Retired in round 1 and no longer written: the flag `egg_detected` (TPM >= 1 in an egg library; the old docstring
said "each", the code used "any") and the 5-contrast activation rule. Egg TPM is kept only
as `egg_mean_TPM_not_evidence` (salmon TPM of the two egg libraries measures mostly genomic-DNA background,
results/expression/SUMMARY.md). Thresholds are not re-implemented here.
Other columns (unchanged): mean TPM per non-egg stage group, cross-study stage of maximum and tau (confounded,
descriptive; the cross-study columns include the egg TPM), within-study tau, and the cyst-type contrast
(scolex vs vesicular bladder wall; shrunken log2FC + BH padj; scolex_vs_bladderwall = padj < 0.05 and
|log2FC| >= 1). expression_note carries the caveats instead of interpreting them.
Writes data/interpro/adhesome_work/tsol_expression_join.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[2]
E = R / "results/expression"; W = R / "data/interpro/adhesome_work"
genes = pd.read_csv(W / "all_species_adhesome_genes.tsv", sep="\t", dtype={"gene_id": str})
genes = genes[genes.species_tag == "tsol_wbps"][["gene_id"]]

gs = pd.read_csv(E / "gene_stage_summary.tsv", sep="\t")
stages = [c.replace("mean_TPM__", "") for c in gs.columns if c.startswith("mean_TPM__") and c != "mean_TPM__egg"]
keep = ["gene_id", "mean_TPM__egg"] + [f"mean_TPM__{s}" for s in stages] + ["max_stage_group_CROSS_STUDY", "max_mean_TPM",
        "tau_CROSS_STUDY_confounded", "tau__activation", "max_stage_group__activation", "tau__cysttypes",
        "max_stage_group__cysttypes"]
x = genes.merge(gs[keep], on="gene_id", how="left").rename(columns={"mean_TPM__egg": "egg_mean_TPM_not_evidence"})

# ---- egg RNA evidence (calibrated scale; read, not recomputed)
ev = pd.read_csv(E / "egg_evidence_genes.tsv", sep="\t", dtype={"gene_id": str},
                 usecols=["gene_id", "egg_rna_evidence", "egg_evidence_class", "spliced_frag_unique_rep1",
                          "spliced_frag_unique_rep2"]).set_index("gene_id")
use = pd.read_csv(E / "egg_rna_evidence_definitions.tsv", sep="\t").set_index("egg_rna_evidence").recommended_use
x["egg_rna_evidence"] = x.gene_id.map(ev.egg_rna_evidence).fillna("not_in_egg_evidence_table")
x["egg_evidence_class"] = x.gene_id.map(ev.egg_evidence_class).fillna("")
x["egg_rna_evidence_use"] = x.egg_rna_evidence.map(use).fillna("no")
x["egg_rna_evidence_replicated"] = np.where(x.egg_rna_evidence.isin(["spliced_replicated_strong", "spliced_replicated"]),
                                            "yes", "no")
x["egg_spliced_unique_rep1"] = x.gene_id.map(ev.spliced_frag_unique_rep1)
x["egg_spliced_unique_rep2"] = x.gene_id.map(ev.spliced_frag_unique_rep2)

# ---- activation (one definition, expression module; read, not recomputed)
act = pd.read_csv(E / "activation_response.tsv", sep="\t", dtype={"gene_id": str}, keep_default_na=False,
                  usecols=["gene_id", "activation_responsive", "activation_direction", "activation_up_contrasts",
                           "activation_down_contrasts", "taurocholate_responsive"]).set_index("gene_id")
for c in act.columns:
    x[c] = x.gene_id.map(act[c])
x[["activation_responsive", "taurocholate_responsive"]] = x[["activation_responsive", "taurocholate_responsive"]].fillna("not_tested")
x[["activation_direction", "activation_up_contrasts", "activation_down_contrasts"]] = \
    x[["activation_direction", "activation_up_contrasts", "activation_down_contrasts"]].fillna("")

# ---- cyst-type contrast (unchanged)
de = pd.read_csv(E / "de_results.tsv", sep="\t", usecols=["contrast", "gene", "log2FC", "padj"])
CYST = ["scolex_vs_vesicular"]
for c in CYST:
    d = de[de.contrast == c].set_index("gene")
    x[f"log2FC__{c}"] = x.gene_id.map(d.log2FC)
    x[f"padj__{c}"] = x.gene_id.map(d.padj)
sig = lambda c: (x[f"padj__{c}"] < 0.05) & (x[f"log2FC__{c}"].abs() >= 1)
x["scolex_vs_bladderwall"] = np.where(sig("scolex_vs_vesicular") & (x["log2FC__scolex_vs_vesicular"] > 0), "scolex_up",
                              np.where(sig("scolex_vs_vesicular"), "bladderwall_up", "ns"))


def note(r):
    n = ["egg libraries: 2 stool-derived libraries whose parasite signal is dominated by genomic DNA; egg TPM is not "
         "evidence of egg expression; egg RNA evidence = spliced reads only (results/expression/egg_evidence_genes.tsv)",
         "no oncosphere-only or adult sample exists",
         "max stage / cross-study tau confounded by study, platform, library chemistry and host"]
    if r.egg_rna_evidence in ("no_spliced_read_multiexon", "not_assessable_single_exon", "not_assessable"):
        n.insert(0, "no spliced egg read is not evidence of absence (detection power: results/expression/egg_detection_power.tsv)")
    return " | ".join(n)


x["expression_note"] = x.apply(note, axis=1)
x.to_csv(W / "tsol_expression_join.tsv", sep="\t", index=False)
print(x.egg_rna_evidence.value_counts().to_dict(), x.activation_responsive.value_counts().to_dict())
