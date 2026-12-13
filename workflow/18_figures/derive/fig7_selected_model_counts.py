#!/usr/bin/env python3
"""Derived table of Fig 7C (stage_tsol): unique spliced fragments on the CODING introns of the SELECTED gene model of
every OAF gene model of T. solium (WBPS19 gene set), per RNA-seq library.

Selected model and its junctions: the module-06 junction table of the selected models (egg_splice_selected_models_
introns; category 'coding' = the coding introns of the model selected by the gene-model team in model_selection, curated
where curated). Per-library counts: unique fragments of the same junction (contig, start, end) in the genome-wide
junction table of every library (junctions_genomewide); egg libraries at full depth (as in Fig 7A), every other library
on its first 10 million read pairs (splice_libraries). Normalisation per library: fragments per million primary mapped
fragments of that library (splice_libraries.primary_mapped_fragments).

The lookup is asserted equal to the analysis teams' own numbers (nothing is recomputed silently):
  * egg libraries: per-intron sums = egg_splice_selected_models_classes.coding_introns_per_intron_sum_rep1/2;
  * other stage groups: sums over the libraries of a group = the cyst_coding__<stage group> columns of that table;
  * the selected model and the family set = model_selection.model_selected / the frozen OAF membership (42 models);
  * coding introns of selected models that the gene-model team lists in model_intron_evidence carry the same egg
    counts there (egg_full_rep1_unique / egg_full_rep2_unique).
Output: figures/derived/fig7_selected_model_counts.tsv (registered as fig7_selected_model_counts), one row per gene
model x library (models without a coding intron: one row per library with state 'single exon, not assessable').
Run: cd workflow/18_figures && nice -n 10 python -B derive/fig7_selected_model_counts.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402

OUT = figio.REPO / "figures" / "derived" / "fig7_selected_model_counts.tsv"
EGG_FULL = {"SRR14668032": "SRR14668032_full", "SRR14668033": "SRR14668033_full"}
REP = {"SRR14668032": "rep1", "SRR14668033": "rep2"}


def main():
    cls = figio.load("egg_splice_selected_models_classes")
    itr = figio.load("egg_splice_selected_models_introns")
    sel = figio.load("model_selection")
    mie = figio.load("model_intron_evidence")
    mem = figio.load("family_membership", dtype=str, keep_default_na=False)
    libs = figio.load("splice_libraries")
    samples = figio.load("rnaseq_samples")
    jx = figio.load("junctions_genomewide", usecols=["library", "contig", "intron_start", "intron_end",
                                                     "fragments_unique"])

    # family set: the frozen OAF gene models of T. solium (CONTRIBUTING 6.2)
    oaf = mem[(mem.tag == "tsol_wbps") & (mem.in_OAF.str.lower() == "true")]
    genes = sorted(oaf.gene_id)
    c = cls[cls.gene_id.isin(genes) & (cls.row_type == "gene")].set_index("gene_id")
    if set(c.index) != set(genes):
        raise AssertionError(f"selected-model table lacks OAF gene models: {sorted(set(genes) - set(c.index))}")
    if not c.in_OAF_42.astype(str).str.lower().eq("true").all():
        raise AssertionError("in_OAF_42 of the selected-model table differs from the frozen membership")
    s = sel[sel.row_type == "gene"].set_index("gene_id")
    s_model = s.loc[genes, "model_selected"]
    diff = [g for g in genes if str(s_model[g]) != str(c.loc[g, "selected_model"])]
    if diff:
        raise AssertionError(f"selected model differs between model_selection and the egg table: {diff}")

    # included libraries (the RNA-seq manifest) and their depth basis
    inc = samples[samples.included.astype(str).str.lower() == "yes"].set_index("run")
    L = libs[libs.status == "ok"].copy()
    use = []
    for run in inc.index:
        lib = EGG_FULL.get(run, run)
        row = L[L.library == lib]
        if len(row) != 1:
            raise AssertionError(f"library {lib} of run {run} not in the splice library table")
        use.append(row.iloc[0])
    L = pd.DataFrame(use).reset_index(drop=True)
    L["run"] = [r for r in inc.index]
    L["stage_group"] = L.run.map(inc.stage_group)
    L["study"] = L.run.map(inc.study)
    if (L.stage_group != L.run.map(libs.drop_duplicates("run").set_index("run").stage_group)).any():
        raise AssertionError("stage groups differ between the RNA-seq manifest and the splice library table")

    coding = itr[(itr.category == "coding") & itr.gene_id.isin(genes)].copy()
    key = ["contig", "intron_start", "intron_end"]
    j = jx[jx.library.isin(L.library)].groupby(["library"] + key, as_index=False).fragments_unique.sum()
    rows = []
    for g in genes:
        ci = coding[coding.gene_id == g]
        n_scorable = int(c.loc[g, "n_coding_introns_scorable"])
        assessable = str(c.loc[g, "splicing_assessable"]).lower() == "true"
        if len(ci) != n_scorable:
            raise AssertionError(f"{g}: {len(ci)} coding junctions listed, {n_scorable} scorable in the class table")
        m = ci[key].merge(j, on=key, how="left")
        for lr in L.itertuples():
            if not assessable or len(ci) == 0:
                v, state = np.nan, "single exon, not assessable"
            else:
                v = float(m.loc[m.library == lr.library, "fragments_unique"].sum())
                state = "value"
            rows.append(dict(gene_id=g, selected_model=c.loc[g, "selected_model"], family_class=c.loc[g, "family_class"],
                             n_coding_introns=len(ci), shared_evidence_units=c.loc[g, "shared_evidence_units"],
                             library=lr.library, run=lr.run, study=lr.study, stage_group=lr.stage_group,
                             depth_basis=lr.depth, primary_mapped_fragments=int(lr.primary_mapped_fragments),
                             unique_spliced_fragments=v,
                             per_million_mapped=v / (lr.primary_mapped_fragments / 1e6), state=state))
    d = pd.DataFrame(rows)

    # ---- assertions against the module-06 numbers
    for run, rep in REP.items():
        got = d[d.run == run].set_index("gene_id").unique_spliced_fragments.fillna(0)
        want = c.loc[genes, f"coding_introns_per_intron_sum_{rep}"].astype(float)
        bad = got[(got - want).abs() > 0]
        if len(bad):
            raise AssertionError(f"egg {rep}: lookup differs from the module-06 per-intron sums: {bad.to_dict()}")
    ten = d[d.depth_basis == "first_10M_pairs"]
    sums = ten.groupby(["gene_id", "stage_group"]).unique_spliced_fragments.sum(min_count=1).fillna(0).unstack()
    for st in sums.columns:
        want = c.loc[sums.index, f"cyst_coding__{st}"].astype(float)
        bad = sums[st][(sums[st] - want).abs() > 0]
        if len(bad):
            raise AssertionError(f"{st}: library sums differ from module-06 cyst_coding__{st}: {bad.to_dict()}")
    # gene-model team's intron table: same egg counts where it lists the selected model
    mm = mie.merge(coding[["gene_id", "selected_model"] + key + ["egg_rep1_unique", "egg_rep2_unique"]],
                   left_on=["gene_id", "model_id"] + key, right_on=["gene_id", "selected_model"] + key)
    bad = mm[(mm.egg_full_rep1_unique != mm.egg_rep1_unique) | (mm.egg_full_rep2_unique != mm.egg_rep2_unique)]
    if len(bad):
        raise AssertionError(f"model_intron_evidence and the module-06 junction table differ: {bad[key]}")
    d["n_introns_checked_in_model_intron_evidence"] = d.gene_id.map(mm.groupby("gene_id").size()).fillna(0).astype(int)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {figio.rel(OUT)}: {len(d)} rows, {d.gene_id.nunique()} gene models x {d.library.nunique()} libraries; "
          f"{len(mm)} junctions also checked in model_intron_evidence")


if __name__ == "__main__":
    main()
