"""ts_structure - Predicted-structure test: sets, quality filter, calibration, verdicts.

Numbers behind Fig S4. Part A: every unit set (reference and held-out OAF and generic FnIII units, the M. corti
sub-threshold units, oncA-like units and the context sets): units, confident models (envelope pLDDT >= 70), discarded,
OAF-like / generic-like / undecided and the verdict of the rule written before prediction. Part B: calibration of the
score (AUC with bootstrap interval, thresholds, predictor adequacy). Part C: per-unit scores of the M. corti units and
of the context units of the same genes.
Inputs: structure_verdict, structure_plddt_counts, structure_calibration, structure_candidates (results/structure/).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_structure"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Predicted-structure comparison: sets, quality filter, calibration, verdicts"
SETS = {"OAF": "OAF units", "generic_FnIII": "generic FnIII units", "oncA_like": "oncA-like units",
        "candidate_primary": "Mesocestoides corti sub-threshold units",
        "context_TsM_000955400": "context: TsM_000955400", "context_candidate_gene_units":
        "context: other units of the Mesocestoides corti genes", "context_hmic_interval":
        "context: genes of the Hymenolepis microstoma intervals", "context_mixed_architecture":
        "context: units of mixed gene models", "context_nontaeniid_rows": "context: non-taeniid units"}
QUESTION = {"M_corti_candidates_primary": "candidate_primary", "oncA_like_secondary": "oncA_like"}
VERDICT = {"undecided by structure": "undecided by sequence and by predicted structure",
           "not closer": "not closer to OAF units than to generic FnIII units",
           "context: counts only": "context only: no group statement (rule)"}


def _model(m) -> str:
    if A.missing(m):
        return NA
    tag, gene, rng = str(m).split("__")
    try:
        who = sem.species_entry(tag).full
    except KeyError:
        who = "published UniProt record" if tag == "ref_uniprot" else tag
    return f"{who} {gene.replace('HGNC_', 'HGNC:')} (residues {rng.replace('-', A.EN)})"


def main():
    ver = figio.load("structure_verdict")
    pl = figio.load("structure_plddt_counts")
    cal = figio.load("structure_calibration", dtype=str)
    cand = figio.load("structure_candidates")
    vmap = {QUESTION.get(q, q): r for q, r in zip(ver.question, ver.to_dict("records"))}
    rows_a, rows_b, rows_c = [], [], []
    order = list(SETS)
    pl = pl.assign(_o=pl.set.map(lambda x: order.index(x) if x in order else len(order)),
                   _s=pl.split.map(lambda x: 0 if x == "reference" else 1)).sort_values(["_o", "_s"])
    for _, r in pl.iterrows():
        v = vmap.get(r.set)
        rows_a.append(dict(item=SETS.get(r.set, r.set.replace("_", " ")),
                           split=NA if A.missing(r.split) else ("held out" if r.split == "heldout" else "reference"),
                           n=int(r.n), conf=int(r.n_confident), disc=int(r.n_discarded_plddt_lt70),
                           oaf=int(v["n_OAF_like"]) if v else NA, gen=int(v["n_generic_like"]) if v else NA,
                           und=int(v["n_undecided"]) if v else NA,
                           verdict=VERDICT.get(v["verdict"], v["verdict"]) if v else "calibration set"))
        if v:
            A.check(int(v["n_units"]) == int(r.n), f"structure set {r.set}: verdict n {v['n_units']} vs filter n {r.n}")
    for _, r in cal.iterrows():
        d = re.sub(r";?\s*numpy default_rng\(\d+\)", "", str(r.definition))
        d = re.sub(r"\s*\((?:sklearn|numpy)[^()]*(?:\([^)]*\))?[^)]*\)", "", d)
        d = re.sub(r"max\(t_gen95, t_oaf05\)", "upper threshold: the larger of the 95th percentile among held-out "
                                               "generic units and the 5th percentile among held-out OAF units", d)
        d = re.sub(r"min\(t_gen95, t_oaf05\)", "lower threshold: the smaller of the two percentiles", d)
        rows_b.append(dict(item=A.translate(d), value=str(r.value)))
    for _, r in cand.iterrows():
        rows_c.append(dict(item=_model(r.model_id),
                           split="Mesocestoides corti sub-threshold unit" if r.set == "candidate_primary" else
                           "other unit of the same gene", plddt=A.Fx(r.mean_plddt_envelope, 1),
                           s_oaf=A.fx(r.S_OAF, 3, NA), s_gen=A.fx(r.S_GEN, 3, NA), delta=A.fx(r.Delta, 3, NA),
                           hit=(f"{_model(r.best_hit_model)}; {A.type_label(r.best_hit_class)}; TM-score "
                                f"{A.num(r.best_TM, 2)}") if not A.missing(r.best_hit_model) else NA,
                           verdict=str(r.outcome)))
    parts = []
    for rows, cols, kw in (
            (rows_a, ["item", "split", "n", "conf", "disc", "oaf", "gen", "und", "verdict"],
             dict(title="A. Unit sets and verdicts",
                  column_labels={"item": "Unit set", "split": "Half", "n": "Units (n)", "conf": "Confident models (n)",
                                 "disc": "Discarded, pLDDT below 70 (n)", "oaf": "OAF-like (n)",
                                 "gen": "Generic-like (n)", "und": "Undecided (n)", "verdict": "Verdict"})),
            (rows_b, ["item", "value"], dict(title="B. Calibration",
                                             column_labels={"item": "Quantity", "value": "Value"})),
            (rows_c, ["item", "split", "plddt", "s_oaf", "s_gen", "delta", "hit", "verdict"],
             dict(title="C. Units scored",
                  column_labels={"item": "Unit", "split": "Role", "plddt": "Mean pLDDT of the unit envelope",
                                 "s_oaf": "Similarity to OAF units", "s_gen": "Similarity to generic FnIII units",
                                 "delta": "Difference (OAF minus generic)",
                                 "hit": "Best structural hit; class; TM-score", "verdict": "Outcome"}))):
        d, st = A.finalize(A.frame(rows, cols))
        parts.append(tablelib.Part(df=d, cell_states=st, number_formats=A.numeric_formats(d), **kw))
    foot = (
        "The decision rule was written before any structure was predicted: a group is in the family if at least three "
        "units have confident models and at least two thirds of these are OAF-like with none generic-like; out of the "
        "family in the mirror case; otherwise undecided. A model is confident at a mean envelope pLDDT of at least 70.",
        "Similarity: structural similarity (TM-mode) to the nearest reference unit of each class; a unit is OAF-like "
        "above the upper threshold of the difference and generic-like below the lower threshold (part B). The "
        "Mesocestoides corti group is undecided by sequence and by predicted structure.",
    )
    tablelib.write_table(TID, parts=parts, title=TITLE, footnotes=foot,
                         abbreviations="AUC, area under the receiver operating characteristic curve (interval: 95% "
                                       "bootstrap); pLDDT, predicted local distance difference test; TM-score, template "
                                       "modelling score; OAF, FnIII-like oncosphere-antigen family; AFDB, AlphaFold "
                                       "Protein Structure Database",
                         allow_words=("local distance difference test",))


if __name__ == "__main__":
    figio.main_guard(main, TID)
