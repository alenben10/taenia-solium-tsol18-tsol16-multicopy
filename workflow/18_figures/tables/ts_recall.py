"""ts_recall - Predicted recall of a diverged homologue under every rate basis.

The detection limit in full: one row per split (Taeniidae to Hymenolepididae, Taeniidae to Mesocestoididae) x rate
basis x level at which the rate is measured x interval kind, from recall_statement (results/antigen_family/
r2_recall_statement.tsv). Columns: expected divergence (substitutions per site) with its interval, predicted recall
(point, %) with its interval, the kind of every interval named in the row. recall_pairs gives the number of
orthologue pairs per rate basis (cross-check of n_pairs). The point recall is never printed without its interval.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_recall"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Predicted recall of a diverged homologue under every rate basis"
BASIS = {"named_orthologue_set": "named orthologue set", "within_genus_orthologues": "within-genus orthologues",
         "cross_genus_rbh": "cross-genus reciprocal best hits", "within_Echinococcus_rbh":
         "reciprocal best hits within Echinococcus", "cross_genus_EG95_rbh": "cross-genus EG95 reciprocal best hits"}
KIND_ORDER = ["IQR", "bootstrap", "prediction"]


def _type(t: str) -> str:
    if t == "all_types":
        return "all named types"
    if t == "all_OAF_core":
        return "all named OAF types"
    parts = [re.sub(r"_d\d$", "", p).replace("_", " ") for p in t.split("+")]
    return "/".join(parts) + " type"


def _kind(k: str) -> str:
    if k.startswith("IQR_of_pair_rates"):
        return "inter-quartile range of rates through the recall curve (not a confidence interval)"
    return k.replace("rate_only", "rate only").replace("rate+genome_wide", "rate and genome-wide distance")


def main():
    st = figio.load("recall_statement")
    pairs = figio.load("recall_pairs")
    rows = []
    for _, r in st.iterrows():
        t, b = r.rate_basis.split(":", 1)
        curve = re.search(r"type (\S+),", r.recall_curve).group(1)
        lo_e, hi_e = A.parse_range(r.expected_subs_per_site_interval)
        rr_lo, rr_hi = A.parse_range(r.rate_ratio_iqr)
        kind_rank = next(i for i, k in enumerate(KIND_ORDER) if r.interval_kind.startswith(k))
        rows.append(dict(_k=(r.split, r.rate_basis, r.level, kind_rank, r.interval_kind),
                         split=r.split.replace("-", " to "), basis=f"{_type(t)}, {BASIS.get(b, b.replace('_', ' '))}",
                         level="FnIII unit" if r.level == "fnIII_unit" else "mature protein",
                         curve=_type(curve), n=int(r.n_pairs),
                         ratio=f"{A.num(r.rate_ratio_median, 2)} ({A.rng(rr_lo, rr_hi, 2)})",
                         div=A.Fx(r.expected_subs_per_site, 2), kind=_kind(r.interval_kind),
                         div_i=(A.Fx(lo_e, 2), A.Fx(hi_e, 2)),
                         rec=A.Fx(100 * r.predicted_recall_point_isotonic, 1),
                         rec_i=(A.Fx(100 * r.lo, 1), A.Fx(100 * r.hi, 1)),
                         mc=A.fx(100 * r.mc_median if not A.missing(r.mc_median) else None, 1, NA)))
    rows.sort(key=lambda d: d["_k"])
    df = A.frame(rows, ["split", "basis", "level", "curve", "n", "ratio", "div", "kind", "div_i", "rec", "rec_i", "mc"])
    if "used_in_summary" in pairs.columns:
        print(f"recall_pairs: {int(pairs.used_in_summary.astype(str).eq('True').sum())} pairs used in summaries",
              file=sys.stderr)
    labels = {"split": "Split", "basis": "Rate basis", "level": "Rate measured on", "curve": "Recall curve",
              "n": "Orthologue pairs (n)", "ratio": "Rate ratio to the genome-wide rate, median (inter-quartile range)",
              "div": "Expected divergence (substitutions per site)", "kind": "Interval kind",
              "div_i": "Interval of the expected divergence", "rec": "Predicted recall (%)",
              "rec_i": "Interval of the predicted recall (%)",
              "mc": "Simulation median of the predicted recall (%)"}
    foot = (
        "Predicted recall: share of homologues diverged by the expected number of substitutions per site that the "
        "family rule used in this study would still call, read from the recall curve of simulated sequences (isotonic fit). "
        "Expected divergence: genome-wide distance of the split times the rate ratio of the family.",
        "Interval kinds: inter-quartile range of the pair rates carried through the curve (a range of rates, not a "
        "confidence interval); bootstrap interval of the median rate (species-pair cluster bootstrap); prediction "
        "interval for a single pair rate; 'sources' names the variance components included. The point value is "
        "never quoted without its interval.",
        "FnIII, fibronectin type III; OAF, FnIII-like oncosphere-antigen family.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, number_formats={
        **A.numeric_formats(df), "div_i": A.fx_format, "rec_i": A.fx_format})


if __name__ == "__main__":
    figio.main_guard(main, TID)
