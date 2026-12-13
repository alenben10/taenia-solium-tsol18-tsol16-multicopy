"""ts_large_family_share - Share of family gene models per species against size-matched orthogroups.

Inputs (registry names):
  large_family_share        focal_family x reference x species: observed_copies (= annotated gene models),
                            expected_copies_from_pooled, ratio_obs_to_matched_pooled, percentile_in_matched, n_matched
  large_family_share_check  which parts of the S1-15 sentence hold per reference (read to report the reference sets
                            used; its sentences compare species and are not printed)
Rows: family group x reference (primary first, then the two sensitivity references) x the seven taeniid gene sets in
the canonical species order. No statement of relative family size between species is made.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_large_family_share"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["family", "reference", "species", "gene_set", "observed", "expected", "ratio", "percentile", "n_matched"]
LABELS = {"family": "Family group", "reference": "Reference orthogroups", "species": "Species", "gene_set": "Gene set",
          "observed": "Observed gene models (n)", "expected": "Expected from size-matched orthogroups (n)",
          "ratio": "Ratio observed / expected", "percentile": "Percentile among size-matched orthogroups",
          "n_matched": "Size-matched orthogroups (n)"}
FAMILIES = {"OAF": "FnIII-like oncosphere-antigen family (OAF)", "oncA_like": "oncA-like FnIII group"}
REFS = {"N7_excl_TE_excl_focal": "hierarchical orthogroups at the Taeniidae node, transposable-element families "
                                 "removed (primary)",
        "N7_all_excl_focal": "hierarchical orthogroups at the Taeniidae node, all (sensitivity)",
        "rootOG_excl_TE_excl_focal": "orthogroups of all species, transposable-element families removed "
                                     "(sensitivity)"}


def main():
    d = figio.load("large_family_share")
    chk = figio.load("large_family_share_check")
    unknown = sorted(set(d["reference"]) - set(REFS)) + sorted(set(d["focal_family"]) - set(FAMILIES))
    if unknown:
        raise ValueError(f"unknown reference or family values {unknown}")
    if not set(chk["reference"]) <= set(REFS):
        raise ValueError("large_family_share_check names references not in large_family_share")
    d = d.assign(_f=d["focal_family"].map(list(FAMILIES).index), _r=d["reference"].map(list(REFS).index),
                 _s=d["species"].map(B.species_key)).sort_values(["_f", "_r", "_s"])
    rows = [dict(family=FAMILIES[r.focal_family], reference=REFS[r.reference], species=B.species_name(r.species),
                 gene_set=B.gene_set_label(r.species), observed=int(r.observed_copies),
                 expected=fx(r.expected_copies_from_pooled, 1), ratio=fx(r.ratio_obs_to_matched_pooled, 2),
                 percentile=int(r.percentile_in_matched), n_matched=int(r.n_matched)) for r in d.itertuples()]
    df = B.frame(rows, COLS)
    totals = d.groupby("focal_family")["family_total_taeniid"].first()
    foot = (
        "Observed: annotated gene models of the family group in the gene set (not copies). Expected: the family's "
        "total over the seven taeniid gene sets ("
        + "; ".join(f"{FAMILIES[k]} {int(v):,}" for k, v in totals.items())
        + ") multiplied by the pooled share of that gene set in size-matched orthogroups of the reference set (the "
          "family itself excluded from the reference). Percentile: position of the family's share among the "
          "size-matched orthogroups.",
        "Gene-model counts depend on assembly and annotation; the ratios are not a comparison of family size "
        "between species.",
    )
    B.write(TID, df, title="Share of family gene models per species against size-matched orthogroups",
            footnotes=foot, column_labels=LABELS, species_columns=("species",),
            number_formats={"expected": B.fx_format, "ratio": B.fx_format})


if __name__ == "__main__":
    figio.main_guard(main, TID)
