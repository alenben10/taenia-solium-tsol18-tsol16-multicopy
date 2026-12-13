"""ts_screen - Family-agnostic screen: rank of the family at every level, filter and ordering.

Input (registry name):
  expansion_screen_summary  results/orthology/taeniid_expansion_screen_focal_summary.tsv: per focal family and level the
                            unit (orthogroup) holding most of its gene models, its ranking class and the ranks
                            rank_all_units_a and rank_<filter>_<a|b> as 'rank/units' strings ('excluded by filter',
                            'no class'). The restriction_level column (retired wording) is not printed.
Rows: focal family (OAF, oncA-like group) x level x filter x ordering, in the order of the screen. Ordering a: total
taeniid gene models in the unit; ordering b: T. solium gene models in the unit (definitions of
workflow/09_orthology/22_family_agnostic_screen.py). The table reports the screen's ranks; it adds no ranking.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, figio, fx  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_screen"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
def unit_id(unit: str) -> str:
    """the unit identifier as the family-screen figure prints it (its key): without the 'SF:' prefix of linked
    orthogroups and without the node prefix of hierarchical orthogroups ('N7.'); the level column names the level"""
    if unit.startswith("SF:"):
        return unit[3:]
    return re.sub(r"^N\d+\.", "", unit)


COLS = ["family", "level", "unit", "share", "ranking_class", "filter", "ordering", "rank", "n_units"]
LABELS = {"family": "Family group", "level": "Level of the screen", "unit": "Unit holding most gene models",
          "share": "Share of the family's gene models in the unit", "ranking_class": "Ranking class of the unit",
          "filter": "Filter", "ordering": "Ordering", "rank": "Rank of the unit", "n_units": "Units ranked (n)"}
FAMILIES = {"OAF": "FnIII-like oncosphere-antigen family (OAF)", "oncA_like": "oncA-like FnIII group"}
LEVELS = {"root_OG": "orthogroup (all species)", "SF_strict": "linked orthogroups (strict linkage)",
          "N7_HOG": "hierarchical orthogroup at the Taeniidae node"}
CLASSES = {"taeniid_restricted_multicopy": "multi-copy, found only in taeniid gene sets",
           "expanded_Taenia_raw": "more gene models in Taenia gene sets than in the reference gene sets",
           "expanded_taeniid_raw": "more gene models in taeniid gene sets than in the reference gene sets"}
FILTERS = [("all_units", "every unit of the level (no class)"), ("all", "all units of the class"),
           ("clean", "not derived from transposable elements, no artefact flag"),
           ("clean_strict", "as before, and no unannotated transposable-element suspicion"),
           ("secretory_majority", "most taeniid gene models with a predicted signal peptide"),
           ("secretory_clean", "predicted signal peptide majority and not derived from transposable elements"),
           ("secretory_clean_strict", "predicted signal peptide majority, strict transposable-element filter")]
ORDER = {"a": "total taeniid gene models", "b": "T. solium gene models"}


def rank_cell(v):
    s = str(v).strip()
    m = re.fullmatch(r"(\d+)/(\d+)", s)
    if m:
        return int(m.group(1)), int(m.group(2))
    if s == "excluded by filter":
        return "excluded by the filter", NA
    if s == "no class":
        return "unit in no ranking class", NA
    if s in ("nan", ""):
        return NA, NA
    raise ValueError(f"unknown rank value {v!r}")


def main():
    d = figio.load("expansion_screen_summary")
    memb = sorted(d["membership"].unique())
    rows = []
    totals = {}
    for fam, flab in FAMILIES.items():
        f = d[d["focal_family"] == fam]
        tot = f[f["level"] == "gene_set"]
        if len(tot):
            totals[flab] = int(tot.iloc[0].n_members_in_unit)
        for lvl, llab in LEVELS.items():
            x = f[f["level"] == lvl]
            if not len(x):
                continue
            r = x.iloc[0]
            cls = str(r.ranking_class)
            cls_lab = CLASSES.get(cls, "no ranking class") if cls not in ("nan", "") else "no ranking class"
            for key, flt in FILTERS:
                for o in ("a", "b"):
                    col = "rank_all_units_a" if key == "all_units" else f"rank_{key}_{o}"
                    if key == "all_units" and o == "b":
                        continue
                    rank, n = rank_cell(getattr(r, col))
                    rows.append(dict(family=flab, level=llab, unit=unit_id(str(r.unit)),
                                     share=fx(r.frac_family_in_unit, 3), ranking_class=cls_lab, filter=flt,
                                     ordering=ORDER[o], rank=rank, n_units=n))
    df = B.frame(rows, COLS)
    foot = (
        "Screen of every gene family of the orthology analysis for multi-copy families found only in taeniid gene "
        "sets or with more gene models in Taenia or taeniid gene sets; units are ranked within each level and "
        "ranking class. Ordering: by total taeniid gene models in the unit, or by T. solium gene models in the unit. "
        "Rank 1 is the unit with the most gene models; ties share the lowest rank.",
        "Family gene models over the seven taeniid gene sets: " + "; ".join(f"{k} {v:,}" for k, v in totals.items())
        + " (the membership list of the screen). "
          "Share: fraction of these gene models in the unit.",
        "Units are orthogroup identifiers of the orthology analysis (hierarchical orthogroups without their node prefix; "
        "the level gives the node). A dash: the unit is not ranked under "
        "that filter.",
    )
    B.write(TID, df, title="Family-agnostic screen: rank of the family at every level, filter and ordering",
            footnotes=foot, column_labels=LABELS, number_formats={"share": B.fx_format})


if __name__ == "__main__":
    figio.main_guard(main, TID)
