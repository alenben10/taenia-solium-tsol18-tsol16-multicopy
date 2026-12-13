"""ts_stable_bipartitions - Stable bipartitions of the unit tree by composition.

Carries the phylogeny result (Fig S5 only illustrates it). Part A: one row per composition class (Taenia with two or
more species; Taenia and Hydatigera; Taenia and Echinococcus; ...; one species; all) with the number of stable
bipartitions (>= 2 tips; >= 4 tips; maximal) by unit role, the named types and the cross-genus synteny test of the
bipartitions in the class. Part B: the reference clades checked in every alignment/tree run (recovered in n of N runs,
meets the stability threshold in n of N, minimum SH-aLRT and UFBoot over the runs that recover it), incl. the 18K group.
Inputs: stable_bipartition_counts, stable_bipartitions, reference_clade_checks (results/antigen_family/r2_phylogeny_*).
No monophyly count; the stability criterion (recovered in every run with SH-aLRT >= 80 and UFBoot >= 95) is not
changed after the fact.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_stable_bipartitions"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Stable bipartitions of the unit tree by composition"
COMP = [("within_Taenia_ge2_species", "Taenia, two or more species"), ("Taenia+Hydatigera", "Taenia and Hydatigera"),
        ("Taenia+Echinococcus", "Taenia and Echinococcus"),
        ("Taenia+Echinococcus+Hydatigera", "Taenia, Echinococcus and Hydatigera"),
        ("Echinococcus+Hydatigera", "Echinococcus and Hydatigera"), ("Echinococcus_ge2_species", "Echinococcus, two species"),
        ("species_specific", "one species"), ("other_with_non_taeniid", "with units of non-taeniid species"),
        ("total", "all compositions")]
CLADE = {"18K": "18K type", "16K": "16K type", "45W_Tso31": "45W/Tso31 type",
         "45W_Tso31_d1": "45W/Tso31 type, first unit", "45W_Tso31_d2": "45W/Tso31 type, second unit",
         "Tso31": "Tso31 type", "EG95_vaccine_genes": "EG95 type (EG95 and EM95 genes)", "oncB": "oncB type",
         "OAF_all": "all OAF units", "oncA_N+oncA_C": "oncA-like N- and C-type units", "oncA_M": "oncA-like middle-type units",
         "EG95_type_r0": "clade of the earlier analysis named after EG95 (contains neither EG95 nor EM95)",
         "Tsol_only_partial_r0": "clade of the earlier analysis with partial T. solium units only"}


def main():
    cnt = figio.load("stable_bipartition_counts")
    sb = figio.load("stable_bipartitions")
    rc = figio.load("reference_clade_checks")
    cell = lambda sub, rs, c: int(cnt[(cnt.subset == sub) & (cnt.role_set == rs) & (cnt.composition_class == c)].n_splits.sum())
    rows = []
    base = dict(all2=NA, oaf2=NA, onca2=NA, gen2=NA, all4=NA, maxi=NA, types=NA, syn=NA, rec=NA, meets=NA,
                minsh=NA, minufb=NA, stable=NA)
    for key, label in COMP:
        s = sb if key == "total" else sb[sb.composition_class == key]
        tv = s.named_types_present.value_counts()
        types = "; ".join(f"{('none named' if t == 'none' else A.type_label(t))} {A.num(n)}" for t, n in tv.items())
        syn = s.cross_genus_synteny.map(lambda x: "single genus" if x == "single_genus" else (
            "different synteny groups between genera" if "different_groups" in x else "cannot be checked")).value_counts()
        rows.append(dict(base, part="A. Composition of stable bipartitions", group=label,
                         all2=cell("all_stable_ge2_tips", "all", key),
                         oaf2=cell("all_stable_ge2_tips", "OAF", key), onca2=cell("all_stable_ge2_tips", "oncA-like", key),
                         gen2=cell("all_stable_ge2_tips", "generic", key), all4=cell("stable_ge4_tips", "all", key),
                         maxi=cell("maximal_any_role", "all", key), types=types if types else "none",
                         syn="; ".join(f"{k} {A.num(v)}" for k, v in syn.items()) if len(syn) else NA))
    n_runs = rc.run.nunique()
    for clade, g in rc.groupby("clade", sort=False):
        rec = g[g.recovered.astype(str) == "True"]
        meets = int(g.meets_threshold.astype(str).eq("True").sum())
        rows.append(dict(base, part="B. Reference clades in every run", group=CLADE.get(clade, clade.replace("_", " ")),
                         rec=f"{A.num(len(rec))}/{A.num(n_runs)}", meets=f"{A.num(meets)}/{A.num(n_runs)}",
                         minsh=A.fx(rec.sh.min() if len(rec) else None, 1, NA),
                         minufb=A.fx(rec.ufb.min() if len(rec) else None, 0, NA),
                         stable="yes" if meets == n_runs else "no"))
    df = A.frame(rows, ["part", "group", "all2", "oaf2", "onca2", "gen2", "all4", "maxi", "types", "syn", "rec",
                        "meets", "minsh", "minufb", "stable"])
    labels = {"part": "Part", "group": "Composition or reference clade",
              "all2": "Stable bipartitions, at least 2 tips (n)", "oaf2": "of which OAF units only (n)",
              "onca2": "of which oncA-like units only (n)", "gen2": "of which generic FnIII units only (n)",
              "all4": "Stable bipartitions, at least 4 tips (n)", "maxi": "Maximal stable bipartitions (n)",
              "types": "Named types present (stable bipartitions, n)", "syn": "Cross-genus synteny check (n)",
              "rec": "Recovered (runs)", "meets": "Meets the stability threshold (runs)",
              "minsh": "Minimum SH-aLRT over recovering runs", "minufb": "Minimum UFBoot over recovering runs",
              "stable": "Stable bipartition"}
    foot = (
        f"Stable bipartition: recovered in every one of the {A.num(n_runs)} alignment and tree runs with SH-aLRT "
        "at least 80 and UFBoot at least 95; the criterion was fixed before the runs and is not changed for any "
        "clade. Maximal: not contained in a larger stable bipartition. Unit roles: OAF, oncA-like, generic FnIII.",
        "Named types: rule-based named types of the units in the bipartition. Cross-genus synteny: whether units "
        "of two genera in one bipartition sit in one synteny group ('cannot be checked' where a genus has no placed unit).",
        "SH-aLRT, Shimodaira-Hasegawa-like approximate likelihood-ratio test (%); UFBoot, ultrafast bootstrap "
        "support (%); OAF, FnIII-like oncosphere-antigen family.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, number_formats=A.numeric_formats(df))


if __name__ == "__main__":
    figio.main_guard(main, TID)
