#!/usr/bin/env python3
"""S1-15 (round 2): the large-family-share statement for the OAF and the oncA-like group, per species and reference.

Input (written by 21_large_family_share.py, not changed here): results/orthology/large_family_share_focal_families.tsv,
the single membership version of that file (primary run of 21), focal_kind = membership_table, focal_family in {OAF, oncA_like}.
For each family, species and reference set of size-matched orthogroups (the k = 50 units nearest in log total taeniid
copies) it lists observed copies, expected copies (matched pooled share x family total), the ratio of the observed share
to the matched pooled share and to the matched median share, and the percentile of the observed share among the
matched units.
  primary reference      N7_excl_TE_excl_focal      Taeniidae-level (N7) HOGs, TE-derived and OAF/oncA-like HOGs removed
  sensitivity            N7_all_excl_focal          all N7 HOGs except OAF/oncA-like HOGs
  sensitivity            rootOG_excl_TE_excl_focal  root-level orthogroups, TE-derived and OAF/oncA-like OGs removed
Outputs:
  results/orthology/r2_large_family_share_oaf_table.tsv       7 species x 3 references x 2 families (42 rows)
  results/orthology/r2_large_family_share_statement_check.tsv  per family x reference x species group: ratio range,
                                                              percentile range, and whether the sentence part holds
All values describe ASSEMBLED, ANNOTATED gene models (collapsed arrays, split models and haplotigs act on them; no
read-depth correction). They support no statement of relative family size between species.
Run from the repository root:  nice -n 10 python3 workflow/09_orthology/25_r2_large_family_share_statement.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
RES = R / "results/orthology"
SRC = RES / "large_family_share_focal_families.tsv"
REFS = [("N7_excl_TE_excl_focal", "primary"), ("N7_all_excl_focal", "sensitivity"),
        ("rootOG_excl_TE_excl_focal", "sensitivity")]
SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
GROUP = {"tsol_wbps": "T. solium", "tsag": "other Taenia", "tasi": "other Taenia", "tmul": "other Taenia",
         "htae": "Echinococcus and Hydatigera", "emul": "Echinococcus and Hydatigera", "egra": "Echinococcus and Hydatigera"}
CAVEAT = ("assembled, annotated gene models; no read-depth correction; not a statement of relative family size "
          "between species")


def main():
    d = pd.read_csv(SRC, sep="\t")
    mem = sorted(d.membership.astype(str).unique())
    if len(mem) != 1:
        raise SystemExit(f"{SRC.name}: expected one membership version, found {mem}")
    d = d[(d.focal_kind == "membership_table") & d.focal_family.isin(["OAF", "oncA_like"])]
    rows = []
    for fam in ("OAF", "oncA_like"):
        for ref, use in REFS:
            for sp in SPECIES:
                x = d[(d.focal_family == fam) & (d.reference == ref) & (d.species == sp)]
                if len(x) != 1:
                    raise SystemExit(f"expected one row for {fam} {ref} {sp}, found {len(x)}")
                x = x.iloc[0]
                med = x.matched_median_share
                rows.append(dict(
                    focal_family=fam, reference=ref, reference_use=use, species=sp, species_name=x.species_name,
                    species_group=GROUP[sp], family_total_taeniid=int(x.observed_total),
                    observed_copies=int(x.observed_copies), expected_copies_from_pooled=round(x.expected_copies_from_pooled, 1),
                    ratio_obs_to_matched_pooled=round(x.ratio_obs_to_matched_pooled, 2),
                    ratio_obs_to_matched_median=(round(x.ratio_obs_to_matched_median, 2) if med > 0 else np.nan),
                    ratio_to_median_note=("" if med > 0 else "matched median share is 0: ratio undefined"),
                    percentile_in_matched=int(x.percentile_in_matched), n_matched=int(x.n_matched),
                    matched_total_min=int(x.matched_total_min), matched_total_max=int(x.matched_total_max),
                    matched_units_all_smaller_than_family=bool(x.matched_total_max < x.observed_total),
                    above_size_matched_expectation=bool(x.ratio_obs_to_matched_pooled > 1),
                    caveat=CAVEAT, source=f"{SRC.relative_to(R)} (membership {mem[0]})"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "r2_large_family_share_oaf_table.tsv", sep="\t", index=False, na_rep="NA")
    chk = []
    for (fam, ref, grp), g in T.groupby(["focal_family", "reference", "species_group"], sort=False):
        lo, hi = g.ratio_obs_to_matched_pooled.min(), g.ratio_obs_to_matched_pooled.max()
        if grp == "T. solium":
            part, holds = f"T. solium {fam} count at or above its size-matched expectation", lo >= 1
        elif grp == "other Taenia":
            part, holds = "other Taenia at or below expectation", hi <= 1
        else:
            part, holds = f"{fam} larger than size-matched families predict in Echinococcus and Hydatigera", lo > 1
        chk.append(dict(focal_family=fam, reference=ref, reference_use=g.reference_use.iloc[0], species_group=grp,
                        species=",".join(g.species), sentence_part=part,
                        ratio_pooled_min=lo, ratio_pooled_max=hi,
                        ratios_by_species="; ".join(f"{s} {r:.2f} (P{p})" for s, r, p in
                                                    zip(g.species, g.ratio_obs_to_matched_pooled, g.percentile_in_matched)),
                        percentile_min=g.percentile_in_matched.min(), percentile_max=g.percentile_in_matched.max(),
                        holds=bool(holds)))
    pd.DataFrame(chk).to_csv(RES / "r2_large_family_share_statement_check.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
