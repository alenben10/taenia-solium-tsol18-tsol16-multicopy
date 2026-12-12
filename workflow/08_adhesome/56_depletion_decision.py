#!/usr/bin/env python
"""DECISION table for every depletion statement (revision round 1, wave 2; R3-14, R1-22 analysis part).

One row per family that was ever called depleted (C-type lectin, claudin, adhesion GPCR, TSP1, CUB, LDLa, VWA) and
per descriptive candidate (galectin; all lectin-type domains), collecting:
  * stability (call_stability.tsv, pipeline counts; B4 rule) - all conditions / within strict / within permissive;
  * the same rule on the Pfam-only layer (pfam_only.call_stability.tsv; independent of the InterProScan prefilter);
  * polarity with the lophotrochozoan outgroups (outgroup_polarity.tsv; BUSCO-adjusted per-10k means);
  * whether the low count is Neodermata-wide (incl. the monogenean gsal and the second trematode fhep);
  * where parsimony puts the change (chosen Wagner reconstruction on the 19-tip tree, and the alternative topology);
  * Pfam-only-vs-pipeline and InterProScan-ascertainment caveats;
  * statement_status (rule from the team lead, applied mechanically):
      retained_as_call            stable under ALL conditions and BOTH definitions AND polarity = loss supported by
                                  the outgroups (all four rate variants);
      retained_as_descriptive_only stable within ONE definition only, and the definition-dependence is a difference
                                  in the biological object counted (judgement recorded in OBJECT_DIFFERENCE below,
                                  with its reason), or a descriptive candidate that was never a call;
      dropped                     otherwise.
No threshold is changed here; all numbers are read from the tables.
Output: results/adhesome/depletion_statements_decision.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
O = R / "results/adhesome"

# family -> (Pfam-only row used for polarity, label)
ROWS = [("lectin_ctype", "lectin_ctype", "C-type lectin (CTLD) proteins"),
        ("claudin", "claudin", "claudins / PMP22-like tetraspans"),
        ("adhesion_gpcr", "adhesion_gpcr_7tm2_gps", "adhesion GPCRs"),
        ("tsp1", "tsp1", "TSP1 (TSR) proteins"),
        ("cub", "cub", "CUB-domain proteins"),
        ("ldla", "ldla", "LDLa-repeat proteins"),
        ("vwa", "vwa", "VWA-domain proteins"),
        ("galectin", "galectin", "galectins (descriptive candidate)"),
        ("lectin_any", "lectin_any", "all lectin-type Pfam domains (descriptive candidate)")]
# Judgement for the descriptive rule: is the strict/permissive difference a difference in the biological object?
OBJECT_DIFFERENCE = {
    "adhesion_gpcr": ("yes", "strict = complete adhesion GPCR (architecture class adhesion_gpcr: GAIN/GPS + 7TM); permissive "
                      "= any protein with a GAIN/GPS domain (mostly GPS-single-TM proteins in Taenia); the Pfam-only "
                      "architecture row 7tm_2 AND GAIN/GPS measures the strict object"),
    "tsp1": ("yes", "strict = TSR proteins of adhesion-type architecture (ECM / CAM classes); permissive = every TSR-domain "
             "protein (incl. ADAMTS-like proteases, complement-like and semaphorin-like proteins)"),
    "vwa": ("yes", "strict = VWA in adhesion-type architectures (integrin alpha-I, collagen/matrilin-like ECM): absent from "
            "every flatworm set except 1 S. mediterranea gene, so the strict contrast cannot show anything; permissive "
            "and Pfam-only = every VWA-domain protein (incl. intracellular VWA proteins)"),
    "claudin": ("no", "strict and permissive count the same genes (identical counts in every set)"),
    "lectin_ctype": ("no", "strict and permissive nearly identical; stable under both"),
    "cub": ("no", "same domain family; unstable under both definitions"),
    "ldla": ("no", "same domain family; unstable under both definitions"),
}
DESCRIPTIVE_CANDIDATES = {"galectin", "lectin_any"}


def decide_status(all_stable, polarity, stable_definitions, object_difference, descriptive_candidate=False):
    """Team-lead rule. all_stable: B4 call stable under ALL conditions and both definitions; polarity: outgroup
    verdict; stable_definitions: definitions under which the call holds in every condition; object_difference:
    'yes' if the strict/permissive difference is a difference in the biological object counted."""
    if all_stable and polarity == "loss_on_neodermatan_stem":
        return "retained_as_call"
    if descriptive_candidate:
        return "retained_as_descriptive_only"
    if len(stable_definitions) == 1 and object_difference == "yes":
        return "retained_as_descriptive_only"
    return "dropped"


def stab(S, f):
    x = S[S.family_id == f]
    if not len(x):
        return {}
    out = {"stability_all_conditions": f"{x.call_stable.iloc[0]} ({int(x.n_pass.iloc[0])}/{int(x.n_conditions.iloc[0])})"}
    for d in ("strict", "permissive"):
        y = x[x.definition == d]
        if len(y) and y.n_pass_this_definition.notna().iloc[0]:
            out[f"stability_within_{d}"] = (f"{y.stable_within_this_definition.iloc[0]} "
                                           f"({int(y.n_pass_this_definition.iloc[0])}/{int(y.n_conditions_this_definition.iloc[0])})")
        else:
            out[f"stability_within_{d}"] = "no candidate call"
    up = x.strict_upper_n_pass_of_conditions.iloc[0] if "strict_upper_n_pass_of_conditions" in x else ""
    out["strict_upper_bound_R1_37"] = up
    return out


def main():
    S = pd.read_csv(O / "call_stability.tsv", sep="\t")
    SP = pd.read_csv(O / "pfam_only.call_stability.tsv", sep="\t")
    P = pd.read_csv(O / "outgroup_polarity.tsv", sep="\t").set_index("family_id")
    IC = pd.read_csv(O / "ips_ascertainment_call_check.tsv", sep="\t")
    PV = pd.read_csv(O / "outgroups/pfam_only_vs_pipeline_counts.tsv", sep="\t")
    C = pd.read_csv(O / "family_counts_by_species_v2.tsv", sep="\t")
    rows = []
    for fam, prow, label in ROWS:
        r = dict(family_id=fam, label=label, pfam_only_row=prow)
        r.update(stab(S, fam))
        sp = SP[SP.family_id == prow]
        r["pfam_only_layer_stability"] = (f"{sp.call_stable.iloc[0]} ({int(sp.n_pass.iloc[0])}/{int(sp.n_conditions.iloc[0])})"
                                          if len(sp) else "")
        p = P.loc[prow]
        r["polarity"] = p.polarity
        r["polarity_variants"] = "; ".join(f"{c.replace('verdict_', '')}={p[c]}" for c in P.columns if c.startswith("verdict_"))
        r["outgroup_evidence_adj_per10k"] = (f"lophotrochozoans {p.mean_adj_rate_outgroups:.1f}, free-living (smed + M. lignano "
                                             f"clusters) {p.mean_adj_rate_freeliving:.1f}, Neodermata {p.mean_adj_rate_neodermata:.1f}, "
                                             f"vertebrates {p.mean_adj_rate_vertebrates:.1f}; log2 outgroups/free "
                                             f"{p['loph_vs_free_log2__adj_smed_mligc95']:+.2f}, outgroups/Neodermata "
                                             f"{p['loph_vs_neod_log2__adj_smed_mligc95']:+.2f}, vertebrates/outgroups "
                                             f"{p['vert_vs_outgroup_log2__adj_smed_mligc95']:+.2f}")
        r["pfam_only_counts"] = p.counts
        r["neodermata_wide"] = (f"{p.neodermata_low_vs_freeliving}; not low: {p.neodermatan_sets_not_low}"
                                if isinstance(p.neodermatan_sets_not_low, str) else p.neodermata_low_vs_freeliving)
        r["gsal_fhep_adj_per10k"] = f"gsal {p.gsal_adj_rate:.1f}, fhep {p.fhep_adj_rate:.1f}"
        r["parsimony_main_tree"] = "; ".join(f"{k.replace('main_wagner_', '')} {p[k]}" for k in
                                             ["main_wagner_Platyhelminthes", "main_wagner_smed_Neodermata",
                                              "main_wagner_Neodermata", "main_wagner_Trematoda_Cestoda",
                                              "main_wagner_Mammalia"] if k in P.columns and isinstance(p[k], str))
        r["alt_topology_effect"] = p.alt_topology_changes_reconstruction
        pv = PV[(PV.family_id == fam) & ~PV.species_tag.isin(["tsol_gb"])]
        if len(pv):
            ratio = pv.pfam_only_over_permissive.astype(float)
            r["pfam_only_vs_pipeline"] = (f"Pfam-only / pipeline permissive: median {ratio.median():.2f} "
                                          f"(range {ratio.min():.2f}-{ratio.max():.2f}) over 14 sets")
        else:
            r["pfam_only_vs_pipeline"] = "Pfam-only row only (no pipeline family)"
        ic = IC[IC.family_id == fam]
        if len(ic):
            parts = []
            for row in ic.itertuples():
                be = getattr(row, "break_even_genes_per_target_set_median", np.nan)
                parts.append(f"{row.definition}: {row.ips_upper_bound_could_change_call}"
                             + (f" (break-even {be:.1f} missed genes per target set)" if be == be else ""))
            r["interproscan_ascertainment"] = "; ".join(parts) + "; the Pfam-only layer does not depend on the prefilter"
        else:
            r["interproscan_ascertainment"] = "not applicable (Pfam-only row)"
        # ---------------- status (mechanical)
        all_stable = str(r.get("stability_all_conditions", "")).startswith("depleted_vs_freeliving_and_hosts_stable")
        one_def = [d for d in ("strict", "permissive") if str(r.get(f"stability_within_{d}", "")).startswith("yes")]
        objdiff, why = OBJECT_DIFFERENCE.get(fam, ("", ""))
        status = decide_status(all_stable, p.polarity, one_def, objdiff, fam in DESCRIPTIVE_CANDIDATES)
        r["stable_definition_only"] = ",".join(one_def) if len(one_def) == 1 else ""
        r["definition_dependence_is_object_difference"] = f"{objdiff}: {why}" if objdiff else ""
        r["statement_status"] = status
        rows.append(r)
    D = pd.DataFrame(rows)
    D["proposed_wording"] = D.family_id.map(WORDING)
    D.to_csv(O / "depletion_statements_decision.tsv", sep="\t", index=False)
    print(D[["family_id", "statement_status", "polarity", "stability_all_conditions"]].to_string(), file=sys.stderr)


# one-line wording per family; numbers are those of the tables above (checked against them when written)
WORDING = {
    "lectin_ctype": "C-type-lectin proteins are depleted in trematodes and cestodes (2-9 genes per gene set, Pfam-only) relative to "
                    "free-living flatworms (34 S. mediterranea; 61 M. lignano clusters), lophotrochozoan outgroups "
                    "(114-417) and vertebrates (83-90); the outgroups place the change as losses in the parasitic "
                    "lineage, not gains elsewhere, but the monogenean G. salaris (24) is not depleted, so the loss is "
                    "not Neodermata-wide and its branch depends on the neodermatan topology.",
    "claudin": "Claudin/PMP22-like genes are few in every flatworm (1-7 in parasites, 14 S. mediterranea, 11 M. lignano "
               "clusters) vs 45 in each vertebrate (Pfam-only; 46-53 in the pipeline); no robust parasite-specific depletion (fails 2 of 224 conditions; "
               "polarity ambiguous; 6/12 neodermatan sets not low).",
    "adhesion_gpcr": "Complete adhesion GPCRs (GAIN/GPS + 7TM) are rare in all neodermatans (0-1 per gene set, Pfam-only "
                     "architecture) vs 3 S. mediterranea, 9 M. lignano clusters, 6-34 lophotrochozoans and 32-35 "
                     "vertebrates (outgroups: loss); GAIN/GPS-domain proteins without 7TM are not depleted (up to 20 in "
                     "T. multiceps). Descriptive, strict object only; it rests on 0-1 genes per parasite set and on "
                     "architecture-uncertain GPS genes not being receptors (with them added the call holds in 10/112).",
    "tsp1": "TSR proteins of adhesion-type architecture (strict) are fewer in Taeniidae (1-3) than in free-living "
            "flatworms and hosts under every condition; TSR proteins as a whole are not consistently depleted and their "
            "polarity is unresolved. Descriptive, strict object only, and fragile (about 1.6 missed genes per "
            "taeniid set would remove it).",
    "cub": "No depletion statement: CUB counts are unstable across denominators and M. lignano policy, F. hepatica has 38, "
           "polarity ambiguous.",
    "ldla": "No depletion statement: LDLa counts are unstable across definitions and denominators, the strict call "
            "depends on architecture-uncertain genes, polarity ambiguous.",
    "vwa": "VWA-domain proteins (any architecture) are fewer in all 12 neodermatan gene sets (2-4) than in free-living "
           "flatworms (14; 46 M. lignano clusters), lophotrochozoans (72-148) and vertebrates (46-48) -- a loss by "
           "the outgroups; adhesion-type VWA proteins (strict) are essentially absent from all flatworms. Descriptive "
           "(stable in the Pfam-only layer, which does not depend on the InterProScan prefilter; the pipeline "
           "permissive call would flip at the point estimate of prefilter misses).",
    "galectin": "Galectins: 1-2 genes in every flatworm (M. lignano 4 clusters) and 2-10 in lophotrochozoans vs 15-16 in "
                "vertebrates -- a "
                "vertebrate expansion, not a parasite depletion; 'abundant lectins' is not supported.",
    "lectin_any": "All lectin-type domains together: parasitic flatworms 10-23 (G. salaris 35) vs 67 S. mediterranea, "
                  "106 M. lignano clusters, 142-527 lophotrochozoans, 155-162 vertebrates; outgroups place the "
                  "difference as a loss in parasites (descriptive; driven by C-type lectins).",
}


if __name__ == "__main__":
    main()
