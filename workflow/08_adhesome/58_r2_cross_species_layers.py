#!/usr/bin/env python3
"""S3-11 (round 2): cross-species whole-adhesome values by layer, with the layer's use written into the table.

Reads (module-08 outputs, unchanged): results/adhesome/family_counts_by_species_v2.tsv (family_id ALL_ADHESOME,
count_mode genes; per-species counts and per-10k rates of the cross-species gene set) and
results/adhesome/comparative_effects.tsv (log2 contrasts, used only as a cross-check of the recomputation here).
Layers:
  permissive      >= 1 non-legacy adhesion family at any evidence level; no topology involved
                  -> use main_text (the cross-species statement of the paper)
  strict_uniform  high-confidence family AND adhesion architecture class, with topology from the uniform cross-species
                  rule (DeepSig signal peptide + Kyte-Doolittle hydrophobicity fallback, calibrated on T. solium;
                  40_topology_classify.py, in_strict_uniform) -> use supplement_with_caveat
The strict count of T. solium on its OWN gene-level topology (TMbed; 168 genes in the canonical round-1 recount) is a
T. solium-only number of another definition; it is deliberately NOT in these tables.
Group statistics: Taeniidae = 7 Taeniidae gene sets (tsol_wbps, tsag, tasi, tmul, htae, emul, egra; tsol_gb never a data
point); other flatworms = hmic, mcor, sman, smed + M. lignano, with three M. lignano variants (raw gene set as in
comparative_stats / key_numbers; 95 % identity clusters mlig_c95 = module-08 species policy; excluded);
log2 ratio = log2(mean Taeniidae rate / mean other-flatworm rate), per 10,000 gene models.
Outputs: results/adhesome/r2_cross_species_layers.tsv (species x layer) and
         results/adhesome/r2_cross_species_layers_summary.tsv (layer x statistic).
Run from the repository root:  nice -n 10 python3 workflow/08_adhesome/58_r2_cross_species_layers.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
O = R / "results/adhesome"
TAENIIDAE = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
OTHERFLAT = ["hmic", "mcor", "sman", "smed"]
HOSTS = ["hsap", "sscr"]
CAVEAT = {"permissive": "topology-independent (no topology prediction involved)",
          "strict": "topology by a hydrophobicity fallback calibrated on T. solium (DeepSig + Kyte-Doolittle, uniform "
                    "cross-species rule); supplementary only; not comparable with the T. solium strict count on its own "
                    "TMbed topology"}
USE = {"permissive": "main_text", "strict": "supplement_with_caveat"}
LAYER = {"permissive": "permissive (topology-independent)", "strict": "strict_uniform_xspecies"}


def main():
    v2 = pd.read_csv(O / "family_counts_by_species_v2.tsv", sep="\t")
    a = v2[(v2.family_id == "ALL_ADHESOME") & (v2.count_mode == "genes")]
    ce = pd.read_csv(O / "comparative_effects.tsv", sep="\t").set_index(["family_id", "definition"])
    rows, srows = [], []
    for d in ("permissive", "strict"):
        x = a[a.definition == d].set_index("species_tag")
        for sp, r in x.iterrows():
            rows.append(dict(species_tag=sp, group=r.group, layer=LAYER[d], n_genes=int(r.n_genes),
                             gene_models=int(r.proteome_genes), per_10k_genes=round(r.per_10k_genes, 2),
                             data_point=("no (second annotation of the T. solium genome)" if sp == "tsol_gb" else
                                         "M. lignano variant" if sp.startswith("mlig") else "yes"),
                             use=("not_a_data_point" if sp == "tsol_gb" else USE[d]), caveat=CAVEAT[d], source="results/adhesome/family_counts_by_species_v2.tsv "
                             "(family_id ALL_ADHESOME, count_mode genes)"))
        rate = x.per_10k_genes
        t = rate[TAENIIDAE]
        def stat(name, value, definition):
            srows.append(dict(layer=LAYER[d], statistic=name, value=value, definition=definition, use=USE[d],
                              caveat=CAVEAT[d], source="results/adhesome/family_counts_by_species_v2.tsv; recomputed here"))
        stat("taeniidae_per_10k_range", f"{t.min():.1f}-{t.max():.1f}", "range over the 7 Taeniidae gene sets")
        stat("tsol_wbps_per_10k", f"{rate['tsol_wbps']:.1f}", "T. solium WBPS19, cross-species gene set "
             f"({int(x.loc['tsol_wbps', 'n_genes'])} genes; secretome-only InterPro genes excluded for uniformity)")
        stat("tsol_rank_among_taeniidae", f"{int((t > rate['tsol_wbps']).sum()) + 1}/7", "1 = highest rate")
        for var, ml in (("mlig_raw", ["mlig"]), ("mlig_c95", ["mlig_c95"]), ("mlig_excluded", [])):
            of = rate[OTHERFLAT + ml]
            l2 = float(np.log2(t.mean() / of.mean()))
            key = {"mlig_raw": "mlig_raw", "mlig_c95": "mlig_collapsed", "mlig_excluded": "mlig_excluded"}[var]
            chk = float(ce.loc[("ALL_ADHESOME", d), f"log2_taeniidae_vs_otherflat__per_10k_genes__{key}"])
            if abs(round(l2, 3) - chk) > 0.0015:
                raise SystemExit(f"log2 {d} {var}: recomputed {l2:.4f} vs comparative_effects.tsv {chk}")
            stat(f"otherflat_per_10k_range__{var}", f"{of.min():.1f}-{of.max():.1f}",
                 "other flatworms: " + ", ".join(of.index))
            stat(f"log2_taeniidae_vs_otherflat__{var}", f"{l2:.2f}", "log2(mean Taeniidae rate / mean other-flatworm "
                 f"rate) per 10k gene models; equals comparative_effects.tsv {key} ({chk})")
        h = rate[HOSTS]
        stat("hosts_per_10k_range", f"{h.min():.1f}-{h.max():.1f}", "human, pig (control only)")
        stat("log2_taeniidae_vs_hosts", f"{np.log2(t.mean() / h.mean()):.2f}", "log2(mean Taeniidae / mean hosts)")
    pd.DataFrame(rows).to_csv(O / "r2_cross_species_layers.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(O / "r2_cross_species_layers_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
