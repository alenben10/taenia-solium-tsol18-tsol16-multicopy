#!/usr/bin/env python3
"""Phase 2b item 4: one row per species for the final absence statement (frozen rule).
Sources: family_counts_by_species_r1.tsv + locus_membership_r1.tsv + nontaeniid_OAF_like_candidates.tsv (teammate,
original 15 proteomes / 13 genomes), extra_species_family_counts.tsv + nontaeniid_OAF_like_candidates_extra_species.tsv
(31c), contamination screen (37), frozen-rule detection limits and predicted recall
(data/antigen_family/r1_recall/frozen/frozen_rule_rows.tsv, 34b), genome-wide distances (35).
Output: results/antigen_family/absence_statement_by_species.tsv
Run:  python3 -I workflow/10_antigen_family/38b_absence_statement.py
"""
import importlib, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, RES, RW = C.ROOT, C.RES, C.RW
# tag: species, family (order), proteome tag or None, genome tag or None, assembly note, N50, split for the expectation
SP = [("hmic", "Hymenolepis microstoma", "Hymenolepididae (Cyclophyllidea)", "hmic", "hmic", "WBPS19 PRJEB124 (chromosome-level)", 25815276, "Taeniidae-Hymenolepididae"),
      ("hdim", "Hymenolepis diminuta", "Hymenolepididae (Cyclophyllidea)", "hdim", "hdim", "GCA_056153285.1 (chromosome-level, PacBio); proteins GCA + WBPS19 PRJEB30942", 29254189, "Taeniidae-Hymenolepididae"),
      ("hnan", "Hymenolepis nana", "Hymenolepididae (Cyclophyllidea)", "hnan", "hnan", "WBPS19 PRJEB508 (16,212 scaffolds)", 19273, "Taeniidae-Hymenolepididae"),
      ("dcan", "Dipylidium caninum", "Dipylidiidae (Cyclophyllidea)", None, "dcan", "GCA_017562135.1 (contig-level, PacBio+Illumina; unannotated)", 598478, "proxy:Taeniidae-Hymenolepididae"),
      ("mexp", "Moniezia expansa", "Anoplocephalidae (Cyclophyllidea)", None, "mexp", "GCA_019097775.1 (scaffold, PacBio+Illumina; unannotated)", 7274224, "proxy:Taeniidae-Hymenolepididae"),
      ("mcor", "Mesocestoides corti", "Mesocestoididae (Cyclophyllidea)", "mcor", "mcor", "WBPS19 PRJEB510", 65880, "Taeniidae-Mesocestoididae"),
      ("ssol", "Schistocephalus solidus", "Diphyllobothriidae (Diphyllobothriidea)", None, "ssol", "WBPS19 PRJEB527 (genome search only)", 31582, "deeper_than_Taeniidae-Hymenolepididae"),
      ("sman", "Schistosoma mansoni", "Schistosomatidae (Trematoda)", "sman", None, "WBPS19 proteome", np.nan, "Cestoda-Trematoda"),
      ("smed", "Schmidtea mediterranea", "Planariidae (Tricladida)", "smed", None, "proteome", np.nan, "deeper_than_Cestoda-Trematoda"),
      ("mlig", "Macrostomum lignano", "Macrostomidae (Macrostomorpha)", "mlig", None, "proteome", np.nan, "deeper_than_Cestoda-Trematoda"),
      ("hsap", "Homo sapiens", "Hominidae (host)", "hsap", None, "proteome", np.nan, "host"),
      ("sscr", "Sus scrofa", "Suidae (host)", "sscr", None, "proteome", np.nan, "host"),
      ("tcra", "Taenia crassiceps", "Taeniidae (Cyclophyllidea)", "tcra", "tcra", "GCA_023375655.1 (scaffold, Illumina+ONT)", 10553375, "within_Taeniidae"),
      ("tpis", "Taenia pisiformis", "Taeniidae (Cyclophyllidea)", None, "tpis", "GCA_023968675.1 (chromosome-level, PacBio; unannotated)", 20244438, "within_Taeniidae"),
      ("thyd", "Taenia hydatigena", "Taeniidae (Cyclophyllidea)", None, "thyd", "GCA_036345935.2 (scaffold, Illumina+Hi-C; unannotated)", 18789986, "within_Taeniidae")]
CONTAM = {"dcan": "659 contigs (2.50 Mb, 2.3 % of the assembly) >= 50 % aligned at >= 90 % identity to T. multiceps: all strong OAF/oncA hits lie on them; counts exclude them (all-contig counts in extra_species_family_counts.tsv)",
          "mexp": "screened: 0 contigs >= 50 % aligned at >= 80 % identity to T. multiceps / T. saginata",
          "hdim": "screened: 0 contigs >= 50 % aligned at >= 80 % identity to T. multiceps / T. saginata",
          "hnan": "screened: 0 contigs >= 50 % aligned at >= 80 % identity to T. multiceps / T. saginata"}


def main():
    cnt = pd.read_csv(RES / "family_counts_by_species_r1.tsv", sep="\t").set_index("tag")
    loc = pd.read_csv(RES / "locus_membership_r1.tsv", sep="\t")
    can0 = pd.read_csv(RES / "nontaeniid_OAF_like_candidates.tsv", sep="\t")
    ext = pd.read_csv(RES / "extra_species_family_counts.tsv", sep="\t")
    can1 = pd.read_csv(RES / "nontaeniid_OAF_like_candidates_extra_species.tsv", sep="\t")
    fz = pd.read_csv(RW / "frozen/frozen_rule_rows.tsv", sep="\t")
    lim = fz[(fz.source == "frozen_rule_simulation_limits") & (fz.type == "all_OAF_core")].iloc[0]
    exr = fz[(fz.source == "frozen_rule_expected_orthologue_recall") & (fz.type == "all_OAF_core")].set_index("split")
    by_type = fz[(fz.source == "frozen_rule_expected_orthologue_recall") & (fz.type != "all_OAF_core")]
    rows = []
    for tag, sp, fam, ptag, gtag, asm, n50, split in SP:
        r = dict(tag=tag, species=sp, family_order=fam, data_level="+".join(x for x, y in (("proteome", ptag), ("genome", gtag)) if y),
                 assembly=asm, assembly_n50=n50, annotated=bool(ptag))
        # proteome
        if ptag in cnt.index:
            c = cnt.loc[ptag]
            r.update(n_OAF_genes=int(c.OAF_genes_total), n_oncA_like_genes=int(c.oncA_like_genes_total), n_noFnIII_family_genes=int(c.family_associated_noFnIII))
        elif ptag:
            e = ext[(ext.tag == ptag) & (ext.level == "proteome")]
            if ptag == "hdim":
                e = ext[ext.tag.isin(["hdim", "hdim_wbps"]) & (ext.level == "proteome")]
            r.update(n_OAF_genes=";".join(f"{x.tag}:{x.OAF_total}" for x in e.itertuples()),
                     n_oncA_like_genes=";".join(f"{x.tag}:{x.oncA_like_total}" for x in e.itertuples()),
                     n_noFnIII_family_genes=";".join(f"{x.tag}:{x.family_associated_noFnIII}" for x in e.itertuples()))
        # genome
        if gtag:
            if gtag in set(loc.tag):
                l_ = loc[loc.tag == gtag]
                r.update(n_OAF_loci=int(l_.family_class.isin(["OAF_member", "OAF_oncA_mixed"]).sum()),
                         n_oncA_like_loci=int(l_.family_class.isin(["oncA_like", "OAF_oncA_mixed"]).sum()), n_loci_classified=len(l_))
            else:
                e = ext[(ext.tag == gtag) & (ext.level == "genome")]
                e = e[e.assembly_or_annotation == ("primary_excluding_contaminant_contigs" if gtag == "dcan" else "all_contigs")].iloc[0]
                r.update(n_OAF_loci=int(e.OAF_total), n_oncA_like_loci=int(e.oncA_like_total), n_loci_classified=int(e.genes_or_loci_searched))
                if gtag == "dcan":
                    ea = ext[(ext.tag == "dcan") & (ext.assembly_or_annotation == "all_contigs")].iloc[0]
                    r.update(n_OAF_loci_including_contaminant_contigs=int(ea.OAF_total), n_oncA_like_loci_including_contaminant_contigs=int(ea.oncA_like_total))
        # best sub-threshold OAF-like candidate
        cc = can0[can0.tag == tag].rename(columns={"best_OAF_bits": "oaf", "unit": "u"})
        if len(cc):
            b = cc.sort_values("oaf", ascending=False).iloc[0]
            r.update(best_OAF_like_candidate=f"{b.protein} {b.u}", best_candidate_OAF_bits=b.oaf, best_candidate_generic_bits=b.best_generic_bits,
                     best_candidate_class=b.unit_class)
        cc = can1[can1.source_tag.isin([tag] + (["hdim_wbps"] if tag == "hdim" else []))]
        if len(cc):
            cc = cc[~cc.on_contaminant_contig.fillna(False).astype(bool)]
            if len(cc):
                b = cc.sort_values("class_OAF_bits", ascending=False).iloc[0]
                if "best_candidate_OAF_bits" not in r or b.class_OAF_bits > r["best_candidate_OAF_bits"]:
                    r.update(best_OAF_like_candidate=b.unit_id, best_candidate_OAF_bits=b.class_OAF_bits,
                             best_candidate_generic_bits=b.class_generic_FnIII_bits, best_candidate_class=b.unit_class)
        r["contamination_note"] = CONTAM.get(tag, "not screened" if tag not in ("tcra", "tpis", "thyd") else "NA (taeniid)")
        r["detection_limit_frozen_rule"] = (f"unit called OAF with 90 % recall up to {lim.subs_per_site_at_recall90} and 50 % up to "
                                            f"{lim.subs_per_site_at_recall50} subs/site from a known member (~{lim.identity_at_recall90} / ~{lim.identity_at_recall50} % identity)")
        key = split.replace("proxy:", "")
        if key in exr.index:
            x = exr.loc[key]
            bt = by_type[by_type.split == key]
            r["expected_orthologue_distance"] = f"{x.expected_subs_per_site:.2f} (IQR {x.expected_interval})" + (" [Tae-Hym used as proxy]" if split.startswith("proxy") else "")
            r["predicted_recall_frozen_rule"] = f"{x.recall:.3f} (IQR {x.predicted_recall_interval}); by type: " + \
                "; ".join(f"{y.type} {y.recall:.2f}" for y in bt.itertuples())
        elif split == "within_Taeniidae":
            r["expected_orthologue_distance"] = "within Taeniidae (presence expected)"
        else:
            r["expected_orthologue_distance"] = f"{split}: beyond the Taeniidae-Hymenolepididae value"
            r["predicted_recall_frozen_rule"] = f"<= {exr.loc['Taeniidae-Hymenolepididae'].recall:.3f} (upper bound: deeper split)"
        rows.append(r)
    D = pd.DataFrame(rows)
    D.to_csv(RES / "absence_statement_by_species.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
    print(D.drop(columns=["detection_limit_frozen_rule", "assembly"]).to_string())


if __name__ == "__main__":
    main()
