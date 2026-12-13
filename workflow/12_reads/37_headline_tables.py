#!/usr/bin/env python
"""37: number tables for variants_family_headlines.md (stdout, markdown) - agent C2."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
RES = fc.RES
CL = ["fixed_alt", "PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous",
      "sample_specific_in_collapsed", "library_discordant_in_collapsed", "multimap_only", "low_frequency", "ref", "low_depth", "reference_N_artifact"]
AB = {"fixed_alt": "fix", "PSV_candidate": "PSV", "polymorphic_single_copy": "poly1", "intermediate_AF_depth_ambiguous": "amb",
      "sample_specific_in_collapsed": "spec", "library_discordant_in_collapsed": "libdisc", "multimap_only": "mq0", "low_frequency": "lowf", "ref": "ref",
      "low_depth": "lowdp", "reference_N_artifact": "N"}


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join("" if (isinstance(x, float) and np.isnan(x)) else str(x) for x in r) + " |")
    return "\n".join(out)


def main():
    V = pd.read_csv(RES / "variants_family_loci.tsv", sep="\t", low_memory=False)
    print("## sites total:", V[["contig", "pos", "ref", "alt"]].drop_duplicates().shape[0])
    print("## class counts per run (all family + oncA-like regions)")
    t = V.groupby(["class", "run"]).size().unstack(fill_value=0)[fc.RUNS].reindex(CL).fillna(0).astype(int)
    print(md(t.reset_index()))
    print("\n## named antigens: class counts per run (sites assigned to the locus, locus +- 2 kb)")
    N = V[V.primary_locus.isin(fc.NAMED)]
    rows = []
    for loc in fc.NAMED:
        n = N[N.primary_locus == loc]
        nsites = n[["pos", "ref", "alt"]].drop_duplicates().shape[0]
        r = dict(locus=loc, antigen=fc.NAMED[loc], sites=nsites)
        for run in fc.RUNS:
            c = n[n.run == run]["class"].value_counts()
            r[run] = " ".join(f"{AB[k]}{c[k]}" for k in CL if k in c and k not in ("ref",)) or "-"
        rows.append(r)
    print(md(pd.DataFrame(rows)))
    print("\n## named antigens: CDS sites (AF MAPQ>=0, Illumina + 454)")
    c = N[N.feature == "CDS"]
    p = c.pivot_table(index=["primary_locus", "pos", "ref", "alt", "aa_change", "consequence", "protein_region"],
                      columns="run", values="af_q0", aggfunc="first")[fc.RUNS].round(2).reset_index()
    cl = c[c.run == "SRR524725"].set_index(["pos", "ref", "alt"])["class"]
    p["class_Mex"] = [cl.get((r.pos, r.ref, r.alt), "") for r in p.itertuples()]
    cl2 = c[c.run == "SRR646564"].set_index(["pos", "ref", "alt"])["class"]
    p["class_SRR646564"] = [cl2.get((r.pos, r.ref, r.alt), "") for r in p.itertuples()]
    print(md(p))
    print("\n## candidate fixed Mexico-vs-Peru differences (all regions)")
    s = V[V.run == "SRR524725"]
    f = s[s.site_fixed_mex_vs_peru.notna()][["contig", "pos", "ref", "alt", "primary_locus", "feature", "aa_change",
                                             "site_fixed_mex_vs_peru"]]
    afp = V[V.run.isin(fc.ILLUMINA + fc.R454)].pivot_table(index=["contig", "pos", "ref", "alt"], columns="run",
                                                         values="af_q0", aggfunc="first")
    dpp = V[V.run.isin(fc.ILLUMINA + fc.R454)].pivot_table(index=["contig", "pos", "ref", "alt"], columns="run",
                                                         values="dp_q0", aggfunc="first")
    for r in fc.ILLUMINA + fc.R454:
        f[f"AF/DP {r}"] = [f"{afp.loc[(x.contig, x.pos, x.ref, x.alt), r]:.2f}/{int(dpp.loc[(x.contig, x.pos, x.ref, x.alt), r])}"
                           if pd.notna(afp.loc[(x.contig, x.pos, x.ref, x.alt), r]) else "NA/0" for x in f.itertuples()]
    print(md(f))
    print("\n## AF-shift sites (|dAF|>=0.25 vs both Peru runs, same direction, >=20 fragments in each Illumina library): per locus")
    sh = s[s.site_af_shift_mex_vs_peru == True]
    g = sh.groupby(sh.primary_locus.fillna("none")).agg(n=("pos", "size"), cds=("feature", lambda x: (x == "CDS").sum()),
                                                       mean_dAF_646564=("af_diff_SRR646564_minus_mex", "mean"))
    print("total", len(sh), "in CDS", int((sh.feature == "CDS").sum()), "loci", g.shape[0])
    print(md(g.sort_values("n", ascending=False).round(2).reset_index()))
    print("\n## PSV vs depth")
    print(md(pd.read_csv(RES / "psv_vs_depth.tsv", sep="\t")))
    G = pd.read_csv(RES / "isolate_genotypes.tsv", sep="\t")
    print("\n## named antigens: isolate_genotypes verdicts")
    # cds_depth_ratio is carried unrounded from the depth table; rounded once here for display
    print(md(G[G.named_antigen.notna() & G.run.isin(fc.ILLUMINA + fc.R454)][["locus", "named_antigen", "run", "cds_depth_ratio",
                                                                         "copy_call", "verdict"]].round({"cds_depth_ratio": 2})))
    print("\n## loci with zero variant sites in all Illumina runs")
    z = G[G.run.isin(fc.ILLUMINA)].groupby("locus").apply(
        lambda d: (d[["n_fixed_alt", "n_PSV_candidate", "n_polymorphic_single_copy", "n_intermediate_AF_depth_ambiguous",
                      "n_sample_specific_in_collapsed", "n_multimap_only"]].sum().sum() == 0), include_groups=False)
    print("n loci", len(z), "with no variant site in any Illumina run:", int(z.sum()), ";", ",".join(z[z].index))
    print("\n## aa changes (non-synonymous) by class and region, Illumina runs, unique sites")
    a = V[V.run.isin(fc.ILLUMINA) & V.consequence.fillna("").str.contains("nonsyn|stop|start|frameshift|inframe") &
          V["class"].isin(["fixed_alt", "PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous",
                           "sample_specific_in_collapsed"])]
    a = a.drop_duplicates(["contig", "pos", "ref", "alt", "class"])
    print(md(a.groupby(["class", a.protein_region.fillna("").str.replace(r"\d+$", "", regex=True)]).size().unstack(fill_value=0).reset_index()))
    print("\n## fragment haplotypes, named antigens")
    H = pd.read_csv(RES / "fragment_haplotypes.tsv", sep="\t")
    print(md(H[H.named_antigen.notna()][["locus", "named_antigen", "run", "n_variable_snvs", "max_hap_ge3", "max_hap_ge2",
                                         "best_window_sites", "best_window_combinations", "cds_depth_ratio"]].round({"cds_depth_ratio": 2})))
    print("\n## fragment haplotypes: loci with > 2 combinations (>= 3 fragments each), per run")
    for run in fc.RUNS:
        h = H[H.run == run]
        print(run, "loci with informative fragments:", int((h.max_hap_ge2 > 0).sum()), "; >2 haplotypes (>=3 frags):",
              int((h.max_hap_ge3 > 2).sum()), "; of those with CDS ratio < 1.5:",
              int(((h.max_hap_ge3 > 2) & (h.cds_depth_ratio < 1.5)).sum()))
    print("\n## published phasing")
    P = pd.read_csv(RES / "published_variant_phasing.tsv", sep="\t")
    print(md(P[P.run.isin(fc.ILLUMINA + ["SRR522869"])][["pub_id", "product", "n_published_snv_diffs", "diff_span_bp", "run",
                                                         "fragments_informative_ge2", "fragments_all_published",
                                                         "fragments_all_reference", "fragments_mixed",
                                                         "max_published_alleles_on_one_fragment"]]))
    print("\n## assembly comparison")
    A = pd.read_csv(RES / "assembly_snv_read_check.tsv", sep="\t")
    print(md(A.groupby(["compared_assembly", "type", "read_check"]).size().reset_index(name="n")))


if __name__ == "__main__":
    main()
