#!/usr/bin/env python3
"""Derived table of Fig 4B (and Table 2, genes rows): depth relative to single-copy depth of the coding sequence,
median of the three Illumina libraries (GA IIx, Peruvian genotype 1 HiSeq paired-end and mate-pair), one row per
gene or family locus and set, on the FROZEN locus list (S1-18 re-join delivered by the read team, 18:38).

Sets (classes of the frozen membership, read through the registry rows family_loci_membership / family_membership
with the rule of workflow/lib/family_membership.py, and cross-checked against that loader):
  oaf_only   OAF-only loci of T. solium WBPS19 (count_class OAF_only; the self-map supplement locus is left out, as
             fm.loci() does): CDS-union ratios of r2_family_loci_depth_summary;
  mixed      loci inside the genes of the mixed class (count_class OAF_oncA_mixed of the gene table): the frozen list
             has no mixed LOCUS; these loci are also members of the two other classes (the read team's class
             'loci_in_OAF_oncA_mixed_genes');
  onca       oncA-like-only loci (count_class oncA_like_only);
  all        all WBPS19 genes except the family genes (in_union of the gene table) - the team's 'all_WBPS_genes_nonfamily';
  large      genes of orthogroups with >= 10 T. solium members (results/orthology/tsol_gene_orthology.tsv,
             n_tsol_wbps), family genes excluded - the team's 'genes_in_orthogroups_ge10_tsol_nonfamily'.
Gene ratios: norm_all_gc of data/reads/depth/<run>/gene_ratios.tsv.gz (the estimator the team used for the
comparison classes); a gene enters only if all three libraries have a finite ratio (the team's rule).
Every set size is asserted equal to the n of the team's r2_family_dosage_classes.tsv (library set 'all three Illumina').
Output: figures/derived/fig4b_dosage_ecdf.tsv (registered as fig4b_dosage_ecdf)
Run: cd workflow/18_figures && nice -n 10 python -B derive/fig4b_dosage_ecdf.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import figio  # noqa: E402

OUT = figio.REPO / "figures" / "derived" / "fig4b_dosage_ecdf.tsv"
ILLUMINA = ["SRR524725", "SRR646564", "SRR650708"]
TEAM_CLASS = {"oaf_only": "all_OAF_88", "mixed": "loci_in_OAF_oncA_mixed_genes", "onca": "oncA_like_38",
              "all": "all_WBPS_genes_nonfamily", "large": "genes_in_orthogroups_ge10_tsol_nonfamily"}
TEAM_SET = "all three Illumina"


def frozen_sets(loci: pd.DataFrame, genes: pd.DataFrame) -> dict:
    """frozen classes of T. solium WBPS19 (registry rows; loader rule: supplement self-map loci left out)"""
    lw = loci[(loci.tag == "tsol_wbps") & ~loci.r1_status.astype(str).str.startswith("r1_supplement_selfmap")]
    gw = genes[genes.tag == "tsol_wbps"]
    mixed_genes = set(gw[gw.count_class == "OAF_oncA_mixed"].gene_id)
    in_mixed = lw.member_genes.fillna("").astype(str).map(
        lambda s: any(g in mixed_genes for g in s.replace(";", ",").split(",") if g))
    out = dict(oaf_only=set(lw[lw.count_class == "OAF_only"].locus),
               onca=set(lw[lw.count_class == "oncA_like_only"].locus),
               mixed=set(lw[in_mixed].locus),
               family_genes=set(gw[gw.in_union.astype(str).isin(["True", "true", "1"])].gene_id),
               n_mixed_loci_class=int((lw.count_class == "OAF_oncA_mixed").sum()),
               n_mixed_genes=len(mixed_genes))
    try:   # cross-check with the one membership loader (CONTRIBUTING 6.2)
        sys.path.insert(0, str(figio.REPO / "workflow" / "lib"))
        import family_membership as fm
        L = fm.loci("tsol_wbps")
        assert set(L[L.count_class == "OAF_only"].locus) == out["oaf_only"], "OAF-only loci differ from fm.loci()"
        assert set(L[L.count_class == "oncA_like_only"].locus) == out["onca"], "oncA-like loci differ from fm.loci()"
        gs = fm.gene_sets("tsol_wbps")
        assert set(gs["mixed"]) == mixed_genes, "mixed genes differ from fm.gene_sets()"
        assert set(gs["union"]) == out["family_genes"], "family genes differ from fm.gene_sets()"
        out["loader_check"] = "equal to workflow/lib/family_membership.py"
    except ImportError as e:
        out["loader_check"] = f"loader not importable ({e}); registry rows used"
    return out


def main():
    summ = figio.load("family_loci_depth_summary")
    classes = figio.load("family_dosage_classes")
    orth = figio.load("tsol_gene_orthology", usecols=["gene_id", "n_tsol_wbps"])
    loci = figio.load("family_loci_membership")
    genes = figio.load("family_membership")
    gr = {r: figio.load(f"gene_ratios_{r.lower()}", usecols=["parent", "norm_all_gc"]).set_index("parent").norm_all_gc
          for r in ILLUMINA}
    fz = frozen_sets(loci, genes)
    rows = []
    cds = summ[summ.feature_type == "CDS_union"].set_index("locus")
    for key in ("oaf_only", "mixed", "onca"):
        ids = sorted(fz[key])
        miss = [i for i in ids if i not in cds.index]
        if miss:
            raise figio.PendingInput("family_loci_depth_summary", f"frozen {key} loci without a CDS-union row: {miss}")
        m = cds.loc[ids, [f"ratio_{r}" for r in ILLUMINA]].median(axis=1, skipna=False)
        rows.append(pd.DataFrame(dict(set_key=key, id=ids, value=m.values)))
    g = pd.concat(gr, axis=1)
    g = g[np.isfinite(g).all(axis=1)]
    big = orth.set_index("gene_id").n_tsol_wbps.reindex(g.index).fillna(0) >= 10
    nonfam = ~g.index.isin(fz["family_genes"])
    med = g.median(axis=1)
    rows.append(pd.DataFrame(dict(set_key="all", id=g.index[nonfam], value=med[nonfam].values)))
    rows.append(pd.DataFrame(dict(set_key="large", id=g.index[nonfam & big.values], value=med[nonfam & big.values].values)))
    df = pd.concat(rows, ignore_index=True)
    if df.value.isna().any():
        raise ValueError(f"missing ratios: {df[df.value.isna()].head()}")
    # set sizes = the team's class sizes (library set 'all three Illumina')
    tc = classes[(classes.library_or_set == TEAM_SET) & (classes.measure == "proportion_ge1.5x")].set_index("class_name")
    n = df.groupby("set_key").size()
    for key, cname in TEAM_CLASS.items():
        if cname not in tc.index or int(tc.loc[cname, "n"]) != int(n.get(key, 0)):
            raise AssertionError(f"{key}: {int(n.get(key, 0))} vs team class {cname} "
                                 f"{tc.loc[cname, 'n'] if cname in tc.index else 'absent'}")
    df["n"] = df.set_key.map(n)
    df["team_class"] = df.set_key.map(TEAM_CLASS)
    df["library_set"] = "median of SRR524725, SRR646564, SRR650708"
    df["membership_freeze"] = str(loci.freeze_id.iloc[0]) if "freeze_id" in loci else ""
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, sep="\t", index=False)
    print(f"wrote {figio.rel(OUT)}: {n.to_dict()}; frozen mixed-class loci {fz['n_mixed_loci_class']}, mixed genes "
          f"{fz['n_mixed_genes']}; membership {fz['loader_check']}")


if __name__ == "__main__":
    try:
        main()
    except figio.PendingInput as e:
        print(f"PENDING fig4b_dosage_ecdf: {e.name}: {e.reason}")
        sys.exit(3)
