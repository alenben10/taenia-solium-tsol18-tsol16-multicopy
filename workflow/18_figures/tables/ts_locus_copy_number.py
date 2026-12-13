"""ts_locus_copy_number - Copy number of every family locus in every library, by depth and by k-mers.

Full version of Table 2 and the table behind Fig S9: one row per family locus of the FROZEN locus list of T. solium
WBPS19 (88 OAF-only and 38 oncA-like loci; read team's re-join S1-18, 18:38), then the control targets.
Inputs (the same as Fig S9):
  family_loci_depth_summary      per frozen locus: ratio_<run> (CDS union), discordant_between_libraries, map100,
                                 repeat_frac, named_antigen, mmg90, not_assessable_reason (r2_family_loci_depth_summary);
  family_loci_depth_per_library  the 95 % interval of each ratio (r2_family_loci_depth: norm_all_gc, ci_all_low/high);
  kmer_copy_number_loci_tsol     the delivered per-locus k-mer layout (S1-03 a; species tsol, run, locus, feature CDS,
                                 estimate, interval_lo/hi = estimate / per-gene null, run_usable);
  family_loci_membership, family_membership   frozen classes (loci asserted equal to the read team's loci);
  copy_number_named_loci         control targets (single-copy genes, antigen contigs, array windows, rDNA, mitochondrion,
                                 TSOL18 unit and flank) with their 95 % intervals.
No p or z columns. GA IIx values are given for that library only; no range is printed.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_locus_copy_number"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Copy number of every family locus in every library, by depth and by k-mers"
CONTROL = {"busco10_single": "single-copy control gene", "antigen_contig": "contig of a named antigen",
           "array_window": "array window", "rDNA": "rDNA", "mito": "mitochondrial genome",
           "tandem_unit": "TSOL18 unit or flank"}


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    summ = figio.load("family_loci_depth_summary")
    per = figio.load("family_loci_depth_per_library")
    km = figio.load("kmer_copy_number_loci_tsol")
    loci = figio.load("family_loci_membership")
    genes = figio.load("family_membership")
    ctl = figio.load("copy_number_named_loci")
    cds = summ[summ.feature_type == "CDS_union"]
    lw = loci[(loci.tag == "tsol_wbps") & ~loci.r1_status.astype(str).str.startswith("r1_supplement_selfmap")]
    lw = lw.set_index("locus")
    for fc, cc in (("OAF", "OAF_only"), ("oncA_like", "oncA_like_only")):
        A.check(set(cds[cds.family_class == fc].locus) == set(lw[lw.count_class == cc].index),
                f"{fc}: read-team loci differ from the frozen class {cc}")
    gw = genes[genes.tag == "tsol_wbps"]
    mixed_genes = set(gw[gw.count_class == "OAF_oncA_mixed"].gene_id)
    pr = per[per.feature_type == "CDS_union"].set_index(["locus", "sample_id"])
    kk = km[(km.species == "tsol") & (km.feature == "CDS")].set_index(["locus", "run"])
    rows = []
    for r in cds.sort_values(["family_class", "locus"]).itertuples():
        cls = A.COUNT_CLASS.get(lw.loc[r.locus, "count_class"], NS) if r.locus in lw.index else NS
        if any(g in mixed_genes for g in str(r.member_genes).replace(";", ",").split(",") if g):
            cls = f"{cls}; locus inside a mixed gene"
        d = dict(locus=r.locus.split(":")[-1], cls=cls,
                 antigen=A.translate(r.named_antigen) if not A.missing(r.named_antigen) else NA, length=int(r.length))
        for acc in A.FIVE:
            if (r.locus, acc) in pr.index:
                x = pr.loc[(r.locus, acc)]
                d[f"d_{acc}"] = A.ci(x.norm_all_gc, x.ci_all_low, x.ci_all_high, 2)
            else:
                d[f"d_{acc}"] = NS
        for acc in A.THREE:
            if (r.locus, acc) in kk.index:
                k = kk.loc[(r.locus, acc)]
                d[f"k_{acc}"] = A.ci(k.estimate, k.interval_lo, k.interval_hi, 2) + (
                    "" if str(k.run_usable) == "True" else " (library fails the GC check)")
            else:
                d[f"k_{acc}"] = NS
        d["disc"] = "yes" if str(r.discordant_between_libraries) == "True" else "no"
        d["map"] = A.fx(r.map100, 2)
        d["rep"] = A.fx(r.repeat_frac, 2)
        d["mmg"] = (f"member of multi-mapping group {int(r.mmg90.rsplit('_', 1)[1])}: only the group sum is identifiable" if isinstance(r.mmg90, str) and r.mmg90
                    else NA)
        rows.append(d)
    for r in ctl[ctl["class"].isin(list(CONTROL))].itertuples():
        parts = r.target_id.split("|")
        name = A.translate(A.contig(parts[1] if len(parts) > 1 else r.target_id)) + (
            f":{parts[2].split(':')[-1]}" if len(parts) > 2 and ":" in parts[2] else "")
        d = dict(locus=name, cls=CONTROL[r._2], antigen=A.translate(r.named_antigen) if not A.missing(r.named_antigen)
                 else NA, length=int(r.length))
        for acc in A.FIVE:
            d[f"d_{acc}"] = A.ci(getattr(r, f"ratio_{acc}"), getattr(r, f"ci_lo_{acc}"), getattr(r, f"ci_hi_{acc}"), 2)
        for acc in A.THREE:
            d[f"k_{acc}"] = NS
        d["disc"] = "yes" if str(r.discordant_between_libraries) == "True" else "no"
        d["map"] = NA
        d["rep"] = A.fx(r.repeat_frac, 2)
        d["mmg"] = NA
        rows.append(d)
    cols = (["locus", "cls", "antigen", "length"] + [f"d_{a}" for a in A.FIVE] + [f"k_{a}" for a in A.THREE] +
            ["disc", "map", "rep", "mmg"])
    df = A.frame(rows, cols)
    labels = {"locus": "Locus or control", "cls": "Class (final list)", "antigen": "Named antigen",
              "length": "Length (bp)", "disc": "Discordant between libraries", "map": "Mappability (100-mers)",
              "rep": "Repeat fraction", "mmg": "Multi-mapping group"}
    labels.update({f"d_{a}": f"Depth, {A.library_label(a)} (95 % interval)" for a in A.FIVE})
    labels.update({f"k_{a}": f"k-mers, {A.library_label(a)} (interval from the per-gene null)" for a in A.THREE})
    foot = (
        "Depth: read depth of the locus coding sequence (union of the CDS of its members) relative to single-copy "
        "depth of the same library, GC-corrected, with the 95 % interval of the single-library technical model; "
        "five interpretable libraries. Final locus list: 88 OAF-only and 38 oncA-like loci; the "
        "list has no locus of the mixed class; loci inside the three genes with OAF and oncA-like units are marked.",
        "k-mers: read copies of the locus's 25-mers per single-copy baseline (assembly-unique 25-mers, or read copies "
        "per assembled copy where none are unique), with the interval estimate / per-gene null (2.5-97.5 % of "
        "single-copy BUSCO genes); three Illumina libraries; the GA IIx library fails the GC check and "
        "its values are reported as that library only.",
        "Discordant: the five libraries disagree beyond the technical interval. Multi-mapping group: loci whose reads "
        "map to several loci; only the group sum is identifiable. GA IIx values are given for that library only "
        "(GC-linked excess at the TSOL18 locus).",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, number_formats=A.numeric_formats(df))


if __name__ == "__main__":
    figio.main_guard(main, TID)
