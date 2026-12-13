"""ts_genotypes - Which libraries share a genotype; variation between the sequenced genotypes.

Inputs (registry names, workflow/18_figures/inputs.tsv):
  diversity_genomewide     results/read_based/diversity_genomewide.tsv  (statistic, isolate, sample, site_class,
                           numerator, callable_bp, per_kb, ci95_lo_per_kb, ci95_hi_per_kb)
  sample_identity          results/read_based/sample_identity.tsv  (test, comparison, site_set, metric, value, n_sites, note)
  variants_family_loci     results/read_based/variants_family_loci.tsv  (contig, pos, run, class, primary_locus)
  isolate_genotypes        results/read_based/isolate_genotypes.tsv  (locus, kind, run)  - number of loci per kind
  assembly_snv_read_check  results/read_based/assembly_snv_read_check.tsv  (compared_assembly, type, read_check)
Parts: A library pairs (genome-wide), B single libraries (genome-wide), C 454 libraries at sites defined by the
Illumina libraries, D assemblies at the same sites, E variant classes at family loci per library, F differences
between assemblies at family loci checked with reads. Retired words in the data ('isolate', 'fixed', 'Huancayo',
'Puno', 'PSV', 'paralogue', 'allele') are translated; p-value columns are never read.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio, fx, ival, integer  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_genotypes"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["part", "libraries", "site_set", "measure", "count", "out_of", "callable_mb", "per_mb", "interval", "fraction"]
LABELS = {"part": "Part", "libraries": "Libraries or assembly", "site_set": "Sequence class or site set",
          "measure": "Measure", "count": "Count (n)", "out_of": "Out of (n)", "callable_mb": "Callable sequence (Mb)",
          "per_mb": "Rate per Mb", "interval": "95 % interval (per Mb)", "fraction": "Fraction"}
PARTS = {
    "A": "A. Library pairs, genome-wide",
    "B": "B. Single libraries, genome-wide",
    "C": "C. Each library at sites defined by the Illumina libraries",
    "D": "D. Assemblies at sites defined by the Illumina libraries",
    "E": "E. Variant classes at family loci, per library",
    "F": "F. Differences between assemblies at family loci, checked with reads",
}
SEQ_CLASS = {"all": "all callable sequence", "CDS": "coding sequence", "intron": "introns",
             "intergenic": "intergenic sequence", "fourfold_degenerate": "fourfold-degenerate sites",
             "UTR_noncoding_exon": "untranslated and non-coding exons"}
SEQ_ORDER = list(SEQ_CLASS)
MX, PE1, PE2 = "Mexican genotype A", "Peruvian genotype 1", "Peruvian genotype 2"
SITE_SETS = {
    "MX_homref__PE_homalt_both (fixed; ref = Mexico allele)":
        f"homozygous differences: WBPS19 base in {MX}, other base in both {PE1} libraries",
    "MX_homalt__PE_homref_both (fixed; ref = Peru allele)":
        f"homozygous differences: other base in {MX}, WBPS19 base in both {PE1} libraries",
    "all3_homalt (reference differs from all Illumina runs)":
        "WBPS19 base in none of the three Illumina libraries (homozygous)",
    "PE_both_hom_alt & SRR644531 >=2 reads all REF":
        f"other base in both {PE1} libraries; WBPS19 base on all reads (at least 2) of {PE2}",
    "PE_both_hom_alt, SRR644531 >=2 reads all REF":
        f"other base in both {PE1} libraries; WBPS19 base on all reads (at least 2) of {PE2}",
    "PE_both_hom_alt, SRR644531 >=2 reads all ALT":
        f"other base in both {PE1} libraries and on all reads (at least 2) of {PE2}",
    "PE_both_hom_alt": f"homozygous for the other base in both {PE1} libraries",
    "PE_both_hom_ref (non-ref elsewhere)": f"WBPS19 base in both {PE1} libraries (other base in another library)",
    "MX_hom_alt": f"homozygous for the other base in {MX}",
    "MX_hom_ref (non-ref elsewhere)": f"WBPS19 base in {MX} (other base in another library)",
}
ASSEMBLY_SITE_SETS = ["MX_homref__PE_homalt_both (fixed; ref = Mexico allele)",
                      "MX_homalt__PE_homref_both (fixed; ref = Peru allele)",
                      "all3_homalt (reference differs from all Illumina runs)",
                      "PE_both_hom_alt, SRR644531 >=2 reads all ALT",
                      "PE_both_hom_alt, SRR644531 >=2 reads all REF"]
GENOME_STATS = {"het_SNV": "heterozygous single-nucleotide sites", "hom_alt_SNV":
                "homozygous single-nucleotide differences from WBPS19",
                "het_indel": "heterozygous insertions or deletions",
                "hom_alt_indel": "homozygous insertions or deletions relative to WBPS19"}
PAIR_STATS = {"fixed_difference_opposite_homozygotes": "homozygous differences (opposite homozygous sites)",
              "het_shared_same_alleles": "heterozygous sites shared, same two bases",
              "het_vs_hom_discordant": "heterozygous in one library, homozygous in the other"}
VARIANT_CLASS = {   # variants_family_loci.class -> words (order = display order)
    "PSV_candidate": "intermediate read fraction in collapsed sequence (possible paralogous sequence variant)",
    "polymorphic_single_copy": "heterozygous at single-copy depth",
    "fixed_alt": "homozygous difference from WBPS19",
    "intermediate_AF_depth_ambiguous": "intermediate read fraction, depth ambiguous",
    "sample_specific_in_collapsed": "seen in this library only, within collapsed sequence",
    "library_discordant_in_collapsed": "discordant between the two libraries of one genotype, within collapsed sequence",
    "low_frequency": "other base on few reads (below the calling fraction)",
    "multimap_only": "other base only on reads that map to several places",
    "low_depth": "too few reads to call",
    "ref": "WBPS19 base only",
    "reference_N_artifact": "WBPS19 sequence is N (artefact)",
}
READ_CHECK = {
    "Peruvian-assembly error (no Peruvian read carries it)":
        "assembly error: no read of the Peruvian libraries carries the base",
    "GCA-Mexico assembly error (no read carries it)": "assembly error: no read carries the base",
    "WBPS consensus error: all Illumina reads (Mexico and Peru) carry the compared-assembly base; not an isolate "
    "difference": "WBPS19 consensus error: every Illumina library carries the base of the compared assembly",
    "WBPS consensus error (Mexican reads carry the GCA-Mexico base)":
        "WBPS19 consensus error: reads of the Mexican libraries carry the base of the compared assembly",
    "absent in Mexican reads, present in Peruvian reads (assembly of a paralogue?)":
        "not seen in reads of the Mexican libraries; seen in reads of the Peruvian libraries",
    "indel absent from all Illumina reads: assembly error in the compared assembly":
        "assembly error: insertion or deletion not seen in any Illumina read",
    "indel: no read spans site+-5 bp in some run (reference junction or zero coverage; see "
    "structural_family_loci.tsv)": "not assessable: no read spans the site (± 5 bp) in at least one library",
    "intermediate in Mexican reads: PSV/collapsed copy or polymorphism in the Mexican material":
        "intermediate read fraction in the Mexican libraries (collapsed copy or heterozygous site)",
    "intermediate/present in Mexican and Peruvian reads: PSV (collapsed paralogue) or shared polymorphism":
        "intermediate or present in Mexican and Peruvian libraries (collapsed copy or shared heterozygous site)",
    "mixed": "mixed read evidence",
    "not_assessable: reference locus is not on the WBPS assembly (no WBPS member in orthogroup)":
        "not assessable: the reference locus has no WBPS19 counterpart",
    "present in Peruvian reads only, not fixed: isolate-specific copy/allele (not a fixed difference)":
        "seen only in reads of the Peruvian libraries, not homozygous (differs between genotypes)",
    "no_read_depth": "not assessable: no read depth at the site",
}


def row(part, libraries, site_set, measure, count=NA, out_of=NA, callable_mb=NA, per_mb=NA, interval=NA,
        fraction=NA):
    return dict(part=PARTS[part], libraries=libraries, site_set=site_set, measure=measure, count=count,
                out_of=out_of, callable_mb=callable_mb, per_mb=per_mb, interval=interval, fraction=fraction)


def pair_label(s: str) -> str:
    a, b = re.split(r"\s*(?:\||vs)\s*", s.strip())
    return f"{B.library_label(a)} vs {B.library_label(b)}"


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    div = figio.load("diversity_genomewide")
    ident = figio.load("sample_identity")
    var = figio.load("variants_family_loci", usecols=["contig", "pos", "run", "class", "primary_locus"])
    gts = figio.load("isolate_genotypes", usecols=["locus", "kind", "run", "in_final_OAF_set", "in_current_oncA_list"])
    snv = figio.load("assembly_snv_read_check", usecols=["compared_assembly", "type", "read_check"])
    rows = []

    # A. library pairs (genome-wide, jointly callable sequence)
    pairs = sorted(div.loc[div["sample"].str.contains(r"\|", na=False), "sample"].unique(),
                   key=lambda s: tuple(B.library_order(a) for a in s.split("|")))
    for p in pairs:
        lab = pair_label(p)
        d = div[div["sample"] == p]
        for stat, words in PAIR_STATS.items():
            sub = d[d["statistic"] == stat].copy()
            sub["o"] = sub["site_class"].map(SEQ_ORDER.index)
            for r in sub.sort_values("o").itertuples():
                if r.callable_bp == 0:
                    continue
                rows.append(row("A", lab, SEQ_CLASS[r.site_class], words, count=integer(r.numerator),
                                callable_mb=fx(r.callable_bp / 1e6, 1), per_mb=fx(r.per_kb * 1e3, 2),
                                interval=ival(r.ci95_lo_per_kb * 1e3, r.ci95_hi_per_kb * 1e3, 2)))
        comp = p.replace("|", " vs ")
        g = ident[(ident["test"] == "a_illumina_pairs") & (ident["comparison"] == comp)]
        conc = g[g["metric"] == "genotype_concordance"]
        if len(conc):
            c = conc.iloc[0]
            rows.append(row("A", lab, "sites with a non-WBPS19 base in either library",
                            "same genotype in both libraries (concordance)", out_of=integer(c.n_sites),
                            fraction=fx(c.value, 4)))
    # B. single libraries
    singles = sorted(div.loc[~div["sample"].str.contains(r"\|", na=False), "sample"].unique(), key=B.library_order)
    for s in singles:
        d = div[div["sample"] == s]
        for stat, words in GENOME_STATS.items():
            sub = d[d["statistic"] == stat].copy()
            sub["o"] = sub["site_class"].map(SEQ_ORDER.index)
            for r in sub.sort_values("o").itertuples():
                if r.callable_bp == 0:
                    continue
                rows.append(row("B", B.library_label(s), SEQ_CLASS[r.site_class], words, count=integer(r.numerator),
                                callable_mb=fx(r.callable_bp / 1e6, 1), per_mb=fx(r.per_kb * 1e3, 2),
                                interval=ival(r.ci95_lo_per_kb * 1e3, r.ci95_hi_per_kb * 1e3, 2)))
    # C. 454 libraries against the Illumina-defined site sets
    c454 = ident[ident["test"].isin(["a_454_vs_Mexico_Illumina", "a_454_vs_Peru_Illumina"])]
    for acc in sorted(c454["comparison"].unique(), key=B.library_order):
        d = c454[c454["comparison"] == acc]
        for ss in ["MX_hom_alt", "MX_hom_ref (non-ref elsewhere)", "PE_both_hom_alt",
                   "PE_both_hom_ref (non-ref elsewhere)"]:
            e = d[d["site_set"] == ss]
            n = e[e["metric"] == "sites_>=2_reads_all_opposite_allele"]
            f = e[e["metric"] == "fraction_opposite"]
            if not len(n):
                continue
            rows.append(row("C", B.library_label(acc), SITE_SETS[ss],
                            "sites with at least 2 reads, all reads carrying the other base", count=integer(n.iloc[0].value),
                            out_of=integer(n.iloc[0].n_sites), fraction=fx(f.iloc[0].value, 4)))
    adm = ident[ident["test"] == "a_admixture_minor_reads"]
    adm_words = {"minor_allele_read_fraction": "reads carrying the base of the other genotype (out of all reads at these sites)",
                 "frac_sites_with_both_alleles_(>=2_reads)": "sites with both bases among at least 2 reads (out of sites scored)",
                 "ALT_read_fraction_pooled": "reads carrying the non-WBPS19 base, pooled over the sites scored"}
    for acc in sorted(adm["comparison"].unique(), key=B.library_order):
        d = adm[adm["comparison"] == acc]
        for r in d.itertuples():
            cnt, tot = NA, integer(r.n_sites)
            meas = adm_words[r.metric]
            if r.metric == "minor_allele_read_fraction":
                tot = NS
                m = re.search(r"minor reads (\d+) of (\d+)", str(r.note))
                if m:
                    cnt, tot = int(m.group(1)), int(m.group(2))
            rows.append(row("C", B.library_label(acc), SITE_SETS[r.site_set], meas, count=cnt, out_of=tot,
                            fraction=fx(r.value, 4)))
    # D. assemblies at the same site sets
    ab = ident[ident["test"] == "b_assembly_bases"].copy()
    ab["tag"] = ab["comparison"].str.split().str[0]
    for ss in ASSEMBLY_SITE_SETS:
        for tag in B.sem.ASSEMBLY_ORDER:
            e = ab[(ab["site_set"] == ss) & (ab["tag"] == tag)]
            if not len(e):
                continue
            m = dict(zip(e["metric"], e["value"]))
            rows.append(row("D", B.assembly_label(tag), SITE_SETS[ss],
                            "assembly carries the non-WBPS19 base (of sites aligned one-to-one)",
                            count=integer(m["assembly_has_ALT_read_allele"]), out_of=integer(m["unique_1to1_aligned"]),
                            fraction=fx(m["frac_ALT_among_unique"], 4)))
    # E. variant classes at family loci (site x library)
    unknown = sorted(set(var["class"].dropna()) - set(VARIANT_CLASS))
    if unknown:
        raise ValueError(f"variants_family_loci: unknown class values {unknown}: add their words")
    # HANDOVER: the variant tables were rebuilt on freeze 2 and flag every locus (in_final_OAF_set,
    # in_current_oncA_list); part E is counted on the flagged loci only, the loci of the earlier list are left out
    truthy = ("True", "true", "1", "yes")
    gu = gts.drop_duplicates("locus")
    final = gu[gu["in_final_OAF_set"].astype(str).isin(truthy) | gu["in_current_oncA_list"].astype(str).isin(truthy)]
    n_left_out = int(len(gu) - len(final))
    if final.empty or not set(var["primary_locus"].dropna()) <= set(gu["locus"]):
        raise ValueError("variants_family_loci / isolate_genotypes: loci do not match or no locus is flagged final")
    var = var[var["primary_locus"].isin(set(final["locus"]))]
    n_loci = final.groupby("kind")["locus"].nunique().to_dict()
    site_set_e = (f"variant sites at the family loci "
                  f"({n_loci.get('OAF_locus', 0)} OAF loci and {n_loci.get('oncA_like_gene', 0)} oncA-like genes; "
                  f"{var['primary_locus'].nunique()} loci carry variant sites)")
    for acc in sorted(var["run"].unique(), key=B.library_order):
        d = var[var["run"] == acc]
        tot = len(d)
        for k, words in VARIANT_CLASS.items():
            n = int((d["class"] == k).sum())
            rows.append(row("E", B.library_label(acc), site_set_e, words, count=n, out_of=tot,
                            fraction=fx(n / tot, 4) if tot else NS))
    # F. assembly-versus-assembly differences checked with reads
    unknown = sorted(set(snv["read_check"].dropna()) - set(READ_CHECK))
    if unknown:
        raise ValueError(f"assembly_snv_read_check: unknown read_check values {unknown}")
    order = list(READ_CHECK)
    for tag in [t for t in B.sem.ASSEMBLY_ORDER if t in set(snv["compared_assembly"])]:
        for typ, tword in (("SNV", "single-nucleotide differences"), ("indel", "insertions or deletions")):
            d = snv[(snv["compared_assembly"] == tag) & (snv["type"] == typ)]
            if not len(d):
                continue
            tot = len(d)
            for verdict, n in sorted(d["read_check"].value_counts().items(), key=lambda kv: order.index(kv[0])):
                rows.append(row("F", f"{B.assembly_label(tag)} against WBPS19 (PRJNA170813)",
                                f"{tword} at family loci", READ_CHECK[verdict], count=int(n), out_of=tot,
                                fraction=fx(n / tot, 4)))

    df = B.frame(rows, COLS)
    foot = (
        "Libraries are named by genotype, platform and run accession; the three Illumina libraries are "
        f"{B.library_label('SRR524725')}, {B.library_label('SRR646564')} and {B.library_label('SRR650708')}. "
        "The two Peruvian genotype 1 libraries are one genotype; the homozygous differences between the two "
        "sequenced genotypes are the opposite homozygous sites between Mexican genotype A and Peruvian genotype 1.",
        "WBPS19, the reference assembly and gene set (PRJNA170813; Mexican reference genotype). Other base, a base "
        "other than the WBPS19 base. Mb, megabase pairs of callable sequence (jointly callable in both libraries for a pair).",
        "95 % interval: block-bootstrap interval of the rate per Mb (parts A and B). Fraction = count / out of; "
        "Out of is the number of sites (or reads) scored.",
        "Part C uses sites defined by the Illumina libraries; a 454 library that carries the other base at most "
        "sites does not share the genotype that defined them. Part D: assemblies are named by accession only.",
        f"Part E counts variant sites by class at the family loci of the final sets ({n_left_out} loci of an earlier "
        "list that are not in the final sets are left out). Classes come from read fractions and depth relative to single-copy "
        "depth; an intermediate read fraction in collapsed sequence can be a difference between copies or a "
        "heterozygous site.",
        "Part F: differences between assemblies at family loci, classified by the reads of the seven genomic "
        "libraries.",
    )
    B.write(TID, df, title="Which libraries share a genotype; variation between the sequenced genotypes",
            footnotes=foot, column_labels=LABELS,
            number_formats={c: B.fx_format for c in ("callable_mb", "per_mb", "interval", "fraction")})


if __name__ == "__main__":
    figio.main_guard(main, TID)
