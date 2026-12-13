"""ts_variant_reads - Reads at published variant sites per library; the two TSA18 forms in T. saginata reads.

One counting rule everywhere (S-008): the read team's canonical counts (variant_counts_summary: base quality >= 20,
MAPQ >= 0, duplicates excluded); the count without the base-quality filter is given beside it.
Parts:
  A  the named-antigen sites of the copy-number figure (Y69 of TSOL18; the TSOL16B-type coding pair and its third,
     synonymous difference): reads with the published base k/n per library in the fixed library order, per cent with
     the 95% interval, k/n without the base-quality filter, spliced fragments of the egg libraries (printed);
  B  the two published TSA18 forms of T. saginata (ruling 12, S-053): fragments at the diagnostic sites and
     fragments spanning two or more diagnostic sites, per run (printed);
  C  form-specific 25-mers of the two TSA18 forms in the T. saginata and T. asiatica runs (printed);
  D  every published variant site x library (canonical rule; XLSX / TSV, dictionary printed).
Inputs: variant_counts_summary, tsa18_read_support, tsa18_diagnostic_sites, tsa18_records.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_variant_reads"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Reads at published variant sites per library; the two TSA18 forms in Taenia saginata reads"
NAMED = ("a_H69Y", "b_TSOL16B")


def _kn(k, n):
    if A.missing(n) or int(n) == 0:
        return NS
    return f"{A.num(int(k))}/{A.num(int(n))}"


def _kn_seen(k, n):
    """k/n; a zero count of the published base in a library is 'not seen (0/n)' (consistency rules section 6)"""
    v = _kn(k, n)
    if not A.missing(n) and int(n) > 0 and int(k) == 0:
        return A.WithState(v, A.NSEEN)
    return v


def _pct(v, lo, hi):
    if A.missing(v):
        return NS
    if float(lo) == 0:          # lower bound 0: the interval is stated by its upper end
        return f"{A.num(100 * v, 1)}% (at most {A.num(100 * hi, 1)}%)"
    return f"{A.num(100 * v, 1)}% ({A.num(100 * lo, 1)}{A.EN}{A.num(100 * hi, 1)}%)"


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    vc = figio.load("variant_counts_summary")
    ts = figio.load("tsa18_read_support")
    sites = figio.load("tsa18_diagnostic_sites")
    recs = figio.load("tsa18_records")
    # HANDOVER: canonical Y69 / TSOL16B counts (19/77 rule: base quality >= 20, duplicates excluded) from
    # r2_variant_counts_summary.tsv; TSA18 counts from r2_tsag_tsa18_read_support.tsv; canonical keys expected
    lib = vc[vc.row_type == "library"].copy()
    rules = set(lib["filter"].astype(str))
    if len(rules) != 1:
        raise ValueError(f"variant_counts_summary mixes counting rules: {rules}")
    lib["_o"] = lib.library.map(lambda a: sem.LIBRARY[a].order)

    # ------------------------------------------------------------------ A named-antigen sites
    rows_a = []
    named = lib[lib.site_class.isin(NAMED)].sort_values(["site_class", "pos", "_o"])
    for r in named.itertuples():
        is_egg = sem.LIBRARY[r.library].kind == "rna"
        k = _kn(r.n_alt, r.total_ref_alt)
        if not A.missing(r.total_ref_alt) and int(r.total_ref_alt) > 0 and int(r.n_alt) == 0:
            k = A.WithState(k, A.NSEEN)
        rows_a.append(dict(site=A.translate(r.site_label).replace("(Y69 = T)", "").strip(),
                           library=A.library_label(r.library),
                           k=k, pct=_pct(r.alt_fraction, r.alt_fraction_lo95, r.alt_fraction_hi95),
                           nobq=_kn_seen(r.alt_noBQ, r.total_noBQ),
                           spliced=_kn_seen(r.spliced_alt, r.spliced_total) if is_egg else NA))
    df_a = A.frame(rows_a, ["site", "library", "k", "pct", "nobq", "spliced"])

    # ------------------------------------------------------------------ B / C TSA18 forms
    sp_of = {"tsag": "Taenia saginata", "tasi": "Taenia asiatica"}
    pooled = ts[ts.evidence == "fragment-sites pooled over SNV sites"]
    haps = ts[ts.evidence == "fragment haplotypes over >= 2 diagnostic SNVs"]
    rows_b = []
    n_snv = int((sites.site_type == "SNV").sum())
    for run in sorted(pooled.run.unique()):
        for mq in sorted(pooled[pooled.run == run].mapq_min.unique()):
            p = pooled[(pooled.run == run) & (pooled.mapq_min == mq)].iloc[0]
            h = haps[(haps.run == run) & (haps.mapq_min == mq)].iloc[0]
            mqt = f"mapping quality at least {int(mq)}" if mq else "any mapping quality"
            rows_b.append(dict(run=run, evid=f"fragments at the {n_snv} single-nucleotide sites ({mqt})",
                               a=int(p.n_formA), b=int(p.n_formB), o=int(p.n_other_or_conflict),
                               share=_pct(p.formB_fraction, p.formB_ci95_lo, p.formB_ci95_hi)))
            nh = int(h.n_formA) + int(h.n_formB) + int(h.n_other_or_conflict)
            bh = A.WithState(f"0/{A.num(nh)}", A.NSEEN) if int(h.n_formB) == 0 else int(h.n_formB)
            rows_b.append(dict(run=run, evid=f"fragments spanning two or more sites ({mqt})", a=int(h.n_formA),
                               b=bh, o=int(h.n_other_or_conflict), share=NA))
    df_b = A.frame(rows_b, ["run", "evid", "a", "b", "o", "share"])
    km = ts[ts.evidence == "kmer"].copy()
    km["_s"] = km.species.map(list(sp_of).index)
    rows_c = []
    for r in km.sort_values(["_s", "run", "site_id"]).itertuples():
        copies = (f"{A.num(r.copies_per_haploid_genome, 2)} ({A.num(r.copies_interval_lo, 2)}{A.EN}"
                  f"{A.num(r.copies_interval_hi, 2)})")
        if float(r.copies_per_haploid_genome) == 0:
            copies = A.WithState(copies, A.NSEEN)
        rows_c.append(dict(species=sp_of[r.species], run=r.run, kind=str(r.site_id).replace(" specific", " only"),
                           n=int(r.n_kmers), asm=int(r.n_kmers_in_assembly), reads=int(r.n_kmers_with_reads),
                           median=A.Fx(r.median_read_count, 0), copies=copies))
    df_c = A.frame(rows_c, ["species", "run", "kind", "n", "asm", "reads", "median", "copies"])

    # ------------------------------------------------------------------ D every site
    rows_d = []
    for r in lib.sort_values(["site_class", "locus", "pos", "_o"]).itertuples():
        rows_d.append(dict(site=A.translate(r.site_label), antigen=A.translate(str(r.antigen)),
                           locus=str(r.locus).replace("tsol_wbps:", ""),
                           position=f"{A.contig(r.contig)}:{A.num(int(r.pos))}",
                           records=A.translate(str(r.published_records_with_alt)).replace(";", "; ")
                           .replace("AF267119.1(TSO45-4B)", "AF267119.1 (TSO45-4B, 152-aa transcript)")
                           .replace("AF267124.1(TSO45-4B)", "AF267124.1 (TSO45-4 gene)").replace("(", " (")
                           .replace("  (", " ("),
                           library=A.library_label(r.library),
                           k=(A.WithState(_kn(r.n_alt, r.total_ref_alt), A.NSEEN)
                              if not A.missing(r.total_ref_alt) and int(r.total_ref_alt) > 0 and int(r.n_alt) == 0
                              else _kn(r.n_alt, r.total_ref_alt)),
                           pct=_pct(r.alt_fraction, r.alt_fraction_lo95, r.alt_fraction_hi95),
                           nobq=_kn_seen(r.alt_noBQ, r.total_noBQ)))
    df_d = A.frame(rows_d, ["site", "antigen", "locus", "position", "records", "library", "k", "pct", "nobq"])

    form_of = {str(a): str(f).split(" (")[0] for a, f in zip(recs.accession, recs.form_assignment)}
    forms = "; ".join(f"{f}: {', '.join(sorted(a for a, g in form_of.items() if g == f))}"
                      for f in sorted(set(form_of.values())))
    parts = []
    for df, kw in (
            (df_a, dict(title="A. Named-antigen sites in Taenia solium", group_column="site",
                        column_labels={"site": "Site", "library": "Library",
                                       "k": "Reads with the published base (k/n)", "pct": "Reads with the base (95% interval)",
                                       "nobq": "Without the base-quality filter (k/n)",
                                       "spliced": "Spliced fragments (k/n)"})),
            (df_b, dict(title="B. The two published TSA18 forms in Taenia saginata: fragments at diagnostic sites",
                        group_column="run",
                        column_labels={"run": "Run", "evid": "Evidence", "a": "Form A (n)", "b": "Form B (n)",
                                       "o": "Other base or mixed (n)", "share": "Form B, per cent (95% interval)"})),
            (df_c, dict(title="C. 25-mers of the two TSA18 forms", group_column="species",
                        column_labels={"species": "Species", "run": "Run", "kind": "25-mers",
                                       "n": "25-mers (n)", "asm": "In the assembly (n)", "reads": "In the reads (n)",
                                       "median": "Median read count",
                                       "copies": "Copies per haploid genome (interval)"},
                        species_columns=("species",))),
            (df_d, dict(title="D. Every published variant site in every library", identifier_columns=("records",),
                        column_labels={"site": "Site", "antigen": "Antigen", "locus": "Locus",
                                       "position": "Position (WBPS19)", "records": "Published records with the base",
                                       "library": "Library", "k": "Reads with the published base (k/n)",
                                       "pct": "Reads with the base (95% interval)",
                                       "nobq": "Without the base-quality filter (k/n)"},
                        column_notes={"site": "published difference and its effect on the protein",
                                      "antigen": "antigen whose records carry the difference",
                                      "locus": "assembled locus of this study (identifier)",
                                      "position": "contig and position in the WBPS19 assembly",
                                      "records": "GenBank records that carry the published base",
                                      "library": "library in the fixed order of the study",
                                      "k": "reads (egg libraries: fragments) with the published base of all reads "
                                           "with either base; base quality at least 20, duplicates excluded",
                                      "pct": "per cent of reads with the published base, 95% binomial interval",
                                      "nobq": "the same count without the base-quality filter"},
                        printed="dictionary"))):
        d, s = A.finalize(df)
        parts.append(tablelib.Part(df=d, cell_states=s, number_formats=A.numeric_formats(d), **kw))
    notes = (
        tablelib.Note("Fragments of reads aligned to the WBPS19 assembly that carry the published base, of all "
                      "fragments with either base; base quality at least 20, duplicates excluded (the counting rule "
                      "used throughout the paper); 95% binomial interval. Egg libraries: RNA-seq libraries of mostly "
                      "genomic DNA; spliced fragments are counted separately.", header="k", part="A"),
        tablelib.Note("Within the three genotypes where they are seen these are paralogous sequence variants "
                      "(differences between copies); 'not seen' gives the count k/n of the library. The Peruvian genotype 2 "
                      "library and the Zambian material give read counts at variant sites only.", header="site",
                      part="A"),
        tablelib.Note(f"Published TSA18 records by form: {forms}. Fragments are typed at the single-nucleotide "
                      "diagnostic sites of the two forms. The form B base is on a small share of fragments at "
                      "single sites but on no fragment that spans two or more sites, and the 25-mers of form B have no "
                      "reads above background (part C): within the sample examined the two forms are not copies.", header="evid", part="B"),
        tablelib.Note("25-mers that occur in one published form only (form A, form B) or in both forms; "
                      "copies per haploid genome from the median read count over the single-copy baseline of the "
                      "run.", header="kind", part="C"),
    )
    tablelib.write_table(TID, parts=parts, title=TITLE, notes=notes,
                         abbreviations="MAPQ, mapping quality")


if __name__ == "__main__":
    figio.main_guard(main, TID)
