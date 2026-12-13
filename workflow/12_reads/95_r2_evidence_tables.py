#!/usr/bin/env python
"""95: evidential tables for the figure / table team, read from the module's result tables and caches (final
integration, 2026-12-13; review items S-005, S-053, S-004(3), S-050).  Nothing is typed in; every value is read from a
table (or recounted from the k-mer cache and checked against the table that already states it).

Outputs (results/read_based/):
  r2_genome_size_comparison.tsv   every genome-size estimate side by side (ruling 13): 21-mer spectrum (model-free, per
        definition of the single-copy peak; per library), GenomeScope2 (ploidy 1 / 2), read depth (assembled sequence
        only, per library), the assembly, published values as quoted by a referee (not checked against the papers).
        Columns: row_id, quantity, estimate, method, library, library_note, value (as quoted), value_lo_Mb, value_hi_Mb,
        role (reported / beside / definition detail / not used: reason), source_file, selector.  The three 'reported'
        rows are the ruling-13 statement (245-253 Mb; 190-236 Mb; 122.4 Mb); GenomeScope2 247-249 Mb is 'beside'.
  r2_tsa18_evidence_table.tsv     ruling 12 negative result, ready for Table S13 / S15: the two published T. saginata
        TSA18 forms x the two T. saginata libraries x two methods (mapping: fragment-sites at the diagnostic SNVs;
        mapping-free: form-specific 25-mers) = 8 rows, with count_definition, counts, fraction / copies with interval,
        the split at site D008 (a variant among the form-A copies, seen by both methods), the linked-fragment counts and
        the key name of each cell (keys written by 90).  The 25-mer counts are RECOUNTED here from the k-mer caches
        (data/reads_xspecies/tsag/kmer: targets of 70, read counts of 71) and must equal the rows of
        r2_tsag_tsa18_read_support.tsv (75), or the script fails.
  r2_xsp_per_locus_feature_comparison.tsv   per species x run x named type: the per-locus read copies per assembled
        copy over the locus SPAN (the quantity of r2_xsp_named_type_copy_number.tsv, its sum and nulls, and of the
        locus calls) beside the same estimator over the CDS union only (rows feature == 'CDS' of
        r2_xsp_kmer_copy_number_loci.tsv and r2_fig_xsp_copy_number.tsv).  Resolves 'T. multiceps 18K 0.95 vs 0.79':
        0.79 = span (canonical per-locus value), 0.95 = CDS-only 25-mers (another quantity); both medians of read
        copies per assembled copy of the same run (SRR3103080); 11 of the twelve 18K loci have no assembly-unique 25-mer
        (L423: 43 of 1,119), so the per-locus value is the family value divided equally among the assembled copies.
Register: rows of r2_superseded_files.tsv maintained here (text-level, byte-stable; 49_r2_locus_common.register_superseded):
  the renamed target identifier of copy_number_cross_library.tsv / af_depth_compatibility.tsv; the round-1 notes moved to
  superseded_round1/.
Run after 16, 58, 72/75 tables exist and BEFORE 90 (90 writes the keys of these tables).
Command (repo root): nice -n 10 python -I -B workflow/12_reads/95_r2_evidence_tables.py     (seconds; ~0.6 GB RAM)
"""
from __future__ import annotations

import gzip
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("lc", HERE / "49_r2_locus_common.py")
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)
REPO, RES = lc.REPO, lc.RES
OUT_GS = RES / "r2_genome_size_comparison.tsv"
OUT_TSA = RES / "r2_tsa18_evidence_table.tsv"
OUT_PLF = RES / "r2_xsp_per_locus_feature_comparison.tsv"
FIVE = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708"]
LIBN = {"SRR524725": "Mexico genotype A, Illumina GA IIx (GC-biased)", "SRR522869": "Mexico reference genotype, 454 Ti",
        "SRR522868": "Mexico pool, 454 GS20", "SRR646564": "Peru genotype 1, HiSeq PE (complete run for the spectrum)",
        "SRR650708": "Peru genotype 1, HiSeq mate-pair (30 M-pair subsample for the spectrum)",
        "SRR644531": "Peru genotype 2, 454 (not interpretable for depth)",
        "SRR14668031": "Zambia proglottid DNA, MiSeq (unusable for depth)"}


def fail(msg):
    raise SystemExit(f"95_r2_evidence_tables: {msg}")


def T(name):
    p = RES / name
    if not p.exists():
        fail(f"missing {p}")
    return pd.read_csv(p, sep="\t", low_memory=False)


def one(df, what):
    if len(df) != 1:
        fail(f"expected one row for {what}, found {len(df)}")
    return df.iloc[0]


def mb(x):
    return f"{float(x):.1f}"


def rr0(lo, hi):
    a, b = f"{float(lo):.0f}", f"{float(hi):.0f}"
    return a if a == b else f"{a}-{b}"


def write(df, path):
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")
    print(f"95: {path.name}: {len(df)} rows")


# =====================================================================================================================
# 1. genome size (ruling 13; review S-005)
# =====================================================================================================================
def genome_size():
    rows = []
    sp = T("r2_kmer_spectrum_summary.tsv").set_index("library")
    src_sp = "results/read_based/r2_kmer_spectrum_summary.tsv"
    if "SRR646564" not in sp.index:
        fail("no SRR646564 row in r2_kmer_spectrum_summary.tsv")
    DEF = [("genome_size_excl_ctl_Mb_lambda_mode", "peak = histogram mode"),
           ("genome_size_excl_ctl_Mb_lambda_mean1x", "peak = mean of the 1x peak"),
           ("genome_size_excl_ctl_Mb_lambda_busco25", "peak = BUSCO single-copy 25-mer value"),
           ("genome_size_excl_ctl_le100x_Mb_lambda_mode", "peak = mode; k-mers above 100 x the peak left out"),
           ("genome_size_excl_ctl_le100x_Mb_lambda_busco25", "peak = BUSCO value; k-mers above 100 x the peak left out"),
           ("genome_size_all_Mb", "peak = mode; every k-mer incl. mitochondrial / rDNA / PhiX")]
    METHOD = ("whole-read 21-mer spectrum, model-free: k-mer mass above the error trough / single-copy peak lambda "
              "(mitochondrial, rDNA and PhiX 21-mers excluded unless stated)")
    p = sp.loc["SRR646564"]
    lo, hi = float(p.genome_size_excl_ctl_Mb_lambda_mode), float(p.genome_size_excl_ctl_Mb_lambda_busco25)
    rows.append(dict(row_id="kmer21_SRR646564_reported", quantity="genome size", estimate="21-mer spectrum, complete Peruvian run",
                     method=METHOD + "; peak = mode or BUSCO 25-mer value", library="SRR646564", library_note=LIBN["SRR646564"],
                     value=f"{rr0(min(lo, hi), max(lo, hi))} Mb", value_lo_Mb=min(lo, hi), value_hi_Mb=max(lo, hi),
                     role="reported (ruling 13)", source_file=src_sp,
                     selector="library == SRR646564: genome_size_excl_ctl_Mb_lambda_mode, genome_size_excl_ctl_Mb_lambda_busco25"))
    for lib in sp.index:
        r = sp.loc[lib]
        for col, d in DEF:
            role = ("definition detail (complete run; peak within 3 % of the BUSCO value)" if lib == "SRR646564" else
                    "not used for the size: GA IIx library, 20x and GC-biased (peak definition moves the value 263-313 Mb)"
                    if lib == "SRR524725" else
                    "not used for the size: 11x mate-pair subsample, error tail overlaps the peak")
            rows.append(dict(row_id=f"kmer21_{lib}_{col.replace('genome_size_', '').replace('_Mb', '')}", quantity="genome size",
                             estimate=f"21-mer spectrum, {d}", method=METHOD, library=lib, library_note=LIBN.get(lib, ""),
                             value=f"{mb(r[col])} Mb", value_lo_Mb=float(r[col]), value_hi_Mb=float(r[col]), role=role,
                             source_file=src_sp, selector=f"library == {lib}: {col}"))
    gs = T("r2_genomescope_fits.tsv")
    src_gs = "results/read_based/r2_genomescope_fits.tsv"
    g6 = gs[gs.library == "SRR646564"]
    if sorted(g6.ploidy.astype(int)) != [1, 2]:
        fail("GenomeScope2 SRR646564: ploidy 1 and 2 expected")
    glo, ghi = float(g6.haploid_length_Mb_min.min()), float(g6.haploid_length_Mb_max.max())
    rows.append(dict(row_id="genomescope2_SRR646564_beside", quantity="genome size", estimate="GenomeScope2, complete Peruvian run",
                     method="GenomeScope2 model fit to the same 21-mer spectrum, haploid length (ploidy 1 and 2; min-max)",
                     library="SRR646564", library_note=LIBN["SRR646564"], value=f"{rr0(glo, ghi)} Mb", value_lo_Mb=glo, value_hi_Mb=ghi,
                     role="beside (model-based check of the same spectrum)", source_file=src_gs,
                     selector="library == SRR646564, ploidy 1 and 2: min(haploid_length_Mb_min)-max(haploid_length_Mb_max)"))
    for _, r in gs.iterrows():
        lib = r.library
        role = ("definition detail" if lib == "SRR646564" else
                "not used for the size: quote only with the GC / low-coverage caveat (20x GA IIx)" if lib == "SRR524725" else
                "not used: the fit failed in substance (kmercov against a peak at 11; 11x mate-pair subsample)")
        rows.append(dict(row_id=f"genomescope2_{lib}_p{int(r.ploidy)}", quantity="genome size", estimate=f"GenomeScope2, ploidy {int(r.ploidy)}",
                         method=f"GenomeScope2 haploid length (model fit {r.model_fit_pct_min:.1f} % whole / {r.model_fit_pct_max:.1f} % fitted range; kmercov {r.kmercov:.1f})",
                         library=lib, library_note=LIBN.get(lib, ""), value=f"{mb(r.haploid_length_Mb_min)}-{mb(r.haploid_length_Mb_max)} Mb",
                         value_lo_Mb=float(r.haploid_length_Mb_min), value_hi_Mb=float(r.haploid_length_Mb_max), role=role,
                         source_file=src_gs, selector=f"library == {lib}, ploidy == {int(r.ploidy)}: haploid_length_Mb_min-haploid_length_Mb_max"))
    cs = T("collapsed_summary.tsv")
    src_cs = "results/read_based/collapsed_summary.tsv"
    five = cs[cs.sample_id.isin(FIVE)]
    if len(five) != 5:
        fail("collapsed_summary.tsv: five interpretable libraries expected")
    dlo, dhi = float(five.read_implied_nuclear_Mb_gc.min()), float(five.read_implied_nuclear_Mb_gc.max())
    rows.append(dict(row_id="depth_five_reported", quantity="genome size", estimate="read depth, five interpretable libraries",
                     method="read-depth-implied nuclear genome size: assembled sequence x GC-corrected depth / single-copy (BUSCO) "
                            "baseline; sees only sequence present in the assembly", library=", ".join(FIVE), library_note="min-max over the five",
                     value=f"{rr0(dlo, dhi)} Mb", value_lo_Mb=dlo, value_hi_Mb=dhi, role="reported (ruling 13)", source_file=src_cs,
                     selector="sample_id in the five interpretable libraries: read_implied_nuclear_Mb_gc (min-max)"))
    for _, r in cs.iterrows():
        role = "definition detail" if r.sample_id in FIVE else "not used: library not interpretable for depth"
        rows.append(dict(row_id=f"depth_{r.sample_id}", quantity="genome size", estimate="read depth, one library",
                         method="read-depth-implied nuclear genome size (assembled sequence only)", library=r.sample_id,
                         library_note=LIBN.get(r.sample_id, str(r.platform)), value=f"{mb(r.read_implied_nuclear_Mb_gc)} Mb",
                         value_lo_Mb=float(r.read_implied_nuclear_Mb_gc), value_hi_Mb=float(r.read_implied_nuclear_Mb_gc), role=role,
                         source_file=src_cs, selector=f"sample_id == {r.sample_id}: read_implied_nuclear_Mb_gc"))
    asm = cs.assembly_Mb_WBPS.astype(float).unique()
    if len(asm) != 1:
        fail("assembly_Mb_WBPS not unique")
    rows.append(dict(row_id="assembly_reported", quantity="genome size", estimate="assembly (WBPS19)", method="assembled length",
                     library="-", library_note="", value=f"{mb(asm[0])} Mb", value_lo_Mb=float(asm[0]), value_hi_Mb=float(asm[0]),
                     role="reported (ruling 13)", source_file=src_cs, selector="assembly_Mb_WBPS (identical in every row)"))
    pub = str(sp.loc["SRR646564", "published_and_assembly"])
    for lab, rx in (("cytofluorometry", r"(\d+) Mb cytofluorometry"), ("genomic clones", r"(\d+) Mb from genomic clones"),
                    ("C-value 0.28 pg", r"= (\d+) Mb\)")):
        m = re.search(rx, pub)
        if not m:
            fail(f"published value '{lab}' not found in published_and_assembly")
        rows.append(dict(row_id=f"published_{lab.split()[0].replace('-', '')}", quantity="genome size", estimate=f"published: {lab}",
                         method="as quoted by a referee (S1-07); NOT checked against the papers", library="-", library_note="",
                         value=f"{m.group(1)} Mb", value_lo_Mb=float(m.group(1)), value_hi_Mb=float(m.group(1)),
                         role="context (not checked against the papers)", source_file=src_sp,
                         selector="library == SRR646564: published_and_assembly (text)"))
    df = pd.DataFrame(rows)
    if df.row_id.duplicated().any():
        fail("duplicate row_id in the genome-size table")
    df["value_lo_Mb"] = df.value_lo_Mb.round(2)
    df["value_hi_Mb"] = df.value_hi_Mb.round(2)
    write(df, OUT_GS)


# =====================================================================================================================
# 2. TSA18 forms (ruling 12; review S-053)
# =====================================================================================================================
FORM_A = ["X98577.1", "X95983.2", "AJ319900.1"]
FORM_B = ["HQ318711.1"]
TSAG_RUNS = ["SRR2890401", "SRR2890402"]


def kmer_recount():
    """form-specific canonical 25-mers from the TSA18REC targets of 70 and the read counts of 71; per run: counts of each
    form-specific 25-mer and, for form B, which 25-mers span the diagnostic site D008 (HQ318711 coordinates)"""
    K = REPO / "data/reads_xspecies/tsag/kmer"
    km = pd.read_csv(K / "kmers.tsv.gz", sep="\t", dtype={"target_id": str, "offset0": np.int64, "kmer": str})
    km = km[km.target_id.str.startswith("TSA18REC|")]
    S = {t.split("|", 1)[1]: set(x.kmer) for t, x in km.groupby("target_id")}
    specA = set.intersection(*[S[a] for a in FORM_A]) - set.union(*[S[b] for b in FORM_B])
    specB = set.intersection(*[S[b] for b in FORM_B]) - set.union(*[S[a] for a in FORM_A])
    D = T("r2_tsag_tsa18_diagnostic_sites.tsv")
    pos = D.dropna(subset=["HQ318711_pos"]).set_index("site_id").HQ318711_pos.astype(int)
    if "D008" not in pos.index:
        fail("D008 has no HQ318711 position")
    hq = km[(km.target_id == "TSA18REC|HQ318711.1") & km.kmer.isin(specB)].drop_duplicates("kmer")
    # form-B 25-mers whose only diagnostic site is D008 (1-based HQ318711 positions offset0+1 .. offset0+25)
    cov = {r.kmer: {sid for sid, p_ in pos.items() if r.offset0 + 1 <= p_ <= r.offset0 + 25} for r in hq.itertuples()}
    spans_d8 = {k for k, v in cov.items() if v == {"D008"}}
    want = specA | specB
    out = {}
    for run in TSAG_RUNS:
        c = {}
        with gzip.open(K / f"{run}.counts.gz", "rt") as fh:
            for line in fh:
                k, n = line.split()
                if k in want:
                    c[k] = int(n)
        out[run] = {"A": np.array([c.get(k, 0) for k in sorted(specA)]),
                    "B": np.array([c.get(k, 0) for k in sorted(specB)]),
                    "B_d8": np.array([c.get(k, 0) for k in sorted(specB & spans_d8)]),
                    "B_not_d8": np.array([c.get(k, 0) for k in sorted(specB - spans_d8)])}
    return out, len(specA), len(specB), len(specB & spans_d8)


def tsa18():
    R = T("r2_tsag_tsa18_read_support.tsv")
    src = "results/read_based/r2_tsag_tsa18_read_support.tsv"
    rec = T("r2_tsa18_genbank_records.tsv")
    for a in FORM_A + FORM_B:
        if a not in set(rec.accession):
            fail(f"record {a} missing from r2_tsa18_genbank_records.tsv")
    qc = T("r2_xsp_kmer_qc.tsv").set_index("run")
    D = T("r2_tsag_tsa18_diagnostic_sites.tsv")
    n_snv = int((D.site_type == "SNV").sum())
    kc, nA, nB, nB8 = kmer_recount()
    rows = []
    for run in TSAG_RUNS:
        pooled = one(R[(R.run == run) & (R.evidence == "fragment-sites pooled over SNV sites") & (R.mapq_min == 0)], f"pooled {run}")
        pooled20 = one(R[(R.run == run) & (R.evidence == "fragment-sites pooled over SNV sites") & (R.mapq_min == 20)], f"pooled20 {run}")
        if (pooled.n_formA, pooled.n_formB) != (pooled20.n_formA, pooled20.n_formB):
            fail(f"{run}: MAPQ 0 and 20 pooled counts differ (the evidential table states them as identical)")
        hap = one(R[(R.run == run) & R.evidence.str.startswith("fragment haplotypes") & (R.mapq_min == 0)], f"haplotypes {run}")
        site = R[(R.run == run) & (R.evidence == "fragments at site") & (R.mapq_min == 0)]
        b_d8 = int(site[site.site_id == "D008"].n_formB.sum())
        b_other = int(site[site.site_id != "D008"].n_formB.sum())
        if b_d8 + b_other != int(pooled.n_formB):
            fail(f"{run}: per-site form-B counts do not add up to the pooled count")
        nab = int(pooled.n_formA) + int(pooled.n_formB)
        lib = f"{run} (T. saginata, {qc.loc[run, 'platform'].replace('ILLUMINA ', '')})"
        linked = f"{int(hap.n_formA)} all form A / {int(hap.n_formB)} all form B / {int(hap.n_other_or_conflict)} mixed"
        mdef = (f"fragment-sites: fragments (a read pair counted once) of the baited BAM carrying the form-A or the form-B base at "
                f"each of the {n_snv} diagnostic SNVs between AJ319900.1 (form A) and HQ318711.1 (form B), pooled over the sites; base "
                f"quality >= 20; MAPQ >= 0 (MAPQ >= 20 gives the same counts); duplicates, secondary, supplementary and QC-fail "
                f"records excluded; mates that disagree count as 'other or conflict' ({int(pooled.n_other_or_conflict)} here); "
                f"fraction = form / (form A + form B), exact 95 % interval")
        kdef = ("form-specific 25-mers: canonical 25-mers present in every record of the form and absent from every record of "
                "the other form (form A: X98577.1, X95983.2, AJ319900.1; form B: HQ318711.1); count of each 25-mer in all reads "
                "of the run (jellyfish, both mates); copies per haploid genome = median count / the run's BUSCO single-copy "
                f"25-mer baseline ({int(qc.loc[run, 'baseline_kmer_count'])}) [per-gene null interval]")
        for form, recs, nk in (("A", "AJ319900.1 (genomic); X95983.2, X98577.1 (mRNA)", nA), ("B", "HQ318711.1 (genomic)", nB)):
            n_form = int(pooled[f"n_form{form}"])
            if form == "B":
                lo_, hi_ = float(pooled.formB_ci95_lo), float(pooled.formB_ci95_hi)
            else:
                lo_, hi_ = 1 - float(pooled.formB_ci95_hi), 1 - float(pooled.formB_ci95_lo)
            frac = n_form / nab
            d8txt = (f"{b_d8} at site D008 (intron; form-B base on {b_d8} of {int(site[site.site_id == 'D008'][['n_formA', 'n_formB']].sum().sum())} "
                     f"fragments there: a variant among the form-A copies), {b_other} at the other {n_snv - 1} sites" if form == "B" else "")
            rows.append(dict(species="Taenia saginata", run=run, library=lib, form=f"form {form}", records=recs,
                             method="mapping (baited BAM)", count_definition=mdef, n_supporting=n_form,
                             n_denominator=nab, denominator="fragment-sites with form A or form B",
                             fraction_or_copies=round(frac, 4), interval_95=f"{lo_:.4f}-{hi_:.4f}",
                             detail=d8txt, linked_fragments_ge2_snvs=linked,
                             cell=(f"form {form}: {n_form:,} of {nab:,} fragment-sites ({frac:.3f}; {lo_:.3f}-{hi_:.3f})"
                                   + (f"; {b_other} outside site D008" if form == "B" else "")),
                             key=f"r2read_tsa18_evidence__{run}__form{form}__mapping", source_file=src,
                             selector=f"run == {run}, evidence == 'fragment-sites pooled over SNV sites', mapq_min == 0: n_formA, n_formB, formB_ci95_*"))
            kr = one(R[(R.run == run) & (R.evidence == "kmer") & (R.site_id == f"form {form} specific")], f"kmer {run} {form}")
            v = kc[run][form]
            if not (len(v) == int(kr.n_kmers) == nk and int((v > 0).sum()) == int(kr.n_kmers_with_reads)
                    and float(np.median(v)) == float(kr.median_read_count)):
                fail(f"{run} form {form}: 25-mer recount ({len(v)}, {int((v > 0).sum())} with reads, median {np.median(v)}) "
                     f"differs from r2_tsag_tsa18_read_support.tsv ({kr.n_kmers}, {kr.n_kmers_with_reads}, {kr.median_read_count})")
            base = float(kr.baseline)
            if form == "B":
                v8, vn = kc[run]["B_d8"], kc[run]["B_not_d8"]
                det = (f"{int((v > 0).sum())} of {nk} with >= 1 read; the {nB8} whose only diagnostic site is D008 carry "
                       f"{int(v8.min())}-{int(v8.max())} reads (the D008 variant among the form-A copies); of the other {len(vn)}, "
                       f"{int((vn >= 2).sum())} have >= 2 reads (maximum {int(vn.max())})")
                cellk = (f"form B: median {int(np.median(v))} reads over {nk} form-B-specific 25-mers = "
                         f"{float(kr.copies_per_haploid_genome):.1f} copies; {int((vn >= 2).sum())} of {len(vn)} outside D008 with >= 2 reads")
            else:
                det = f"{int((v > 0).sum())} of {nk} with >= 1 read; {int((v >= base / 2).sum())} at >= half the single-copy count"
                cellk = (f"form A: median {int(np.median(v))} reads over {nk} form-A-specific 25-mers = "
                         f"{float(kr.copies_per_haploid_genome):.1f} copies [{float(kr.copies_interval_lo):.1f}-{float(kr.copies_interval_hi):.1f}]")
            rows.append(dict(species="Taenia saginata", run=run, library=lib, form=f"form {form}", records=recs,
                             method="form-specific 25-mers (mapping-free)", count_definition=kdef,
                             n_supporting=int((v > 0).sum()), n_denominator=nk, denominator="form-specific 25-mers (n_supporting = with >= 1 read)",
                             fraction_or_copies=round(float(kr.copies_per_haploid_genome), 3),
                             interval_95=f"{float(kr.copies_interval_lo):.3f}-{float(kr.copies_interval_hi):.3f}",
                             detail=det, linked_fragments_ge2_snvs="", cell=cellk,
                             key=f"r2read_tsa18_evidence__{run}__form{form}__kmer25", source_file=src + "; recount from data/reads_xspecies/tsag/kmer",
                             selector=f"run == {run}, evidence == kmer, site_id == 'form {form} specific': n_kmers, n_kmers_with_reads, median_read_count, copies_per_haploid_genome, copies_interval_*"))
    write(pd.DataFrame(rows), OUT_TSA)


# =====================================================================================================================
# 3. per-locus read copies per assembled copy: locus span vs CDS union (review S-004 (3): T. multiceps 0.95 vs 0.79)
# =====================================================================================================================
def per_locus_features():
    L = T("r2_xsp_kmer_copy_number_loci.tsv")
    N = T("r2_xsp_named_type_copy_number.tsv")
    F = T("r2_fig_xsp_copy_number.tsv")
    L = L[L.target_class.isin(["OAF_member", "oncA_like"]) & L.named_type.notna() & L.feature.isin(["span", "CDS"])]
    named = N[N.measure.astype(str).str.startswith("sum over assembled loci")]
    rows = []
    for (sp, run, nt), x in L.groupby(["species", "run", "named_type"], sort=True):
        nrow = named[(named.species == sp) & (named.run == run) & (named.named_type == nt)]
        if not len(nrow):
            continue          # not a named type of the named-type table (e.g. unnamed / divergent groups)
        s, c = x[x.feature == "span"], x[x.feature == "CDS"]
        nsum = float(one(nrow, f"named-type sum {sp} {run} {nt}").estimate)
        if abs(nsum - float(s.estimate.sum())) > 1e-3 * max(1.0, nsum):
            fail(f"{sp} {run} {nt}: named-type sum {nsum} is not the sum over the SPAN rows ({s.estimate.sum()})")
        fs = F[(F.species == sp) & (F.run == run) & (F.named_type == nt) & (F.panel == "target")]
        n_fig = fs.groupby("feature").size().to_dict()
        rows.append(dict(species=sp, run=run, named_type=nt, n_assembled_loci=len(s),
                         per_locus_span_min=round(float(s.estimate.min()), 4), per_locus_span_max=round(float(s.estimate.max()), 4),
                         n_loci_with_CDS_row=len(c),
                         per_locus_CDS_min=round(float(c.estimate.min()), 4) if len(c) else np.nan,
                         per_locus_CDS_max=round(float(c.estimate.max()), 4) if len(c) else np.nan,
                         sum_span=round(float(s.estimate.sum()), 3), sum_CDS=round(float(c.estimate.sum()), 3) if len(c) else np.nan,
                         named_type_table_sum=round(nsum, 3),
                         null_lo_independent=round(float(nrow.null_lo.iloc[0]), 3), null_hi_independent=round(float(nrow.null_hi.iloc[0]), 3),
                         null_lo_identical=round(float(nrow.null_lo_if_copies_correlated.iloc[0]), 3),
                         null_hi_identical=round(float(nrow.null_hi_if_copies_correlated.iloc[0]), 3),
                         loci_with_assembly_unique_25mers_span=int((s.n_unique > 0).sum()),
                         median_span_length=int(s.length.median()), median_CDS_length=int(c.length.median()) if len(c) else -1,
                         fig_table_rows=f"span {n_fig.get('span', 0)}, CDS {n_fig.get('CDS', 0)}",
                         canonical_per_locus="span",
                         definition=("read copies per assembled copy of one locus = median over all 25-mers of the feature of (read count / "
                                     "BUSCO baseline) / (count of the 25-mer in the assembly); span = the locus span (CDS + introns / UTR "
                                     "within the locus), the feature of the named-type sum, its nulls and the locus calls (canonical); "
                                     "CDS = the CDS union only (another quantity)")))
    df = pd.DataFrame(rows)
    write(df, OUT_PLF)
    t = df[(df.species == "tmul") & (df.named_type == "18K")]
    if len(t) != 1:
        fail("T. multiceps 18K row missing")
    t = t.iloc[0]
    print(f"95: T. multiceps 18K per locus: span {t.per_locus_span_min:.4f}-{t.per_locus_span_max:.4f} (sum {t.sum_span}), "
          f"CDS {t.per_locus_CDS_min:.4f}-{t.per_locus_CDS_max:.4f} (sum {t.sum_CDS}); loci with assembly-unique 25-mers "
          f"{t.loci_with_assembly_unique_25mers_span} of {t.n_assembled_loci}")


# =====================================================================================================================
# 4. register rows (text-level; byte-stable)
# =====================================================================================================================
MOVED_NOTES = [  # (current name, name under superseded_round1/, what it carried)
    ("depth_headlines.md", "depth_headlines.round1_note_pvalues_removed.md",
     "unit ranges ending at the GA IIx values (4.0-6.5; 3.3-8.0), 'N = 5', integer compatible-N statements"),
    ("variants_family_headlines.md", "variants_family_headlines.round1_note_pvalues_removed.md",
     "'in every isolate', integer copies per diploid (TSOL18 = 16, GA IIx only), a TSO45 isoform label applied outside its GenBank record"),
    ("fig_read_variants_caption.md", "fig_read_variants_caption.round1.md",
     "'not alleles' wording and round-1 counts of the round-1 figure fig_read_variants.png / .pdf"),
]


def register():
    e = [dict(old_file="results/read_based/copy_number_cross_library.tsv",
              old_rows_or_columns="target_id 'UNIT|TSOL18_tandem_unit|...' (name only)",
              superseded_by="results/read_based/copy_number_cross_library.tsv (target_id 'UNIT|TSOL18_unit|pathogen_TSM_contig_01408:1-5363'); r2_tsol18_junction_census.tsv; r2_tsol18_kmer_window_profile.tsv",
              note="identifier renamed at its source (16_cross_library.py; review S-050, 2026-12-13): only the target_id changed, every value is identical; also in af_depth_compatibility.tsv. Read the unit as 'head-to-tail repeated unit (1-5363)'; the GA IIx values there appear only beside r2_gc_diagnostic_summary.tsv")]
    sup = RES / "superseded_round1"
    for cur, moved, what in MOVED_NOTES:
        if (RES / cur).exists():
            fail(f"{cur} is back in results/read_based (it was moved to superseded_round1/{moved}; nothing regenerates it)")
        if not (sup / moved).exists():
            fail(f"superseded_round1/{moved} missing")
        e.append(dict(old_file=f"results/read_based/{cur}",
                      old_rows_or_columns="whole note (round-1 note, not rewritten in round 2)",
                      superseded_by=f"results/read_based/SUMMARY.md and the r2_*_headlines.md notes; the note itself: results/read_based/superseded_round1/{moved}",
                      note=f"moved out of the current folder in the final integration (2026-12-13): it carried {what}; its content is covered by SUMMARY.md (sections 2-9, 11) and the round-2 notes; no script regenerates it (hand-written)"))
    lc.register_superseded(e)


def main():
    genome_size()
    tsa18()
    per_locus_features()
    register()


if __name__ == "__main__":
    main()
