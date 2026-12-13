"""t_copy_number - Copy number of the vaccine-antigen loci by read depth and by k-mers; family dosage and genome size.

Three grids (A-102, S-031):
  A  joint estimates over libraries (locus spanner rows; estimate set, value with its 95% interval, supported copy
     numbers, libraries). The TSOL18 row of read depth with the Y69 read fraction over five libraries is the
     estimate of ruling 10 (4.3, 3.6-5.2); its note states the companion statement (the three Illumina libraries
     alone; without GA IIx) from the supported sets of the same table (S-002).
  B  values per library (locus or set as spanner row, measure as a short row label; the five interpretable
     libraries in the fixed order, GA IIx in its own column; a range column over the four libraries other than GA
     IIx, never ending at GA IIx): read depth, k-mers, GC-adjusted GA IIx value, head-to-tail and unit-to-flank
     junctions (S-031), sequence dosage of the family classes, the share of OAF loci, of large-orthogroup genes and
     of all other genes at 1.5 times single-copy depth or more (S-031), the collapsed share of the assembly.
  C  genome size (ruling 13, S-005): 21-mer spectrum of the complete Peruvian run (model-free and GenomeScope2), the
     depth-implied range, the assembled size.
Kinds of interval are told apart by note letters on the measure labels.
Inputs: copy_number_named_loci, tsol18_kmer_profile, kmer_copy_number_loci_tsol, gc_diagnostic,
tsol18_locus_features, xsp18k_tmul_units, tsol18_junction_census, family_dosage, family_dosage_classes,
fig4b_dosage_ecdf, collapsed_summary, joint_copy_number_supported_sets, kmer_spectrum_summary, genomescope_fits.
No integer copy number; no p-values.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib as T  # noqa: E402

KEY = "t_copy_number"
TID = T.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Copy number of the vaccine-antigen loci of Taenia solium by read depth and by k-mers"
GAIIX = next(a for a in A.FIVE if sem.LIBRARY[a].note.startswith("GC-linked"))
NO_GAIIX = [a for a in A.FIVE if a != GAIIX]
PERU_PE = "SRR646564"
# locus spanner label, depth target_id prefix, k-mer selector of tsol18_kmer_profile or None (k-mer locus table),
# GC-diagnostic window set, joint-estimate target
LOCI = [
    ("tsol18_unit", "UNIT|TSOL18_unit|", ("segment", "unit 1-5363 (whole)"), "unit", "TSOL18_unit_body"),
    ("flank", "UNIT|TSOL18_downstream|", ("segment", "flank 5365-18098 (whole)"), None, "TSOL18_flank_control"),
    ("tsol18_cds", "OAF|tsol_wbps:L050|CDS_union", ("segment", "TSOL18 CDS region 1843-2986"), "CDS",
     "TSOL18_CDS_span"),
    ("tsol16", "CONTIG|pathogen_TSM_contig_02541", ("contig", "pathogen_TSM_contig_02541"), None, "TSOL16_contig"),
    ("tso31", "OAF|tsol_wbps:L012|CDS_union", ("segment", "Tso31 L012 (single-copy control)"), None,
     "Tso31_L012_control"),
    ("tso31like", "OAF|tsol_wbps:L013|CDS_union", ("locus", "LOCUS|tsol_wbps:L013|CDS"), None, None),
]
# joint-estimate variants shown per target, in order (variant string of r2_copy_number_supported_sets, row label)
JOINT_ROWS = {
    "TSOL18_unit_body": [
        ("depth + allele fraction | five libraries", "Read depth and Y69 read fraction, five interpretable libraries"),
        ("depth + allele fraction + HT junctions | five libraries [assumes the compatible arrangement]",
         "Read depth, Y69 read fraction and head-to-tail junctions, five interpretable libraries"),
        ("depth | five libraries", "Read depth, five interpretable libraries"),
        ("depth | four libraries (without GA IIx)", "Read depth, four libraries without GA IIx"),
        ("k-mers | three Illumina libraries", "k-mers, three Illumina libraries"),
        ("k-mers | two Illumina libraries (without GA IIx)", "k-mers, two Illumina libraries without GA IIx")],
    "TSOL18_flank_control": [
        ("depth | five libraries", "Read depth, five interpretable libraries"),
        ("k-mers | three Illumina libraries", "k-mers, three Illumina libraries")],
    "TSOL18_CDS_span": [
        ("depth + allele fraction | five libraries", "Read depth and Y69 read fraction, five interpretable libraries"),
        ("depth | five libraries", "Read depth, five interpretable libraries"),
        ("k-mers | three Illumina libraries", "k-mers, three Illumina libraries")],
    "TSOL16_contig": [
        ("depth + allele fraction | five libraries",
         "Read depth and TSOL16B-type read fraction, five interpretable libraries"),
        ("depth | five libraries", "Read depth, five interpretable libraries"),
        ("k-mers | three Illumina libraries", "k-mers, three Illumina libraries"),
        ("k-mers | two Illumina libraries (without GA IIx)", "k-mers, two Illumina libraries without GA IIx")],
    "Tso31_L012_control": [
        ("depth | five libraries", "Read depth, five interpretable libraries"),
        ("k-mers | three Illumina libraries", "k-mers, three Illumina libraries")],
}
RULED = ("TSOL18_unit_body", "depth + allele fraction | five libraries")
DEPTH_METHOD = "depth (GC-corrected, all alignments)"     # methods of copy_number_inputs_r2 (as Fig 4A)
KMER_METHOD = "k-mer (mapping-free)"
PRIMARY_TAU = "empirical excess (primary)"
DOSAGE = [("all_OAF_88", "oaf_only", "OAF loci"), ("oncA_like_38", "onca", "oncA-like loci"),
          ("loci_in_OAF_oncA_mixed_genes", "mixed", "loci inside the mixed gene models")]
GENE_CLASSES = [("all_OAF_88", "OAF loci"),
                ("genes_in_orthogroups_ge10_tsol_nonfamily", "genes of large orthogroups"),
                ("all_WBPS_genes_nonfamily", "all other genes")]


def _set_text(s: str) -> str:
    """'{4, 5}' -> '4–5'; '{5-7}' -> '5–7'; '{4}' -> '4' (supported copy numbers, never one integer as an estimate)"""
    nums = [int(x) for x in re.findall(r"\d+", str(s))]
    if not nums:
        raise ValueError(f"supported set {s!r}")
    if "-" in str(s) or len(nums) > 1:
        lo, hi = min(nums), max(nums)
        if "," in str(s) and hi - lo + 1 != len(nums):
            return ", ".join(str(n) for n in nums)
        return f"{lo}{A.EN}{hi}" if hi > lo else str(lo)
    return str(nums[0])


def _ci2(v, lo, hi, dec=2) -> str:
    """value on the first line, its interval on the second (decimal-aligned in the DOCX)"""
    return f"{A.num(v, dec)}\n({A.num(lo, dec)}{A.EN}{A.num(hi, dec)})"


def _rng(vals: dict, dec: int, unit: str = "") -> str:
    v = [vals[a] for a in NO_GAIIX if a in vals and not A.missing(vals[a])]
    if len(v) != len(NO_GAIIX):
        return NS
    return f"{A.num(min(v), dec)}{A.EN}{A.num(max(v), dec)}{unit}"


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    cn = figio.load("copy_number_named_loci")
    km = figio.load("tsol18_kmer_profile")
    kml = figio.load("kmer_copy_number_loci_tsol")
    gc = figio.load("gc_diagnostic")
    feat = figio.load("tsol18_locus_features")
    tu = figio.load("xsp18k_tmul_units")
    junc = figio.load("tsol18_junction_census")
    coll = figio.load("collapsed_summary").set_index("sample_id")
    dos = figio.load("family_dosage")
    cls = figio.load("family_dosage_classes")
    ecdf = figio.load("fig4b_dosage_ecdf")
    joint = figio.load("joint_copy_number_supported_sets")
    ci = figio.load("copy_number_inputs_r2")
    spec = figio.load("kmer_spectrum_summary").set_index("library")
    gs = figio.load("genomescope_fits")

    unit = feat[feat.feature_type == "unit"].iloc[0]
    period_tsol = int(unit.end) - int(unit.start1) + 1
    comp = tu[tu.complete.astype(str) == "yes"].period_to_left_neighbour.dropna()
    period_tmul = int(comp.mode().iloc[0])
    jp0 = joint[(joint.tau_mode == PRIMARY_TAU) & (joint.target == "TSOL18_unit_body")]
    mb = re.search(r"unit body (\S+?):(\d+)-(\d+)", str(jp0.iloc[0].target_label))
    if not mb:
        raise ValueError("joint estimate of the TSOL18 unit does not name the unit body")
    body_lo, body_hi = int(mb.group(2)), int(mb.group(3))
    # display names (no locus identifiers in printed cells; the ids stay in the TSV / XLSX key column 'target')
    labels_locus = {
        "tsol18_unit": f"TSOL18 unit body (positions {A.num(body_lo)}{A.EN}{A.num(body_hi)}; target of the joint "
                       "estimate)",
        "tsol18_whole": f"Whole TSOL18 unit ({A.num(period_tsol)} bp; {A.num(period_tmul)} bp in Taenia multiceps)",
        "flank": "Flank of the TSOL18 unit",
        "tsol18_cds": "TSOL18 coding sequence",
        "tsol16": "TSOL16 contig (contig_02541)",
        "tso31": "Tso31, single-copy control",
        "tso31like": "Tso31-like locus",
    }
    # key column of part B (TSV / XLSX only; the copy-number figure matches its rows by these keys)
    target_key = {"tsol18_unit": f"TSOL18 unit body ({body_lo}-{body_hi})", "tsol18_whole":
                  f"Whole TSOL18 unit (1-{period_tsol})", "flank": "Flank of the TSOL18 unit",
                  "tsol18_cds": "TSOL18 coding sequence (L050)", "tsol16": "TSOL16 contig (contig_02541)",
                  "tso31": "Tso31 (L012)", "tso31like": "Tso31-like locus (L013)"}

    # ------------------------------------------------------------------ A joint estimates
    jp = joint[joint.tau_mode == PRIMARY_TAU]
    rows_a = []
    sets = {}
    for key, _tid, _k, _g, tgt in LOCI:
        if tgt is None:
            continue
        for variant, lab in JOINT_ROWS[tgt]:
            r = jp[(jp.target == tgt) & (jp.variant == variant)]
            if len(r) != 1:
                raise ValueError(f"joint estimate {tgt} / {variant}: {len(r)} rows")
            r = r.iloc[0]
            sets[(tgt, variant)] = _set_text(r.supported_set_within_1p92)
            est = f"{A.num(r.continuous_N_ml, 1)} ({A.num(r.continuous_N_lo95, 1)}{A.EN}{A.num(r.continuous_N_hi95, 1)})"
            if (tgt, variant) == RULED:
                est = T.Mark(est, "ruled")
            if "HT junctions" in variant:
                lab = T.Mark(lab, "arrangement")
            rows_a.append(dict(target=tgt, locus=labels_locus[key], estimate=lab, value=est,
                               supported=sets[(tgt, variant)], n=int(r.n_libraries)))
    df_a = A.frame(rows_a, ["target", "locus", "estimate", "value", "supported", "n"])
    m = re.search(r"unit body (\S+?):(\d+)-(\d+)", str(jp[jp.target == "TSOL18_unit_body"].iloc[0].target_label))
    if not m:
        raise ValueError("joint estimate of the TSOL18 unit does not name the unit body")
    body = f"{A.contig(m.group(1))}:{A.num(int(m.group(2)))}{A.EN}{A.num(int(m.group(3)))}"
    # HANDOVER: ruled joint estimate "4.3 (3.6-5.2)" read from r2_copy_number_supported_sets.tsv (variant
    # 'depth + allele fraction | five libraries', primary tau); canonical key expected in FIGURE_INPUTS_HANDOVER.md
    k3 = sets[("TSOL18_unit_body", "k-mers | three Illumina libraries")]
    k2 = sets[("TSOL18_unit_body", "k-mers | two Illumina libraries (without GA IIx)")]

    # ------------------------------------------------------------------ B per library
    rows_b = []
    gca = gc[gc.row_type == "gc_adjusted_estimate"]
    for key, tid, ksel, gcset, _tgt in LOCI:
        if key == "tsol18_unit":
            # the unit body (target of the joint estimate and of the 25-mer values): the read team's table
            for meas, mname, nk, libs in (("Read depth", DEPTH_METHOD, "depth_body", A.FIVE),
                                          ("k-mers", KMER_METHOD, "kmer_body", A.THREE)):
                row = dict(group=target_key[key], locus_set=labels_locus[key], measure=T.Mark(meas, nk))
                vv = {}
                for a in A.FIVE:
                    x = ci[(ci.target == "TSOL18_unit_body") & (ci.method == mname) & (ci.library == a)]
                    if a not in libs:
                        row[a] = NA
                        continue
                    if len(x) != 1:
                        raise ValueError(f"copy_number_inputs_r2 TSOL18_unit_body {mname} {a}: {len(x)} rows")
                    vv[a] = float(x.iloc[0].ratio)
                    row[a] = A.Fx(vv[a], 2)
                row["range"] = _rng(vv, 2) if meas == "Read depth" else NA
                rows_b.append(row)
            key = "tsol18_whole"
        r = cn[cn.target_id.str.startswith(tid)]
        if len(r) != 1:
            raise ValueError(f"{tid}: {len(r)} rows in copy_number_named_loci")
        r = r.iloc[0]
        vals = {a: r[f"ratio_{a}"] for a in A.FIVE}
        d = dict(group=target_key[key], locus_set=labels_locus[key], measure=T.Mark("Read depth", "depth"))
        for a in A.FIVE:
            d[a] = _ci2(r[f"ratio_{a}"], r[f"ci_lo_{a}"], r[f"ci_hi_{a}"])
            if key == "tso31like" and sem.LIBRARY[a].genotype == "peru_1":
                d[a] = T.Mark(d[a], "deleted")
        d["range"] = _rng(vals, 2)
        rows_b.append(d)
        k = dict(group=target_key[key], locus_set=labels_locus[key], measure=T.Mark("k-mers", "kmer"))
        kv = {}
        for a in A.FIVE:
            if a not in A.THREE:
                k[a] = NA                       # 454 reads: no usable k-mer counts (note 'kmer')
                continue
            if ksel[0] == "locus":
                mm = kml[(kml.run == a) & (kml.target_id == ksel[1])]
                if len(mm) != 1:
                    raise ValueError(f"k-mers {ksel[1]} / {a}: {len(mm)} rows")
                mm = mm.iloc[0]
                if str(mm.run_usable) != "True":
                    k[a] = T.Mark(NS, "kmer_unusable")
                    continue
                kv[a] = mm.estimate
                k[a] = _ci2(mm.estimate, mm.iqr_lo, mm.iqr_hi)
                continue
            wt, sel = ksel
            mm = km[(km.library == a) & (km.window_type == wt) &
                    ((km.segment == sel) if wt == "segment" else (km.contig == sel))]
            if len(mm) != 1 or str(mm.iloc[0].kmer_usable) != "yes" or A.missing(mm.iloc[0].copies):
                raise ValueError(f"k-mers {sel} / {a}: no usable row")
            mm = mm.iloc[0]
            kv[a] = mm.copies
            k[a] = _ci2(mm.copies, mm.copies_iqr_lo, mm.copies_iqr_hi)
        k["range"] = NA
        rows_b.append(k)
        if gcset:
            g = gca[gca.window_set.str.contains(gcset)]
            if len(g) != 1:
                raise ValueError(f"GC-adjusted GA IIx value for {gcset}: {len(g)} rows")
            g = g.iloc[0]
            row = dict(group=target_key[key], locus_set=labels_locus[key], measure=T.Mark("Read depth, GC-adjusted", "gc"))
            for a in A.FIVE:
                row[a] = _ci2(g.gc_adjusted_ratio, g.gc_adjusted_lo, g.gc_adjusted_hi) if a == GAIIX else NA
            row["range"] = NA
            rows_b.append(row)
        if key == "tsol18_whole":
            for jcls, lab in (("HT", "Head-to-tail junction"), ("EF", "Unit-to-flank junction")):
                row = dict(group=f"JUNCTION|{jcls}", locus_set="Junctions of the TSOL18 unit", measure=T.Mark(lab, "junction"))
                jv = {}
                for a in A.FIVE:
                    jj = junc[(junc.junction_class == jcls) & (junc.junction_id == jcls) & (junc.library == a) &
                              (junc.evidence_type == "split_reads")]
                    if len(jj) != 1:
                        raise ValueError(f"junction {jcls} / {a}: {len(jj)} rows")
                    jj = jj.iloc[0]
                    jv[a] = jj.copies
                    row[a] = _ci2(jj.copies, jj.copies_lo95, jj.copies_hi95)
                row["range"] = _rng(jv, 2)
                rows_b.append(row)
    # sequence dosage of the family classes
    nset = ecdf.groupby("set_key").size()
    fam_group = "OAF and oncA-like loci"
    for grp, skey, lab in DOSAGE:
        sub = dos[(dos.group == grp) & (dos.repeat_set == "all loci")]
        if sub.empty:
            raise figio.PendingInput("family_dosage", f"group {grp} (repeat set 'all loci') not found")
        n = int(sub.n_assembled_loci.iloc[0])
        if n != int(nset.get(skey, -1)):
            raise AssertionError(f"family_dosage {grp}: {n} loci vs {int(nset.get(skey, -1))} in fig4b_dosage_ecdf")
        row = dict(group=f"DOSAGE|{grp}", locus_set=fam_group, measure=T.Mark(f"Sequence dosage, {lab} ({A.num(n)})", "dosage"))
        vv = {}
        for a in A.FIVE:
            s_ = sub[sub.sample_id == a]
            if len(s_) != 1:
                raise ValueError(f"family_dosage {grp} / {a}: {len(s_)} rows")
            s_ = s_.iloc[0]
            vv[a] = s_.dosage_ratio_calibrated
            row[a] = _ci2(s_.dosage_ratio_calibrated, s_.dosage_ci_low, s_.dosage_ci_high)
        row["range"] = _rng(vv, 2)
        rows_b.append(row)
    pr = cls[cls.measure == "proportion_ge1.5x"].set_index(["class_name", "library_or_set"])
    for cname, lab in GENE_CLASSES:
        n = int(pr.loc[(cname, A.FIVE[0]), "n"])
        row = dict(group=f"SHARE|{cname}", locus_set="Share at 1.5 times single-copy depth or more",
                   measure=T.Mark(f"{lab[0].upper()}{lab[1:]} ({A.num(n)})", "share"))
        vv = {a: 100 * pr.loc[(cname, a), "value"] for a in A.FIVE}
        for a in A.FIVE:
            row[a] = A.Fx(vv[a], 1)
        row["range"] = _rng(vv, 1)
        rows_b.append(row)
    fr = {a: 100 * coll.loc[a, "frac_assembly_ge1.5"] for a in A.FIVE}
    row = dict(group="SHARE|assembly", locus_set="Share at 1.5 times single-copy depth or more",
               measure=T.Mark("Assembly", "assembly_share"))
    row.update({a: A.Fx(v, 1) for a, v in fr.items()})
    row["range"] = _rng(fr, 1)
    rows_b.append(row)
    cols_b = ["group", "locus_set", "measure"] + A.FIVE + ["range"]
    df_b = A.frame(rows_b, cols_b)

    # ------------------------------------------------------------------ C genome size
    pe = spec.loc[PERU_PE]
    g_lo, g_hi = sorted([float(pe.genome_size_excl_ctl_Mb_lambda_mode), float(pe.genome_size_excl_ctl_Mb_lambda_busco25)])
    gsp = gs[(gs.library == PERU_PE) & (gs.status == "model fitted")]
    if gsp.empty:
        raise ValueError("no GenomeScope2 fit of the complete Peruvian run")
    gs_lo, gs_hi = float(gsp.haploid_length_Mb_min.min()), float(gsp.haploid_length_Mb_max.max())
    het_lo, het_hi = float(gsp.heterozygosity_min.dropna().min()), float(gsp.heterozygosity_max.dropna().max())
    mbv = {a: coll.loc[a, "read_implied_nuclear_Mb_gc"] for a in A.FIVE}
    asm = coll.loc[A.FIVE[0], "assembly_Mb_WBPS"]
    pe_lab = A.library_label(PERU_PE)
    # HANDOVER: genome size 245-253 Mb (lambda = mode and BUSCO 25-mer value of r2_kmer_spectrum_summary.tsv),
    # GenomeScope2 247-249 Mb (r2_genomescope_fits.tsv), 190-236 Mb (collapsed_summary); canonical keys expected
    rows_c = [
        dict(estimate=T.Mark("21-mer spectrum, model-free", "spectrum"), material=f"{pe_lab}, complete run",
             size=f"{A.num(g_lo, 0)}{A.EN}{A.num(g_hi, 0)}"),
        dict(estimate=T.Mark("21-mer spectrum, GenomeScope2", "genomescope"), material=f"{pe_lab}, complete run",
             size=f"{A.num(gs_lo, 0)}{A.EN}{A.num(gs_hi, 0)}"),
        dict(estimate=T.Mark("Read depth, mapping-based", "depth_size"),
             material="four interpretable libraries other than GA IIx",
             size=f"{A.num(min(mbv[a] for a in NO_GAIIX), 0)}{A.EN}{A.num(max(mbv[a] for a in NO_GAIIX), 0)}"),
        dict(estimate="Read depth, mapping-based", material=A.library_label(GAIIX), size=A.num(mbv[GAIIX], 0)),
        dict(estimate="Assembled", material=sem.ASSEMBLY["tsol_wbps"].label, size=A.Fx(asm, 1)),
    ]
    df_c = A.frame(rows_c, ["estimate", "material", "size"])

    lib_labels = {a: f"{sem.LIBRARY[a].genotype_label}\n{A.library_label(a).split(', ', 1)[1]}" for a in A.FIVE}
    parts = []
    for df, kw in ((df_a, dict(title="A. Joint estimates over libraries", group_column="locus", hidden_columns=("target",),
                               column_labels={"target": "Target (key)", "locus": "Locus", "estimate": "Estimate and library set",
                                              "value": "Copies per haploid genome (95% interval)",
                                              "supported": "Supported copy numbers", "n": "Libraries (n)"},
                               align={"supported": "center"})),
                   (df_b, dict(title="B. Values per library: copies per haploid genome, sequence dosage and shares",
                               group_column="locus_set", hidden_columns=("group",),
                               column_labels={"group": "Target (key)", "locus_set": "Locus or set", "measure": "Measure", **lib_labels,
                                              "range": "Range, four libraries other than GA IIx"})),
                   (df_c, dict(title="C. Genome size",
                               column_labels={"estimate": "Estimate", "material": "Library or assembly",
                                              "size": "Size (Mb)"}))):
        d, s = A.finalize(df)
        parts.append(T.Part(df=d, cell_states=s, number_formats=A.numeric_formats(d), **kw))

    notes = (
        T.Note("The estimate stated in the text: 4–5 complete units per haploid genome; 4 and 5 are not "
               "distinguished. It is always stated together with the k-mer estimates of the three Illumina "
               f"libraries taken alone ({k3}; {k2} without the GC-biased GA IIx library). It refers to the unit body "
               f"({body}), as do all estimates of the TSOL18 unit in part A.", key="ruled"),
        T.Note("Assumes the arrangement compatible with the junction counts: two inverted arms of head-to-tail units "
               "with a flank at each outer end; arm sizes and order are not resolved.", key="arrangement"),
        T.Note("Joint estimate: maximum-likelihood copies per haploid genome over the libraries of the set with a "
               "per-library excess term, and its 95% likelihood interval; supported copy numbers: integers within "
               "1.92 log-likelihood units of the maximum. No integer is derived as the copy number.", header="value",
               part="A"),
        T.Note("Read depth of the locus relative to the single-copy depth of the same library, GC-corrected; "
               "second line: 95% interval of the single-library technical model.", key="depth"),
        T.Note("Read depth of the unit body relative to single-copy depth of the same library, GC-corrected (the "
               "values the joint estimate of part A is fitted to); its interval is that of the joint estimate.",
               key="depth_body"),
        T.Note("Median count of the 25-mers of the unit body unique in the assembly divided by the single-copy "
               "baseline of the same library.", key="kmer_body"),
        T.Note("Median count of the k-mers unique in the assembly divided by the single-copy k-mer baseline; second "
               "line: inter-quartile range of the k-mer counts. The 454 libraries give no usable k-mer counts "
               "(homopolymer errors, low depth).", key="kmer"),
        T.Note("Deleted in Peruvian genotype 1 (homozygous deletion, shown by read depth and by k-mers); the "
               "read-depth target extends beyond the deleted sequence, so its depth is not zero.", key="deleted"),
        T.Note("The locus k-mer counts of the GA IIx library are not used (GC-linked bias of that library at "
               "collapsed loci).", key="kmer_unusable"),
        T.Note("Mexican genotype A, GA IIx: GC-linked excess at the TSOL18 locus; value after GC adjustment with its "
               "95% interval. GA IIx values are shown only as that library; no range ends at them.", key="gc"),
        T.Note("Split reads across the junction relative to the single-copy junction expectation of the same "
               "library; second line: 95% interval with over-dispersion. Under the compatible arrangement the "
               "number of head-to-tail junctions equals the number of complete units.", key="junction"),
        T.Note("Summed read depth of the coding sequence of all assembled loci of a class relative to the assembled "
               "sequence (n loci in brackets); second line: 95% interval. A lower bound for diverged copies; the "
               "loci inside the mixed gene models are also counted in the two other rows.", key="dosage"),
        T.Note("Per cent of loci or genes (n in brackets) at 1.5 times single-copy depth or more; genes of large "
               "orthogroups (at least ten T. solium genes) and all other genes exclude the family genes.",
               key="share"),
        T.Note("Per cent of the assembly in 1-kb windows at 1.5 times single-copy depth or more (collapsed "
               "sequence).", key="assembly_share"),
        T.Note("k-mer mass above the error trough divided by the single-copy peak, with the peak taken as the mode "
               "and as the single-copy 25-mer value; the spectra of the GA IIx library (GC-biased) and of the "
               "mate-pair subsample give no usable estimate.", key="spectrum"),
        T.Note(f"Haploid length of the fits with one and two sets of chromosomes; heterozygosity "
               f"{A.num(het_lo, 2)}{A.EN}{A.num(het_hi, 2)}% (the fit gives per cent).", key="genomescope"),
        T.Note("Bases mapped divided by single-copy depth, GC-corrected; counts only sequence present in the "
               "assembly.", key="depth_size"),
    )
    gen = ("No size is given as the true genome size: the estimates of part C are reported side by side. The "
           "Peruvian genotype 2 library and the Zambian genomic run are not usable for depth and are not shown.")
    T.write_table(TID, parts=parts, title=TITLE, footnotes=(gen,), notes=notes,
                  abbreviations="GA IIx, Illumina Genome Analyzer IIx; OAF, FnIII-like oncosphere-antigen family")


if __name__ == "__main__":
    figio.main_guard(main, TID)
