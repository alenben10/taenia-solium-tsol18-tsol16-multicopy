#!/usr/bin/env python
"""90: round-2 key numbers of the read-based module (workflow/12_reads), read by script from the result TABLES.

Every value below is read from a TSV in results/read_based/ (or, for housekeeping, a manifest / verification record);
nothing is typed in and nothing is read from a note (*.md).  Values that only exist in a note are listed in the
lead's report as "not derivable from a table" and are left out here.  A few values are DERIVED by this script from
table values (a sum, a ratio, a min-max over libraries); their `status` column says so ("ok; derived ...").

Columns of the output:
  name        r2read_* key (stable, self-explanatory)
  value       rounded as in the notes ('lo-hi' for ranges, '{4, 5}' for sets, 'x [lo-hi]' for an estimate with interval)
  value_raw   the unrounded value(s) as stored in the table (';'-separated), where a rounding applies
  definition  plain-language definition (wording rules of reviews/round2/triage/orchestrator_rulings.md)
  source_file table the value comes from (repository-relative)
  selector    how to find the value by hand (column + row filter)
  libraries_or_species  libraries / species the value refers to
  status      ok | range | set | text  (+ '; derived by 90 from table values' when computed here)
  supersedes  round-1 key (committed key table of db8a989) that this key replaces (if any)

Consistency checks (assert; exit status 1 on failure, nothing written): every selected row exists exactly once;
pooled counts equal the sum of their parts; sets/ranges are internally ordered; no p/q/z wording in definitions.

Also writes results/read_based/r2_old_vs_new_headline_numbers.tsv: every readcn_* / read_* key of the ROUND-1 key
table (frozen copy of the committed results/integrated/key_numbers.tsv of db8a989:
results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv, checked against its .sha256; module 12 no longer
reads module 11's live output - final integration 2026-12-13) with its old value, whether its SOURCE rows still exist, the new
r2read_ key and value (or "unchanged: not recomputed this round" / "withdrawn: <reason>"), and a one-line reason.

Inputs : results/read_based/r2_*.tsv (incl. r2_variant_count_definition / _reconciliation.tsv of 93,
         r2_positive_control_verdict.tsv of 94 and the evidential tables of 95: run 93, 94 and 95 before 90), family_dosage.tsv, collapsed_summary.tsv, copy_number_cross_library.tsv,
         af_depth_compatibility.tsv, gene_ratio_context.tsv, gene_ratio_by_family_size.tsv, variants_family_loci.tsv,
         manifests/reads_xspecies_runs.tsv, data/reads/sra/SRR646564/SRR646564.r2.verified,
         results/read_based/superseded_round1/key_numbers.round1_db8a989.tsv (+ .sha256; read only)
Outputs: results/read_based/r2_key_numbers.tsv, results/read_based/r2_old_vs_new_headline_numbers.tsv
Command (repo root): nice -n 10 python workflow/12_reads/90_r2_key_numbers.py
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "results" / "read_based"
OUT = RES / "r2_key_numbers.tsv"
OUT_OLDNEW = RES / "r2_old_vs_new_headline_numbers.tsv"
# round-1 key table: frozen copy of `git show db8a989:results/integrated/key_numbers.tsv` (no feedback edge 11 -> 12)
KEYFILE = RES / "superseded_round1" / "key_numbers.round1_db8a989.tsv"
KEYFILE_SHA256 = RES / "superseded_round1" / "key_numbers.round1_db8a989.tsv.sha256"

LIB5 = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708"]
ILL3 = ["SRR524725", "SRR646564", "SRR650708"]
LIB9 = LIB5 + ["SRR644531", "SRR14668031", "SRR14668032", "SRR14668033"]
LAB = {"SRR524725": "SRR524725 (Mexico genotype A, GA IIx; GC-linked excess, values of this library only)",
       "SRR522869": "SRR522869 (Mexico reference genotype, 454 Ti)",
       "SRR522868": "SRR522868 (Mexico pool of >= 2 genotypes, 454 GS20)",
       "SRR646564": "SRR646564 (Peru genotype 1, HiSeq PE)",
       "SRR650708": "SRR650708 (Peru genotype 1, HiSeq mate-pair)",
       "SRR644531": "SRR644531 (Peru genotype 2, 454; not interpretable for copy number)",
       "SRR14668031": "SRR14668031 (Zambia proglottid DNA, MiSeq; not interpretable for copy number)",
       "SRR14668032": "SRR14668032 (Zambia eggs 1, RNA-seq, mostly genomic DNA)",
       "SRR14668033": "SRR14668033 (Zambia eggs 2, RNA-seq, mostly genomic DNA)"}
FIVE = "five interpretable libraries (SRR524725, SRR522869, SRR522868, SRR646564, SRR650708)"
ILLS = "three Illumina libraries (SRR524725, SRR646564, SRR650708)"
FORBIDDEN = [r"\bp[- ]?value", r"\bq[- ]?value", r"\bz[- ]?score", r"tandem array of", r"N = 5\b", r"gene number",
             r"every isolate", r"not alleles", r"not an allele", r"one TSOL18-type gene", r"\bFisher\b",
             r"single-copy TSOL1[68]", r"TSOL1[68] (is |as )?single-copy", r"Taeniidae-(restricted|specific)",
             r"taeniid-specific", r"only expansion", r"zero false positives", r"pre-specified"]
# retired wording that must not appear in any key VALUE either (COMMON_RULES of the final integration)
RETIRED_IN_VALUES = [r"tandem array of", r"array of five", r"in every isolate", r"not alleles", r"not an allele",
                     r"copies, not alleles", r"Taeniidae-(restricted|specific)", r"taeniid-specific", r"only expansion",
                     r"zero false positives", r"pre-specified", r"\bbest N\b"]

ROWS: list[dict] = []
SEEN: set[str] = set()
ERRORS: list[str] = []
_cache: dict = {}


def fail(msg):
    ERRORS.append(msg)
    raise SystemExit(f"90_r2_key_numbers: {msg}")


def T(name, base=RES):
    p = (base / name) if not isinstance(name, Path) else name
    if p not in _cache:
        if not p.exists():
            fail(f"missing table {p}")
        with open(p) as fh:
            first = fh.readline()
        skip = 1 if first.startswith("#") else 0
        _cache[p] = pd.read_csv(p, sep="\t", skiprows=skip, low_memory=False)
    return _cache[p]


def one(df, what):
    if len(df) != 1:
        fail(f"expected exactly one row for {what}, found {len(df)}")
    return df.iloc[0]


def rel(p):
    return str(Path(p).relative_to(REPO)) if Path(p).is_absolute() else f"results/read_based/{p}"


def f(x, d):
    x = float(x)
    if math.isnan(x):
        return "NA"
    return f"{x:.{d}f}"


def sgn(x, d):
    return ("+" if float(x) >= 0 else "") + f(x, d)


def ci(x, lo, hi, d=2, di=1):
    return f"{f(x, d)} [{f(lo, di)}-{f(hi, di)}]"


def rr(lo, hi, d):
    a, b = f(lo, d), f(hi, d)
    if a.startswith("-") and set(a[1:]) <= set("0."):
        a = a[1:]
    if a.startswith("-") or b.startswith("-"):
        return f"{a} to {b}"
    return f"{a}-{b}"


def clean(v):
    """Summary-table values stored as text ('64.91000'): drop trailing zeros of plain numbers, keep text as is."""
    s_ = str(v)
    if re.fullmatch(r"-?\d+\.\d+", s_):
        s_ = s_.rstrip("0").rstrip(".")
    return s_


def raw(*xs):
    return ";".join(repr(float(x)) if isinstance(x, (int, float)) and not isinstance(x, bool) else str(x) for x in xs)


def slug(s):
    s = re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")
    return s


def K(name, value, definition, src, selector, libs="", status="ok", supersedes="", value_raw=""):
    if not name.startswith("r2read_"):
        fail(f"bad key name {name}")
    if name in SEEN:
        fail(f"duplicate key {name}")
    for pat in FORBIDDEN:
        if re.search(pat, definition, flags=re.I):
            fail(f"forbidden wording '{pat}' in definition of {name}")
    if re.search(r"TSOL16", definition) and re.search(r"\btandem", definition, flags=re.I):
        fail(f"'tandem' used with TSOL16 in {name}")
    if value is None or (isinstance(value, float) and math.isnan(value)):
        fail(f"empty value for {name}")
    for pat in RETIRED_IN_VALUES:
        if re.search(pat, str(value), flags=re.I):
            fail(f"retired wording '{pat}' in the value of {name}")
    SEEN.add(name)
    ROWS.append(dict(name=name, value=str(value), value_raw=str(value_raw), definition=definition,
                     source_file=rel(src) if isinstance(src, Path) else (src if src.startswith(("results/", "manifests/", "data/")) else rel(src)),
                     selector=selector, libraries_or_species=libs, status=status, supersedes=supersedes))


DER = "; derived by 90 from table values"


# =====================================================================================================================
# A. TSOL18 locus: census, k-mers, models
# =====================================================================================================================
def section_A():
    src = "r2_fig_tsol18_locus_features.tsv"
    ft = T(src)
    u = one(ft[ft.feature_type == "unit"], "unit feature")
    K("r2read_tsol18_unit_length_bp", f"{int(u.end) - int(u.start1) + 1:,}",
      "length of the read-defined TSOL18 unit (contig_01408:1-5363; copies joined head to tail)", src,
      "feature_type == 'unit': end - start1 + 1", "T. solium WBPS19 contig_01408", "ok" + DER, value_raw=f"{u.start1}-{u.end}")
    ns = ft[ft.feature_type == "N_in_assembly"].start1.astype(int).tolist()
    K("r2read_tsol18_contig01408_N_positions", ", ".join(f"{x:,}" for x in ns),
      "N positions in the assembled contig_01408 (mosaic consensus: where copies diverge, plus one in the flank)", src,
      "feature_type == 'N_in_assembly': start1", "T. solium WBPS19 contig_01408", "set", value_raw=";".join(map(str, ns)))

    src = "r2_tsol18_junction_census.tsv"
    c = T(src)
    sr = c[c.evidence_type == "split_reads"]
    for lib in LIB5 + ["SRR644531", "SRR14668031"]:
        r = one(sr[(sr.junction_id == "HT") & (sr.library == lib)], f"HT {lib}")
        K(f"r2read_tsol18_sc_expect_mean__{lib}", f(r.sc_expect_mean, 1),
          "single-copy expectation of a junction (mean split-read templates at 2,998 adjacencies inside single-copy BUSCO genes)",
          src, f"evidence_type == split_reads, junction_id == HT, library == {lib}: sc_expect_mean", LAB[lib], value_raw=raw(r.sc_expect_mean))
        K(f"r2read_tsol18_sc_expect_varmean__{lib}", f(r.sc_dispersion, 2),
          "variance / mean of the single-copy junction expectation (over-dispersion of split-read counts)", src,
          f"evidence_type == split_reads, junction_id == HT, library == {lib}: sc_dispersion", LAB[lib], value_raw=raw(r.sc_dispersion))
    JX = [("HT", "HT", "head-to-tail junction unit end 5363 -> unit start 1"),
          ("EF", "EF", "unit end 5363 -> flank 5365 (read through the contig N at 5364)"),
          ("INV_4610", "INV_4610", "inverted junction of the partial unit end starting at 4611 with flank piece 10750 (13-nt insert)"),
          ("INV_5061", "INV_5061", "inverted junction of the partial unit end starting at 5062 with flank piece 9205 (26-nt insert)"),
          ("SPACER_9235", "SPACER_9235", "spacer junction flank 9235 -> unassembled spacer sequence"),
          ("SPACER_10859", "SPACER_10859", "spacer junction flank 10859 -> unassembled spacer sequence"),
          ("END_05397", "END_05397", "flank end 18,098 -> start of contig_05397"),
          ("END_05389", "END_05389", "flank end 18,098 -> end of contig_05389 (reverse)"),
          ("OTHER_at_contig_01408:1L", "unitstart_from_nonunit", "reads entering the unit start (position 1) from non-unit sequence"),
          ("CTRL_unit_2500", "ctrl_unit2500", "control point inside the unit (position 2,500)"),
          ("CTRL_unit_4800", "ctrl_unit4800", "control point inside the unit (position 4,800)"),
          ("CTRL_unit_5200", "ctrl_unit5200", "control point inside the unit (position 5,200)"),
          ("CTRL_flank_12000", "ctrl_flank12000", "control point in the flank (position 12,000)"),
          ("CTRL_flank_15000", "ctrl_flank15000", "control point in the flank (position 15,000)"),
          ("CTRL_Tso31_L012_16000", "ctrl_tso31_L012", "single-copy control point in Tso31 L012 (contig_00794:16,000)")]
    for jid, s, desc in JX:
        for lib in LIB5:
            r = one(sr[(sr.junction_id == jid) & (sr.library == lib)], f"{jid} {lib}")
            K(f"r2read_tsol18_split_{s}_reads__{lib}", int(r.n),
              f"TSOL18 split-read census, {desc}: non-duplicate templates (anchor >= 15 nt Illumina / >= 25 nt 454)",
              src, f"evidence_type == split_reads, junction_id == {jid}, library == {lib}: n", LAB[lib])
            K(f"r2read_tsol18_split_{s}_copies__{lib}", ci(r.copies, r.copies_lo95, r.copies_hi95),
              f"TSOL18 split-read census, {desc}: copies per haploid genome = templates / single-copy expectation, "
              "95 % negative-binomial interval", src,
              f"evidence_type == split_reads, junction_id == {jid}, library == {lib}: copies [copies_lo95-copies_hi95]",
              LAB[lib], value_raw=raw(r.copies, r.copies_lo95, r.copies_hi95))
    for lib in ["SRR644531", "SRR14668031"]:
        for jid, s in (("HT", "HT"), ("OTHER_at_contig_01408:1L", "unitstart_from_nonunit")):
            r = one(sr[(sr.junction_id == jid) & (sr.library == lib)], f"{jid} {lib}")
            K(f"r2read_tsol18_split_{s}_reads__{lib}", int(r.n),
              f"TSOL18 split-read census, junction {jid}: non-duplicate templates (library not interpretable as copy number)",
              src, f"evidence_type == split_reads, junction_id == {jid}, library == {lib}: n", LAB[lib])
    for lib in ["SRR646564", "SRR522869", "SRR524725", "SRR650708"]:
        ht = one(sr[(sr.junction_id == "HT") & (sr.library == lib)], "HT").n
        ef = one(sr[(sr.junction_id == "EF") & (sr.library == lib)], "EF").n
        K(f"r2read_tsol18_HT_EF_read_ratio__{lib}", f"{int(ht)} : {int(ef)} ({ht / ef:.1f} : 1)",
          "ratio of head-to-tail (HT) to unit-end -> flank (EF) split-read templates", src,
          f"split_reads, junction_id in (HT, EF), library == {lib}: n", LAB[lib], "ok" + DER, value_raw=raw(ht / ef))
    # centre pairs and single-read links
    cp = c[c.junction_id == "CENTER_4611_5062"]
    r = one(cp[cp.library == "SRR650708"], "centre pairs MP")
    K("r2read_tsol18_centre_pairs__SRR650708", f"{int(r.n)}; {ci(r.copies, r.copies_lo95, r.copies_hi95)} copies",
      "same-strand read pairs with both mates in the unit whose insert crosses the ~326-bp centre between the two "
      "oppositely oriented partial unit ends (pairs; copies per haploid genome [95 % interval])", src,
      "junction_id == CENTER_4611_5062, library == SRR650708: n; copies [lo-hi]", LAB["SRR650708"],
      value_raw=raw(r.n, r.copies, r.copies_lo95, r.copies_hi95))
    r = one(cp[cp.library == "SRR524725"], "centre pairs GA")
    K("r2read_tsol18_centre_pairs__SRR524725", int(r.n), "same-strand centre pairs (as above), GA IIx library", src,
      "junction_id == CENTER_4611_5062, library == SRR524725: n", LAB["SRR524725"])
    for jid, s, desc in (("LINK_ARMS_BOTH", "spacer_readthrough_reads", "single reads aligned to both partial unit ends (4611- and 5062-) across the whole ~326-bp spacer"),
                         ("LINK_SPACER_BOTH", "both_flank_pieces_reads", "single reads aligned to both spacer flank pieces (9205-9235 and 10750-10859)")):
        for lib in ["SRR522869", "SRR522868", "SRR644531", "SRR646564", "SRR524725", "SRR650708"]:
            r = one(c[(c.junction_id == jid) & (c.library == lib)], f"{jid} {lib}")
            K(f"r2read_tsol18_{s}__{lib}", int(r.n), desc, src, f"junction_id == {jid}, library == {lib}: n", LAB[lib])
    # spacer composition (census inserts + schematic piece lengths)
    i4610 = int(one(sr[(sr.junction_id == "INV_4610") & (sr.library == "SRR646564")], "ins").insert_nt)
    i5061 = int(one(sr[(sr.junction_id == "INV_5061") & (sr.library == "SRR646564")], "ins").insert_nt)
    sch = T("r2_fig_tsol18_models_schematic.tsv")
    m4 = sch[sch.model == "M4_N4"]
    fp10750 = int(one(m4[m4.piece == "Fp10750"], "Fp10750").length)
    spu = int(one(m4[m4.piece == "SP"], "SP").length)
    fp9205 = int(one(m4[m4.piece == "Fp9205"], "Fp9205").length)
    tot = i4610 + fp10750 + spu + fp9205 + i5061
    K("r2read_tsol18_spacer_length_bp", f"~{tot}",
      "length of the spacer between the two oppositely oriented partial unit ends (insert + flank piece 10750-10859 + "
      "unassembled part + flank piece 9205-9235 + insert)", "r2_tsol18_junction_census.tsv; r2_fig_tsol18_models_schematic.tsv",
      "census insert_nt (INV_4610, INV_5061) + schematic model M4_N4 piece lengths (Fp10750, SP, Fp9205)", "T. solium",
      "ok" + DER, value_raw=raw(i4610, fp10750, spu, fp9205, i5061))
    K("r2read_tsol18_spacer_composition", f"{i4610} nt + flank 10750-10859 ({fp10750} bp) + ~{spu} nt unassembled + "
      f"flank 9235-9205 ({fp9205} bp) + {i5061} nt",
      "composition of the ~326-bp spacer, in order from the 4611 partial end to the 5062 partial end",
      "r2_tsol18_junction_census.tsv; r2_fig_tsol18_models_schematic.tsv", "as r2read_tsol18_spacer_length_bp", "T. solium", "text")
    # same-strand mate pairs (42 extension)
    src = "r2_tsol18_arrangement_fit.tsv"
    fit = T(src)
    ss = fit[(fit.library == "SRR650708") & fit.observable.astype(str).str.startswith("SS_")]
    SS = [("SS_B_B_FF", "body_body_FF", "body x body (both mates < 4610), forward-forward"),
          ("SS_B_B_RR", "body_body_RR", "body x body, reverse-reverse"),
          ("SS_B_P", "body_partialend", "body x partial unit end (4611-5363)"),
          ("SS_P_P", "partial_partial", "partial end x partial end"),
          ("SS_B_FS", "body_spacerflank", "body x spacer-piece flank (9,204-10,860)"),
          ("SS_P_FS", "partial_spacerflank", "partial end x spacer-piece flank"),
          ("SS_B_FP", "body_proximalflank", "body x proximal flank 5,365-8,000"),
          ("SS_P_FP", "partial_proximalflank", "partial end x proximal flank 5,365-8,000")]
    for obs, s, desc in SS:
        x = ss[ss.observable == obs]
        if x.observed_n.nunique() != 1 or len(x) == 0:
            fail(f"{obs}: observed_n not unique across models")
        r = x.iloc[0]
        K(f"r2read_tsol18_mp_samestrand_{s}_pairs", int(r.observed_n),
          f"mate-pair library, same-strand read pairs on contig_01408 (primary, non-duplicate, both mates on the contig): {desc}",
          src, f"library == SRR650708, observable == {obs}: observed_n (identical in every model row)", LAB["SRR650708"])
        if obs in ("SS_B_B_FF", "SS_B_P", "SS_B_FS", "SS_P_FS"):
            K(f"r2read_tsol18_mp_samestrand_{s}_copies", ci(r.observed_copies, r.interval_lo, r.interval_hi, 2, 2),
              f"{desc}: observed pairs per single-copy expectation [95 % interval]", src,
              f"library == SRR650708, observable == {obs}: observed_copies [interval_lo-interval_hi]", LAB["SRR650708"],
              value_raw=raw(r.observed_copies, r.interval_lo, r.interval_hi))
    sc = ss.sc_expect.unique()
    if len(sc) != 1:
        fail("sc_expect of same-strand pairs not unique")
    K("r2read_tsol18_mp_pair_sc_expect", f(sc[0], 1), "single-copy expectation of RF mate pairs spanning a BUSCO point (400 points)",
      src, "library == SRR650708, observable SS_*: sc_expect", LAB["SRR650708"], value_raw=raw(sc[0]))
    m4s = ss[ss.model.astype(str).str.startswith("M4s_")]
    m5 = ss[ss.model.astype(str).str.startswith("M5_")]
    for obs, s, grp, gname in (("SS_B_B_FF", "body_body_FF", m4s, "M4s"), ("SS_B_P", "body_partialend", m4s, "M4s"),
                               ("SS_B_FS", "body_spacerflank", m4s, "M4s"), ("SS_P_FS", "partial_spacerflank", m4s, "M4s"),
                               ("SS_B_B_FF", "body_body_FF", m5, "M5"), ("SS_B_FP", "body_proximalflank", m5, "M5")):
        p = grp[grp.observable == obs].predicted.astype(float)
        K(f"r2read_tsol18_mp_pred_{gname}_{s}", rr(p.min(), p.max(), 3),
          f"predicted copies of the same-strand class '{obs}' over all arm splits of model {gname} (N = 3-7; "
          + ("both arms hold >= 1 complete unit" if gname == "M4s" else "one arm holds no complete unit") + ")",
          src, f"library == SRR650708, model startswith {gname}_, observable == {obs}: predicted (min-max)", LAB["SRR650708"],
          "range", value_raw=raw(p.min(), p.max()))
        if gname == "M5":
            K(f"r2read_tsol18_mp_pred_{gname}_{s}_pairs", rr(p.min() * sc[0], p.max() * sc[0], 0),
              f"the same M5 prediction expressed as pairs (predicted copies x single-copy expectation)", src,
              f"as r2read_tsol18_mp_pred_{gname}_{s} x sc_expect", LAB["SRR650708"], "range" + DER)
    bp_obs = float(one(m4s[(m4s.observable == "SS_B_P") & (m4s.model == "M4s_N4_a2_b2")], "B_P").observed_copies)
    bp_pred = float(one(m4s[(m4s.observable == "SS_B_P") & (m4s.model == "M4s_N4_a2_b2")], "B_P").predicted)
    K("r2read_tsol18_mp_body_partial_obs_over_M4_pred", f(bp_obs / bp_pred, 1),
      "observed / predicted body x partial-end pairs (M4, a = b = 2; not explained by any model)", src,
      "observable == SS_B_P, model == M4s_N4_a2_b2: observed_copies / predicted", LAB["SRR650708"], "ok" + DER, value_raw=raw(bp_obs / bp_pred))
    summ = fit[(fit.library == "SRR650708") & (fit.observable == "SUMMARY_MP_PAIRS")]
    s5 = summ[summ.model.astype(str).str.startswith("M5_")]
    s4 = summ[summ.model.astype(str).str.startswith("M4s_")]
    n5x = int(s5.arm_split_test.astype(str).str.startswith("excluded").sum())
    n4c = int((s4.arm_split_test.astype(str) == "compatible").sum())
    K("r2read_tsol18_armsplit_M5_excluded", f"{n5x} of {len(s5)}",
      "arm splits with one arm without a complete unit (M5, every N = 3-7 and both sides) excluded by the same-strand mate pairs",
      src, "observable == SUMMARY_MP_PAIRS, model startswith M5_: arm_split_test startswith 'excluded'", LAB["SRR650708"], "ok" + DER)
    K("r2read_tsol18_armsplit_M4s_compatible", f"{n4c} of {len(s4)}",
      "arm splits with a >= 1 and b >= 1 complete units per arm (M4s, N = 3-7) compatible with the same-strand mate pairs "
      "(the split itself is not determined)", src,
      "observable == SUMMARY_MP_PAIRS, model startswith M4s_: arm_split_test == 'compatible'", LAB["SRR650708"], "ok" + DER)
    if n5x != len(s5):
        fail("not every M5 split excluded")
    # model families: labels and compatible observables
    for fam in ["M1", "M1b", "M2a", "M3", "M4", "M4b", "M4s", "M5"]:
        lab = sch[sch.family == fam].label.unique()
        if len(lab) != 1:
            fail(f"label of {fam} not unique: {lab}")
        K(f"r2read_tsol18_model_{fam}_verdict", lab[0], f"verdict of arrangement-model family {fam} (figure label)",
          "r2_fig_tsol18_models_schematic.tsv", f"family == {fam}: label (unique)", "T. solium", "text")
    for N in (4, 5):
        for lib in ["SRR646564", "SRR522869", "SRR650708", "SRR524725"]:
            r = one(fit[(fit.model == f"M4_N{N}") & (fit.library == lib) & (fit.observable == "SUMMARY")], f"M4_N{N} {lib}")
            K(f"r2read_tsol18_model_M4_N{N}_compatible_observables__{lib}", f"{int(r.n_compatible)}/{int(r.n_tested)}",
              f"model M4 (inverted arms around the ~326-bp spacer, flanks outside) with {N} complete units: observables inside "
              "their observed interval / observables tested", src,
              f"model == M4_N{N}, library == {lib}, observable == SUMMARY: n_compatible/n_tested", LAB[lib])
        for lib in ["SRR646564"]:
            r = one(fit[(fit.model == f"M2a_N{N}") & (fit.library == lib) & (fit.observable == "SUMMARY")], "M2a")
            K(f"r2read_tsol18_model_M2a_N{N}_compatible_observables__{lib}", f"{int(r.n_compatible)}/{int(r.n_tested)}",
              f"model M2a (two separate blocks) with {N} complete units: compatible / tested observables (census-compatible, excluded by linkage)",
              src, f"model == M2a_N{N}, library == {lib}, observable == SUMMARY", LAB[lib])
    for lib in ["SRR524725", "SRR650708"]:
        x = fit[fit.model.isin(["M4_N4", "M4_N5"]) & (fit.library == lib) & (fit.observable == "SUMMARY")].fitted_library_scale.astype(float)
        K(f"r2read_tsol18_model_M4_fitted_library_scale__{lib}", rr(x.min(), x.max(), 2),
          "fitted library scale of model M4 with 4-5 complete units (one free scale factor; > 1 = library excess)", src,
          f"model in (M4_N4, M4_N5), library == {lib}, observable == SUMMARY: fitted_library_scale", LAB[lib], "range")

    # k-mers
    src = "r2_tsol18_kmer_window_profile.tsv"
    wp = T(src)
    SEG = [("unit 1-5363 (whole)", "unit_1_5363"), ("unit body 1-4609", "unit_body_1_4609"), ("unit 1-500", "unit_1_500"),
           ("TSOL18 CDS region 1843-2986", "cds_1843_2986"), ("unit end 4611-5061", "unitend_4611_5061"),
           ("unit end 5063-5363", "unitend_5063_5363"), ("flank 5365-9204", "flank_5365_9204"),
           ("flank 9236-10749", "flank_9236_10749"), ("flank 10860-18098", "flank_10860_18098"),
           ("flank 5365-18098 (whole)", "flank_5365_18098"), ("flank piece 10750-10859", "flankpiece_10750_10859"),
           ("Tso31 L012 (single-copy control)", "tso31_L012_control")]
    CONT = [("pathogen_TSM_contig_05397", "contig_05397"), ("pathogen_TSM_contig_05389", "contig_05389"),
            ("pathogen_TSM_scaffold_02621", "scaffold_02621"), ("pathogen_TSM_contig_02541", "tsol16_contig_02541"),
            ("pathogen_TSM_contig_02522", "contig_02522"), ("pathogen_TSM_contig_03498", "contig_03498"),
            ("pathogen_TSM_contig_03187", "contig_03187"), ("pathogen_TSM_contig_03471", "contig_03471"),
            ("pathogen_TSM_contig_01496", "contig_01496"), ("pathogen_TSM_contig_03405", "contig_03405")]
    for lib in ILL3:
        w = wp[wp.library == lib]
        r0 = w.iloc[0]
        K(f"r2read_tsol18_kmer_baseline__{lib}", int(r0.busco_kmer_baseline),
          "25-mer baseline: median read count of assembly-unique BUSCO-CDS 25-mers", src, f"library == {lib}: busco_kmer_baseline", LAB[lib])
        K(f"r2read_tsol18_kmer_null10__{lib}", rr(r0.null10_q2_5, r0.null10_q97_5, 2),
          "single-copy null of one junction (10 consecutive unique BUSCO 25-mers), 2.5-97.5 %", src,
          f"library == {lib}: null10_q2_5-null10_q97_5", LAB[lib], "range", value_raw=raw(r0.null10_q2_5, r0.null10_q97_5))
        for seg, s in SEG:
            r = one(w[(w.window_type == "segment") & (w.segment == seg)], f"{seg} {lib}")
            K(f"r2read_tsol18_kmer_{s}__{lib}", f(r.copies, 2),
              f"mapping-free 25-mer copies per haploid genome, segment '{seg}' (median of its assembly-unique 25-mers / baseline)",
              src, f"library == {lib}, window_type == segment, segment == '{seg}': copies", LAB[lib], value_raw=raw(r.copies))
        for ctg, s in CONT:
            r = one(w[(w.window_type == "contig") & (w.contig == ctg)], f"{ctg} {lib}")
            K(f"r2read_kmer_{s}__{lib}", f(r.copies, 2), f"25-mer copies per haploid genome of the whole {ctg.replace('pathogen_TSM_', '')}",
              src, f"library == {lib}, window_type == contig, contig == {ctg}: copies", LAB[lib], value_raw=raw(r.copies))
    src = "r2_tsol18_junction_kmer_copies.tsv"
    jk = T(src)
    for lib in ILL3:
        w = jk[jk.library == lib]
        for feat in ["HT", "EF", "INV_4610", "INV_5061", "SPACER_9235", "SPACER_10859", "END_05397", "END_05389"]:
            r = one(w[(w.feature == feat) & (w.feature_type == "junction")], f"{feat} {lib}")
            K(f"r2read_tsol18_kmer_junction_{feat}__{lib}", ci(r.copies, r.copies_lo95, r.copies_hi95),
              f"junction 25-mer copies per haploid genome (10 spanning 25-mers), junction {feat} [95 % interval from the 10-k-mer null]",
              src, f"library == {lib}, feature_type == junction, feature == {feat}: copies [copies_lo95-copies_hi95]", LAB[lib],
              value_raw=raw(r.copies, r.copies_lo95, r.copies_hi95))
        for feat, s in (("alt_T", "Y69_T"), ("ref_C", "H69_C")):
            r = one(w[(w.feature == feat) & (w.feature_type == "H69Y allele")], f"{feat} {lib}")
            K(f"r2read_tsol18_kmer_H69Y_{s}__{lib}", f(r.copies, 2), f"25-mer copies of the H69Y allele k-mers ({s}) at contig_01408:2240",
              src, f"library == {lib}, feature_type == 'H69Y allele', feature == {feat}: copies", LAB[lib], value_raw=raw(r.copies))
        for feat in ["SPACER_9235", "SPACER_10859"]:
            r = one(w[(w.feature == feat) & (w.feature_type == "unassembled spacer sequence")], f"{feat} unass {lib}")
            K(f"r2read_tsol18_kmer_unassembled_spacer_{feat}__{lib}", f(r.copies, 2),
              f"25-mer copies of unassembled spacer sequence beyond {feat}", src,
              f"library == {lib}, feature_type == 'unassembled spacer sequence', feature == {feat}: copies", LAB[lib], value_raw=raw(r.copies))


# =====================================================================================================================
# B. GC diagnostic
# =====================================================================================================================
def section_B():
    src = "r2_gc_diagnostic_summary.tsv"
    g = T(src)
    ge = g[g.row_type == "gc_effect"]
    LOC = {"TSOL18 (L050)": "tsol18", "TSOL16 (L079)": "tsol16", "L047 (TSO45-type)": "L047", "L014 (TSO45-type)": "L014",
           "L111 (Tso31-like)": "L111"}
    WS = {"all windows": "all", "unit only": "unit", "flank only": "flank"}
    for (loc, lib, ws), r in ge.set_index(["locus", "library", "window_set"]).iterrows():
        if lib not in ("SRR524725", "SRR650708", "SRR522869", "SRR522868"):
            continue
        if loc != "TSOL18 (L050)" and lib != "SRR524725":
            continue
        K(f"r2read_gc_rho__{LOC[loc]}__{WS[ws]}__{lib}", f"{f(r.spearman_rho_gc, 2)} (n = {int(r.n_windows)})",
          f"Spearman rho (effect size only) of window GC vs the ratio {lib} / SRR646564 at {loc}, {ws} (500-bp windows; n windows)",
          src, f"row_type == gc_effect, locus == '{loc}', library == {lib}, window_set == '{ws}': spearman_rho_gc, n_windows",
          f"{LAB[lib]} vs SRR646564", value_raw=raw(r.spearman_rho_gc, r.n_windows))
    st = g[g.row_type == "step"]
    for loc, s in LOC.items():
        r = one(st[(st.locus == loc) & (st.library == "SRR524725/SRR646564")], f"step {loc}")
        K(f"r2read_gc_step__{s}__GAIIx_over_PeruPE", f"{float(r.step_pos) / 1000 - 0.0005:.1f} kb, fold {f(r.step_fold, 2)}; clip clusters within 500 bp: {r.clip_clusters_within_500bp}",
          f"best single change point of the ratio GA IIx / Peru PE at {loc} (position, fold) and clip clusters near it",
          src, f"row_type == step, locus == '{loc}', library == 'SRR524725/SRR646564': step_pos, step_fold, clip_clusters_within_500bp",
          "SRR524725 vs SRR646564", "text", value_raw=raw(r.step_pos, r.step_fold))
    for lib in ("SRR646564", "SRR524725"):
        r = one(st[(st.locus == "TSOL18 (L050)") & (st.library == lib)], f"step TSOL18 {lib}")
        K(f"r2read_gc_step__tsol18__{lib}", f"{f(r.step_left, 2)} -> {f(r.step_right, 2)} at {int(float(r.step_pos)):,}",
          "copy-number step at the TSOL18 unit end in one library (ratio left -> right of the best change point; a real "
          "breakpoint: coincides with the HT/EF and INV_5061 clip clusters)", src,
          f"row_type == step, locus == 'TSOL18 (L050)', library == {lib}: step_left, step_right, step_pos", LAB[lib], "text",
          value_raw=raw(r.step_left, r.step_right, r.step_pos))
        r = one(st[(st.locus == "L014 (TSO45-type)") & (st.library == lib)], f"step L014 {lib}")
        K(f"r2read_gc_step__L014__{lib}", f"{f(r.step_left, 2)} -> {f(r.step_right, 2)} at {float(r.step_pos) / 1000:.1f} kb",
          "real step shared by all libraries inside contig_00794 (L014 CDS), ratio left -> right", src,
          f"row_type == step, locus == 'L014 (TSO45-type)', library == {lib}", LAB[lib], "text", value_raw=raw(r.step_left, r.step_right, r.step_pos))
    ga = g[g.row_type == "gc_adjusted_estimate"]
    for ws, s in (("TSOL18 unit 1-5363", "unit"), ("TSOL18 CDS union 1843-2986", "cds")):
        r = one(ga[ga.window_set == ws], ws)
        K(f"r2read_gc_GAIIx_{s}_raw", f(r.raw_ratio, 2), f"GA IIx raw depth ratio, {ws} (this library only; GC-linked excess)",
          src, f"row_type == gc_adjusted_estimate, window_set == '{ws}': raw_ratio", LAB["SRR524725"], value_raw=raw(r.raw_ratio))
        K(f"r2read_gc_GAIIx_{s}_gc_adjusted", ci(r.gc_adjusted_ratio, r.gc_adjusted_lo, r.gc_adjusted_hi, 2, 2),
          f"GA IIx depth ratio, {ws}, GC-adjusted by the flank-window regression of log2(GA IIx / Peru PE) on GC "
          "(labelled; assumes equal flank copy number in both genotypes) [interval]", src,
          f"row_type == gc_adjusted_estimate, window_set == '{ws}': gc_adjusted_ratio [gc_adjusted_lo-gc_adjusted_hi]",
          LAB["SRR524725"], value_raw=raw(r.gc_adjusted_ratio, r.gc_adjusted_lo, r.gc_adjusted_hi))
        K(f"r2read_gc_PeruPE_{s}_ratio", f(r.peru_pe_ratio, 2), f"Peru PE depth ratio, {ws} (comparison for the GA IIx adjustment)",
          src, f"row_type == gc_adjusted_estimate, window_set == '{ws}': peru_pe_ratio", LAB["SRR646564"], value_raw=raw(r.peru_pe_ratio))
    r = ga.iloc[0]
    K("r2read_gc_flankfit_resid_sd_log2", f(r.flank_fit_resid_sd_log2, 2), "residual SD (log2) of the flank-window GC regression",
      src, "row_type == gc_adjusted_estimate: flank_fit_resid_sd_log2", "SRR524725 vs SRR646564", value_raw=raw(r.flank_fit_resid_sd_log2))
    K("r2read_gc_flankfit_gc_range", rr(r.gc_min, r.gc_max, 2), "GC range of the flank windows of the regression", src,
      "row_type == gc_adjusted_estimate: gc_min-gc_max", "SRR524725 vs SRR646564", "range")


# =====================================================================================================================
# C. Joint likelihood
# =====================================================================================================================
TARGET_LABEL = {"TSOL18_unit_body": "TSOL18 unit body 1-4609", "TSOL18_CDS_span": "TSOL18 CDS span 1843-2986",
                "TSOL16_contig": "TSOL16 contig_02541", "TSOL16_CDS_span": "TSOL16 CDS span",
                "TSO45_L119_group": "TSO45-type L119 + O185 + O186 group (copy-equivalents)", "TSO45_L011": "TSO45-type L011",
                "TSO45_L014": "TSO45-type L014", "TSO45_L047": "TSO45-type L047", "Tso31_L012_control": "Tso31 L012 (single-copy control)",
                "TSOL18_flank_control": "TSOL18 flank 5365-18098 (~2-copy control)"}
PRIMARY_KEY = {}
# the three canonical TSOL18 copy-number estimates (review S-001 / S-002; ruling 10; final integration 2026-12-13): an exact
# definition in the keys __continuous_N and __supported_set of these variants (each estimate is stated ONCE, by these keys)
_LIB5 = ("the five interpretable libraries SRR524725 (Mexico genotype A, GA IIx), SRR522869 (Mexico reference genotype, "
         "454 Ti), SRR522868 (Mexico pool, 454 GS20), SRR646564 and SRR650708 (Peru genotype 1, HiSeq PE and mate-pair)")
_DEPTH = ("read depth: y_l = log2 of the GC-corrected all-alignment depth ratio of the unit body to the library's BUSCO "
          "single-copy baseline, y_l ~ Normal(log2 N, sigma_l^2 + tau^2), sigma_l = the library's matched single-copy null SD, "
          "tau = {tau} (between-library random effect, empirical excess at the 5-kb scale over collapsed sequence at 3-7x)")
_KMER = ("25-mer counts (mapping-free; no read mapping): y_l = log2(median read count of the unit body's assembly-unique "
         "25-mers / the library's BUSCO-CDS 25-mer baseline), y_l ~ Normal(log2 N, sigma_l^2 + tau^2), same tau = {tau}; "
         "no allele term; 454 k-mers are unusable, so only Illumina libraries enter")
_ALLELE = ("Y69 read fraction: Y69 fragments / fragments at contig_01408:2240 (canonical count, r2_variant_count_definition.tsv "
           "row C) ~ beta-binomial(j/N, rho = {rho}), j = minor-variant copies per genotype group (profiled)")
_TGT = "complete TSOL18 units per haploid genome, target = unit body contig_01408:1-4609 (52_joint_copy_number.py)"
CANON_DEF = {
    ("TSOL18_unit_body", "depth + allele fraction | five libraries"):
        f"CANONICAL TSOL18 ESTIMATE (a) = the estimate quoted by orchestrator ruling 10 ('4-5 ... (4.3, 3.6-5.2)'): {_TGT}; "
        f"joint likelihood of {_LIB5} over TWO observables, (i) {_DEPTH} and (ii) {_ALLELE}.",
    ("TSOL18_unit_body", "depth | five libraries"):
        f"CANONICAL TSOL18 ESTIMATE (b), depth only (NOT the ruling-10 headline): {_TGT}; joint likelihood of {_LIB5} over "
        f"ONE observable, {_DEPTH}; no allele term.",
    ("TSOL18_unit_body", "k-mers | three Illumina libraries"):
        f"CANONICAL TSOL18 ESTIMATE (c), 25-mers, three Illumina libraries (ruling 10's 'the three Illumina libraries taken "
        f"alone give 5-7' is the supported set of THIS estimate: another method as well as another library set than (a)): "
        f"{_TGT}; joint likelihood of SRR524725 (GA IIx), SRR646564 and SRR650708 over {_KMER}.",
    ("TSOL18_unit_body", "k-mers | two Illumina libraries (without GA IIx)"):
        f"CANONICAL TSOL18 ESTIMATE (c'), 25-mers, two Illumina libraries without the GC-biased GA IIx library (ruling 10's "
        f"'4-7 without the GC-biased GA IIx library' is the supported set of THIS estimate): {_TGT}; joint likelihood of "
        f"SRR646564 and SRR650708 (Peru genotype 1) over {_KMER}.",
}


def section_C():
    src = "r2_copy_number_tau.tsv"
    tau = T(src)
    TS = [("1kb", "median ratio over the five libraries 3-7", "1kb_sel3_7"), ("5kb", "median ratio over the five libraries 3-7", "5kb_sel3_7"),
          ("gene_CDS", "median ratio over the five libraries 3-7", "geneCDS_sel3_7"), ("1kb", "median ratio over the five libraries 2-10", "1kb_sel2_10"),
          ("5kb", "median ratio over the five libraries 2-10", "5kb_sel2_10"), ("1kb", "median ratio over the five libraries 0.8-1.25", "1kb_singlecopy"),
          ("5kb", "median ratio over the five libraries 0.8-1.25", "5kb_singlecopy")]
    for sc_, sel, s in TS:
        r = one(tau[(tau.scale == sc_) & (tau.selection == sel)], f"tau {sc_} {sel}")
        K(f"r2read_tau_total__{s}", f(r.tau_total, 2), f"tau total: between-library SD of log2 ratio in collapsed sequence, scale {sc_}, units selected by {sel}",
          src, f"scale == {sc_}, selection == '{sel}': tau_total", FIVE, value_raw=raw(r.tau_total))
        K(f"r2read_tau_excess__{s}", f(r.tau_excess, 3 if s in ("1kb_sel3_7", "5kb_sel3_7") else 2),
          f"tau excess over the within-library null, scale {sc_}, units selected by {sel}", src,
          f"scale == {sc_}, selection == '{sel}': tau_excess", FIVE, value_raw=raw(r.tau_excess))
        K(f"r2read_tau_n_units__{s}", int(r.n_units), f"number of units in the tau estimate, scale {sc_}, {sel}", src,
          f"scale == {sc_}, selection == '{sel}': n_units", FIVE)
    w = tau[tau.scale.isin(["1kb", "5kb"]) & tau.selection.str.contains("3-7|2-10")].offset_log2_SRR524725.astype(float)
    K("r2read_tau_GAIIx_offset_windows_log2", f"+{f(w.min(), 2)} to +{f(w.max(), 2)} ({2 ** w.min():.2f}-{2 ** w.max():.2f}x)",
      "GA IIx library offset in collapsed sequence (1-kb windows and 5-kb blocks, selections 3-7 and 2-10), log2 (fold)",
      src, "scale in (1kb, 5kb), selection 3-7 / 2-10: offset_log2_SRR524725 (min-max)", LAB["SRR524725"], "range" + DER, value_raw=raw(w.min(), w.max()))
    r = one(tau[(tau.scale == "gene_CDS") & (tau.selection == "median ratio over the five libraries 3-7")], "tau gene")
    K("r2read_tau_GAIIx_offset_geneCDS_log2", f"+{f(r.offset_log2_SRR524725, 2)} ({2 ** float(r.offset_log2_SRR524725):.1f}x)",
      "GA IIx library offset in collapsed gene CDS (selection 3-7), log2 (fold)", src, "scale == gene_CDS, selection 3-7: offset_log2_SRR524725",
      LAB["SRR524725"], "ok", value_raw=raw(r.offset_log2_SRR524725))
    src = "r2_copy_number_rho.tsv"
    rho = T(src)
    r0 = one(rho[rho.rho == 0], "rho 0")
    K("r2read_rho_used", f(r0.rho_used, 4), "beta-binomial over-dispersion rho used (likelihood integrated over the site fraction; 1,851 PSV sites, Peru PE vs MP)",
      src, "any row: rho_used", "SRR646564, SRR650708", value_raw=raw(r0.rho_used))
    K("r2read_rho_method_of_moments", f(r0.rho_method_of_moments, 4), "rho, method of moments (comparison)", src, "any row: rho_method_of_moments",
      "SRR646564, SRR650708", value_raw=raw(r0.rho_method_of_moments))
    K("r2read_rho_profile_mle", f(r0.rho_profile_mle_grid, 3), "rho, profile MLE with a free fraction per site (biased low; comparison)", src,
      "any row: rho_profile_mle_grid", "SRR646564, SRR650708", value_raw=raw(r0.rho_profile_mle_grid))
    K("r2read_rho_n_sites", f"{int(r0.n_sites):,}", "PSV sites used for rho", src, "any row: n_sites", "SRR646564, SRR650708")
    K("r2read_rho_binomial_loglik_deficit", f(r0.delta_to_max_integrated, 0), "integrated log-likelihood of the binomial (rho = 0) below the maximum",
      src, "rho == 0: delta_to_max_integrated", "SRR646564, SRR650708", value_raw=raw(r0.delta_to_max_integrated))

    src = "r2_copy_number_supported_sets.tsv"
    ss = T(src)
    prim = ss[ss.tau_mode == "empirical excess (primary)"]
    if prim.duplicated(["target", "variant"]).any():
        fail("duplicate target x variant at primary tau")
    for tgt in prim.target.unique():
        tv = prim[prim.target == tgt].tau.unique()
        if len(tv) != 1:
            fail(f"primary tau not unique for {tgt}")
        K(f"r2read_jl_tau_primary__{tgt}", f(tv[0], 3), f"primary tau (empirical excess at the target's scale) used for {TARGET_LABEL[tgt]}",
          src, f"tau_mode == 'empirical excess (primary)', target == {tgt}: tau", FIVE, value_raw=raw(tv[0]))
    for _, r in prim.iterrows():
        base = f"r2read_jl__{r.target}__{slug(r.variant)}"
        tl = TARGET_LABEL[r.target]
        units = "complete units per haploid genome" if r.target.startswith("TSOL18_unit") or r.target.startswith("TSOL18_CDS") else "copies per haploid genome"
        pr = " (pre-declared primary variant)" if str(r.primary) == "True" else ""
        sel = f"tau_mode == 'empirical excess (primary)', target == {r.target}, variant == '{r.variant}'"
        cdef = CANON_DEF.get((r.target, r.variant))
        if cdef:
            cdef = cdef.format(tau=f(r.tau, 3), rho=f(r.rho, 4) if pd.notna(r.rho) else "NA")
        K(base + "__supported_set", r.supported_set_within_1p92,
          (f"{cdef} THIS KEY: the supported set = every integer N (1-12) within 1.92 log-likelihood units of the maximum"
           if cdef else
           f"joint likelihood, {tl}, variant '{r.variant}'{pr}: supported set of {units} (within 1.92 log-likelihood units of the maximum)"),
          src, sel + ": supported_set_within_1p92", r.libraries_used, "set")
        K(base + "__posterior95_set", r.posterior_95_set_flatN,
          f"joint likelihood, {tl}, variant '{r.variant}': 95 % posterior set under a flat prior on N", src,
          sel + ": posterior_95_set_flatN", r.libraries_used, "set")
        if pd.notna(r.continuous_N_ml):
            K(base + "__continuous_N", ci(r.continuous_N_ml, r.continuous_N_lo95, r.continuous_N_hi95, 1, 1),
              (f"{cdef} THIS KEY: maximum-likelihood N on a continuous grid (step 0.01) [95 % profile-likelihood interval: "
               "every N within 1.92 log-likelihood units of the maximum]" if cdef else
               f"joint likelihood, {tl}, variant '{r.variant}': continuous estimate of N [95 % interval]"), src,
              sel + ": continuous_N_ml [continuous_N_lo95-continuous_N_hi95]", r.libraries_used,
              value_raw=raw(r.continuous_N_ml, r.continuous_N_lo95, r.continuous_N_hi95))
        K(base + "__logL4_minus_logL5", sgn(r.loglik_N4_minus_N5, 2),
          f"joint likelihood, {tl}, variant '{r.variant}': log-likelihood at four minus log-likelihood at five (likelihood difference, no test)",
          src, sel + ": loglik_N4_minus_N5", r.libraries_used, value_raw=raw(r.loglik_N4_minus_N5))
        # ruling 10 (2026-12-13): no single integer TSOL18 / TSOL16 copy number anywhere - the best composition states
        # one ("1 of 4") and is not written for these targets (final integration; listed in read_keys_changes.tsv)
        if isinstance(r.best_composition_minor_copies, str) and r.best_composition_minor_copies.strip() \
                and not str(r.target).startswith(("TSOL18", "TSOL16")):
            K(base + "__best_composition", r.best_composition_minor_copies,
              f"joint likelihood, {tl}, variant '{r.variant}': best-supported number of minor-variant copies per genotype group",
              src, sel + ": best_composition_minor_copies", r.libraries_used, "text")
        if str(r.primary) == "True":
            PRIMARY_KEY[(r.target, r.variant)] = base
    prof = ss[ss.tau_mode.astype(str).str.startswith("profiled")]
    for tgt, s in (("TSOL18_unit_body", "body"), ("TSOL18_CDS_span", "cds")):
        x = prof[(prof.target == tgt) & prof.variant.isin(["depth | five libraries", "depth + allele fraction | five libraries"])].tau.astype(float)
        if len(x) != 2:
            fail("profiled tau rows")
        K(f"r2read_jl_tau_profiled__{s}", rr(x.min(), x.max(), 2),
          f"tau profiled jointly with N (free) at {TARGET_LABEL[tgt]}, the two primary variants", src,
          f"tau_mode startswith 'profiled', target == {tgt}, variant in the two primary variants: tau", FIVE, "range")
    src = "r2_copy_number_joint_likelihood.tsv"
    jl = T(src)
    x = jl[(jl.target == "TSOL18_unit_body") & (jl.tau_mode == "empirical excess (primary)") & (jl.variant == "depth + allele fraction | five libraries")]
    if abs(x.posterior_weight_flatN.sum() - 1) > 1e-3:
        fail("posterior weights do not sum to 1")
    for N in (3, 4, 5, 6, 7):
        r = one(x[x.N == N], f"posterior N={N}")
        K(f"r2read_jl_posterior_weight__TSOL18_unit_body__N{N}", f(r.posterior_weight_flatN, 3),
          f"posterior weight of {N} complete units (flat prior; primary unit-body variant depth + allele fraction)",
          src, f"target == TSOL18_unit_body, tau_mode primary, variant == 'depth + allele fraction | five libraries', N == {N}: posterior_weight_flatN",
          FIVE, value_raw=raw(r.posterior_weight_flatN))
    src = "r2_copy_number_genotype_N.tsv"
    gn = T(src)
    gp = gn[gn.tau_mode == "empirical excess (primary)"]
    for (tgt, var), x in gp.groupby(["target", "variant"], sort=False):
        d = x.loglik_difference_free_minus_common.astype(float).unique()
        if len(d) != 1:
            fail(f"genotype N difference not unique {tgt} {var}")
        K(f"r2read_jl_genotypeN_gain__{tgt}__{slug(var)}", f(d[0], 2),
          f"log-likelihood with N free per genotype group (4 groups, 3 extra parameters) minus one common N, {TARGET_LABEL[tgt]}, {var} (descriptive, no test)",
          src, f"tau_mode primary, target == {tgt}, variant == '{var}': loglik_difference_free_minus_common", FIVE, value_raw=raw(d[0]))
    x = gp[(gp.target == "TSOL18_unit_body") & (gp.variant == "depth + allele fraction")]
    for _, r in x.iterrows():
        K(f"r2read_jl_genotypeN__TSOL18_unit_body__depth_allele__{slug(r.genotype_group)}",
          f"{r.supported_set_within_1p92}",
          f"per-genotype-group supported set of complete units (N free per group), TSOL18 unit body, depth + allele fraction "
          "(a set; the maximum-likelihood integer is not stated: ruling 10)",
          src, f"tau_mode primary, target == TSOL18_unit_body, variant == 'depth + allele fraction', genotype_group == '{r.genotype_group}'",
          r.genotype_group, "set")
    src = "r2_copy_number_inputs.tsv"
    ip = T(src)
    MET = [("depth (GC-corrected, all alignments)", "depth"), ("k-mer (mapping-free)", "kmer"),
           ("depth, GA IIx GC-adjusted (flank regression of 43)", "depth_GAIIx_gcadj"), ("k-mer, GA IIx GC-adjusted (flank regression of 43)", "kmer_GAIIx_gcadj")]
    for tgt in ["TSOL18_unit_body", "TSOL18_CDS_span", "TSOL16_contig", "Tso31_L012_control"]:
        for m, s in MET:
            for _, r in ip[(ip.target == tgt) & (ip.method == m) & (ip.library.isin(LIB5))].iterrows():
                K(f"r2read_jl_input_{s}__{tgt}__{r.library}", f"{f(r.ratio, 2)} (null SD log2 {f(r.null_sd_log2, 2)})",
                  f"per-library input of the joint likelihood, {TARGET_LABEL[tgt]}, {m}: ratio (copies per haploid genome) and its within-library null SD",
                  src, f"target == {tgt}, method == '{m}', library == {r.library}: ratio, null_sd_log2", LAB[r.library],
                  value_raw=raw(r.ratio, r.null_sd_log2))


# =====================================================================================================================
# D. Variants in all material, GenBank records, Zambia
# =====================================================================================================================
SITES = [("contig_01408:2240:T", "H69Y"), ("contig_02541:4602:T", "TSOL16_4602_T37M"), ("contig_02541:4604:C", "TSOL16_4604_Y38H"),
         ("contig_02541:4615:T", "TSOL16_4615_syn"), ("contig_04413:652:T", "TSO45_L119_652_E91K"), ("contig_04413:1046:T", "TSO45_L119_1046_E20K"),
         ("contig_04413:691:C", "TSO45_L119_691"), ("contig_04413:789:G", "TSO45_L119_789"), ("contig_04413:807:A", "TSO45_L119_807"),
         ("contig_04413:813:T", "TSO45_L119_813"), ("contig_04413:820:A", "TSO45_L119_820"), ("contig_04413:1034:A", "TSO45_L119_1034"),
         ("contig_04413:660:A", "TSO45_L119_660_A88V"), ("contig_04413:664:T", "TSO45_L119_664_R87S"), ("contig_04413:676:-", "TSO45_L119_676_del"),
         ("contig_04413:404:+G", "TSO45_L119_404_ins"), ("contig_04413:434:-", "TSO45_L119_434_del"),
         ("contig_00794:36611:T", "TSO45_L014_36611"), ("contig_00794:36643:A", "TSO45_L014_36643"), ("contig_00794:36726:C", "TSO45_L014_36726")]


def section_D():
    src = "r2_variant_counts_summary.tsv"
    v = T(src)
    lv = v[v.row_type == "library"]
    for sid, s in SITES:
        x = lv[lv.site_id == sid]
        lab = one(x.drop_duplicates("site_id"), sid).site_label
        for lib in LIB9:
            r = one(x[x.library == lib], f"{sid} {lib}")
            base = f"r2read_var_{s}__{lib}"
            sel = f"row_type == library, site_id == {sid}, library == {lib}"
            K(base + "__alt_over_total", f"{int(r.n_alt)}/{int(r.total_ref_alt)}",
              f"{lab}: fragments carrying the published alternative / fragments informative (ref + alt); default filter "
              "(base quality >= 20, MAPQ >= 0, duplicates excluded; a read pair counts once)", src, sel + ": n_alt/total_ref_alt", LAB[lib])
            if True:
                if int(r.total_ref_alt) > 0:
                    K(base + "__fraction_pct", f"{100 * float(r.alt_fraction):.1f} [{100 * float(r.alt_fraction_lo95):.1f}-{100 * float(r.alt_fraction_hi95):.1f}] %",
                      f"{lab}: alternative fraction (%) [exact Clopper-Pearson 95 % interval], default filter", src,
                      sel + ": alt_fraction [alt_fraction_lo95-alt_fraction_hi95]", LAB[lib],
                      value_raw=raw(r.alt_fraction, r.alt_fraction_lo95, r.alt_fraction_hi95))
            if True:
                K(base + "__noBQ", f"{int(r.alt_noBQ)}/{int(r.total_noBQ)}", f"{lab}: alt / informative fragments without a base-quality filter",
                  src, sel + ": alt_noBQ/total_noBQ", LAB[lib])
            if s == "H69Y":
                K(base + "__mapq20", f"{int(r.alt_mapq20)}/{int(r.total_mapq20)}", f"{lab}: alt / informative fragments at MAPQ >= 20", src,
                  sel + ": alt_mapq20/total_mapq20", LAB[lib])
                K(base + "__dup_included", f"{int(r.alt_dupincl)}/{int(r.total_dupincl)}", f"{lab}: alt / informative fragments, duplicates included",
                  src, sel + ": alt_dupincl/total_dupincl", LAB[lib])
                if int(r.n_alt) == 0:
                    K(base + "__prob0_1in4_1in5", f"{float(r.prob_0alt_if_1_copy_in_4_binomial):.2g} / {float(r.prob_0alt_if_1_copy_in_5_binomial):.2g}",
                      f"{lab}: binomial probability of 0 Y69 fragments of n if one copy in four / one in five carried Y69 (probability of the observation under a stated copy model, not a test)",
                      src, sel + ": prob_0alt_if_1_copy_in_4_binomial / prob_0alt_if_1_copy_in_5_binomial", LAB[lib],
                      value_raw=raw(r.prob_0alt_if_1_copy_in_4_binomial, r.prob_0alt_if_1_copy_in_5_binomial))
                if lib in ("SRR14668032", "SRR14668033"):
                    K(base + "__spliced_unspliced", f"spliced {int(r.spliced_alt)}/{int(r.spliced_total)}, unspliced {int(r.unspliced_alt)}/{int(r.unspliced_total)}",
                      f"{lab}: egg library fragments split into spliced (certainly RNA) and unspliced (RNA or genomic DNA)",
                      src, sel + ": spliced_alt/spliced_total, unspliced_alt/unspliced_total", LAB[lib])
                    if int(r.spliced_total) + int(r.unspliced_total) != int(r.total_ref_alt):
                        fail(f"spliced + unspliced != total for {lib}")
    h = lv[lv.site_id == "contig_01408:2240:T"].set_index("library")
    fr = h.loc[LIB5].alt_fraction.astype(float)
    K("r2read_var_H69Y_Y69_fraction_range_five", f"{100 * fr.min():.0f}-{100 * fr.max():.0f} %",
      "range of the Y69 fragment fraction over the five interpretable libraries (three genotypes + a pool)", src,
      "row_type == library, site_id == contig_01408:2240:T, library in five: alt_fraction (min-max)", FIVE, "range" + DER, value_raw=raw(fr.min(), fr.max()))
    pool = v[(v.row_type == "pooled") & (v.site_id == "contig_01408:2240:T")]
    for key, pat, parts in (("peru_g1", "Peru genotype 1", ["SRR646564", "SRR650708"]), ("five_libraries", "five libraries", LIB5)):
        r = one(pool[pool.library.astype(str).str.contains(pat)], f"pooled {pat}")
        sa = int(h.loc[parts].n_alt.sum())
        st = int(h.loc[parts].total_ref_alt.sum())
        if (sa, st) != (int(r.n_alt), int(r.total_ref_alt)):
            fail(f"pooled H69Y {pat} != sum of parts")
        K(f"r2read_var_H69Y__pooled_{key}", f"{int(r.n_alt)}/{int(r.total_ref_alt)}; {100 * float(r.alt_fraction):.1f} [{100 * float(r.alt_fraction_lo95):.1f}-{100 * float(r.alt_fraction_hi95):.1f}] %; no BQ filter {int(r.alt_noBQ)}/{int(r.total_noBQ)}",
          f"H69Y Y69 fragments pooled over {pat} (default filter; fraction % [95 % interval]; and without base-quality filter)",
          src, f"row_type == pooled, site_id == contig_01408:2240:T, library contains '{pat}'", ", ".join(parts), "text",
          value_raw=raw(r.alt_fraction, r.alt_fraction_lo95, r.alt_fraction_hi95))
    eggs = h.loc[["SRR14668032", "SRR14668033"]]
    K("r2read_var_H69Y__eggs_pooled", f"{int(eggs.n_alt.sum())}/{int(eggs.total_ref_alt.sum())}",
      "Y69 fragments in the two Zambian egg libraries together (mostly genomic DNA)", src,
      "row_type == library, site H69Y, library in (SRR14668032, SRR14668033): sum n_alt / sum total_ref_alt", "SRR14668032, SRR14668033", "ok" + DER)
    spl = int(eggs.spliced_total.sum())
    K("r2read_var_H69Y__eggs_spliced_pooled", f"{int(eggs.spliced_alt.sum())}/{spl}; 0.75^{spl} = {0.75 ** spl:.1e}",
      "Y69 among spliced (certainly RNA) egg fragments, and the probability of 0 Y69 if one transcribed copy in four carried it",
      src, "site H69Y, egg libraries: sum spliced_alt / sum spliced_total", "SRR14668032, SRR14668033", "ok" + DER, value_raw=raw(0.75 ** spl))
    t15 = lv[(lv.site_id == "contig_02541:4615:T") & lv.library.isin(LIB5)]
    K("r2read_var_TSOL16_4615__five_pooled", f"{int(t15.n_alt.sum())}/{int(t15.total_ref_alt.sum())}",
      "third (synonymous) TSOL16B difference at contig_02541:4615: fragments carrying it / informative, five libraries together",
      src, "site_id == contig_02541:4615:T, library in five: sum n_alt / sum total_ref_alt", FIVE, "ok" + DER)
    t02 = lv[(lv.site_id == "contig_02541:4602:T") & lv.library.isin(LIB5)].alt_fraction.astype(float)
    K("r2read_var_TSOL16B_4602_fraction_range_five", f"{100 * t02.min():.0f}-{100 * t02.max():.0f} %",
      "range of the TSOL16B-type (M37) fragment fraction at 4602 over the five interpretable libraries", src,
      "site_id == contig_02541:4602:T, library in five: alt_fraction (min-max)", FIVE, "range" + DER)
    c45 = lv[(lv.site_class == "c_TSO45") & lv.locus.isin(["tsol_wbps:L014", "tsol_wbps:L011"])]
    zero = c45.groupby(["site_id", "diff_type", "pos"]).n_alt.sum()
    zero = zero[zero == 0].reset_index()
    zero = zero[zero.pos.astype(int) < 36600]
    K("r2read_var_TSO45_4B_sites_in_no_read", f"{(zero.diff_type == 'SNV').sum()} substitutions and {(zero.diff_type == 'insertion').sum()} insertions",
      "published differences of the TSO45-4B GenBank records (GenBank title; AF267119 / AF267124 / AY379478-9) (L014 36,095-36,215 and L011:103) carried by no fragment of any of the nine libraries",
      src, "site_class == c_TSO45, locus in (L014, L011), pos < 36,600: sites with sum n_alt == 0 over all libraries", "nine libraries", "ok" + DER)
    z3 = lv[(lv.site_class == "c_TSO45") & (lv.locus == "tsol_wbps:L119") & lv.pos.astype(int).between(668, 681)]
    zz = z3.groupby("site_id").n_alt.sum()
    K("r2read_var_TSO45_3A5A_668_681_sites_in_no_read", f"{(zz == 0).sum()} of {len(zz)}",
      "TSO45-3A/5A SNVs at L119 668-681 carried by no fragment in any library (the deletion at 676 excluded from 'no read')",
      src, "site_class == c_TSO45, locus L119, pos 668-681: sites with sum n_alt == 0", "nine libraries", "ok" + DER)
    src = "r2_variant_haplotypes_all_material.tsv"
    hp = T(src)
    dflt = hp[(hp.min_base_quality == 20) & (hp.min_mapq == 0) & (hp.duplicates == "excluded")]
    for ls, s in (("TSOL16 T37M + Y38H", "tsol16_4602_4604"), ("TSO45-1A E91K (652) + E20K (1046)", "tso45_652_1046")):
        for lib in LIB5 + ["SRR644531", "SRR14668031"]:
            x = dflt[(dflt.linked_sites == ls) & (dflt.library == lib)]
            if not len(x):
                fail(f"haplotype rows {ls} {lib}")
            cnt = {hh: int(n) for hh, n in zip(x.haplotype, x.n_fragments)}
            if any(k.startswith("(no fragment") for k in cnt):
                continue
            rr_, aa = cnt.get("ref-ref", 0), cnt.get("alt-alt", 0)
            mixed = sum(n for k, n in cnt.items() if k not in ("ref-ref", "alt-alt"))
            K(f"r2read_hap_{s}__{lib}", f"{rr_} / {aa} / {mixed}",
              f"fragments covering both sites ({ls}): ref-ref / alt-alt / other combinations (default filter)", src,
              f"linked_sites == '{ls}', library == {lib}, min_base_quality 20, min_mapq 0, duplicates excluded: n_fragments by haplotype",
              LAB[lib], "text")
    x = dflt[(dflt.linked_sites == "TSOL16 T37M + Y38H")]
    aa5 = int(x[(x.haplotype == "alt-alt") & x.library.isin(LIB5)].n_fragments.sum())
    aa6 = int(x[(x.haplotype == "alt-alt")].n_fragments.sum())
    mixed6 = int(x[~x.haplotype.isin(["alt-alt", "ref-ref"]) & ~x.haplotype.str.startswith("(no")].n_fragments.sum())
    nobq = hp[(hp.linked_sites == "TSOL16 T37M + Y38H") & (hp.min_base_quality == 0) & (hp.min_mapq == 0) & (hp.duplicates == "excluded")]
    K("r2read_hap_tsol16_Btype_fragments_both_differences",
      f"{aa5} (five libraries) / {aa6} (all DNA libraries) with both TSOL16B coding differences, {mixed6} mixed; without the base-quality filter {int(nobq[nobq.haplotype == 'alt-alt'].n_fragments.sum())} alt-alt, {int(nobq[~nobq.haplotype.isin(['alt-alt', 'ref-ref']) & ~nobq.haplotype.str.startswith('(no')].n_fragments.sum())} other",
      "B-type fragments over 4602 + 4604 that carry both coding differences of TSOL16B, and fragments with one only (mixed)",
      src, "linked_sites == 'TSOL16 T37M + Y38H', default filter (and min_base_quality == 0): sum n_fragments by haplotype", "nine libraries", "text" + DER)
    # GenBank
    src = "r2_genbank_record_types.tsv"
    gb = T(src)
    K("r2read_genbank_n_records", len(gb), "T. solium GenBank records naming TSOL18 / TSOL16 / TSO45 / Tso31 / Tso22 or aligning to their contigs",
      src, "number of rows", "T. solium records")
    for cls, n in gb.derived_class.value_counts().sort_index().items():
        K(f"r2read_genbank_class__{slug(cls)}", int(n), f"GenBank records of class '{cls}' (from the records' own qualifiers)", src,
          f"derived_class == '{cls}': count", "T. solium records")
    for acc, col in (("AF017788", "H69Y_contig_01408_2240"), ("KY270461", "H69Y_contig_01408_2240"), ("AM774400", "H69Y_contig_01408_2240"),
                     ("HQ318713", "H69Y_contig_01408_2240"), ("AY147841", "TSOL16_4602_T37M"), ("AY147842", "TSOL16_4602_T37M"),
                     ("AY147843", "TSOL16_4602_T37M")):
        r = one(gb[gb.accession.astype(str).str.startswith(acc + ".")], acc)
        extra = f"; 4615: {r.TSOL16_4615_syn}" if acc.startswith("AY1478") else ""
        K(f"r2read_genbank_{acc}", f"{r.mol_type}; {r.derived_class}; {col.split('_')[0]} state {r[col]}{extra}",
          f"GenBank {r.accession}: molecule type, class from its own qualifiers, and its state at the diagnostic site", src,
          f"accession == {r.accession}: mol_type, derived_class, {col}", "T. solium record", "text")
    # Zambia
    src = "r2_zambia_library_characterisation.tsv"
    z = T(src)
    bw = z[z.aligner.astype(str).str.startswith("bwa")]
    REG = [("TSOL18_unit_CDS_exons", "tsol18_cds_exons"), ("TSOL18_unit_introns", "tsol18_introns"), ("TSOL18_unit_non_genic", "tsol18_nongenic"),
           ("TSOL18_unit_end_4611_5363", "tsol18_unitend"), ("TSOL18_flank", "tsol18_flank"), ("TSOL16_CDS_exons", "tsol16_cds"),
           ("TSOL16_introns", "tsol16_introns"), ("TSOL16_contig_rest", "tsol16_rest"), ("Tso31_L012_gene", "tso31_L012"),
           ("rDNA_unit", "rdna"), ("mitochondrion", "mito")]
    for lib in ("SRR14668031", "SRR646564"):
        for reg, s in REG:
            r = one(bw[(bw.library == lib) & (bw.region_id == reg)], f"zambia {lib} {reg}")
            v_ = float(r.ratio_to_busco_cds_depth)
            K(f"r2read_zambia_ratio_{s}__{lib}", f"{v_:,.0f}" if v_ >= 100 else f(v_, 1 if v_ >= 2 else 2),
              f"depth of region {reg} / the library's own BUSCO-CDS depth (Zambia characterisation; Peru PE for comparison)",
              src, f"aligner startswith bwa, library == {lib}, region_id == {reg}: ratio_to_busco_cds_depth", LAB[lib], value_raw=raw(r.ratio_to_busco_cds_depth))
        b6 = bw[(bw.library == lib) & bw.region_id.astype(str).str.match(r"BUSCO_\d")].ratio_to_busco_cds_depth.astype(float)
        if len(b6) != 6:
            fail("six BUSCO genes")
        K(f"r2read_zambia_ratio_six_busco_genes__{lib}", rr(b6.min(), b6.max(), 1), "six random single-copy BUSCO genes / BUSCO-CDS depth (range)",
          src, f"aligner bwa, library == {lib}, region_id BUSCO_<id>: ratio_to_busco_cds_depth (min-max)", LAB[lib], "range")
        eg = bw[(bw.library == lib) & bw.region_id.astype(str).str.startswith("egg_expressed")].ratio_to_busco_cds_depth.astype(float)
        K(f"r2read_zambia_ratio_egg_expressed_genes__{lib}", " and ".join(f(e, 1) for e in sorted(eg)), "two egg-expressed genes / BUSCO-CDS depth",
          src, f"aligner bwa, library == {lib}, region_id startswith egg_expressed", LAB[lib], "text")
    r = one(bw[(bw.library == "SRR14668031") & (bw.region_id == "BUSCO_all_CDS")], "zambia busco")
    K("r2read_zambia_busco_cds_depth", f"{f(r.mean_depth_nodup, 2)}x", "Zambian genomic run SRR14668031: mean depth of all single-copy BUSCO CDS (duplicates excluded)",
      src, "aligner bwa, library == SRR14668031, region_id == BUSCO_all_CDS: mean_depth_nodup", LAB["SRR14668031"], value_raw=raw(r.mean_depth_nodup))
    for reg in ("TSOL18_unit_CDS_exons", "TSOL18_unit_introns", "TSOL18_unit_non_genic"):
        r = one(bw[(bw.library == "SRR14668031") & (bw.region_id == reg)], reg)
        K(f"r2read_zambia_unit_reads_{slug(reg)}", f"dup rate {f(r.dup_rate_markdup_flag, 2)}; {f(r.distinct_starts_per_record, 2)} distinct 5' starts per read; max {int(r.max_records_one_start)} reads at one start; median insert {int(float(r.median_insert))}; {f(r.mismatch_per_100_aligned, 2)} mismatches / 100 bp",
          f"Zambian genomic run, {reg}: duplicate-marked fraction, distinct 5' starts per read, largest pile-up at one start, median insert, divergence",
          src, f"aligner bwa, library == SRR14668031, region_id == {reg}", LAB["SRR14668031"], "text")
    for reg in ("BUSCO_all_CDS", "rDNA_unit"):
        r = one(bw[(bw.library == "SRR14668031") & (bw.region_id == reg)], reg)
        K(f"r2read_zambia_{slug(reg)}_reads", f"{f(r.distinct_starts_per_record, 2)} distinct starts per read; max {int(r.max_records_one_start)} at one start; median insert {f(r.median_insert, 1)}; {f(r.mismatch_per_100_aligned, 2)} mismatches / 100 bp",
          f"Zambian genomic run, {reg} (comparison)", src, f"aligner bwa, library == SRR14668031, region_id == {reg}", LAB["SRR14668031"], "text")
    sm = z[(z.row_type == "summary") & (z.library == "SRR14668031")]
    for rid, s in (("TSOL18 exon / intron depth ratio", "exon_intron_ratio"), ("TSOL18 unit end 4611-5363 / unit body (non-genic)", "unitend_over_body"),
                   ("median 100-bp bin ratio, unit body / flank", "bin_body_over_flank")):
        r = one(sm[sm.region_id == rid], rid)
        K(f"r2read_zambia_{s}", f(r.summary_value, 2), f"Zambian genomic run: {rid}", src, f"row_type == summary, library == SRR14668031, region_id == '{rid}': summary_value",
          LAB["SRR14668031"], value_raw=raw(r.summary_value))
    for lib in ("SRR646564",):
        for rid, s in (("TSOL18 exon / intron depth ratio", "exon_intron_ratio"), ("TSOL18 unit end 4611-5363 / unit body (non-genic)", "unitend_over_body")):
            r = one(z[(z.row_type == "summary") & (z.library == lib) & (z.region_id == rid)], rid)
            K(f"r2read_zambia_{s}__{lib}", f(r.summary_value, 2), f"comparison library: {rid}", src, f"row_type == summary, library == {lib}, region_id == '{rid}'",
              LAB[lib], value_raw=raw(r.summary_value))
    hs = z[z.aligner.astype(str).str.startswith("HISAT2 (gDNA")]
    ex = one(hs[(hs.library == "SRR14668031") & (hs.region_id == "TSOL18_unit_CDS_exons")], "hisat ex")
    bc = one(hs[(hs.library == "SRR14668031") & (hs.region_id == "BUSCO_all_CDS")], "hisat busco")
    K("r2read_zambia_spliced_exon_fragments", f"{int(ex.n_fragments_spliced)} of {int(ex.n_fragments_nodup)}; genome-wide BUSCO CDS spliced fraction {100 * float(bc.frac_fragments_spliced):.2f} %",
      "Zambian genomic run re-aligned with HISAT2 (first 100 nt): spliced TSOL18 exon fragments, and the spliced fraction in single-copy BUSCO CDS",
      src, "aligner startswith 'HISAT2 (gDNA', library SRR14668031, region_id TSOL18_unit_CDS_exons / BUSCO_all_CDS", LAB["SRR14668031"], "text")
    for lib in ("SRR14668032", "SRR14668033"):
        x = z[(z.library == lib) & z.aligner.astype(str).str.startswith("HISAT2 (egg")]
        r = one(x[x.region_id == "TSOL18_unit_CDS_exons"], f"egg {lib}")
        K(f"r2read_zambia_egg_spliced_frac_tsol18_exons__{lib}", f"{100 * float(r.frac_fragments_spliced):.0f} %",
          "egg RNA-seq library: fraction of TSOL18 exon fragments that are spliced", src,
          f"aligner startswith 'HISAT2 (egg', library == {lib}, region_id == TSOL18_unit_CDS_exons: frac_fragments_spliced", LAB[lib], value_raw=raw(r.frac_fragments_spliced))
        for reg, s in (("TSOL18_unit_CDS_exons", "exons"), ("TSOL18_unit_introns", "introns"), ("TSOL18_unit_non_genic", "nongenic"), ("TSOL18_flank", "flank")):
            r = one(x[x.region_id == reg], f"egg {lib} {reg}")
            K(f"r2read_zambia_egg_ratio_tsol18_{s}__{lib}", f(r.ratio_to_busco_cds_depth, 2 if float(r.ratio_to_busco_cds_depth) < 1 else 1),
              f"egg RNA-seq library: depth of {reg} / BUSCO-CDS depth (not usable for copy number)", src,
              f"aligner startswith 'HISAT2 (egg', library == {lib}, region_id == {reg}: ratio_to_busco_cds_depth", LAB[lib], value_raw=raw(r.ratio_to_busco_cds_depth))
    src = "r2_zambia_depth_bins_100bp.tsv"
    bn = T(src)
    zb = bn[(bn.library == "SRR14668031") & (bn.contig.astype(str).str.contains("01408"))]
    for reg in ("unit_body", "flank"):
        m = zb[zb.region == reg].ratio_to_busco_cds.astype(float).median()
        K(f"r2read_zambia_bins_median_{reg}", f(m, 1), f"Zambian genomic run: median 100-bp bin depth / BUSCO-CDS depth over TSOL18 {reg}",
          src, f"library == SRR14668031, contig_01408, region == {reg}: median ratio_to_busco_cds", LAB["SRR14668031"], "ok" + DER, value_raw=raw(m))
    for b in (5301, 5401):
        r = one(zb[zb.bin_start1 == b], f"bin {b}")
        K(f"r2read_zambia_bin_{b}_{int(r.bin_end)}", f(r.ratio_to_busco_cds, 1), "Zambian genomic run: 100-bp bin at the unit-flank boundary, depth / BUSCO-CDS depth",
          src, f"library == SRR14668031, contig_01408, bin_start1 == {b}: ratio_to_busco_cds", LAB["SRR14668031"], value_raw=raw(r.ratio_to_busco_cds))
    cs = T("collapsed_summary.tsv")
    r = one(cs[cs.sample_id == "SRR14668031"], "zambia baseline")
    K("r2read_zambia_module_baseline", f"{f(r.baseline_all, 2)}x", "Zambian genomic run: module depth baseline (median BUSCO-CDS depth, all alignments)",
      "collapsed_summary.tsv", "sample_id == SRR14668031: baseline_all", LAB["SRR14668031"], value_raw=raw(r.baseline_all))


# =====================================================================================================================
# E. Dosage on the final loci; k-mer concordance
# =====================================================================================================================
DCLS = [("all_OAF_88", "OAF (88 final loci)"), ("OAF_only_architecture", "OAF loci of OAF_only architecture"),
        ("OAF_mixed_architecture", "OAF loci of mixed architecture"), ("OAF_plus_generic_FnIII", "OAF_plus_generic_FnIII loci"),
        ("loci_in_OAF_oncA_mixed_genes", "loci inside the 3 OAF + oncA-like (mixed) genes"), ("oncA_like_38", "oncA-like (38 final loci)"),
        ("genes_orthogroups_ge10_tsol_nonfamily", "comparison: genes of orthogroups with >= 10 T. solium members, family excluded"),
        ("genes_all_WBPS_nonfamily", "comparison: all WBPS genes, family excluded"), ("tier_named_core", "named core loci"),
        ("tier_complete_models", "complete-model loci"), ("tier_modelled", "miniprot-modelled loci"), ("tier_orf_only_fragments", "ORF-only fragment loci"),
        ("OAF_round0_shared_66", "OAF loci shared with the round-0 list (66)"), ("OAF_r1_additions_22", "OAF loci added in round 1 (22)")]
RSETS = [("", "all loci", "all_loci"), ("|excl_repeat_ge0.5", "excluding loci with CDS repeat_frac >= 0.5", "excl_repeat_ge0_5"),
         ("|excl_any_repeat", "excluding every locus with a repeat-annotated base", "excl_any_repeat")]


def section_E():
    src = "family_dosage.tsv"
    fd = T(src)
    acr = fd[fd.sample_id == "ACROSS_LIBRARIES"]
    for cls, desc in DCLS:
        for suf, rdesc, rs in RSETS:
            x = acr[acr.group == cls + suf]
            if not len(x):
                continue
            r = one(x, cls + suf)
            sel = f"sample_id == ACROSS_LIBRARIES, group == '{cls + suf}'"
            K(f"r2read_dosage__{cls}__{rs}__n_loci", int(r.n_assembled_loci), f"number of loci / genes in class: {desc}, {rdesc}", src,
              sel + ": n_assembled_loci", "T. solium WBPS19 (freeze1)")
            K(f"r2read_dosage__{cls}__{rs}__five", rr(r.dosage_ratio_calibrated_min, r.dosage_ratio_calibrated_max, 2 if "|" in suf or cls.startswith(("OAF_only", "OAF_plus", "OAF_mixed|", "OAF_round", "OAF_r1")) else 1),
              f"sequence dosage relative to the assembled sequence (read depth over the CDS union, calibrated on matched single-copy BUSCO draws), {desc}, {rdesc}: min-max over the five interpretable libraries (a description of the libraries, not an interval)",
              src, sel + ": dosage_ratio_calibrated_min-dosage_ratio_calibrated_max", FIVE, "range",
              value_raw=raw(r.dosage_ratio_calibrated_min, r.dosage_ratio_calibrated_max))
            K(f"r2read_dosage__{cls}__{rs}__illumina", rr(r.dosage_ratio_calibrated_illumina_min, r.dosage_ratio_calibrated_illumina_max, 2 if "|" in suf or cls.startswith(("OAF_only", "OAF_plus", "OAF_round", "OAF_r1")) else 1),
              f"sequence dosage relative to the assembled sequence, {desc}, {rdesc}: min-max over the three Illumina libraries",
              src, sel + ": dosage_ratio_calibrated_illumina_min-_max", ILLS, "range",
              value_raw=raw(r.dosage_ratio_calibrated_illumina_min, r.dosage_ratio_calibrated_illumina_max))
            if suf == "" and cls in ("all_OAF_88", "oncA_like_38", "OAF_mixed_architecture", "genes_orthogroups_ge10_tsol_nonfamily", "tier_complete_models", "tier_modelled"):
                for lib in LIB5:
                    K(f"r2read_dosage__{cls}__all_loci__{lib}", f(r[f"dosage_ratio_calibrated_{lib}"], 2),
                      f"sequence dosage relative to the assembled sequence, {desc}, all loci, one library", src,
                      sel + f": dosage_ratio_calibrated_{lib}", LAB[lib], value_raw=raw(r[f"dosage_ratio_calibrated_{lib}"]))
                K(f"r2read_dosage__{cls}__all_loci__gene_equivalents_five", f"{f(r.gene_equivalents_median, 0)} ({rr(r.gene_equivalents_min, r.gene_equivalents_max, 0)}) vs assembled {f(r.assembled_gene_equivalents, 1)}",
                  f"read-implied sequence of {desc} in units of 513 bp (median CDS of the 15 complete round-1 OAF models; continuity measure; it does not count genes): median (min-max) over the five libraries vs the assembled value",
                  src, sel + ": gene_equivalents_median (min-max), assembled_gene_equivalents", FIVE, "text")
    for cls, d in (("all_OAF_88", "OAF"), ("oncA_like_38", "oncA-like")):
        a = one(acr[acr.group == cls], cls)
        b = one(acr[acr.group == "genes_orthogroups_ge10_tsol_nonfamily"], "ge10")
        dif = [float(a[f"dosage_ratio_calibrated_{l}"]) - float(b[f"dosage_ratio_calibrated_{l}"]) for l in LIB5]
        K(f"r2read_dosage__{cls}_minus_large_orthogroup_genes__five", rr(min(dif), max(dif), 1),
          f"{d} dosage minus dosage of the large-orthogroup comparison genes, per library (min-max over the five; positive in "
          f"{sum(x > 0 for x in dif)} of 5)", src, f"ACROSS_LIBRARIES rows {cls} and genes_orthogroups_ge10_tsol_nonfamily: dosage_ratio_calibrated_<lib> differences",
          FIVE, "range" + DER, value_raw=raw(*dif))
    mm = acr[acr.group.astype(str).str.startswith("multimap_group:r2mmg90_")]
    K("r2read_mmg_n_groups", len(mm), "multi-mapping groups among the 126 final loci (blastn >= 90 % over >= 70 bp)", src,
      "sample_id == ACROSS_LIBRARIES, group startswith 'multimap_group:r2mmg90_': count", "T. solium")
    K("r2read_mmg_n_loci", int(mm.n_assembled_loci.sum()), "final loci in multi-mapping groups", src,
      "same rows: sum n_assembled_loci", "T. solium", "ok" + DER)
    all5 = mm[mm.dosage_ratio_calibrated_min.astype(float) >= 1.5]
    illonly = mm[(mm.dosage_ratio_calibrated_min.astype(float) < 1.5) & (mm.dosage_ratio_calibrated_illumina_min.astype(float) >= 1.5)]
    rest = mm[mm.dosage_ratio_calibrated_illumina_min.astype(float) < 1.5]
    K("r2read_mmg_groups_ge1_5_all_five", len(all5), "multi-mapping groups whose group-sum dosage is >= 1.5x in all five interpretable libraries", src,
      "multimap_group rows: dosage_ratio_calibrated_min >= 1.5", FIVE, "ok" + DER)
    K("r2read_mmg_groups_ge1_5_illumina_only", ", ".join(g.split(":")[1] for g in illonly.group), "multi-mapping groups >= 1.5x in all three Illumina libraries but not all five",
      src, "multimap_group rows: min < 1.5 and illumina_min >= 1.5", ILLS, "set" + DER)
    K("r2read_mmg_groups_not_ge1_5", ", ".join(g.split(":")[1] for g in rest.group), "multi-mapping groups not >= 1.5x in every Illumina library", src,
      "multimap_group rows: illumina_min < 1.5", ILLS, "set" + DER)
    for g in ("r2mmg90_11", "r2mmg90_05", "r2mmg90_04"):
        r = one(mm[mm.group == f"multimap_group:{g}"], g)
        K(f"r2read_mmg_{g}_dosage_five", rr(r.dosage_ratio_calibrated_min, r.dosage_ratio_calibrated_max, 1),
          f"union-CDS dosage of multi-mapping group {g} ({int(r.n_assembled_loci)} loci), min-max over the five libraries", src,
          f"group == multimap_group:{g}: dosage_ratio_calibrated_min-max", FIVE, "range")
    # tiers
    src = "r2_family_loci_depth_summary.tsv"
    ds = T(src)
    cd = ds[ds.feature_type == "CDS_union"]
    for fam, s in (("OAF", "OAF"), ("oncA_like", "oncA_like")):
        x = cd[cd.family_class == fam]
        K(f"r2read_tier_{s}__n_loci", len(x), f"final {fam} loci with a CDS-union depth row", src, f"feature_type == CDS_union, family_class == {fam}: count", "T. solium")
        na = x[x.depth_tier == "not assessable individually"]
        K(f"r2read_tier_{s}__assessable", len(x) - len(na), f"{fam} loci assessable individually (own per-library tier)", src,
          f"feature_type == CDS_union, family_class == {fam}, depth_tier != 'not assessable individually': count", "T. solium", "ok" + DER)
        for tier, n in x.depth_tier.value_counts().sort_index().items():
            K(f"r2read_tier_{s}__{slug(tier)[:60]}", int(n), f"{fam} loci with depth tier '{tier}'", src,
              f"feature_type == CDS_union, family_class == {fam}, depth_tier == '{tier}': count", FIVE)
        nar = na.not_assessable_reason.astype(str)
        K(f"r2read_tier_{s}__not_assessable_mmg", int(nar.str.contains("multi-mapping").sum()), f"{fam} loci not assessable because member of a multi-mapping group",
          src, f"CDS_union, {fam}, not assessable, not_assessable_reason contains 'multi-mapping'", "T. solium")
        K(f"r2read_tier_{s}__not_assessable_also_lowmap", int((nar.str.contains("multi-mapping") & nar.str.contains("mappability")).sum()),
          f"{fam} loci not assessable that are ALSO below mappability 0.10 for a library's read length", src,
          f"CDS_union, {fam}, not assessable, reason contains 'multi-mapping' and 'mappability'", "T. solium")
        K(f"r2read_tier_{s}__not_assessable_also_contig_edge", int((nar.str.contains("multi-mapping") & nar.str.contains("contig edge")).sum()),
          f"{fam} loci not assessable that are ALSO > 50 % within 100 bp of a contig end", src,
          f"CDS_union, {fam}, not assessable, reason contains 'contig edge'", "T. solium")
    kd = cd[cd.kmer_vs_depth_discordant_any_illumina.astype(str) == "True"]
    K("r2read_kmer_depth_discordant_any_illumina", f"{len(kd)} of {len(cd)} ({(kd.family_class == 'OAF').sum()} OAF, {(kd.family_class == 'oncA_like').sum()} oncA-like)",
      "final family loci whose 25-mer estimate and depth ratio are discordant in at least one Illumina library", src,
      "feature_type == CDS_union: kmer_vs_depth_discordant_any_illumina == True", ILLS, "text" + DER)
    lt = T("r2_family_loci_depth.tsv")
    x = lt[lt.round1_same_blocks.astype(str) == "True"]
    md = (x.norm_all_gc - x.round1_norm_all_gc).abs().max()
    K("r2read_dosage_shared66_max_abs_diff_round1", f"{md:.4f} (at the 4-decimal precision of both stored columns; {x.locus.nunique()} loci)",
      "maximum |GC-corrected ratio now - round-1 ratio| over the loci shared with round 1 (same CDS blocks), all libraries",
      "r2_family_loci_depth.tsv", "round1_same_blocks == True: max |norm_all_gc - round1_norm_all_gc|", "six libraries", "text" + DER, value_raw=raw(md))
    # proportions and effect sizes
    src = "r2_family_dosage_classes.tsv"
    pc = T(src)
    PCL = [("all_OAF_88", "OAF (88)"), ("OAF_assessable_individually", "OAF loci assessable individually"), ("oncA_like_38", "oncA-like (38)"),
           ("genes_in_orthogroups_ge10_tsol_nonfamily", "genes of orthogroups >= 10 T. solium members, family excluded"),
           ("all_WBPS_genes_nonfamily", "all WBPS genes, family excluded")]
    for cls, desc in PCL:
        x = pc[(pc.class_name == cls) & (pc.measure == "proportion_ge1.5x")]
        vals = []
        for lib in LIB5 + ["all three Illumina", "all five interpretable"]:
            r = one(x[x.library_or_set == lib], f"prop {cls} {lib}")
            d = 1 if cls == "all_WBPS_genes_nonfamily" and lib.startswith("all") else 0
            K(f"r2read_prop_ge1_5__{cls}__{slug(lib)}", f"{100 * float(r.value):.{d}f} %",
              f"fraction of {desc} at >= 1.5x single-copy depth" + (f" in every library of the set '{lib}'" if lib.startswith("all") else ", one library"),
              src, f"class_name == {cls}, measure == proportion_ge1.5x, library_or_set == '{lib}': value", LAB.get(lib, lib), value_raw=raw(r.value))
            if lib in LIB5:
                vals.append(float(r.value))
        K(f"r2read_prop_ge1_5__{cls}__range_five", f"{100 * min(vals):.0f}-{100 * max(vals):.0f} %",
          f"fraction of {desc} at >= 1.5x single-copy depth, min-max over the five interpretable libraries", src,
          f"class_name == {cls}, measure == proportion_ge1.5x, library_or_set in five: value (min-max)", FIVE, "range" + DER, value_raw=raw(min(vals), max(vals)))
    for cls, ms, s in (("all_OAF_88", "ratio_of_proportions_vs_genes_in_orthogroups_ge10_tsol_nonfamily", "OAF_over_ge10"),
                       ("all_OAF_88", "risk_difference_vs_genes_in_orthogroups_ge10_tsol_nonfamily", "OAF_minus_ge10"),
                       ("all_OAF_88", "ratio_of_proportions_vs_all_WBPS_genes_nonfamily", "OAF_over_allgenes"),
                       ("oncA_like_38", "ratio_of_proportions_vs_genes_in_orthogroups_ge10_tsol_nonfamily", "oncA_over_ge10")):
        x = pc[(pc.class_name == cls) & (pc.measure == ms)]
        per = [float(one(x[x.library_or_set == l], l).value) for l in LIB5]
        K(f"r2read_effect_{s}__per_library", ", ".join(f(p, 2) for p in per),
          f"{ms.replace('_', ' ')} ({cls}), per library in the order {', '.join(LIB5)}", src,
          f"class_name == {cls}, measure == {ms}, library_or_set == <lib>: value", FIVE, "text", value_raw=raw(*per))
        K(f"r2read_effect_{s}__range_five", rr(min(per), max(per), 2 if s != "OAF_over_allgenes" else 1),
          f"{ms.replace('_', ' ')} ({cls}), min-max over the five libraries", src, f"same rows (min-max)", FIVE, "range" + DER)
        for st in ("all three Illumina", "all five interpretable"):
            r = one(x[x.library_or_set == st], st)
            K(f"r2read_effect_{s}__{slug(st)}", f"{f(r.value, 2)} ({rr(r.interval_lo, r.interval_hi, 2)})",
              f"{ms.replace('_', ' ')} ({cls}) for loci >= 1.5x in every library of '{st}' (interval = 2.5-97.5 % of 2000 cluster-bootstrap draws)",
              src, f"class_name == {cls}, measure == {ms}, library_or_set == '{st}': value (interval_lo-interval_hi)", st, value_raw=raw(r.value, r.interval_lo, r.interval_hi))
    r = one(pc[(pc.class_name == "all_OAF_88") & (pc.measure == "proportion_ge1.5x") & (pc.library_or_set == "SRR524725")], "nclus")
    K("r2read_effect_bootstrap_clusters_OAF", int(float(r.n_clusters)), "clusters of the OAF bootstrap (contigs joined by multi-mapping groups)",
      src, "class_name == all_OAF_88, proportion_ge1.5x: n_clusters", "T. solium")
    r = one(pc[(pc.class_name == "oncA_like_38") & (pc.measure == "proportion_ge1.5x") & (pc.library_or_set == "SRR524725")], "nclus2")
    K("r2read_effect_bootstrap_clusters_oncA", int(float(r.n_clusters)), "clusters of the oncA-like bootstrap", src,
      "class_name == oncA_like_38, proportion_ge1.5x: n_clusters", "T. solium")
    # k-mer vs depth concordance
    src = "r2_kmer_vs_depth_summary.tsv"
    kv = T(src)
    for lib in ILL3:
        for ls, s in (("all final family loci", "all"), ("family loci outside multi-mapping groups", "outside_mmg")):
            r = one(kv[(kv.run == lib) & (kv.feature == "CDS") & (kv.locus_set == ls)], f"kv {lib} {ls}")
            K(f"r2read_kmer_vs_depth__{s}__{lib}",
              f"median {f(r.median_kmer_over_depth, 2)} (IQR {rr(r.q25_kmer_over_depth, r.q75_kmer_over_depth, 2)}); rho {f(r.spearman_rho, 2)}; discordant {int(r.n_discordant)} of {int(r.n_loci)} ({100 * float(r.frac_discordant):.1f} %)",
              f"25-mer estimate / depth ratio over the CDS of the {ls}: median ratio (IQR), Spearman rho (effect size), loci discordant beyond both single-copy nulls",
              src, f"run == {lib}, feature == CDS, locus_set == '{ls}'", LAB[lib], "text",
              value_raw=raw(r.median_kmer_over_depth, r.spearman_rho, r.n_discordant, r.n_loci, r.frac_discordant))
    src = "r2_kmer_qc_tsol.tsv"
    kq = T(src)
    for lib in ILL3:
        r = one(kq[kq.run == lib], lib)
        K(f"r2read_kmer25_tsol_baseline_null__{lib}", f"baseline {int(r.baseline_kmer_count)}; per-gene null {rr(r.gene_null_q2_5, r.gene_null_q97_5, 2)}; GC fold {f(r.gc_fold_change_over_family_gc_range, 2)}; usable for species calls: {r.usable}",
          "T. solium 25-mer QC of the cross-species estimator (72): baseline, per-gene null 2.5-97.5 %, GC fold change (Q4 limit 0.67-1.5)",
          src, f"run == {lib}: baseline_kmer_count, gene_null_q2_5, gene_null_q97_5, gc_fold_change_over_family_gc_range, usable", LAB[lib], "text")
    src = "r2_kmer_copy_number_loci.tsv"
    kl = T(src)
    ANC = [("NAMED|TSOL18_unit_body", "tsol18_unit_body"), ("NAMED|TSOL16_contig_02541", "tsol16_contig"), ("LOCUS|tsol_wbps:L012|CDS", "tso31_L012_cds"),
           ("LOCUS|tsol_wbps:L011|CDS", "L011_cds"), ("LOCUS|tsol_wbps:L014|CDS", "L014_cds"), ("LOCUS|tsol_wbps:L047|CDS", "L047_cds"),
           ("LOCUS|tsol_wbps:L119|CDS", "L119_cds"), ("LOCUS|tsol_wbps:O185|CDS", "O185_cds"), ("NAMED|TSO45-type_O186_span", "O186_span"),
           ("LOCUS|tsol_wbps:L013|CDS", "L013_cds")]
    for tid, s in ANC:
        for lib in ILL3:
            r = one(kl[(kl.target_id == tid) & (kl.run == lib)], f"{tid} {lib}")
            K(f"r2read_kmer25_{s}__{lib}", f"{f(r.estimate, 2)} (depth {f(r.depth_ratio, 2)})",
              f"T. solium 25-mer estimate (72 estimator: read copies per haploid genome / per assembled copy) of {tid}, with the depth ratio of the same target beside it",
              src, f"target_id == '{tid}', run == {lib}: estimate (depth_ratio)", LAB[lib], value_raw=raw(r.estimate, r.depth_ratio))
    src = "r2_family_dosage_kmer_all_species.tsv"
    kd = T(src)
    for _, r in kd.iterrows():
        sub = "all_loci" if r.subset == "all loci" else ("excl_scaffold_end" if str(r.subset).startswith("excluding") else slug(r.subset))
        K(f"r2read_kmerdosage__{r.species}__{r.family_class}__{sub}__{r.run}", f"{f(r.sequence_dosage_rel_assembly, 2)} (null {rr(r.dosage_null_q2_5, r.dosage_null_q97_5, 2)}; {int(r.n_loci)} loci)",
          f"family sequence dosage relative to the assembly by 25-mers (72 definition: merged spans, length-weighted), {r.family_class}, {r.subset}; single-copy null 2.5-97.5 %"
          + ("" if str(r.run_usable) == "True" else "; run fails QC Q4 (values reported, not used for calls)"),
          src, f"species == {r.species}, run == {r.run}, family_class == {r.family_class}, subset == '{r.subset}'", f"{r.species} {r.run}", "text",
          value_raw=raw(r.sequence_dosage_rel_assembly, r.dosage_null_q2_5, r.dosage_null_q97_5))


# =====================================================================================================================
# F + G. Spectra, genome size, collapsed composition
# =====================================================================================================================
def section_F():
    src = "r2_kmer_spectrum_summary.tsv"
    sp = T(src)
    for _, r in sp.iterrows():
        lib = r.library
        L = LAB[lib]
        sel = f"library == {lib}"
        K(f"r2read_spec_reads_streamed__{lib}", f"{int(r.reads_streamed):,}", "reads streamed into the 21-mer count", src, sel + ": reads_streamed", L)
        K(f"r2read_spec_trough_peak__{lib}", f"{int(r.error_trough)} / {int(r.peak_lambda)}", "error trough / single-copy peak lambda of the 21-mer spectrum",
          src, sel + ": error_trough / peak_lambda", L, "text")
        K(f"r2read_spec_expected_lambda__{lib}", f"{f(r.expected_lambda_from_25mer_baseline, 1)} / {f(r.expected_lambda_from_depth_baseline_withdup, 1)}",
          "expected peak lambda from the BUSCO 25-mer baseline / from the depth baseline", src,
          sel + ": expected_lambda_from_25mer_baseline / expected_lambda_from_depth_baseline_withdup", L, "text")
        K(f"r2read_spec_half_peak_ratio__{lib}", f(r.h_half_over_h_peak, 2), "h(lambda/2) / h(lambda): no half-coverage peak when small",
          src, sel + ": h_half_over_h_peak", L, value_raw=raw(r.h_half_over_h_peak))
        for col, s, d in (("genome_size_excl_ctl_Mb_lambda_mode", "G_mode", "lambda = mode"), ("genome_size_excl_ctl_Mb_lambda_mean1x", "G_mean1x", "lambda = mean of the 1x peak"),
                          ("genome_size_excl_ctl_Mb_lambda_busco25", "G_busco", "lambda = BUSCO 25-mer value"),
                          ("genome_size_excl_ctl_le100x_Mb_lambda_mode", "G_le100x_mode", "without k-mers > 100 lambda, lambda = mode"),
                          ("genome_size_excl_ctl_le100x_Mb_lambda_busco25", "G_le100x_busco", "without k-mers > 100 lambda, lambda = BUSCO value"),
                          ("genome_size_all_Mb", "G_all_kmers", "with every k-mer (incl. mito / rDNA / PhiX), lambda = mode")):
            K(f"r2read_spec_{s}__{lib}", f"{f(r[col], 1)} Mb", f"model-free genome size from the 21-mer spectrum (k-mer mass >= trough / lambda, controls excluded unless stated), {d}",
              src, sel + f": {col}", L, value_raw=raw(r[col]))
        K(f"r2read_spec_mass_fracs__{lib}", " / ".join(f"{100 * float(r[c]):.0f}" for c in ("mass_frac_1x", "mass_frac_2x", "mass_frac_3x", "mass_frac_ge4x", "mass_frac_ge10x")) + " %",
          "fractions of the k-mer mass >= the trough at 1x / 2x / 3x / >= 4x / >= 10x lambda (incl. control k-mers)", src,
          sel + ": mass_frac_1x / 2x / 3x / ge4x / ge10x", L, "text")
        K(f"r2read_spec_ctl_mass__{lib}", f"{f(r.mito_mass_Mb_equiv, 1)} / {f(r.rdna_mass_Mb_equiv, 1)} / {f(r.phix_mass_Mb_equiv, 1)}",
          "mito / rDNA / PhiX k-mer mass (Mb-equivalents)", src, sel + ": mito_mass_Mb_equiv / rdna_mass_Mb_equiv / phix_mass_Mb_equiv", L, "text")
        K(f"r2read_spec_asm_unique_absent_1x_ge1_5x__{lib}", f"{100 * float(r.asm_unique_kmers_frac_absent):.1f} / {100 * float(r.asm_unique_kmers_frac_1x):.1f} / {100 * float(r.asm_unique_kmers_frac_ge1_5x):.1f} %",
          "21-mers present once in the assembly: absent from the reads / at ~1x / at >= 1.5x of the single-copy peak", src,
          sel + ": asm_unique_kmers_frac_absent / _1x / _ge1_5x", L, "text")
        K(f"r2read_spec_mass_absent_from_assembly__{lib}", f"{f(r.mass_absent_from_assembly_Mb_equiv, 1)} Mb-equivalents ({100 * float(r.mass_absent_from_assembly_frac):.1f} %)",
          "read 21-mer mass absent from the assembly (PhiX removed; an upper bound of unassembled sequence)", src,
          sel + ": mass_absent_from_assembly_Mb_equiv (mass_absent_from_assembly_frac)", L, "text",
          value_raw=raw(r.mass_absent_from_assembly_Mb_equiv, r.mass_absent_from_assembly_frac))
        K(f"r2read_spec_distinct_absent_ge_half_lambda__{lib}", f"{f(r.distinct_absent_from_assembly_ge_half_lambda_Mb, 1)} Mb",
          "distinct read 21-mers at >= 0.5 lambda not in the assembly", src, sel + ": distinct_absent_from_assembly_ge_half_lambda_Mb", L)
        K(f"r2read_depth_implied_genome__{lib}", f"{f(r.depth_implied_nuclear_Mb_gc, 1)} Mb", "read-depth-implied nuclear genome size of the same library (assembled sequence only)",
          src, sel + ": depth_implied_nuclear_Mb_gc", L, value_raw=raw(r.depth_implied_nuclear_Mb_gc))
        K(f"r2read_depth_frac_assembly_ge1_5__{lib}", f"{100 * float(r.depth_frac_assembly_ge1_5):.1f} %", "fraction of the assembly at >= 1.5x by depth (1-kb windows), same library",
          src, sel + ": depth_frac_assembly_ge1_5", L)
        K(f"r2read_spec_pig_upper_bound__{lib}", f"{100 * float(r.frac_all_pig_reads):.2f} %; {float(r.pig_coverage_x):.2g}x; <= {f(r.pig_upper_bound_Mb_equiv, 2)} Mb",
          "pig reads: share, coverage, upper bound of their effect on G", src, sel + ": frac_all_pig_reads, pig_coverage_x, pig_upper_bound_Mb_equiv", L, "text")
    src = "r2_genomescope_fits.tsv"
    gs = T(src)
    for _, r in gs.iterrows():
        lib, p = r.library, int(r.ploidy)
        het = f"; heterozygosity {rr(r.heterozygosity_min, r.heterozygosity_max, 2)} % (GenomeScope prints percent)" if p == 2 else ""
        K(f"r2read_genomescope_p{p}__{lib}",
          f"fit {f(r.model_fit_pct_min, 1)} / {f(r.model_fit_pct_max, 1)} %; kmercov {f(r.kmercov, 1)}; haploid length {rr(r.haploid_length_Mb_min, r.haploid_length_Mb_max, 1)} Mb{het}; repeat {100 * float(r.repeat_fraction_min):.0f} %; error {rr(r.error_rate_pct_min, r.error_rate_pct_max, 2)} %; {r.status}",
          f"GenomeScope2 ploidy {p} (model fit whole / fitted range, kmercov, haploid length, heterozygosity, repeat fraction, read error rate). "
          + ("Usable: yes (full run, ~80x)." if lib == "SRR646564" else ("Usable: quote only with the GC / low-coverage caveat." if lib == "SRR524725" else "Usable: no (fit failed in substance at 11x).")),
          src, f"library == {lib}, ploidy == {p}", LAB[lib], "text")
    src = "r2_read_vs_assembly_spectrum.tsv"
    ra = T(src)
    for lib in ra.library.unique():
        x = ra[(ra.library == lib) & ra.assembly_copy_class.astype(str).str.startswith("1 ")]
        vals = []
        for cl in ("~1x", "~2x", "~3x", ">= 4x", "all >= 1.5x", "absent"):
            r = one(x[x.read_multiplicity_class.astype(str).str.startswith(cl)], f"{lib} {cl}")
            vals.append(100 * float(r.fraction_of_class))
        K(f"r2read_readvsasm_single_copy_asm_kmers__{lib}", " / ".join(f"{v:.1f}" for v in vals) + " %",
          "21-mers present once in the WBPS19 assembly (control k-mers excluded): fraction at ~1x / ~2x / ~3x / >= 4x / >= 1.5x of the single-copy peak / absent from the reads",
          src, f"library == {lib}, assembly_copy_class startswith '1 ', read_multiplicity_class: fraction_of_class", LAB[lib], "text", value_raw=raw(*vals))
        for ac, s in (("2", "twice"), (">= 3", "ge3")):
            r = one(ra[(ra.library == lib) & (ra.assembly_copy_class.astype(str) == ac) & ra.read_multiplicity_class.astype(str).str.startswith("all >= 1.5x")], f"{lib} {ac}")
            K(f"r2read_readvsasm_asm_{s}_kmers_ge1_5x__{lib}", f"{100 * float(r.fraction_of_class):.1f} %", f"21-mers present {ac} times in the assembly: fraction at >= 1.5x of the peak",
              src, f"library == {lib}, assembly_copy_class == '{ac}', read_multiplicity_class startswith 'all >= 1.5x'", LAB[lib], value_raw=raw(r.fraction_of_class))
    cs = T("collapsed_summary.tsv")
    a = cs.assembly_Mb_WBPS.unique()
    if len(a) != 1:
        fail("assembly size not unique")
    K("r2read_assembly_size_Mb", f(a[0], 1), "WBPS19 T. solium assembly size (Mb)", "collapsed_summary.tsv", "assembly_Mb_WBPS (identical in every row)", "T. solium WBPS19")
    ok = cs[cs.sample_id.isin(LIB5)]
    K("r2read_depth_implied_genome_five", f"{ok.read_implied_nuclear_Mb_gc.min():.0f}-{ok.read_implied_nuclear_Mb_gc.max():.0f} Mb",
      "read-depth-implied nuclear genome size (assembled sequence only), min-max over the five interpretable libraries",
      "collapsed_summary.tsv", "sample_id in five: read_implied_nuclear_Mb_gc (min-max)", FIVE, "range", supersedes="readcn_read_implied_genome_mb")
    K("r2read_frac_assembly_ge1_5_five", f"{100 * ok['frac_assembly_ge1.5'].min():.1f}-{100 * ok['frac_assembly_ge1.5'].max():.1f} %",
      "fraction of the assembly at >= 1.5x single-copy depth (1-kb windows), min-max over the five interpretable libraries",
      "collapsed_summary.tsv", "sample_id in five: frac_assembly_ge1.5 (min-max)", FIVE, "range", supersedes="readcn_genome_frac_ge1_5")
    # G. composition
    src = "r2_collapsed_composition.tsv"
    cc = T(src)
    c5 = cc[cc.sample_id.isin(LIB5)]
    tot = c5[c5.annotation_class.astype(str).str.startswith("TOTAL")]
    for col, s, d in (("Mb_ge1_5", "Mb_ge1_5", "Mb at >= 1.5x"), ("Mb_implied_by_depth", "Mb_implied", "Mb implied by depth"),
                      ("excess_Mb_ge1_5", "excess_Mb", "excess Mb (sum of ratio - 1 over sequence >= 1.5x)")):
        v = tot[col].astype(float)
        K(f"r2read_collapsed_total_{s}", rr(v.min(), v.max(), 1), f"collapsed sequence, all used windows: {d}, min-max over five libraries", src,
          f"annotation_class startswith TOTAL, sample_id in five: {col}", FIVE, "range")
    K("r2read_collapsed_used_windows_Mb", f(one(tot.drop_duplicates("Mb_in_class"), "tot").Mb_in_class, 1), "assembly sequence in used 1-kb windows (Mb)", src,
      "annotation_class startswith TOTAL: Mb_in_class", "T. solium WBPS19")
    exc = c5[(c5.exclusive.astype(str) == "True") & ~c5.annotation_class.astype(str).str.startswith("TOTAL")]
    for cls in cc.annotation_class.unique():
        if str(cls).startswith("TOTAL"):
            continue
        x = c5[c5.annotation_class == cls]
        mb = x.Mb_in_class.astype(float).unique()
        dmb = 1 if mb[0] >= 1 else 3

        def ad(v):
            return 1 if v.max() >= 10 else (2 if v.max() >= 0.1 else 3)
        a1 = x.Mb_ge1_5.astype(float)
        a2 = 100 * x.share_of_assembly_ge1_5.astype(float)
        a3 = x.Mb_implied_by_depth_ge1_5.astype(float)
        a4 = 100 * x.share_of_genome_excess_ge1_5.astype(float)
        a5 = 100 * x.frac_of_class_ge1_5.astype(float)
        pd_ = 1 if a2.max() < 3 else 0
        pe = 1 if a4.max() < 3 else 0
        K(f"r2read_composition__{cls}",
          f"{f(mb[0], dmb)} Mb in class; {rr(a1.min(), a1.max(), ad(a1))} Mb at >= 1.5x ({a5.min():.0f}-{a5.max():.0f} % of the class); share of the >= 1.5x sequence {rr(a2.min(), a2.max(), pd_)} %; implied {rr(a3.min(), a3.max(), ad(a3))} Mb; share of the excess {rr(a4.min(), a4.max(), pe)} %",
          f"composition of the collapsed sequence, class '{cls}' ({'exclusive' if str(x.exclusive.iloc[0]) == 'True' else 'non-exclusive'}): Mb in class; Mb >= 1.5x; fraction of the class at >= 1.5x; share of all sequence >= 1.5x; Mb implied by depth for that part; share of the genome excess (ranges over five libraries)",
          src, f"annotation_class == {cls}, sample_id in five: Mb_in_class, Mb_ge1_5, frac_of_class_ge1_5, share_of_assembly_ge1_5, Mb_implied_by_depth_ge1_5, share_of_genome_excess_ge1_5",
          FIVE, "text")
    sh = exc.groupby(["sample_id", exc.annotation_class.isin(["unannotated", "softmasked_repeat"])])[["share_of_assembly_ge1_5", "share_of_genome_excess_ge1_5"]].sum().reset_index()
    ng = sh[sh.annotation_class]
    K("r2read_composition_nongenic_share", f"{100 * ng.share_of_assembly_ge1_5.min():.0f}-{100 * ng.share_of_assembly_ge1_5.max():.0f} % of the >= 1.5x sequence; {100 * ng.share_of_genome_excess_ge1_5.min():.0f}-{100 * ng.share_of_genome_excess_ge1_5.max():.0f} % of the excess",
      "unannotated + soft-masked repeat classes together (ranges over five libraries)", src, "exclusive classes unannotated + softmasked_repeat: sum of shares per library (min-max)",
      FIVE, "text" + DER)
    gen = exc[exc.annotation_class.astype(str).str.startswith(("genes_", "TE_Pfam", "OAF_loci", "oncA_like_loci"))].groupby("sample_id").share_of_assembly_ge1_5.sum()
    fam = exc[exc.annotation_class.isin(["OAF_loci", "oncA_like_loci"])].groupby("sample_id").share_of_assembly_ge1_5.sum()
    K("r2read_composition_genes_share", f"{100 * gen.min():.0f}-{100 * gen.max():.0f} % (family classes {100 * fam.min():.1f}-{100 * fam.max():.1f} %)",
      "gene classes (incl. TE-domain genes and the two family classes) as share of the sequence at >= 1.5x; the two family classes alone in brackets",
      src, "exclusive gene classes: sum share_of_assembly_ge1_5 per library (min-max)", FIVE, "text" + DER)


# =====================================================================================================================
# H + I. Cross-species unit, T. multiceps long reads and reconciliation
# =====================================================================================================================
def section_H():
    src = "r2_xsp_18K_tsol_vs_tmul_alignments.tsv"
    al = T(src)
    r = one(al[(al["query"] == "tsol_unit_1-5363") & al.scope.astype(str).str.startswith("referee") & (al.tp == "P")], "minimap2 primary")
    K("r2read_xsp_unit_identity_minimap2", f"{f(r.identity, 4)} over {int(r.aln_columns):,} columns (T. solium {int(r.q_start)}-{int(r.q_end)})",
      "identity (matching columns / all alignment columns) of the T. solium unit to a complete T. multiceps array unit, minimap2 asm20",
      src, "query == tsol_unit_1-5363, scope referee region, tp == P: identity, aln_columns, q_start-q_end", "T. solium vs T. multiceps", "text", value_raw=raw(r.identity))
    b = al[(al["query"] == "tsol_unit_1-5363") & (al.method.astype(str).str.startswith("blastn")) & (al.t_start == 18184034)]
    r = one(b, "blastn A1-2")
    K("r2read_xsp_unit_identity_blastn", f"{f(r.identity, 4)} over {int(r.aln_columns):,} columns (T. solium {int(r.q_start)}-{int(r.q_end)})",
      "identity of the T. solium unit to T. multiceps unit A1-2, blastn megablast", src,
      "query == tsol_unit_1-5363, method blastn, t_start == 18184034", "T. solium vs T. multiceps", "text", value_raw=raw(r.identity))
    n = al[(al["query"] == "tsol_unit_1-5363") & al.scope.astype(str).str.startswith("referee") & (al.method == "minimap2")]
    K("r2read_xsp_tmul_array_hits_referee_region", len(n), "minimap2 hits of the T. solium unit in the referee's 100-kb T. multiceps region (array hits)",
      src, "query == tsol_unit_1-5363, scope startswith referee, method minimap2: count", "T. multiceps")
    fl = al[(al["query"] == "tsol_flank_5364-18098") & (al.method == "minimap2")]
    r = one(fl[fl.scope.astype(str).str.startswith("referee")], "flank referee")
    K("r2read_xsp_flank_inner_direct", f"LG5:{int(r.t_start):,}-{int(r.t_end):,} ({r.strand}); {f(r.identity, 4)} over {int(r.aln_columns):,} columns; MAPQ {int(r.mapq)}",
      "T. solium flank aligned once in the referee region: inner copy (spacer right after arm 1), direct", src,
      "query == tsol_flank_5364-18098, scope referee, method minimap2", "T. solium vs T. multiceps", "text", value_raw=raw(r.identity))
    r = one(fl[(fl.scope == "whole_genome") & (fl.preset.astype(str).str.contains("-N 50")) & (fl.t_start == 18159675)], "outer inverted")
    K("r2read_xsp_flank_outer_inverted", f"LG5:{int(r.t_start):,}-{int(r.t_end):,} ({r.strand}); {f(r.identity, 3)} over {int(r.aln_columns):,} columns",
      "T. solium flank, genome-wide: inverted copy left of arm 1 (outer R)", src, "query flank, scope whole_genome, preset -N 50, t_start == 18159675",
      "T. solium vs T. multiceps", "text", value_raw=raw(r.identity))
    x1 = fl[(fl.scope == "whole_genome") & fl.preset.astype(str).str.contains("-N 100") & fl.t_start.between(15440000, 15470000)]
    K("r2read_xsp_flank_after_X1", "; ".join(f"{f(rr_.identity, 3)} over {int(rr_.aln_columns):,}" for _, rr_ in x1.sort_values("t_start").iterrows()),
      "T. solium flank, genome-wide: copies downstream of the single unit X1 (L357)", src, "query flank, whole_genome, -N 100, t_start 15.44-15.47 Mb", "T. multiceps", "text")
    ar0 = T("r2_xsp_18K_architecture_comparison.tsv")
    r = one(ar0[(ar0.species == "T. multiceps") & (ar0.segment_type == "unit A1-2")], "A1-2")
    K("r2read_xsp_unit_length_tmul_bp", f"{int(r.length):,}", "length of the T. multiceps reference unit (A1-2; period of arm 1)", "r2_xsp_18K_architecture_comparison.tsv",
      "species == T. multiceps, segment_type == 'unit A1-2': length", "T. multiceps")
    src = "r2_xsp_18K_tmul_units.tsv"
    un = T(src)
    a1 = un[un.unit_id.isin(["A1-3", "A1-4", "A1-5", "A1-2"])].period_to_left_neighbour.dropna().astype(float)
    a2 = un[un.unit_id.isin(["A2-4", "A2-3", "A2-2", "A2-1"])].set_index("unit_id").loc[["A2-4", "A2-3", "A2-2", "A2-1"]].period_to_left_neighbour.astype(float)
    K("r2read_xsp_tmul_period_arm1", ", ".join(f"{int(v):,}" for v in a1), "T. multiceps unit period in arm 1 (difference of reference-unit position 3,000 projections)",
      src, "unit_id in A1-2..A1-5: period_to_left_neighbour", "T. multiceps", "set")
    K("r2read_xsp_tmul_period_arm2", ", ".join(f"{int(v):,}" for v in a2), "T. multiceps unit period in arm 2 (A2-4, A2-3, A2-2, A2-1)", src,
      "unit_id in A2-4..A2-1: period_to_left_neighbour", "T. multiceps", "set")
    K("r2read_xsp_tmul_unit_ids", ", ".join(f"{u_} ({c_})" for u_, c_ in zip(un.unit_id, un.complete)), "T. multiceps unit copies (complete yes / partial)",
      src, "unit_id, complete", "T. multiceps", "text")
    src = "r2_xsp_18K_tmul_unit_pairs.tsv"
    up = T(src)
    for comp, s in (("within arm 1", "within_arm1"), ("within arm 2", "within_arm2"), ("arm 1 vs arm 2", "between_arms")):
        v = up[up.comparison == comp].identity.astype(float)
        K(f"r2read_xsp_tmul_unit_identity_{s}", rr(v.min(), v.max(), 5), f"identity between T. multiceps array units, {comp} (blastn best same-orientation HSP)",
          src, f"comparison == '{comp}': identity (min-max)", "T. multiceps", "range")
    src = "r2_xsp_18K_dotplot_segments.tsv"
    dp = T(src)
    for ts, tt, s, d in ((18180142, 18229660, "mirror", "arm 1 vs arm 2 in mirror register"), (18234748, 18178839, "shifted", "arms shifted by one unit")):
        r = one(dp[(dp.q_start == ts) & (dp.t_start == tt) & (dp.aln_len == dp[(dp.q_start == ts) & (dp.t_start == tt)].aln_len.max())], s)
        K(f"r2read_xsp_tmul_arm_alignment_{s}", f"{f(r.identity, 5)} over {int(r.aln_len):,} columns", f"T. multiceps {d} (self dot-plot segment)",
          src, f"q_start == {ts}, t_start == {tt}, longest aln_len: identity, aln_len", "T. multiceps", "text", value_raw=raw(r.identity))
    src = "r2_tmul_array_arm_differences.tsv"
    ad = T(src)
    K("r2read_xsp_tmul_arm_difference_events", f"{len(ad)} ({ad.segment.astype(str).str.contains('unit').sum()} in units, {(~ad.segment.astype(str).str.contains('unit')).sum()} in the non-unit J segment)",
      "difference events of the arm-1 / arm-2 mirror-register alignment and where they lie", src, "count of rows; segment contains 'unit'", "T. multiceps", "text" + DER)
    src = "r2_xsp_18K_breakpoints_in_tmul.tsv"
    bp = T(src)
    K("r2read_xsp_breakpoints_table_rows", len(bp), "projections of the T. solium breakpoints onto T. multiceps (rows; details in the table)", src, "count of rows", "T. solium -> T. multiceps")
    src = "r2_xsp_18K_tsol_self_hits.tsv"
    sh = T(src)
    K("r2read_xsp_tsol_self_hits", len(sh), "off-diagonal self hits of contig_01408 (no internal repeat of the unit)", src, "count of rows", "T. solium")
    src = "r2_xsp_18K_architecture_comparison.tsv"
    ar = T(src)
    cmp_ = ar[ar.species == "comparison"].set_index("segment_order")
    tx = str(cmp_.loc[4, "note"])
    m = re.search(r"T\. multiceps J (\d+) bp \(inner.*?J_left (\d+) bp; T\. saginata \S+ \((\d+) bp\): (\d+) bp aligned to the T\. multiceps J at ([0-9.]+);.*?T\. asiatica Scaffold01640:\S+ \((\d+) bp\): (\d+) bp aligned to the T\. multiceps J at ([0-9.]+); T\. asiatica Scaffold00375:\S+ \((\d+) bp\): (\d+) bp aligned to the T\. multiceps J at ([0-9.]+); T\. solium contig_01408:\S+ \((\d+) bp.*?\((0\.\d+), (\d+) bp\)", tx)
    if not m:
        fail("architecture J text not parsed")
    g = m.groups()
    K("r2read_xsp_J_lengths", f"T. multiceps {g[0]} bp (J_left {g[1]}); T. saginata {g[2]} bp ({g[4]} to the T. multiceps J); T. asiatica {g[8]} bp on Scaffold00375 ({g[10]}) and {g[5]} bp to the end of Scaffold01640 ({g[7]}); T. solium {g[11]} bp",
      "length of the non-unit segment J between unit end and flank homology in each species (identity to the T. multiceps J)",
      src, "species == comparison, segment_order == 4: note (parsed)", "T. multiceps, T. saginata, T. asiatica, T. solium", "text")
    K("r2read_xsp_J_tsol_homology", f"{g[12]} over {g[13]} bp", "T. solium 965-bp segment between unit end and R-homologous flank vs the unit-proximal part of J",
      src, "species == comparison, segment_order == 4: note (parsed)", "T. solium vs T. multiceps", "text")
    tx = str(cmp_.loc[2, "note"])
    m = re.search(r"X4\|A1-1: inverted partial from ([\d,]+) \(T\. solium (\d+)\) \| (\d+)-bp linker \| direct from (\d+).*?X2\|X3.*?inverted partial from ([\d,]+) \(T\. solium (\d+)\) \| direct from (\d+).*?Scaffold01640: inverted partial from ([\d,]+) \(T\. multiceps frame; T\. solium (\d+)\).*?\| (\d+) bp \| direct from (\d+) \(T\. solium (\d+)\)", tx)
    if not m:
        fail("architecture breakpoint text not parsed")
    g = m.groups()
    K("r2read_xsp_breakpoints_per_species",
      f"T. solium inverted ends from 4,611 and 5,062; T. multiceps X4|A1-1 {g[1]} | {g[2]}-bp linker | {g[3]}; T. multiceps X2|X3 {g[5]} | {g[6]}; T. asiatica Scaffold01640 {g[8]} | {g[9]} bp | {g[11]} (T. solium frame)",
      "inversion breakpoints at the array (T. solium frame): the X4-type junction is shared by T. multiceps and T. asiatica; the T. solium breakpoints differ",
      src, "species == comparison, segment_order == 2: note (parsed); T. solium values from the model segments 4 and 8", "four species", "text")
    for spc, seg, s in (("T. solium", 4, "tsol_partial_4611"), ("T. solium", 8, "tsol_partial_5062")):
        r = one(ar[(ar.species == spc) & (ar.segment_order == seg)], s)
        K(f"r2read_xsp_{s}", f"{int(r.start):,}-{int(r.end):,}", f"T. solium partial unit end ({r.segment_type})", src, f"species == {spc}, segment_order == {seg}: start-end",
          "T. solium", "text")
    # unit hits per genome
    src = "r2_xsp_18K_unit_summary.tsv"
    us = T(src)
    for _, r in us.iterrows():
        K(f"r2read_xsp_unit_hits__{r.genome}",
          f"{int(r.unit_hits_minimap2)} hits ({int(r.unit_length_hits)} unit-length); identity {r.unit_identity_range if isinstance(r.unit_identity_range, str) else 'NA'}; dc-megablast {int(r.unit_hits_blastn_dcmegablast)} segments, identity {r.dcmegablast_identity_range if isinstance(r.dcmegablast_identity_range, str) else 'NA'}",
          f"18K unit hits in {r.species} ({r.genome}): minimap2 asm20 hits >= 200 columns, unit-length hits, identity range; dc-megablast segments and identity",
          src, f"genome == {r.genome}: unit_hits_minimap2, unit_length_hits, unit_identity_range, unit_hits_blastn_dcmegablast, dcmegablast_identity_range",
          r.species, "text")
    K("r2read_xsp_unit_hits_n_genomes", len(us), "genomes searched for the 18K unit (incl. four T. solium assemblies)", src, "count of rows", "13 assemblies")
    # digest
    src = "r2_tsol18_unit_insilico_digest.tsv"
    dg = T(src)
    ts = dg[dg.sequence.astype(str).str.startswith("tsol")]
    c = ts.cuts_per_unit.astype(int)
    K("r2read_digest_n_enzymes", len(ts), "common 6-bp cutters digested in silico", src, "sequence startswith tsol: count", "T. solium unit")
    K("r2read_digest_cut_once", f"{(c == 1).sum()} ({', '.join(ts[c == 1].enzyme)})", "enzymes cutting the T. solium unit exactly once (one 5,363-bp band carrying the whole CDS)",
      src, "sequence tsol, cuts_per_unit == 1", "T. solium unit", "text")
    K("r2read_digest_no_cut", int((c == 0).sum()), "enzymes not cutting the T. solium unit", src, "sequence tsol, cuts_per_unit == 0: count", "T. solium unit")
    K("r2read_digest_cut_2_4", int((c >= 2).sum()), "enzymes cutting the T. solium unit 2-4 times", src, "sequence tsol, cuts_per_unit >= 2: count", "T. solium unit")
    for e in ("BamHI", "PstI", "EcoRV", "PvuII"):
        r = one(ts[ts.enzyme == e], e)
        K(f"r2read_digest_{e}", f"cuts {int(r.cuts_per_unit)}; fragments {r.tandem_fragment_sizes_bp}; array-end fragment {r.array_end_fragment_bp} bp",
          f"{e}: cuts per unit, fragments of a head-to-tail array, fragment from the last cut in the last unit into the flank", src,
          f"sequence tsol, enzyme == {e}", "T. solium unit", "text")
    tm = dg[dg.sequence.astype(str).str.startswith("tmul")].set_index("enzyme")
    K("r2read_digest_tmul_EcoRI_HindIII", f"{int(tm.loc['EcoRI', 'cuts_per_unit'])} and {int(tm.loc['HindIII', 'cuts_per_unit'])}",
      "cuts of EcoRI and HindIII in the T. multiceps unit (neither cuts the T. solium unit)", src, "sequence tmul, enzyme in (EcoRI, HindIII): cuts_per_unit", "T. multiceps unit", "text")


def section_I():
    src = "r2_tmul_pacbio_read_stats.tsv"
    rs = T(src)
    r = one(rs[rs.run == "all"], "pacbio all")
    K("r2read_tmul_pacbio_reads", f"{int(r.n_reads):,} subreads; {float(r.total_bases) / 1e9:.2f} Gb; {f(r.coverage_x_of_assembly, 1)}x; N50 {int(r.n50):,}; max {int(r.max_len):,}; {100 * float(r.frac_mapped):.1f} % mapped",
      "T. multiceps PacBio Sequel subreads SRR6902695-97: reads, bases, coverage of the 240.6-Mb assembly, N50, longest, fraction mapped",
      src, "run == all", "T. multiceps SRR6902695-97", "text")
    K("r2read_tmul_pacbio_consecutive_spot_test", f"{int(r.iloc[16]):,} of {int(r.iloc[15]):,} consecutive pairs overlap on opposite strands vs {int(r.iloc[19]):,} of {int(r.iloc[18]):,} pairs 1,000 spots apart",
      "subread test: consecutive spots behave as subreads of one ZMW", src, "run == all: consecutive-pair columns 16-20", "T. multiceps PacBio", "text")
    src = "r2_tmul_pacbio_array_summary.tsv"
    sm = T(src).set_index("key").value
    for k, s, d in (("baseline_depth_busco_mq0", "baseline_depth", "PacBio depth baseline (single-copy BUSCO genes, MAPQ >= 0)"),
                    ("unit_reads", "unit_reads", "reads carrying a T. multiceps unit-probe hit"), ("unit_molecules", "unit_molecules", "molecules (consecutive subreads of one ZMW) carrying a unit hit"),
                    ("unit_hits_total", "unit_hits", "unit hits on reads"), ("units_per_read_distribution", "units_per_read", "units per read (n units : reads)"),
                    ("max_head_to_tail_distribution", "longest_chain_distribution", "longest head-to-tail chain per read (units : reads)"),
                    ("reads_ge3_head_to_tail", "reads_ge3_HT", "reads with >= 3 head-to-tail units"), ("molecules_ge3_head_to_tail", "molecules_ge3_HT", "molecules with >= 3 head-to-tail units"),
                    ("max_head_to_tail_units_one_read", "longest_run", "longest head-to-tail run on one read (units, truncated terminal units counted)"),
                    ("molecules_with_6_head_to_tail_units", "molecules_with_6", "molecules carrying the longest run"),
                    ("period_on_reads_median", "period_raw", "unit period on raw reads (median)"), ("period_on_reads_calibrated_median", "period_calibrated", "unit period after the raw-read insertion correction"),
                    ("cn_unit_probe", "cn_all_unitlike", "all unit-like copies, median probe coverage / control median"), ("cn_unit_probe_range", "cn_all_unitlike_range", "its control-null range"),
                    ("cn_tsol_probe", "cn_tsol_probe", "T. solium probe on the baited reads"),
                    ("cn_array_from_segment_200_1200", "cn_array_seg200_1200", "array units after subtracting single non-array copies, probe segment 200-1,200"),
                    ("cn_array_from_segment_1300_3700", "cn_array_seg1300_3700", "array units, probe segment 1,300-3,700"),
                    ("cn_array_from_segment_3800_5300", "cn_array_seg3800_5300", "array units, probe segment 3,800-5,300"),
                    ("cn_unit_probe_null_minmax", "cn_null_minmax", "spread of the 40 single-copy control windows (min-max)"),
                    ("jtype_reads_J_arm1", "J_arm1_reads", "reads whose inner J segment types as the assembled J_arm1 allele"),
                    ("jtype_reads_J_arm2", "J_arm2_reads", "reads typing as J_arm2"), ("jtype_reads_J_left", "J_left_reads", "reads typing as J_left"),
                    ("arm_diff_reads_total_arm2allele_mq1", "armdiff_read_bases_arm2", "read bases carrying the arm-2 allele at the arm-difference SNV sites (MAPQ >= 1)"),
                    ("arm_diff_reads_total_arm1allele_mq1", "armdiff_read_bases_arm1", "read bases carrying the arm-1 allele"),
                    ("arm_diff_SNV_sites_assessed", "armdiff_sites", "arm-difference SNV sites assessed"),
                    ("arm_diff_SNV_majority_arm2allele_at_arm1pos_mq1", "armdiff_arm2allele_at_arm1pos", "sites where reads at the arm-1 position carry the arm-2 allele (majority)"),
                    ("arm_diff_SNV_majority_arm2allele_at_arm2pos_mq1", "armdiff_arm2allele_at_arm2pos", "sites where reads at the arm-2 position carry the arm-2 allele"),
                    ("arm_diff_SNV_both_supported_mq1", "armdiff_both_supported", "sites where both arm sequences are supported"),
                    ("reads_spanning:J_left..X4..A1-1..A1-3 (18175000-18192000)", "reads_spanning_outer_end", "reads spanning the outer array end J_left-X4-units in one MAPQ-60 alignment"),
                    ("reads_spanning:A1-4..A1-5..J_arm1..spacer 2 kb (18196000-18212500)", "reads_spanning_inner_end", "reads spanning the inner array end units-J-spacer"),
                    ("reads_spanning:whole arm 1 from X4 to J_arm1 (18177500-18206500)", "reads_spanning_whole_array", "reads spanning the whole array from X4 to J"),
                    ("reads_flagged_missed_adapter", "reads_missed_adapter", "mirror-symmetric (missed-adapter) subreads set aside")):
        if k not in sm.index:
            fail(f"summary key {k}")
        K(f"r2read_tmul_pacbio_{s}", clean(sm[k]), f"T. multiceps PacBio: {d}", src, f"key == '{k}': value", "T. multiceps SRR6902695-97",
          "ok" if not any(ch in str(sm[k]) for ch in ";:-") else "text")
    a2, a1 = float(sm["arm_diff_reads_total_arm2allele_mq1"]), float(sm["arm_diff_reads_total_arm1allele_mq1"])
    K("r2read_tmul_pacbio_armdiff_allele_ratio", f"{a2 / a1:.2f} : 1", "arm-2 : arm-1 allele read bases at the arm-difference sites", src,
      "key arm_diff_reads_total_arm2allele_mq1 / arm_diff_reads_total_arm1allele_mq1", "T. multiceps", "ok" + DER)
    ij = sm[[k for k in sm.index if k.startswith("inverted_junction:X4-type")]]
    for k, v in ij.items():
        loc = k.split("@")[1].strip()
        K(f"r2read_tmul_pacbio_X4type_junction_reads__{slug(loc)[:40]}", v, f"reads with an X4-type inverted junction (inverted unit ~3,750 | unit start ~170) at {loc}",
          src, f"key == '{k}'", "T. multiceps", "ok")
    up = T("r2_tmul_pacbio_units_per_read.tsv")
    for loc, s_ in (("@ arm 1 units", "arm1"), ("@ X2/X3", "X2X3")):
        x = up[up.inverted_junction_classes.astype(str).str.contains("X4-type") & up.inverted_junction_classes.astype(str).str.contains(loc, regex=False)]
        K(f"r2read_tmul_pacbio_X4type_reads_molecules__{s_}", f"{len(x)} reads / {x.molecule.nunique()} molecules",
          f"reads (and molecules) carrying an X4-type inverted junction {loc}", "r2_tmul_pacbio_units_per_read.tsv",
          f"inverted_junction_classes contains 'X4-type' and '{loc}': rows / unique molecule", "T. multiceps PacBio", "text" + DER)
    src = "r2_tmul_array_depth.tsv"
    dpt = T(src)
    for feat in ("J_left", "X4 inverted partial unit", "arm 1 units", "J_arm1", "spacer unique part", "J_arm2", "arm 2 units", "A2-1 unit copy"):
        v = [float(one(dpt[(dpt.feature == feat) & (dpt.mapq_class == mq)], f"{feat} {mq}").ratio_to_baseline) for mq in ("mapq>=0", "mapq>=1")]
        K(f"r2read_tmul_pacbio_depth__{slug(feat)}", f"{f(v[0], 2)} / {f(v[1], 2)}", f"PacBio depth / baseline at {feat} (MAPQ >= 0 / >= 1; per copy for unit sets)",
          src, f"feature == '{feat}', mapq_class in (mapq>=0, mapq>=1): ratio_to_baseline", "T. multiceps", "text", value_raw=raw(*v))
    r = one(dpt[dpt.feature.astype(str).str.startswith("BASELINE") & (dpt.mapq_class == "mapq>=0")], "baseline")
    mb = re.search(r"5th-95th pct ([\d.]+)-([\d.]+)", str(r.note))
    if not mb:
        fail("PacBio baseline spread not parsed")
    K("r2read_tmul_pacbio_baseline_spread", f"{f(mb.group(1), 1)}-{f(mb.group(2), 1)} (5-95 % of per-gene mean depth; median {f(sm['baseline_depth_busco_mq0'], 1)})",
      "PacBio single-copy baseline: spread of the per-gene mean depth of 367 BUSCO genes", src, "feature startswith BASELINE, mapq>=0: note '5th-95th pct' (parsed)",
      "T. multiceps SRR6902695-97", "text")
    r = one(dpt[(dpt.feature == "UNIT DOSAGE from depth: array units A1-1..A2-1") & (dpt.mapq_class == "mapq>=0")], "unit dosage")
    K("r2read_tmul_pacbio_array_units_assembly_based_depth", f(r.ratio_to_baseline, 2), "array units by assembly-based PacBio depth (sum depth x length / 5,366 x baseline; MAPQ >= 0)",
      src, "feature == 'UNIT DOSAGE from depth: array units A1-1..A2-1', mapq_class == mapq>=0: ratio_to_baseline", "T. multiceps", value_raw=raw(r.ratio_to_baseline))
    m = re.search(r"assembly holds ([\d.]+) unit-equivalents", str(r.note))
    r2 = one(dpt[(dpt.feature == "UNIT DOSAGE from depth: all unit copies in the catalogue") & (dpt.mapq_class == "mapq>=0")], "all units")
    m2 = re.search(r"assembly holds ([\d.]+) unit-equivalents", str(r2.note))
    K("r2read_tmul_assembly_unit_equivalents", f"{m2.group(1)} in total, {m.group(1)} in the two arms", "unit-equivalents in the T. multiceps assembly (all unit copies / the two arms)",
      src, "UNIT DOSAGE rows, mapq>=0: note 'assembly holds ...' (parsed)", "T. multiceps assembly", "text")
    # Illumina (k-mers and mapping)
    src = "r2_xsp_named_type_copy_number.tsv"
    nt = T(src)
    for sp_, run in (("tmul", "SRR3103080"), ("tsag", "SRR2890401"), ("tsag", "SRR2890402"), ("tasi", "SRR2890209"), ("tasi", "SRR2890205")):
        x = nt[(nt.species == sp_) & (nt.run == run)]
        for _, r in x.iterrows():
            if pd.isna(r.estimate):
                continue
            nm = str(r.named_type)
            corr = (f"; identical-copy range {rr(r.null_lo_if_copies_correlated, r.null_hi_if_copies_correlated, 1)}" if pd.notna(r.null_lo_if_copies_correlated) and "sum" in str(r.measure) else "")
            K(f"r2read_xsp_kmer_{sp_}_{slug(nm)}_{slug(r.measure)[:30]}__{run}",
              f"{f(r.estimate, 1)} ({rr(r.null_lo, r.null_hi, 1)}{corr}){'; loci above / below the null ' + str(int(r.n_above)) + ' / ' + str(int(r.n_below)) if pd.notna(r.n_above) else ''}",
              f"{sp_} {nm}: {r.measure} by 25-mers, with its single-copy range (independent loci for sums; interval of the estimate for unit rows)",
              src, f"species == {sp_}, run == {run}, named_type == {nm}, measure == '{r.measure}': estimate (null_lo-null_hi)", f"{sp_} {run}", "text",
              value_raw=raw(r.estimate, r.null_lo, r.null_hi))
    src = "r2_xsp_named_type_depth.tsv"
    nd = T(src)
    for _, r in nd[(nd.mapq_min == 0) & nd.target_id.astype(str).str.startswith("UNITEQ")].iterrows():
        m = re.search(r"assembly holds ([\d.]+)", str(r.note))
        K(f"r2read_xsp_map_{r.species}_{slug(r.target_id)[7:45]}__{r.run}", f"{f(r.depth_ratio, 1)} ({rr(r.interval_lo, r.interval_hi, 1)}); assembly {m.group(1) if m else 'NA'}",
          f"{r.species}: 18K unit-equivalents in the reads by mapping (bwa-mem2 baited pairs, MAPQ >= 0) for {r.target_id[7:]}, interval from the per-gene null; assembly value beside",
          src, f"species == {r.species}, run == {r.run}, mapq_min == 0, target_id == '{r.target_id}': depth_ratio (interval_lo-interval_hi)", f"{r.species} {r.run}", "text",
          value_raw=raw(r.depth_ratio, r.interval_lo, r.interval_hi))
    for sp_, loci in (("tmul", None), ("tsag", ["tsag:L115", "tsag:L237"]), ("tasi", ["tasi:L195", "tasi:L294", "tasi:L169"])):
        x = nd[(nd.species == sp_) & (nd.mapq_min == 0) & (nd.feature == "CDS") & nd.named_type.isin(["18K", "16K"])]
        if loci:
            for _, r in x[x.locus.isin(loci)].iterrows():
                K(f"r2read_xsp_map_{sp_}_{slug(r.locus)}_CDS__{r.run}", f"{f(r.depth_ratio, 1)} ({rr(r.interval_lo, r.interval_hi, 1)})",
                  f"{sp_} {r.named_type} locus {r.locus}: CDS depth ratio by mapping (MAPQ >= 0) [interval from the per-gene null]", src,
                  f"species == {sp_}, run == {r.run}, mapq_min == 0, feature == CDS, locus == {r.locus}", f"{sp_} {r.run}", "text", value_raw=raw(r.depth_ratio))
        else:
            v = x[(x.named_type == "18K") & (x.contig.astype(str).str.startswith("LG5"))].depth_ratio.astype(float)
            K("r2read_xsp_map_tmul_18K_LG5_loci_CDS_range", rr(v.min(), v.max(), 2), "T. multiceps 18K gene loci on LG5: CDS depth ratio range by mapping (MAPQ >= 0)",
              src, "species tmul, mapq 0, feature CDS, named_type 18K, contig LG5: depth_ratio (min-max)", "tmul SRR3103080", "range" + DER)
    # J- and X5-specific 25-mers, Illumina arm-difference sites
    src = "r2_xsp_kmer_copy_number_loci.tsv"
    xl = T(src)
    for tid, s in (("J18|J_arm1", "J_arm1"), ("J18|J_arm2", "J_arm2"), ("UNIT18|X5", "X5")):
        r = one(xl[(xl.species == "tmul") & (xl.target_id == tid)], tid)
        K(f"r2read_tmul_illumina_own_kmers_{s}", f"{f(r.ratio_unique, 2)} (n = {int(r.n_unique):,} assembly-unique 25-mers)",
          f"T. multiceps Illumina: median read copies of the {s}-specific (assembly-unique) 25-mers", src, f"species == tmul, target_id == {tid}: ratio_unique, n_unique",
          "tmul SRR3103080", "text", value_raw=raw(r.ratio_unique))
    src = "r2_tmul_illumina_arm_differences.tsv"
    ia = T(src)
    z1 = int((ia.arm1_mq0_depth.astype(float) == 0).sum())
    K("r2read_tmul_illumina_armdiff_sites_zero_at_arm1", f"{z1} of {len(ia)}", "T. multiceps arm-difference SNV sites with zero Illumina fragments at the arm-1 position (MAPQ >= 0)",
      src, "arm1_mq0_depth == 0: count", "tmul SRR3103080", "ok" + DER)
    a2d = ia.arm2_mq0_depth.astype(float).median()
    K("r2read_tmul_illumina_armdiff_arm2_median_fragments", f(a2d, 0), "median Illumina fragments at the arm-2 positions of the arm-difference sites", src,
      "median arm2_mq0_depth", "tmul SRR3103080", "ok" + DER)
    jd = nd[(nd.species == "tmul") & nd.target_id.astype(str).str.contains("J_arm")]
    for jt in ("J_arm1", "J_arm2"):
        v = [float(one(jd[(jd.target_id.astype(str).str.contains(jt)) & (jd.mapq_min == mq)], f"{jt} {mq}").depth_ratio) for mq in (0, 20)]
        K(f"r2read_tmul_illumina_map_{jt}", f"{f(v[0], 2)} / {f(v[1], 2)}", f"T. multiceps Illumina mapping depth ratio at {jt} (MAPQ >= 0 / >= 20)",
          "r2_xsp_named_type_depth.tsv", f"species == tmul, target_id contains {jt}, mapq_min 0 / 20: depth_ratio", "tmul SRR3103080", "text")
    # reconciliation table
    src = "r2_tmul_array_reconciliation.tsv"
    rc = T(src)

    def rq(sec, q, tech, meth=None):
        x = rc[(rc.section == sec) & (rc.quantity == q) & (rc.technology == tech)]
        if meth:
            x = x[x.method.astype(str).str.startswith(meth)]
        return one(x, f"{sec} {q} {tech}")
    REC = [("a. spacer", "whole spacer: depth of reads placed at the assembled spacer copy", "PacBio", None, "spacer_placed_pacbio", "PacBio depth of reads PLACED at the assembled spacer copy (MAPQ >= 0 / >= 1 / >= 20)"),
           ("a. spacer", "whole spacer: depth summed over the copy and its assembled copies >= 0.97", "PacBio", None, "spacer_family_sum_pacbio", "PacBio depth summed over the spacer copy and its >= 0.97 assembled copies"),
           ("a. spacer", "whole spacer: placements of baited reads (primary+supplementary / secondary only / any)", "PacBio", None, "spacer_placements_pacbio", "baited PacBio reads re-mapped with secondaries: primary / secondary-only / any alignment at the spacer copy"),
           ("a. spacer", "whole spacer: probe coverage, own copy / family >= 0.97 / family >= 0.90", "PacBio", None, "spacer_probe2_pacbio", "assembly-independent probe coverage: own copy / family"),
           ("a. spacer", "whole spacer: 25-mers (all / own c = 1 / per assembled copy)", "Illumina", None, "spacer_kmers_illumina", "Illumina 25-mers of the spacer: all / own (assembly-unique) / per assembled copy"),
           ("a. spacer", "whole spacer: mapping depth at the copy (MAPQ >= 0 / >= 20) and family sum", "Illumina", None, "spacer_mapping_illumina", "Illumina mapping depth at the spacer copy and family sum"),
           ("a. spacer", "spacer: its own (assembly-unique) 25-mers, pooled", "Illumina", None, "spacer_own_kmers_illumina", "Illumina: spacer's own (assembly-unique) 25-mers pooled"),
           ("a. spacer", "spacer-specific windows (no other copy >= 0.97): depth of reads placed at the assembled spacer copy", "PacBio", None, "spacer_specific_windows_pacbio", "residual: PacBio depth in the 4 spacer-specific windows"),
           ("a. spacer", "spacer-specific windows (no other copy >= 0.97): 25-mers (all / own c = 1 / per assembled copy)", "Illumina", None, "spacer_specific_windows_illumina_kmers", "residual: Illumina 25-mers in the 4 spacer-specific windows"),
           ("a. spacer", "gap-1 ramp: depth at the copy in the first 9 kb vs the last 10 kb of the spacer", "PacBio", None, "spacer_gap1_ramp", "PacBio depth ramp towards gap 1"),
           ("a. spacer", "spacer depth at the copy divided by the barrier expectation r(d)", "PacBio", None, "spacer_barrier_model", "barrier model r(d) and depth / r(d)"),
           ("a. spacer", "baseline definition: non-coding single-copy windows relative to the BUSCO-CDS baseline", "both", None, "baseline_offset", "non-coding single-copy windows relative to the BUSCO-CDS baselines"),
           ("b. array units", "all unit-like sequence, unit-equivalents (whole unit)", "PacBio", None, "allunitlike_pacbio", "PacBio all unit-like sequence (aligned-bases estimator)"),
           ("b. array units", "all unit-like sequence identical at 25-mer level (whole unit)", "Illumina", None, "allunitlike_illumina", "Illumina all unit-like 25-mer copies"),
           ("b. array units", "array units = unit-equivalents minus the single non-array copies", "PacBio", None, "array_minus_nonarray_pacbio", "PacBio array units = whole unit minus single non-array copies"),
           ("b. array units", "array units = unit-equivalents minus the single non-array copies", "Illumina", None, "array_minus_nonarray_illumina", "Illumina array units = whole unit minus X1, X4"),
           ("b. array units", "unit positions 1-172 (complete array units only)", "PacBio", None, "pos1_172_pacbio", "PacBio unit positions 1-172"),
           ("b. array units", "unit positions 1-172 (complete array units only)", "Illumina", None, "pos1_172_illumina", "Illumina unit positions 1-172"),
           ("b. array units", "unit positions 173-1253 (+ A1-1 (from 173) + X3 (0.91, from 174))", "PacBio", None, "pos173_1253_pacbio", "PacBio unit positions 173-1253"),
           ("b. array units", "unit positions 173-1253 (+ A1-1 (from 173) + X3 (0.91, from 174))", "Illumina", None, "pos173_1253_illumina", "Illumina unit positions 173-1253"),
           ("b. array units", "head-to-tail unit|unit junctions on reads", "PacBio", None, "HT_junctions_pacbio", "PacBio head-to-tail junctions -> array units"),
           ("b. array units", "head-to-tail junctions (8 assembled), reads spanning >= 30 bp each side", "Illumina", None, "HT_junctions_illumina", "Illumina head-to-tail junction reads -> array units"),
           ("b. array units", "mapping 'both arms' value vs all unit-like copies x assembled share", "Illumina", None, "mapping_both_arms", "Illumina mapping 'both arms' = all unit-like x assembled arm share"),
           ("b. array units", "per-100-bp-bin profile along the unit: Illumina / PacBio", "both", None, "profile_ratio", "per-bin profile Illumina / PacBio"),
           ("c. reconciled", "array units per haploid genome", "PacBio", None, "reconciled_pacbio", "array units per haploid genome, PacBio definitions"),
           ("c. reconciled", "array units per haploid genome", "Illumina", None, "reconciled_illumina", "array units per haploid genome, Illumina definitions"),
           ("c. reconciled", "array units, Illumina values re-expressed on a non-coding (random-window) baseline", "Illumina", None, "reconciled_illumina_noncoding", "Illumina values on a non-coding baseline"),
           ("c. reconciled", "array units: reconciled range", "both", None, "reconciled_range", "reconciled range over the eight definitions")]
    for sec, q, tech, meth, s, d in REC:
        r = rq(sec, q, tech, meth)
        K(f"r2read_tmul_reconcile_{s}", str(r.estimate), f"T. multiceps reconciliation: {d}", src, f"section == '{sec}', quantity == '{q}', technology == {tech}: estimate",
          "T. multiceps (PacBio SRR6902695-97; Illumina SRR3103080)", "text")
    r = rq("a. spacer", "inner J typed on reads (script 66)", "PacBio")
    m = re.search(r"J_arm1: (\d+) reads.*?molecules (\d+)\); J_arm2: (\d+) reads.*?molecules (\d+)\); J_left: (\d+) reads.*?molecules (\d+)\)", str(r.estimate))
    if not m:
        fail("J typing molecules not parsed")
    K("r2read_tmul_pacbio_J_typing_reads_molecules", f"J_arm1 {m.group(1)} reads ({m.group(2)} molecules); J_arm2 {m.group(3)} ({m.group(4)}); J_left {m.group(5)} ({m.group(6)})",
      "J typing of whole read segments (score margin >= 30): reads (molecules)", src, "quantity == 'inner J typed on reads (script 66)': estimate (parsed)", "T. multiceps PacBio", "text")


# =====================================================================================================================
# J. Cross-species Illumina QC, dosage, TSA18, within-sample variants
# =====================================================================================================================
def section_J():
    src = "r2_xsp_kmer_qc.tsv"
    q = T(src)
    dq = T("r2_xsp_depth_qc.tsv")
    for _, r in q.iterrows():
        sel = f"species == {r.species}, run == {r.run}"
        K(f"r2read_xsp_qc_reads_match__{r.run}", f"{int(r.reads_streamed):,} reads, {int(r.bases_streamed):,} bp; equal to the manifest: {r.Q1_reads_bases_match}",
          "reads and bases streamed = 2 x spots / bases of manifests/reads_xspecies_runs.tsv (Q1)", src, sel + ": reads_streamed, bases_streamed, Q1_reads_bases_match",
          f"{r.species} {r.run}", "text")
        K(f"r2read_xsp_qc_baseline__{r.run}", f"{int(r.baseline_kmer_count)} (var/mean {f(r.baseline_var_over_mean, 1)})", "25-mer baseline (median count of assembly-unique BUSCO-CDS 25-mers)",
          src, sel + ": baseline_kmer_count, baseline_var_over_mean", f"{r.species} {r.run}", "text")
        K(f"r2read_xsp_qc_gene_null__{r.run}", "/".join(f(r[c], 2) for c in ("gene_null_q2_5", "gene_null_q5", "gene_null_q50", "gene_null_q95", "gene_null_q97_5")),
          "per-gene single-copy null 2.5 / 5 / 50 / 95 / 97.5 %", src, sel + ": gene_null_q2_5 ... q97_5", f"{r.species} {r.run}", "text")
        K(f"r2read_xsp_qc_window_null__{r.run}", "/".join(f(r[c], 2) for c in ("window_null_q2_5", "window_null_q50", "window_null_q97_5")),
          "random-window null 2.5 / 50 / 97.5 %", src, sel + ": window_null_q2_5, q50, q97_5", f"{r.species} {r.run}", "text")
        K(f"r2read_xsp_qc_gc_fold__{r.run}", f(r.gc_fold_change_over_family_gc_range, 2), "GC fold change over the family GC range (Q4 limit 0.67-1.5)", src,
          sel + ": gc_fold_change_over_family_gc_range", f"{r.species} {r.run}", value_raw=raw(r.gc_fold_change_over_family_gc_range))
        K(f"r2read_xsp_qc_half_coverage_excess__{r.run}", f(r.half_coverage_excess, 3), "half-coverage excess of the baseline k-mer spectrum (no half peak)", src,
          sel + ": half_coverage_excess", f"{r.species} {r.run}", value_raw=raw(r.half_coverage_excess))
        K(f"r2read_xsp_qc_pass__{r.run}", "pass" if str(r.usable) == "True" else f"fail ({r.qc_fail})", "QC Q1-Q4 result", src, sel + ": usable, qc_fail", f"{r.species} {r.run}", "text")
        d = one(dq[(dq.species == r.species) & (dq.run == r.run) & (dq.mapq_min == 0)], f"depth qc {r.run}")
        K(f"r2read_xsp_qc_mapped_baseline__{r.run}", f"{f(d.baseline_mean_depth, 1)}; null {rr(d.null_q2_5, d.null_q97_5, 2)}", "mapped baseline depth (300 BUSCO genes, MAPQ >= 0) and per-gene null 2.5-97.5 %",
          "r2_xsp_depth_qc.tsv", f"species == {r.species}, run == {r.run}, mapq_min == 0: baseline_mean_depth, null_q2_5-null_q97_5", f"{r.species} {r.run}", "text")
        K(f"r2read_xsp_qc_het_like_per_kb__{r.run}", f"{float(d.het_like_per_kb):.2g} ({int(d.het_like_sites)} sites)", "heterozygous-like sites per kb of mapped BUSCO CDS (minor base >= 3 reads and >= 20 %)",
          "r2_xsp_depth_qc.tsv", f"species == {r.species}, run == {r.run}, mapq_min == 0: het_like_per_kb, het_like_sites", f"{r.species} {r.run}", "text", value_raw=raw(d.het_like_per_kb))
    src = "r2_xsp_family_dosage.tsv"
    xd = T(src)
    for _, r in xd.iterrows():
        sub = "all_loci" if r.subset == "all loci" else "excl_scaffold_end"
        K(f"r2read_xsp_famdosage__{r.species}__{r.family_class}__{sub}__{r.run}",
          f"{f(r.sequence_dosage_rel_assembly, 2)} (null {rr(r.dosage_null_q2_5, r.dosage_null_q97_5, 2)}); {int(r.n_loci)} loci; above / below the null {int(r.n_loci_above_null_run)} / {int(r.n_loci_below_null_run)}",
          f"{r.species} {r.family_class}, {r.subset}: sequence dosage relative to the assembly by 25-mers (single-copy null 2.5-97.5 %); loci above / below the per-gene null in this run",
          src, f"species == {r.species}, run == {r.run}, family_class == {r.family_class}, subset == '{r.subset}'", f"{r.species} {r.run}", "text",
          value_raw=raw(r.sequence_dosage_rel_assembly, r.dosage_null_q2_5, r.dosage_null_q97_5))
    xl = T("r2_xsp_kmer_copy_number_loci.tsv")
    for sp_ in ("tmul", "tsag", "tasi"):
        x = xl[(xl.species == sp_) & xl.target_class.isin(["OAF_member", "oncA_like"]) & (xl.feature == "span")].drop_duplicates("target_id")
        for cls in ("OAF_member", "oncA_like"):
            c = x[x.target_class == cls].call_species.value_counts()
            K(f"r2read_xsp_locus_calls__{sp_}__{cls}", "; ".join(f"{k} {int(v)}" for k, v in c.sort_index().items()),
              f"{sp_} {cls} loci (span) by species call: multi-copy = above the per-gene null in every usable run; fewer copies than assembled = below in every usable run",
              "r2_xsp_kmer_copy_number_loci.tsv", f"species == {sp_}, target_class == {cls}, feature == span, unique target_id: call_species counts", sp_, "text" + DER)
    # TSA18
    src = "r2_tsag_tsa18_diagnostic_sites.tsv"
    ds = T(src)
    K("r2read_tsa18_diagnostic_sites", f"{len(ds)} ({(ds.region.astype(str) == 'CDS').sum()} in CDS); indels {(ds.site_type != 'SNV').sum()}",
      "diagnostic sites between AJ319900 (form A) and HQ318711 (form B) on the T. saginata 18K locus", src, "rows; region == CDS; site_type != SNV", "T. saginata", "text" + DER)
    K("r2read_tsa18_assembly_state", "; ".join(f"{k} {int(v)}" for k, v in ds.assembly_matches.value_counts().items()), "base carried by the T. saginata assembly at the diagnostic sites",
      src, "assembly_matches value counts", "T. saginata assembly", "text" + DER)
    src = "r2_tsag_tsa18_read_support.tsv"
    rs = T(src)
    for run in ("SRR2890401", "SRR2890402"):
        r = one(rs[(rs.run == run) & (rs.evidence == "fragment-sites pooled over SNV sites") & (rs.mapq_min == 0)], f"pooled {run}")
        K(f"r2read_tsa18_fragment_sites__{run}", f"form A {int(r.n_formA):,}; form B {int(r.n_formB)}; form-B fraction {float(r.formB_fraction):.3f} ({float(r.formB_ci95_lo):.3f}-{float(r.formB_ci95_hi):.3f})",
          "T. saginata reads: fragment-sites carrying form A / form B pooled over the diagnostic SNVs (base quality >= 20, MAPQ >= 0), form-B fraction (exact 95 %)",
          src, f"run == {run}, evidence == 'fragment-sites pooled over SNV sites', mapq_min == 0", f"tsag {run}", "text",
          value_raw=raw(r.n_formA, r.n_formB, r.formB_fraction, r.formB_ci95_lo, r.formB_ci95_hi))
        h = one(rs[(rs.run == run) & (rs.evidence.astype(str).str.startswith("fragment haplotypes")) & (rs.mapq_min == 0)], f"hap {run}")
        K(f"r2read_tsa18_linked_fragments__{run}", f"{int(h.n_formA)} / {int(h.n_formB)} / {int(h.n_other_or_conflict)}",
          "fragments covering >= 2 diagnostic SNVs: all form A / all form B / mixed", src, f"run == {run}, evidence startswith 'fragment haplotypes', mapq_min == 0",
          f"tsag {run}", "text")
        st = rs[(rs.run == run) & (rs.evidence == "fragments at site") & (rs.mapq_min == 0)]
        out = st[(st.n_formB.astype(float) > 0) & (st.site_id != "D008")]
        K(f"r2read_tsa18_formB_outside_D008__{run}", f"{len(out)} sites ({', '.join(f'{s_}: {int(n_)}' for s_, n_ in zip(out.site_id, out.n_formB))} fragments)",
          "diagnostic sites other than D008 with any form-B fragment", src, f"run == {run}, evidence == 'fragments at site', mapq_min 0, n_formB > 0, site_id != D008",
          f"tsag {run}", "text" + DER)
        d8 = one(st[st.site_id == "D008"], f"D008 {run}")
        K(f"r2read_tsa18_D008__{run}", f"{int(d8.n_formB)} of {int(d8.n_formA) + int(d8.n_formB)} ({float(d8.formB_fraction):.2f})",
          "site D008 (intron): fragments with the form-B base / informative fragments (a paralogous variant among the form-A copies)", src,
          f"run == {run}, evidence == 'fragments at site', mapq_min 0, site_id == D008", f"tsag {run}", "text")
        if int(r.n_formB) != int(st.n_formB.astype(float).sum()):
            fail(f"pooled form-B fragment-sites != sum over sites for {run}")
    for _, r in rs[rs.evidence == "kmer"].iterrows():
        K(f"r2read_tsa18_kmers_{slug(r.site_id)}__{r.run}",
          f"{f(r.copies_per_haploid_genome, 1)} ({rr(r.copies_interval_lo, r.copies_interval_hi, 1)}); {int(r.n_kmers)} 25-mers, {int(r.n_kmers_in_assembly)} in the assembly, {int(r.n_kmers_with_reads)} seen in reads",
          f"{r.species}: copies per haploid genome of the TSA18 {r.site_id} 25-mers (median read count / baseline) [interval]", src,
          f"run == {r.run}, evidence == kmer, site_id == '{r.site_id}'", f"{r.species} {r.run}", "text", value_raw=raw(r.copies_per_haploid_genome))
    src = "r2_xsp_18K_within_sample_variants.tsv"
    wv = T(src)
    sm = wv[wv.pos.astype(str) == "SUMMARY"]
    for _, r in sm.iterrows():
        nv, npos = int(r.minor_n), int(r.n_positions_tested)
        K(f"r2read_xsp_within_variants__{r.species}__{slug(r.locus)}__{r.run}", f"{nv} of {npos:,} positions ({1000 * nv / npos:.1f} per kb); median {int(r.depth_fragments)} fragments",
          f"{r.species}: within-sample variant positions (minor base >= 5 % and >= 3 fragments) at the 18K locus {r.locus}, per kb, median fragments per position",
          src, f"pos == SUMMARY, species == {r.species}, locus == {r.locus}, run == {r.run}: minor_n, n_positions_tested, depth_fragments", f"{r.species} {r.run}", "text" + DER)


# =====================================================================================================================
# K. T. hydatigena
# =====================================================================================================================
def section_K():
    src = "r2_thyd_selfalign_summary.tsv"
    s = T(src).set_index("metric").value
    K("r2read_thyd_assembly", f"{int(s['assembly_bp']):,} bp in {int(s['n_sequences']):,} sequences; {int(s['n_sequences']) - int(s['n_sequences_lt_1Mb'])} >= 1 Mb ({(int(s['assembly_bp']) - int(s['bp_on_sequences_lt_1Mb'])) / 1e6:.1f} Mb); {int(s['n_sequences_lt_1Mb']):,} shorter ({int(s['bp_on_sequences_lt_1Mb']) / 1e6:.1f} Mb, {100 * int(s['bp_on_sequences_lt_1Mb']) / int(s['assembly_bp']):.0f} %)",
      "T. hydatigena assembly GCA_036345935.2: size, sequences, chromosome-scale and unplaced sequences", src,
      "metric in assembly_bp, n_sequences, n_sequences_lt_1Mb, bp_on_sequences_lt_1Mb", "T. hydatigena", "text" + DER)
    for k, d, pc in (("frac_assembly_in_blocks_other_sequence", "assembly in >= 97 % / >= 10-kb blocks with a different sequence", True),
                     ("frac_lt1Mb_bp_in_blocks_other_sequence", "bp of unplaced sequences < 1 Mb in such blocks", True),
                     ("frac_ge1Mb_bp_in_blocks_other_sequence", "bp of chromosome-scale sequences in such blocks", True),
                     ("frac_assembly_in_blocks_same_sequence", "assembly in off-diagonal same-sequence blocks", True),
                     ("crosscheck_dv_frac_assembly_in_blocks_other_sequence", "cross-check (minimap2 -P, identity 1 - dv, an upper side): assembly in blocks with a different sequence", True),
                     ("crosscheck_dv_frac_lt1Mb_bp_in_blocks_other_sequence", "cross-check: unplaced sequences < 1 Mb", True),
                     ("crosscheck_dv_frac_ge1Mb_bp_in_blocks_other_sequence", "cross-check: chromosome-scale sequences", True),
                     ("frac_OAF_bp_duplicated_with_flanks_other_sequence", "OAF-bearing bp duplicated with >= 5 kb of both flanks on another sequence (criterion H3)", True),
                     ("crosscheck_dv_frac_OAF_bp_duplicated_with_flanks_other_sequence", "cross-check of H3", True),
                     ("frac_oncA_bp_duplicated_with_flanks_other_sequence", "oncA-like bp duplicated with flanks on another sequence", True),
                     ("crosscheck_dv_frac_oncA_bp_duplicated_with_flanks_other_sequence", "cross-check, oncA-like", True)):
        v = float(s[k])
        K(f"r2read_thyd_{k}", f"{100 * v:.2f} %" if v < 0.01 else f"{100 * v:.1f} %", f"T. hydatigena self-alignment (minimap2 asm10 -c, base level unless stated): {d}",
          src, f"metric == {k}: value", "T. hydatigena", value_raw=raw(v))
    for k in ("haplotig_candidates_ge50pct_n", "haplotig_candidates_ge50pct_bp", "haplotig_candidates_ge80pct_n", "haplotig_candidates_ge80pct_bp",
              "crosscheck_dv_haplotig_candidates_ge50pct_n", "crosscheck_dv_haplotig_candidates_ge50pct_bp",
              "OAF_member_n_loci", "OAF_member_loci_duplicated_with_flanks_other_sequence", "OAF_member_loci_duplicated_with_flanks_same_sequence",
              "OAF_member_loci_copy_without_its_flanks", "OAF_member_loci_no_assembled_copy", "OAF_member_loci_on_sequences_lt_1Mb", "OAF_bearing_bp_merged",
              "crosscheck_dv_OAF_member_loci_duplicated_with_flanks_other_sequence",
              "oncA_like_n_loci", "oncA_like_loci_duplicated_with_flanks_other_sequence", "oncA_like_loci_duplicated_with_flanks_same_sequence",
              "oncA_like_loci_copy_without_its_flanks", "oncA_like_loci_no_assembled_copy", "oncA_like_loci_on_sequences_lt_1Mb"):
        K(f"r2read_thyd_{k}", f"{int(s[k]):,}", f"T. hydatigena self-alignment: {k.replace('_', ' ')} (purge_dups-style candidates = >= 50 % / >= 80 % of a sequence in blocks of ONE longer sequence)",
          src, f"metric == {k}: value", "T. hydatigena")
    n = int(s["OAF_member_n_loci"])
    if sum(int(s[f"OAF_member_loci_{c}"]) for c in ("duplicated_with_flanks_other_sequence", "duplicated_with_flanks_same_sequence", "copy_without_its_flanks", "no_assembled_copy")) != n:
        fail("OAF self-alignment categories do not sum to 715")
    src = "r2_thyd_busco_summary.tsv"
    b = T(src).set_index("metric").value
    K("r2read_thyd_busco", f"S {int(b['Single_n'])} ({float(b['Single_pct']):.1f} %), D {int(b['Duplicated_n'])} ({float(b['Duplicated_pct']):.1f} %; {100 * float(b['duplicated_frac_of_complete']):.1f} % of complete), F {int(b['Fragmented_n'])} ({float(b['Fragmented_pct']):.1f} %), I {int(b['Incomplete_n'])}, M {int(b['Missing_n'])} ({float(b['Missing_pct']):.1f} %) of {int(b['lineage_n_genes'])}",
      "T. hydatigena compleasm genome mode, metazoa_odb12", src, "metric Single_n/_pct, Duplicated_n/_pct, duplicated_frac_of_complete, Fragmented, Incomplete, Missing, lineage_n_genes",
      "T. hydatigena", "text")
    if sum(int(b[k]) for k in ("Single_n", "Duplicated_n", "Fragmented_n", "Incomplete_n", "Missing_n")) != int(b["lineage_n_genes"]):
        fail("BUSCO classes do not sum to the lineage size")
    K("r2read_thyd_busco_duplicated_placement", f"{int(b['duplicated_genes_all_copies_on_one_sequence'])} on one sequence; {int(b['duplicated_genes_with_a_copy_on_a_sequence_lt_1Mb'])} with a copy on a sequence < 1 Mb",
      "placement of the copies of the duplicated BUSCO genes", src, "metric duplicated_genes_all_copies_on_one_sequence, duplicated_genes_with_a_copy_on_a_sequence_lt_1Mb", "T. hydatigena", "text")
    src = "r2_thyd_kmer_qc.tsv"
    q = one(T(src), "thyd qc")
    K("r2read_thyd_kmer_qc", f"{int(q.reads_streamed):,} reads, {int(q.bases_streamed):,} bases (= manifest: {q.Q1_reads_bases_match}); baseline {int(q.baseline_kmer_count)} (var/mean {f(q.baseline_var_over_mean, 2)}); per-gene null {'/'.join(f(q[c], 2) for c in ('gene_null_q2_5', 'gene_null_q5', 'gene_null_q50', 'gene_null_q95', 'gene_null_q97_5'))}; window null {'/'.join(f(q[c], 2) for c in ('window_null_q2_5', 'window_null_q50', 'window_null_q97_5'))}; GC fold {f(q.gc_fold_change_over_family_gc_range, 2)}; usable {q.usable}",
      "T. hydatigena SRR13396652 25-mer QC (script 72 rules Q1-Q4)", src, "single row", "T. hydatigena SRR13396652", "text")
    for grp, s_ in (("busco_single_baseline", "BUSCO single"), ("busco_duplicated", "BUSCO duplicated"), ("oaf_loci", "OAF loci"), ("onca_like_loci", "oncA-like loci"),
                    ("random_windows_all", "random windows"), ("random_windows_on_sequences_1_mb", "random windows on sequences >= 1 Mb")):
        K(f"r2read_thyd_uniq_kmers_half_full__{grp}", f"{f(q[f'uniq_kmers_{grp}_frac_half'], 3)} / {f(q[f'uniq_kmers_{grp}_frac_full'], 3)}",
          f"T. hydatigena: fraction of assembly-unique 25-mers of {s_} at half depth [0.35, 0.65) / full depth [0.75, 1.35)", src,
          f"uniq_kmers_{grp}_frac_half / _frac_full", "T. hydatigena SRR13396652", "text")
    src = "r2_thyd_haplotig_verdict.tsv"
    v = T(src)
    for crit in ("H1", "H2", "H3", "H4"):
        r = one(v[v.criterion.astype(str).str.startswith(crit + " ")], crit)
        K(f"r2read_thyd_{crit}", f"{r.value}; threshold {r.threshold}; met: {r.met}", f"T. hydatigena haplotig test, criterion {crit} (rule fixed before the counts)",
          src, f"criterion startswith '{crit} '", "T. hydatigena", "text")
    for crit, s_ in (("VERDICT", "verdict"), ("consequence for the paper", "consequence")):
        r = one(v[v.criterion == crit], crit)
        K(f"r2read_thyd_{s_}", r.value, f"T. hydatigena haplotig test: {crit.lower()}", src, f"criterion == '{crit}': value", "T. hydatigena", "text")
    for pat, s_ in (("depth classes: OAF loci", "depth_classes_OAF"), ("depth classes: oncA-like loci", "depth_classes_oncA"),
                    ("depth classes: random windows (all)", "depth_classes_windows"), ("depth classes: BUSCO single", "depth_classes_busco_single")):
        r = one(v[v.criterion == pat], pat)
        K(f"r2read_thyd_{s_}", r.value, f"T. hydatigena per-target depth classes ({pat})", src, f"criterion == '{pat}': value", "T. hydatigena", "text")
    for pat, s_ in (("POST HOC: targets estimated from their own unique 25-mers: OAF loci", "posthoc_unique_OAF"),
                    ("POST HOC: targets estimated from their own unique 25-mers: random windows (all)", "posthoc_unique_windows"),
                    ("POST HOC: targets estimated from their own unique 25-mers: OAF loci on sequences < 1 Mb", "posthoc_unique_OAF_unplaced"),
                    ("POST HOC: H1/H2 thresholds applied to the unique-estimated subset", "posthoc_H1H2_subset")):
        r = one(v[v.criterion == pat], pat)
        K(f"r2read_thyd_{s_}", str(r.value).split("; estimate histogram")[0], f"T. hydatigena post hoc (after the counts; does not change the verdict): {pat[10:]}",
          src, f"criterion == '{pat}': value (text before the histogram)", "T. hydatigena", "text")
    r = one(v[v.criterion.astype(str).str.startswith("POST HOC: half-depth OAF loci vs the self-alignment")], "allelic")
    m = re.search(r"partner (?:is|that is) (?:itself )?a half-depth family locus[^:]*: (\d+)|half-depth family locus: (\d+)|allelic-pair[^:]*: (\d+)", str(r.value))
    full = str(r.value)
    m2 = re.search(r"(\d+)\D*$", full)
    m3 = re.search(r"partner is a half-depth family locus: (\d+)", full)
    if not m3:
        fail("allelic-pair count not parsed")
    K("r2read_thyd_allelic_pair_bound", f"{m3.group(1)} of {int(s['OAF_member_n_loci'])} OAF loci ({100 * int(m3.group(1)) / int(s['OAF_member_n_loci']):.0f} %)",
      "T. hydatigena post hoc: half-depth OAF loci whose best >= 0.90 partner is itself a half-depth family locus (allelic-pair signature; upper bound of double-assembled alleles)",
      src, "criterion startswith 'POST HOC: half-depth OAF loci vs the self-alignment': value, 'partner is a half-depth family locus: n' (parsed)", "T. hydatigena", "ok" + DER)
    K("r2read_thyd_posthoc_halfdepth_vs_selfalign", full, "T. hydatigena post hoc: half-depth OAF loci by self-alignment category (allelic-pair signature = partner also a half-depth family locus)",
      src, "criterion startswith 'POST HOC: half-depth OAF loci vs the self-alignment': value", "T. hydatigena", "text")
    src = "r2_thyd_family_dosage.tsv"
    fd = T(src)
    for _, r in fd.iterrows():
        sub = "all_loci" if r.subset == "all loci" else "excl_scaffold_end"
        K(f"r2read_thyd_famdosage__{r.family_class}__{sub}", f"{f(r.sequence_dosage_rel_assembly, 2)} (null {rr(r.dosage_null_q2_5, r.dosage_null_q97_5, 2)}); {int(r.n_loci)} loci; half depth {int(r.n_loci_half_depth)}",
          f"T. hydatigena {r.family_class}, {r.subset}: sequence dosage relative to the assembly by 25-mers (single-copy null 2.5-97.5 %); loci at half depth",
          src, f"family_class == {r.family_class}, subset == '{r.subset}'", "T. hydatigena SRR13396652", "text", value_raw=raw(r.sequence_dosage_rel_assembly))


# =====================================================================================================================
# L. Housekeeping
# =====================================================================================================================
def section_L():
    p = REPO / "manifests" / "reads_xspecies_runs.tsv"
    m = T(p)
    if not (m.size_downloaded.astype("int64") == m.size_published.astype("int64")).all() or not (m.md5_downloaded == m.md5_published).all():
        fail("xspecies manifest: size/md5 mismatch")
    K("r2read_downloads_xspecies_runs", f"{len(m)} runs, {int((m.status == 'PASS').sum())} PASS; {m.size_downloaded.astype('int64').sum():,} bytes ({m.size_downloaded.astype('int64').sum() / 1e9:.1f} GB); size and md5 = locator record in {int((m['match'] == 'yes').sum())} of {len(m)}",
      "cross-species runs downloaded this round (.sra kept), total bytes, size / md5 matches", "manifests/reads_xspecies_runs.tsv",
      "rows; status; sum size_downloaded; match == yes", ", ".join(m.run), "text" + DER)
    v = REPO / "data" / "reads" / "sra" / "SRR646564" / "SRR646564.r2.verified"
    if not v.exists():
        fail("SRR646564.r2.verified missing")
    parts = v.read_text().strip().split("\t")
    if parts[2] != parts[4] or parts[3] != parts[5]:
        fail("SRR646564 size/md5 mismatch")
    K("r2read_downloads_SRR646564_full_run", f"{int(parts[2]):,} bytes; md5 {parts[3]} = locator record (re-verified before streaming; deleted after counting, logged)",
      "full SRR646564 .sra fetched this round for the 21-mer spectrum", "data/reads/sra/SRR646564/SRR646564.r2.verified",
      "fields: run, url, size_published, md5_published, size_downloaded, md5_downloaded", "SRR646564", "text")
    tot = m.size_downloaded.astype("int64").sum() + int(parts[2])
    K("r2read_downloads_total_this_round", f"{len(m) + 1} runs; {tot:,} bytes ({tot / 1e9:.1f} GB)", "all runs downloaded in round 2 (cross-species + the full SRR646564 run)",
      "manifests/reads_xspecies_runs.tsv; data/reads/sra/SRR646564/SRR646564.r2.verified", "sum of the two records", "10 runs", "text" + DER)


# =====================================================================================================================
# M. Headline statements of orchestrator rulings 10-13, the TSO45-3A/5A-type ranges and the canonical read count
#    (final integration, 2026-12-13). Every number is read from a table (directly, or from a key built above from a
#    table: status 'derived'); the wording is the ruling's.
# =====================================================================================================================
def _key(name):
    for r in ROWS:
        if r["name"] == name:
            return r
    fail(f"section M needs key {name}")


def _set_span(s_):
    """'{4, 5}' / '{5-7}' / '{4}' -> '4-5' / '5-7' / '4'"""
    n = [int(x) for x in re.findall(r"\d+", str(s_))]
    if not n:
        fail(f"no integers in set {s_}")
    lo, hi = min(n), max(n)
    if "-" not in str(s_) and len(n) != hi - lo + 1:
        fail(f"set {s_} is not contiguous")
    return str(lo) if lo == hi else f"{lo}-{hi}"


def _last_numbers(text):
    """numbers that end the ';'-separated parts of a reconciliation cell ('positions 1-172 + 1 5.34; ...')"""
    out = []
    for part in str(text).split(";"):
        m = re.search(r"(\d+\.\d+)\s*$", part.strip())
        if m:
            out.append(float(m.group(1)))
    return out


def section_M():
    # ---- ruling 10: TSOL18 copy number
    src = "r2_copy_number_supported_sets.tsv"
    ss = T(src)
    prim = ss[(ss.tau_mode == "empirical excess (primary)") & (ss.target == "TSOL18_unit_body")]
    pick = lambda slug_: one(prim[prim.variant.map(slug) == slug_], slug_)  # noqa: E731
    j = pick("depth_allele_fraction_five_libraries")
    k3 = pick("k_mers_three_Illumina_libraries")
    k2 = pick("k_mers_two_Illumina_libraries_without_GA_IIx")
    est = f"{f(j.continuous_N_ml, 1)}, {f(j.continuous_N_lo95, 1)}-{f(j.continuous_N_hi95, 1)}"
    sel_j = "tau_mode == 'empirical excess (primary)', target == TSOL18_unit_body, variant == 'depth + allele fraction | five libraries'"
    ka, kk3, kk2 = (PRIMARY_KEY[("TSOL18_unit_body", "depth + allele fraction | five libraries")],
                    "r2read_jl__TSOL18_unit_body__k_mers_three_Illumina_libraries",
                    "r2read_jl__TSOL18_unit_body__k_mers_two_Illumina_libraries_without_GA_IIx")
    for k_ in (ka + "__supported_set", ka + "__continuous_N", kk3 + "__supported_set", kk2 + "__supported_set"):
        _key(k_)   # the canonical keys this sentence quotes must exist (section C)
    # the sentence the tables support (final integration 2026-12-13; ruling10_estimate_check.md): ruling 10's numbers,
    # with the observables and the library set of BOTH halves named - the second half is the 25-mer (mapping-free) estimate,
    # a different method as well as a different library set; the four component keys of the first version were
    # duplicates of the canonical keys of section C and are removed (read_keys_changes.tsv)
    K("r2read_headline_tsol18_copy_number",
      f"{_set_span(j.supported_set_within_1p92)} complete units per haploid genome by the joint estimate from read depth and "
      f"the Y69 read fraction across five libraries ({est}); the mapping-free 25-mer estimate from the three Illumina "
      f"libraries taken alone gives {_set_span(k3.supported_set_within_1p92)} "
      f"({_set_span(k2.supported_set_within_1p92)} without the GC-biased GA IIx library)",
      "TSOL18 copy number, orchestrator ruling 10 (numbers as ruled; ALWAYS both halves; no single integer), worded so that "
      "each half names its method and library set: first half = canonical estimate (a), supported set and continuous "
      f"estimate (95 % profile-likelihood interval) [{ka}__supported_set / __continuous_N]; second half = supported sets of "
      f"the 25-mer estimates (c) [{kk3}__supported_set] and (c') [{kk2}__supported_set]", src,
      f"{sel_j}: supported_set_within_1p92, continuous_N_ml [lo-hi]; variants 'k-mers | three Illumina libraries' and "
      "'k-mers | two Illumina libraries (without GA IIx)': supported_set_within_1p92", FIVE, "text" + DER,
      value_raw=raw(j.supported_set_within_1p92, j.continuous_N_ml, j.continuous_N_lo95, j.continuous_N_hi95,
                    k3.supported_set_within_1p92, k2.supported_set_within_1p92))
    # arrangement observables
    LBL = {"SRR646564": "Peru PE", "SRR522869": "454 Ti", "SRR650708": "Peru MP", "SRR524725": "GA IIx"}
    ht = "; ".join(f"{_key(f'r2read_tsol18_split_HT_copies__{l}')['value']} ({LBL[l]})" for l in LBL)
    htk = _key("r2read_tsol18_kmer_junction_HT__SRR646564")["value"]
    K("r2read_headline_tsol18_HT_junction_copies", f"split reads {ht}; junction 25-mers {htk} (Peru PE)",
      "head-to-tail (unit end -> unit start) junctions per haploid genome [95 % interval]: units are joined head to tail",
      "r2_tsol18_junction_census.tsv; r2_tsol18_junction_kmer_copies.tsv",
      "keys r2read_tsol18_split_HT_copies__<library>, r2read_tsol18_kmer_junction_HT__SRR646564", FIVE, "text" + DER)
    ef = "; ".join(f"{_key(f'r2read_tsol18_split_EF_copies__{l}')['value']} ({LBL[l]})" for l in ("SRR646564", "SRR522869"))
    efk = _key("r2read_tsol18_kmer_junction_EF__SRR646564")["value"]
    K("r2read_headline_tsol18_unit_to_flank_copies", f"split reads {ef}; junction 25-mers {efk} (Peru PE)",
      "unit end -> flank junctions per haploid genome [95 % interval] in the two libraries without excess at the locus "
      "(about two: not one array with one flank)", "r2_tsol18_junction_census.tsv; r2_tsol18_junction_kmer_copies.tsv",
      "keys r2read_tsol18_split_EF_copies__SRR646564 / __SRR522869, r2read_tsol18_kmer_junction_EF__SRR646564",
      "SRR646564, SRR522869", "text" + DER)
    fl = _key("r2read_tsol18_kmer_flank_5365_18098__SRR646564")["value"]
    fls = one(ss[(ss.tau_mode == "empirical excess (primary)") & (ss.target == "TSOL18_flank_control")
                 & (ss.variant == "depth | five libraries")], "flank control").supported_set_within_1p92
    K("r2read_headline_tsol18_flank_copies", f"25-mers {fl} (Peru PE); joint depth set {fls}",
      "copies per haploid genome of the flank 5,365-18,098 (about two)", "r2_tsol18_kmer_window_profile.tsv; " + src,
      "key r2read_tsol18_kmer_flank_5365_18098__SRR646564; target == TSOL18_flank_control, variant == 'depth | five libraries'",
      FIVE, "text" + DER)
    sp = _key("r2read_tsol18_spacer_length_bp")["value"]
    fit = {n: {l: _key(f"r2read_tsol18_model_M4_N{n}_compatible_observables__{l}")["value"] for l in ("SRR646564", "SRR522869")}
           for n in (4, 5)}
    if fit[4] != fit[5]:
        fail("M4 fit differs between 4 and 5 units in Peru PE / 454 Ti")
    K("r2read_headline_tsol18_arrangement_model_fit",
      f"{fit[4]['SRR646564']} observables (Peru PE), {fit[4]['SRR522869']} (454 Ti), with 4 or 5 complete units",
      "observables within their interval under the compatible model (two inverted arms of head-to-tail units, partial "
      "unit ends facing across the spacer, a flank copy at each outer end); arm sizes and order unresolved",
      "r2_tsol18_arrangement_fit.tsv", "keys r2read_tsol18_model_M4_N4/N5_compatible_observables__SRR646564 / __SRR522869",
      "SRR646564, SRR522869", "text" + DER)
    K("r2read_headline_tsol18_arrangement",
      f"units joined head to tail (HT junctions {_key('r2read_tsol18_split_HT_copies__SRR646564')['value'].split(' ')[0]} "
      f"per haploid genome, Peru PE); not one array with one flank (unit-to-flank junction "
      f"{_key('r2read_tsol18_split_EF_copies__SRR646564')['value'].split(' ')[0]}, flank {fl}); two partial unit ends "
      f"face each other across a {sp}-bp spacer; compatible model: two inverted arms of head-to-tail units with a flank "
      f"at each outer end ({fit[4]['SRR646564']} and {fit[4]['SRR522869']} observables); arm sizes and order unresolved",
      "TSOL18 arrangement in the wording of ruling 10 (the read team's statement), with its observables",
      "r2_tsol18_junction_census.tsv; r2_tsol18_kmer_window_profile.tsv; r2_tsol18_arrangement_fit.tsv",
      "keys of this section and of section A", "T. solium", "text" + DER)
    # ---- ruling 11: cross-species copy number, T. multiceps positive control
    src = "r2_tmul_array_reconciliation.tsv"
    rc = T(src)
    c = rc[rc.section.astype(str).str.startswith("c.") & (rc.quantity == "array units per haploid genome")]
    pb = _last_numbers(one(c[c.technology == "PacBio"], "PacBio c").estimate)
    il = _last_numbers(one(c[c.technology == "Illumina"], "Illumina c").estimate)
    il_k = il[:4]   # the four Illumina definitions (25-mers / reads); the mapping value is not a number-final part
    if len(pb) != 5 or len(il) != 4:
        fail(f"reconciliation cells changed: {pb} {il}")
    K("r2read_headline_tmul_shortread_kmer_array_units", rr(min(il_k), max(il_k), 1),
      "T. multiceps array units per haploid genome from the short reads (Illumina, four definitions: three 25-mer, one junction-read; ruling 11 'short-read 25-mer estimates'), min-max", src,
      "section c., quantity 'array units per haploid genome', technology Illumina: the four definitions (mapping value excluded)",
      "SRR3103080 (T. multiceps)", "range" + DER, value_raw=raw(*il_k))
    K("r2read_headline_tmul_longread_depth_array_units", rr(min(pb), max(pb), 1),
      "T. multiceps array units per haploid genome from long-read depth of the assembled isolate (PacBio, four definitions + "
      "assembly-based depth), min-max", src, "section c., technology PacBio: the five values", "SRR6902695-97 (T. multiceps)",
      "range" + DER, value_raw=raw(*pb))
    u = T("r2_tmul_pacbio_units_per_read.tsv")
    K("r2read_headline_tmul_max_consecutive_HT_units", int(u.max_head_to_tail_units.max()),
      "maximum number of consecutive head-to-tail units on one PacBio molecule of the assembled T. multiceps isolate",
      "r2_tmul_pacbio_units_per_read.tsv", "max(max_head_to_tail_units)", "SRR6902695-97 (T. multiceps)", "ok" + DER)
    asm = _key("r2read_tmul_assembly_unit_equivalents")
    a2 = re.search(r"([\d.]+) in the two arms", asm["value"])
    if not a2:
        fail("assembly unit equivalents text changed")
    K("r2read_headline_tmul_assembled_array_units", f"{float(a2.group(1)):.1f} (two arms)",
      "array units in the T. multiceps assembly (unit equivalents in the two assembled arms; 'ten units in two arms')",
      asm["source_file"], "key r2read_tmul_assembly_unit_equivalents", "T. multiceps assembly", "ok" + DER, value_raw=a2.group(1))
    al = T("r2_fig_xsp_18K_locus_alignment.tsv")
    arm2 = sorted(x for x in al.read_support.dropna().unique() if "not supported by reads" in str(x))
    if not arm2:
        fail("no 'not supported by reads' rows in r2_fig_xsp_18K_locus_alignment.tsv")
    K("r2read_headline_tmul_second_arm", "second (inverted) arm of the assembly not supported by reads",
      "T. multiceps: the assembly's second arm is an assembly duplication, not supported by long or short reads "
      "(one version of the arm-specific segment)", "r2_fig_xsp_18K_locus_alignment.tsv",
      f"read_support == '{arm2[0]}'", "SRR6902695-97, SRR3103080 (T. multiceps)", "text")
    q = T("r2_xsp_kmer_qc.tsv")
    pbr = T("r2_tmul_pacbio_read_stats.tsv")
    npb = int((pbr.run.astype(str) != "all").sum())
    nsp = q.groupby("species").run.nunique()
    K("r2read_headline_xsp_libraries_per_species",
      f"T. saginata {nsp.get('tsag', 0)} short-read runs; T. asiatica {nsp.get('tasi', 0)} short-read runs; T. multiceps "
      f"{nsp.get('tmul', 0)} short-read run + {npb} PacBio runs of the assembled isolate (two data types)",
      "runs on which each species' cross-species copy number rests (ruling 11 caveat: each species rests on two libraries)",
      "r2_xsp_kmer_qc.tsv; r2_tmul_pacbio_read_stats.tsv", "runs per species; PacBio runs (run != all)",
      "T. saginata, T. asiatica, T. multiceps", "text" + DER)
    v = T("r2_positive_control_verdict.tsv")
    r = one(v[v.control == "positive_control_tmul"], "positive_control_tmul")
    K("r2read_positive_control_tmul", r.verdict,
      f"T. multiceps positive control of the cross-species copy number: {r.verdict_text} Caveat (to be stated on the "
      f"figure / legend and in the text): {r.caveat}", "r2_positive_control_verdict.tsv",
      "control == positive_control_tmul: verdict", "T. multiceps", "text")
    # ---- ruling 12: TSA18
    fs = {run: _key(f"r2read_tsa18_fragment_sites__{run}")["value"] for run in ("SRR2890401", "SRR2890402")}
    kb = {run: _key(f"r2read_tsa18_kmers_form_B_specific__{run}")["value"].split(";")[0] for run in ("SRR2890401", "SRR2890402")}
    fb = {run: re.search(r"form-B fraction ([\d.]+)", x).group(1) for run, x in fs.items()}
    K("r2read_headline_tsa18_forms",
      f"one of the two published TSA18 forms in the reads of the sequenced isolate (form-B fraction of fragment-sites "
      f"{fb['SRR2890401']} and {fb['SRR2890402']}; form-B-specific 25-mers {kb['SRR2890401']} and {kb['SRR2890402']} copies)",
      "ruling 12: the T. saginata TSA18 forms are NOT copies within the sample examined; the general claim that sequence "
      "surveys mistook copies for alleles stays a hypothesis", "r2_tsag_tsa18_read_support.tsv",
      "keys r2read_tsa18_fragment_sites__<run>, r2read_tsa18_kmers_form_B_specific__<run>", "SRR2890401, SRR2890402",
      "text" + DER)
    # ---- ruling 13: genome size
    src = "r2_kmer_spectrum_summary.tsv"
    sp_ = one(T(src)[T(src).library == "SRR646564"], "spectrum SRR646564")
    g = [float(sp_.genome_size_excl_ctl_Mb_lambda_mode), float(sp_.genome_size_excl_ctl_Mb_lambda_busco25)]
    K("r2read_headline_genome_size_kmer_Mb", rr(min(g), max(g), 0),
      "genome size from the whole-read 21-mer spectrum of the complete Peruvian run (k-mer mass above the error trough / "
      "single-copy peak, control k-mers excluded; peak = mode or BUSCO 25-mer value), Mb", src,
      "library == SRR646564: genome_size_excl_ctl_Mb_lambda_mode, genome_size_excl_ctl_Mb_lambda_busco25", "SRR646564 (complete run)",
      "range" + DER, value_raw=raw(*g))
    dep = _key("r2read_depth_implied_genome_five")["value"]
    asmb = _key("r2read_assembly_size_Mb")["value"]
    K("r2read_headline_genome_size",
      f"{rr(min(g), max(g), 0)} Mb (21-mer spectrum, complete Peruvian run) beside {dep} (read depth, five libraries) and "
      f"{asmb} Mb assembled; no single size is claimed",
      "genome size statement of ruling 13", f"{src}; collapsed_summary.tsv", "keys r2read_headline_genome_size_kmer_Mb, "
      "r2read_depth_implied_genome_five, r2read_assembly_size_Mb", "T. solium", "text" + DER)
    # ---- TSO45-3A/5A-type copy: per-library range over its three diagnostic features (canonical counts)
    src = "r2_variant_counts_summary.tsv"
    S = T(src)
    S = S[(S.row_type == "library") & S.site_id.isin(["contig_04413:660:A", "contig_04413:664:T", "contig_04413:676:-"])]
    four = ["SRR522869", "SRR522868", "SRR646564", "SRR650708"]
    allf = []
    for lib in LIB5 + ["SRR644531"]:
        x = S[S.library == lib]
        if len(x) != 3:
            fail(f"TSO45-3A/5A rows {lib}")
        if lib == "SRR524725" or lib == "SRR644531":
            K(f"r2read_var_TSO45_3A5A_type__{lib}__counts", ", ".join(f"{int(a)}/{int(t)}" for a, t in zip(x.n_alt, x.total_ref_alt)),
              "TSO45-3A/5A-type copy: alt / informative fragments at A88V (660), R87S (664) and the 11-bp deletion (676), canonical count",
              src, "row_type == library, site_id in (660:A, 664:T, 676:-): n_alt/total_ref_alt", LAB[lib])
            continue
        fr = (100 * x.n_alt / x.total_ref_alt).astype(float)
        allf += list(fr)
        span = f(fr.min(), 0) if f(fr.min(), 0) == f(fr.max(), 0) else rr(fr.min(), fr.max(), 0)
        K(f"r2read_var_TSO45_3A5A_type__{lib}__pct_range", span + " %",
          "TSO45-3A/5A-type copy: alt fraction (%) over its three diagnostic features (A88V, R87S, 11-bp deletion), canonical count",
          src, "row_type == library, site_id in (660:A, 664:T, 676:-): 100 n_alt / total_ref_alt (min-max)", LAB[lib], "range" + DER,
          value_raw=raw(fr.min(), fr.max()))
    K("r2read_var_TSO45_3A5A_type__four_libraries_pct_range", rr(min(allf), max(allf), 0) + " %",
      "TSO45-3A/5A-type copy: alt fraction (%) over its three features in the four libraries where it is read-supported "
      "(454 Ti, 454 GS20, Peru PE, Peru MP); canonical count (duplicates excluded)", src,
      "as the per-library keys, min-max over 454 Ti, GS20, Peru PE, Peru MP", ", ".join(four), "range" + DER,
      value_raw=raw(min(allf), max(allf)))
    # ---- the canonical read count and the reconciliation
    src = "r2_variant_count_definition.tsv"
    d = one(T(src)[T(src).definition_id == "C"], "canonical definition")
    K("r2read_variant_count_canonical_definition",
      f"{d.unit_counted}; {d.records_used}; base quality {d.base_quality}; MAPQ {d.mapq}; duplicates {d.duplicates}",
      "the one counting rule of every quoted read count at the published-variant sites (H69Y, TSOL16 A/B-type, TSO45-type)",
      src, "definition_id == C", "all T. solium libraries", "text")
    src = "r2_variant_count_reconciliation.tsv"
    rcn = T(src)
    dif = rcn[~rcn.same_as_canonical.astype(bool)]
    if (dif.count_definition_id == "C").any() or not dif.recount_reproduces_table.isin(["yes", "not recounted (indel)"]).all():
        fail("reconciliation: a canonical-rule table differs, or a difference is not reproduced")
    K("r2read_variant_count_reconciliation",
      f"{len(rcn)} library x site x table rows; {len(dif)} differ from the canonical count, all in tables with another "
      f"labelled rule (count_definition); {int((dif.recount_reproduces_table == 'yes').sum())} of them reproduced exactly "
      f"by an independent recount from the BAMs under the table's own rule, "
      f"{int((dif.recount_reproduces_table == 'not recounted (indel)').sum())} indel rows are a different quantity",
      "audit of every table that states a count at the diagnostic sites", src,
      "rows; same_as_canonical; recount_reproduces_table", "nine T. solium libraries", "text" + DER)


# =====================================================================================================================
# N. Evidential tables of 95 (final integration, 2026-12-13): genome size side by side, TSA18 forms, per-locus span / CDS
# =====================================================================================================================
def _span2(lo, hi):
    return f(lo, 2) if f(lo, 2) == f(hi, 2) else rr(lo, hi, 2)


def section_N():
    # ---- genome size (ruling 13; S-005): GenomeScope2 beside the model-free spectrum; the three reported rows = keys of M
    src = "r2_genome_size_comparison.tsv"
    g = T(src)
    rep = g[g.role.astype(str).str.startswith("reported")]
    if sorted(rep.row_id) != ["assembly_reported", "depth_five_reported", "kmer21_SRR646564_reported"]:
        fail("genome-size table: the three reported rows changed")
    for rid, key in (("kmer21_SRR646564_reported", "r2read_headline_genome_size_kmer_Mb"), ("depth_five_reported", "r2read_depth_implied_genome_five"),
                     ("assembly_reported", "r2read_assembly_size_Mb")):
        tv = one(g[g.row_id == rid], rid).value.replace(" Mb", "")
        if tv != _key(key)["value"].replace(" Mb", ""):
            fail(f"genome-size table row {rid} ({tv}) differs from key {key} ({_key(key)['value']})")
    r = one(g[g.row_id == "genomescope2_SRR646564_beside"], "GenomeScope2 beside")
    K("r2read_headline_genome_size_genomescope2_Mb", r.value.replace(" Mb", ""),
      "genome size by GenomeScope2 fitted to the 21-mer spectrum of the complete Peruvian run, haploid length with ploidy 1 "
      "and 2 (min-max), Mb; stated beside the model-free 245-253 Mb", src, "row_id == genomescope2_SRR646564_beside: value",
      "SRR646564 (complete run)", "range" + DER, value_raw=raw(r.value_lo_Mb, r.value_hi_Mb))
    rl = g.role.astype(str).str.extract(r"^(reported|beside|definition detail|context|not used)")[0].fillna("other")
    K("r2read_genome_size_table_rows", f"{len(g)} rows: {', '.join(f'{k} {v}' for k, v in rl.value_counts().sort_index().items())}",
      "rows of the genome-size comparison table (every estimate side by side; ruling 13: no single size is claimed) by role",
      src, "rows; role", "T. solium", "text" + DER)
    # ---- TSA18 (ruling 12; S-053): one key per cell of the evidential table
    src = "r2_tsa18_evidence_table.tsv"
    t = T(src)
    if len(t) != 8 or t.key.duplicated().any():
        fail("TSA18 evidential table: 8 cells with distinct keys expected")
    for _, r in t.iterrows():
        K(r.key, r.cell, f"TSA18 evidential table cell ({r.form}, {r.run}, {r.method}): {r.count_definition}"
          + (f"; detail: {r.detail}" if isinstance(r.detail, str) and r.detail else ""), src,
          f"key == {r.key}: cell (n_supporting / n_denominator, fraction_or_copies, interval_95)", r.library, "text",
          value_raw=raw(r.n_supporting, r.n_denominator, r.fraction_or_copies, r.interval_95))
    # ---- T. multiceps 18K per-locus value: span (canonical) vs CDS only (review S-004 (3): 0.79 vs 0.95)
    src = "r2_xsp_per_locus_feature_comparison.tsv"
    x = one(T(src).query("species == 'tmul' and named_type == '18K'"), "tmul 18K per-locus row")
    K("r2read_xsp_tmul_18K_per_locus_span",
      f"{_span2(x.per_locus_span_min, x.per_locus_span_max)} per assembled copy (12 loci; sum {f(x.sum_span, 1)}; single-copy sum "
      f"{rr(x.null_lo_independent, x.null_hi_independent, 1)} for independent loci, {rr(x.null_lo_identical, x.null_hi_identical, 1)} for identical copies)",
      "CANONICAL per-locus value of the T. multiceps 18K loci: median over all 25-mers of the locus SPAN of read copies per "
      "assembled copy (run SRR3103080) - the quantity of the named-type sum, its nulls and the locus calls; 11 of the 12 loci "
      "have no assembly-unique 25-mer, so the value is the family's read copies divided equally among the assembled copies "
      "(not twelve independent confirmations)", src, "species == tmul, named_type == 18K: per_locus_span_min/max, sum_span, null_*",
      "SRR3103080 (T. multiceps)", "range" + DER, value_raw=raw(x.per_locus_span_min, x.per_locus_span_max, x.sum_span))
    K("r2read_xsp_tmul_18K_per_locus_CDS_only",
      f"{_span2(x.per_locus_CDS_min, x.per_locus_CDS_max)} per assembled copy (12 loci; sum {f(x.sum_CDS, 1)})",
      "ANOTHER QUANTITY, not the per-locus value: the same estimator over the CDS union only (25-mers of the coding sequence; "
      "feature == CDS rows of r2_xsp_kmer_copy_number_loci.tsv / r2_fig_xsp_copy_number.tsv); the 0.95 that a figure took "
      "from the CDS rows", src, "species == tmul, named_type == 18K: per_locus_CDS_min/max, sum_CDS",
      "SRR3103080 (T. multiceps)", "range" + DER, value_raw=raw(x.per_locus_CDS_min, x.per_locus_CDS_max, x.sum_CDS))


# =====================================================================================================================
# old vs new
# =====================================================================================================================
def old_vs_new(keys):
    import hashlib
    want = KEYFILE_SHA256.read_text().split()[0]
    got = hashlib.sha256(KEYFILE.read_bytes()).hexdigest()
    if got != want:
        fail(f"frozen round-1 key table {KEYFILE.name}: sha256 {got} != recorded {want}")
    kn = pd.read_csv(KEYFILE, sep="\t", dtype=str, keep_default_na=False)
    old = kn[kn.name.str.match(r"^(readcn_|read_)")]
    kv = {r["name"]: r for r in ROWS}
    fd = T("family_dosage.tsv")
    groups = set(fd.group.astype(str))
    cl = set(T("copy_number_cross_library.tsv").target_id.astype(str))
    af = T("af_depth_compatibility.tsv")
    gr = T("gene_ratio_context.tsv")
    vfl = T("variants_family_loci.tsv")
    out = []

    def new(k):
        if k not in kv:
            fail(f"old_vs_new refers to missing key {k}")
        return kv[k]["value"]
    PK = {t: PRIMARY_KEY[(t, v)] for (t, v) in PRIMARY_KEY}
    body_da = PRIMARY_KEY[("TSOL18_unit_body", "depth + allele fraction | five libraries")]
    cds_da = PRIMARY_KEY[("TSOL18_CDS_span", "depth + allele fraction | five libraries")]
    t16_d = PRIMARY_KEY[("TSOL16_contig", "depth | five libraries")]
    t16_da = PRIMARY_KEY[("TSOL16_contig", "depth + allele fraction | five libraries")]
    t31 = PRIMARY_KEY[("Tso31_L012_control", "depth | five libraries")]
    GROUPMAP = {"readcn_family_dosage__complete_models": ("OAF_complete_models", "tier_complete_models"),
                "readcn_family_dosage__modelled_loci": ("OAF_modelled (52 miniprot loci)", "tier_modelled"),
                "readcn_family_dosage__all_loci": ("OAF_all_loci (modelled + ORF-only)", "all_OAF_88"),
                "readcn_family_dosage__oncA_like": ("oncA_like", "oncA_like_38")}
    for _, o in old.iterrows():
        k = o["name"]
        rec = dict(old_key=k, old_value=o.value, old_source_file=o.source_file, source_rows_exist="", new_group_key_to_use="",
                   new_key="", new_value="", status="", reason="")
        if k in GROUPMAP:
            og, ng = GROUPMAP[k]
            ex = og in groups
            rec.update(source_rows_exist="no: group key renamed in family_dosage.tsv" if not ex else "yes",
                       new_group_key_to_use=f"group == '{ng}' (sample_id == ACROSS_LIBRARIES, repeat_set == 'all loci')",
                       new_key=f"r2read_dosage__{ng}__all_loci__five; r2read_dosage__{ng}__all_loci__illumina; r2read_dosage__{ng}__all_loci__gene_equivalents_five",
                       new_value=f"five {new(f'r2read_dosage__{ng}__all_loci__five')}; Illumina {new(f'r2read_dosage__{ng}__all_loci__illumina')}; {new(f'r2read_dosage__{ng}__all_loci__gene_equivalents_five')}",
                       status="replaced",
                       reason="family_dosage.tsv regenerated on the frozen final loci (freeze1; 88 OAF / 38 oncA-like) by 55; round-0 group keys no longer exist. Old value was a median (range); new keys give min-max per library set (five / Illumina)")
        elif k == "readcn_tsol18_unit":
            ex = any(t.startswith("UNIT|TSOL18_unit|") for t in cl)
            rec.update(source_rows_exist="yes (target_id renamed to UNIT|TSOL18_unit|...; see r2_superseded_files.tsv)" if ex else "no",
                       new_key=f"{body_da}__supported_set; {body_da}__continuous_N", new_value=f"{new(body_da + '__supported_set')}; {new(body_da + '__continuous_N')}",
                       status="replaced",
                       reason="five-library median of the whole 1-5363 unit (inflated by the two partial unit ends; GA IIx raw upper end) replaced by the joint likelihood on the unit body: 4-5 complete units per haploid genome")
        elif k == "readcn_tsol18_cds":
            rec.update(source_rows_exist="yes", new_key=f"{cds_da}__supported_set; {cds_da}__continuous_N",
                       new_value=f"{new(cds_da + '__supported_set')}; {new(cds_da + '__continuous_N')}", status="replaced",
                       reason="per-library median (range incl. the GA IIx raw 8.0) replaced by the joint likelihood of the CDS span (GA IIx raw values only as that library)")
        elif k == "readcn_tsol16_contig":
            rec.update(source_rows_exist="yes", new_key=f"{t16_d}__supported_set; {t16_d}__continuous_N",
                       new_value=f"{new(t16_d + '__supported_set')}; {new(t16_d + '__continuous_N')}", status="replaced",
                       reason="median (range) replaced by the joint likelihood (depth, five libraries); 'about four copies'")
        elif k == "readcn_tso31":
            rec.update(source_rows_exist="yes", new_key=f"{t31}__supported_set; {t31}__continuous_N",
                       new_value=f"{new(t31 + '__supported_set')}; {new(t31 + '__continuous_N')}", status="replaced",
                       reason="single-copy control now reported from the joint likelihood (depth, five libraries)")
        elif k.endswith("_compatible_N_all_libraries"):
            nk = {"readcn_tsol18_unit_compatible_N_all_libraries": body_da, "readcn_tsol18_cds_compatible_N_all_libraries": cds_da,
                  "readcn_tsol16_contig_compatible_N_all_libraries": t16_da}[k]
            ex = (af.sample_id.astype(str).str.startswith("N compatible in each")).any()
            rec.update(source_rows_exist="yes (superseded rows; r2_superseded_files.tsv)" if ex else
                       ("removed from the current table (final integration 2026-12-13, ruling 10); round-1 rows in "
                        "superseded_round1/af_depth_compatibility.round1_integer_columns.tsv"
                        if (RES / "superseded_round1/af_depth_compatibility.round1_integer_columns.tsv").exists() else "no"),
                       new_key=nk + "__supported_set",
                       new_value=new(nk + "__supported_set"), status="replaced" if "tsol18_unit" not in k else "withdrawn: 'N = 5 / only integer compatible with every library' is not supported (misspecified whole-unit model); replaced by the supported set",
                       reason="intersection of per-library integer sets replaced by one joint likelihood (depth + allele fraction, five libraries, library term tau)")
        elif k == "readcn_genome_frac_ge1_5":
            rec.update(source_rows_exist="yes", new_key="r2read_frac_assembly_ge1_5_five", new_value=new("r2read_frac_assembly_ge1_5_five"),
                       status="unchanged: reproduced (r2_collapsed_composition.tsv totals equal collapsed_summary.tsv)", reason="same table, same value")
        elif k == "readcn_read_implied_genome_mb":
            rec.update(source_rows_exist="yes", new_key="r2read_depth_implied_genome_five", new_value=new("r2read_depth_implied_genome_five"),
                       status="unchanged: reproduced", reason="same table, same value; k-mer genome size now beside it (r2read_spec_G_*)")
        elif k.startswith("readcn_gene_frac_ge1_5__"):
            sub = k.split("__")[1]
            m = {"all_genes": ("all_WBPS_genes", "r2read_prop_ge1_5__all_WBPS_genes_nonfamily__range_five"),
                 "oaf_loci": ("OAF (all loci)", "r2read_prop_ge1_5__all_OAF_88__range_five"),
                 "oncA_like": ("oncA_like", "r2read_prop_ge1_5__oncA_like_38__range_five"),
                 "large_orthogroups": (None, "r2read_prop_ge1_5__genes_in_orthogroups_ge10_tsol_nonfamily__range_five")}[sub]
            ex = (gr.set == m[0]).any() if m[0] else True
            rec.update(source_rows_exist=("yes, but on the round-0 locus list" if ex and sub in ("oaf_loci", "oncA_like") else ("yes" if ex else "no")),
                       new_key=m[1], new_value=new(m[1]), status="replaced",
                       reason=("final loci (freeze1) instead of the round-0 list" if sub in ("oaf_loci", "oncA_like") else
                               "comparison class now WITHOUT the family genes ('_nonfamily'), the class used for every effect size; the old value included them"))
        elif k.startswith("readcn_oaf_round0_list__"):
            rec.update(source_rows_exist="yes (round-0 list)", new_key="r2read_dosage__all_OAF_88__all_loci__n_loci; r2read_dosage__tier_modelled__all_loci__n_loci; r2read_dosage__tier_orf_only_fragments__all_loci__n_loci",
                       new_value=f"{new('r2read_dosage__all_OAF_88__all_loci__n_loci')}; {new('r2read_dosage__tier_modelled__all_loci__n_loci')}; {new('r2read_dosage__tier_orf_only_fragments__all_loci__n_loci')}",
                       status="withdrawn: round-0 locus list replaced by the frozen final loci", reason="the read module now uses the 88 OAF / 38 oncA-like loci of freeze1 (66 shared with round 0, 22 added)")
        elif k == "read_h69y_noninterpretable_library":
            rec.update(source_rows_exist="yes (af_depth_compatibility.tsv, superseded for N)", new_key="r2read_var_H69Y__SRR644531__alt_over_total; r2read_var_H69Y__SRR644531__noBQ",
                       new_value=f"{new('r2read_var_H69Y__SRR644531__alt_over_total')} fragments (BQ >= 20); {new('r2read_var_H69Y__SRR644531__noBQ')} without BQ filter",
                       status="replaced", reason="old value counted reads (pileup); round 2 counts fragments under a stated filter (r2_variant_counts_summary.tsv)")
        elif k == "read_fixed_mex_vs_peru_sites":
            fx = vfl[vfl.site_fixed_mex_vs_peru.fillna("").astype(str) != ""].drop_duplicates(["contig", "pos"]) if "site_fixed_mex_vs_peru" in vfl.columns else None
            rec.update(source_rows_exist=("yes; recomputed with 08's rule on the current file: " + str(len(fx))) if fx is not None else "no: column missing",
                       status="unchanged: not recomputed this round", reason="variants_family_loci.tsv rewritten by 56 (p columns removed; AF-shift flag redefined) but the fixed-site flag column is unchanged")
        elif k == "read_fixed_mex_vs_peru_sites_in_cds":
            rec.update(source_rows_exist="yes" if "consequence" in vfl.columns else "no", status="unchanged: not recomputed this round",
                       reason="depends on the unchanged fixed-site flag")
        else:
            rec.update(source_rows_exist="not checked (table not touched in round 2)", status="unchanged: not recomputed this round",
                       reason="outside the round-2 read-based tasks")
        out.append(rec)
    return pd.DataFrame(out)


def main():
    for sec in (section_A, section_B, section_C, section_D, section_E, section_F, section_H, section_I, section_J, section_K, section_L, section_M, section_N):
        sec()
    # supersedes for the primary joint-likelihood keys
    sup = {PRIMARY_KEY[("TSOL18_unit_body", "depth + allele fraction | five libraries")] + "__supported_set": "readcn_tsol18_unit; readcn_tsol18_unit_compatible_N_all_libraries",
           PRIMARY_KEY[("TSOL18_CDS_span", "depth + allele fraction | five libraries")] + "__supported_set": "readcn_tsol18_cds; readcn_tsol18_cds_compatible_N_all_libraries",
           PRIMARY_KEY[("TSOL16_contig", "depth | five libraries")] + "__supported_set": "readcn_tsol16_contig",
           PRIMARY_KEY[("TSOL16_contig", "depth + allele fraction | five libraries")] + "__supported_set": "readcn_tsol16_contig_compatible_N_all_libraries",
           PRIMARY_KEY[("Tso31_L012_control", "depth | five libraries")] + "__supported_set": "readcn_tso31",
           "r2read_dosage__tier_complete_models__all_loci__five": "readcn_family_dosage__complete_models",
           "r2read_dosage__tier_modelled__all_loci__five": "readcn_family_dosage__modelled_loci",
           "r2read_dosage__all_OAF_88__all_loci__five": "readcn_family_dosage__all_loci",
           "r2read_dosage__oncA_like_38__all_loci__five": "readcn_family_dosage__oncA_like",
           "r2read_prop_ge1_5__all_OAF_88__range_five": "readcn_gene_frac_ge1_5__oaf_loci",
           "r2read_prop_ge1_5__oncA_like_38__range_five": "readcn_gene_frac_ge1_5__oncA_like",
           "r2read_prop_ge1_5__all_WBPS_genes_nonfamily__range_five": "readcn_gene_frac_ge1_5__all_genes",
           "r2read_prop_ge1_5__genes_in_orthogroups_ge10_tsol_nonfamily__range_five": "readcn_gene_frac_ge1_5__large_orthogroups",
           "r2read_dosage__all_OAF_88__all_loci__n_loci": "readcn_oaf_round0_list__all",
           "r2read_var_H69Y__SRR644531__alt_over_total": "read_h69y_noninterpretable_library"}
    for r in ROWS:
        if r["name"] in sup:
            r["supersedes"] = sup[r["name"]]
    df = pd.DataFrame(ROWS)[["name", "value", "value_raw", "definition", "source_file", "selector", "libraries_or_species", "status", "supersedes"]]
    ov = old_vs_new(df)
    df.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    ov.to_csv(OUT_OLDNEW, sep="\t", index=False, lineterminator="\n")
    sec = df.name.str.extract(r"^r2read_([a-z0-9]+)")[0].value_counts()
    print(f"90_r2_key_numbers: {len(df)} keys written to {OUT.relative_to(REPO)}; {len(ov)} old keys in {OUT_OLDNEW.relative_to(REPO)}")
    print(sec.to_string())


if __name__ == "__main__":
    try:
        main()
    except SystemExit as e:
        if e.code not in (None, 0):
            print(e, file=sys.stderr)
            sys.exit(1)
        raise
