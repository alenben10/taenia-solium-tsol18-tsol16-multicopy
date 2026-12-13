#!/usr/bin/env python
"""42: which arrangements of the TSOL18 locus are compatible with the reads (round 2, S1-01).

Each candidate arrangement is an ordered list of oriented pieces of the haploid genome; predictions are derived
from that list by one generic walker (no hand-entered predictions):
  U = contig_01408:1-5363 (complete unit); Ue4611 / Ue5062 = partial unit ends 4611-5363 / 5062-5363;
  F = flank 5365-18098; Fp10750 = flank piece 10750-10859; Fp9205 = flank piece 9205-9235;
  X97 = contig_05397, X89 = contig_05389 (the two continuations of the flank end); SP = the unassembled spacer
  sequence (~146 nt); UNK = unknown non-unit sequence at an outer end.  '+' / '-' = orientation.
Junction between consecutive pieces = (exit breakend of the first, entry breakend of the second), classified
as HT, EF, INV_4610, INV_5061, SPACER_9235, SPACER_10859, END_05397, END_05389, or as reads that the census
would put in an OTHER class (unit start entered from non-unit sequence, unit end / flank end leaving to anything
else).  Coverage observables = number of pieces covering a reference point (CTRL_*) or covering two adjacent
reference bases (REF_*).  CENTER = number of places where unit sequence on one strand faces unit sequence on
the other strand across < 1 kb of non-unit sequence (predicts same-strand unit-unit read pairs).
Models (N = complete units; a + b = N where two arms/blocks exist; the split a/b does not change any prediction):
  M1   one head-to-tail run of N units, one flank (the statement superseded in round 2)
  M1b  M1 plus a second, unattached flank copy (flank ~2 without a second unit-end -> flank junction)
  M2a  referee's simplest fit: two separate head-to-tail blocks in unrelated places, each starting with a
       partial unit end preceded by a short inverted flank piece, each ending in a flank copy
  M3   T. multiceps-like palindrome: N units in two inverted arms around the flank (flank as the spacer)
  M4   two inverted arms of head-to-tail units whose partial ends face each other across a ~326-bp spacer made
       of the two short inverted flank pieces (linkage seen in 454 reads and same-strand pairs), each arm ending
       outward in a flank copy (one continues into contig_05397, the other into contig_05389)
  M4b  M4 with only one arm ending in a flank (other arm's outer unit end leaves to unknown sequence)
Observed values: results/read_based/r2_tsol18_junction_census.tsv (split-read copies with NB intervals; the
CENTER read-pair row) and r2_tsol18_junction_kmer_copies.tsv / r2_tsol18_kmer_window_profile.tsv (k-mer
copies; segment intervals from the BUSCO per-gene spread).  Compatible = predicted value inside the interval.
Goodness of fit = summed negative-binomial deviance of the split-read counts (mu = predicted x single-copy
expectation, shape from the BUSCO controls; predicted 0 replaced by 0.02 copies); also with one free
library scale factor (absorbs a uniform library excess such as the GA IIx GC effect).  No p-values.
Outputs: results/read_based/r2_tsol18_arrangement_models.tsv, r2_tsol18_arrangement_fit.tsv
Command (repo root): nice -n 10 python workflow/12_reads/42_tsol18_arrangement_models.py

Round-2 extension (sub-team B1-copy-number; existing columns and rows unchanged, rows and columns added):
  * Explicit arm splits: for N = 3..7 and every split a + b = N, model 'M4s_N{N}_a{a}_b{b}' (a, b >= 1; family
    M4s) and 'M5_N{N}_a{a}_b{b}' (a = 0 or b = 0; family M5): one arm holds NO complete unit, i.e. an inverted
    partial unit end directly followed by the inverted flank (as at the start of the T. multiceps array).  The
    original M4_N{N} rows (split a = N//2) are kept.  New columns arm_a, arm_b (NA for the original families).
  * Same-strand read pairs of the mate-pair library SRR650708 as an explicit observable that tests arm sizes.
    Observed (counted here): pairs on contig_01408 with both mates primary, non-duplicate, mapped to the contig,
    on the same strand; counted once (read 1); each mate classed by its alignment start: B = unit body 1-4609,
    P = partial-end / unit-end segment 4611-5363, FP = flank 5365-8000, FS = flank 9204-10860 (contains the two
    spacer pieces), FO = other flank.  Classes SS_<x>_<y> (and SS_B_B split into FF / RR).
    Predicted: every model's segment string is laid out as a molecule; for each insert d of the library's RF
    (long-insert) distribution (pairs at 400 BUSCO points, d 1000-6000 bp, 50-bp bins) and of its FR short-insert
    distribution (d 100-1000, 25-bp bins; weight = FR / RF pairs per point; mates inward) and each molecule position
    p, the two mates (read length 92, outward RF orientation) are mapped back to reference coordinates and
    strands; predicted copies of a class = sum_d w(d) #{p in class} / E_w[d] (unit: pairs spanning one single-copy
    point), plus a background = beta x (pairs of that class irrespective of strand), beta = the rate of same-strand
    pairs at the BUSCO points / RF pairs there (circularisation chimeras).  Observed copies = n / E, E = mean RF
    pairs (d 1000-6000) spanning a BUSCO point; 95 % NB interval (shape from the point counts).  Compatible =
    predicted copies inside the interval.  These rows carry evidence = 'read_pairs (same-strand, mate-pair
    geometry)' in r2_tsol18_arrangement_fit.tsv, and SUMMARY_MP_PAIRS rows per model.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

_s = importlib.util.spec_from_file_location("lc", Path(__file__).with_name("49_r2_locus_common.py"))
lc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(lc)

C18 = "01408"
PIECES = {  # name -> (contig, start, end) ; None for unassembled
    "U": (C18, 1, 5363), "Ue4611": (C18, 4611, 5363), "Ue5062": (C18, 5062, 5363), "F": (C18, 5365, 18098),
    "Fp10750": (C18, 10750, 10859), "Fp9205": (C18, 9205, 9235), "X97": ("05397", 1, 1608),
    "X89": ("05389", 1, 1611), "SP": None, "UNK": None,
}
LEN = {"SP": 146, "UNK": 10 ** 6}
UNITLIKE = {"U", "Ue4611", "Ue5062"}
JCLASS = {
    frozenset({(C18, 5363, "R"), (C18, 1, "L")}): "HT",
    frozenset({(C18, 5363, "R"), (C18, 5365, "L")}): "EF",
    frozenset({(C18, 4611, "L"), (C18, 10750, "L")}): "INV_4610",
    frozenset({(C18, 5062, "L"), (C18, 9205, "L")}): "INV_5061",
    frozenset({(C18, 9235, "R"), "unassembled"}): "SPACER_9235",
    frozenset({(C18, 10859, "R"), "unassembled"}): "SPACER_10859",
    frozenset({(C18, 18098, "R"), ("05397", 1, "L")}): "END_05397",
    frozenset({(C18, 18098, "R"), ("05389", 1611, "R")}): "END_05389",
}
OBS = ["HT", "EF", "INV_4610", "INV_5061", "SPACER_9235", "SPACER_10859", "END_05397", "END_05389",
       "UNITSTART_OTHER", "UNITEND_OTHER", "FLANKEND_OTHER", "FLANKSTART_OTHER", "REF_4611", "REF_5062", "REF_9205", "REF_9235",
       "REF_10750", "REF_10859", "CTRL_unit_2500", "CTRL_unit_4800", "CTRL_unit_5200", "CTRL_flank_7000",
       "CTRL_flank_10800", "CTRL_flank_12000", "CTRL_flank_15000", "CENTER", "LINK_SPACER_BOTH", "LINK_ARMS_BOTH",
       "OTHER_JUNCTION"]
PRESENCE = {"CENTER", "LINK_SPACER_BOTH", "LINK_ARMS_BOTH"}   # judged by presence / absence
CENSUS_ID = {"UNITSTART_OTHER": "OTHER_at_contig_01408:1L", "UNITEND_OTHER": "OTHER_at_contig_01408:5363R",
             "FLANKEND_OTHER": "OTHER_at_contig_01408:18098R", "FLANKSTART_OTHER": "OTHER_at_contig_01408:5365L",
             "CENTER": "CENTER_4611_5062"}
REFPOS = {"REF_4611": 4610, "REF_5062": 5061, "REF_9205": 9204, "REF_9235": 9235, "REF_10750": 10749,
          "REF_10859": 10859}
CTRLPOS = {"CTRL_unit_2500": 2500, "CTRL_unit_4800": 4800, "CTRL_unit_5200": 5200, "CTRL_flank_7000": 7000,
           "CTRL_flank_10800": 10800, "CTRL_flank_12000": 12000, "CTRL_flank_15000": 15000}
KMER_SEG = {"unit body 1-4609": "CTRL_unit_2500", "unit end 4611-5061": "CTRL_unit_4800",
            "unit end 5063-5363": "CTRL_unit_5200", "flank 5365-9204": "CTRL_flank_7000",
            "flank piece 10750-10859": "CTRL_flank_10800", "flank 10860-18098": "CTRL_flank_12000"}


def exit_be(p, st):
    c = PIECES[p]
    if c is None:
        return "unassembled"
    return (c[0], c[2], "R") if st == "+" else (c[0], c[1], "L")


def entry_be(p, st):
    c = PIECES[p]
    if c is None:
        return "unassembled"
    return (c[0], c[1], "L") if st == "+" else (c[0], c[2], "R")


def predict(model):
    out = dict.fromkeys(OBS, 0)
    for (p1, s1), (p2, s2) in zip(model[:-1], model[1:]):
        a, b = exit_be(p1, s1), entry_be(p2, s2)
        if a == "unassembled" and b == "unassembled":
            continue
        cls = JCLASS.get(frozenset({a, b}))
        if cls:
            out[cls] += 1
            continue
        ends = {a, b}
        hit = False
        for be, ob in (((C18, 1, "L"), "UNITSTART_OTHER"), ((C18, 5363, "R"), "UNITEND_OTHER"),
                       ((C18, 18098, "R"), "FLANKEND_OTHER"), ((C18, 5365, "L"), "FLANKSTART_OTHER")):
            if be in ends:   # a read crossing this junction is 'other' at every catalogued breakend it touches
                out[ob] += 1
                hit = True
        if not hit:
            out["OTHER_JUNCTION"] += 1
    for p, st in model:
        c = PIECES[p]
        if c is None or c[0] != C18:
            continue
        for k, pos in REFPOS.items():
            out[k] += int(c[1] <= pos and pos + 1 <= c[2])
        for k, pos in CTRLPOS.items():
            out[k] += int(c[1] <= pos <= c[2] and pos + 1 <= c[2])
    # facing unit sequence on opposite strands across < 1 kb of non-unit sequence
    for i, (p, st) in enumerate(model):
        if p not in UNITLIKE:
            continue
        gap = 0
        for q, sq in model[i + 1:]:
            if q in UNITLIKE:
                if sq != st and gap < 1000:
                    out["CENTER"] += 1
                break
            c = PIECES[q]
            gap += LEN.get(q, 0) if c is None else c[2] - c[1] + 1
    # one molecule carrying both spacer pieces / both partial unit ends (adjacent within < 1 kb)
    names = [p for p, _ in model]
    for i, a in enumerate(names):
        for j in range(i + 1, min(len(names), i + 6)):
            if {a, names[j]} == {"Fp9205", "Fp10750"} and j - i <= 3:
                out["LINK_SPACER_BOTH"] += 1
            if {a, names[j]} == {"Ue4611", "Ue5062"}:
                out["LINK_ARMS_BOTH"] += 1
    return out


def seg(*items):
    return [(x[:-1], x[-1]) for x in items]


def models():
    M = []
    for N in range(3, 8):
        M.append(("M1", N, "one head-to-tail array of N units, one flank",
                  seg("UNK+", *["U+"] * N, "F+", "X97+", "UNK+")))
        M.append(("M1b", N, "M1 plus an unattached second flank copy",
                  seg("UNK+", *["U+"] * N, "F+", "X97+", "UNK+", "UNK+", "F+", "X89-", "UNK+")))
        a = N // 2
        b = N - a
        M.append(("M2a", N, "two separate head-to-tail blocks, each: inverted flank piece, partial unit end, units, flank",
                  seg("UNK+", "SP+", "Fp10750-", "Ue4611+", *["U+"] * a, "F+", "X97+", "UNK+", "UNK+",
                      "SP+", "Fp9205-", "Ue5062+", *["U+"] * b, "F+", "X89-", "UNK+")))
        M.append(("M3", N, "T. multiceps-like palindrome: arms of units around the flank",
                  seg("UNK+", *["U+"] * a, "F+", *["U-"] * b, "UNK+")))
        M.append(("M4", N, "inverted arms of head-to-tail units, partial ends facing across a ~326-bp spacer of two "
                           "inverted flank pieces, each arm ending outward in a flank copy (05389 / 05397)",
                  seg("UNK+", "X89+", "F-", *["U-"] * a, "Ue4611-", "Fp10750+", "SP+", "Fp9205-", "Ue5062+",
                      *["U+"] * b, "F+", "X97+", "UNK+")))
        M.append(("M4b", N, "M4 with only one arm ending in a flank",
                  seg("UNK+", *["U-"] * a, "Ue4611-", "Fp10750+", "SP+", "Fp9205-", "Ue5062+",
                      *["U+"] * b, "F+", "X97+", "UNK+")))
    return M


def nb_dev(n, mu, k):
    n = float(n)
    t1 = n * np.log(n / mu) if n > 0 else 0.0
    if np.isfinite(k):
        t2 = (n + k) * np.log((n + k) / (mu + k))
    else:
        t2 = n - mu
    return 2 * (t1 - t2)


def main():
    cen = pd.read_csv(lc.RES / "r2_tsol18_junction_census.tsv", sep="\t")
    kc = lc.RES / "r2_tsol18_junction_kmer_copies.tsv"
    kw = lc.RES / "r2_tsol18_kmer_window_profile.tsv"
    kj = pd.read_csv(kc, sep="\t") if kc.exists() else pd.DataFrame()
    ks = pd.read_csv(kw, sep="\t") if kw.exists() else pd.DataFrame()
    mrows, frows = [], []
    mp = mp_library()
    mp_obs = mp_observed()
    for fam, N, desc, mod, *ab in models() + split_models():
        pr = predict(mod)
        name = f"{fam}_N{N}" if not ab else f"{fam}_N{N}_a{ab[0]}_b{ab[1]}"
        pp = predict_pairs(mod, mp)
        mrows.append(dict(model=name, family=fam, complete_units_N=N, description=desc,
                          segments=" ".join(f"{p}{s}" for p, s in mod),
                          **{f"pred_{k}": v for k, v in pr.items()},
                          arm_a=(ab[0] if ab else np.nan), arm_b=(ab[1] if ab else np.nan),
                          **{f"pred_{k}": v for k, v in pp.items()}))
        frows += mp_fit_rows(name, fam, N, pp, mp, mp_obs)
        for run in lc.RUNS:
            obs_rows = []
            sp = cen[(cen.library == run) & (cen.evidence_type == "split_reads")].set_index("junction_id")
            pp = cen[(cen.library == run) & (cen.evidence_type == "read_pairs")].set_index("junction_id")
            for o in OBS:
                if o == "OTHER_JUNCTION":
                    continue
                cid = CENSUS_ID.get(o, o)
                lk = cen[(cen.library == run) & (cen.evidence_type == "split_read_chain")].set_index("junction_id")
                src = pp if o == "CENTER" else lk if o.startswith("LINK_") else sp
                if cid not in src.index:
                    continue
                r = src.loc[cid]
                obs_rows.append(dict(model=name, family=fam, complete_units_N=N, library=run, observable=o,
                                     evidence=("read_pairs (same-strand unit-unit)" if o == "CENTER" else
                                               "split_read_chain" if o.startswith("LINK_") else "split_reads"),
                                     predicted=pr[o], observed_n=r.n, observed_copies=r.copies,
                                     interval_lo=r.copies_lo95, interval_hi=r.copies_hi95,
                                     sc_expect=r.sc_expect_mean, shape=r.sc_nb_shape))
            if len(kj):
                for _, r in kj[(kj.library == run) & (kj.feature_type == "junction")].iterrows():
                    if r.feature in pr:
                        obs_rows.append(dict(model=name, family=fam, complete_units_N=N, library=run,
                                             observable=r.feature, evidence="kmer", predicted=pr[r.feature],
                                             observed_copies=r.copies, interval_lo=r.copies_lo95,
                                             interval_hi=r.copies_hi95, kmer_usable=r.kmer_usable))
            if len(ks):
                for _, r in ks[(ks.library == run) & (ks.window_type == "segment")].iterrows():
                    if r.segment in KMER_SEG:
                        lo = r.copies / r.busco_gene_median_q97_5 if r.busco_gene_median_q97_5 > 0 else np.nan
                        hi = r.copies / r.busco_gene_median_q2_5 if r.busco_gene_median_q2_5 > 0 else np.nan
                        obs_rows.append(dict(model=name, family=fam, complete_units_N=N, library=run,
                                             observable=f"segment {r.segment}", evidence="kmer segment",
                                             predicted=pr[KMER_SEG[r.segment]], observed_copies=r.copies,
                                             interval_lo=lo, interval_hi=hi, kmer_usable=r.kmer_usable))
            for x in obs_rows:
                lo, hi = x.get("interval_lo", np.nan), x.get("interval_hi", np.nan)
                if x["observable"] in PRESENCE:
                    # presence / absence: a predicted link must not be absent where the library can see it, and an
                    # unpredicted link must not be seen; zero observed where predicted = low power (NA)
                    n = x["observed_n"]
                    testable = not (x["observable"] == "CENTER" and not np.isfinite(x.get("sc_expect", np.nan)) or
                                    x["observable"] == "CENTER" and x.get("sc_expect", 0) < 1)
                    x["compatible"] = ("NA" if not testable else "yes" if (x["predicted"] > 0) == (n > 0)
                                       else "no" if x["predicted"] == 0 else "NA")
                    continue
                x["compatible"] = ("yes" if (np.isfinite(lo) and lo - 1e-9 <= x["predicted"] <= hi + 1e-9)
                                   else "no" if np.isfinite(lo) else "NA")
            # deviance of the split-read counts (absolute and with a free library scale)
            spl = [x for x in obs_rows if x["evidence"] == "split_reads" and np.isfinite(x.get("sc_expect", np.nan))]
            mus = np.array([max(x["predicted"], 0.02) * x["sc_expect"] for x in spl])
            ns = np.array([x["observed_n"] for x in spl], float)
            ks_ = np.array([x["shape"] for x in spl], float)
            dev = sum(nb_dev(n, m, k) for n, m, k in zip(ns, mus, ks_))
            scale = ns.sum() / mus.sum() if mus.sum() > 0 else np.nan
            devs = sum(nb_dev(n, m * scale, k) for n, m, k in zip(ns, mus, ks_))
            frows += obs_rows
            bad = [f"{x['observable']}[{x['evidence']}]" for x in obs_rows if x["compatible"] == "no"
                   and (x["evidence"] != "kmer" and x["evidence"] != "kmer segment" or x.get("kmer_usable") == "yes")]
            nok = sum(1 for x in obs_rows if x["compatible"] == "yes")
            nall = sum(1 for x in obs_rows if x["compatible"] in ("yes", "no"))
            frows.append(dict(model=name, family=fam, complete_units_N=N, library=run, observable="SUMMARY",
                              evidence="all", n_compatible=nok, n_tested=nall,
                              nb_deviance_split_reads=dev, nb_deviance_scaled=devs, fitted_library_scale=scale,
                              compatible=("yes" if not bad else "no"),
                              excluded_by=";".join(bad), note=LIB_RELIABILITY[run]))
    lc.write_tsv(pd.DataFrame(mrows), lc.RES / "r2_tsol18_arrangement_models.tsv")
    lc.write_tsv(pd.DataFrame(frows), lc.RES / "r2_tsol18_arrangement_fit.tsv")


# ============================================================================================ round 2 extension
MP_RUN = "SRR650708"
MP_READ_LEN = 92
SS_REG = [("B", 1, 4609), ("P", 4611, 5363), ("FP", 5365, 8000), ("FS", 9204, 10860), ("FO", 8001, 9203),
          ("FO", 10861, 18098)]
ARM_CLASSES = ["SS_B_B_FF", "SS_B_B_RR", "SS_B_FP", "SS_P_FP"]   # the classes whose prediction depends on the arm split
SS_CLASSES = ["SS_B_B_FF", "SS_B_B_RR", "SS_B_P", "SS_P_P", "SS_B_FP", "SS_B_FS", "SS_B_FO", "SS_P_FP", "SS_P_FS",
              "SS_P_FO", "SS_F_F"]


def split_models():
    """M4 with every explicit arm split (a, b >= 1: family M4s) and the one-sided arrangements (a = 0 or b = 0:
    family M5 - an inverted partial unit end directly followed by the inverted flank on one side)."""
    M = []
    for N in range(3, 8):
        for a in range(0, N + 1):
            b = N - a
            fam = "M4s" if a >= 1 and b >= 1 else "M5"
            desc = (f"M4 with arm split a = {a} (arm continuing into contig_05389) and b = {b} (arm continuing into "
                    f"contig_05397)" if fam == "M4s" else
                    f"one arm without a complete unit (a = {a}, b = {b}): inverted partial unit end directly followed by "
                    f"the inverted flank (T. multiceps-like array start); all {N} complete units in the other arm")
            M.append((fam, N, desc, seg("UNK+", "X89+", "F-", *["U-"] * a, "Ue4611-", "Fp10750+", "SP+", "Fp9205-",
                                        "Ue5062+", *["U+"] * b, "F+", "X97+", "UNK+"), a, b))
    return M


def _ss_class(r1, r2, s1, s2):
    def reg(x):
        for nm, a, e in SS_REG:
            if a <= x <= e:
                return nm
        return None
    g1, g2 = reg(r1), reg(r2)
    if g1 is None or g2 is None:
        return None
    order = {"B": 0, "P": 1, "FP": 2, "FS": 3, "FO": 4}
    x, y = sorted([g1, g2], key=lambda z: order[z])
    if x.startswith("F") and y.startswith("F"):
        return "SS_F_F"
    if x == "B" and y == "B":
        return "SS_B_B_FF" if not s1 else "SS_B_B_RR"
    return f"SS_{x}_{y}"


def mp_observed():
    """Same-strand pairs of the mate-pair library on contig_01408 (both mates primary, non-duplicate, on the contig)."""
    b = lc.bam(MP_RUN)
    c = dict.fromkeys(SS_CLASSES, 0)
    sums = []
    for r in b.fetch(lc.C18):
        if r.flag & (0x4 | 0x100 | 0x200 | 0x800 | 0x400) or not r.is_paired or r.mate_is_unmapped:
            continue
        if not r.is_read1 or r.next_reference_name != lc.C18 or r.is_reverse != r.mate_is_reverse:
            continue
        k = _ss_class(r.reference_start + 1, r.next_reference_start + 1, r.is_reverse, r.mate_is_reverse)
        if k:
            c[k] += 1
            if k.startswith("SS_B_B"):
                sums.append(r.reference_start + 1 + r.next_reference_start + 1)
    c["_median_position_sum_B_B"] = float(np.median(sums)) if sums else np.nan
    return c


def mp_library():
    """RF long-insert distribution, single-copy expectation of RF pairs spanning a point and the same-strand
    background, from 400 BUSCO control points (data/reads/r2_locus/busco_control_points.tsv)."""
    pts = pd.read_csv(lc.WORK / "busco_control_points.tsv", sep="\t")
    pts = pts.iloc[np.linspace(0, len(pts) - 1, 400).astype(int)]
    b = lc.bam(MP_RUN)
    ins, nrf, nss, insfr, nfr = [], [], [], [], []
    for p in pts.itertuples():
        rf = ss = fr = 0
        for r in b.fetch(p.contig, max(0, p.pos - 6500), p.pos + 6500):
            if r.flag & (0x4 | 0x100 | 0x200 | 0x800 | 0x400) or not r.is_paired or r.mate_is_unmapped:
                continue
            if not r.is_read1 or r.next_reference_name != p.contig:
                continue
            lo = min(r.reference_start, r.next_reference_start)
            hi = max(r.reference_start, r.next_reference_start) + MP_READ_LEN
            d = hi - lo
            if not (lo < p.pos <= hi) or not (100 <= d <= 6000):
                continue
            left_rev = r.is_reverse if r.reference_start <= r.next_reference_start else r.mate_is_reverse
            if r.is_reverse != r.mate_is_reverse and not left_rev and d < 1000:   # FR (inward) short-insert pair
                fr += 1
                insfr.append(d)
                continue
            if d < 1000:
                continue
            if r.is_reverse == r.mate_is_reverse:
                ss += 1
                continue
            if left_rev:          # RF (outward) = true mate pair
                rf += 1
                ins.append(d)
        nrf.append(rf)
        nss.append(ss)
        nfr.append(fr)
    nrf = np.array(nrf, float)
    E = float(nrf.mean())
    var = float(nrf.var(ddof=1))
    k = E * E / (var - E) if var > E else float("inf")
    bins = np.arange(1000, 6001, 50)
    h, _ = np.histogram(ins, bins=bins)
    w = h / h.sum()
    mids = (bins[:-1] + bins[1:]) / 2
    bfr = np.arange(100, 1001, 25)
    hfr, _ = np.histogram(insfr, bins=bfr)
    wfr = hfr / max(1, hfr.sum())
    mfr = (bfr[:-1] + bfr[1:]) / 2
    return dict(E=E, k=k, var=var, beta=float(np.mean(nss)) / E if E else 0.0, bg_per_point=float(np.mean(nss)),
                d=mids, w=w, Ed=float((w * mids).sum()), n_points=len(pts), ins_median=float(np.median(ins)),
                E_fr=float(np.mean(nfr)), d_fr=mfr, w_fr=wfr, Ed_fr=float((wfr * mfr).sum()),
                fr_median=float(np.median(insfr)) if insfr else np.nan)


def _layout(model):
    starts, rows, pos = [], [], 0
    for p, st in model:
        c = PIECES[p]
        L = LEN.get(p, 0) if c is None else c[2] - c[1] + 1
        if p == "UNK":
            L = 20000
        rows.append((p, st, c, pos, L))
        pos += L
    return rows, pos


def predict_pairs(model, mp):
    """Predicted same-strand mate-pair copies per class (geometry + background), see module docstring."""
    rows, total = _layout(model)
    st = np.array([r[3] for r in rows])
    Ls = np.array([r[4] for r in rows])
    on18 = np.array([r[2] is not None and r[2][0] == C18 for r in rows])
    ori = np.array([1 if r[1] == "+" else -1 for r in rows])
    s1 = np.array([r[2][1] if r[2] is not None else 0 for r in rows])
    e1 = np.array([r[2][2] if r[2] is not None else 0 for r in rows])

    def refpos(m):
        i = np.searchsorted(st, m, side="right") - 1
        off = m - st[i]
        ref = np.where(ori[i] == 1, s1[i] + off, e1[i] - off)
        return i, ref

    out = dict.fromkeys(SS_CLASSES, 0.0)
    anyc = dict.fromkeys(SS_CLASSES, 0.0)
    rl = MP_READ_LEN
    names = ["B", "P", "FP", "FS", "FO"]
    lut = {}
    for i_, x in enumerate(names):
        for j_, y in enumerate(names):
            if j_ < i_:
                continue
            lut[(i_, j_)] = ("SS_F_F" if x.startswith("F") and y.startswith("F") else
                             "SS_B_B" if (x, y) == ("B", "B") else f"SS_{x}_{y}")

    def regcode(x):
        c = np.full(len(x), -1)
        for code, nm in enumerate(names):
            for nm2, a_, e_ in SS_REG:
                if nm2 == nm:
                    c[(x >= a_) & (x <= e_)] = code
        return c

    # RF long-insert pairs (weight 1 per unit of E) and FR short-insert pairs (the library's PE contamination;
    # weight E_fr / E_rf, mates inward: strands flipped relative to RF), both normalised to RF pairs spanning a point
    comps = [(d_, w_ / mp["Ed"], False) for d_, w_ in zip(mp["d"], mp["w"])]
    if mp.get("E_fr", 0) > 0:
        comps += [(d_, w_ * (mp["E_fr"] / mp["E"]) / mp["Ed_fr"], True) for d_, w_ in zip(mp["d_fr"], mp["w_fr"])]
    for d, w, flip in comps:
        if w == 0:
            continue
        d = int(d)
        p = np.arange(0, total - d)
        i1, x1 = refpos(p + rl // 2)
        i2, x2 = refpos(p + d - rl // 2)
        ok = on18[i1] & on18[i2]
        if not ok.any():
            continue
        i1, x1, i2, x2 = i1[ok], x1[ok], i2[ok], x2[ok]
        g1, g2 = regcode(x1 - rl // 2), regcode(x2 - rl // 2)
        v = (g1 >= 0) & (g2 >= 0)
        # RF: the left mate reads leftwards on the molecule -> reference reverse strand in a '+' piece
        left_rev = (ori[i1] == 1)[v] ^ flip
        right_rev = (ori[i2] == -1)[v] ^ flip
        same = left_rev == right_rev
        lo, hi = np.minimum(g1[v], g2[v]), np.maximum(g1[v], g2[v])
        for (i_, j_), cname in lut.items():
            m = (lo == i_) & (hi == j_)
            if not m.any():
                continue
            if cname == "SS_B_B":
                out["SS_B_B_FF"] += w * float((m & same & ~left_rev).sum())
                out["SS_B_B_RR"] += w * float((m & same & left_rev).sum())
                anyc["SS_B_B_FF"] += w * float(m.sum()) / 2
                anyc["SS_B_B_RR"] += w * float(m.sum()) / 2
            else:
                out[cname] += w * float((m & same).sum())
                anyc[cname] += w * float(m.sum())
    res = {}
    for k in SS_CLASSES:
        geo = out[k]
        res[f"{k}_geometry"] = geo
        res[k] = geo + mp["beta"] * anyc[k]
    return res


def mp_fit_rows(name, fam, N, pp, mp, obs):
    rows, bad = [], []
    for k in SS_CLASSES:
        n = obs[k]
        lo, hi = lc.nb_copy_interval(n, mp["E"], mp["k"])
        pred = pp[k]
        comp = "yes" if lo - 1e-9 <= pred <= hi + 1e-9 else "no"
        if comp == "no":
            bad.append(k)
        rows.append(dict(model=name, family=fam, complete_units_N=N, library=MP_RUN, observable=k,
                         evidence="read_pairs (same-strand, mate-pair geometry)", predicted=pred,
                         predicted_geometry_only=pp[f"{k}_geometry"], observed_n=n, observed_copies=n / mp["E"],
                         interval_lo=lo, interval_hi=hi, sc_expect=mp["E"], shape=mp["k"], compatible=comp,
                         note=(f"RF insert median {mp['ins_median']:.0f}; FR short-insert pairs {mp['E_fr']:.1f} per point "
                               f"(median {mp['fr_median']:.0f}) vs RF {mp['E']:.1f}; same-strand background beta "
                               f"{mp['beta']:.4f} ({mp['n_points']} BUSCO points)")))
    arm_bad = [k for k in bad if k in ARM_CLASSES]
    rows.append(dict(model=name, family=fam, complete_units_N=N, library=MP_RUN, observable="SUMMARY_MP_PAIRS",
                     evidence="read_pairs (same-strand, mate-pair geometry)", n_compatible=len(SS_CLASSES) - len(bad),
                     n_tested=len(SS_CLASSES), compatible=("yes" if not bad else "no"), excluded_by=";".join(bad),
                     arm_split_test=("compatible" if not arm_bad else "excluded by " + ";".join(arm_bad)),
                     note=(f"observed B-B position sum median {obs['_median_position_sum_B_B']:.0f}; arm_split_test uses the "
                           f"classes that differ between arm splits ({', '.join(ARM_CLASSES)})")))
    return rows


LIB_RELIABILITY = {
    "SRR646564": "reference library (flat depth; k-mers usable)",
    "SRR524725": "GA IIx: GC-linked excess at this locus (r2_gc_diagnostic_summary.tsv); absolute fit expected to fail, see scaled deviance",
    "SRR650708": "mate-pair: split-read counts usable; pair counts confounded by geometry except CENTER",
    "SRR522869": "454 Ti 9x: split reads only (k-mers not usable)",
    "SRR522868": "454 GS20 5x: few anchored reads; weak constraint",
    "SRR644531": "454 4x, very uneven: not interpretable",
    "SRR14668031": "MiSeq 0.43x, unit reads ~30x the single-copy expectation (possible contamination): not interpretable",
}

if __name__ == "__main__":
    main()
