#!/usr/bin/env python3
"""Fig 4 `copy_number` - Copy number and differences between copies (W2, 175 mm, GENOTYPE scale).

Panels (figures/FIGURE_SET_FINAL.tsv row copy_number; brief redesign/WP-4.md):
  A  copies per haploid genome of the TSOL18 unit body, the unit flank, the TSOL16 contig, Tso31, the Tso31-like locus
     and single-copy control genes: one mark per library (registry shape + colour; read depth filled, k-mers open),
     range bars over the four interpretable libraries other than GA IIx (depth) and over the two Peruvian genotype 1
     libraries (k-mers); GA IIx only as its own diamond beside the bars; the single-copy controls as one median mark
     per library; three labelled joint-estimate ticks for the TSOL18 unit (the ruled depth + Y69 estimate drawn as the
     quoted one, depth only, k-mers of the three Illumina libraries) and, in the right-hand column, the ruling-10
     statement built from the supported sets of the read team's joint likelihood.
  B  reads with Y69 in all nine libraries and materials (k/n; fraction with the exact 95 % interval where n >= 20;
     'not seen' with n where k = 0; upper bound printed for 0/n with n >= 20); the library mark beside each row name
     is the library key of the whole figure.
  C  the same rows for the TSOL16B-type bases at T37M and Y38H (axes) and at the synonymous site (k/n column).
  D  heterozygous-looking sites per kb against window depth (three Illumina libraries, two call rules): the control
     that separates differences between copies from differences between pooled individuals.
  E  copies of the 18K unit per haploid genome in T. saginata, T. asiatica and T. multiceps (one mark per run, k-mers
     open, mapping filled; each species' single-copy null as a band), the T. solium joint estimate as reference and,
     for T. multiceps, the long-read and short-read array-unit ranges and the assembled array (ruling 11 caveat).
Counting rule of every read count: base quality >= 20, duplicates excluded (lead ruling 5; the read team's figure
table r2_fig_variant_fractions). Values the science review questions are marked '# HANDOVER:'.
Old panel B (family dosage ECDF) moved to s_family_dosage (WP-5; code in retired/fig4_copy_number.py).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation, blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG_KEY = "copy_number"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "copy_number"
S = fs.semantics
NM = fs.names
FIVE = list(S.FIVE_INTERPRETABLE)
THREE = list(S.THREE_ILLUMINA)
ALL = list(S.LIBRARY_ORDER)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
PERU1 = [a for a in ALL if S.LIBRARY[a].genotype == "peru_1"]
MIN_N = 20                       # a fraction is drawn only where >= 20 reads cover the site (plan rule kept, A-037)
PRIMARY_TAU = "empirical excess (primary)"
# HANDOVER: ruled joint-estimate key (CONTRIBUTING 7.1): until FIGURE_INPUTS_HANDOVER.md names a canonical key, the
# ruled estimate is the row 'depth + allele fraction | five libraries' (primary tau) of joint_copy_number_supported_sets,
# asserted equal to the read team's key r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N
JOINT = [  # (key, variant of the supported-sets table, label on the panel, quoted in the text)
    ("kmer", "k-mers | three Illumina libraries", "k-mers, three Illumina libraries", False),
    ("depth", "depth | five libraries", "depth, five libraries", False),
    ("ruled", "depth + allele fraction | five libraries", "depth + Y69 fraction, five libraries", True),
]
RULED_KEY = "r2read_jl__TSOL18_unit_body__depth_allele_fraction_five_libraries__continuous_N"
ILLUMINA_ALONE = "k-mers | three Illumina libraries"
ILLUMINA_NO_GAIIX = "k-mers | two Illumina libraries (without GA IIx)"
# panel A targets: key, display name (plotted-data table; never the retired identifier, S-050), tick label
TARGETS_R2 = [("unit", "TSOL18 unit", "TSOL18_unit_body"), ("flank", "TSOL18 unit flank", "TSOL18_flank_control"),
              ("tsol16", "TSOL16 contig", "TSOL16_contig"), ("tso31", "Tso31", "Tso31_L012_control")]
TSO31LIKE = ("tso31like", "Tso31-like locus", "OAF|tsol_wbps:L013|CDS_union", "LOCUS|tsol_wbps:L013|CDS")
DEPTH_METHOD = "depth (GC-corrected, all alignments)"
KMER_METHOD = "k-mer (mapping-free)"


# ================================================================================================ helpers
def table_file(stem: str) -> Path | None:
    """a rendered table part (final first, then draft) - read only to assert that the figure shows its values"""
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d / f"{stem}.tsv"
        if p.exists():
            return p
    return None


def parse_set(s: str) -> tuple[int, int]:
    """'{4, 5}' -> (4, 5); '{5-7}' -> (5, 7); '{4}' -> (4, 4)"""
    nums = [int(x) for x in re.findall(r"\d+", str(s))]
    if not nums:
        raise ValueError(f"supported set {s!r} has no number")
    return min(nums), max(nums)


def set_text(lo: int, hi: int) -> str:
    return fs.num(lo) if lo == hi else f"{fs.num(lo)}–{fs.num(hi)}"


def est_text(v: float, lo: float, hi: float) -> str:
    return f"{fs.num(v, 1)} ({fs.num(lo, 1)}–{fs.num(hi, 1)})"


# ================================================================================================ panel A data
def data_a() -> pd.DataFrame:
    ci = figio.load("copy_number_inputs_r2")
    cn = figio.load("copy_number_named_loci")
    km = figio.load("kmer_copy_number_loci_tsol")
    rows = []
    for key, name, tgt in TARGETS_R2:
        for method, mname, libs in (("depth", DEPTH_METHOD, FIVE), ("kmer", KMER_METHOD, THREE)):
            for acc in libs:
                r = ci[(ci.target == tgt) & (ci.method == mname) & (ci.library == acc)]
                if len(r) != 1:
                    raise ValueError(f"copy_number_inputs_r2 {tgt} {mname} {acc}: {len(r)} rows")
                rows.append(dict(panel="A", target=name, target_key=key, library=acc,
                                 library_label=S.library_label(acc), method=method, value=float(r.iloc[0].ratio),
                                 source="copy_number_inputs_r2"))
    # Tso31-like locus (L013): depth of the coding sequence per library; 25-mers of the same coding sequence
    key, name, tid_depth, tid_kmer = TSO31LIKE
    r = cn[cn.target_id == tid_depth]
    if len(r) != 1:
        raise ValueError(f"{tid_depth}: {len(r)} rows in copy_number_named_loci")
    for acc in FIVE:
        rows.append(dict(panel="A", target=name, target_key=key, library=acc, library_label=S.library_label(acc),
                         method="depth", value=float(r.iloc[0][f"ratio_{acc}"]), source="copy_number_named_loci"))
    for acc in THREE:
        k = km[(km.target_id == tid_kmer) & (km.run == acc)]
        if len(k) != 1:
            raise ValueError(f"{tid_kmer} {acc}: {len(k)} k-mer rows")
        k = k.iloc[0]
        usable = str(k.run_usable) == "True"
        rows.append(dict(panel="A", target=name, target_key=key, library=acc, library_label=S.library_label(acc),
                         method="kmer", value=float(k.estimate) if usable else np.nan,
                         state="value" if usable else "not assessed (run not usable for locus k-mers)",
                         source="kmer_copy_number_loci_tsol"))
    # single-copy control genes: one median mark per library (A-038); the band = range of all control genes in the
    # four interpretable libraries other than GA IIx (no range includes GA IIx)
    ctl = cn[cn["class"] == "busco10_single"]
    if len(ctl) < 3:
        raise ValueError("fewer than three single-copy control genes (class busco10_single)")
    for acc in FIVE:
        v = ctl[f"ratio_{acc}"].astype(float)
        for t, x in zip(ctl.target_id, v):
            rows.append(dict(panel="A", target="single-copy control gene", target_key="control_gene", library=acc,
                             library_label=S.library_label(acc), method="depth", value=float(x),
                             control_gene=t.split("|")[1], source="copy_number_named_loci"))
        rows.append(dict(panel="A", target="single-copy controls", target_key="controls", library=acc,
                         library_label=S.library_label(acc), method="depth", value=float(np.median(v)),
                         n_genes=len(v), statistic="median of the control genes", source="copy_number_named_loci"))
    a = pd.DataFrame(rows)
    if "state" not in a:
        a["state"] = "value"
    a["state"] = a["state"].fillna("value")
    # range bars: every target x method over its library set WITHOUT GA IIx (lead's ruling L4)
    rr = []
    for (key, method), g in a[a.target_key != "control_gene"].groupby(["target_key", "method"], sort=False):
        s = g[(g.library != GAIIX) & g.value.notna()]
        if key == "controls":
            continue
        libs = [x for x in ALL if x in set(s.library)]
        if method == "kmer" and set(libs) != set(PERU1):
            raise ValueError(f"k-mer range set changed for {key}: {libs}")
        rr.append(dict(panel="A", target=g.target.iloc[0], target_key=key, library=";".join(libs),
                       method=f"range_{method}", range_lo=float(s.value.min()), range_hi=float(s.value.max()),
                       range_set=("four interpretable libraries other than GA IIx" if method == "depth" else
                                  "two Peruvian genotype 1 libraries")))
    cg = a[(a.target_key == "control_gene") & (a.library != GAIIX)]
    rr.append(dict(panel="A", target="single-copy control genes", target_key="control_band",
                   library=";".join(x for x in FIVE if x != GAIIX), method="band", range_lo=float(cg.value.min()),
                   range_hi=float(cg.value.max()), range_set="all control genes, four interpretable libraries "
                   "other than GA IIx"))
    return pd.concat([a, pd.DataFrame(rr)], ignore_index=True)


def data_joint() -> tuple[pd.DataFrame, dict]:
    j = figio.load("joint_copy_number_supported_sets")
    j = j[(j.target == "TSOL18_unit_body") & (j.tau_mode == PRIMARY_TAU)]
    rows = []
    for key, variant, label, quoted in JOINT:
        r = j[j.variant == variant]
        if len(r) != 1:
            raise ValueError(f"joint estimate {variant}: {len(r)} rows")
        r = r.iloc[0]
        lo, hi = parse_set(r.supported_set_within_1p92)
        rows.append(dict(panel="A", target="TSOL18 unit", target_key="unit", method=f"joint_{key}",
                         joint_variant=variant, joint_label=label, quoted_in_text=quoted, library=r.libraries_used,
                         value=float(r.continuous_N_ml), interval_lo=float(r.continuous_N_lo95),
                         interval_hi=float(r.continuous_N_hi95), supported_set=r.supported_set_within_1p92,
                         set_lo=lo, set_hi=hi, interval_kind="95% interval of the joint likelihood (library term)"))
    jd = pd.DataFrame(rows)
    # the ruled estimate equals the read team's key (CONTRIBUTING 7.2, R10)
    ruled = jd[jd.quoted_in_text].iloc[0]
    kv = str(fs.numbers.value(RULED_KEY))
    want = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", kv)]
    got = [round(ruled.value, 1), round(ruled.interval_lo, 1), round(ruled.interval_hi, 1)]
    if [round(x, 1) for x in want] != got:
        raise AssertionError(f"ruled joint estimate {got} differs from key {RULED_KEY} = {kv!r}")
    stmt = {}
    for k, variant in (("alone", ILLUMINA_ALONE), ("no_gaiix", ILLUMINA_NO_GAIIX)):
        r = j[j.variant == variant]
        if len(r) != 1:
            raise ValueError(f"supported set {variant}: {len(r)} rows")
        stmt[k] = parse_set(r.iloc[0].supported_set_within_1p92)
        jd = pd.concat([jd, pd.DataFrame([dict(panel="A (statement)", target="TSOL18 unit", method="supported set",
                                               joint_variant=variant, supported_set=r.iloc[0].supported_set_within_1p92,
                                               set_lo=stmt[k][0], set_hi=stmt[k][1],
                                               library=r.iloc[0].libraries_used)])], ignore_index=True)
    stmt["ruled"] = (int(ruled.set_lo), int(ruled.set_hi))
    stmt["ruled_est"] = (ruled.value, ruled.interval_lo, ruled.interval_hi)
    return jd, stmt


def check_table2(a: pd.DataFrame, jd: pd.DataFrame) -> list[str]:
    """Table 2 (t_copy_number) shows the same values: joint estimates (part A) and per-library values (part B)"""
    msgs = []
    pa, pb = table_file("Table2_A"), table_file("Table2_B")
    if pa is None or pb is None:
        return ["Table2 not rendered: equality not checked"]
    ta = pd.read_csv(pa, sep="\t", dtype=str)
    words = {"depth + allele fraction | five libraries": "Read depth and Y69 read fraction, five interpretable libraries",
             "depth | five libraries": "Read depth, five interpretable libraries",
             "k-mers | three Illumina libraries": "k-mers, three Illumina libraries"}
    for x in jd[jd.method.astype(str).str.startswith("joint_")].itertuples():
        row = ta[ta.locus.str.startswith("TSOL18 unit") & (ta.estimate == words[x.joint_variant])]
        if len(row) != 1:
            raise AssertionError(f"Table 2 part A: {len(row)} rows for {words[x.joint_variant]}")
        want = est_text(x.value, x.interval_lo, x.interval_hi)
        if row.iloc[0].value != want or row.iloc[0].supported != set_text(int(x.set_lo), int(x.set_hi)):
            raise AssertionError(f"Fig 4A joint {x.joint_variant}: {want} / {x.supported_set} vs Table 2 "
                                 f"{row.iloc[0].value} / {row.iloc[0].supported}")
    msgs.append(f"3 joint estimates equal to {figio.rel(pa)}")
    tb = pd.read_csv(pb, sep="\t", dtype=str)
    groups = {"TSOL18 unit flank": "Flank of the TSOL18 unit", "TSOL16 contig": "TSOL16 contig",
              "Tso31": "Tso31 (L012)", "Tso31-like locus": "Tso31-like locus", "TSOL18 unit": "TSOL18 unit"}
    n, diff = 0, []
    for x in a[a.method.isin(["depth", "kmer"]) & a.target.isin(groups) & a.value.notna()].itertuples():
        g = tb[tb.group.str.startswith(groups[x.target]) &
               (tb.measure == ("Read depth" if x.method == "depth" else "k-mers"))]
        if len(g) != 1:
            raise AssertionError(f"Table 2 part B: {len(g)} rows for {x.target} {x.method}")
        cell = str(g.iloc[0][x.library]).split("\n")[0].split("(")[0].strip()
        if cell in ("not applicable", "not assessed"):
            raise AssertionError(f"Table 2 part B {x.target} {x.method} {x.library}: '{cell}' but drawn {x.value}")
        if abs(float(cell) - round(x.value, 2)) > 0.0051:
            if x.target == "TSOL18 unit":           # reported, not papered over (WP-4 report)
                diff.append(f"{x.method} {x.library} {x.value:.2f} vs {cell}")
                continue
            raise AssertionError(f"Fig 4A {x.target} {x.method} {x.library}: {x.value:.2f} vs Table 2 {cell}")
        n += 1
    msgs.append(f"{n} per-library values equal to {figio.rel(pb)}")
    if diff:
        msgs.append("DISAGREEMENT Table 2 part B 'TSOL18 unit' (whole unit 1-5,363, copy_number_cross_library) vs Fig 4A "
                    "(unit body 1-4,609, the target of the joint estimate; r2_copy_number_inputs): " + "; ".join(diff))
    return msgs


# ============================================================================================== panels B, C data
SITES = [("B", "a_H69Y", "contig_01408:2240:T", "Y69"), ("C", "b_TSOL16B", "contig_02541:4602:T", "T37M"),
         ("C", "b_TSOL16B", "contig_02541:4604:C", "Y38H"), ("C", "b_TSOL16B", "contig_02541:4615:T", "synonymous")]


def data_bc() -> pd.DataFrame:
    # HANDOVER: canonical variant counts (lead ruling 5): drawn from the read team's figure table until the handover
    # names a canonical table; the mate-pair Y69 count must read 19/77 (asserted below)
    v = figio.load("variant_fractions_r2")
    v = v[v.fragment_class == "all"]
    rule = set(v["filter"])
    if len(rule) != 1 or not next(iter(rule)).startswith("base quality >= 20") or "duplicates excluded" not in \
            next(iter(rule)):
        raise ValueError(f"variant_fractions_r2: counting rule changed: {rule}")
    rows = []
    for panel, cls, site, label in SITES:
        g = v[(v.site_class == cls) & (v.site == site)]
        for acc in ALL:
            r = g[g.library == acc]
            if len(r) != 1:
                raise ValueError(f"{site} {acc}: {len(r)} rows")
            r = r.iloc[0]
            k, n = int(r.alt), int(r.total)
            state = "not assessed" if n == 0 else ("not seen" if k == 0 else "seen")
            drawn = "fraction" if n >= MIN_N else ("text only" if n > 0 else "not assessed")
            rows.append(dict(panel=panel, site=label, site_label=r.site_label, site_id=site, library=acc,
                             library_label=S.library_label(acc), k=k, n=n,
                             fraction_pct=100 * k / n if n else np.nan,
                             interval_lo_pct=100 * float(r.lo) if n else np.nan,
                             interval_hi_pct=100 * float(r.hi) if n else np.nan, state=state, drawn=drawn,
                             interval_kind="exact 95% binomial interval",
                             counting_rule=next(iter(rule))))
    bc = pd.DataFrame(rows)
    mp = bc[(bc.site == "Y69") & (bc.library == "SRR650708")].iloc[0]
    if (mp.k, mp.n) != (19, 77):
        raise AssertionError(f"Y69 mate-pair count {mp.k}/{mp.n}, the read team quotes 19/77 (S-008)")
    return bc


def check_tableS6(bc: pd.DataFrame) -> str:
    p = table_file("TableS6_A")
    if p is None:
        return "TableS6_A not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    lab = {"Y69": "TSOL18 H69Y", "T37M": "TSOL16B T37M", "Y38H": "TSOL16B Y38H",
           "synonymous": "TSOL16B 3rd difference (synonymous)"}
    n = 0
    for x in bc.itertuples():
        r = t[(t.site == lab[x.site]) & (t.library == x.library_label)]
        if len(r) != 1:
            raise AssertionError(f"Table S6 part A: {len(r)} rows for {lab[x.site]} / {x.library_label}")
        want = "not assessed" if x.n == 0 else NM.frac(x.k, x.n)
        if r.iloc[0].k != want:
            raise AssertionError(f"Fig 4 {x.site} {x.library}: {want} vs Table S6 {r.iloc[0].k}")
        n += 1
    return f"{n} read counts equal to {figio.rel(p)} (same counting rule)"


def data_zambia() -> pd.DataFrame:
    z = figio.load("zambia_library_characterisation")
    r = z[(z.library == "SRR14668031") & (z.row_type == "summary") &
          z.region_id.str.startswith("TSOL18 unit body (non-genic) depth / BUSCO")]
    if len(r) != 1:
        raise ValueError(f"Zambian genomic run: {len(r)} unit-body rows")
    return pd.DataFrame([dict(panel="B (note)", library="SRR14668031", library_label=S.library_label("SRR14668031"),
                              note="TSOL18 unit body depth relative to single-copy (BUSCO) depth; excess unexplained",
                              value=round(float(r.iloc[0].summary_value), 2))])


# ================================================================================================ panel D data
MAPPABILITY = "kmer74_unique"
HET_ALL, HET_STRICT = "het_GT_QUAL30_any_AB", "het_GT_QUAL30_AB0.2-0.8_both_strands"
COLLAPSE = 1.5


def _bin_bounds(lab: str) -> tuple[float, float]:
    if lab.startswith("<"):
        return 0.0, float(lab[1:])
    if lab.startswith(">="):
        return float(lab[2:]), np.inf
    a, b = lab.split("-")
    return float(a), float(b)


def bin_label(lab: str) -> str:
    return lab.replace(">=", "≥").replace("-", "–")


def data_d() -> tuple[pd.DataFrame, list]:
    h = figio.load("het_vs_depth")
    h = h[(h.mappability_filter == MAPPABILITY) & ~h.window_ratio_bin.str.startswith("group:")
          & h.het_definition.isin([HET_ALL, HET_STRICT])].copy()
    bins = sorted(h.window_ratio_bin.unique(), key=lambda s: _bin_bounds(s)[0])
    libs = [a for a in ALL if a in set(h["sample"])]
    if libs != THREE:
        raise ValueError(f"het_vs_depth libraries {libs} != the three Illumina libraries {THREE}")
    rows = []
    for (acc, hd, b), g in h.groupby(["sample", "het_definition", "window_ratio_bin"]):
        if len(g) != 1:
            raise ValueError(f"het_vs_depth: {len(g)} rows for {acc} {hd} {b}")
        r = g.iloc[0]
        lo, hi = _bin_bounds(b)
        ab = re.search(r"AB([\d.]+)-([\d.]+)", hd)
        rows.append(dict(panel="D", library=acc, library_label=S.library_label(acc), window_class=bin_label(b),
                         bin_index=bins.index(b), class_low=lo, class_high=hi, call_rule=hd,
                         filled=hd == HET_ALL, qual_min=int(re.search(r"QUAL(\d+)", hd).group(1)),
                         read_fraction_min=float(ab.group(1)) if ab else np.nan,
                         read_fraction_max=float(ab.group(2)) if ab else np.nan,
                         window_bp=int(r.bp), het_sites=int(r.het_sites), het_per_kb=float(r.het_per_kb),
                         mappability_filter=MAPPABILITY))
    d = pd.DataFrame(rows)
    if (d.het_per_kb <= 0).any():
        raise ValueError("het_vs_depth: a zero rate cannot sit on the log axis")
    gs = figio.load("genomescope_fits")
    g = gs[(gs.library.astype(str) == "SRR646564") & (gs.ploidy.astype(int) == 2)]
    if len(g) != 1:
        raise ValueError(f"genomescope_fits: {len(g)} diploid rows for the complete Peruvian run")
    d = pd.concat([d, pd.DataFrame([dict(panel="D (legend)", library="SRR646564",
                                         library_label=S.library_label("SRR646564"),
                                         note="genome-wide heterozygosity, GenomeScope2 (21-mers, complete run), %",
                                         heterozygosity_min_pct=float(g.iloc[0].heterozygosity_min),
                                         heterozygosity_max_pct=float(g.iloc[0].heterozygosity_max))])],
                  ignore_index=True)
    return d, bins


# ================================================================================================ panel E data
XSP = ["tsag", "tasi", "tmul"]
TMUL_KEYS = {"longread": "r2read_headline_tmul_longread_depth_array_units",
             "shortread": "r2read_headline_tmul_shortread_kmer_array_units",
             "assembled": "r2read_headline_tmul_assembled_array_units"}


def data_e(stmt: dict, a: pd.DataFrame) -> pd.DataFrame:
    nt = figio.load("xsp_named_type_copy_number")
    dp = figio.load("xsp_named_type_depth")
    qc = figio.load("xsp_kmer_qc")
    pb = figio.load("tmul_pacbio_read_stats")
    kn = figio.load("key_numbers_r2_reads")
    rows = []
    # HANDOVER: libraries per species (counted from the usable runs of xsp_kmer_qc and the PacBio runs of
    # tmul_pacbio_read_stats until the handover names a key)
    for sp in XSP:
        runs = list(qc[(qc.species == sp) & (qc.usable.astype(str) == "True")].run)
        if not runs:
            raise ValueError(f"no usable short-read run for {sp}")
        for j, run in enumerate(runs):
            q = qc[qc.run == run].iloc[0]
            r = nt[(nt.run == run) & (nt.named_type == "18K") &
                   nt.measure.str.startswith("unit copies per haploid genome")]
            if len(r) != 1:
                raise ValueError(f"{run}: {len(r)} 18K unit k-mer rows")
            rows.append(dict(panel="E", species=sp, run=run, run_index=j, method="k-mers",
                             quantity="copies of the 18K unit per haploid genome (all unit-like copies)",
                             value=float(r.iloc[0].estimate), null_lo=float(q.gene_null_q2_5),
                             null_hi=float(q.gene_null_q97_5), n_short_read_runs=len(runs)))
            m = dp[(dp.run == run) & (dp.mapq_min.astype(int) == 0) &
                   (dp.target_id == "UNITEQ|all unit-like copies")]
            if len(m) != 1:
                raise ValueError(f"{run}: {len(m)} mapping rows of all unit-like copies")
            rows.append(dict(panel="E", species=sp, run=run, run_index=j, method="mapping",
                             quantity="copies of the 18K unit per haploid genome (all unit-like copies)",
                             value=float(m.iloc[0].depth_ratio), n_short_read_runs=len(runs)))
    e = pd.DataFrame(rows)
    # T. multiceps array units: long reads (PacBio of the assembled isolate), short-read 25-mers, assembled
    # HANDOVER: canonical T. multiceps array keys (read by name from the read team's key table until the handover)
    vals = {}
    for k, name in TMUL_KEYS.items():
        r = kn[kn.name == name]
        if len(r) != 1:
            raise ValueError(f"key {name}: {len(r)} rows")
        raw = str(r.iloc[0].value_raw)
        vals[k] = [float(x) for x in raw.split(";") if x.strip()]
    n_pacbio = int((pb.run.astype(str).str.startswith("SRR")).sum())
    extra = [dict(panel="E", species="tmul", method="long-read depth", quantity="array units per haploid genome",
                  range_lo=min(vals["longread"]), range_hi=max(vals["longread"]), n_definitions=len(vals["longread"]),
                  n_pacbio_runs=n_pacbio, source=TMUL_KEYS["longread"]),
             dict(panel="E", species="tmul", method="short-read 25-mers", quantity="array units per haploid genome",
                  range_lo=min(vals["shortread"]), range_hi=max(vals["shortread"]),
                  n_definitions=len(vals["shortread"]), source=TMUL_KEYS["shortread"]),
             dict(panel="E", species="tmul", method="assembled", quantity="array units in the assembly (two arms)",
                  value=vals["assembled"][0], read_support="not supported by reads (second arm)",
                  source=TMUL_KEYS["assembled"])]
    v, lo, hi = stmt["ruled_est"]
    band = a[a.target_key == "control_band"].iloc[0]
    extra.append(dict(panel="E", species="tsol", method="joint estimate (depth + Y69 fraction, five libraries)",
                      quantity="complete TSOL18 units per haploid genome", value=v, interval_lo=lo, interval_hi=hi,
                      null_lo=band.range_lo, null_hi=band.range_hi, n_libraries=len(FIVE)))
    return pd.concat([e, pd.DataFrame(extra)], ignore_index=True)


# ================================================================================================ drawing
def dleader(ax, x0, y0, x1, y1):
    """a 0.35-pt n500 leader in data coordinates (stays attached when the layout moves)"""
    ax.plot([x0, x1], [y0, y1], color=fs.N500, linewidth=fs.LW_HAIR, solid_capstyle="butt", zorder=2.5,
            clip_on=False)


def _mm_per_unit(ax) -> tuple[float, float]:
    w, h = fs.axes_size_mm(ax)
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    return w / (x1 - x0), h / abs(y1 - y0)


def swarm(vals: list[tuple[str, float]], centre: float, ux: float, uy: float, *, sep_mm: float = 2.1,
          pitch_mm: float = 2.1) -> dict:
    """x position of each (library, value): at the centre unless a mark already placed is closer than sep_mm, then
    the nearest free offset (+, -, ++, --) of pitch_mm; deterministic, in value order (dodge only where marks pile)"""
    placed: list[tuple[float, float]] = []
    out = {}
    for acc, v in sorted(vals, key=lambda t: t[1]):
        for k in (0, 1, -1, 2, -2, 3, -3):
            x = centre + k * pitch_mm / ux
            if all(np.hypot((x - px) * ux, (v - py) * uy) >= sep_mm for px, py in placed):
                break
        placed.append((x, v))
        out[acc] = x
    return out


# x layout of panel A (data units): category centres and the offsets of the groups inside a category
CAT_X = {"unit": 0.0, "flank": 2.15, "tsol16": 3.4, "tso31": 4.65, "tso31like": 5.9, "controls": 7.4}
GRP = {"depth_ga": -0.52, "depth": -0.2, "kmer_ga": 0.17, "kmer": 0.42}
JOINT_X = {"kmer": 0.72, "depth": 0.88, "ruled": 1.04}
# '-like' inside the mathtext: the capitals lint reads '$..$-like' as a lower-case word (false positive, reported)
TICK_LABELS = {"unit": fs.gene("TSOL18") + "\nunit", "flank": "unit\nflank", "tsol16": fs.gene("TSOL16") + "\ncontig",
               "tso31": fs.gene("Tso31"), "tso31like": r"$\mathit{Tso31}\text{-like}$" + "\nlocus",
               "controls": "single-copy\ncontrols"}
YMAX_A = 10.0


def draw_a(ax, a: pd.DataFrame, jd: pd.DataFrame):
    ax.set_xlim(-0.85, 7.95)
    ax.set_ylim(-0.4, YMAX_A + 0.3)
    ax.set_yticks([0, 2, 4, 6, 8, 10])
    ax.set_ylabel(NM.COPY_AXES["copies"])
    ax.set_xticks([CAT_X[k] + (0.25 if k == "unit" else 0) for k in CAT_X])
    ax.set_xticklabels([TICK_LABELS[k] for k in CAT_X])
    ax.tick_params(axis="x", length=0)
    ax.get_figure(root=True).draw_without_rendering()
    ux, uy = _mm_per_unit(ax)
    band = a[a.target_key == "control_band"].iloc[0]
    fs.band(ax, band.range_lo, band.range_hi, None)
    fs.ref_line(ax, 1.0, None)
    tr_band = blended_transform_factory(ax.transAxes, ax.transData)
    ax.annotate(fs.ref_label("single_copy_range"), (0.008, band.range_lo), xycoords=tr_band, xytext=(0, -2),
                textcoords="offset points", ha="left", va="top", color=fs.N700)
    pos = {}
    for key, c in CAT_X.items():
        sub = a[(a.target_key == key) & a.value.notna()]
        for method in ("depth", "kmer"):
            m = sub[sub.method == method]
            if m.empty:
                continue
            if key == "controls":
                xs = swarm([(r.library, r.value) for r in m.itertuples()], c, ux, uy)
            else:
                inbar = m[m.library != GAIIX]
                xs = swarm([(r.library, r.value) for r in inbar.itertuples()], c + GRP[method], ux, uy)
                rb = a[(a.target_key == key) & (a.method == f"range_{method}")].iloc[0]
                half = max(abs(x - (c + GRP[method])) for x in xs.values()) + 0.9 / ux
                fs.range_bar(ax, c + GRP[method], rb.range_lo, rb.range_hi, width=2 * half,
                             colour=fs.N300 if method == "depth" else fs.N200)
                if GAIIX in set(m.library):
                    xs[GAIIX] = c + GRP[f"{method}_ga"]
            for r in m.itertuples():
                ax.plot([xs[r.library]], [r.value], zorder=3, clip_on=False,
                        **S.library_style(r.library, filled=method == "depth"))
                pos[(key, method, r.library)] = (xs[r.library], r.value)
    # three joint estimates of the TSOL18 unit with direct labels (S-001); the ruled one (quoted in the text) in ink
    jj = jd[jd.method.astype(str).str.startswith("joint_")]
    label_y = {"ruled": 6.2, "depth": 7.25, "kmer": 8.35}
    x_lab = JOINT_X["ruled"] + 0.17
    for key, variant, label, quoted in JOINT:
        r = jj[jj.joint_variant == variant].iloc[0]
        x = JOINT_X[key]
        col = fs.INK if quoted else fs.N500
        ax.errorbar([x], [r.value], yerr=[[r.value - r.interval_lo], [r.interval_hi - r.value]], fmt="none",
                    ecolor=col, elinewidth=fs.LW_DATA if quoted else fs.LW_CTX, capsize=2,
                    capthick=fs.LW_DATA if quoted else fs.LW_CTX, zorder=3)
        ax.plot([x], [r.value], marker="_", markersize=7, markeredgewidth=fs.LW_EMPH if quoted else fs.LW_DATA,
                color=col, linestyle="none", zorder=3.5)
        y_lab = label_y[key]
        dleader(ax, x + 0.02, r.interval_hi + 0.12, x_lab - 0.05, y_lab - 0.12)
        t = ax.annotate(f"{label}: {est_text(r.value, r.interval_lo, r.interval_hi)}", (x_lab, y_lab),
                        ha="left", va="center", color=fs.INK if quoted else fs.N700)
    # GA IIx flag at the TSOL18 unit (GC-linked excess; values only as that library)
    gx, gy = pos[("unit", "depth", GAIIX)]
    ga_y = 9.75
    dleader(ax, gx, gy + 0.35, gx, ga_y - 0.5)
    ax.annotate("GA IIx: GC-linked excess at this locus", (gx, ga_y), xytext=(-4, 0), textcoords="offset points",
                ha="left", va="center")
    # the deletion in Peruvian genotype 1 at the Tso31-like locus (S-011)
    # the leader runs straight down to the two Peruvian genotype 1 k-mer marks (no other mark in its path)
    pk = [pos[("tso31like", "kmer", acc)] for acc in PERU1 if ("tso31like", "kmer", acc) in pos]
    ref = fs.text.ref("s_depth_other_loci.B")
    xk = float(np.mean([p[0] for p in pk]))
    ax.annotate(f"deleted in Peruvian\ngenotype 1 ({ref})", (xk, 2.35), ha="center", va="bottom", linespacing=1.05)
    dleader(ax, xk, max(p[1] for p in pk) + 0.35, xk, 2.1)
    return pos


def key_libraries() -> list:
    """the library key of the figure (QA editor pass): every library mark drawn in A and D, by name; the grey
    libraries of B and C carry their mark beside the row name"""
    return [Line2D([], [], label=S.LIBRARY[acc].platform_label, **S.library_style(acc, filled=True)) for acc in FIVE]


def key_a() -> list:
    ink = S.library_style("SRR646564", filled=True)
    hs = [Line2D([], [], label="filled: read depth", **ink),
          Line2D([], [], label="open: k-mers", **S.library_style("SRR646564", filled=False)),
          Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0,
                    label="depth range, four libraries\nother than GA IIx"),
          Rectangle((0, 0), 1, 1, facecolor=fs.N200, edgecolor="none", linewidth=0,
                    label="k-mer range, Peruvian genotype 1"),
          Line2D([], [], color=fs.INK, linewidth=fs.LW_DATA, marker="_", markersize=7, markeredgewidth=fs.LW_EMPH,
                 label="quoted joint estimate, 95% interval"),
          Line2D([], [], color=fs.N500, linewidth=fs.LW_CTX, marker="_", markersize=7,
                 markeredgewidth=fs.LW_DATA, label="other joint estimates"),
          ]
    fs.declare_number(95, source="level of the joint-likelihood interval (continuous_N_lo95 / hi95)")
    return hs


def draw_statement(sf, stmt: dict):
    """the ruling-10 statement, both halves together (CONTRIBUTING 7.2), from the supported sets of the plotted data;
    one text element per line (at most 12 words each)"""
    a, b = stmt["ruled"]
    v, lo, hi = stmt["ruled_est"]
    c, d = stmt["alone"]
    e, f = stmt["no_gaiix"]
    lines = [f"{set_text(a, b)} complete units per haploid genome",
             "by the joint estimate across five libraries",
             f"({fs.num(v, 1)}, {fs.num(lo, 1)}–{fs.num(hi, 1)}); the three Illumina libraries",
             f"taken alone give {set_text(c, d)} ({set_text(e, f)} without the",
             "GC-biased GA IIx library)"]
    # lines stepped in points (not in sub-figure fractions), so that the spacing holds whatever the row height
    fig = sf.get_figure(root=True)
    # the head 2 pt below the sub-figure top: glyphs >= 1 mm from the page edge (validator, QA editor pass)
    out = [sf.text(0.04, 0.985, fs.gene("TSOL18") + " unit", ha="left", va="top", fontweight="bold",
                   transform=sf.transSubfigure + ScaledTranslation(0, -2.0 / 72, fig.dpi_scale_trans))]
    for k, txt in enumerate(lines):
        tr = sf.transSubfigure + ScaledTranslation(0, -(12.5 + 9.6 * k) / 72, fig.dpi_scale_trans)
        out.append(sf.text(0.04, 0.985, txt, ha="left", va="top", transform=tr))
    return out


ROW_GROUPS = [("mex_ref", ["SRR522869"]), ("mex_a", ["SRR524725"]), ("mex_pool", ["SRR522868"]),
              ("peru_1", ["SRR646564", "SRR650708"]), ("peru_2", ["SRR644531"]),
              ("zambia", ["SRR14668031", "SRR14668032", "SRR14668033"])]
NOTE_MARK = "ᵃ"
NOTE_TEXT = "unit at {v} times\nsingle-copy depth"
ZAMBIA_UNIT: list = []                  # set by main() from the plotted note row (data_zambia)


def rows_ylim(ax):
    ax.set_ylim(len(ALL) - 0.5, -0.5)


def row_labels(ax):
    """one-line row labels: a genotype with one library is the row; a genotype with several libraries is a two-line
    group label beside its platform / material rows; the library mark (registry shape + colour, default fill) at the
    right of each name is the library key of the whole figure. Drawn into an axes without axis lines."""
    rows_ylim(ax)
    ax.set_xlim(0, 1)
    ax.axis("off")
    fig = ax.get_figure(root=True)
    tr_m = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(-9 / 72, 0, fig.dpi_scale_trans)
    tr_l = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(-15 / 72, 0, fig.dpi_scale_trans)
    for gkey, accs in ROW_GROUPS:
        for acc in accs:
            i = ALL.index(acc)
            ax.plot([1], [i], transform=tr_m, clip_on=False, zorder=3, **S.library_style(acc))
            lab = NM.GENOTYPES[gkey] if len(accs) == 1 else S.LIBRARY[acc].platform_label
            if acc == "SRR14668031":
                lab += NOTE_MARK
            t = ax.text(1, i, lab, transform=tr_l, ha="right", va="center")
            t._fs_row_label = True
            t.set_in_layout(False)
        if len(accs) > 1:
            g = NM.GENOTYPES[gkey]
            w = g.split(" ", 1)
            t = ax.text(0, float(np.mean([ALL.index(a) for a in accs])), w[0] + "\n" + w[1], ha="left",
                        va="center", linespacing=1.05)
            t._fs_row_label = True
            t.set_in_layout(False)
    # the rule behind rows without a marker, under the row names (A-037)
    rule = NM.NO_MARKER_RULE.split(": ", 1)
    t = ax.text(1, len(ALL) - 0.5, rule[0] + ":\n" + rule[1] + "\n" + NOTE_MARK + NOTE_TEXT.format(v=ZAMBIA_UNIT[0]),
                transform=blended_transform_factory(ax.transAxes,
                ax.transData) + ScaledTranslation(-4 / 25.4, -2.5 / 72, fig.dpi_scale_trans), ha="right", va="top",
                linespacing=1.05)
    t.set_in_layout(False)


def row_axis(ax):
    rows_ylim(ax)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 60)
    ax.set_xticks([0, 30, 60])


def text_col(ax):
    rows_ylim(ax)
    ax.set_xlim(0, 1)
    ax.axis("off")


def kn_text(x) -> str:
    if x.n == 0:
        return "not assessed"
    if x.k == 0:
        return fs.frac(0, x.n, x.interval_hi_pct / 100) if x.n >= MIN_N else f"{NM.frac(0, x.n)} not seen"
    return NM.frac(x.k, x.n)


def draw_rows(ax, axt, sub: pd.DataFrame, skip_text=()):
    for x in sub.itertuples():
        i = ALL.index(x.library)
        if x.n >= MIN_N:
            fs.interval(ax, x.fraction_pct, i, x.interval_lo_pct, x.interval_hi_pct)
            ax.plot([x.fraction_pct], [i], zorder=3, clip_on=False, **S.library_style(x.library, filled=x.k > 0))
        if axt is not None and x.library not in skip_text:
            axt.text(0.02, i, kn_text(x), ha="left", va="center").set_in_layout(False)


def draw_b(ax, axt, bc):
    sub = bc[bc.site == "Y69"]
    row_axis(ax)
    text_col(axt)
    for v in (1, 4, 5):
        fs.declare_number(v, source="reference guides of one copy in four and one in five (design constants)")
    fs.ref_line(ax, 20, None, orient="v", second=True)
    fs.ref_line(ax, 25, None, orient="v")
    trt = fs.geometry.y_points_from_axes(ax, 1.0)
    for xv, key, ha, ls in ((20, "one_in_five", "right", (0, (1, 1.5))), (25, "one_in_four", "left", (0, (4, 2)))):
        ax.plot([xv, xv], [0, 3.0], transform=trt, color=fs.N500, linewidth=fs.LW_AXIS, linestyle=ls, clip_on=False)
        ax.text(xv + (-0.8 if ha == "right" else 0.8), 3.0, fs.ref_label(key), transform=trt, ha=ha, va="bottom",
                color=fs.N700).set_in_layout(False)
    draw_rows(ax, axt, sub)
    ax.set_xlabel("Reads with Y69 (%)")


ZAMBIA = ["SRR14668031", "SRR14668032", "SRR14668033"]


def draw_c(axes, axts, ax_syn, bc, sf):
    c = bc[bc.panel == "C"]
    blank = set(ZAMBIA)
    for ax, axt, site in zip(axes, axts, ("T37M", "Y38H")):
        row_axis(ax)
        text_col(axt)
        draw_rows(ax, axt, c[c.site == site], skip_text=blank)
        ax.annotate(site, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 2), textcoords="offset points",
                    ha="center", va="bottom")
    axes[0].set_xlabel("Reads with the TSOL16B-type base (%)", loc="left")
    axes[0].xaxis.label.set_in_layout(False)
    text_col(ax_syn)
    for x in c[c.site == "synonymous"].itertuples():
        if x.library in blank:
            continue
        txt = NM.frac(x.k, x.n)
        if x.k == 0 and x.n >= MIN_N:          # the upper bound of a 0/n row, as in B (QA editor pass)
            u = float(x.interval_hi_pct)
            txt += f" ({fs.num(u, 1 if u < 10 else 0)}%)"
        ax_syn.text(0.02, ALL.index(x.library), txt, ha="left", va="center").set_in_layout(False)
    ax_syn.annotate("synonymous\nsite, not seen\n(at most)", (0.02, 1.0), xycoords="axes fraction", xytext=(0, 2),
                    textcoords="offset points", ha="left", va="bottom", linespacing=1.05).set_in_layout(False)
    # rows without informative reads at the three TSOL16B sites: one text across C (no marker, no line in these rows)
    zg = c[c.library == "SRR14668031"]
    if (zg.k == 0).all() and zg.n.nunique() == 1 and int(zg.n.iloc[0]) < MIN_N:
        t = sf.text(4.0, ALL.index("SRR14668031"), f"{NM.frac(0, int(zg.n.iloc[0]))} at each site, not seen",
                    ha="left", va="center", transform=axes[0].transData)
        t.set_in_layout(False)
    eggs = c[c.library.isin(ZAMBIA[1:])]
    if (eggs.n == 0).all():
        y = (ALL.index(ZAMBIA[1]) + ALL.index(ZAMBIA[2])) / 2
        t = sf.text(4.0, y, "RNA-seq, mostly genomic DNA;\nno reads at these sites: not assessed", ha="left",
                    va="center", linespacing=1.05, transform=axes[0].transData)
        t.set_in_layout(False)


def draw_d(ax, d, bins):
    dd = d[d.panel == "D"]
    dodge = {acc: (i - 1) * 0.27 for i, acc in enumerate(THREE)}
    for r in dd.itertuples():
        ax.plot([r.bin_index + dodge[r.library]], [r.het_per_kb], zorder=3, clip_on=False,
                **S.library_style(r.library, filled=bool(r.filled)))
    ax.set_yscale("log")
    lo, hi = dd.het_per_kb.min(), dd.het_per_kb.max()
    ax.set_ylim(lo / 2.0, hi * 2.0)
    dec = [10.0 ** e for e in range(int(np.ceil(np.log10(lo / 2.0))), int(np.floor(np.log10(hi * 2.0))) + 1)]
    fs.text.plain_log_axis(ax.yaxis, ticks=dec)
    # x: window classes as intervals between their bounds (ticks at the class bounds)
    ax.set_xlim(-0.5, len(bins) - 0.5)
    bounds = [(i + 0.5, _bin_bounds(b)[1]) for i, b in enumerate(bins[:-1])]
    ax.set_xticks([p for p, _ in bounds])
    ax.set_xticklabels([fs.num(v, 1) if v % 1 else fs.num(v) for _, v in bounds])
    i_thr = next(i for i, b in enumerate(bins) if _bin_bounds(b)[1] == COLLAPSE)
    fs.ref_line(ax, i_thr + 0.5, fs.ref_label("collapse"), orient="v")
    ax.set_xlabel(NM.COPY_AXES["depth"])
    ax.set_ylabel("Heterozygous-looking\nsites per kb", linespacing=1.05)


def key_d(d) -> list:
    dd = d[d.panel == "D"]
    strict = dd[~dd.filled.astype(bool)].iloc[0]
    qual = int(dd.qual_min.iloc[0])
    return [Line2D([], [], label=f"filled: all heterozygous calls, QUAL ≥ {qual}",
                   **S.library_style("SRR524725", filled=True)),
            Line2D([], [], label=f"open: read fraction {fs.num(strict.read_fraction_min, 1)}–"
                                 f"{fs.num(strict.read_fraction_max, 1)}, both strands",
                   **S.library_style("SRR524725", filled=False))]


E_ROWS = ["tsol", "tsag", "tasi", "tmul", "tmul_array"]


def draw_e(ax, e):
    y = {k: i for i, k in enumerate(E_ROWS)}
    ax.set_ylim(len(E_ROWS) - 0.45, -0.55)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 22)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_xlabel(NM.COPY_AXES["copies"])
    fig = ax.get_figure(root=True)
    for sp in ("tsol", "tsag", "tasi", "tmul"):
        s = e[(e.species == sp) & e.null_lo.notna()]
        lo, hi = s.null_lo.min(), s.null_hi.max()
        for rr in [y[sp]] + ([y["tmul_array"]] if sp == "tmul" else []):
            ax.add_patch(Rectangle((lo, rr - 0.42), hi - lo, 0.84, facecolor=fs.N100, edgecolor="none", linewidth=0,
                                   zorder=0))
    fs.ref_line(ax, 1.0, None, orient="v")
    t = e[e.species == "tsol"].iloc[0]
    ax.errorbar([t.value], [y["tsol"]], xerr=[[t.value - t.interval_lo], [t.interval_hi - t.value]], fmt="none",
                ecolor=fs.INK, elinewidth=fs.LW_DATA, capsize=2, capthick=fs.LW_DATA, zorder=3)
    ax.plot([t.value], [y["tsol"]], marker="|", markersize=7, markeredgewidth=fs.LW_EMPH, color=fs.INK,
            linestyle="none", zorder=3.5)
    off = {("k-mers", 0): -0.3, ("k-mers", 1): -0.1, ("mapping", 0): 0.1, ("mapping", 1): 0.3}
    for r in e[e.method.isin(["k-mers", "mapping"])].itertuples():
        o = off[(r.method, int(r.run_index))] if int(r.n_short_read_runs) > 1 else \
            (-0.15 if r.method == "k-mers" else 0.15)
        fs.dots(ax, [r.value], [y[r.species] + o], colour=fs.INK, marker="o", filled=r.method == "mapping",
                clip_on=False)
    ya = y["tmul_array"]
    lr = e[e.method == "long-read depth"].iloc[0]
    sr = e[e.method == "short-read 25-mers"].iloc[0]
    asm = e[e.method == "assembled"].iloc[0]
    fs.range_bar(ax, ya - 0.17, lr.range_lo, lr.range_hi, width=0.22, orient="h", colour=fs.N700)
    fs.range_bar(ax, ya + 0.17, sr.range_lo, sr.range_hi, width=0.22, orient="h", colour=fs.N300)
    ax.plot([asm.value], [ya], marker="x", markersize=4.5, markeredgewidth=fs.LW_DATA, color=fs.INK,
            linestyle="none", zorder=3)
    labels = {"tsol": fs.species("tsol", bold=True) + ", joint estimate",
              "tsag": fs.species("tsag") + f", {_runs(e, 'tsag')}",
              "tasi": fs.species("tasi") + f", {_runs(e, 'tasi')}",
              "tmul": fs.species("tmul") + f", {_runs(e, 'tmul')}",
              "tmul_array": fs.species("tmul") + " array units"}
    tr = blended_transform_factory(ax.transAxes, ax.transData) + ScaledTranslation(-3 / 72, 0, fig.dpi_scale_trans)
    for k, lab in labels.items():
        tt = ax.text(0, y[k], lab, transform=tr, ha="right", va="center")
        tt._fs_row_label = True
    fs.row_heading(ax, "18K unit")


def _runs(e, sp) -> str:
    n = int(e[e.species == sp].n_short_read_runs.dropna().iloc[0])
    return f"{n} short-read run" + ("s" if n != 1 else "")


def key_e(n_pacbio: int) -> list:
    k_open = Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS_OPEN, False),
                    markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75,
                    label=NM.METHOD["kmer"] + ", one per run")
    k_fill = Line2D([], [], linestyle="none", marker="o", markersize=fs.shape_size("o", fs.MS),
                    markerfacecolor=fs.INK, markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                    label=NM.METHOD["depth"] + ", one per run")
    band = Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                     label=fs.ref_label("single_copy_range"))
    lr = Rectangle((0, 0), 1, 1, facecolor=fs.N700, edgecolor="none", linewidth=0,
                   label=f"long-read depth, range\n({n_pacbio} PacBio runs)")
    sr = Rectangle((0, 0), 1, 1, facecolor=fs.N300, edgecolor="none", linewidth=0, label="short-read 25-mers, range")
    asm = Line2D([], [], linestyle="none", marker="x", markersize=4.5, markeredgewidth=fs.LW_DATA, color=fs.INK,
                 label="assembled: ten units in two arms,\nnot supported by reads")
    return [k_open, k_fill, band, lr, sr, asm]


# ================================================================================================ main
# row 2 columns (mm): row names, B axis, B k/n, C T37M axis, k/n, C Y38H axis, k/n, synonymous k/n
ROW2_MM = [42, 21, 27, 20, 9.5, 20, 9.5, 17]   # C k/n 9.5 (QA editor pass: synonymous bounds >= 1 mm off the page edge)
ROW2_TOP_MM, ROW2_BOTTOM_MM = 7.0, 8.5
HEIGHT_MM = 180          # 175 cannot hold A >= 42 mm, B-C rows >= 4.6 mm and D >= 35 mm together (reported)


def row2_axes(fig, sf) -> list:
    """the eight column axes of row 2 at fixed millimetre widths (outside the layout engine, which would spread
    eight columns with equal gaps): row names, B, B k/n, C T37M, k/n, C Y38H, k/n, synonymous k/n"""
    fig.draw_without_rendering()
    bb = sf.bbox
    w_mm, h_mm = bb.width / fig.dpi * 25.4, bb.height / fig.dpi * 25.4
    print(f"row 2 sub-figure {w_mm:.1f} x {h_mm:.1f} mm", file=sys.stderr)
    top, bottom = ROW2_TOP_MM, ROW2_BOTTOM_MM
    x = (w_mm - sum(ROW2_MM)) / 2
    out = []
    for w in ROW2_MM:
        ax = sf.add_axes((x / w_mm, bottom / h_mm, w / w_mm, (h_mm - top - bottom) / h_mm))
        ax.set_in_layout(False)
        out.append(ax)
        x += w
    return out


def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    a = data_a()
    jd, stmt = data_joint()
    bc = data_bc()
    zam = data_zambia()
    ZAMBIA_UNIT.append(fs.num(float(zam.value.iloc[0]), 0))
    d, bins = data_d()
    e = data_e(stmt, a)
    out = figio.outdir()
    for m in check_table2(a, jd) + [check_tableS6(bc)]:
        figio.note(m)
        print(m, file=sys.stderr)

    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    r1, r2, r3 = fs.subfigures(fig, 3, 1, height_ratios=[58, 59.5, 62.5])
    sfa, sfk = fs.subfigures(r1, 1, 2, width_ratios=[108, 62])
    ax_a = sfa.subplots()
    draw_a(ax_a, a, jd)
    draw_statement(sfk, stmt)
    fs.legend(sfk, key_a(), where="lower center", ncol=1)
    fs.legend(r1, key_libraries(), where="lower center", ncol=len(FIVE))
    axs = row2_axes(fig, r2)
    ax_lab, ax_b, ax_bt, ax_c1, ax_c1t, ax_c2, ax_c2t, ax_syn = axs
    row_labels(ax_lab)
    draw_b(ax_b, ax_bt, bc)
    draw_c([ax_c1, ax_c2], [ax_c1t, ax_c2t], ax_syn, bc, r2)
    fs.subpanel(ax_c2, of=ax_c1)
    fs.subpanel(ax_b, of=ax_lab)
    sfd, sfe = fs.subfigures(r3, 1, 2, width_ratios=[68, 102])
    ax_d = sfd.subplots()
    draw_d(ax_d, d, bins)
    fs.legend(sfd, key_d(d), where="lower center", ncol=1)
    ax_e = sfe.subplots()
    draw_e(ax_e, e)
    fs.legend(sfe, key_e(int(e.n_pacbio_runs.dropna().iloc[0])), where="lower center", ncol=2)
    fs.panel_letters([ax_a, ax_lab, ax_c1, ax_d, ax_e])
    for nm, ax in (("A", ax_a), ("B", ax_b), ("C T37M", ax_c1), ("D", ax_d), ("E", ax_e)):
        w, h = fs.axes_size_mm(ax)
        print(f"axes {nm}: {w:.1f} x {h:.1f} mm", file=sys.stderr)
    jd_out = jd.assign(joint_variant=jd.joint_variant.str.replace("allele fraction", "Y69 read fraction"))
    plotted = pd.concat([a, jd_out, bc, zam, d, e], ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="GENOTYPE")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
