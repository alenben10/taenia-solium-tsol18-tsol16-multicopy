#!/usr/bin/env python3
"""Fig 4 - Copy number and differences between copies (W2, GENOTYPE scale).

Panels (figure_plan.tsv rows Fig4 A-E; reading order A, B, then C and D side by side, E last):
  A  copies per haploid genome of the TSOL18 unit, its flank, the TSOL16 contig, Tso31, the Tso31-like locus and
     five single-copy control genes; one marker per library (shape + genotype colour from the registry), read depth
     filled, k-mers open (method registry: fill encodes the method); n300 range bars across the libraries of each
     method; the S1-02 joint estimate with a library term (ink ticks with their 95 % interval) where that table exists;
     single-copy band and the line at 1; GA IIx flagged. No integer, no line at 5.
     Same inputs and row selectors as Table 2 (tables/table2.py LOCI); equality with Table2.tsv is asserted when the
     table file exists.
  B  cumulative distributions of depth relative to single-copy depth (median of the three Illumina libraries) for
     all genes and genes of large orthogroups (family genes excluded) and the frozen family classes (OAF-only loci,
     loci inside the mixed genes, oncA-like loci): fig4b_dosage_ecdf (derive/fig4b_dosage_ecdf.py, from the read
     team's re-join to the frozen locus list, S1-18; set sizes asserted equal to the team's classes); threshold 1.5.
  C  reads with H69 and Y69 at contig_01408:2240 in all nine libraries (published_variant_read_support, filter q0 =
     no base-quality filter, duplicates removed: the Table S13 source and filter); k/n printed; Wilson 95 % interval
     and fraction marker only where n >= 20; 0/n = open marker and 'not seen' (n >= 20) or counts only.
  D  the same for the three positions that distinguish TSOL16B (contig_02541:4602, 4604, 4615), small multiples
     sharing the library rows of C.
  E  conditional (S2-06): copies per haploid genome of the 18K, 16K, 45W and Tso31 types in other Taenia, drawn only
     when the WP2-B B2 verdict on the T. multiceps positive control says 'passed' (xsp_reconcile_headlines, 20:54). Otherwise
     omitted through a logged branch. FIG4_TEST_E=1 with FIG_DRAFT=1 draws it from the current tables to test the code.
"""
from __future__ import annotations

import math
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "tables"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402

FIG = "Fig4"
S = fs.semantics
FIVE = list(S.FIVE_INTERPRETABLE)
THREE = list(S.THREE_ILLUMINA)
ALL = list(S.LIBRARY_ORDER)
GAIIX = next(a for a in FIVE if S.LIBRARY[a].note.startswith("GC-linked"))
MIN_N = 20                      # FIGURE_PLAN Fig 4: fractions only for libraries with >= 20 reads at the site
PRIMARY_TAU = "empirical excess (primary)"
JOINT_VARIANTS = {"depth": "depth | five libraries", "kmer": "k-mers | three Illumina libraries"}

# panel A targets: key -> (tick label, table2 LOCI label, joint-estimate target)
TARGETS = [
    ("unit", "TSOL18 unit (5,363 bp, joined head to tail)", "TSOL18_unit_body"),
    ("flank", "Flank of the TSOL18 unit", "TSOL18_flank_control"),
    ("tsol16", "TSOL16 contig (contig_02541)", "TSOL16_contig"),
    ("tso31", "Tso31 (L012)", "Tso31_L012_control"),
    ("tso31like", "Tso31-like locus L013", None),
]


# ------------------------------------------------------------------------------------------------ helpers
def lib_kw(acc: str, filled: bool) -> dict:
    """the registry mark of a library (identity = shape + genotype colour); fill encodes the method (filled = read
    depth or a read fraction > 0, open = k-mers or 0 reads with the variant)"""
    return fs.library_style(acc, filled=filled)


# joint estimate: an ink tick (every registry shape is a library), beside the marks of its method
JOINT_KW = dict(marker="_", markersize=7, markeredgewidth=fs.LW_EMPH, color=fs.INK, linestyle="none")


def table_file(tid: str) -> Path | None:
    """the rendered table (final first, then draft) - read only to assert that the figure shows the same values"""
    for d in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d / f"{tid}.tsv"
        if p.exists():
            return p
    return None


def first_number(cell) -> float | None:
    m = re.match(r"\s*(−?-?[\d,]+(?:\.\d+)?)", str(cell))
    return float(m.group(1).replace(",", "").replace("−", "-")) if m else None


# ------------------------------------------------------------------------------------------------ panel A data
def data_a():
    import table2   # same row selectors as Table 2 (tables/table2.py)
    cn = figio.load("copy_number_named_loci")
    km = figio.load("tsol18_kmer_profile")
    sel = {lab: (tid, ks) for lab, tid, ks in table2.LOCI}
    rows = []
    for key, t2label, _jt in TARGETS:
        tid, ksel = sel[t2label]
        r = cn[cn.target_id.str.startswith(tid)]
        if len(r) != 1:
            raise ValueError(f"{tid}: {len(r)} rows in copy_number_cross_library")
        r = r.iloc[0]
        for acc in FIVE:
            rows.append(dict(panel="A", target=key, target_id=r.target_id, library=acc, method="depth",
                             value=float(r[f"ratio_{acc}"]), interval_lo=float(r[f"ci_lo_{acc}"]),
                             interval_hi=float(r[f"ci_hi_{acc}"]),
                             interval_kind="95 % interval of the single-library technical model"))
        if ksel is None:
            continue
        wt, s = ksel
        for acc in THREE:
            m = km[(km.library == acc) & (km.window_type == wt) & ((km.segment == s) if wt == "segment" else
                                                                   (km.contig == s))]
            if len(m) != 1 or str(m.iloc[0].kmer_usable) != "yes" or pd.isna(m.iloc[0].copies):
                raise ValueError(f"k-mers {key} {acc}: {len(m)} usable rows")
            m = m.iloc[0]
            rows.append(dict(panel="A", target=key, target_id=f"{wt}:{s}", library=acc, method="kmer",
                             value=float(m.copies), interval_lo=float(m.copies_iqr_lo),
                             interval_hi=float(m.copies_iqr_hi), interval_kind="inter-quartile range of k-mers"))
    ranges(rows)
    ctl = cn[cn["class"] == "busco10_single"]
    if len(ctl) < 1:
        raise ValueError("no single-copy control genes (class busco10_single)")
    for r in ctl.itertuples():
        for acc in FIVE:
            rows.append(dict(panel="A", target="control", target_id=r.target_id, library=acc, method="depth",
                             value=float(getattr(r, f"ratio_{acc}")), interval_lo=float(getattr(r, f"ci_lo_{acc}")),
                             interval_hi=float(getattr(r, f"ci_hi_{acc}")),
                             interval_kind="95 % interval of the single-library technical model"))
    ranges(rows, only="control")
    return pd.DataFrame(rows)


RANGE_SET = {"depth": "four interpretable libraries other than GA IIx", "kmer": "Peruvian genotype 1 libraries"}


def ranges(rows: list, only: str | None = None) -> None:
    """range bar of each target x method across the libraries of its set WITHOUT the GA IIx library (lead's
    ruling: GA IIx values appear only as that library, never as the end of a range); appended to the data rows"""
    df = pd.DataFrame(rows)
    df = df[df.method.isin(["depth", "kmer"])]
    for (target, method), g in df.groupby(["target", "method"], sort=False):
        if (only and target != only) or (not only and target == "control"):
            continue
        s = g[g.library != GAIIX]
        libs = [x for x in ALL if x in set(s.library)]
        if method == "kmer" and {S.LIBRARY[x].genotype for x in libs} != {"peru_1"}:
            raise ValueError(f"k-mer range set changed: {libs}; update RANGE_SET")
        rows.append(dict(panel="A", target=target, target_id="range", library=";".join(libs),
                         method=f"range_{method}", value=np.nan, interval_lo=float(s.value.min()),
                         interval_hi=float(s.value.max()),
                         interval_kind=f"range across the {RANGE_SET[method]} (bar of panel A)"))


def check_table2(a: pd.DataFrame) -> str:
    """assert that panel A shows the values of Table 2 (two decimals), when the table file exists"""
    p = table_file("Table2")
    if p is None:
        return "Table2.tsv not rendered: equality not checked"
    t2 = pd.read_csv(p, sep="\t", dtype=str)
    labels = {k: lab for k, lab, _ in TARGETS}
    n = 0
    for key, lab in labels.items():
        for method, word in (("depth", "read depth"), ("kmer", "k-mers")):
            sub = a[(a.target == key) & (a.method == method)]
            if sub.empty:
                continue
            row = t2[(t2.row == lab) & t2.method.str.startswith(word)]
            if len(row) != 1:
                raise AssertionError(f"Table 2 has {len(row)} rows for {lab} / {word}")
            for x in sub.itertuples():
                tv = first_number(row.iloc[0][x.library])
                if tv is None or abs(tv - round(x.value, 2)) > 0.0051:
                    raise AssertionError(f"Fig 4A {lab} {word} {x.library}: {x.value} vs Table 2 {row.iloc[0][x.library]}")
                n += 1
    return f"{n} panel-A values equal to {figio.rel(p)}"


def data_joint():
    """S1-02 joint estimate (continuous N with its 95 % interval) or None (logged branch)"""
    try:
        j = figio.load("joint_copy_number_supported_sets")
    except figio.PendingInput as e:
        figio.note(f"Fig 4A branch: joint estimate not drawn ({e.reason}); panel = depth and k-mers, no joint estimate")
        return None
    rows = []
    for key, _lab, jt in TARGETS:
        if jt is None:
            continue
        for method, variant in JOINT_VARIANTS.items():
            r = j[(j.target == jt) & (j.variant == variant) & (j.tau_mode == PRIMARY_TAU)]
            if len(r) != 1:
                raise ValueError(f"joint estimate {jt} / {variant}: {len(r)} rows")
            r = r.iloc[0]
            rows.append(dict(panel="A", target=key, target_id=jt, library=r.libraries_used, method=f"joint_{method}",
                             value=float(r.continuous_N_ml), interval_lo=float(r.continuous_N_lo95),
                             interval_hi=float(r.continuous_N_hi95),
                             interval_kind=f"95 % interval of the joint likelihood ({variant}; tau {r.tau_mode})"))
    figio.note("Fig 4A branch: joint estimate drawn (joint_copy_number_supported_sets, primary tau)")
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ panel B data
B_SETS_REJOINED = [("all", "Other genes", "N300", False, 0),          # family genes excluded (legend)
                   ("large", "Large-orthogroup genes", "N500", True, 0),
                   ("oaf_only", "OAF-only loci", "INK", False, 1), ("mixed", "Loci in mixed genes", "INK", True, 0),
                   ("onca", "oncA-like loci", "N500", False, 0)]


def data_b():
    """ECDF sets on the FROZEN locus list (S1-18 re-join of the read team, 18:38): fig4b_dosage_ecdf, a derived table
    whose set sizes are asserted equal to the team's classes (derive/fig4b_dosage_ecdf.py). The round-0 overview table
    (copy_number_overview) is no longer read."""
    d = figio.load("fig4b_dosage_ecdf")
    known = {k for k, *_ in B_SETS_REJOINED}
    if set(d.set_key) - known:
        raise ValueError(f"unknown sets in fig4b_dosage_ecdf: {set(d.set_key) - known}")
    figio.note("Fig 4B branch: frozen locus list (fig4b_dosage_ecdf)")
    out = []
    for key, g in d.groupby("set_key", sort=False):
        v = np.sort(g.value.astype(float).values)
        out.append(pd.DataFrame(dict(panel="B", set=g.team_class.iloc[0], set_key=key, n=len(v), value=v,
                                     ecdf=np.arange(1, len(v) + 1) / len(v), rejoined=True)))
    return pd.concat(out, ignore_index=True), True


# --------------------------------------------------------------------------------------------- panels C, D data
SITES = [("C", "AF017788.1", "contig_01408", 2240, "Y69"),
         ("D", "AY147842.1", "contig_02541", 4602, "T37M"),
         ("D", "AY147842.1", "contig_02541", 4604, "Y38H"),
         ("D", "AY147842.1", "contig_02541", 4615, "synonymous")]


def data_cd():
    pv = figio.load("published_variant_read_support")
    miss = [a for a in ALL if f"{a}_q0_pub" not in pv.columns or f"{a}_q0_depth" not in pv.columns]
    if miss:   # FIGURE_PLAN 8.1: the figure is not drawn without the material where Y69 is not seen
        raise figio.PendingInput("published_variant_read_support", f"columns of {miss} missing (S2-01)")
    rows = []
    for panel, acc_pub, contig, pos, label in SITES:
        g = pv[(pv.accession == acc_pub) & pv.contig.str.endswith(contig) & (pv.pos == pos)]
        if g.empty:
            raise ValueError(f"{acc_pub} {contig}:{pos} not in published_variant_read_support")
        cols = [f"{a}_q0_{x}" for a in ALL for x in ("ref", "pub", "depth")]
        if len(g) > 1 and not (g[cols].nunique() <= 1).all():
            raise ValueError(f"{acc_pub}:{pos}: duplicate alignments with different counts")
        r = g.sort_values(["aln_primary", "pub_id"], ascending=[False, True]).iloc[0]
        for acc in ALL:
            k, n, ref = int(r[f"{acc}_q0_pub"]), int(r[f"{acc}_q0_depth"]), int(r[f"{acc}_q0_ref"])
            if ref + k != n:
                raise ValueError(f"{acc_pub}:{pos} {acc}: ref {ref} + variant {k} != {n}")
            lo = hi = frac = np.nan
            if n >= MIN_N:
                lo, hi = fs.marks.wilson(k, n)
                frac = k / n
            rows.append(dict(panel=panel, site=label, record=acc_pub, contig=contig, pos=pos,
                             ref_base=r.ref_base, variant_base=r.published_base, library=acc,
                             library_label=S.library_label(acc), reads_reference_type=ref, k=k, n=n,
                             fraction_pct=100 * frac if n >= MIN_N else np.nan,
                             wilson_lo_pct=100 * lo if n >= MIN_N else np.nan,
                             wilson_hi_pct=100 * hi if n >= MIN_N else np.nan,
                             state=("not assessed" if n == 0 else "not seen" if k == 0 else "seen"),
                             drawn=("fraction" if n >= MIN_N else "counts only" if n > 0 else "no reads"),
                             filter="q0: no base-quality filter, duplicates removed"))
    return pd.DataFrame(rows)


def check_tableS13(cd: pd.DataFrame) -> str:
    p = table_file("TableS13")
    if p is None:
        return "TableS13.tsv not rendered: equality not checked"
    t = pd.read_csv(p, sep="\t", dtype=str)
    n = 0
    for x in cd.itertuples():
        site = f"{x.contig}:{fs.num(x.pos)}"
        row = t[(t.record == x.record) & (t.site == site) & (t.library == x.library_label)]
        if len(row) != 1:
            raise AssertionError(f"Table S13: {len(row)} rows for {x.record} {site} {x.library_label}")
        want = ("not assessed" if x.n == 0 else f"not seen (0 of {fs.num(x.n)})" if x.k == 0 else
                f"{fs.num(x.k)} of {fs.num(x.n)}")
        if row.iloc[0].q0 != want:
            raise AssertionError(f"Fig 4C/D {x.record} {site} {x.library}: {want} vs Table S13 {row.iloc[0].q0}")
        n += 1
    return f"{n} read counts equal to {figio.rel(p)} (column: no base-quality filter)"


# ------------------------------------------------------------------------------------------------ panel E data
def verdict() -> tuple[str, str]:
    """('passed' | 'failed' | 'not reported', reason) from the WP2-B B2 headlines"""
    try:
        p = figio.path("xsp_reconcile_headlines")   # 20:54; supersedes the 17:06 headlines (xsp_copy_number_verdict)
    except figio.PendingInput as e:
        return "not reported", e.reason
    qualified = None
    for line in p.read_text(encoding="utf-8").splitlines():
        low = line.lower()
        if "positive control" in low:
            if re.search(r"\b(passed|passes|pass)\b", low) and not re.search(r"\bnot pass|\bfail", low):
                return "passed", line.strip()
            if re.search(r"\bfail", low):
                return "failed", line.strip()
        if "verdict" in low and "positive control" in low and qualified is None:
            qualified = line.strip()
    if qualified is not None:   # a verdict without 'passed' / 'failed': the lead decides; not drawn meanwhile
        return "stated without 'passed' or 'failed'", f"{figio.rel(p)}: {qualified[:400]}"
    return "not reported", f"{figio.rel(p)} has no line stating the positive-control verdict"


E_TYPES = [("18K", "unit copies per haploid genome", "18K unit"), ("18K", "sum", "18K"), ("16K", "sum", "16K"),
           ("45W_d1", "sum", "45W d1"), ("45W_d2", "sum", "45W d2"), ("Tso31_d1", "sum", "Tso31 d1"),
           ("Tso31_d2", "sum", "Tso31 d2")]


def data_e():
    nt = figio.load("xsp_named_type_copy_number")
    qc = figio.load("xsp_kmer_qc")
    usable = set(qc[qc.usable.astype(str) == "True"].run)
    rows = []
    for sp in [s for s in fs.SPECIES_ORDER if s in set(nt.species)]:
        runs = [r for r in dict.fromkeys(nt[nt.species == sp].run) if r in usable]
        for j, run in enumerate(runs):
            sub = nt[(nt.species == sp) & (nt.run == run)]
            for typ, kind, lab in E_TYPES:
                if kind == "sum":
                    r = sub[(sub.named_type == typ) & sub.measure.str.startswith(("sum", "assembled"))]
                else:
                    r = sub[(sub.named_type == typ) & sub.measure.str.startswith(kind)]
                if len(r) != 1:
                    continue
                r = r.iloc[0]
                platform = qc[qc.run == run].platform.iloc[0]
                rows.append(dict(panel="E", species=sp, run=run, run_index=j, platform=platform, type=lab,
                                 n_assembled_loci=(int(r.n_assembled_loci) if not pd.isna(r.n_assembled_loci) else
                                                   np.nan),
                                 value=float(r.estimate) if not pd.isna(r.estimate) else np.nan,
                                 null_lo=float(r.null_lo) if not pd.isna(r.null_lo) else np.nan,
                                 null_hi=float(r.null_hi) if not pd.isna(r.null_hi) else np.nan,
                                 measure=r.measure))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ drawing
POS = {"depth": -0.17, "kmer": 0.24}
JOINT_POS = {"depth": 0.04, "kmer": 0.40}
RANGE_COLOUR = {"depth": fs.N300, "kmer": fs.N200}     # the two library sets get two swatches in the key
DODGE = 0.075


def draw_a(ax, a: pd.DataFrame, joint: pd.DataFrame | None):
    keys = [k for k, _l, _j in TARGETS] + ["control"]
    lo_ctl = a[a.target == "control"].value.min()
    hi_ctl = a[a.target == "control"].value.max()
    fs.band(ax, lo_ctl, hi_ctl, None)
    fs.direct_label(ax, -0.5, lo_ctl, "range of single-copy controls", dx_pt=0, dy_pt=-1.5, ha="left", va="top",
                    secondary=True)
    fs.ref_line(ax, 1.0, None)
    for i, key in enumerate(keys):
        sub = a[a.target == key]
        for method in ("depth", "kmer"):
            m = sub[sub.method == method]
            if m.empty:
                continue
            inbar = [x for x in ALL if x in set(m.library) and x != GAIIX]
            c0 = i + (POS[method] if key != "control" else 0.0)
            offs = {acc: c0 + (k - (len(inbar) - 1) / 2) * DODGE for k, acc in enumerate(inbar)}
            offs[GAIIX] = c0 - ((len(inbar) - 1) / 2 + 1.35) * DODGE      # GA IIx outside its bar
            rb = a[(a.target == key) & (a.method == f"range_{method}")].iloc[0]
            fs.range_bar(ax, c0, rb.interval_lo, rb.interval_hi, width=(len(inbar) - 1) * DODGE + 0.08,
                         colour=RANGE_COLOUR[method])
            for x in m.itertuples():
                ax.plot([offs[x.library]], [x.value], zorder=3, **lib_kw(x.library, method == "depth"))
        if joint is not None:
            jj = joint[joint.target == key]
            for method in ("depth", "kmer"):
                r = jj[jj.method == f"joint_{method}"]
                if r.empty:
                    continue
                r = r.iloc[0]
                xj = i + JOINT_POS[method]
                fs.interval(ax, xj, r.value, r.interval_lo, r.interval_hi, orient="v")
                ax.plot([xj], [r.value], zorder=3, **JOINT_KW)
    # the GA IIx flag (consistency_rules section 2): at its TSOL18-unit depth marker
    g = a[(a.target == "unit") & (a.method == "depth") & (a.library == GAIIX)].iloc[0]
    gx = 0 + POS["depth"] - ((len(FIVE) - 2) / 2 + 1.35) * DODGE
    fs.marks.leader(ax, gx, g.value, 6, 30)
    fs.direct_label(ax, gx, g.value, "GA IIx: GC-linked excess at this locus", dx_pt=6, dy_pt=30, va="bottom",
                    ha="left")
    ax.set_xlim(-0.55, len(keys) - 0.45)
    ax.set_ylim(0, 9)
    ax.set_yticks([0, 2, 4, 6, 8])
    ax.set_ylabel("Copies per haploid genome")
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels([fs.gene("TSOL18") + "\nunit", "Unit\nflank", fs.gene("TSOL16") + "\ncontig",
                        fs.gene("Tso31"), fs.gene("Tso31") + "-like\nlocus", "Single-copy\ncontrols"])
    ax.tick_params(axis="x", length=0)


def key_a(joint, with_e=False):
    hs = fs.library_handles(FIVE, filled=True)
    hs += [Line2D([], [], label="read depth", **dict(marker="o", markersize=fs.MS, markerfacecolor=fs.INK,
                                                       markeredgecolor=fs.WHITE, markeredgewidth=0.5,
                                                       linestyle="none")),
           Line2D([], [], label="k-mers", **dict(marker="o", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE,
                                                  markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none")),
           Rectangle((0, 0), 1, 1, facecolor=RANGE_COLOUR["depth"], edgecolor="none", linewidth=0,
                     label="range, four interpretable\nlibraries other than GA IIx"),
           Rectangle((0, 0), 1, 1, facecolor=RANGE_COLOUR["kmer"], edgecolor="none", linewidth=0,
                     label="range, " + RANGE_SET["kmer"])]
    if joint is not None:
        fs.declare_number(95, source="level of the joint-likelihood interval (continuous_N_lo95 / hi95)")
        hs += [Line2D([], [], label="joint estimate per method,\n95% interval", **JOINT_KW)]
    if with_e:
        hs += [Line2D([], [], label="E: second run of a species (k-mers)", marker="s", markersize=fs.MS_OPEN,
                      markerfacecolor=fs.WHITE, markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none"),
               Rectangle((0, 0), 1, 1, facecolor=fs.N100, edgecolor="none", linewidth=0,
                         label="E: sum expected if all loci single copy")]
    return hs


def draw_b(ax, b: pd.DataFrame, rejoined: bool) -> list:
    """ECDF step lines (no smoothing); returns the key handles (the curves cross too often for direct labels)"""
    xmin, xmax = 0.1, 50.0
    style = {k: (getattr(fs, c), d, emph) for k, _l, c, d, emph in B_SETS_REJOINED}
    names = {k: lab for k, lab, *_ in B_SETS_REJOINED}
    if not rejoined:
        raise ValueError("Fig 4B is drawn only on the frozen locus list")
    for key in [k for k, *_ in B_SETS_REJOINED if k in set(b.set_key)][::-1] + []:
        g = b[b.set_key == key]
        x = np.clip(g.value.values, xmin, xmax)
        y = g.ecdf.values
        col, dashed, emph = style[key]
        ax.step(np.r_[xmin, x, xmax], np.r_[0, y, 1], where="post", color=col,
                linewidth=fs.LW_EMPH if emph else fs.LW_CTX, linestyle=(0, (4, 2)) if dashed else "solid",
                zorder=4 if emph else 3)
    handles = []
    for key in [k for k, *_ in B_SETS_REJOINED if k in set(b.set_key)]:
        g = b[b.set_key == key]
        col, dashed, emph = style[key]
        handles.append(Line2D([], [], color=col, linewidth=fs.LW_EMPH if emph else fs.LW_CTX,
                              linestyle=(0, (4, 2)) if dashed else "solid",
                              label=f"{names[key]} ({fs.n_label(int(g.n.iloc[0]))})"))
    fs.ref_line(ax, 1.5, "collapse threshold", orient="v", ha="left")
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    fs.text.plain_log_axis(ax.xaxis, ticks=[0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50])
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Depth relative to single-copy depth\n(median, three Illumina libraries)")
    ax.set_ylabel("Cumulative fraction")
    return handles


def binom_row(ax, row, x):
    """one library row: fraction marker + Wilson interval where n >= MIN_N, else counts only; k/n at the right"""
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    if x.n == 0:
        ax.text(1.04, row, "not assessed", transform=tr, ha="left", va="center", color=fs.N700)
        return
    if x.n >= MIN_N:
        fs.interval(ax, x.fraction_pct, row, x.wilson_lo_pct, x.wilson_hi_pct)
        ax.plot([x.fraction_pct], [row], zorder=3, clip_on=False, **lib_kw(x.library, x.k > 0))
    ax.text(1.04, row, f"{fs.num(x.k)}/{fs.num(x.n)}" + ("\nnot seen" if x.k == 0 else ""), transform=tr,
            ha="left", va="center", linespacing=1.0)


def draw_rows(ax, sub: pd.DataFrame, *, labels: bool):
    for i, acc in enumerate(ALL):
        binom_row(ax, i, sub[sub.library == acc].iloc[0])
    ax.set_ylim(len(ALL) - 0.5, -0.5)
    ax.set_yticks(range(len(ALL)))
    if labels:
        lab = []
        for acc in ALL:
            lib = S.LIBRARY[acc]
            lab.append(f"{lib.label}\n{'RNA-seq, mostly genomic DNA'}" if lib.kind == "rna" else
                       S.library_label(acc, two_lines=True))
        ax.set_yticklabels(lab, linespacing=1.0)
    else:
        ax.tick_params(axis="y", labelleft=False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 60)
    ax.set_xticks([0, 30, 60])


def draw_c(ax, cd):
    for v in (1, 4, 5):
        fs.declare_number(v, source="reference guides of one copy in four and one in five (constants of the design)")
    fs.ref_line(ax, 25, "1 copy in 4", orient="v", ha="left")
    fs.ref_line(ax, 20, "1 in 5", orient="v", second=True, ha="right")
    draw_rows(ax, cd[cd.panel == "C"], labels=True)
    ax.set_xlabel("Reads with Y69 (%)")


def draw_d(axes, cd):
    d = cd[cd.panel == "D"]
    for ax, (site, pos) in zip(axes, d[["site", "pos"]].drop_duplicates().itertuples(index=False)):
        draw_rows(ax, d[d.site == site], labels=False)
        head = "synonymous site" if site == "synonymous" else site    # contig positions: legend
        # left-aligned beside the panel letter (a centred heading over the narrow axes would push D's letter above
        # C's): starts at 40 % of the axis width
        ax.annotate(head, (0.4, 1.0), xycoords="axes fraction", xytext=(0, 2), textcoords="offset points",
                    ha="left", va="bottom")
    axes[1].set_xlabel("Reads with the TSOL16B-type base (%)")


def draw_e(ax, e: pd.DataFrame):
    species = list(dict.fromkeys(e.species))
    types = [lab for *_x, lab in E_TYPES]
    xs, ticks, ticklabels = {}, [], []
    x0 = 0
    for sp in species:
        for t in types:
            xs[(sp, t)] = x0
            ticks.append(x0)
            ticklabels.append("18K\nunit" if t == "18K unit" else t.split()[-1] if t.startswith(("45W", "Tso31")) else t)
            x0 += 1
        x0 += 0.8
    for (sp, t), x in xs.items():
        sub = e[(e.species == sp) & (e.type == t)]
        if sub.empty:
            continue
        nl = sub.null_lo.dropna()
        if len(nl):
            fs.range_bar(ax, x, nl.min(), sub.null_hi.max(), width=0.55, colour=fs.N100)
        for r in sub.itertuples():
            if pd.isna(r.value):
                continue
            ax.plot([x + (r.run_index - 0.5) * 0.22 if sub.run_index.nunique() > 1 else x], [r.value], zorder=3,
                    **dict(marker="o" if r.run_index == 0 else "s", markersize=fs.MS_OPEN, markerfacecolor=fs.WHITE,
                           markeredgecolor=fs.INK, markeredgewidth=0.75, linestyle="none"))
        n = sub.n_assembled_loci.dropna()
        if len(n):
            tr = blended_transform_factory(ax.transData, ax.transAxes)
            ax.text(x, -0.36, fs.num(int(n.iloc[0])), transform=tr, ha="center", va="top", color=fs.N700)
    fs.ref_line(ax, 1.0, None)
    ax.set_yscale("log")
    ax.set_ylim(0.5, 40)
    fs.text.plain_log_axis(ax.yaxis, ticks=[0.5, 1, 2, 5, 10, 20])
    ax.set_xticks(ticks)
    ax.set_xticklabels(ticklabels, linespacing=1.0)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, x0 - 1.2)
    ax.set_ylabel("Copies per haploid genome\n(gene-equivalents)")
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for sp in species:
        xx = [xs[(sp, t)] for t in types]
        plat = e[e.species == sp].platform.iloc[0]
        flag = " (GA II libraries)" if "Genome Analyzer II" in str(plat) else ""
        ax.text(np.mean(xx), 1.02, fs.species(sp) + flag, transform=tr, ha="center", va="bottom")
    ax.text(-0.6, -0.36, "assembled loci", transform=tr, ha="right", va="top", color=fs.N700)
    for sp in species:                     # type name once under its two units (d1, d2)
        for typ in ("45W", "Tso31"):
            xx = [xs[(sp, t)] for t in types if t.startswith(typ + " ")]
            ax.text(np.mean(xx), -0.2, typ, transform=tr, ha="center", va="top")


# ------------------------------------------------------------------------------------------------ main
def main():
    figio.require_report("reads_locus")   # reads results/read_based/ (CONTRIBUTING 6.6)
    fs.use()
    a = data_a()
    joint = data_joint()
    cd = data_cd()
    b, rejoined = data_b()
    vd, vreason = verdict()
    test_e = os.environ.get("FIG4_TEST_E", "") == "1"
    if test_e and not figio.draft_mode():
        raise RuntimeError("FIG4_TEST_E=1 is a test switch for FIG_DRAFT=1 only")
    e = None
    if vd == "passed" or test_e:
        e = data_e()
        if e.empty:
            raise ValueError("cross-species copy-number table has no usable rows")
        if vd != "passed":
            figio.mark_draft(f"Fig 4E drawn for a code test (FIG4_TEST_E=1); positive-control verdict {vd}: {vreason}")
        figio.note(f"Fig 4E branch: drawn (verdict {vd})")
    else:
        figio.note(f"Fig 4E branch: omitted (FIGURE_PLAN 8.1; T. multiceps positive-control verdict {vd}: {vreason})")
        print(f"Fig 4E omitted: positive-control verdict {vd} ({vreason})", file=sys.stderr)
    out = figio.outdir()
    msgs = [check_table2(a), check_tableS13(cd)]
    for m in msgs:
        figio.note(m)
        print(m, file=sys.stderr)

    height = 180 if e is None else 210
    fig, _ = fs.figure(fs.W2, height, rows=0)
    if e is None:
        top, mid = fs.subfigures(fig, 2, 1, height_ratios=[1.0, 1.0])
    else:
        top, mid, bot = fs.subfigures(fig, 3, 1, height_ratios=[1.0, 1.0, 0.62])
    sfa, sfb = fs.subfigures(top, 1, 2, width_ratios=[1.9, 1])
    ax_a = sfa.subplots()
    ax_b = sfb.subplots()
    draw_a(ax_a, a, joint)
    fs.legend(sfb, draw_b(ax_b, b, rejoined), where="lower center", ncol=1)
    fs.legend(fig, key_a(joint, e is not None), where="lower center", ncol=3)
    axs = mid.subplots(1, 4, width_ratios=[1.15, 1, 1, 1], sharey=True)
    draw_c(axs[0], cd)
    draw_d(axs[1:], cd)
    targets = [ax_a, ax_b, axs[0], axs[1]]
    if e is not None:
        ax_e = bot.subplots()
        draw_e(ax_e, e)
        targets.append(ax_e)
    fs.panel_letters(targets)
    parts = [a, b] + ([joint] if joint is not None else []) + [cd] + ([e] if e is not None else [])
    plotted = pd.concat(parts, ignore_index=True)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="GENOTYPE",
            strict=os.environ.get("FIG_DEV_SOFT") != "1")   # FIG_DEV_SOFT: coder iterations only
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
