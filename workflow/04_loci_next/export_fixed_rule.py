#!/usr/bin/env python3
"""Round 2: tidy exports of one assembly re-derived under the fixed locus rule (called by rederive_fixed_rule.sh).

Reads the working outputs in data/loci_next/<ds>/ and writes results/loci_next/<ds>/:
  <ds>.loci_final.tsv              one row per locus: every validate_loci column (old family-vote columns renamed
                                   library_vote_*, old adhesome_set dropped), the family columns of locus_family.py,
                                   domain_confirmed_set, the TE/repeat-filter evidence + verdict, locus_rule_id
  <ds>.domain_confirmed_loci.tsv   loci with a family confirmed on the locus (key columns)
  <ds>.novel_loci.tsv              domain-confirmed loci without a gene model (annotated assemblies only), with
                                   hc, domain_confirmed_set and the TE-filter verdict (before/after the filter)
  <ds>.class_counts.tsv            metric / value / definition
  <ds>.family_counts.tsv           domain-confirmed loci by family_locus (all / clean / hc = domain_confirmed_set)
  <ds>.sensitivity_rules.tsv       fixed rule vs E-value anchors and support rules v0 / v2
  <ds>.saturation.tsv              the production search statistics (data/search/<ds>_{c50,self}/*.saturation.tsv)
  <ds>.positive_controls.tsv       TSOL18 / TSOL16 / TSOL45 / Tso31: gene models (WBPS), module-10 loci, self-set targets
and upserts its row of results/loci_next/assembly_summary.tsv and its rows of results/loci_next/r2_key_numbers.tsv.
Loci are not genes: nothing here is a gene count.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE / "validation"))
sys.path.insert(0, str(HERE))
import bench_lib as B  # noqa: E402
import key_numbers as KN  # noqa: E402
import locus_family as LF  # noqa: E402

NA_ANN = "not_applicable_no_annotation"
TE_RENAME = {"topk_n": "te_topk_n", "domain_present": "te_filter_domain_present",
             "domain_checked": "te_filter_domain_checked", "filter_reasons": "te_filter_reasons"}
TE_COLS = ["te_strong_locus", "te_weak_locus", "te_strong_flank", "te_weak_flank", "te_target_frac", "te_targets_n",
           "topk_n", "copy_number_50", "copy_number_80", "domain_present", "domain_checked", "orf_intact_over_domain",
           "rnaseq_support", "te_class", "novel_locus_filter", "filter_reasons"]
KEY_COLS = ["locus_id", "contig", "start", "end", "strand", "length_nt", "segments", "region", "annotation_status",
            "gene_ids", "antisense_genes", "family_locus", "family_locus_basis", "families_on_locus", "domain_confirmed",
            "fn3_unit_class", "n_oaf_units", "n_oncA_like_units", "best_oaf_unit_bits", "best_oaf_unit_margin",
            "best_oncA_like_unit_bits", "best_oncA_like_unit_margin", "non_adhesion_config_families_on_locus",
            "pfam_architecture", "clean", "low_complexity", "mito_contig", "self_only", "repeat_like",
            "frame_shift_or_stop", "partial_at_contig_edge", "high_confidence", "hc_fail_reasons", "domain_confirmed_set",
            "best_chain_bits", "best_chain_evalue_std", "best_tcov", "n_nonself_targets", "n_nonself_clusters",
            "best_target", "best_target_description", "library_vote_family", "library_vote_frac", "library_vote_agrees",
            "te_domain", "te_class", "copy_number_50", "orf_intact_over_domain", "novel_locus_filter", "te_filter_reasons",
            "locus_rule_id"]
CONTROL_ACC = {"TSOL18": ["O96346"], "TSOL16": ["Q867R3", "Q868Z6"],
               "TSOL45 family": ["Q9BH49", "Q9BKD5", "Q9BKD7", "Q9BKD8", "Q9BKD9", "Q9BKE0", "Q8MUF7", "Q8MUF8"],
               "Tso31": ["Q08EV5", "Q08EV6", "Q08EV7", "Q08EV8"]}
MOD10_TYPE = {"18K": "TSOL18", "16K": "TSOL16", "45W_d1": "TSOL45 family", "45W_d2": "TSOL45 family",
              "Tso31_d2": "Tso31"}


def as_bool(s):
    return s.astype(str).str.lower().isin(["true", "1"])


def registry(path, ds) -> dict:
    R = pd.read_csv(path, sep="\t", dtype=str)
    r = R[R.dataset == ds]
    if len(r) != 1:
        raise SystemExit(f"{ds} not in {path}")
    return r.iloc[0].to_dict()


def genome_stats(path) -> tuple[int, int]:
    n = bp = 0
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        for ln in fh:
            if ln.startswith(">"):
                n += 1
            else:
                bp += len(ln.strip())
    return bp, n


def timing(paths) -> tuple[float, int]:
    """wall time = sum of the latest successful run of every step of the FIRST table (the wrapper's own steps; its
    `rerun` step already contains every rerun_dataset.sh step), peak RSS = max over all tables."""
    rows = []
    for p in paths:
        if Path(p).exists():
            t = pd.read_csv(p, sep="\t")
            t = t[(t.status == "ok") & ~t.step.str.startswith("TOTAL")]
            t["src"] = str(p)
            rows.append(t)
    if not rows:
        return np.nan, 0
    t = pd.concat(rows).drop_duplicates(["src", "step"], keep="last")
    w = t[t.src == str(paths[0])]
    return float(pd.to_numeric(w.wall_s, errors="coerce").sum()), int(pd.to_numeric(t.max_rss_kb, errors="coerce").max())


def cnt(m) -> int:
    return int(np.asarray(m, dtype=bool).sum())


# ------------------------------------------------------------------------------------------------ positive controls
def controls(ds, F, chains_path, family_loci, gene_controls):
    rows = []
    Fx = F.set_index("locus_id")

    def desc(lids):
        lids = [l for l in lids if l in Fx.index]
        g = lambda c: ",".join(str(Fx.loc[l, c]) for l in lids)  # noqa: E731
        return dict(found=bool(lids), loci=",".join(lids), family_locus=g("family_locus"),
                    family_locus_basis=g("family_locus_basis"), fn3_unit_class=g("fn3_unit_class"),
                    high_confidence=g("high_confidence"), clean=g("clean"), annotation_status=g("annotation_status"),
                    library_vote_family=g("library_vote_family"))
    # (1) WBPS gene models (validate_loci controls)
    if gene_controls is not None and Path(gene_controls).exists():
        C = pd.read_csv(gene_controls, sep="\t")
        for r in C.itertuples(index=False):
            lids = [x for x in str(r.loci).split(",") if x and x != "nan"]
            rows.append(dict(dataset=ds, control=r.control, method="gene_model", reference=r.gene,
                             reference_coords=getattr(r, "gene_coords", ""), **desc(lids)))
    # (2) module-10 curated loci of this assembly with a named-type call
    T = pd.read_csv(family_loci, sep="\t", low_memory=False)
    T = T[(T.assembly_tag == ds) & T.named_type_call_r1.isin(MOD10_TYPE)]
    if len(T):
        L = F[["locus_id", "contig", "strand", "start", "end", "segments"]].copy()
        L["segs"] = [B.merge(B.parse_segs(s)) or [(int(a), int(b))] for s, a, b in zip(L.segments, L.start, L.end)]
        byc = {c: d for c, d in L.groupby("contig")}
        for r in T.itertuples(index=False):
            ex = B.merge(B.parse_segs(r.exons)) or [(int(r.start), int(r.end))]
            d = byc.get(r.contig)
            lids = []
            if d is not None:
                for l in d.itertuples(index=False):
                    if l.strand == r.strand and l.start <= r.end and l.end >= r.start and B.overlap_bp(l.segs, ex) > 0:
                        lids.append(l.locus_id)
            rows.append(dict(dataset=ds, control=MOD10_TYPE[r.named_type_call_r1], method="module10_locus",
                             reference=f"{r.locus}({r.named_type_call_r1};{r.completeness})",
                             reference_coords=f"{r.contig}:{r.start}-{r.end}({r.strand})", **desc(sorted(lids))))
    else:
        for c in CONTROL_ACC:
            rows.append(dict(dataset=ds, control=c, method="module10_locus", reference="not_available",
                             reference_coords="", found=np.nan))
    # (3) best locus by chained bits to the control's self-set entries
    ch = pd.read_csv(chains_path, sep="\t", usecols=["locus_id", "target", "sum_bits", "chain_tcov", "pident_w",
                                                     "bridging", "contig", "gstart", "gend", "strand"], low_memory=False)
    ch = ch[ch.locus_id.notna() & ~ch.bridging.astype(str).str.lower().eq("true")]
    for c, accs in CONTROL_ACC.items():
        x = ch[ch.target.isin(accs)].sort_values("sum_bits", ascending=False)
        if len(x):
            b = x.iloc[0]
            rows.append(dict(dataset=ds, control=c, method="best_self_target", reference=b.target,
                             reference_coords=f"chain {b.contig}:{b.gstart}-{b.gend}({b.strand}) bits={b.sum_bits:.1f} "
                                              f"tcov={b.chain_tcov:.2f} pid={b.pident_w:.1f}",
                             n_loci_with_chain=int(x.locus_id.nunique()), **desc([b.locus_id])))
        else:
            rows.append(dict(dataset=ds, control=c, method="best_self_target", reference=";".join(accs),
                             reference_coords="no chain", found=False, n_loci_with_chain=0))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--registry", default=str(HERE / "assemblies_r2.tsv"))
    ap.add_argument("--workdir", required=True, help="data/loci_next/<ds>")
    ap.add_argument("--resdir", required=True, help="results/loci_next/<ds>")
    ap.add_argument("--summary", default=str(REPO / "results/loci_next/assembly_summary.tsv"))
    ap.add_argument("--key-numbers", default=str(KN.DEFAULT))
    ap.add_argument("--family-loci", default=str(REPO / "results/antigen_family/family_loci.tsv"))
    ap.add_argument("--rule-id", default=LF.LOCUS_RULE_ID)
    a = ap.parse_args(argv)
    ds = a.dataset
    reg = registry(a.registry, ds)
    s = reg["short"]
    W, R = Path(a.workdir).resolve(), Path(a.resdir).resolve()
    R.mkdir(parents=True, exist_ok=True)
    annotated = reg["gff"] != "none"
    bits = W / "rerun/loci_bits"
    pre = pd.read_csv(W / f"family_bits/{ds}.loci_final_pre_te.tsv", sep="\t", low_memory=False)
    fj = json.loads((W / f"family_bits/{ds}.locus_family.json").read_text())
    te = pd.read_csv(W / f"te_filter/{ds}.te_filter_loci.tsv", sep="\t", low_memory=False)
    te = te[["locus_id"] + [c for c in TE_COLS if c in te.columns]].rename(columns=TE_RENAME)
    F = pre.merge(te, on="locus_id", how="left", validate="one_to_one")
    if F.novel_locus_filter.isna().any():
        raise SystemExit("TE filter verdict missing for some loci")
    for c in ("high_confidence", "domain_confirmed", "domain_confirmed_set", "clean", "low_complexity", "mito_contig",
              "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"):
        F[c] = as_bool(F[c])
    bad = LF.forbidden_columns(F.columns)
    assert not bad, bad
    assert (F.locus_rule_id == a.rule_id).all()
    final_path = R / f"{ds}.loci_final.tsv"  # (R, W absolute: relative_to(REPO) below)
    F.to_csv(final_path, sep="\t", index=False)
    kc = [c for c in KEY_COLS if c in F.columns]
    dc = F[F.domain_confirmed]
    dc[kc].to_csv(R / f"{ds}.domain_confirmed_loci.tsv", sep="\t", index=False)
    novel = F.annotation_status.eq("novel") if annotated else pd.Series(False, index=F.index)
    tep = F.novel_locus_filter.eq("pass")
    nv = F[novel & F.domain_confirmed]
    ncols = kc + [c for c in ["te_strong_locus", "te_strong_flank", "te_target_frac", "te_targets_n", "copy_number_80",
                              "te_filter_domain_checked", "rnaseq_support", "best_nonself_target", "taxon_group_best",
                              "n_nonself_taxon_groups_platy_merged", "n_nonself_nonplaty_targets"] if c in F.columns and c not in kc]
    nv.sort_values(["domain_confirmed_set", "best_chain_bits"], ascending=False)[ncols].to_csv(
        R / f"{ds}.novel_loci.tsv", sep="\t", index=False)

    # ---- class counts ----
    hc, cl = F.high_confidence, F.clean
    st = F.annotation_status
    C = []

    def add(m, v, d):
        C.append(dict(metric=m, value=v, definition=d))
    add("loci", len(F), "loci under the fixed rule (bit-score anchors >= 63, members >= 43, support rule v1)")
    add("loci_clean", cnt(cl), "not low_complexity / mito_contig / self_only / repeat_like")
    for f in ("low_complexity", "mito_contig", "self_only", "repeat_like", "frame_shift_or_stop", "partial_at_contig_edge"):
        add(f"loci_flag_{f}", cnt(F[f]), f"flag {f}")
    if annotated:
        for x in ("annotated", "partially_annotated", "novel"):
            add(f"loci_{x}", cnt(st.eq(x)), f"annotate_loci status {x} (vs the assembly's gene models)")
            add(f"loci_clean_{x}", cnt(cl & st.eq(x)), f"clean and {x}")
    else:
        add("loci_annotation_status", NA_ANN, "no gene models for this assembly")
    for v in ("v0", "v1", "v2"):
        add(f"loci_high_confidence_{v}", cnt(as_bool(F[f"high_confidence_{v}"])), f"validate_loci hc_versions, support rule {v}")
    add("loci_high_confidence", cnt(hc), "high_confidence (fixed rule v1)")
    add("loci_domain_confirmed", cnt(F.domain_confirmed), "a family confirmed on the locus protein (Pfam GA or module-10 unit rule)")
    add("loci_domain_confirmed_clean", cnt(F.domain_confirmed & cl), "domain_confirmed and clean")
    add("loci_domain_confirmed_set", cnt(F.domain_confirmed_set), "high_confidence AND domain_confirmed")
    for b, n in F.family_locus_basis.value_counts().items():
        add(f"loci_basis_{b}", int(n), f"family_locus_basis == {b}")
    for b, n in F.fn3_unit_class.value_counts().items():
        add(f"loci_fn3_unit_class_{b}", int(n), f"module-10 protein class of the locus protein == {b}")
    add("loci_te_filter_pass", cnt(tep), "te_repeat_filter.py novel_locus_filter == pass (rule R1-30, max copies 3)")
    add("loci_te_class_not_none", cnt(F.te_class.ne("none")), "TE domain on locus/flank/targets or > 3 genomic copies")
    agree = F.library_vote_agrees.astype(str)
    add("loci_domain_confirmed_vote_agrees", cnt(agree.str.lower().eq("true")), "domain-confirmed loci whose old library vote label equals family_locus")
    add("loci_domain_confirmed_vote_disagrees", cnt(agree.str.lower().eq("false")), "domain-confirmed loci whose old library vote label differs from family_locus")
    sens = fj["hc_excuse_sensitivity"]
    add("hc_excuse_domain_confirmed_changed", sens["n_changed"], "REPORT ONLY: loci whose high_confidence would change if the "
        "low-complexity excuse used domain_confirmed instead of the vote-family confirmation (not adopted)")
    add("hc_excuse_domain_confirmed_gain", sens["n_gain"], "of which would gain hc")
    add("hc_excuse_domain_confirmed_loss", sens["n_loss"], "of which would lose hc")
    pd.DataFrame(C).to_csv(R / f"{ds}.class_counts.tsv", sep="\t", index=False)

    # ---- family counts ----
    rows = []
    cfg = LF.load_config()
    fams = LF.order(set(F.family_locus) - {LF.UNCONFIRMED}, cfg)
    onl = F.families_on_locus.fillna("").str.split(";")
    for f in fams:
        m = F.family_locus.eq(f)
        on = onl.map(lambda l: f in l)
        rows.append(dict(family_locus=f, precedence=cfg["precedence"].get(f), basis=";".join(sorted(set(F.family_locus_basis[m]))),
                         n_loci=cnt(m), n_clean=cnt(m & cl), n_hc=cnt(m & hc), n_domain_confirmed_set=cnt(m & F.domain_confirmed_set),
                         n_novel=cnt(m & novel) if annotated else NA_ANN,
                         n_domain_confirmed_set_novel=cnt(m & F.domain_confirmed_set & novel) if annotated else NA_ANN,
                         n_domain_confirmed_set_novel_te_pass=cnt(m & F.domain_confirmed_set & novel & tep) if annotated else NA_ANN,
                         n_loci_with_family_on_locus=cnt(on), n_hc_with_family_on_locus=cnt(on & hc)))
    m = ~F.domain_confirmed
    rows.append(dict(family_locus=LF.UNCONFIRMED, precedence="", basis="none", n_loci=cnt(m), n_clean=cnt(m & cl),
                     n_hc=cnt(m & hc), n_domain_confirmed_set=0, n_novel=cnt(m & novel) if annotated else NA_ANN,
                     n_domain_confirmed_set_novel=0 if annotated else NA_ANN,
                     n_domain_confirmed_set_novel_te_pass=0 if annotated else NA_ANN,
                     n_loci_with_family_on_locus="", n_hc_with_family_on_locus=""))
    FC = pd.DataFrame(rows)
    FC.insert(0, "dataset", ds)
    FC.to_csv(R / f"{ds}.family_counts.tsv", sep="\t", index=False)
    dcs_by_fam = ";".join(f"{r.family_locus}:{r.n_domain_confirmed_set}" for r in FC.itertuples()
                          if r.family_locus != LF.UNCONFIRMED and r.n_domain_confirmed_set > 0)

    # ---- sensitivity rows ----
    srows = []

    def srow(rule, anchor, sup, ecol, T, hcol, is_fixed):
        hcv = as_bool(T[hcol])
        dcf = as_bool(T.domain_confirmed)
        nov = T.annotation_status.eq("novel") if annotated else pd.Series(False, index=T.index)
        srows.append(dict(dataset=ds, rule=rule, anchor_mode=anchor, support_rule=sup, hc_evalue_column=ecol,
                          is_fixed_rule=is_fixed, loci=len(T), clean=cnt(as_bool(T.clean)), high_confidence=cnt(hcv),
                          domain_confirmed=cnt(dcf), domain_confirmed_set=cnt(hcv & dcf),
                          novel=cnt(nov) if annotated else NA_ANN, novel_hc=cnt(nov & hcv) if annotated else NA_ANN,
                          novel_domain_confirmed_set=cnt(nov & hcv & dcf) if annotated else NA_ANN))
    ecb = "best_chain_evalue_std"
    srow("fixed: bits63/43 + v1", "bits", "v1", ecb, F, "high_confidence_v1", True)
    srow("bits63/43 + v0", "bits", "v0", ecb, F, "high_confidence_v0", False)
    srow("bits63/43 + v2", "bits", "v2", ecb, F, "high_confidence_v2", False)
    ef = W / f"family_evalue/{ds}.loci_final_pre_te.tsv"
    if ef.exists():
        E = pd.read_csv(ef, sep="\t", low_memory=False)
        if not annotated:
            E["annotation_status"] = NA_ANN
        srow("production: E-value anchors (per-ORF E<=1e-10) + v0", "evalue", "v0", "best_chain_evalue", E, "high_confidence_v0", False)
        # no "E-value anchors + v1" row: rerun_dataset.sh calls the E-value loci without --support-clusters, so
        # n_nonself_clusters is empty there and v1 would deny every novel locus (not a meaningful sensitivity row)
        srow("E-value anchors + v2", "evalue", "v2", "best_chain_evalue", E, "high_confidence_v2", False)
    SR = pd.DataFrame(srows)
    SR.to_csv(R / f"{ds}.sensitivity_rules.tsv", sep="\t", index=False)

    # ---- saturation ----
    sat_rows = []
    sat = {}
    for lib in ("c50", "self"):
        p = REPO / f"data/search/{ds}_{lib}/{ds}_{lib}.saturation.tsv"
        if p.exists():
            t = pd.read_csv(p, sep="\t", dtype=str)
            for m, v in zip(t.metric, t.value):
                sat_rows.append(dict(dataset=ds, search=f"{ds}_{lib}", metric=m, value=v, source_file=str(p.relative_to(REPO))))
                sat[(lib, m)] = v
    pd.DataFrame(sat_rows).to_csv(R / f"{ds}.saturation.tsv", sep="\t", index=False)

    # ---- positive controls ----
    gc = W / f"rerun/loci_bits/validation/{ds}_controls.tsv"
    PC = controls(ds, F, bits / f"{ds}.chains.tsv", a.family_loci, gc if reg["controls"] != "none" else None)
    PC.to_csv(R / f"{ds}.positive_controls.tsv", sep="\t", index=False)
    ctl_found = PC.groupby("control").found.apply(lambda x: bool(x.fillna(False).astype(bool).any()))

    # ---- assembly summary row ----
    qc = pd.read_csv(bits / f"{ds}.qc.tsv", sep="\t")
    q = dict(zip(qc.metric, qc.value))
    gbp, gn = genome_stats(REPO / reg["genome"])
    wall, rss = timing([W / "logs/timing.tsv", W / "rerun/logs/rerun_timing.tsv"])
    tot = lambda k: int(float(q.get(f"main.{k}", 0))) + int(float(q.get(f"self.{k}", 0)))  # noqa: E731
    row = dict(dataset=ds, accession=reg["accession"], assembly=reg["assembly_label"], genome_size_bp=gbp, n_contigs=gn,
               orfs_searched=sat.get(("c50", "n_orfs_searched")), orfs_with_hit=sat.get(("c50", "n_orfs_with_hit")),
               hsps_main=int(float(q["main.hsps_total"])), hsps_self=int(float(q.get("self.hsps_total", 0))),
               anchor_hsps=tot("hsps_anchor"), member_hsps=tot("hsps_member"), chains=int(float(q["chains_total"])),
               loci=len(F), loci_clean=cnt(cl), loci_hc_v1=cnt(hc), domain_confirmed_loci=cnt(F.domain_confirmed),
               domain_confirmed_set=cnt(F.domain_confirmed_set), domain_confirmed_set_by_family=dcs_by_fam,
               novel_loci=cnt(novel) if annotated else NA_ANN, novel_loci_hc=cnt(novel & hc) if annotated else NA_ANN,
               novel_loci_domain_confirmed_set=cnt(novel & F.domain_confirmed_set) if annotated else NA_ANN,
               novel_loci_te_pass=cnt(novel & tep) if annotated else NA_ANN,
               novel_loci_hc_te_pass=cnt(novel & hc & tep) if annotated else NA_ANN,
               novel_loci_domain_confirmed_set_te_pass=cnt(novel & F.domain_confirmed_set & tep) if annotated else NA_ANN,
               orfs_saturated=sat.get(("c50", "pass1_n_orfs_saturated")), orfs_researched=sat.get(("c50", "pass2_n_orfs_researched")),
               max_hits_among_not_researched=sat.get(("c50", "max_hits_among_not_researched")),
               deepest_accepted_rank_among_not_researched=sat.get(("c50", "deepest_accepted_rank_among_not_researched")),
               positive_controls_found=";".join(f"{k}:{'yes' if v else 'no'}" for k, v in ctl_found.items()),
               wall_time_s=round(wall) if wall == wall else "NA", peak_rss_kb=rss, locus_rule_id=a.rule_id,
               rule_json=str((W / "RULE.json").relative_to(REPO)), date=datetime.now().isoformat(timespec="seconds"))
    sp = Path(a.summary).resolve()
    S = pd.read_csv(sp, sep="\t", dtype=str) if sp.exists() and sp.stat().st_size else pd.DataFrame()
    if len(S):
        S = S[S.dataset != ds]
    S = pd.concat([S, pd.DataFrame([{k: str(v) for k, v in row.items()}])], ignore_index=True)
    order = {d: i for i, d in enumerate(pd.read_csv(a.registry, sep="\t").dataset)}
    S = S.sort_values("dataset", key=lambda x: x.map(order).fillna(99))
    S.to_csv(sp, sep="\t", index=False)

    # ---- key numbers ----
    src = str(final_path.relative_to(REPO))
    srs = str((R / f"{ds}.sensitivity_rules.tsv").relative_to(REPO))
    asum = str(sp.relative_to(REPO))
    K = []

    def k(name, value, d, source=src):
        K.append(dict(name=f"{s}_{name}", value=value, definition=f"{reg['assembly_label']}: {d}", source_file=source))
    k("genome_size_bp", gbp, "assembly size (bp, FCS-cleaned FASTA searched)", asum)
    k("n_contigs", gn, "contigs in the searched FASTA", asum)
    k("loci_fixed_rule", len(F), "loci under the fixed rule bits63/43 + support v1 (loci, not genes)")
    k("loci_clean", cnt(cl), "clean loci (no low_complexity/mito/self_only/repeat_like flag)")
    k("loci_hc_v1", cnt(hc), "high-confidence loci (validate_loci hc_versions, rule v1)")
    k("domain_confirmed_loci", cnt(F.domain_confirmed), "loci with a family confirmed on the locus protein (Pfam GA route or module-10 OAF/oncA-like unit)")
    k("domain_confirmed_loci_clean", cnt(F.domain_confirmed & cl), "clean domain-confirmed loci")
    k("domain_confirmed_set", cnt(F.domain_confirmed_set), "domain_confirmed_set = high_confidence AND domain_confirmed")
    for r in FC.itertuples():
        if r.family_locus != LF.UNCONFIRMED and r.n_domain_confirmed_set > 0:
            k(f"domain_confirmed_set_{r.family_locus}", r.n_domain_confirmed_set, f"domain_confirmed_set loci with family_locus {r.family_locus}",
              str((R / f"{ds}.family_counts.tsv").relative_to(REPO)))
    if annotated:
        k("novel_loci", cnt(novel), "loci without a same-strand gene model (annotate_loci novel)")
        k("novel_loci_hc", cnt(novel & hc), "novel high-confidence loci")
        k("novel_domain_confirmed_set", cnt(novel & F.domain_confirmed_set), "novel loci in the domain_confirmed_set")
        k("novel_domain_confirmed_set_te_pass", cnt(novel & F.domain_confirmed_set & tep),
          "novel domain_confirmed_set loci passing the TE/repeat filter (R1-30)")
        k("novel_hc_te_pass", cnt(novel & hc & tep), "novel high-confidence loci passing the TE/repeat filter")
    k("hc_excuse_domain_confirmed_changed", sens["n_changed"], "REPORT ONLY (not adopted): loci whose high_confidence would change "
      "if the LC excuse used domain_confirmed instead of the vote-family confirmation", str((W / f"family_bits/{ds}.locus_family.json").relative_to(REPO)))
    for r in SR.itertuples():
        tag = {"fixed: bits63/43 + v1": "bits_v1", "bits63/43 + v0": "bits_v0", "bits63/43 + v2": "bits_v2",
               "production: E-value anchors (per-ORF E<=1e-10) + v0": "evalue_v0", "E-value anchors + v2": "evalue_v2"}[r.rule]
        if tag.startswith("evalue") and tag.endswith("v0"):
            k("loci_evalue_anchors", r.loci, "SENSITIVITY: loci with the production E-value anchor rule", srs)
        k(f"hc_{tag}", r.high_confidence, f"SENSITIVITY: high-confidence loci, {r.rule}", srs)
        k(f"domain_confirmed_set_{tag}", r.domain_confirmed_set, f"SENSITIVITY: domain_confirmed_set, {r.rule}", srs)
    k("positive_controls_found", int(ctl_found.sum()), "of 4 positive controls (TSOL18, TSOL16, TSOL45 family, Tso31) with >= 1 locus "
      "by any placement method", str((R / f"{ds}.positive_controls.tsv").relative_to(REPO)))
    k("wall_time_s", row["wall_time_s"], "wall time of the re-derivation (sum of steps, one thread)", asum)
    KN.upsert_many(K, a.key_numbers)
    print(json.dumps({kk: v for kk, v in row.items()}, indent=1, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
