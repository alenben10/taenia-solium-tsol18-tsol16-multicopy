#!/usr/bin/env python3
"""Round-2 negative control (reviewer point S3-08): false loci of the FIXED locus rule on control genomes.

  # proof that a control "view" ran the fixed-rule code (called by negctrl_fixed_rule.sh)
  negctrl_r2_summary.py rule-identity --view <view_root> --dataset negctrl_rev --out <tsv>
  # tables + README from one or more controls (each locus called by negctrl_fixed_rule.sh)
  negctrl_r2_summary.py summarize --control reversed=<view_root>:negctrl_rev --control dinuc_shuffled=<view_root>:negctrl_dsh \
      --outdir results/loci_next/negctrl [--params-identity <tsv> ...] [--key-numbers results/loci_next/r2_key_numbers.tsv|none] \
      [--forward-contigs data/search_validation/negctrl/genome/contigs.tsv] [--smoke "<why>"]

Every locus called on a control genome is false (reversed, NOT complemented, protein-coding DNA: no real protein
survives in any frame; dinucleotide-shuffled DNA: no codon structure). Classes (cumulative filters of loci_final):
  all                         every locus of the fixed rule
  clean                       not low_complexity / mito_contig / self_only / repeat_like
  high_confidence             validate_loci hc rule v1, every control locus treated as lacking a gene model
  domain_confirmed            a family confirmed on the locus protein (Pfam GA route or module-10 unit rule)
  domain_confirmed_set        high_confidence AND domain_confirmed
  domain_confirmed_set_te_pass  domain_confirmed_set AND te_repeat_filter novel_locus_filter == pass
Rates: n false loci / Mb searched; exact (Garwood) Poisson limits: two-sided 95 % [chi2(0.025; 2n)/2, chi2(0.975;
2n+2)/2] and the one-sided 95 % upper bound chi2(0.95; 2n+2)/2 (n = 0 -> 2.996). Per-genome numbers = rate x genome
size (WBPS19 and each assembly of results/loci_next/assembly_summary.tsv). The bound quoted in the paper is the
ONE-SIDED 95 % upper bound. `combined` pools the controls (sum of n over sum of Mb); the two controls are drawn
from the same 906 contigs, so `combined` is a pooled rate of two sequence randomisations, not of 20 Mb of
independent genome. Observed counts of the same classes among loci WITHOUT a gene model (annotation_status novel)
in the annotated assemblies are given for scale.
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
from scipy.stats import chi2

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

CLASSES = [  # name, definition, mask function
    ("all", "every locus of the fixed rule", lambda F: pd.Series(True, index=F.index)),
    ("clean", "not low_complexity / mito_contig / self_only / repeat_like", lambda F: F.clean),
    ("high_confidence", "validate_loci hc rule v1 (no gene model: every locus judged as novel)", lambda F: F.high_confidence),
    ("domain_confirmed", "family confirmed on the locus protein (Pfam GA or module-10 unit rule), any hc status",
     lambda F: F.domain_confirmed),
    ("domain_confirmed_set", "high_confidence AND domain_confirmed", lambda F: F.domain_confirmed_set),
    ("domain_confirmed_set_te_pass", "domain_confirmed_set AND TE/repeat filter verdict pass",
     lambda F: F.domain_confirmed_set & F.novel_locus_filter.astype(str).eq("pass")),
]
BOOL_COLS = ["clean", "high_confidence", "domain_confirmed", "domain_confirmed_set", "low_complexity", "mito_contig",
             "self_only", "repeat_like"]
EVIDENCE = ["locus_id", "contig", "start", "end", "strand", "length_nt", "segments", "n_supporting_targets",
            "n_nonself_targets", "n_nonself_clusters", "best_target", "best_target_description", "best_target_organism",
            "best_chain_bits", "best_chain_evalue_std", "best_chain_tcov", "best_tcov", "best_pident", "lc_fraction",
            "low_complexity", "self_only", "repeat_like", "mito_contig", "partial_at_contig_edge", "clean",
            "pfam_architecture", "te_domain", "high_confidence", "hc_fail_reasons", "family_locus", "family_locus_basis",
            "fn3_unit_class", "domain_confirmed", "domain_confirmed_set", "te_class", "copy_number_80",
            "novel_locus_filter", "te_filter_reasons", "locus_rule_id"]


# ------------------------------------------------------------------------------------------------- Poisson
def poisson_two_sided(n: int, conf: float = 0.95) -> tuple[float, float]:
    """exact (Garwood) two-sided interval for a Poisson count n"""
    a = 1 - conf
    lo = 0.0 if n == 0 else chi2.ppf(a / 2, 2 * n) / 2
    hi = chi2.ppf(1 - a / 2, 2 * n + 2) / 2
    return float(lo), float(hi)


def poisson_upper_one_sided(n: int, conf: float = 0.95) -> float:
    """exact one-sided upper bound for a Poisson count n (n = 0, 95 %: -ln 0.05 = 2.9957)"""
    return float(chi2.ppf(conf, 2 * n + 2) / 2)


def portable(s: str) -> str:
    """no machine path in written results (tests/v2/test_repo_paths.py): repository paths relative to its root."""
    return str(s).replace(str(REPO) + "/", "").replace(str(Path.home()) + "/", "~/")


def as_bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1"])


def r4(x):
    return float(f"{x:.4g}") if x == x else x


# ------------------------------------------------------------------------------------------------- rule identity
def rule_identity(view: Path, ds: str, out: Path) -> int:
    fx = json.loads((REPO / "workflow/04_loci_next/fixed_rule.json").read_text())
    rj_path = view / f"data/loci_next/{ds}/RULE.json"
    rj = json.loads(rj_path.read_text())
    ran = rj["code_sha256_as_run"]
    reg_real = (REPO / "workflow/04_loci_next/assemblies_r2.tsv").read_bytes()
    reg_view = (view / "workflow/04_loci_next/assemblies_r2.tsv").read_bytes()
    rows, bad = [], 0
    for f, want in fx["rule_file_sha256"].items():
        got = ran.get(f, "MISSING")
        if got == want:
            st = "identical"
        elif f == "workflow/04_loci_next/assemblies_r2.tsv" and reg_view.startswith(reg_real):
            st = "allowed: real registry + control rows appended (prefix byte-identical)"
        else:
            st = "DIFFERS"
            bad += 1
        rows.append(dict(dataset=ds, file=f, fixed_rule_sha256=want, view_sha256_as_run=got, status=st))
    # the wrapper and the view's copy of the driver script of this pipeline
    for f in ("workflow/04_loci_next/rederive_fixed_rule.sh", "workflow/04_loci_next/rerun_dataset.sh"):
        import hashlib
        a = hashlib.sha256((REPO / f).read_bytes()).hexdigest()
        b = hashlib.sha256((view / f).read_bytes()).hexdigest()
        st = "identical" if a == b else "DIFFERS"
        bad += st == "DIFFERS"
        rows.append(dict(dataset=ds, file=f + " (repo vs view copy)", fixed_rule_sha256=a, view_sha256_as_run=b, status=st))
    rows.append(dict(dataset=ds, file="RULE.json:locus_rule_id", fixed_rule_sha256=fx["locus_rule_id"],
                     view_sha256_as_run=rj.get("locus_rule_id"),
                     status="identical" if rj.get("locus_rule_id") == fx["locus_rule_id"] else "DIFFERS"))
    bad += rj.get("locus_rule_id") != fx["locus_rule_id"]
    T = pd.DataFrame(rows)
    out.parent.mkdir(parents=True, exist_ok=True)
    T.to_csv(out, sep="\t", index=False)
    print(f"rule identity {ds}: {len(T) - bad} of {len(T)} identical/allowed; {bad} DIFFER -> {out}")
    return 1 if bad else 0


# ------------------------------------------------------------------------------------------------- summarize
def load_control(spec: str):
    kind, rest = spec.split("=", 1)
    view, ds = rest.rsplit(":", 1)
    view = Path(view)
    F = pd.read_csv(view / f"results/loci_next/{ds}/{ds}.loci_final.tsv", sep="\t", low_memory=False)
    for c in BOOL_COLS:
        if c in F.columns:
            F[c] = as_bool(F[c])
    S = pd.read_csv(view / "results/loci_next/assembly_summary.tsv", sep="\t", dtype=str)
    row = S[S.dataset == ds].iloc[0].to_dict()
    ident = view / f"data/loci_next/{ds}/negctrl_rule_identity.tsv"
    vj = view / f"data/loci_next/{ds}/negctrl_view.json"
    return dict(kind=kind, view=view, ds=ds, F=F, summary=row, identity=ident if ident.exists() else None,
                view_json=json.loads(vj.read_text()) if vj.exists() else {})


def real_sizes() -> dict:
    S = pd.read_csv(REPO / "results/loci_next/assembly_summary.tsv", sep="\t", dtype=str)
    return {r.dataset: int(r.genome_size_bp) for r in S.itertuples()}


def observed_novel(ds: str):
    p = REPO / f"results/loci_next/{ds}/{ds}.loci_final.tsv"
    if not p.exists():
        return None
    F = pd.read_csv(p, sep="\t", low_memory=False)
    for c in BOOL_COLS:
        if c in F.columns:
            F[c] = as_bool(F[c])
    if not F.annotation_status.isin(["annotated", "partially_annotated", "novel"]).any():
        return None
    nov = F[F.annotation_status.eq("novel")]
    return {name: int(fn(nov).sum()) for name, _, fn in CLASSES}


def forward_reference(contigs_tsv: Path):
    """the SAME contigs, forward, in the production WBPS result: loci per class (fixed rule) + hit-table counts"""
    C = pd.read_csv(contigs_tsv, sep="\t")
    cset = set(C.contig)
    bp = int(C.length.sum())
    out = dict(contigs=len(cset), bp=bp)
    F = pd.read_csv(REPO / "results/loci_next/tsol_wbps/tsol_wbps.loci_final.tsv", sep="\t", low_memory=False)
    for c in BOOL_COLS:
        if c in F.columns:
            F[c] = as_bool(F[c])
    Fs = F[F.contig.isin(cset)]
    out["loci"] = {name: int(fn(Fs).sum()) for name, _, fn in CLASSES}
    out["loci_annotated_or_partial"] = int(Fs.annotation_status.isin(["annotated", "partially_annotated"]).sum())
    out["loci_novel"] = int(Fs.annotation_status.eq("novel").sum())
    fr = json.loads((REPO / "workflow/04_loci_next/fixed_rule.json").read_text())["anchor"]
    for lib, path in (("c50", REPO / "data/loci_next/tsol_wbps/rerun/input/tsol_wbps_c50.hits.tsv.gz"),
                      ("self", REPO / "data/loci_next/tsol_wbps/rerun/input/tsol_wbps_self.hits.tsv.gz")):
        if not path.exists():
            out[f"hsps_{lib}"] = out[f"anchors_{lib}"] = "not_available"
            continue
        n = a = 0
        for ch in pd.read_csv(path, sep="\t", usecols=["query", "bits", "pident", "alnlen"], chunksize=1_000_000):
            ch = ch[ch["query"].isin(cset)]
            n += len(ch)
            a += int(((ch.bits >= fr["min_bits"]) & (ch.pident >= fr["min_pident"]) & (ch.alnlen >= fr["min_alnlen_aa"])).sum())
        out[f"hsps_{lib}"], out[f"anchors_{lib}"] = n, a
    for tag, p in (("orfs_forward_round1", REPO / "data/search_validation/negctrl/kmer_fwd/orfs.index"),
                   ("orfs_reversed_round1", REPO / "data/search_validation/negctrl/kmer_rev/orfs.index")):
        out[tag] = sum(1 for _ in open(p)) if p.exists() else "not_available"
    return out


def control_counts(c) -> dict:
    s = c["summary"]
    g = lambda k: s.get(k, "NA")  # noqa: E731
    return dict(orfs_searched=g("orfs_searched"), orfs_with_hit=g("orfs_with_hit"), hsps_main=g("hsps_main"),
                hsps_self=g("hsps_self"), anchor_hsps=g("anchor_hsps"), member_hsps=g("member_hsps"),
                chains=g("chains"), loci=g("loci"), genome_size_bp=g("genome_size_bp"), n_contigs=g("n_contigs"))


def summarize(a) -> int:
    ctrls = [load_control(s) for s in a.control]
    sizes = real_sizes()
    wbps_bp = sizes.get("tsol_wbps")
    if wbps_bp is None:
        raise SystemExit("tsol_wbps missing from results/loci_next/assembly_summary.tsv")
    obs = {ds: observed_novel(ds) for ds in ("tsol_wbps", "tsol_mex")}
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    groups = [(c["kind"], [c]) for c in ctrls]
    if len(ctrls) > 1:
        groups.append(("combined", ctrls))
    rows = []
    for kind, cs in groups:
        mb = sum(int(c["summary"]["genome_size_bp"]) for c in cs) / 1e6
        for name, definition, fn in CLASSES:
            n = int(sum(int(fn(c["F"]).sum()) for c in cs))
            lo, hi = poisson_two_sided(n)
            ub = poisson_upper_one_sided(n)
            r = dict(control=kind, controls=",".join(c["ds"] for c in cs), **{"class": name}, class_definition=definition,
                     n_false_loci=n, mb_searched=round(mb, 6), rate_per_mb=r4(n / mb), rate_per_mb_lo95=r4(lo / mb),
                     rate_per_mb_hi95=r4(hi / mb), rate_per_mb_ub95_one_sided=r4(ub / mb),
                     per_genome_wbps19=r4(n / mb * wbps_bp / 1e6), per_genome_wbps19_lo95=r4(lo / mb * wbps_bp / 1e6),
                     per_genome_wbps19_hi95=r4(hi / mb * wbps_bp / 1e6),
                     ub95_one_sided_per_genome_wbps19=r4(ub / mb * wbps_bp / 1e6))
            for ds, bp in sizes.items():
                r[f"per_genome_{ds}"] = r4(n / mb * bp / 1e6)
                r[f"ub95_one_sided_per_genome_{ds}"] = r4(ub / mb * bp / 1e6)
            for ds, o in obs.items():
                r[f"observed_no_gene_model_{ds}"] = o[name] if o else "not_applicable_no_annotation"
            r["bound_used"] = "one-sided 95 % exact Poisson upper bound (ub95_one_sided_*); two-sided exact 95 % limits given as *_lo95/*_hi95"
            rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(out / "negctrl_summary.tsv", sep="\t", index=False)
    # every false locus with its evidence
    L = []
    for c in ctrls:
        F = c["F"]
        cols = [x for x in EVIDENCE if x in F.columns]
        D = F[cols].copy()
        for name, _, fn in CLASSES[1:]:
            D[f"in_class_{name}"] = fn(F).values
        D.insert(0, "control", c["kind"])
        D.insert(1, "control_dataset", c["ds"])
        L.append(D)
    LL = pd.concat(L, ignore_index=True) if L else pd.DataFrame()
    LL.to_csv(out / "negctrl_loci.tsv", sep="\t", index=False)
    # counts of the search itself, next to the same contigs forward
    cnt_rows = []
    for c in ctrls:
        for k, v in control_counts(c).items():
            cnt_rows.append(dict(sequence=c["kind"], dataset=c["ds"], metric=k, value=v,
                                 source=portable(f"{c['ds']} control search + fixed-rule loci (view {c['view']})")))
    fwd = forward_reference(Path(a.forward_contigs)) if a.forward_contigs else None
    if fwd:
        src = "production WBPS search restricted to the control's contigs (forward); loci = fixed-rule loci_final"
        for k in ("contigs", "bp", "hsps_c50", "anchors_c50", "hsps_self", "anchors_self", "loci_annotated_or_partial",
                  "loci_novel", "orfs_forward_round1", "orfs_reversed_round1"):
            cnt_rows.append(dict(sequence="forward_same_contigs", dataset="tsol_wbps", metric=k, value=fwd[k], source=src))
        for name, v in fwd["loci"].items():
            cnt_rows.append(dict(sequence="forward_same_contigs", dataset="tsol_wbps", metric=f"loci_{name}", value=v,
                                 source=src))
    pd.DataFrame(cnt_rows).to_csv(out / "negctrl_search_counts.tsv", sep="\t", index=False)
    # rule identity of every control, concatenated
    ids = [pd.read_csv(c["identity"], sep="\t") for c in ctrls if c["identity"] is not None]
    if ids:
        pd.concat(ids, ignore_index=True).to_csv(out / "negctrl_rule_identity.tsv", sep="\t", index=False)
    # key numbers
    if a.key_numbers != "none" and not a.smoke:
        import importlib.util  # by path: never put workflow/04_loci_next on sys.path (its loci_lib would shadow 04_loci's)
        spec = importlib.util.spec_from_file_location("key_numbers_r2", HERE / "key_numbers.py")
        KN = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(KN)
        K = []
        src = str((out / "negctrl_summary.tsv").resolve().relative_to(REPO))
        tag = {"high_confidence": "hc", "domain_confirmed_set": "domain_confirmed_set", "all": "all", "clean": "clean",
               "domain_confirmed": "domain_confirmed", "domain_confirmed_set_te_pass": "domain_confirmed_set_te_pass"}
        for r in rows:
            base = f"negctrl_{r['control']}_{tag[r['class']]}"
            K.append(dict(name=f"{base}_false_loci", value=r["n_false_loci"],
                          definition=f"negative control {r['control']} ({r['mb_searched']} Mb): false loci of class {r['class']} "
                                     f"({r['class_definition']})", source_file=src))
            K.append(dict(name=f"{base}_ub95_per_genome", value=r["ub95_one_sided_per_genome_wbps19"],
                          definition=f"negative control {r['control']}: one-sided 95 % exact Poisson upper bound of false "
                                     f"{r['class']} loci per WBPS19 genome ({wbps_bp} bp)", source_file=src))
        for kind in dict.fromkeys(r["control"] for r in rows):
            mb = next(r["mb_searched"] for r in rows if r["control"] == kind)
            K.append(dict(name=f"negctrl_{kind}_mb_searched", value=mb, definition=f"negative control {kind}: Mb searched",
                          source_file=src))
        KN.upsert_many(K, a.key_numbers)
    write_readme(out, ctrls, T, fwd, obs, a, wbps_bp, sizes)
    print(T[["control", "class", "n_false_loci", "mb_searched", "ub95_one_sided_per_genome_wbps19"]].to_string(index=False))
    return 0


def fmt(x):
    if isinstance(x, (int, np.integer)):
        return f"{int(x):,}"
    if isinstance(x, float):
        return f"{x:,.3g}" if abs(x) < 1000 else f"{x:,.0f}"
    return str(x)


def write_readme(out, ctrls, T, fwd, obs, a, wbps_bp, sizes):
    L = []
    title = "# Negative control of the locus layer (S3-08)" + (" -- SMOKE TEST, NOT A RESULT" if a.smoke else "")
    L.append(title + "\n")
    L.append(f"Generated by `workflow/04_loci_next/negctrl_r2_summary.py` on {datetime.now().isoformat(timespec='seconds')} "
             "from the tables in this directory; every number below is read from them (none typed by hand).\n")
    if a.smoke:
        L.append(f"**SMOKE TEST**: {a.smoke}. These numbers are NOT the production-equivalent control and must not be "
                 "quoted.\n")
    L.append("## Design\n")
    for c in ctrls:
        v = c["view_json"]
        L.append(f"* `{c['kind']}` = `{c['ds']}`: {v.get('label', '')}; {fmt(int(c['summary']['genome_size_bp']))} bp in "
                 f"{fmt(int(c['summary']['n_contigs']))} contigs; c50 search `{v.get('c50_search', '?')}`, self-set search "
                 f"`{v.get('self_search', '?')}`.")
    L.append("* Search: the production script `workflow/03_search/run_translated_search.sh` itself, GPU, THREADS=12, "
             "against the production library `data/search/targetdb/library_c50` and the self set; parameter identity "
             "with `data/search/tsol_wbps_{c50,self}` is proven field by field in `negctrl_params_identity.tsv` "
             "(`run.params` and the search script's own `logs/versions.txt`: script/tool/binary sha256, threads).")
    L.append("* Loci: the FIXED rule through the unmodified `rederive_fixed_rule.sh` (the code path of the unannotated "
             "assemblies tsol_hua / tsol_pun) run in a control view of the repository (`negctrl_fixed_rule.sh`); "
             "`negctrl_rule_identity.tsv` shows that every rule file as run equals `fixed_rule.json` (only the registry "
             "differs, by the appended control rows). Every control locus is judged as lacking a gene model.")
    L.append("* Deviation from tsol_hua/tsol_pun (documented): the module-10 classifier cannot exclude same-species "
             "(T. solium) reference units for a control tag; it uses all reference units (expected to make OAF/oncA-like "
             "unit calls easier, i.e. conservative).\n")
    L.append("## False loci and bounds\n")
    L.append("One-sided 95 % exact Poisson upper bound per genome (the bound to quote), point estimate and two-sided "
             f"exact 95 % interval, all scaled to WBPS19 ({fmt(wbps_bp)} bp). Observed = same class among loci WITHOUT "
             "a gene model in the annotated assemblies (for scale).\n")
    L.append("| control | class | false loci | Mb | per genome (point) | two-sided 95 % | one-sided 95 % upper | "
             "observed no-gene-model WBPS | observed no-gene-model Mexico |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for r in T.itertuples(index=False):
        L.append(f"| {r.control} | {r[2]} | {fmt(r.n_false_loci)} | {r.mb_searched:.3f} | "
                 f"{fmt(r.per_genome_wbps19)} | [{fmt(r.per_genome_wbps19_lo95)}, {fmt(r.per_genome_wbps19_hi95)}] | "
                 f"{fmt(r.ub95_one_sided_per_genome_wbps19)} | {r.observed_no_gene_model_tsol_wbps} | "
                 f"{r.observed_no_gene_model_tsol_mex} |")
    L.append("")
    ub_cols = [c for c in T.columns if c.startswith("ub95_one_sided_per_genome_tsol")]
    if ub_cols:
        L.append("Per-assembly one-sided upper bounds (genome size from `assembly_summary.tsv`) are in the columns "
                 + ", ".join(f"`{c}`" for c in ub_cols) + " of `negctrl_summary.tsv`.\n")
    last = "combined" if (T.control == "combined").any() else T.control.iloc[0]
    def get(cls, col):
        x = T[(T.control == last) & (T["class"] == cls)]
        return x.iloc[0][col] if len(x) else "NA"
    obs_w = obs.get("tsol_wbps")
    L.append("## Statement for the paper (template filled from the tables)\n")
    if obs_w:
        L.append(f"\"At most {obs_w['domain_confirmed_set']} domain-confirmed adhesion-domain loci lack a gene model in "
                 f"WBPS19 ({obs_w['domain_confirmed_set_te_pass']} after the TE/repeat filter); false high-confidence "
                 f"loci: upper 95 % bound {fmt(get('high_confidence', 'ub95_one_sided_per_genome_wbps19'))} per genome, "
                 f"false domain-confirmed-set loci: {fmt(get('domain_confirmed_set', 'ub95_one_sided_per_genome_wbps19'))} "
                 f"per genome ({last} control, {get('all', 'mb_searched')} Mb).\""
                 + (" -- SMOKE NUMBERS, do not quote." if a.smoke else "") + "\n")
    L.append("## What the control does and does not bound\n")
    L.append("* Reversed (not complemented) protein-coding DNA keeps base composition, low-complexity and tandem-repeat "
             "structure, palindromes and the contig/N-gap layout, but no protein survives in any of the six frames; it "
             "does NOT keep the dinucleotide context in the reading direction or any codon structure. It bounds false "
             "loci caused by composition/repeats meeting a translated search.")
    L.append("* The dinucleotide-shuffled copy (Altschul-Erickson, per contig, seeded; first/last base kept) keeps the "
             "dinucleotide composition of each contig but destroys repeats, low-complexity tracts and codon structure; "
             "it bounds false loci from local composition alone.")
    L.append("* Neither bounds false loci that arise from REAL but non-adhesion coding sequence (e.g. a true gene of "
             "another family mislabelled, pseudogenes, TE-encoded proteins): those are addressed by the domain "
             "confirmation on the locus protein, the TE/repeat filter and the benchmark against gene models, not here.")
    L.append("* 10 Mb samples: a class with 0 false loci is bounded at ~3.0 events per Mb searched; the bound is "
             "limited by the sample size, not by an observed rate. Poisson intervals ignore clustering of repeats "
             "across contigs.")
    nonzero = T[(T.control != "combined") & (T["class"].isin(["high_confidence", "domain_confirmed_set"])) & (T.n_false_loci > 0)]
    if len(nonzero):
        L.append("* **False loci in a reported class**: " + "; ".join(
            f"{r.control}: {r.n_false_loci} {r[2]}" for r in nonzero.itertuples(index=False))
            + " (listed with their evidence in `negctrl_loci.tsv`). The corresponding per-genome numbers are an "
              "estimate of false loci of that class, not only a bound.")
    else:
        L.append("* No control produced a high-confidence or domain-confirmed-set locus.")
    L.append("")
    if fwd:
        L.append("## Search counts: controls vs the same contigs forward (production WBPS)\n")
        L.append("`negctrl_search_counts.tsv`: ORFs searched, HSPs, anchor HSPs, chains and loci of each control, next to "
                 f"the production hit tables restricted to the same {fmt(fwd['contigs'])} contigs ({fmt(fwd['bp'])} bp, "
                 f"forward): {fmt(fwd['hsps_c50'])} c50 HSPs, {fmt(fwd['anchors_c50'])} c50 anchor HSPs, "
                 f"{fmt(fwd['loci']['all'])} fixed-rule loci ({fmt(fwd['loci']['high_confidence'])} high-confidence, "
                 f"{fmt(fwd['loci']['domain_confirmed_set'])} domain_confirmed_set).\n")
    L.append("## Files\n")
    L.append("* `negctrl_summary.tsv` -- control x class: n, Mb, rates, exact Poisson limits, per-genome extrapolations, "
             "observed no-gene-model counts.\n* `negctrl_loci.tsv` -- every false locus with its evidence and class "
             "membership.\n* `negctrl_search_counts.tsv` -- search/locus counts of the controls and the forward "
             "reference.\n* `negctrl_params_identity.tsv` -- search parameter identity with production.\n"
             "* `negctrl_rule_identity.tsv` -- fixed-rule code identity of the control view.\n")
    (out / "README.md").write_text(portable("\n".join(L) + "\n"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rule-identity")
    r.add_argument("--view", required=True)
    r.add_argument("--dataset", required=True)
    r.add_argument("--out", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("--control", action="append", required=True, help="kind=<view_root>:<dataset>")
    s.add_argument("--outdir", required=True)
    s.add_argument("--key-numbers", default=str(REPO / "results/loci_next/r2_key_numbers.tsv"))
    s.add_argument("--forward-contigs", default=None)
    s.add_argument("--smoke", default="", help="mark every output as a smoke test (reason); no key numbers")
    a = ap.parse_args(argv)
    if a.cmd == "rule-identity":
        return rule_identity(Path(a.view), a.dataset, Path(a.out))
    return summarize(a)


if __name__ == "__main__":
    sys.exit(main())
