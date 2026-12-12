#!/usr/bin/env python3
"""Threshold sweeps for the locus calls (R3-04, R3-10).

(a) anchor sweep: anchor bit score 40..110 (step 5) in bits mode (members: bits >= min(member_min_bits, anchor))
    plus the original per-ORF E-value rule as baseline. Every setting's loci table (loci_annotated, with the v2
    columns, high_confidence_v0/v1/v2) is written to <outdir>/<setting>/<dataset>.loci_annotated.tsv for external
    benchmarks; the counts go to --summary.

  threshold_sweep.py anchor --hits main.hits.tsv.gz [--hits self=self.hits.tsv.gz] --metadata ... --genome G \
      [--gff3 GFF] [--support-clusters SC] [--pilot-contigs P] --dataset pilot --outdir DIR --summary OUT.tsv

    Implementation: chains are built ONCE per member threshold with column max_anchor_bits; a chain survives anchor
    threshold t iff max_anchor_bits >= t (chaining uses member HSPs only), so each setting = filter + build_loci +
    annotate — identical to a separate hsp_to_loci run with --min-bits t (asserted by tests/v2/test_next_sweep.py).

(b) high-confidence sweep (review R3-10): best-chain E (standardised per-ORF E, c50 search space) 1e-10..1e-30,
    best chained target coverage over all targets (best_tcov, as production since 12 Dec) 0.2..0.5, production flag
    rules (LC excused if domain-confirmed; novel: no TE domain, not antisense), novel-locus support n = 1..5 counted as non-self targets (v0 rule) or
    support clusters (v1 rule), plus the taxon rule (v2) -> number of high-confidence novel (and all) loci,
    separately for the pilot contigs and the rest of the genome.

  threshold_sweep.py hc --loci <bits-mode loci_annotated.tsv> --pilot-contigs P --dataset ds --summary OUT.tsv
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys
import time
from argparse import Namespace
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import annotate_loci as AN  # noqa: E402  (04_loci_next copy)
import hsp_to_loci as H  # noqa: E402
import loci_lib as LL  # noqa: E402
import validate_loci as VL  # noqa: E402

CLEAN = ["low_complexity", "mito_contig", "self_only", "repeat_like"]


def hc_args(**kw):
    d = dict(hc_evalue=1e-20, hc_evalue_column="auto", hc_tcov=0.30, hc_min_targets=3, hc_min_clusters=3,
             hc_min_taxon_groups=2, hc_min_nonplaty=1, hc_support_rule="v1")
    d.update(kw)
    return Namespace(**d)


def setting_counts(L: pd.DataFrame, setting: str, regions):
    out = []
    for reg in ["all"] + regions:
        d = L if reg == "all" else L[L.region == reg]
        st = d.annotation_status if "annotation_status" in d else pd.Series("not_annotated", index=d.index)
        r = dict(setting=setting, region=reg, loci=len(d), clean=int(d.clean.sum()), self_only=int(d.self_only.sum()),
                 repeat_like=int(d.repeat_like.sum()), low_complexity=int(d.low_complexity.sum()),
                 annotated=int((st == "annotated").sum()), partially_annotated=int((st == "partially_annotated").sum()),
                 novel=int((st == "novel").sum()), clean_novel=int((d.clean & (st == "novel")).sum()))
        for v in ("v0", "v1", "v2"):
            if f"high_confidence_{v}" in d:
                r[f"high_confidence_{v}"] = int(d[f"high_confidence_{v}"].sum())
                r[f"high_confidence_novel_{v}"] = int((d[f"high_confidence_{v}"] & (st == "novel")).sum())
        out.append(r)
    return out


def finish_loci(chains, p, meta, genome, hdrs, support, pilot, genes, db_res, ref_res):
    loci, chains = LL.build_loci(chains, p)
    if loci.empty:
        return pd.DataFrame(), chains
    ann = LL.annotate_loci(loci, chains, meta, genome, hdrs, p)
    chains["best_evalue_std"] = LL.standardise_evalues(chains, db_res, ref_res)
    ann = LL.annotate_loci_v2(ann, loci, chains, meta, support, p, pilot)
    if genes is not None:
        ann, _ = AN.annotate(ann, genes)
    else:
        ann["annotation_status"] = "novel"   # no gene models: every locus counts as novel (as join_loci.py)
    for f in CLEAN + ["frame_shift_or_stop", "partial_at_contig_edge"]:
        ann[f] = ann[f].astype(bool)
    ann["clean"] = ~ann[CLEAN].any(axis=1)
    if "region" not in ann or ann.region.eq("").all():
        ann["region"] = "all"
    VL.hc_versions(ann, hc_args())
    return ann, chains


def cmd_anchor(a):
    t0 = time.time()
    cols = dict(H.META_DEFAULTS)
    meta = H.load_metadata(a.metadata, cols, a.self_taxid, a.self_organism_regex)
    genome = H.read_fasta(a.genome) if a.genome else None
    headers = H.read_headers(a.genome) if a.genome else {}
    mito = set(l.strip() for l in open(a.mito_contigs)) if a.mito_contigs else set()
    support = None
    if a.support_clusters:
        support = pd.read_csv(a.support_clusters, sep="\t", usecols=["accession", "support_cluster"], dtype=str) \
            .set_index("accession")["support_cluster"]
    pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip()) if a.pilot_contigs else None
    regions = ["pilot", "rest"] if pilot is not None else []
    genes = AN.parse_gff3(a.gff3) if a.gff3 and a.gff3 != "none" else None
    db_res = dict(H.DB_RESIDUES_DEFAULT)
    for kv in a.db_residues:
        k, v = kv.split("=", 1)
        db_res[k] = float(v)
    lo, hi, step = (float(x) for x in a.bits.split(":"))
    thresholds = list(np.arange(lo, hi + 1e-9, step))
    base = LL.Params()
    settings = []  # (name, Params, member_bits or None for evalue)
    if a.evalue_baseline:
        settings.append((f"anchor_evalue_{a.evalue_baseline:g}", LL.Params(anchor_mode="evalue", evalue=a.evalue_baseline), None))
    for t in thresholds:
        settings.append((f"anchor_bits_{t:g}", LL.Params(anchor_mode="bits", min_bits=float(t),
                                                         member_min_bits=min(base.member_min_bits, float(t))), float(t)))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows, timing = [], []
    hdrs_cache = None
    # group settings by the parameters that determine the chain set (member threshold / mode)
    groups = {}
    for name, p, t in settings:
        key = ("evalue", p.evalue) if t is None else ("bits", p.member_min_bits)
        groups.setdefault(key, []).append((name, p, t))
    for key, sets in groups.items():
        t1 = time.time()
        if key[0] == "evalue":
            pc = sets[0][1]
        else:  # chain build with anchors = eligible HSPs at the lowest threshold of the group
            pc = LL.Params(anchor_mode="bits", min_bits=min(t for _, _, t in sets), member_min_bits=key[1])
        parts, qheaders = [], {}
        for spec in a.hits:
            source, path = (spec.split("=", 1) if "=" in spec and not os.path.exists(spec) else ("main", spec))
            for contig, rws in H.stream_contigs(path, a.chunksize, a.unsorted):
                if contig not in qheaders and len(rws):
                    qheaders[contig] = rws["qheader"].iloc[0] if "qheader" in rws else contig
                h = LL.normalise_hsps(rws, pc, source)
                ch = LL.build_chains(h, pc, with_anchor_bits=True)
                if len(ch):
                    parts.append(ch)
        allch = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=LL.CHAIN_COLS + ["max_anchor_bits"])
        hdrs = dict(qheaders)
        hdrs.update(headers)
        for c in mito:
            hdrs[c] = hdrs.get(c, c) + " mitochondrion(listed)"
        timing.append((f"chains[{key}]", round(time.time() - t1, 1)))
        for name, p, t in sets:
            t2 = time.time()
            sub = allch if t is None else allch[allch.max_anchor_bits >= t]
            sub = sub.drop(columns=["max_anchor_bits"]).reset_index(drop=True)
            ann, _ = finish_loci(sub, p, meta, genome, hdrs, support, pilot, genes, db_res, H.REF_DB_RESIDUES_DEFAULT)
            d = out / name
            d.mkdir(exist_ok=True)
            if len(ann):
                ann.to_csv(d / f"{a.dataset}.loci_annotated.tsv", sep="\t", index=False)
                rows += setting_counts(ann, name, regions)
            else:
                pd.DataFrame().to_csv(d / f"{a.dataset}.loci_annotated.tsv", sep="\t", index=False)
                rows.append(dict(setting=name, region="all", loci=0))
            (d / "setting.json").write_text(json.dumps(dict(dataset=a.dataset, setting=name, params=vars(p),
                                                            chains_from_member_threshold=key), indent=1, default=str))
            timing.append((name, round(time.time() - t2, 1)))
            print(f"[sweep] {name}: {len(ann)} loci ({time.time() - t2:.0f}s)", file=sys.stderr)
    df = pd.DataFrame(rows)
    df.insert(0, "dataset", a.dataset)
    Path(a.summary).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.summary, sep="\t", index=False)
    pd.DataFrame(timing, columns=["step", "seconds"]).to_csv(out / "timing.tsv", sep="\t", index=False)
    print(f"[sweep] anchor sweep {len(settings)} settings in {time.time() - t0:.0f}s -> {a.summary}", file=sys.stderr)
    return 0


def cmd_hc(a):
    L = pd.read_csv(a.loci, sep="\t", low_memory=False, keep_default_na=False, na_values=[""])
    for f in CLEAN:
        L[f] = L[f].astype(str).str.lower().isin(["true", "1"])
    L["clean"] = ~L[CLEAN].any(axis=1)
    if a.pilot_contigs:
        pilot = set(l.strip() for l in open(a.pilot_contigs) if l.strip())
        L["region"] = np.where(L.contig.isin(pilot), "pilot", "rest")
        regions = ["pilot", "rest"]
    else:
        L["region"] = "all"
        regions = []
    if "annotation_status" not in L:
        L["annotation_status"] = "novel"
    ecol = "best_chain_evalue_std" if "best_chain_evalue_std" in L and L.best_chain_evalue_std.notna().any() else "best_chain_evalue"
    ev = L[ecol].astype(float)
    # rebased on the production definition (07_run validate_loci, 12 Dec 02:18): coverage = best_tcov (best chained
    # coverage over all targets), LC excused when the family is domain-confirmed, novel loci additionally without a
    # TE Pfam domain and not antisense to a gene model (columns written by the rebased validate_loci; absent -> False)
    tcol = "best_tcov" if "best_tcov" in L else "best_chain_tcov"
    tcov = L[tcol].astype(float)
    novel = L.annotation_status.eq("novel")
    bcol = lambda c: (L[c].astype(str).str.lower().isin(["true", "1"]) if c in L  # noqa: E731
                      else pd.Series(False, index=L.index))
    fconf = bcol("family_confirmed")
    te = bcol("te_domain")
    anti = L["antisense_genes"].map(lambda x: isinstance(x, str) and bool(x)) if "antisense_genes" in L \
        else pd.Series(False, index=L.index)
    passes_flags = ~(L.mito_contig | L.self_only | L.repeat_like) & (~L.low_complexity | fconf)
    novel_block = novel & (te | anti)
    nt = L.n_nonself_targets.astype(float)
    ncl = pd.to_numeric(L.get("n_nonself_clusters", pd.Series(np.nan, index=L.index)), errors="coerce")
    v2 = ((pd.to_numeric(L.get("n_nonself_taxon_groups_platy_merged", np.nan), errors="coerce") >= 2) |
          (pd.to_numeric(L.get("n_nonself_nonplaty_targets", np.nan), errors="coerce") >= 1))
    rows = []
    for E, tc in itertools.product([1e-10, 1e-15, 1e-20, 1e-25, 1e-30], [0.2, 0.3, 0.4, 0.5]):
        base = passes_flags & (ev <= E) & (tc <= tcov) & ~novel_block
        rules = [(f"targets>={n}", nt >= n) for n in range(1, 6)] + [(f"clusters>={n}", ncl >= n) for n in range(1, 6)] + \
                [("taxon_groups>=2|nonplaty>=1", v2)]
        for rname, sup in rules:
            hc = base & (~novel | sup.fillna(False))
            for reg in ["all"] + regions:
                m = (L.region == reg) if reg != "all" else pd.Series(True, index=L.index)
                rows.append(dict(dataset=a.dataset, evalue_column=ecol, tcov_column=tcol, hc_evalue=E, hc_tcov=tc, novel_support_rule=rname,
                                 region=reg, n_hc=int((hc & m).sum()), n_hc_novel=int((hc & m & novel).sum()),
                                 n_clean_novel=int((L.clean & m & novel).sum())))
    df = pd.DataFrame(rows)
    Path(a.summary).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.summary, sep="\t", index=False)
    d = df[(df.hc_tcov == 0.3)].pivot_table(index=["novel_support_rule", "hc_evalue"], columns="region", values="n_hc_novel")
    print(d.to_string(), file=sys.stderr)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("anchor")
    s.add_argument("--hits", action="append", required=True)
    s.add_argument("--metadata", action="append", default=[])
    s.add_argument("--self-taxid", default="6204")
    s.add_argument("--self-organism-regex", default=r"^Taenia solium\b")
    s.add_argument("--genome")
    s.add_argument("--mito-contigs")
    s.add_argument("--gff3", default="none")
    s.add_argument("--support-clusters")
    s.add_argument("--pilot-contigs")
    s.add_argument("--db-residues", action="append", default=[])
    s.add_argument("--bits", default="40:110:5", help="lo:hi:step")
    s.add_argument("--evalue-baseline", type=float, default=1e-10, help="0 = no E-value baseline")
    s.add_argument("--chunksize", type=int, default=500_000)
    s.add_argument("--unsorted", action="store_true")
    s.add_argument("--dataset", required=True)
    s.add_argument("--outdir", required=True)
    s.add_argument("--summary", required=True)
    h = sp.add_parser("hc")
    h.add_argument("--loci", required=True)
    h.add_argument("--pilot-contigs")
    h.add_argument("--dataset", required=True)
    h.add_argument("--summary", required=True)
    a = ap.parse_args(argv)
    return cmd_anchor(a) if a.cmd == "anchor" else cmd_hc(a)


if __name__ == "__main__":
    sys.exit(main())
