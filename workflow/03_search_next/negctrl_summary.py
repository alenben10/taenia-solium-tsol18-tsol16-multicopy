#!/usr/bin/env python3
"""Locus calling on negative-control (reversed-genome) hits and summary of the false loci.

  negctrl_summary.py --hits run/<ds>.hits.tsv.gz [--self-hits self/<ds>.hits.tsv.gz]
      --genome reversed.fna --contigs contigs.tsv --outdir O --label rev_f002
      [--sample-order lib/sample_order.tsv --lib-residues 268904741 --nested 1,0.5,0.25]
      [--loci-script workflow/04_loci/hsp_to_loci.py] [--extra-loci-args "..."]

E-values of a search against a library SAMPLE are per-database: E is rescaled to the full library
size, E_full = E * lib_residues / sample_residues (Karlin-Altschul E is linear in database residues),
before locus calling, so that the production E rule (E <= 1e-10 anchors, member E <= 1e-3) and the
high-confidence rule (best-chain E <= 1e-20) are applied on the full-library scale. Bit scores need no
rescaling. Nested sub-samples (first n*g records of the random permutation in sample_order.tsv) are
evaluated from the same hits (exhaustive search: the pass-1 cap cannot bind when the sample has fewer
targets than K), each with its own rescaling, to check how false loci scale with library size.

Configurations: anchor rule 'E' (production defaults) and 'bits60/68/75' (bits >= X, pident >= 30,
alnlen >= 50, E not used for anchors: --evalue 1e9 --min-bits X), all with the original hsp_to_loci.py.
high_confidence (validate_loci.py:145-147, 26-30): clean AND best_chain_evalue <= 1e-20 AND
best_chain_tcov >= 0.30 AND n_nonself_targets >= 3 (every locus on a reversed genome is 'novel').
Outputs: O/negctrl_summary.tsv, O/negctrl_loci.tsv, O/runs/<config>/ (hsp_to_loci outputs).
"""
import argparse
import gzip
import math
import os
import subprocess
import sys

import pandas as pd


def poisson_ci(k, conf=0.95):
    from scipy.stats import chi2
    a = 1 - conf
    lo = 0.0 if k == 0 else chi2.ppf(a / 2, 2 * k) / 2
    hi = chi2.ppf(1 - a / 2, 2 * (k + 1)) / 2
    return lo, hi


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--self-hits", default="")
    ap.add_argument("--genome", required=True)
    ap.add_argument("--contigs", required=True, help="contigs.tsv of make_negative_control_genome.py")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--sample-order", default="")
    ap.add_argument("--lib-residues", type=float, default=268904741)
    ap.add_argument("--nested", default="1")
    ap.add_argument("--rules", default="E,bits60,bits68,bits75")
    ap.add_argument("--genome-mb-extrapolate", type=float, default=122.4)
    ap.add_argument("--loci-script", default="")
    ap.add_argument("--metadata", nargs="*", default=[])
    ap.add_argument("--extra-loci-args", default="")
    a = ap.parse_args()
    repo = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    script = a.loci_script or os.path.join(repo, "workflow/04_loci/hsp_to_loci.py")
    metas = a.metadata or [os.path.join(repo, "data/library/library_metadata.tsv.gz"),
                           os.path.join(repo, "data/library/self_set_metadata.tsv")]
    os.makedirs(os.path.join(a.outdir, "runs"), exist_ok=True)
    mb = pd.read_csv(a.contigs, sep="\t")["length"].sum() / 1e6
    hits = pd.read_csv(a.hits, sep="\t", dtype={"query": str, "target": str})
    order = None
    if a.sample_order:
        order = pd.read_csv(a.sample_order, sep="\t")
    summary, all_loci = [], []
    for g in [float(x) for x in a.nested.split(",")]:
        if order is not None:
            n_sub = int(round(len(order) * g))
            sub = order[order["order"] <= n_sub]
            res = sub["length"].sum()
            h = hits[hits["target"].isin(set(sub["accession"]))].copy()
            scale = a.lib_residues / res
            frac = res / a.lib_residues
        else:
            h, scale, frac, n_sub = hits.copy(), 1.0, 1.0, -1
        h["evalue"] = h["evalue"] * scale
        hp = os.path.join(a.outdir, "runs", f"hits_g{g:g}.tsv.gz")
        h.to_csv(hp, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
        for rule in a.rules.split(","):
            cfg = f"{a.label}_g{g:g}_{rule}"
            od = os.path.join(a.outdir, "runs", cfg)
            cmd = [sys.executable, "-B", script, "--hits", hp]
            if a.self_hits:
                cmd += ["--hits", f"self={a.self_hits}"]
            for m in metas:
                cmd += ["--metadata", m]
            cmd += ["--genome", a.genome, "--outdir", od, "--prefix", "nc"]
            if rule.startswith("bits"):
                cmd += ["--evalue", "1e9", "--min-bits", rule[4:]]
            cmd += a.extra_loci_args.split()
            with open(od + ".log", "w") as lf:
                rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
            row = {"config": cfg, "label": a.label, "library_fraction_residues": f"{frac:.6g}",
                   "n_library_targets": n_sub, "evalue_rescale_factor": f"{scale:.6g}", "anchor_rule": rule,
                   "genome_mb": f"{mb:.3f}", "hsps": len(h), "exit": rc}
            if rc != 0:
                summary.append(row)
                continue
            qc = pd.read_csv(os.path.join(od, "nc.qc.tsv"), sep="\t").set_index("metric")["value"]
            row["anchors"] = int(sum(v for k, v in qc.items() if k.endswith(".hsps_anchor")))
            row["chains"] = int(qc.get("chains_total", 0))
            lp = os.path.join(od, "nc.loci.tsv")
            try:
                L = pd.read_csv(lp, sep="\t")
            except (FileNotFoundError, pd.errors.EmptyDataError):
                L = pd.DataFrame()  # no locus called (hsp_to_loci writes an empty file)
            n = len(L)
            if n:
                for c in ("low_complexity", "mito_contig", "self_only", "repeat_like"):
                    L[c] = L[c].astype(str).str.lower().isin(["true", "1"])
                L["clean"] = ~(L.low_complexity | L.mito_contig | L.self_only | L.repeat_like)
                L["clean_ignoring_lc"] = ~(L.mito_contig | L.self_only | L.repeat_like)
                good = (L.best_chain_evalue <= 1e-20) & (L.best_chain_tcov >= 0.30) & (L.n_nonself_targets >= 3)
                L["high_confidence"] = L.clean & good
                L["high_confidence_ignoring_lc"] = L.clean_ignoring_lc & good
                L["config"] = cfg
                all_loci.append(L)
            cnt = {"loci": n,
                   "loci_low_complexity": int(L.low_complexity.sum()) if n else 0,
                   "loci_repeat_like": int(L.repeat_like.sum()) if n else 0,
                   "loci_self_only": int(L.self_only.sum()) if n else 0,
                   "loci_clean": int(L.clean.sum()) if n else 0,
                   "loci_clean_ignoring_lc": int(L.clean_ignoring_lc.sum()) if n else 0,
                   "loci_high_confidence": int(L.high_confidence.sum()) if n else 0,
                   "loci_high_confidence_ignoring_lc": int(L.high_confidence_ignoring_lc.sum()) if n else 0}
            row.update(cnt)
            for k in ("loci", "loci_clean", "loci_clean_ignoring_lc", "loci_high_confidence", "loci_high_confidence_ignoring_lc"):
                v = cnt[k]
                lo, hi = poisson_ci(v)
                row[f"{k}_per_mb"] = f"{v / mb:.4g}"
                gscale = a.genome_mb_extrapolate / mb
                # genome extrapolation at THIS library fraction, and library extrapolation under the
                # stated linear assumption (false loci ~ 1/f): an upper-bound-type assumption
                row[f"{k}_per_genome_at_this_f"] = f"{v * gscale:.4g} [{lo * gscale:.3g}, {hi * gscale:.3g}]"
                row[f"{k}_per_genome_full_lib_linear"] = f"{v * gscale / frac:.4g} [{lo * gscale / frac:.3g}, {hi * gscale / frac:.3g}]"
            if n:
                row["families_clean"] = ";".join(f"{k}:{v}" for k, v in L[L.clean].family.value_counts().items())
                row["best_chain_evalue_min"] = f"{L.best_chain_evalue.min():.3g}"
                row["best_chain_bits_max"] = f"{L.best_chain_bits.max():.1f}"
            summary.append(row)
    S = pd.DataFrame(summary)
    S.to_csv(os.path.join(a.outdir, "negctrl_summary.tsv"), sep="\t", index=False)
    if all_loci:
        LL = pd.concat(all_loci)
        cols = ["config", "locus_id", "contig", "start", "end", "strand", "length_nt", "n_exons_best_chain",
                "n_supporting_targets", "n_nonself_targets", "best_target", "best_target_description",
                "best_target_organism", "best_chain_bits", "best_chain_evalue", "best_chain_tcov", "best_chain_pident",
                "family", "lc_fraction", "low_complexity", "repeat_like", "self_only", "clean", "high_confidence",
                "high_confidence_ignoring_lc", "frame_shift_or_stop", "segments"]
        LL[[c for c in cols if c in LL.columns]].to_csv(os.path.join(a.outdir, "negctrl_loci.tsv"), sep="\t", index=False)
    print(S.to_string())


if __name__ == "__main__":
    main()
