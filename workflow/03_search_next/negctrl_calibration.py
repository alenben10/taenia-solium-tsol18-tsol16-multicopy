#!/usr/bin/env python3
"""Calibration of a reduced negative-control search: the same reduced pipeline on the FORWARD contigs,
compared with the production result on those contigs.

  negctrl_calibration.py --prod-hits wbps_partial.hits.tsv.gz --prod-loci loci_orig/<p>.loci.tsv
      --contigs contigs_coverage.tsv (column covered_by_wbps_partial) --out calibration.tsv
      --run label=<hits.tsv.gz>:<loci.tsv>[:<evalue_rescale>] ...

Per reduced run, restricted to contigs fully covered by the production result:
  * anchors (E rule, E rescaled to the full library where given): production anchors recovered (same
    contig, target, qstart, qend, tstart, tend); for recovered HSPs, are bits identical? (checks that the
    CPU pipeline / CPU target DB reproduce the production GPU alignments; E compared after rescaling)
  * loci: production loci (all / clean / strict = clean & E<=1e-20 & tcov>=0.30 & >=3 non-self targets)
    overlapped (same strand) by a locus of the reduced run = sensitivity of the reduced design.
"""
import argparse

import pandas as pd


def anchors(h, scale=1.0):
    e = h.evalue * scale
    pid = h.pident if h.pident.max() > 1 else h.pident * 100
    return h[(e <= 1e-10) & (pid >= 30) & (h.alnlen >= 50)]


def flags(L):
    for c in ("low_complexity", "mito_contig", "self_only", "repeat_like"):
        L[c] = L[c].astype(str).str.lower().isin(["true", "1"])
    L["clean"] = ~(L.low_complexity | L.mito_contig | L.self_only | L.repeat_like)
    L["strict"] = L.clean & (L.best_chain_evalue <= 1e-20) & (L.best_chain_tcov >= 0.30) & (L.n_nonself_targets >= 3)
    return L


def overlapped(A, B):
    """boolean per row of A: overlapped on the same strand by any row of B"""
    Bg = {k: g for k, g in B.groupby(["contig", "strand"])}
    out = []
    for r in A.itertuples():
        g = Bg.get((r.contig, r.strand))
        out.append(bool(g is not None and ((g.start <= r.end) & (g.end >= r.start)).any()))
    return pd.Series(out, index=A.index)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prod-hits", required=True)
    ap.add_argument("--prod-loci", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--run", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    C = pd.read_csv(a.contigs, sep="\t")
    cov = set(C.contig[C.covered_by_wbps_partial == 1])
    mb = C.length[C.covered_by_wbps_partial == 1].sum() / 1e6
    cols = ["query", "target", "evalue", "bits", "pident", "alnlen", "qstart", "qend", "tstart", "tend"]
    P = []
    for ch in pd.read_csv(a.prod_hits, sep="\t", usecols=cols, chunksize=500000):
        P.append(ch[ch["query"].isin(cov)])
    P = pd.concat(P)
    PA = anchors(P)
    PL = flags(pd.read_csv(a.prod_loci, sep="\t"))
    PL = PL[PL.contig.isin(cov)]
    key = ["query", "target", "qstart", "qend", "tstart", "tend"]
    rows = []
    for spec in a.run:
        label, rest = spec.split("=", 1)
        parts = rest.split(":")
        hits, loci = parts[0], parts[1]
        scale = float(parts[2]) if len(parts) > 2 else 1.0
        H = pd.read_csv(hits, sep="\t", usecols=cols)
        H = H[H["query"].isin(cov)]
        HA = anchors(H, scale)
        m = PA.merge(H, on=key, suffixes=("_prod", "_run"))
        try:
            RL = flags(pd.read_csv(loci, sep="\t"))
        except pd.errors.EmptyDataError:
            RL = pd.DataFrame(columns=["contig", "strand", "start", "end"])
        RL = RL[RL.contig.isin(cov)]
        rec = overlapped(PL, RL) if len(RL) else pd.Series(False, index=PL.index)
        r = {"run": label, "covered_contigs_mb": f"{mb:.3f}", "evalue_rescale": scale,
             "prod_hsps": len(P), "run_hsps": len(H),
             "prod_anchors_E": len(PA), "run_anchors_E": len(HA),
             "prod_anchors_found_as_hsp_in_run": len(m),
             "frac_prod_anchors_found": f"{len(m) / max(1, len(PA)):.4f}",
             "found_anchors_bits_identical": int((m.bits_prod == m.bits_run).sum()),
             "found_anchors_evalue_ratio_median": f"{(m.evalue_run * scale / m.evalue_prod).median():.4g}" if len(m) else "",
             "prod_loci": len(PL), "prod_loci_clean": int(PL.clean.sum()), "prod_loci_strict": int(PL.strict.sum()),
             "run_loci": len(RL), "run_loci_clean": int(RL.clean.sum()) if len(RL) else 0,
             "prod_loci_recovered": int(rec.sum()), "prod_loci_clean_recovered": int((rec & PL.clean).sum()),
             "prod_loci_strict_recovered": int((rec & PL.strict).sum()),
             "frac_prod_loci_recovered": f"{rec.mean():.4f}",
             "frac_prod_loci_clean_recovered": f"{(rec & PL.clean).sum() / max(1, PL.clean.sum()):.4f}",
             "frac_prod_loci_strict_recovered": f"{(rec & PL.strict).sum() / max(1, PL.strict.sum()):.4f}",
             "run_loci_not_overlapping_prod": int((~overlapped(RL, PL)).sum()) if len(RL) else 0}
        rows.append(r)
        print(r)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
