#!/usr/bin/env python3
"""Orthogonal check of locus extent / exon structure with miniprot (spliced protein-to-genome alignment).

Sample (seeded): ~N_LOCI clean loci stratified by (family group, high_confidence_v1) plus ~N_GENES Pfam-GA truth
genes (benchmark_gene_models.pfam_truth). Protein = the locus's best target (for a gene: the best target of the
clean locus with the largest CDS overlap; genes without such a locus are skipped and counted). Genome = the locus
contig window [start - 30 kb, end + 30 kb]. miniprot -t 1 --gff (default splice model); the best alignment
(Rank=1 mRNA) is compared with the locus:
  aligned           : miniprot reports >= 1 alignment in the window
  same_place        : best alignment on the locus strand with footprint overlap >= 1 nt
  footprint_RO      : |locus ∩ miniprot| / max(|locus|, |miniprot|) (reciprocal overlap of footprints)
  mp_exons_hit      : fraction of miniprot CDS exons with >= 1 nt covered by locus segments
  locus_segs_hit    : fraction of (merged) locus segments with >= 1 nt inside miniprot CDS exons
  delta5 / delta3   : miniprot vs locus footprint ends in transcript orientation; positive = miniprot extends further
                      (locus truncated relative to miniprot)
  mp_extra_first / mp_extra_last: miniprot's first / last CDS exon not touched by any locus segment (terminal exon
                      the locus lacks)
For genes the same is reported against the gene CDS (gene_vs_miniprot), for the overlapping locus
(locus_on_gene_vs_miniprot) and locus vs gene model (locus_vs_gene_model: here the "mp_" columns describe the gene model).
Agreement = same_place and footprint_RO >= 0.8 (also reported: >= 0.5; both ends within 30 / 90 nt).
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_lib as B  # noqa: E402
import benchmark_gene_models as BG  # noqa: E402

REPO = Path(__file__).resolve().parents[3]
FLANK = 30000


def parse_miniprot_gff(text: str, offset: int):
    """best (Rank=1) mRNA: (strand, start, end, [cds intervals], attrs) in contig coordinates, or None."""
    mrna, cds = {}, {}
    for ln in text.splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split("\t")
        if len(f) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        s, e = int(f[3]) + offset, int(f[4]) + offset
        if f[2] == "mRNA":
            mrna[a["ID"]] = (f[6], s, e, a)
        elif f[2] == "CDS":
            cds.setdefault(a.get("Parent"), []).append((s, e))
    if not mrna:
        return None
    best = sorted(mrna.items(), key=lambda kv: (int(kv[1][3].get("Rank", 99)), -float(kv[1][3].get("Identity", 0))))[0]
    mid, (st, s, e, a) = best
    return st, s, e, B.merge(cds.get(mid, [])), a


def compare(ref_strand, ref_start, ref_end, ref_segs, mp):
    """compare a reference (locus or gene CDS) with the best miniprot alignment."""
    if mp is None:
        return dict(aligned=False, same_place=False)
    st, s, e, cds, a = mp
    same = st == ref_strand and s <= ref_end and e >= ref_start
    ov = max(0, min(e, ref_end) - max(s, ref_start) + 1) if st == ref_strand else 0
    ro = ov / max(e - s + 1, ref_end - ref_start + 1)
    mp_hit = [B.overlap_bp(ref_segs, [iv]) > 0 for iv in cds]
    ref_hit = [B.overlap_bp(cds, [iv]) > 0 for iv in ref_segs]
    if ref_strand == "+":
        d5, d3 = ref_start - s, e - ref_end
        first_hit, last_hit = (mp_hit[0], mp_hit[-1]) if mp_hit else (False, False)
    else:
        d5, d3 = e - ref_end, ref_start - s
        first_hit, last_hit = (mp_hit[-1], mp_hit[0]) if mp_hit else (False, False)
    return dict(aligned=True, same_place=same, mp_strand=st, mp_start=s, mp_end=e, mp_n_exons=len(cds),
                mp_identity=float(a.get("Identity", np.nan)), mp_positive=float(a.get("Positive", np.nan)),
                mp_target=a.get("Target", ""), mp_frameshift=int(a.get("Frameshift", 0) or 0), mp_stop=int(a.get("StopCodon", 0) or 0),
                footprint_RO=round(ro, 4), mp_exons_hit=round(np.mean(mp_hit), 4) if mp_hit else np.nan,
                ref_segs_hit=round(np.mean(ref_hit), 4) if ref_hit else np.nan, ref_n_segs=len(ref_segs),
                delta5=d5 if same else np.nan, delta3=d3 if same else np.nan,
                mp_extra_first=bool(same and len(cds) > 1 and not first_hit), mp_extra_last=bool(same and len(cds) > 1 and not last_hit))


def run_miniprot(win_seq, win_name, prot_seq, prot_name, tmp: Path):
    g, p = tmp / "win.fa", tmp / "prot.fa"
    g.write_text(f">{win_name}\n{win_seq}\n")
    p.write_text(f">{prot_name}\n{prot_seq}\n")
    r = subprocess.run(["miniprot", "-t", "1", "--gff", str(g), str(p)], capture_output=True, text=True)
    return r.stdout


def stratified(L, n, seed):
    top = L.family.value_counts().index[:12]
    L = L.assign(fg=np.where(L.family.isin(top), L.family, "other"), hc=L.high_confidence_v1.astype(bool))
    rng = np.random.default_rng(seed)
    parts = []
    groups = list(L.groupby(["fg", "hc"]))
    for (fg, hc), d in groups:
        k = max(3, int(round(n * len(d) / len(L))))
        parts.append(d.iloc[rng.choice(len(d), size=min(k, len(d)), replace=False)])
    S = pd.concat(parts)
    if len(S) > n:
        S = S.iloc[rng.choice(len(S), size=n, replace=False)]
    return S


def summarise(R):
    rows = []
    strata = [("all", lambda d: d)]
    if "best_chain_pident" in R:
        strata += [("hc_v1=True", lambda d: d[d.hc_v1.fillna(False).astype(bool)]),
                   ("hc_v1=False", lambda d: d[~d.hc_v1.fillna(False).astype(bool)])]
        for lo, hi in ((0, 40), (40, 50), (50, 60), (60, 80), (80, 101)):
            strata.append((f"pident[{lo},{hi})", lambda d, lo=lo, hi=hi: d[(d.best_chain_pident >= lo) & (d.best_chain_pident < hi)]))
    for kind, d00 in R.groupby("comparison"):
      for sname, sf in strata:
        d0 = sf(d00) if (sname == "all" or kind == "locus_vs_miniprot") else d00.iloc[:0]
        for reg in ("all", "pilot", "rest"):
            d = d0 if reg == "all" else d0[d0.region == reg]
            if not len(d):
                continue
            sp = d[d.same_place.astype(bool)]
            both30 = ((sp.delta5.abs() <= 30) & (sp.delta3.abs() <= 30))
            both90 = ((sp.delta5.abs() <= 90) & (sp.delta3.abs() <= 90))
            rows.append(dict(comparison=kind, stratum=sname, region=reg, n=len(d), n_skipped=int(d.skipped.fillna(False).astype(bool).sum()) if "skipped" in d else 0,
                             n_aligned=int(d.aligned.astype(bool).sum()), n_same_place=len(sp),
                             frac_same_place=round(len(sp) / len(d), 4),
                             frac_RO_ge_0_8=round(float((d.footprint_RO.fillna(0) >= 0.8).mean()), 4),
                             frac_RO_ge_0_5=round(float((d.footprint_RO.fillna(0) >= 0.5).mean()), 4),
                             median_RO_same_place=float(sp.footprint_RO.median()) if len(sp) else np.nan,
                             median_mp_exons_hit=float(sp.mp_exons_hit.median()) if len(sp) else np.nan,
                             frac_all_mp_exons_hit=round(float((sp.mp_exons_hit >= 1).mean()), 4) if len(sp) else np.nan,
                             median_ref_segs_hit=float(sp.ref_segs_hit.median()) if len(sp) else np.nan,
                             frac_both_ends_within_30=round(float(both30.mean()), 4) if len(sp) else np.nan,
                             frac_both_ends_within_90=round(float(both90.mean()), 4) if len(sp) else np.nan,
                             median_delta5=float(sp.delta5.median()) if len(sp) else np.nan,
                             median_delta3=float(sp.delta3.median()) if len(sp) else np.nan,
                             frac_mp_extends_5p_gt30=round(float((sp.delta5 > 30).mean()), 4) if len(sp) else np.nan,
                             frac_mp_extends_3p_gt30=round(float((sp.delta3 > 30).mean()), 4) if len(sp) else np.nan,
                             frac_mp_extra_first_exon=round(float(sp.mp_extra_first.astype(bool).mean()), 4) if len(sp) else np.nan,
                             frac_mp_extra_last_exon=round(float(sp.mp_extra_last.astype(bool).mean()), 4) if len(sp) else np.nan,
                             median_mp_minus_ref_exons=float((sp.mp_n_exons - sp.ref_n_segs).median()) if len(sp) else np.nan))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--loci-dir", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gff3", required=True)
    ap.add_argument("--pfam", required=True)
    ap.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    ap.add_argument("--library", action="append", default=[], help="protein FASTA(s) holding the targets")
    ap.add_argument("--pilot-contigs", default="none")
    ap.add_argument("--covered-contigs", default="none")
    ap.add_argument("--n-loci", type=int, default=300)
    ap.add_argument("--n-genes", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--outdir", default=str(REPO / "results/loci_validation"))
    a = ap.parse_args(argv)
    t0 = time.time()
    out = Path(a.outdir)
    wd = Path(a.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    pilot, covered = B.read_list(a.pilot_contigs), B.read_list(a.covered_contigs)
    L, src = B.load_loci(Path(a.loci_dir), a.prefix)
    if covered:
        L = L[L.contig.isin(covered)].reset_index(drop=True)
    if "region" not in L:
        L["region"] = ["pilot" if c in pilot else "rest" for c in L.contig]
    clean = L[L.clean].reset_index(drop=True)
    S = stratified(clean, a.n_loci, a.seed)
    genes, _ = B.read_gff(a.gff3, keep_contigs=covered or None, repeats=False)
    truth, *_ = BG.pfam_truth(a.pfam, a.families, genes)
    gl, lg, _, _ = B.overlap_index(genes, clean)
    rng = np.random.default_rng(a.seed + 1)
    tg = sorted(truth)
    tg = [tg[i] for i in rng.choice(len(tg), size=min(a.n_genes, len(tg)), replace=False)]
    Lx = clean.set_index("locus_id")
    items = []
    for r in S.itertuples(index=False):
        items.append(dict(item=r.locus_id, comparison="locus_vs_miniprot", contig=r.contig, strand=r.strand, start=int(r.start),
                          end=int(r.end), segs=r.segs, target=r.best_target, family=r.family, hc_v1=bool(r.high_confidence_v1),
                          region=r.region, best_chain_pident=float(r.best_chain_pident), annotation_status=getattr(r, "annotation_status", "")))
    n_gene_skip = 0
    for g in tg:
        G = genes[g]
        ls = gl.get(g, {})
        reg = "pilot" if G["contig"] in pilot else "rest"
        if not ls:
            n_gene_skip += 1
            items.append(dict(item=g, comparison="gene_vs_miniprot", contig=G["contig"], strand=G["strand"], start=G["cds"][0][0],
                              end=G["cds"][-1][1], segs=G["cds"], target=None, family=";".join(sorted(truth[g])), region=reg,
                              skipped=True, skip_reason="no_clean_locus_on_gene(no_target)"))
            continue
        lid = max(ls, key=ls.get)
        lr = Lx.loc[lid]
        items.append(dict(item=g, comparison="gene_vs_miniprot", contig=G["contig"], strand=G["strand"], start=G["cds"][0][0],
                          end=G["cds"][-1][1], segs=G["cds"], target=lr.best_target, family=";".join(sorted(truth[g])),
                          region=reg, locus=lid))
        items.append(dict(item=g, comparison="locus_on_gene_vs_miniprot", contig=lr.contig, strand=lr.strand, start=int(lr.start),
                          end=int(lr.end), segs=lr.segs, target=lr.best_target, family=lr.family, region=reg, locus=lid))
        items.append(dict(item=g, comparison="locus_vs_gene_model", contig=lr.contig, strand=lr.strand, start=int(lr.start),
                          end=int(lr.end), segs=lr.segs, target=None, family=lr.family, region=reg, locus=lid,
                          gene_ref=(G["strand"], G["cds"][0][0], G["cds"][-1][1], G["cds"], {})))
    need_t = {i["target"] for i in items if i.get("target")}
    prot = {}
    for f in a.library:
        prot.update(B.read_fasta(f, keep=need_t - set(prot)))
    genome = B.read_fasta(a.genome, keep={i["contig"] for i in items})
    print(f"[miniprot] {len(S)} loci + {len(tg)} genes ({n_gene_skip} without target); {len(prot)}/{len(need_t)} target "
          f"sequences; {time.time() - t0:.0f}s", file=sys.stderr)
    rows = []
    cache = {}
    with tempfile.TemporaryDirectory(dir=wd) as td:
        tdp = Path(td)
        for it in items:
            row = {k: v for k, v in it.items() if k not in ("segs", "gene_ref")}
            if it.get("skipped"):
                row.update(aligned=False, same_place=False)
                rows.append(row)
                continue
            if it["comparison"] == "locus_vs_gene_model":
                row.update(compare(it["strand"], it["start"], it["end"], it["segs"], it["gene_ref"]))
                rows.append(row)
                continue
            t = it["target"]
            if t not in prot:
                row.update(skipped=True, skip_reason="target_sequence_not_found", aligned=False, same_place=False)
                rows.append(row)
                continue
            seq = genome[it["contig"]]
            ws, we = max(1, it["start"] - FLANK), min(len(seq), it["end"] + FLANK)
            key = (it["contig"], ws, we, t)
            if key not in cache:
                cache[key] = parse_miniprot_gff(run_miniprot(seq[ws - 1:we], "w", prot[t], t, tdp), ws - 1)
            row.update(compare(it["strand"], it["start"], it["end"], it["segs"], cache[key]))
            row["window"] = f"{it['contig']}:{ws}-{we}"
            rows.append(row)
    R = pd.DataFrame(rows)
    R.insert(0, "dataset", a.dataset)
    R.to_csv(out / f"bench_miniprot_detail_{a.dataset}_{a.tag}.tsv", sep="\t", index=False)
    SM = summarise(R)
    SM.insert(0, "dataset", a.dataset)
    SM.to_csv(out / f"bench_miniprot_{a.dataset}_{a.tag}.tsv", sep="\t", index=False)
    print(f"[miniprot] done {len(cache)} miniprot runs, {time.time() - t0:.0f}s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
