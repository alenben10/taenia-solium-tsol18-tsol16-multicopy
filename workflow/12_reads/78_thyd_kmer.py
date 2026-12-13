#!/usr/bin/env python
"""78: T. hydatigena read-based haplotig test (referee S1-17; round 2, sub-team B2-hydatigena+reconciliation).
Thin wrapper around the estimators of scripts 70 / 72 (loaded with importlib; their code and their outputs for the other
species are not changed): the species 'thyd' is added to 72's species table at run time only.

VERDICT RULE - written into this header on 2026-12-12 at ~18:35, BEFORE any T. hydatigena read count existed (the reads
were streamed afterwards by 78_thyd_kmer_count.sh); also in README_r2_xspecies_reconcile_thyd.md:
  half depth   = per-locus estimate (72 'estimate': read copies per assembled copy) in [0.35, 0.65] x baseline.
  H1  >= 30 % of the OAF loci (715, OAF_member, genome level) at half depth AND < 10 % of the random 2-kb windows at
      half depth                                                       -> "haplotig-inflated (OAF loci)"
  H2  >= 30 % of the OAF loci at half depth AND >= 10 % of the random windows at half depth
                                                                       -> "haplotig-inflated (assembly-wide)"
  H3  >= 30 % of the OAF-bearing sequence (merged OAF spans, bp) duplicated WITH its flanks: inside a self-alignment
      block on a DIFFERENT sequence at >= 97 % identity over >= 10 kb that extends >= 5 kb beyond the locus on both
      sides (77_thyd_selfalign.py)                                     -> "haplotig-inflated (assembly)"
  H4  compleasm Duplicated >= 10 % of the complete BUSCOs AND >= 50 % of the duplicated BUSCO genes at half depth
                                                                       -> "haplotig-inflated (assembly-wide)"
  If any of H1-H4 holds: "haplotig-inflated"; consequence for the paper: totals for T. hydatigena (715 OAF / 318 oncA-like
  loci) must not be quoted.  Otherwise: "no evidence of haplotig inflation; the 715 loci are not halved by reads";
  consequence: the totals may be quoted with the measured read-based sequence dosage (and its null) beside them.
  The rule is applied only if the run passes the QC rules Q1-Q4 of script 72 (unchanged); a failed run gives no
  read-based verdict (then only H3/H4 can be applied, and the statement says so).
POST HOC (added AFTER the counts were seen, 2026-12-12 ~20:45; rows labelled "POST HOC:" in r2_thyd_haplotig_verdict.tsv;
  they do not change the verdict): most locus spans carry repeat-shared 25-mers (median fraction unique 0.19), so their
  estimate is read copies per assembled copy of repeat k-mers; the subset estimated from each target's OWN unique 25-mers
  is tabulated separately (with estimate histograms), the H1/H2 thresholds are re-read on that subset, half-depth OAF
  loci are cross-tabulated with the self-alignment (is their best >= 0.90 partner another half-depth family locus =
  allelic-pair signature), and sequences on which every unique-estimated OAF locus is at half depth are listed.

Subcommands
  targets   builds data/reads_xspecies/thyd/kmer/{targets.tsv, kmers.tsv.gz, targets.fa, asm.counts} in the format of 70:
            * BUSCO baseline: CDS (miniprot GFF of the compleasm GENOME-mode run, script 77) of every metazoa_odb12
              'Single' gene -> class busco_cds; 'Duplicated' genes (every copy) -> class busco_duplicated_cds;
            * loci: every genome-level OAF_member / oncA_like locus of results/antigen_family/extra_species_family_calls.tsv
              (tag thyd) -> 'span' targets (start-end); contig_edge carried into the note;
            * controls (from 70.control_targets: mitochondrion hits of the T. solium mitogenome, rDNA hits) and
              3,000 random 2-kb windows (seed 20261212) drawn length-weighted over ALL sequences >= 2 kb (short unplaced
              sequences included, because haplotigs are usually short sequences), no N, >= 5 kb from any locus;
              72 uses the first 500 (random order) with >= 90 % assembly-unique 25-mers as its window null; all 3,000
              are used here for the assembly-wide half-depth fractions.
            then counts the target 25-mers in the assembly (jellyfish 2.3.1 count -m 25 -C -t 1 --if).
  analyse   72.per_run (baseline, per-gene null, QC Q1-Q4, estimates), 72.dosage, 72.species_calls; plus the haplotig
            quantities: fractions of assembly-unique 25-mers at half ([0.35, 0.65)) and full ([0.75, 1.35)) depth for OAF
            loci, oncA-like loci, single and duplicated BUSCO genes and random windows (all / on sequences < 1 Mb / >= 1 Mb);
            per-target estimate classes (< 0.35, half, 0.65 - null 2.5 %, within the null, above the null); verdict.
Inputs : data/antigen_family/genomes_r1/thyd/thyd.fa; data/reads_xspecies/thyd/compleasm/out/{summary.txt,
         metazoa_odb12/full_table.tsv, metazoa_odb12/miniprot_output.gff}; results/antigen_family/extra_species_family_calls.tsv;
         data/reads_xspecies/thyd/kmer/SRR13396652.{counts.gz, stream_stats.tsv} (78_thyd_kmer_count.sh);
         results/read_based/r2_thyd_selfalign_summary.tsv, r2_thyd_selfalign_oaf_blocks.tsv, r2_thyd_busco_summary.tsv (77)
Outputs: results/read_based/r2_thyd_kmer_qc.tsv, r2_thyd_kmer_copy_number_loci.tsv (columns of r2_xsp_kmer_copy_number_loci.tsv),
         r2_thyd_family_dosage.tsv, r2_thyd_haplotig_verdict.tsv
Command (repo root): nice -n 10 "$(conda info --base)/envs/adhesome-reads/bin/python" workflow/12_reads/78_thyd_kmer.py targets|analyse
No p-values, q-values or z-scores.
"""
from __future__ import annotations

import gzip
import importlib.util
import random
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent


def _load(name, fn):
    s = importlib.util.spec_from_file_location(name, HERE / fn)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
    return m


m70 = _load("m70", "70_xsp_kmer_targets.py")
m72 = _load("m72", "72_xsp_kmer_copy_number.py")
cn = m72.cn
SP = "thyd"
RUN = "SRR13396652"
REPO = cn.REPO
FA = REPO / "data/antigen_family/genomes_r1/thyd/thyd.fa"
CMP = cn.XDIR / "thyd" / "compleasm" / "out"
CALLS = REPO / "results/antigen_family/extra_species_family_calls.tsv"
RES = cn.RES
N_WIN = 3000
WIN = 2000
HALF = (0.35, 0.65)
FULL = (0.75, 1.35)
# species entry used by 72.per_run / named_rows (run time only; 72 and 79 are not modified)
cn.SPECIES[SP] = dict(name="Taenia hydatigena", fa=FA, gff=None, compleasm=CMP / "metazoa_odb12" / "full_table.tsv",
                      runs=[RUN], mito=None)


def log(*a):
    print("[78]", *a, file=sys.stderr, flush=True)


# ------------------------------------------------------------------ targets
def miniprot_cds():
    """(seq, strand, target protein, start, end) -> list of CDS blocks, from the compleasm miniprot GFF."""
    mrna, cds = {}, {}
    with open(CMP / "metazoa_odb12" / "miniprot_output.gff") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if f[2] == "mRNA":
                mrna[at["ID"]] = (f[0], f[6], at["Target"].split()[0], int(f[3]), int(f[4]))
            elif f[2] == "CDS":
                cds.setdefault(at["Parent"], []).append((int(f[3]), int(f[4])))
    out = {}
    for k, key in mrna.items():
        if k in cds:
            out.setdefault((key[0], key[1], key[2]), []).append((key[3], key[4], cn.merge_blocks(cds[k])))
    return out


def busco_targets():
    mp = miniprot_cds()
    rows = []
    miss = 0
    n = {"Single": 0, "Duplicated": 0}
    for ln in open(CMP / "metazoa_odb12" / "full_table.tsv"):
        if ln.startswith("#") or ln.startswith("Gene\t"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 12 or f[1] not in ("Single", "Duplicated"):
            continue
        gene, st, seq, gs, ge, strand, best = f[0], f[1], f[2], int(f[3]), int(f[4]), f[5], f[11]
        cand = [c for c in mp.get((seq, strand, best), []) if c[0] <= ge and c[1] >= gs]
        if not cand:
            miss += 1; continue
        a, b, bl = min(cand, key=lambda c: abs(c[0] - gs) + abs(c[1] - ge))
        n[st] += 1
        cls = "busco_cds" if st == "Single" else "busco_duplicated_cds"
        # duplicated copies get the prefix BUSCODUP| so that 72's baseline (target_id starting with 'BUSCO|') stays the
        # single-copy set
        pre = "BUSCO" if st == "Single" else "BUSCODUP"
        rows.append(dict(target_id=f"{pre}|{gene}|{seq}:{gs}-{ge}", target_class=cls, feature="CDS", named_type="",
                         locus=gene, contig=seq, strand=strand, blocks=cn.blocks_str(bl),
                         note=f"compleasm {st}; score {f[6]}; protein {best}"))
    log(f"BUSCO targets: {n} (no miniprot CDS found for {miss})")
    return rows


def locus_targets():
    L = pd.read_csv(CALLS, sep="\t", low_memory=False)
    L = L[(L.level == "genome") & (L.tag == SP) & L.family_class.isin(["OAF_member", "oncA_like"])]
    rows = []
    for _, r in L.iterrows():
        rows.append(dict(target_id=f"LOCUS|{r.locus}|span", target_class=r.family_class, feature="span", named_type="",
                         locus=r.locus, contig=r.contig, strand=r.strand, blocks=f"{int(r.start)}-{int(r.end)}",
                         note=f"contig_edge={r.contig_edge}; OAF_array={r.OAF_array}; oncA_array={r.oncA_array}"))
    log(f"loci: {L.family_class.value_counts().to_dict()}")
    return rows, L


def window_targets(fa, L):
    excl = {}
    for _, r in L.iterrows():
        excl.setdefault(r.contig, []).append((int(r.start) - 5000, int(r.end) + 5000))
    contigs = [(c, fa.get_reference_length(c)) for c in fa.references if fa.get_reference_length(c) >= WIN]
    tot = sum(l for _, l in contigs)
    rng = random.Random(cn.SEED)
    rows, n, tries = [], 0, 0
    while n < N_WIN and tries < 100 * N_WIN:
        tries += 1
        x = rng.randrange(tot)
        for c, l in contigs:
            if x < l:
                break
            x -= l
        s = x + 1; e = s + WIN - 1
        if e > l or any(a <= e and s <= b for a, b in excl.get(c, [])):
            continue
        if "N" in fa.fetch(c, s - 1, e).upper():
            continue
        n += 1
        excl.setdefault(c, []).append((s, e))
        rows.append(dict(target_id=f"RANDWIN|{n:04d}|{c}:{s}-{e}", target_class="random_window", feature="window",
                         named_type="", locus=f"w{n:04d}", contig=c, strand="+", blocks=f"{s}-{e}",
                         note=f"random order {n}; contig length {l}"))
    log(f"{n} random windows")
    return rows


def stage_targets():
    K = cn.kdir(SP); tmp = K / "tmp"; tmp.mkdir(exist_ok=True)
    fa = pysam.FastaFile(str(FA))
    rows = busco_targets()
    lrows, L = locus_targets()
    rows += lrows
    cfg = dict(cn.SPECIES[SP])
    ctl = m70.control_targets(SP, cfg, fa, L, [], tmp)          # mito / rDNA (+ its own random windows, dropped)
    rows += [r for r in ctl if r["target_class"] != "random_window"]
    rows += window_targets(fa, L)
    T = pd.DataFrame(rows)
    T.insert(1, "species", SP)
    T["unit_q_start"] = pd.NA; T["unit_q_end"] = pd.NA; T["ref_unit"] = False
    clen = {c: fa.get_reference_length(c) for c in fa.references}
    lens, gcs, dends, km = [], [], [], []
    for _, r in T.iterrows():
        bl = cn.parse_blocks(r.blocks)
        seq = "".join(fa.fetch(r.contig, s - 1, e) for s, e in bl).upper()
        lens.append(sum(e - s + 1 for s, e in bl)); gcs.append(cn.gc_frac(seq))
        dends.append(min(bl[0][0] - 1, clen[r.contig] - bl[-1][1]))
        for off, k in cn.kmers(seq):
            km.append((r.target_id, off, k))
    T["length"] = lens; T["gc"] = gcs; T["contig_len"] = T.contig.map(clen); T["dist_to_contig_end"] = dends
    T["at_scaffold_end"] = (T.dist_to_contig_end < 2000) | T.note.astype(str).str.contains("contig_edge=True")
    T.to_csv(K / "targets.tsv", sep="\t", index=False)
    KM = pd.DataFrame(km, columns=["target_id", "offset0", "kmer"])
    KM.to_csv(K / "kmers.tsv.gz", sep="\t", index=False, compression="gzip")
    u = KM.kmer.unique()
    with open(K / "targets.fa.tmp", "w") as fh:
        for i, k in enumerate(u):
            fh.write(f">{i}\n{k}\n")
    Path(K / "targets.fa.tmp").rename(K / "targets.fa")
    log(f"{len(T)} targets, {len(KM)} k-mer rows, {len(u)} distinct canonical 25-mers")
    j = cn.tool("jellyfish"); size = max(4_000_000, int(len(u) * 1.5)); out = K / "asm.jf"
    cmd = (f"set -o pipefail; nice -n 10 {j} count -m {cn.K} -C -s {size} -t 1 --if {K / 'targets.fa'} -o {out} {FA} && "
           f"{j} dump -c {out} > {K / 'asm.counts.tmp'} && mv {K / 'asm.counts.tmp'} {K / 'asm.counts'} && rm -f {out}")
    subprocess.run(["bash", "-c", cmd], check=True)
    log("assembly counts written")


# ------------------------------------------------------------------ analyse
def cls_of(est, lo, hi):
    if not np.isfinite(est):
        return "NA"
    if est < HALF[0]:
        return "< 0.35"
    if est <= HALF[1]:
        return "half depth (0.35-0.65)"
    if est < lo:
        return "0.65 - null 2.5 %"
    if est <= hi:
        return "within the per-gene null"
    return "above the per-gene null"


def stage_analyse():
    man = cn.manifest()
    T, KM, uniq = m72.prepare(SP)
    fam = T[T.target_class.isin(["OAF_member", "oncA_like"]) & (T.feature == "span")]
    fam_gc = (float(np.percentile(fam.gc, 5)), float(np.percentile(fam.gc, 95)))
    qc, P, KMr, nulls = m72.per_run(SP, RUN, T, KM, uniq, man, fam_gc)
    lo, hi = qc["gene_null_q2_5"], qc["gene_null_q97_5"]
    rng = np.random.default_rng(cn.SEED)
    log(f"baseline {qc['baseline_kmer_count']}, gene null {lo:.2f}-{hi:.2f}, usable {qc['usable']} ({qc['qc_fail']})")
    # ---- k-mer depth distributions of assembly-unique 25-mers by class
    tcls = T.set_index("target_id")
    KMr = KMr.join(tcls[["target_class", "contig_len"]], on="target_id")
    hist_rows = []
    edges = np.arange(0, 2.05, 0.05)
    groups = {"BUSCO single (baseline)": KMr.target_class == "busco_cds",
              "BUSCO duplicated": KMr.target_class == "busco_duplicated_cds",
              "OAF loci": KMr.target_class == "OAF_member", "oncA-like loci": KMr.target_class == "oncA_like",
              "random windows (all)": KMr.target_class == "random_window",
              "random windows on sequences < 1 Mb": (KMr.target_class == "random_window") & (KMr.contig_len < 1_000_000),
              "random windows on sequences >= 1 Mb": (KMr.target_class == "random_window") & (KMr.contig_len >= 1_000_000)}
    frac = {}
    for name, m in groups.items():
        x = KMr[m & (KMr.c_asm == 1)].drop_duplicates("kid").g.to_numpy()
        h = np.histogram(np.clip(x, 0, 2.0 - 1e-9), bins=edges)[0]
        fh_, ff_ = float(((x >= HALF[0]) & (x < HALF[1])).mean()) if len(x) else np.nan, \
            float(((x >= FULL[0]) & (x < FULL[1])).mean()) if len(x) else np.nan
        frac[name] = (len(x), fh_, ff_)
        hist_rows.append(dict(group=name, n_unique_kmers=len(x), frac_half=fh_, frac_full=ff_,
                              median_g=float(np.median(x)) if len(x) else np.nan,
                              hist_0_to_2_by_0_05=",".join(map(str, h))))
    # ---- per-target classes
    P["depth_class"] = [cls_of(e, lo, hi) for e in P.estimate]
    P["contig_len"] = P.contig.map(dict(zip(T.contig, T.contig_len)))
    cnt = {}
    for name, m in (("OAF loci", P.target_class == "OAF_member"), ("oncA-like loci", P.target_class == "oncA_like"),
                    ("BUSCO single", P.target_class == "busco_cds"), ("BUSCO duplicated", P.target_class == "busco_duplicated_cds"),
                    ("random windows (all)", P.target_class == "random_window"),
                    ("random windows on sequences < 1 Mb", (P.target_class == "random_window") & (P.contig_len < 1e6)),
                    ("OAF loci on sequences < 1 Mb", (P.target_class == "OAF_member") & (P.contig_len < 1e6))):
        x = P[m]
        cnt[name] = (len(x), x.depth_class.value_counts().to_dict())
    # ---- loci table (columns of r2_xsp_kmer_copy_number_loci.tsv)
    usable = [RUN] if qc["usable"] else []
    calls = m72.species_calls(P.assign(run=RUN), usable) if usable else {}
    P["call_species"] = P.target_id.map(calls).fillna("NA")
    P["usable_runs"] = ",".join(usable) if usable else "none"
    cols = ["species", "run", "run_usable", "usable_runs", "target_id", "target_class", "feature", "named_type", "locus",
            "contig", "strand", "blocks", "length", "gc", "dist_to_contig_end", "at_scaffold_end", "n_kmers", "n_unique",
            "frac_unique", "c_asm_median", "c_asm_max", "baseline", "ratio_unique", "iqr_lo", "iqr_hi", "ratio_per_asm_copy",
            "copies_all_kmers", "n_shared", "shared_read_copies_median", "shared_c_asm_median", "frac_kmers_zero_reads",
            "estimate", "estimator", "interval_lo", "interval_hi", "null_lo", "null_hi", "estimate_gc_corrected", "call_run",
            "call_species", "note"]
    ref = RES / "r2_xsp_kmer_copy_number_loci.tsv"             # same columns in the same order as this table
    if ref.exists():
        rc = open(ref).readline().rstrip("\n").split("\t")
        assert sorted(rc) == sorted(cols), "column set differs from r2_xsp_kmer_copy_number_loci.tsv"
        cols = rc
    Lr = P[~P.target_class.isin(["random_window", "busco_cds", "busco_duplicated_cds"])]
    Lr[cols].to_csv(RES / "r2_thyd_kmer_copy_number_loci.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
    # ---- family dosage
    D = []
    for c_ in ("OAF_member", "oncA_like"):
        for ex in (False, True):
            d = m72.dosage(SP, RUN, T, KMr, P, c_, ex, nulls["gene"], rng)
            if d:
                n_half = int(((P.target_class == c_) & (P.feature == "span") &
                              (P.depth_class == "half depth (0.35-0.65)") &
                              ((P.at_scaffold_end.astype(str) != "True") if ex else True)).sum())
                d.update(run_usable=qc["usable"], n_loci_half_depth=n_half,
                         read_based_locus_equivalents=float(P[(P.target_class == c_) & (P.feature == "span")
                                                              & ((P.at_scaffold_end.astype(str) != "True") if ex else True)].estimate.sum()))
                D.append(d)
    pd.DataFrame(D).to_csv(RES / "r2_thyd_family_dosage.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
    # ---- QC table (72 QC dict + haplotig spectrum rows)
    qrow = dict(qc)
    for name, (n, fh_, ff_) in frac.items():
        key = re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")
        qrow[f"uniq_kmers_{key}_n"] = n
        qrow[f"uniq_kmers_{key}_frac_half"] = fh_
        qrow[f"uniq_kmers_{key}_frac_full"] = ff_
    qrow["hist_rows"] = " | ".join(f"{r['group']}: {r['hist_0_to_2_by_0_05']}" for r in hist_rows)
    pd.DataFrame([qrow]).to_csv(RES / "r2_thyd_kmer_qc.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
    pd.DataFrame(hist_rows).to_csv(cn.kdir(SP) / "unique_kmer_depth_hist.tsv", sep="\t", index=False, float_format="%.4g")
    # ---- verdict
    def nclass(name, c_):
        n, d = cnt[name]
        return d.get(c_, 0), n
    oh, on = nclass("OAF loci", "half depth (0.35-0.65)")
    wh, wn = nclass("random windows (all)", "half depth (0.35-0.65)")
    f_oaf, f_win = oh / on, wh / wn
    sa = pd.read_csv(RES / "r2_thyd_selfalign_summary.tsv", sep="\t", comment="#")
    sav = dict(zip(sa.metric, sa.value))
    f_flank = float(sav["frac_OAF_bp_duplicated_with_flanks_other_sequence"])
    bs = pd.read_csv(RES / "r2_thyd_busco_summary.tsv", sep="\t", comment="#")
    bsv = dict(zip(bs.metric, bs.value))
    d_frac = float(bsv["duplicated_frac_of_complete"])
    dh, dn = nclass("BUSCO duplicated", "half depth (0.35-0.65)")
    H1 = qc["usable"] and f_oaf >= 0.30 and f_win < 0.10
    H2 = qc["usable"] and f_oaf >= 0.30 and f_win >= 0.10
    H3 = f_flank >= 0.30
    H4 = d_frac >= 0.10 and dn > 0 and qc["usable"] and dh / dn >= 0.50
    infl = H1 or H2 or H3 or H4
    verdict = ("haplotig-inflated" if infl else "no evidence of haplotig inflation; the 715 loci are not halved by reads")
    dos = [d for d in D if d["family_class"] == "OAF_member" and d["subset"] == "all loci"][0]
    dosA = [d for d in D if d["family_class"] == "oncA_like" and d["subset"] == "all loci"][0]
    conseq = ("totals for T. hydatigena (715 OAF / 318 oncA-like loci) must not be quoted" if infl else
              f"the totals may be quoted with the measured sequence dosage beside them: OAF {dos['sequence_dosage_rel_assembly']:.2f} "
              f"x the assembled sequence (null {dos['dosage_null_q2_5']:.2f}-{dos['dosage_null_q97_5']:.2f}), oncA-like "
              f"{dosA['sequence_dosage_rel_assembly']:.2f} (null {dosA['dosage_null_q2_5']:.2f}-{dosA['dosage_null_q97_5']:.2f})")
    V = [dict(criterion="QC", value=f"usable={qc['usable']} ({qc['qc_fail']}); baseline {qc['baseline_kmer_count']}; per-gene null "
                                      f"2.5-97.5 % {lo:.2f}-{hi:.2f}", threshold="Q1-Q4 of script 72", met=qc["usable"]),
         dict(criterion="H1 OAF loci at half depth, random windows not",
              value=f"OAF {oh}/{on} = {f_oaf:.3f}; random windows {wh}/{wn} = {f_win:.3f}", threshold=">= 0.30 and < 0.10", met=H1),
         dict(criterion="H2 OAF loci and random windows at half depth", value=f"OAF {f_oaf:.3f}; windows {f_win:.3f}",
              threshold=">= 0.30 and >= 0.10", met=H2),
         dict(criterion="H3 OAF-bearing sequence duplicated with flanks (>= 97 %, >= 10 kb, other sequence, >= 5 kb both sides)",
              value=f"{f_flank:.3f}", threshold=">= 0.30", met=H3),
         dict(criterion="H4 BUSCO duplicated fraction and duplicated BUSCO genes at half depth",
              value=f"D {d_frac:.3f} of complete; duplicated genes at half depth {dh}/{dn}", threshold=">= 0.10 and >= 0.50", met=H4)]
    for name, (n, d) in cnt.items():
        V.append(dict(criterion=f"depth classes: {name}", value=f"n = {n}; " + "; ".join(f"{k}: {v}" for k, v in sorted(d.items())),
                      threshold="descriptive", met=None))
    for name, (n, fh_, ff_) in frac.items():
        V.append(dict(criterion=f"assembly-unique 25-mers: {name}", value=f"n = {n}; half {fh_:.3f}; full {ff_:.3f}",
                      threshold="descriptive", met=None))
    V.append(dict(criterion="VERDICT", value=verdict, threshold="rule in the 78 header (fixed before the counts)", met=infl))
    V.append(dict(criterion="consequence for the paper", value=conseq, threshold="", met=None))
    # ---- POST HOC (added after the counts were seen; does not change the verdict above). Most locus spans carry
    # repeat-shared 25-mers (median fraction unique 0.19), so their 'estimate' is read copies per assembled copy of
    # repeat k-mers; the subset estimated from the locus's OWN assembly-unique 25-mers is the cleaner haplotig readout.
    PH = "POST HOC: "
    uest = P.estimator.astype(str).str.startswith("median of assembly-unique")
    half = (P.estimate >= HALF[0]) & (P.estimate <= HALF[1])
    sub = {}
    for name, m in (("OAF loci", P.target_class == "OAF_member"), ("oncA-like loci", P.target_class == "oncA_like"),
                    ("BUSCO single", P.target_class == "busco_cds"),
                    ("random windows (all)", P.target_class == "random_window"),
                    ("random windows on sequences < 1 Mb", (P.target_class == "random_window") & (P.contig_len < 1e6)),
                    ("random windows on sequences >= 1 Mb", (P.target_class == "random_window") & (P.contig_len >= 1e6)),
                    ("OAF loci on sequences < 1 Mb", (P.target_class == "OAF_member") & (P.contig_len < 1e6))):
        n_u = int((m & uest).sum()); n_h = int((m & uest & half).sum())
        sub[name] = (n_h, n_u)
        hist = np.histogram(P[m & uest].estimate, bins=[0, 0.35, 0.5, 0.65, 0.8, 0.95, 1.1, 1.25, 1.5, 2, 5, 1e9])[0]
        V.append(dict(criterion=PH + f"targets estimated from their own unique 25-mers: {name}",
                      value=f"{n_h}/{n_u} at half depth = {n_h / max(1, n_u):.3f}; estimate histogram (bins 0, 0.35, 0.5, "
                            f"0.65, 0.8, 0.95, 1.1, 1.25, 1.5, 2, 5, inf): {','.join(map(str, hist))}",
                      threshold="descriptive", met=None))
    fo, fw = sub["OAF loci"][0] / max(1, sub["OAF loci"][1]), sub["random windows (all)"][0] / max(1, sub["random windows (all)"][1])
    V.append(dict(criterion=PH + "H1/H2 thresholds applied to the unique-estimated subset",
                  value=f"OAF {fo:.3f}; random windows {fw:.3f} -> would read: " +
                        ("H1" if fo >= 0.3 and fw < 0.1 else "H2" if fo >= 0.3 else "neither"),
                  threshold="not the rule fixed before the counts", met=None))
    S = pd.read_csv(RES / "r2_thyd_selfalign_oaf_blocks.tsv", sep="\t")
    ho = P[(P.target_class == "OAF_member") & half][["locus", "estimator"]].merge(S, on="locus", how="left")
    hl = set(P[(P.target_class.isin(["OAF_member", "oncA_like"])) & half].locus)
    loc = T[T.target_class.isin(["OAF_member", "oncA_like"])][["locus", "contig", "blocks"]].copy()
    loc["s"] = loc.blocks.str.split("-").str[0].astype(int); loc["e"] = loc.blocks.str.split("-").str[1].astype(int)

    def partner_half(pt):
        if not isinstance(pt, str) or pt == "NA":
            return "no partner"
        c, rng_ = pt.split(":"); a, b = map(int, rng_.split("(")[0].split("-"))
        ov = loc[(loc.contig == c) & (loc.s <= b) & (loc.e >= a)]
        if ov.empty:
            return "partner is not a family locus"
        return "partner is a half-depth family locus" if ov.locus.isin(hl).any() else "partner is a family locus not at half depth"
    ho["partner_status"] = ho.partner.map(partner_half)
    V.append(dict(criterion=PH + "half-depth OAF loci vs the self-alignment (allelic-pair signature = both at half depth)",
                  value=f"n = {len(ho)}; categories: " + "; ".join(f"{k}: {v}" for k, v in ho.category.value_counts().items()) +
                        " | partner: " + "; ".join(f"{k}: {v}" for k, v in ho.partner_status.value_counts().items()),
                  threshold="descriptive", met=None))
    uo = P[(P.target_class == "OAF_member") & uest].assign(half=half)
    g = uo.groupby("contig").half.agg(["sum", "count"])
    allhalf = g[(g["count"] >= 3) & (g["sum"] == g["count"])]
    V.append(dict(criterion=PH + "sequences on which every unique-estimated OAF locus (>= 3) is at half depth",
                  value="; ".join(f"{c} ({int(T[T.contig == c].contig_len.iloc[0])} bp): {int(r['count'])} loci" for c, r in allhalf.iterrows())
                        or "none", threshold="descriptive", met=None))
    pd.DataFrame(V).to_csv(RES / "r2_thyd_haplotig_verdict.tsv", sep="\t", index=False, na_rep="NA")
    log(f"verdict: {verdict}")


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else ""
    if st == "targets":
        stage_targets()
    elif st == "analyse":
        stage_analyse()
    else:
        sys.exit("usage: 78_thyd_kmer.py targets|analyse")
