#!/usr/bin/env python3
"""S1-23: evidence table for the T. multiceps-derived contigs in the Dipylidium caninum assembly GCA_017562135.1.

Module 10 (read only here) flags 659 D. caninum contigs as T. multiceps sequence: >= 50 % of the contig covered by
primary minimap2 asm10 alignments to the T. multiceps genome and the longest alignment >= 90 % identical
(workflow/10_antigen_family/37b_nontaeniid_bridging.py; list data/antigen_family/r1_recall/bridging/
dcan_excluded_contigs.txt; PAF data/antigen_family/genome_search_r1/contam_genomewide_dcan_vs_tmul.paf, made by
37_extra_species_raw.py: minimap2 2.28 -x asm10 -t 1 --secondary=no, whole assembly vs T. multiceps). This script
re-derives the list from that PAF, then adds what a reader needs to check the call:

 (i)   identity to T. multiceps of the 659 contigs versus the genome-wide D. caninum - T. multiceps divergence.
       a) the existing asm10 whole-assembly PAFs (vs T. multiceps and vs T. saginata), all 1,686 contigs;
       b) a NEW small minimap2 -x asm20 -c run (1 thread), because asm10 cannot align divergent sequence:
          the 659 contigs and 659 size-matched random windows of the remaining contigs (one window per flagged contig,
          same length, random position in a length-weighted random non-flagged contig; seed 20261212) vs T. multiceps;
       c) calibration (between two Taenia species): 659 size-matched random windows of the T. multiceps genome vs
          T. saginata, and the 659 contigs vs T. saginata, same asm20 -c settings.
 (ii)  GC content and length of the 659 contigs versus the remaining contigs.
 (iii) duplicated single-copy genes: the T. multiceps proteins of the metazoa_odb12 BUSCOs that are complete and
       single-copy in the T. multiceps gene set (compleasm 0.2.10 protein mode, data/interpro/compleasm/tmul/
       full_table.tsv; 368 genes) are aligned with miniprot 0.18 (1 thread) separately to the 659 contigs and to the
       remaining contigs. A gene is 'found complete' on a contig set when one alignment covers >= 90 % of the protein.
       A gene found complete on the 659 contigs that is ALSO found complete on the remaining contigs at >= 10
       percentage points lower amino-acid identity is a second (taeniid) copy on top of the Dipylidium copy.
       Because the flagged contigs are short (median ~2.9 kb) the BUSCO set is small for them, so the same test is also
       run on a larger set: the T. multiceps genes of the 1,931 OrthoFinder orthogroups with exactly one gene in each
       of the 7 Taeniidae gene sets, with 'found' = one alignment covering >= 50 % of the protein.
 (iv)  OAF / oncA-like loci of module 10 per contig class
       (data/antigen_family/genome_search_r1/phase2b/classified/loci_dcan.loci.tsv).
Not done (limitation): read depth of the 659 contigs (no D. caninum reads downloaded); no whole-assembly compleasm.

Outputs (results/conservation/dcaninum_contamination/):
  dcan_contamination_summary.tsv      ONE supplementary table: metric x contig class
  dcan_contigs.tsv                    one row per D. caninum contig (all 1,686), with the flag and every measure
  dcan_single_copy_gene_copies.tsv    one row per T. multiceps single-copy protein (BUSCO set; taeniid single-copy
                                      orthogroup set): best alignment on the flagged and on the remaining contigs
  dcan_contaminant_contigs_for_ncbi.tsv  accession list for a contamination report (owner action; not sent)
  run.json                            inputs (md5), tool versions, parameters, seed, runtimes
Appends the D. caninum key numbers to results/conservation/r2_key_numbers.tsv (name, value, definition, source_file;
rows previously written by this script, i.e. with a source_file under results/conservation/dcaninum_contamination/, are
replaced; rows of other scripts are kept).
Work files: data/conservation/dcan/ (PAF / GFF caches; delete them to recompute).
Run from the repository root:  nice -n 10 python3 workflow/17_conservation/10_dcaninum_contamination.py
Tools: minimap2 from env adhesome-antigen (as module 10), miniprot from env adhesome; override with
ADHESOME_TOOL_MINIMAP2 / ADHESOME_TOOL_MINIPROT.
"""
import csv
import gzip
import hashlib
import json
import os
import random
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
A = ROOT / "data/antigen_family"
DCAN = A / "genomes_r1/dcan/dcan.fa"
FLAG_LIST = A / "r1_recall/bridging/dcan_excluded_contigs.txt"
PAF10_TMUL = A / "genome_search_r1/contam_genomewide_dcan_vs_tmul.paf"
PAF10_TSAG = A / "genome_search_r1/contam_genomewide_dcan_vs_tsag.paf"
TMUL = A / "genomes/tmul.fa"
TSAG = A / "genomes/tsag.fa"
LOCI = A / "genome_search_r1/phase2b/classified/loci_dcan.loci.tsv"
BUSCO = ROOT / "data/interpro/compleasm/tmul/full_table.tsv"
BUSCO_SUMMARY = ROOT / "data/interpro/compleasm/tmul/summary.txt"
TMUL_PROT = ROOT / "data/proteomes/tmul.longest_isoform.faa"
OG_COUNTS = ROOT / "data/orthology/orthofinder/run/Results_ultrasens/Orthogroups/Orthogroups.GeneCount.tsv"
OG_TSV = ROOT / "data/orthology/orthofinder/run/Results_ultrasens/Orthogroups/Orthogroups.tsv"
TAENIIDAE = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
FOUND_QCOV = 0.50
W = ROOT / "data/conservation/dcan"
OUT = ROOT / "results/conservation/dcaninum_contamination"
KEYS = ROOT / "results/conservation/r2_key_numbers.tsv"
SEED = 20261212
COMPLETE_QCOV = 0.90
LOWER_ID_PP = 0.10
ACCESSION = "GCA_017562135.1"

sys.path.insert(0, str(ROOT / "workflow" / "lib"))
import adhesome_paths as _ap  # noqa: E402  (conda prefix, env names and tools from config/paths.yml; S3-23)
_base = _ap.conda_base(required=False) or "$CONDA_BASE"   # only for redacting the prefix in run.json
MM2 = _ap.env_tool("minimap2", "adhesome-antigen")
MPROT = _ap.env_tool("miniprot", "adhesome")


def rel(p):
    return str(Path(p).resolve().relative_to(ROOT))


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(p):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(d, p):
    with open(p, "w") as fh:
        for k, v in d.items():
            fh.write(f">{k}\n")
            for i in range(0, len(v), 80):
                fh.write(v[i:i + 80] + "\n")


def run(cmd, out, log):
    """Run a tool once (nice -n 10, 1 thread); cache: skip if `out` exists and is non-empty."""
    if out.exists() and out.stat().st_size > 0:      # cached: report the tool's own wall time from its log
        for line in open(log) if log.exists() else []:
            if "Real time:" in line:
                return float(line.split("Real time:")[1].split()[0])
        return float("nan")
    t0 = time.time()
    tmp = out.with_suffix(out.suffix + ".tmp")
    with open(tmp, "w") as fo, open(log, "w") as fl:
        subprocess.run(["nice", "-n", "10"] + cmd, stdout=fo, stderr=fl, check=True)
    tmp.rename(out)
    return round(time.time() - t0, 1)


def tool_version(exe):
    return subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()


def read_paf(p, primary_only=True):
    rows = []
    with open(p) as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if len(x) < 12:
                continue
            if primary_only and "tp:A:P" not in x[12:]:
                continue
            rows.append((x[0], int(x[1]), int(x[2]), int(x[3]), x[5], int(x[9]), int(x[10])))
    return pd.DataFrame(rows, columns=["q", "qlen", "qs", "qe", "t", "nmatch", "blen"])


def union_len(iv):
    tot, cs, ce = 0, -1, -1
    for a, b in sorted(iv):
        if a > ce:
            tot += max(0, ce - cs)
            cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + max(0, ce - cs)


def per_query(paf):
    """aligned fraction (union of primary query intervals / length), block-weighted identity (sum matches / sum
    block length), identity of the longest block; one row per query with >= 1 primary alignment."""
    out = {}
    for q, g in paf.groupby("q"):
        lg = g.loc[g.blen.idxmax()]
        out[q] = dict(aligned_frac=union_len(list(zip(g.qs, g.qe))) / g.qlen.iloc[0],
                      identity=g.nmatch.sum() / g.blen.sum(), identity_longest=lg.nmatch / lg.blen,
                      aligned_bp=union_len(list(zip(g.qs, g.qe))), n_aln=len(g))
    return out


def rederive_flags(paf):
    """37b_nontaeniid_bridging.py rule, re-implemented: union coverage of primary alignments >= 0.5 of the contig and
    identity of the longest primary alignment (by block length) >= 0.90."""
    pq = per_query(paf)
    return {q for q, v in pq.items() if v["aligned_frac"] >= 0.5 and v["identity_longest"] >= 0.90}


def gc(s):
    s = s.upper()
    acgt = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / acgt if acgt else np.nan


def matched_windows(lengths, pool, rng, prefix):
    """One window per length in `lengths`, from a length-weighted random contig of `pool` (dict name -> seq) that is
    at least that long, at a uniform random position."""
    names = sorted(pool)
    w = np.array([len(pool[n]) for n in names], dtype=float)
    out = {}
    for i, L in enumerate(lengths):
        ok = w >= L
        p = np.where(ok, w, 0.0)
        p = p / p.sum()
        n = names[rng.choice(len(names), p=p)]
        st = int(rng.integers(0, len(pool[n]) - L + 1))
        out[f"{prefix}{i:04d}|{n}:{st + 1}-{st + L}"] = pool[n][st:st + L]
    return out


def q(x, f):
    x = pd.Series(x).dropna()
    return float(np.quantile(x, f)) if len(x) else np.nan


def dist_row(metric, cls, x, definition, source, unit=""):
    x = pd.Series(x, dtype=float).dropna()
    return dict(metric=metric, contig_class=cls, n=len(x), median=round(q(x, .5), 4), q1=round(q(x, .25), 4),
                q3=round(q(x, .75), 4), total=np.nan, unit=unit, definition=definition, source=source)


def parse_miniprot_gff(p):
    rows, paf = [], None
    with open(p) as fh:
        for line in fh:
            if line.startswith("##PAF"):
                paf = line.rstrip("\n").split("\t")[1:]
            elif "\tmRNA\t" in line and paf is not None:
                f = line.rstrip("\n").split("\t")
                at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                tags = {t[:2]: t[5:] for t in paf[12:]}
                rows.append(dict(protein=paf[0], qlen=int(paf[1]), qs=int(paf[2]), qe=int(paf[3]), contig=paf[5],
                                 tstart=int(paf[7]), tend=int(paf[8]), identity=float(at.get("Identity", "nan")),
                                 rank=int(at.get("Rank", "0")), score=int(tags.get("AS", "0")),
                                 frameshifts=int(tags.get("fs", "0")), stops=int(tags.get("st", "0"))))
                paf = None
    d = pd.DataFrame(rows, columns=["protein", "qlen", "qs", "qe", "contig", "tstart", "tend", "identity", "rank",
                                    "score", "frameshifts", "stops"])
    d["qcov"] = (d.qe - d.qs) / d.qlen
    return d


def best_per_protein(d):
    if not len(d):
        return {}
    d = d.sort_values(["protein", "qcov", "identity"], ascending=[True, False, False])
    return {p: g.iloc[0].to_dict() for p, g in d.groupby("protein")}


def copy_table(gene_set, meta, seqs, mf, mr):
    """Per protein: best alignment (coverage, identity) on the flagged and on the remaining contigs; 'found' (>= 50 %
    of the protein) / 'complete' (>= 90 %); second copy = found/complete on both with the remaining copy >= 10 points
    less identical."""
    bf, br = best_per_protein(mf), best_per_protein(mr)
    out = []
    for p, label in meta.items():
        f, g = bf.get(p), br.get(p)
        r = dict(gene_set=gene_set, group_id=label, tmul_protein=p, protein_len=len(seqs[p]),
                 flagged_best_contig=f["contig"] if f else "", flagged_best_qcov=round(f["qcov"], 4) if f else 0.0,
                 flagged_best_identity=f["identity"] if f else np.nan,
                 flagged_best_frameshifts_stops=f"{f['frameshifts']}/{f['stops']}" if f else "",
                 remaining_best_contig=g["contig"] if g else "", remaining_best_qcov=round(g["qcov"], 4) if g else 0.0,
                 remaining_best_identity=g["identity"] if g else np.nan)
        for lev, thr in (("found", FOUND_QCOV), ("complete", COMPLETE_QCOV)):
            r[f"second_copy_{lev}"] = bool(f and g and f["qcov"] >= thr and g["qcov"] >= thr
                                           and g["identity"] <= f["identity"] - LOWER_ID_PP)
        out.append(r)
    return pd.DataFrame(out)


def main():
    t_start = time.time()
    W.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    runtimes = {}

    # ---------------- contigs, flags
    dc = read_fasta(DCAN)
    flags10 = set(FLAG_LIST.read_text().split())
    paf_m = read_paf(PAF10_TMUL)
    paf_s = read_paf(PAF10_TSAG)
    flags_re = rederive_flags(paf_m)
    if flags_re != flags10:
        raise SystemExit(f"re-derived flag set differs from module 10: {len(flags_re)} vs {len(flags10)} "
                         f"(only re-derived {len(flags_re - flags10)}, only module 10 {len(flags10 - flags_re)})")
    rest = sorted(set(dc) - flags10)
    flagged = sorted(flags10)

    # ---------------- new alignments (asm20 -c, 1 thread)
    fa_flag = W / "flagged_659.fa"
    fa_rest = W / "remaining_contigs.fa"
    fa_restwin = W / "remaining_matched_windows.fa"
    fa_tmulwin = W / "tmul_matched_windows.fa"
    if not fa_flag.exists():
        write_fasta({k: dc[k] for k in flagged}, fa_flag)
    if not fa_rest.exists():
        write_fasta({k: dc[k] for k in rest}, fa_rest)
    flen = [len(dc[k]) for k in flagged]
    if not fa_restwin.exists() or not fa_tmulwin.exists():
        restwin = matched_windows(flen, {k: dc[k] for k in rest}, rng, "dcanrest_w")
        write_fasta(restwin, fa_restwin)
        tm = read_fasta(TMUL)
        tmw = matched_windows(flen, tm, rng, "tmul_w")
        del tm
        write_fasta(tmw, fa_tmulwin)
    q_tmul = W / "q_vs_tmul.fa"      # flagged + remaining windows vs T. multiceps
    q_tsag = W / "q_vs_tsag.fa"      # flagged + T. multiceps windows vs T. saginata
    for dst, srcs in ((q_tmul, (fa_flag, fa_restwin)), (q_tsag, (fa_flag, fa_tmulwin))):
        if not dst.exists():
            with open(dst, "w") as fo:
                for s in srcs:
                    fo.write(s.read_text())
    mm = [MM2, "-x", "asm20", "-c", "-t", "1", "--secondary=no"]
    p20_tmul = W / "asm20_vs_tmul.paf"
    p20_tsag = W / "asm20_vs_tsag.paf"
    runtimes["minimap2_asm20_vs_tmul_s"] = run(mm + [str(TMUL), str(q_tmul)], p20_tmul, W / "asm20_vs_tmul.log")
    runtimes["minimap2_asm20_vs_tsag_s"] = run(mm + [str(TSAG), str(q_tsag)], p20_tsag, W / "asm20_vs_tsag.log")

    # ---------------- BUSCO proteins (T. multiceps single-copy complete)
    bt = pd.read_csv(BUSCO, sep="\t", comment=None, dtype=str)
    bt.columns = [c.lstrip("# ").strip() for c in bt.columns]
    single = bt[bt.Status == "Single"].drop_duplicates("Busco id")
    prot = read_fasta(TMUL_PROT)
    bfa = W / "tmul_single_copy_busco.faa"
    sel = {r.Sequence: prot[r.Sequence] for r in single.itertuples() if r.Sequence in prot}
    if not bfa.exists():
        write_fasta(sel, bfa)
    mp = [MPROT, "-t", "1", "--gff"]
    g_flag = W / "busco_vs_flagged.gff"
    g_rest = W / "busco_vs_remaining.gff"
    runtimes["miniprot_vs_flagged_s"] = run(mp + [str(fa_flag), str(bfa)], g_flag, W / "busco_vs_flagged.log")
    runtimes["miniprot_vs_remaining_s"] = run(mp + [str(fa_rest), str(bfa)], g_rest, W / "busco_vs_remaining.log")
    # second, larger single-copy set: T. multiceps genes of OrthoFinder orthogroups with exactly one gene in each of
    # the 7 Taeniidae gene sets (the BUSCO set is too small for 2.5 Mb of short contigs)
    gcnt = pd.read_csv(OG_COUNTS, sep="\t")
    sc_og = set(gcnt[(gcnt[TAENIIDAE] == 1).all(axis=1)].Orthogroup)
    ogt = pd.read_csv(OG_TSV, sep="\t", usecols=["Orthogroup", "tmul"], dtype=str)
    pref = {"|".join(k.split("|")[:2]): k for k in prot}
    sc_ids = [pref[i.strip()] for i in ogt[ogt.Orthogroup.isin(sc_og)].tmul.dropna() if i.strip() in pref]
    sc_og_of = {pref[i.strip()]: og for og, i in zip(ogt.Orthogroup, ogt.tmul.fillna("")) if og in sc_og and i.strip() in pref}
    sfa = W / "tmul_taeniid_single_copy_og.faa"
    if not sfa.exists():
        write_fasta({k: prot[k] for k in sc_ids}, sfa)
    s_flag = W / "scog_vs_flagged.gff"
    s_rest = W / "scog_vs_remaining.gff"
    runtimes["miniprot_scog_vs_flagged_s"] = run(mp + [str(fa_flag), str(sfa)], s_flag, W / "scog_vs_flagged.log")
    runtimes["miniprot_scog_vs_remaining_s"] = run(mp + [str(fa_rest), str(sfa)], s_rest, W / "scog_vs_remaining.log")

    # ---------------- per-contig table
    pm, ps = per_query(paf_m), per_query(paf_s)
    a20m = per_query(read_paf(p20_tmul))
    a20s = per_query(read_paf(p20_tsag))
    loci = pd.read_csv(LOCI, sep="\t")
    fam = defaultdict(lambda: defaultdict(int))
    for r in loci.itertuples():
        fam[r.contig][str(r.family_class)] += 1
    mf, mr = parse_miniprot_gff(g_flag), parse_miniprot_gff(g_rest)
    msf, msr = parse_miniprot_gff(s_flag), parse_miniprot_gff(s_rest)
    best_contig = defaultdict(int)          # single-copy proteins (both sets) whose best >= 50 % alignment is on this contig
    for d in (mf, mr, msf, msr):
        for b in best_per_protein(d).values():
            if b["qcov"] >= FOUND_QCOV:
                best_contig[b["contig"]] += 1
    crow = []
    for k, s in dc.items():
        m, s_ = pm.get(k, {}), ps.get(k, {})
        r = dict(contig=k, assembly=ACCESSION, length=len(s), gc=round(gc(s), 4),
                 flagged_tmul_derived=k in flags10,
                 asm10_tmul_aligned_frac=round(m.get("aligned_frac", 0.0), 4),
                 asm10_tmul_identity=round(m["identity"], 4) if m else np.nan,
                 asm10_tmul_identity_longest=round(m["identity_longest"], 4) if m else np.nan,
                 asm10_tsag_aligned_frac=round(s_.get("aligned_frac", 0.0), 4),
                 asm10_tsag_identity=round(s_["identity"], 4) if s_ else np.nan)
        if k in flags10:
            x, y = a20m.get(k, {}), a20s.get(k, {})
            r.update(asm20_tmul_aligned_frac=round(x.get("aligned_frac", 0.0), 4),
                     asm20_tmul_identity=round(x["identity"], 4) if x else np.nan,
                     asm20_tsag_aligned_frac=round(y.get("aligned_frac", 0.0), 4),
                     asm20_tsag_identity=round(y["identity"], 4) if y else np.nan)
        else:
            r.update(asm20_tmul_aligned_frac=np.nan, asm20_tmul_identity=np.nan, asm20_tsag_aligned_frac=np.nan,
                     asm20_tsag_identity=np.nan)
        r["n_single_copy_proteins_best_here_ge50pct"] = best_contig.get(k, 0)
        fc = fam.get(k, {})
        r["n_OAF_member_loci"] = fc.get("OAF_member", 0)
        r["n_oncA_like_loci"] = fc.get("oncA_like", 0)
        r["n_other_module10_loci"] = sum(v for c, v in fc.items() if c not in ("OAF_member", "oncA_like"))
        crow.append(r)
    C = pd.DataFrame(crow).sort_values(["flagged_tmul_derived", "contig"], ascending=[False, True])
    C.to_csv(OUT / "dcan_contigs.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- windows (asm20)
    def win_stats(prefix, a20):
        names = [n for n in (read_fasta(fa_restwin) if prefix == "dcanrest_w" else read_fasta(fa_tmulwin))]
        af = [a20.get(n, {}).get("aligned_frac", 0.0) for n in names]
        idt = [a20[n]["identity"] for n in names if n in a20]
        abp = sum(a20.get(n, {}).get("aligned_bp", 0) for n in names)
        return names, af, idt, abp
    rn, raf, rid, rabp = win_stats("dcanrest_w", a20m)
    tn, taf, tid, tabp = win_stats("tmul_w", a20s)

    # ---------------- single-copy gene copies (BUSCO set and taeniid single-copy orthogroup set)
    B = copy_table("tmul_single_copy_busco_metazoa_odb12", {r.Sequence: r[1] for r in single.itertuples() if r.Sequence in sel},
                   sel, mf, mr)
    SC = copy_table("tmul_taeniid_single_copy_orthogroup", sc_og_of, {k: prot[k] for k in sc_ids}, msf, msr)
    GC_ = pd.concat([B, SC])
    GC_.to_csv(OUT / "dcan_single_copy_gene_copies.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- summary table
    F, R = C[C.flagged_tmul_derived], C[~C.flagged_tmul_derived]
    src10 = rel(PAF10_TMUL)
    rows = []
    rows.append(dict(metric="contigs", contig_class="flagged_tmul_derived", n=len(F), total=int(F.length.sum()), unit="bp",
                     definition="module-10 rule re-derived exactly: >= 50 % of the contig in primary asm10 alignments to "
                                "T. multiceps and the longest alignment >= 90 % identical", source=rel(FLAG_LIST)))
    rows.append(dict(metric="contigs", contig_class="remaining", n=len(R), total=int(R.length.sum()), unit="bp",
                     definition="all other contigs of the assembly", source=rel(DCAN)))
    rows.append(dist_row("contig_length", "flagged_tmul_derived", F.length, "contig length", rel(DCAN), "bp"))
    rows.append(dist_row("contig_length", "remaining", R.length, "contig length", rel(DCAN), "bp"))
    rows.append(dist_row("gc", "flagged_tmul_derived", F.gc, "G+C / A+C+G+T per contig", rel(DCAN), "fraction"))
    rows.append(dist_row("gc", "remaining", R.gc, "G+C / A+C+G+T per contig", rel(DCAN), "fraction"))
    rows.append(dict(metric="gc_pooled", contig_class="flagged_tmul_derived",
                     n=len(F), median=round(gc("".join(dc[k] for k in F.contig)), 4), unit="fraction",
                     definition="pooled G+C over all contigs of the class", source=rel(DCAN)))
    rows.append(dict(metric="gc_pooled", contig_class="remaining",
                     n=len(R), median=round(gc("".join(dc[k] for k in R.contig)), 4), unit="fraction",
                     definition="pooled G+C over all contigs of the class", source=rel(DCAN)))
    tmg = read_fasta(TMUL)
    rows.append(dict(metric="gc_pooled", contig_class="T. multiceps genome (reference)", n=len(tmg),
                     median=round(gc("".join(tmg.values())), 4), unit="fraction",
                     definition="pooled G+C of the T. multiceps assembly used by module 10", source=rel(TMUL)))
    del tmg
    for cls, D_ in (("flagged_tmul_derived", F), ("remaining", R)):
        rows.append(dist_row("asm10_vs_tmul_aligned_fraction", cls, D_.asm10_tmul_aligned_frac,
                             "fraction of the contig in primary minimap2 asm10 alignments to T. multiceps (module-10 PAF)",
                             src10, "fraction"))
        rows.append(dist_row("asm10_vs_tmul_identity", cls, D_.asm10_tmul_identity,
                             "matches / alignment block length over the primary asm10 alignments of the contig "
                             "(contigs with >= 1 alignment); module 10 ran minimap2 WITHOUT -c, so these match counts are "
                             "approximate (chain-level) and low for short divergent hits: use the asm20 -c rows for identity", src10, "fraction"))
        rows.append(dict(metric="asm10_vs_tmul_aligned_bp_total", contig_class=cls, n=len(D_),
                         total=int(round((D_.asm10_tmul_aligned_frac * D_.length).sum())), unit="bp",
                         definition="sum of aligned query bp (asm10, T. multiceps)", source=src10))
        rows.append(dist_row("asm10_vs_tsag_aligned_fraction", cls, D_.asm10_tsag_aligned_frac,
                             "as above, alignments to T. saginata (module-10 PAF)", rel(PAF10_TSAG), "fraction"))
    rows.append(dist_row("asm20_vs_tmul_aligned_fraction", "flagged_tmul_derived", F.asm20_tmul_aligned_frac,
                         "NEW run: minimap2 -x asm20 -c, fraction of the contig aligned to T. multiceps", rel(p20_tmul), "fraction"))
    rows.append(dist_row("asm20_vs_tmul_identity", "flagged_tmul_derived", F.asm20_tmul_identity,
                         "NEW run: matches / block length, asm20 -c, vs T. multiceps", rel(p20_tmul), "fraction"))
    rows.append(dist_row("asm20_vs_tmul_aligned_fraction", "remaining_size_matched_windows", raf,
                         "NEW run: 659 random windows of the remaining contigs, length-matched 1:1 to the flagged contigs, "
                         "asm20 -c vs T. multiceps (genome-wide D. caninum - T. multiceps divergence)", rel(p20_tmul), "fraction"))
    rows.append(dist_row("asm20_vs_tmul_identity", "remaining_size_matched_windows", rid,
                         "NEW run: identity of what aligns (windows with >= 1 alignment)", rel(p20_tmul), "fraction"))
    rows.append(dict(metric="asm20_vs_tmul_aligned_bp_total", contig_class="remaining_size_matched_windows", n=len(rn),
                     total=int(rabp), unit="bp", definition="sum of aligned window bp (of 2.50 Mb sampled)", source=rel(p20_tmul)))
    rows.append(dist_row("asm20_vs_tsag_identity", "flagged_tmul_derived", F.asm20_tsag_identity,
                         "NEW run: the flagged contigs vs T. saginata (asm20 -c)", rel(p20_tsag), "fraction"))
    rows.append(dist_row("asm20_vs_tsag_aligned_fraction", "flagged_tmul_derived", F.asm20_tsag_aligned_frac,
                         "NEW run: the flagged contigs vs T. saginata (asm20 -c)", rel(p20_tsag), "fraction"))
    rows.append(dist_row("asm20_vs_tsag_identity", "calibration_tmul_size_matched_windows", tid,
                         "NEW run: 659 random T. multiceps genome windows, length-matched to the flagged contigs, vs "
                         "T. saginata (asm20 -c): identity between two Taenia species", rel(p20_tsag), "fraction"))
    rows.append(dist_row("asm20_vs_tsag_aligned_fraction", "calibration_tmul_size_matched_windows", taf,
                         "as above, aligned fraction", rel(p20_tsag), "fraction"))
    gsrc = rel(OUT / "dcan_single_copy_gene_copies.tsv")
    for gs, D_, defn, srcf in (
            ("tmul_single_copy_busco_metazoa_odb12", B, "T. multiceps proteins of metazoa_odb12 BUSCOs complete and single-copy "
             "in its gene set (compleasm 0.2.10 protein mode)", rel(BUSCO)),
            ("tmul_taeniid_single_copy_orthogroup", SC, "T. multiceps genes of OrthoFinder orthogroups with exactly one gene in "
             "each of the 7 Taeniidae gene sets", rel(OG_COUNTS))):
        rows.append(dict(metric="single_copy_proteins_tested", contig_class=gs, n=len(D_), unit="genes", definition=defn,
                         source=srcf))
        for lev, thr in (("found", FOUND_QCOV), ("complete", COMPLETE_QCOV)):
            for cls in ("flagged", "remaining"):
                sub = D_[D_[f"{cls}_best_qcov"] >= thr]
                rows.append(dict(metric=f"{gs}:{lev}_on_{cls}", contig_class=cls, n=int(len(sub)), unit="genes",
                                 definition=f"best miniprot 0.18 alignment on the {cls} contigs covers >= {thr:.0%} of the protein",
                                 source=gsrc))
                rows.append(dist_row(f"{gs}:{lev}_on_{cls}:aa_identity", cls, sub[f"{cls}_best_identity"],
                                     "amino-acid identity (miniprot Identity) of those best alignments", gsrc, "fraction"))
            both = D_[(D_.flagged_best_qcov >= thr) & (D_.remaining_best_qcov >= thr)]
            rows.append(dict(metric=f"{gs}:{lev}_on_both", contig_class="both", n=int(len(both)), unit="genes",
                             definition=f">= {thr:.0%} of the protein aligned on the flagged AND on the remaining contigs",
                             source=gsrc))
            rows.append(dict(metric=f"{gs}:{lev}_second_copy_lower_identity", contig_class="both",
                             n=int(D_[f"second_copy_{lev}"].sum()), unit="genes",
                             definition=f"of these, the copy on the remaining contigs is >= {LOWER_ID_PP * 100:.0f} percentage points "
                             "less identical to T. multiceps than the copy on the flagged contigs (= a taeniid copy on top of the "
                             "Dipylidium copy)", source=gsrc))
    for cls, D_ in (("flagged_tmul_derived", F), ("remaining", R)):
        rows.append(dict(metric="module10_OAF_member_loci", contig_class=cls, n=int(D_.n_OAF_member_loci.sum()), unit="loci",
                         definition="module-10 loci with family_class OAF_member", source=rel(LOCI)))
        rows.append(dict(metric="module10_oncA_like_loci", contig_class=cls, n=int(D_.n_oncA_like_loci.sum()), unit="loci",
                         definition="module-10 loci with family_class oncA_like", source=rel(LOCI)))
        rows.append(dict(metric="module10_other_loci", contig_class=cls, n=int(D_.n_other_module10_loci.sum()), unit="loci",
                         definition="other module-10 loci (none / generic FnIII / FnIII_ambiguous / family_associated_noFnIII)",
                         source=rel(LOCI)))
    rows.append(dict(metric="limitation", contig_class="all", definition="no read-depth check (D. caninum reads not "
                     "downloaded); no whole-assembly compleasm run (targeted miniprot design instead)", source=""))
    S = pd.DataFrame(rows, columns=["metric", "contig_class", "n", "median", "q1", "q3", "total", "unit", "definition", "source"])
    S.to_csv(OUT / "dcan_contamination_summary.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- NCBI accession list (owner action)
    N = F[["contig", "length", "gc", "asm10_tmul_aligned_frac", "asm10_tmul_identity", "asm20_tmul_aligned_frac",
           "asm20_tmul_identity", "n_OAF_member_loci", "n_oncA_like_loci"]].copy()
    N.insert(0, "assembly", ACCESSION)
    N["suggested_action"] = np.where(N.asm20_tmul_aligned_frac >= 0.9, "EXCLUDE (contig >= 90 % aligned to T. multiceps)",
                                     "REVIEW (50-90 % aligned; exclude or trim)")
    N["evidence"] = "minimap2 alignment to the T. multiceps genome; see dcan_contamination_summary.tsv"
    N.to_csv(OUT / "dcan_contaminant_contigs_for_ncbi.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- key numbers (append-friendly)
    def gk(metric, cls, col):
        r = S[(S.metric == metric) & (S.contig_class == cls)].iloc[0]
        return r[col]
    key = [
        ("dcan_contaminant_contigs_n", len(F), "D. caninum GCA_017562135.1 contigs flagged as T. multiceps sequence (module-10 rule, re-derived)"),
        ("dcan_contaminant_contigs_bp", int(F.length.sum()), "their total length (bp)"),
        ("dcan_contaminant_contigs_pct_assembly", round(100 * F.length.sum() / sum(len(v) for v in dc.values()), 2),
         "their share of the assembly length (%)"),
        ("dcan_contaminant_asm20_identity_tmul_median_iqr",
         f"{gk('asm20_vs_tmul_identity', 'flagged_tmul_derived', 'median'):.4f} ({gk('asm20_vs_tmul_identity', 'flagged_tmul_derived', 'q1'):.4f}-{gk('asm20_vs_tmul_identity', 'flagged_tmul_derived', 'q3'):.4f})",
         "identity of the flagged contigs to T. multiceps, minimap2 asm20 -c, median (IQR)"),
        ("dcan_contaminant_asm20_aligned_frac_tmul_median",
         gk("asm20_vs_tmul_aligned_fraction", "flagged_tmul_derived", "median"), "aligned fraction of the flagged contigs to T. multiceps (median)"),
        ("dcan_remaining_windows_aligned_frac_tmul_median_iqr",
         f"{gk('asm20_vs_tmul_aligned_fraction', 'remaining_size_matched_windows', 'median'):.4f} ({gk('asm20_vs_tmul_aligned_fraction', 'remaining_size_matched_windows', 'q1'):.4f}-{gk('asm20_vs_tmul_aligned_fraction', 'remaining_size_matched_windows', 'q3'):.4f})",
         "aligned fraction of 659 size-matched windows of the remaining D. caninum contigs to T. multiceps (asm20 -c), median (IQR)"),
        ("dcan_remaining_windows_identity_tmul_median",
         gk("asm20_vs_tmul_identity", "remaining_size_matched_windows", "median"),
         "identity of what aligns of those windows (median over windows with an alignment)"),
        ("dcan_remaining_windows_n_with_alignment", int(gk("asm20_vs_tmul_identity", "remaining_size_matched_windows", "n")),
         "number of the 659 windows with any asm20 alignment to T. multiceps"),
        ("tmul_vs_tsag_windows_identity_median_iqr",
         f"{gk('asm20_vs_tsag_identity', 'calibration_tmul_size_matched_windows', 'median'):.4f} ({gk('asm20_vs_tsag_identity', 'calibration_tmul_size_matched_windows', 'q1'):.4f}-{gk('asm20_vs_tsag_identity', 'calibration_tmul_size_matched_windows', 'q3'):.4f})",
         "calibration: identity of 659 size-matched T. multiceps windows to T. saginata (asm20 -c), median (IQR)"),
        ("dcan_contaminant_identity_tsag_median", gk("asm20_vs_tsag_identity", "flagged_tmul_derived", "median"),
         "identity of the flagged contigs to T. saginata (asm20 -c), median"),
        ("dcan_contaminant_gc_pooled", gk("gc_pooled", "flagged_tmul_derived", "median"), "pooled GC of the flagged contigs"),
        ("dcan_remaining_gc_pooled", gk("gc_pooled", "remaining", "median"), "pooled GC of the remaining contigs"),
        ("tmul_genome_gc_pooled", gk("gc_pooled", "T. multiceps genome (reference)", "median"), "pooled GC of the T. multiceps assembly"),
        ("dcan_contaminant_length_median", gk("contig_length", "flagged_tmul_derived", "median"), "median length of the flagged contigs (bp)"),
        ("dcan_remaining_length_median", gk("contig_length", "remaining", "median"), "median length of the remaining contigs (bp)"),
        ("dcan_busco_tested", len(B), "T. multiceps single-copy complete metazoa_odb12 BUSCO proteins aligned (miniprot)"),
        ("dcan_busco_complete_on_contaminant", int((B.flagged_best_qcov >= COMPLETE_QCOV).sum()),
         "of these, found complete (>= 90 % of the protein in one alignment) on the flagged contigs"),
        ("dcan_busco_complete_on_remaining", int((B.remaining_best_qcov >= COMPLETE_QCOV).sum()),
         "found complete on the remaining contigs"),
        ("dcan_busco_complete_identity_remaining_median", gk("tmul_single_copy_busco_metazoa_odb12:complete_on_remaining:aa_identity", "remaining", "median"),
         "median amino-acid identity of those complete alignments on the remaining contigs (D. caninum orthologues vs T. multiceps)"),
        ("dcan_scog_tested", len(SC), "T. multiceps genes single-copy in all 7 Taeniidae gene sets (OrthoFinder) aligned (miniprot)"),
        ("dcan_scog_found_on_contaminant", int((SC.flagged_best_qcov >= FOUND_QCOV).sum()),
         "of these, >= 50 % of the protein aligned on the flagged contigs"),
        ("dcan_scog_found_on_contaminant_identity_median", gk("tmul_taeniid_single_copy_orthogroup:found_on_flagged:aa_identity", "flagged", "median"),
         "their median amino-acid identity on the flagged contigs"),
        ("dcan_scog_second_copy", f"{int(SC.second_copy_found.sum())}/{int((SC.flagged_best_qcov >= FOUND_QCOV).sum())}",
         "genes found (>= 50 %) on the flagged contigs that are also found (>= 50 %) on the remaining contigs at >= 10 points lower identity / genes found on the flagged contigs"),
        ("dcan_scog_found_on_remaining_identity_median", gk("tmul_taeniid_single_copy_orthogroup:found_on_remaining:aa_identity", "remaining", "median"),
         "median amino-acid identity of the single-copy genes found (>= 50 %) on the remaining contigs"),
        ("dcan_contaminant_OAF_oncA_loci", f"{int(F.n_OAF_member_loci.sum())} OAF / {int(F.n_oncA_like_loci.sum())} oncA-like",
         "module-10 family loci on the flagged contigs"),
        ("dcan_remaining_OAF_oncA_loci", f"{int(R.n_OAF_member_loci.sum())} OAF / {int(R.n_oncA_like_loci.sum())} oncA-like",
         "module-10 family loci on the remaining contigs"),
    ]
    src = rel(OUT / "dcan_contamination_summary.tsv")
    old = pd.read_csv(KEYS, sep="\t", dtype=str) if KEYS.exists() else pd.DataFrame(columns=["name", "value", "definition", "source_file"])
    new = pd.DataFrame([dict(name=n, value=str(v), definition=d, source_file=src) for n, v, d in key])
    mine = old.source_file.astype(str).str.startswith("results/conservation/dcaninum_contamination/")   # rows written by this script
    pd.concat([old[~old.name.isin(new.name) & ~mine], new]).to_csv(KEYS, sep="\t", index=False)

    json.dump(dict(script=rel(__file__), seed=SEED, complete_qcov=COMPLETE_QCOV, lower_identity_points=LOWER_ID_PP,
                   minimap2=MM2.replace(_base, "$CONDA_BASE"), minimap2_version=tool_version(MM2),
                   miniprot=MPROT.replace(_base, "$CONDA_BASE"), miniprot_version=tool_version(MPROT),
                   minimap2_cmd="minimap2 -x asm20 -c -t 1 --secondary=no <target genome> <queries>",
                   miniprot_cmd="miniprot -t 1 --gff <flagged_659.fa | remaining_contigs.fa> <tmul_single_copy_busco.faa | tmul_taeniid_single_copy_og.faa>",
                   inputs={rel(p): md5(p) for p in (DCAN, FLAG_LIST, PAF10_TMUL, PAF10_TSAG, LOCI, BUSCO, TMUL_PROT)},
                   compleasm_tmul_summary=BUSCO_SUMMARY.read_text().strip().splitlines(),
                   runtimes_s=runtimes, total_s=round(time.time() - t_start, 1)),
              open(OUT / "run.json", "w"), indent=1)
    print(S.to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
