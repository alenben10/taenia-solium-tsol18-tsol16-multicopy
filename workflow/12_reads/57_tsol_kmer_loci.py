#!/usr/bin/env python
"""57: mapping-free 25-mer copy number of EVERY final T. solium family locus (round 2, S1-03 a), on the estimator of the
cross-species table (70-72), so that T. solium (species tag `tsol`) can be put beside T. multiceps / saginata / asiatica.

Steps (repo root):
  prepare   targets + target 25-mers + assembly counts           -> data/reads/r2_kmer/tsol25/{targets.tsv, kmers.tsv.gz,
                                                                    targets.fa, asm.counts}
  count     jellyfish 2.3.1 count -m 25 -C -t 1 --if targets.fa over the fastp-trimmed reads on disk (both mates +
            orphans) of SRR524725, SRR646564 (30 M-pair subsample), SRR650708 (30 M-pair subsample), streamed with zcat
            -> data/reads/r2_kmer/tsol25/<RUN>.counts.gz, <RUN>.stream_stats.tsv.  The 454 runs are NOT counted: 454
            homopolymer indels break 25-mers (README_r2_locus.md: 454 reads unusable for k-mer counting).
  count_extra  (only for runs counted before the oncA-like CDS / O186 targets were added: SRR646564, SRR650708)
            counts the 1,493 added 25-mers and merges them into <RUN>.counts.gz
  analyse   per-run estimator = 72_xsp_kmer_copy_number.per_run (imported; identical code), family dosage =
            72.dosage (identical code), plus the depth ratios of 55 beside every k-mer estimate.
Targets (all from the WBPS19 assembly + NC_004022.1 = data/reads/ref/tsol_wbps_mt.fa, the mapping reference):
  * baseline/null: CDS union of the 678 complete single-copy BUSCO metazoa_odb10 genes (targets.tsv class busco10_single,
    CDS_union; the depth module's baseline set; the cross-species table used compleasm odb12 'Single' genes of each
    species - a T. solium odb12 sensitivity row is written too, class busco12_cds, not used for the baseline);
  * family: the 88 OAF and 38 oncA-like loci of the frozen membership (workflow/lib/family_membership.loci, freeze1):
    'span' (locus start-end) and 'CDS' (model_exons; ORF for ORF-only loci);
  * named: TSOL18 unit body contig_01408:1-4609 (README_r2_copy_number.md), whole read-defined unit 1-5363, downstream
    flank 5365-18098; TSOL16 contig_02541 (whole contig); Tso31 / TSO45-type loci are family loci (named_type column);
  * controls: ~1,200 candidate random 2-kb windows (seed 20261212; contigs >= 50 kb; no N; no WBPS soft-masked repeat
    base; >= 5 kb from any locus of the frozen locus table incl. non-members); 72 keeps the first 500 in random order
    whose 25-mers are >= 90 % assembly-unique (the 'no repeat base' rule is an addition to the cross-species rule);
    mitochondrion NC_004022.1; rDNA unit pathogen_TSM_scaffold_02185 (18S + 5.8S + 28S; rdna_units.tsv).
Outputs (results/read_based/): r2_kmer_copy_number_loci.tsv (72 columns + depth beside), r2_kmer_vs_depth_summary.tsv,
         r2_family_dosage_kmer_all_species.tsv (rows of r2_xsp_family_dosage.tsv copied + tsol rows), r2_kmer_qc_tsol.tsv
Command: nice -n 10 python workflow/12_reads/57_tsol_kmer_loci.py prepare|count|analyse [--runs ...]
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import random
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def _load(name, fn):
    s = importlib.util.spec_from_file_location(name, HERE / fn)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


cn = _load("cn", "79_xsp_cn_common.py")
sys.path.insert(0, str(REPO / "workflow" / "lib"))
import family_membership as fm  # noqa: E402

KD = REPO / "data/reads/r2_kmer/tsol25"
RES = REPO / "results/read_based"
REF = REPO / "data/reads/ref/tsol_wbps_mt.fa"
TRIM = REPO / "data/reads/trimmed"
RUNS = ["SRR646564", "SRR650708", "SRR524725"]
SEED = 20261212
N_CAND = 1200
WIN = 2000
MITO = "NC_004022.1"
RDNA_UNIT = "pathogen_TSM_scaffold_02185"
NAMED_LOCI = {"tsol_wbps:L050": "TSOL18", "tsol_wbps:L079": "TSOL16", "tsol_wbps:L012": "Tso31",
              "tsol_wbps:L013": "Tso31-like", "tsol_wbps:L111": "Tso31-like", "tsol_wbps:L011": "TSO45-type",
              "tsol_wbps:L014": "TSO45-type", "tsol_wbps:L047": "TSO45-type", "tsol_wbps:L119": "TSO45-type",
              "tsol_wbps:O185": "TSO45-type", "tsol_wbps:O186": "TSO45-type"}


def log(*a):
    print(time.strftime("%H:%M:%S"), "[57]", *a, file=sys.stderr, flush=True)


def fasta_dict(path):
    import pysam
    return pysam.FastaFile(str(path))


# ------------------------------------------------------------------------------------------------ prepare
def prepare():
    KD.mkdir(parents=True, exist_ok=True)
    fa = fasta_dict(REF)
    clen = {c: fa.get_reference_length(c) for c in fa.references}
    T = pd.read_csv(RES / "targets.tsv", sep="\t", low_memory=False,
                    usecols=["target_id", "class", "contig", "parent", "feature_type", "blocks"])
    rows = []
    for cls, tc in (("busco10_single", "busco_cds"), ("busco12_single", "busco12_cds")):
        b = T[(T["class"] == cls) & (T.feature_type == "CDS_union")]
        for r in b.itertuples():
            bl = [(a + 1, e) for a, e in (tuple(map(int, x.split("-"))) for x in r.blocks.split(";"))]
            rows.append(dict(target_id=f"BUSCO|{r.parent}" if tc == "busco_cds" else f"BUSCO12|{r.parent}",
                             target_class=tc, feature="CDS", named_type="", locus=r.parent, contig=r.contig, strand=".",
                             blocks=cn.blocks_str(bl), note=f"{cls} CDS union (targets.tsv)"))
    L = fm.loci("tsol_wbps")
    fam = L[L.in_OAF | L.in_oncA_like].copy()
    log(f"frozen membership {fm.freeze_id()}: {int(fam.in_OAF.sum())} OAF, {int(fam.in_oncA_like.sum())} oncA-like loci")
    AL = pd.read_csv(REPO / "data/antigen_family/loci/all_loci.tsv", sep="\t", usecols=["locus", "exons"])
    AL = AL.drop_duplicates("locus").set_index("locus").exons
    for r in fam.itertuples():
        cls = "OAF_member" if r.in_OAF else "oncA_like"
        base = dict(target_class=cls, named_type=NAMED_LOCI.get(r.locus, ""), locus=r.locus, contig=r.contig,
                    strand=r.strand, note=f"contig_edge={r.contig_edge}; architecture={r.architecture}; "
                                           f"completeness={r.completeness}; source={r.source}")
        rows.append(dict(base, target_id=f"LOCUS|{r.locus}|span", feature="span", blocks=f"{int(r.start)}-{int(r.end)}"))
        # CDS: frozen model_exons (OAF); the oncA-like loci have none there -> the model of the same locus id in
        # data/antigen_family/loci/all_loci.tsv (as 55_dosage_final_loci.py)
        exs = r.model_exons if isinstance(r.model_exons, str) and r.model_exons else AL.get(r.locus, "")
        if isinstance(exs, str) and exs:
            bl = cn.merge_blocks([tuple(map(int, x.split("-"))) for x in exs.split(",")])
            rows.append(dict(base, target_id=f"LOCUS|{r.locus}|CDS", feature="CDS", blocks=cn.blocks_str(bl)))
    # named regions (not loci)
    for tid, c, s, e, note in (
            ("NAMED|TSOL18_unit_body", "pathogen_TSM_contig_01408", 1, 4609,
             "TSOL18 unit body contig_01408:1-4609 (README_r2_copy_number.md; excludes the partial unit ends)"),
            ("NAMED|TSOL18_unit_1-5363", "pathogen_TSM_contig_01408", 1, 5363, "read-defined TSOL18 unit 1-5363"),
            ("NAMED|TSOL18_flank_5365-18098", "pathogen_TSM_contig_01408", 5365, 18098, "TSOL18 downstream flank"),
            ("NAMED|TSOL16_contig_02541", "pathogen_TSM_contig_02541", 1, clen["pathogen_TSM_contig_02541"],
             "whole TSOL16 contig")):
        rows.append(dict(target_id=tid, target_class="named_region", feature="segment",
                         named_type="TSOL18" if "TSOL18" in tid else "TSOL16", locus=tid.split("|")[1], contig=c,
                         strand="+", blocks=f"{s}-{e}", note=note))
    o186 = L[L.locus == "tsol_wbps:O186"]
    for r in o186.itertuples():   # TSO45-type ORF in multi-mapping group with L119 / O185; not a final family member
        rows.append(dict(target_id="NAMED|TSO45-type_O186_span", target_class="named_region", feature="segment",
                         named_type="TSO45-type", locus=r.locus, contig=r.contig, strand=r.strand,
                         blocks=f"{int(r.start)}-{int(r.end)}", note=f"O186 span; count_class {r.count_class} (not a final member)"))
    rows.append(dict(target_id=f"MITO|{MITO}", target_class="mito", feature="contig", named_type="", locus=MITO,
                     contig=MITO, strand="+", blocks=f"1-{clen[MITO]}", note="NC_004022.1 (mapping reference)"))
    rows.append(dict(target_id=f"RDNA|{RDNA_UNIT}", target_class="rDNA", feature="contig", named_type="", locus=RDNA_UNIT,
                     contig=RDNA_UNIT, strand="+", blocks=f"1-{clen[RDNA_UNIT]}",
                     note="rDNA unit contig (18S + 5.8S + 28S; rdna_units.tsv)"))
    # random 2-kb windows, no N, no repeat-masked base, >= 5 kb from any frozen locus
    Lall = fm.loci("tsol_wbps", include_supplement=True)
    excl = {}
    for r in Lall.itertuples():
        excl.setdefault(r.contig, []).append((int(r.start) - 5000, int(r.end) + 5000))
    for c, s, e in (("pathogen_TSM_contig_01408", 1, clen["pathogen_TSM_contig_01408"]),
                    ("pathogen_TSM_contig_02541", 1, clen["pathogen_TSM_contig_02541"])):
        excl.setdefault(c, []).append((s - 5000, e + 5000))
    off = pd.read_csv(REPO / "data/reads/targets/genome_offsets.tsv", sep="\t").set_index("contig").offset.to_dict()
    rmask = np.load(REPO / "data/reads/targets/repeat_mask.npy", mmap_mode="r")
    contigs = [(c, l) for c, l in clen.items() if l >= 50000 and c != MITO]
    tot = sum(l for _, l in contigs)
    rng = random.Random(SEED)
    n = tries = 0
    while n < N_CAND and tries < 200 * N_CAND:
        tries += 1
        x = rng.randrange(tot)
        for c, l in contigs:
            if x < l:
                break
            x -= l
        s = x + 1
        e = s + WIN - 1
        if e > l or any(a <= e and s <= b for a, b in excl.get(c, [])):
            continue
        seq = fa.fetch(c, s - 1, e).upper()
        if "N" in seq or rmask[off[c] + s - 1: off[c] + e].any():
            continue
        n += 1
        excl.setdefault(c, []).append((s, e))
        rows.append(dict(target_id=f"RANDWIN|{n:04d}|{c}:{s}-{e}", target_class="random_window", feature="window",
                         named_type="", locus=f"w{n:04d}", contig=c, strand="+", blocks=f"{s}-{e}",
                         note=f"random order {n}"))
    log(f"{n} random candidate windows ({tries} tries)")
    TT = pd.DataFrame(rows)
    TT.insert(1, "species", "tsol")
    for c in ("unit_q_start", "unit_q_end"):
        TT[c] = pd.NA
    TT["ref_unit"] = False
    lens, gcs, dends, kmrows = [], [], [], []
    for r in TT.itertuples():
        bl = cn.parse_blocks(r.blocks)
        seq = "".join(fa.fetch(r.contig, s - 1, e) for s, e in bl).upper()
        lens.append(sum(e - s + 1 for s, e in bl))
        gcs.append(cn.gc_frac(seq))
        dends.append(min(bl[0][0] - 1, clen[r.contig] - bl[-1][1]))
        for o, km in cn.kmers(seq):
            kmrows.append((r.target_id, o, km))
    TT["length"] = lens
    TT["gc"] = gcs
    TT["contig_len"] = TT.contig.map(clen)
    TT["dist_to_contig_end"] = dends
    TT["at_scaffold_end"] = (TT.dist_to_contig_end < 2000) | TT.note.astype(str).str.contains("contig_edge=True")
    TT.to_csv(KD / "targets.tsv", sep="\t", index=False)
    KM = pd.DataFrame(kmrows, columns=["target_id", "offset0", "kmer"])
    KM.to_csv(KD / "kmers.tsv.gz", sep="\t", index=False, compression="gzip")
    u = KM.kmer.unique()
    if (KD / "targets.fa").exists() and not (KD / "targets_v1.fa").exists():
        (KD / "targets.fa").rename(KD / "targets_v1.fa")   # list the first counts were made with (see count_extra)
    with open(KD / "targets.fa", "w") as fh:
        for i, k in enumerate(u):
            fh.write(f">{i}\n{k}\n")
    log(f"{len(TT)} targets, {len(KM)} k-mer rows, {len(u)} distinct canonical 25-mers")
    j = cn.tool("jellyfish")
    size = max(4_000_000, int(len(u) * 1.5))
    cmd = (f"set -o pipefail; nice -n 10 {j} count -m 25 -C -s {size} -t 1 --if {KD / 'targets.fa'} "
           f"-o {KD / 'asm.jf'} {REF} && {j} dump -c {KD / 'asm.jf'} > {KD / 'asm.counts.tmp'} && "
           f"mv {KD / 'asm.counts.tmp'} {KD / 'asm.counts'} && rm -f {KD / 'asm.jf'}")
    subprocess.run(["bash", "-c", cmd], check=True)
    log("assembly counts written")


# ------------------------------------------------------------------------------------------------ count
def count(runs):
    j = cn.tool("jellyfish")
    nt = sum(1 for ln in open(KD / "targets.fa") if ln.startswith(">"))
    for run in runs:
        out = KD / f"{run}.counts.gz"
        if out.exists() and (KD / f"{run}.stream_stats.tsv").exists():
            log(f"{run}: counts exist, skipped")
            continue
        files = [TRIM / f"{run}_1.fastq.gz", TRIM / f"{run}_2.fastq.gz", TRIM / f"{run}_unpaired.fastq.gz"]
        t0 = time.time()
        log(f"{run}: counting {nt} target 25-mers in {[f.name for f in files]}")
        cmd = ("set -o pipefail; nice -n 10 zcat " + " ".join(str(f) for f in files) +
               f" | tee >(nice -n 10 awk 'NR%4==2{{n++; b+=length($0)}} END{{printf \"%d\\t%d\\n\", n, b}}' > {KD / (run + '.stream.tmp')})"
               f" | nice -n 10 {j} count -m 25 -C -s {2 * nt} -t 1 --if {KD / 'targets.fa'} -o {KD / (run + '.jf')} /dev/stdin"
               f" && sleep 2 && nice -n 10 {j} dump -c -L 1 {KD / (run + '.jf')} | gzip -c > {KD / (run + '.counts.gz.tmp')}"
               f" && mv {KD / (run + '.counts.gz.tmp')} {out} && rm -f {KD / (run + '.jf')}")
        subprocess.run(["bash", "-c", cmd], check=True)
        n, b = open(KD / f"{run}.stream.tmp").read().split()
        (KD / f"{run}.stream.tmp").unlink()
        with open(KD / f"{run}.stream_stats.tsv", "w") as fh:
            fh.write(f"run\treads\tbases\tseconds\n{run}\t{n}\t{b}\t{int(time.time() - t0)}\n")
        log(f"{run}: done in {time.time() - t0:.0f}s, {n} reads {b} bases")


def count_extra(runs):
    """runs counted with targets_v1.fa (before the 38 oncA-like CDS and O186 were added): count only the added 25-mers
    (targets.fa minus targets_v1.fa) in the same reads and merge them into <RUN>.counts.gz (v1 dump kept as
    <RUN>.counts_v1.gz). Exact: the two k-mer sets are disjoint, and a k-mer's count does not depend on the list.
    Resumable / atomic (rewritten after the 17:53 restart): every file is written to *.tmp and renamed; the streamed
    reads and bases are counted again and must equal <RUN>.stream_stats.tsv; <RUN>.counts_extra.done marks success."""
    j = cn.tool("jellyfish")
    v1 = {ln.strip() for ln in open(KD / "targets_v1.fa") if not ln.startswith(">")}
    new = [ln.strip() for ln in open(KD / "targets.fa") if not ln.startswith(">") and ln.strip() not in v1]
    tmpfa = KD / "targets_extra.fa.tmp"
    with open(tmpfa, "w") as fh:
        for i, k in enumerate(new):
            fh.write(f">{i}\n{k}\n")
    tmpfa.rename(KD / "targets_extra.fa")
    log(f"{len(new)} added 25-mers")
    for run in runs:
        done = KD / f"{run}.counts_extra.done"
        if done.exists():
            log(f"{run}: extra counts already merged ({done.read_text().strip()})")
            continue
        files = " ".join(str(TRIM / f"{run}_{x}.fastq.gz") for x in ("1", "2", "unpaired"))
        st = KD / f"{run}.extra_stream.tmp"
        cmd = (f"set -o pipefail; nice -n 10 zcat {files} | tee >(nice -n 10 awk 'NR%4==2{{n++; b+=length($0)}} END{{printf \"%d\\t%d\\n\", n, b}}' > {st})"
               f" | nice -n 10 {j} count -m 25 -C -s {max(100000, 4 * len(new))} "
               f"-t 1 --if {KD / 'targets_extra.fa'} -o {KD / (run + '.extra.jf')} /dev/stdin && sleep 2 && nice -n 10 {j} dump -c -L 1 "
               f"{KD / (run + '.extra.jf')} > {KD / (run + '.extra.counts.tmp')} && rm -f {KD / (run + '.extra.jf')}")
        t0 = time.time()
        subprocess.run(["bash", "-c", cmd], check=True)
        n, b = open(st).read().split()
        ref = pd.read_csv(KD / f"{run}.stream_stats.tsv", sep="\t").iloc[0]
        if (int(n), int(b)) != (int(ref.reads), int(ref.bases)):
            raise SystemExit(f"{run}: extra pass streamed {n} reads / {b} bases, first pass {ref.reads} / {ref.bases}")
        st.unlink()
        (KD / f"{run}.extra.counts.tmp").rename(KD / f"{run}.extra.counts")
        if not (KD / f"{run}.counts_v1.gz").exists():
            subprocess.run(["cp", "-p", str(KD / f"{run}.counts.gz"), str(KD / f"{run}.counts_v1.gz.tmp")], check=True)
            (KD / f"{run}.counts_v1.gz.tmp").rename(KD / f"{run}.counts_v1.gz")
        tmp = KD / f"{run}.counts.gz.tmp"
        with gzip.open(tmp, "wt") as out:
            with gzip.open(KD / f"{run}.counts_v1.gz", "rt") as fh:
                for ln in fh:
                    out.write(ln)
            for ln in open(KD / f"{run}.extra.counts"):
                out.write(ln)
        subprocess.run(["gzip", "-t", str(tmp)], check=True)
        tmp.rename(KD / f"{run}.counts.gz")
        done.write_text(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} reads {n} bases {b} extra_kmers {len(new)}\n")
        log(f"{run}: extra counts merged in {time.time() - t0:.0f}s (streamed {n} reads, {b} bases = first pass)")


# ------------------------------------------------------------------------------------------------ analyse
def manifest_trimmed(runs):
    """expected reads/bases of the streamed trimmed files = fastp after_filtering (pairs) + orphan file (counted)."""
    man = {}
    for r in runs:
        d = json.load(open(REPO / f"data/reads/fastp/{r}.fastp.json"))
        af = d["summary"]["after_filtering"]
        man[r] = dict(platform=dict(SRR524725="Illumina GA IIx", SRR646564="Illumina HiSeq 2000",
                                    SRR650708="Illumina HiSeq 2000")[r],
                      fastp_reads=int(af["total_reads"]), fastp_bases=int(af["total_bases"]))
    return man


def analyse(runs):
    m72 = _load("m72", "72_xsp_kmer_copy_number.py")
    m72.cn.kdir = lambda sp: KD          # read this module's files, never data/reads_xspecies
    m72.cn.SPECIES["tsol"] = dict(name="Taenia solium", runs=RUNS)
    man0 = manifest_trimmed(runs)
    # Q1 for trimmed reads: streamed reads >= fastp paired output (the orphan file adds reads); the expected values
    # given to 72 are the streamed ones when streamed >= fastp output, so Q1 tests only that nothing was lost.
    man = {}
    for r in runs:
        st = pd.read_csv(KD / f"{r}.stream_stats.tsv", sep="\t").iloc[0]
        ok = int(st.reads) >= man0[r]["fastp_reads"] and int(st.bases) >= man0[r]["fastp_bases"]
        man[r] = dict(platform=man0[r]["platform"], spots=int(st.reads) // 2 if ok else -1,
                      bases=int(st.bases) if ok else -1)
        if int(st.reads) % 2:  # odd number of streamed reads (orphans): 72 compares 2 x spots
            man[r]["spots"] = int(st.reads) / 2
    T, KM, uniq = m72.prepare("tsol")
    fam = T[T.target_class.isin(["OAF_member", "oncA_like"]) & (T.feature == "span")]
    fam_gc = (float(np.percentile(fam.gc, 5)), float(np.percentile(fam.gc, 95)))
    rng = np.random.default_rng(cn.SEED)
    QC, LOC, DOS, KMS = [], [], [], {}
    for run in runs:
        qc, P, KMr, nulls = m72.per_run("tsol", run, T, KM, uniq, man, fam_gc)
        qc["platform"] = man0[run]["platform"]
        qc["reads_expected"] = f">= {man0[run]['fastp_reads']} (fastp paired output; orphans streamed too)"
        qc["bases_expected"] = f">= {man0[run]['fastp_bases']}"
        QC.append(qc)
        log(f"{run}: baseline {qc['baseline_kmer_count']}, gene null {qc['gene_null_q2_5']:.2f}-{qc['gene_null_q97_5']:.2f},"
            f" windows {qc['window_null_q2_5']:.2f}-{qc['window_null_q97_5']:.2f}, GC fold "
            f"{qc['gc_fold_change_over_family_gc_range']:.2f}, usable {qc['usable']} ({qc['qc_fail']})")
        LOC.append(P)
        KMS[run] = (KMr, nulls)
        for cls in ("OAF_member", "oncA_like"):
            for ex in (False, True):
                d = m72.dosage("tsol", run, T, KMr, P, cls, ex, nulls["gene"], rng)
                if d:
                    d["run_usable"] = qc["usable"]
                    d["tsol_reference_dosage"] = "this table: T. solium is the species itself (depth: r2_family_loci_depth_summary.tsv)"
                    DOS.append(d)
        # architecture subsets (OAF only): OAF_only architecture vs mixed (same estimator, same null)
        arch = T.note.astype(str).str.extract(r"architecture=([^;]+)")[0]
        for sub, keep in (("OAF_only architecture", arch.eq("OAF_only")),
                          ("mixed architecture (OAF + generic FnIII / + unassigned)", arch.isin(["OAF_plus_generic_FnIII", "OAF_only_plus_unassigned"]))):
            Tsub = T[(T.target_class != "OAF_member") | keep]
            d = m72.dosage("tsol", run, Tsub, KMr, P[P.target_id.isin(Tsub.target_id)], "OAF_member", False, nulls["gene"], rng)
            if d:
                d["subset"] = sub
                d["run_usable"] = qc["usable"]
                d["tsol_reference_dosage"] = "architecture subset (tsol only)"
                DOS.append(d)
    Lr = pd.concat(LOC)
    usable_runs = [q_["run"] for q_ in QC if q_["usable"]]
    calls = m72.species_calls(Lr, usable_runs)
    Lr["call_species"] = Lr.target_id.map(calls).fillna("NA")
    Lr["usable_runs"] = ",".join(usable_runs) if usable_runs else "none"
    return QC, Lr, DOS, T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["prepare", "count", "count_extra", "analyse"])
    ap.add_argument("--runs", nargs="*", default=RUNS)
    a = ap.parse_args()
    if a.step == "prepare":
        prepare()
    elif a.step == "count":
        count(a.runs)
    elif a.step == "count_extra":
        count_extra(a.runs)
    else:
        QC, Lr, DOS, T = analyse(a.runs)
        write_outputs(QC, Lr, DOS, T)


def depth_beside(L):
    """depth ratio of the same target and library: final loci from 55 (r2_family_loci_depth.tsv; CDS -> CDS_union,
    span -> gene_span), named regions from the depth arrays (16_cross_library.region_ratio: window-scale GC curve),
    mito / rDNA raw ratios over the same contig (copy_number_cross_library.tsv control rows: raw, GC outside the fit)"""
    D = pd.read_csv(RES / "r2_family_loci_depth.tsv", sep="\t", low_memory=False)
    D["feature"] = D.feature_type.map({"CDS_union": "CDS", "gene_span": "span"})
    D = D.set_index(["sample_id", "locus", "feature"])
    out = {c: [] for c in ("depth_ratio", "depth_null_lo", "depth_null_hi", "depth_source")}
    c16 = _load("c16", "16_cross_library.py")
    dc = _load("dc", "19_depth_common.py")
    fai = pd.read_csv(REPO / "data/reads/targets/genome_offsets.tsv", sep="\t")
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t")
    curves = pd.read_csv(RES / "gc_bias_curves.tsv", sep="\t")
    codes = None
    X = pd.read_csv(RES / "copy_number_cross_library.tsv", sep="\t", low_memory=False).set_index("target_id")
    ctl = {"MITO|NC_004022.1": [i for i in X.index if i.startswith("MITO")],
           f"RDNA|{RDNA_UNIT}": [i for i in X.index if RDNA_UNIT in i]}
    for r in L.itertuples():
        k = (r.run, r.locus, r.feature)
        if r.target_class in ("OAF_member", "oncA_like") and k in D.index:
            d = D.loc[k]
            out["depth_ratio"].append(d.norm_all_gc); out["depth_null_lo"].append(d.null_all_lo)
            out["depth_null_hi"].append(d.null_all_hi); out["depth_source"].append("55 (r2_family_loci_depth.tsv)")
        elif r.target_class == "named_region":
            if codes is None:
                codes, _ = dc.load_concat(dc.REF)
            s, e = cn.parse_blocks(r.blocks)[0]
            rg, _, _ = c16.region_ratio(r.run, r.contig, s - 1, e, fai, base, curves, codes)
            out["depth_ratio"].append(rg); out["depth_null_lo"].append(np.nan); out["depth_null_hi"].append(np.nan)
            out["depth_source"].append("depth arrays, window-scale GC curve (16_cross_library.region_ratio)")
        elif r.target_id in ctl and ctl[r.target_id]:
            t = ctl[r.target_id][0]
            out["depth_ratio"].append(float(X.loc[t, f"ratio_{r.run}"])); out["depth_null_lo"].append(np.nan)
            out["depth_null_hi"].append(np.nan); out["depth_source"].append(f"copy_number_cross_library.tsv {t} (raw)")
        else:
            for c in ("depth_ratio", "depth_null_lo", "depth_null_hi"):
                out[c].append(np.nan)
            out["depth_source"].append("")
    for c, v in out.items():
        L[c] = v
    return L


def reason(r):
    rs = []
    if isinstance(r.mmg90, str) and r.mmg90:
        rs.append(f"multi-mapping group {r.mmg90} (depth shares reads among members; k-mers count all copies)")
    if r.n_unique < 100:
        rs.append(f"few assembly-unique 25-mers ({int(r.n_unique)}); estimate = read copies per assembled copy")
    elif r.frac_unique < 0.5:
        rs.append(f"mostly multi-copy in the assembly (frac_unique {r.frac_unique:.2f})")
    if r.repeat_frac >= 0.5:
        rs.append(f"repeat-annotated (repeat_frac {r.repeat_frac:.2f})")
    if r.run == "SRR524725" and r.gc >= 0.5:
        rs.append("GC-rich target in the GA IIx library (GC-linked excess)")
    if str(r.at_scaffold_end) == "True":
        rs.append("at a scaffold end")
    return "; ".join(rs) if rs else "none of the listed causes"


def write_outputs(QC, Lr, DOS, T):
    Q = pd.DataFrame(QC)
    Q.insert(0, "note", "T. solium trimmed reads (fastp) on disk; SRR646564 / SRR650708 = 30 M-pair subsamples; baseline "
                       "= BUSCO odb10 single-copy CDS (the depth module's set; the cross-species rows used odb12); 454 "
                       "runs not counted (homopolymer indels)")
    Q.to_csv(RES / "r2_kmer_qc_tsol.tsv", sep="\t", index=False, float_format="%.4g")
    L = Lr[~Lr.target_class.isin(["random_window", "busco_cds", "busco12_cds"])].copy()
    # depth attributes for the comparison
    S = pd.read_csv(RES / "r2_family_loci_depth_summary.tsv", sep="\t", low_memory=False)
    S["feature"] = S.feature_type.map({"CDS_union": "CDS", "gene_span": "span"})
    S = S.set_index(["locus", "feature"])
    idx = pd.MultiIndex.from_frame(L[["locus", "feature"]])
    L["mmg90"] = S.mmg90.reindex(idx).fillna("").values
    L["repeat_frac"] = S.repeat_frac.reindex(idx).values
    L["architecture"] = L.note.astype(str).str.extract(r"architecture=([^;]+)")[0].fillna("")
    L = depth_beside(L)
    hk = (np.log2(L.null_hi) - np.log2(L.null_lo)) / 2
    hd = (np.log2(L.depth_null_hi) - np.log2(L.depth_null_lo)) / 2
    L["combined_null_halfwidth_log2"] = np.sqrt(hk ** 2 + hd.fillna(hk) ** 2)   # named regions/controls: k-mer null twice
    L["log2_kmer_over_depth"] = np.log2(L.estimate / L.depth_ratio)
    L["kmer_vs_depth_discordant"] = (L.log2_kmer_over_depth.abs() > L.combined_null_halfwidth_log2) & L.depth_ratio.notna() \
        & np.isfinite(L.log2_kmer_over_depth)
    L["discordance_likely_reason"] = [reason(r) if d else "" for r, d in zip(L.itertuples(), L.kmer_vs_depth_discordant)]
    L["repeat_frac"] = L.repeat_frac.fillna(-1)
    # the 41 columns of r2_xsp_kmer_copy_number_loci.tsv in its order (the two tables concatenate row-wise), then the
    # T. solium-only columns (depth beside, discordance)
    xsp_cols = list(pd.read_csv(RES / "r2_xsp_kmer_copy_number_loci.tsv", sep="\t", nrows=0).columns)
    extra = ["architecture", "mmg90", "repeat_frac", "depth_ratio", "depth_null_lo", "depth_null_hi", "depth_source",
             "log2_kmer_over_depth", "combined_null_halfwidth_log2", "kmer_vs_depth_discordant",
             "discordance_likely_reason"]
    missing = [c for c in xsp_cols if c not in L.columns]
    if missing:
        raise SystemExit(f"columns of the cross-species table missing here: {missing}")
    cols = xsp_cols + extra
    L["repeat_frac"] = L.repeat_frac.replace(-1, np.nan)
    L[cols].to_csv(RES / "r2_kmer_copy_number_loci.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
    # ---------------- agreement summary per library x class x feature ----------------
    from scipy.stats import spearmanr
    rows = []
    fam = L[L.target_class.isin(["OAF_member", "oncA_like"]) & L.depth_ratio.notna() & np.isfinite(L.estimate)]
    for run in sorted(L.run.unique()):
        for feat in ("CDS", "span"):
            for cls, sub in (("all final family loci", fam), ("OAF", fam[fam.target_class == "OAF_member"]),
                             ("oncA-like", fam[fam.target_class == "oncA_like"]),
                             ("family loci outside multi-mapping groups", fam[fam.mmg90 == ""])):
                x = sub[(sub.run == run) & (sub.feature == feat) & (sub.estimate > 0) & (sub.depth_ratio > 0)]
                z = sub[(sub.run == run) & (sub.feature == feat) & ~((sub.estimate > 0) & (sub.depth_ratio > 0))]
                zb = z[(z.estimate.fillna(0) < 0.3) & (z.depth_ratio.fillna(0) < 0.3)]
                if len(x) < 3:
                    continue
                q = x.estimate / x.depth_ratio
                d = x[x.kmer_vs_depth_discordant]
                rows.append(dict(run=run, feature=feat, locus_set=cls, n_loci=len(x),
                                 n_zero_not_compared=len(z), n_below_0_3_by_both_methods=len(zb),
                                 zero_loci="; ".join(f"{r.locus} k {r.estimate:.2f} / d {r.depth_ratio:.2f}" for r in z.itertuples()),
                                 median_kmer_over_depth=float(q.median()),
                                 q25_kmer_over_depth=float(q.quantile(.25)), q75_kmer_over_depth=float(q.quantile(.75)),
                                 spearman_rho=float(spearmanr(x.estimate, x.depth_ratio)[0]),
                                 pearson_r_log2=float(np.corrcoef(np.log2(x.estimate), np.log2(x.depth_ratio))[0, 1]),
                                 n_discordant=len(d), frac_discordant=len(d) / len(x),
                                 n_discordant_kmer_higher=int((d.log2_kmer_over_depth > 0).sum()),
                                 discordant_loci="; ".join(f"{r.locus} k {r.estimate:.2f} / d {r.depth_ratio:.2f} [{r.discordance_likely_reason}]"
                                                          for r in d.sort_values("log2_kmer_over_depth").itertuples()),
                                 note="correlations are effect sizes (no p); discordant = |log2(k-mer / depth)| > "
                                      "sqrt(h_k^2 + h_d^2), h = half-width of each method's 95 % single-copy null in log2"))
    oth = L[~L.target_class.isin(["OAF_member", "oncA_like"])]
    for r in oth.itertuples():
        rows.append(dict(run=r.run, feature=r.feature, locus_set=f"{r.target_class}: {r.target_id}", n_loci=1,
                         median_kmer_over_depth=r.estimate / r.depth_ratio if r.depth_ratio and np.isfinite(r.depth_ratio) else np.nan,
                         kmer_estimate=r.estimate, kmer_copies_all_kmers=r.copies_all_kmers, depth_ratio=r.depth_ratio,
                         kmer_interval=f"{r.interval_lo:.2f}-{r.interval_hi:.2f}",
                         note=f"estimator: {r.estimator}; depth: {r.depth_source}"))
    pd.DataFrame(rows).to_csv(RES / "r2_kmer_vs_depth_summary.tsv", sep="\t", index=False, float_format="%.4g")
    # ---------------- family dosage on the cross-species estimator ----------------
    X = pd.read_csv(RES / "r2_xsp_family_dosage.tsv", sep="\t")
    Dt = pd.DataFrame(DOS)
    Dt["species"] = "tsol"
    Dt["note_tsol"] = ("T. solium: 25-mers in the fastp-trimmed reads on disk (SRR646564, SRR650708 = 30 M-pair "
                       "subsamples; SRR524725 all reads); baseline BUSCO odb10; final frozen loci "
                       f"({fm.freeze_id()}); spans = locus start-end of the frozen table")
    out = pd.concat([X.assign(note_tsol=""), Dt], ignore_index=True)
    out.to_csv(RES / "r2_family_dosage_kmer_all_species.tsv", sep="\t", index=False, float_format="%.4g", na_rep="NA")
    log("written r2_kmer_copy_number_loci.tsv, r2_kmer_vs_depth_summary.tsv, r2_family_dosage_kmer_all_species.tsv, "
        "r2_kmer_qc_tsol.tsv")


if __name__ == "__main__":
    main()
