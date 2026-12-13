#!/usr/bin/env python
"""64_tmul_control_windows.py - single-copy control windows for the T. multiceps long-read unit count (Task 3).

Purpose: the assembly-independent unit count (65_tmul_pacbio_map.sh, stage 'probe') aligns every PacBio read to a
small probe set. To turn probe-aligned bases into a copy number, the same reads are aligned in the same run, with the
same command, to control windows of the same length (5,366 bp) centred on single-copy BUSCO genes; the copy number of
the unit = unit-probe bases / control-probe bases, and the spread of control_i / median(control) is the null.
Selection: compleasm (metazoa_odb12) 'Single' genes of T. multiceps (data/interpro/compleasm/tmul/full_table.tsv),
gene span from the WBPS19 GFF3; window = 5,366 bp centred on the gene midpoint; on the seven chromosomes LG1-LG7;
no N; > 1 Mb away from the 18K array (LG5:18.10-18.26 Mb) and from L357 (LG5:15.44 Mb); single hit in the assembly
(minimap2 -x asm20 -N 50 -p 0.1 against a prebuilt index ref/tmul.asm20.mmi: no second alignment of >= 500 columns); random order with seed 20261212, first 40 kept.
Inputs: data/interpro/compleasm/tmul/full_table.tsv; data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/*.gff3.gz;
        data/antigen_family/genomes/tmul.fa; data/reads/ref/tsol_wbps_mt.fa
Outputs: data/reads_xspecies/tmul_pacbio/ref/control_windows.tsv; data/reads_xspecies/tmul_pacbio/ref/probes.fa
         (tmul_unit_A1u2, tsol_unit_1-5363 and ctrl_<gene> windows)
Command: $(conda info --base)/envs/adhesome-reads/bin/python workflow/12_reads/64_tmul_control_windows.py
"""
from __future__ import annotations

import gzip
import importlib.util
import random
from pathlib import Path

spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

P = X.XDIR / "tmul_pacbio" / "ref"; P.mkdir(parents=True, exist_ok=True)
GFF = X.REPO / "data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz"
L = 5366
SEED = 20261212
N_KEEP = 40


def main():
    single = []
    for ln in open(X.REPO / "data/interpro/compleasm/tmul/full_table.tsv"):
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) > 2 and f[1] == "Single":
            single.append((f[0], f[2].split("|")[1]))
    genes = {}
    with gzip.open(GFF, "rt") as fh:
        for ln in fh:
            f = ln.split("\t")
            if len(f) > 8 and f[2] == "gene":
                gid = f[8].split("ID=gene:")[1].split(";")[0] if "ID=gene:" in f[8] else None
                if gid:
                    genes[gid] = (f[0], int(f[3]), int(f[4]), f[6])
    clen = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in open(str(X.TMUL) + ".fai")}
    cand = []
    for busco, gid in single:
        if gid not in genes:
            continue
        c, s, e, st = genes[gid]
        if not c.startswith("LG"):
            continue
        mid = (s + e) // 2
        ws, we = mid - L // 2, mid - L // 2 + L - 1
        if ws < 1 or we > clen[c]:
            continue
        if c == "LG5" and (abs(mid - 18180000) < 1_100_000 or abs(mid - 15444000) < 1_000_000):
            continue
        cand.append(dict(busco=busco, gene=gid, contig=c, gene_start=s, gene_end=e, win_start=ws, win_end=we))
    rnd = random.Random(SEED)
    rnd.shuffle(cand)
    keep, recs = [], []
    tmp = P / "tmp_ctrl.fa"
    idx = P / "tmul.asm20.mmi"
    if not idx.exists():
        X.run(["minimap2", "-x", "asm20", "-t", "2", "-d", idx, X.TMUL])
    for d in cand:
        if len(keep) >= N_KEEP:
            break
        seq = X.faidx(X.TMUL, f"{d['contig']}:{d['win_start']}-{d['win_end']}")
        if "N" in seq or len(seq) != L:
            continue
        X.write_fasta(tmp, [("w", seq)])
        hits = [h for h in X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "-N", "50", "-p", "0.1", "-t", "2", idx, tmp]))
                if h["alen"] >= 500]
        if len(hits) != 1:
            continue
        d["assembly_hits_ge500"] = len(hits)
        d["gc"] = round((seq.count("G") + seq.count("C")) / L, 4)
        keep.append(d)
        recs.append((f"ctrl_{d['gene']}", seq))
    tmp.unlink(missing_ok=True)
    c, s, e = X.TMUL_REF_UNIT
    unit = X.faidx(X.TMUL, f"{c}:{s}-{e}")
    tsol = X.faidx(X.TSOL_REF, f"{X.TSOL_CONTIG}:1-5363")
    X.write_fasta(P / "probes.fa", [("tmul_unit_A1u2", unit), ("tsol_unit_1-5363", tsol)] + recs)
    X.write_tsv(P / "control_windows.tsv", keep, list(keep[0].keys()))
    unit_gc = round((unit.count("G") + unit.count("C")) / len(unit), 4)
    print(f"{len(keep)} control windows written; unit GC {unit_gc}; control GC "
          f"{min(k['gc'] for k in keep)}-{max(k['gc'] for k in keep)}")


if __name__ == "__main__":
    main()
