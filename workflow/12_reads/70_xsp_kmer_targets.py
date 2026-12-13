#!/usr/bin/env python
"""70: target sequences and target 25-mers for the cross-species k-mer copy number (round 2, S1-16 / S2-06 / S1-04).

For one species (tmul / tsag / tasi) builds, from the WBPS19 assembly of that species only:
  * BUSCO baseline: CDS blocks (WBPS19 GFF3) of every compleasm metazoa_odb12 'Single' gene
    (data/interpro/compleasm/<sp>/full_table.tsv; compleasm was run in protein mode, column 3 = species|gene|transcript;
    the transcript's CDS from the GFF3 are used).  Which of their 25-mers occur exactly once in the assembly is decided
    in 72 from the assembly counts made here.
  * family loci: every locus of results/antigen_family/locus_membership_r1.tsv with tag = <sp> and family_class
    OAF_member or oncA_like -> target 'span' (start-end) and, where results/antigen_family/family_loci.tsv has exons
    for the locus, target 'CDS' (exon blocks).  named_type_call (18K, 16K, 45W_d1/d2, Tso31_d1/d2) is carried.
  * the 18K unit: T. multiceps unit copies A1-1..A2-1, X1..X5 of r2_xsp_18K_tmul_units.tsv, the J segments, the
    spacer and the array-only part of the unit (reference-unit positions 173-1253, carried by array units only);
    T. saginata / T. asiatica: every minimap2 hit of the T. multiceps reference unit (probe tmul_refunit) and of the
    T. solium flank (probe tsol_flank) in r2_xsp_18K_unit_hits.tsv.  One unit copy per species is the reference unit
    for the per-position profile (tmul A1-2; tsag / tasi the only unit-length hit).
  * tsag / tasi only: every 25-mer of the published 18K GenBank records (data/reads_xspecies/tsag/genbank/
    tsa18_records.fa, written by 75 'records'; k-mer rows 'TSA18REC|<accession>' in kmers.tsv.gz, not in targets.tsv).
  * controls: 1,200 candidate random 2-kb windows (seed 20261212; contigs >= 50 kb; no N; >= 5 kb from any locus of
    locus_membership_r1 and from 18K hits; 72 keeps the first 500 in random order whose 25-mers are >= 90 % unique in
    the assembly); the mitochondrial genome (tmul: contig TMC_372_mitochondrion; tsag / tasi: contigs aligned by the
    T. solium mitogenome NC_004022.1, minimap2 -x asm20, >= 2 kb aligned); rDNA (the three best minimap2 -x asm20
    hits >= 1 kb of the T. solium contigs carrying 18S and 28S in rdna_units.tsv).
Then counts every target 25-mer in the assembly: jellyfish 2.3.1 count -m 25 -C -t 1 --if targets.fa <genome>.
Inputs : data/antigen_family/genomes/<sp>.fa; data/interpro/compleasm/<sp>/full_table.tsv; WBPS19 GFF3 of <sp>;
         results/antigen_family/locus_membership_r1.tsv, family_loci.tsv; results/read_based/r2_xsp_18K_unit_hits.tsv,
         r2_xsp_18K_tmul_units.tsv, rdna_units.tsv; data/reads/ref/tsol_wbps_mt.fa (mito / rDNA probes only)
Outputs: data/reads_xspecies/<sp>/kmer/targets.tsv (one row per target), kmers.tsv.gz (target_id, offset0 in
         genome orientation, canonical 25-mer), targets.fa (distinct canonical 25-mers), asm.counts (k-mer, count in
         the assembly)
Command (repo root): nice -n 10 python workflow/12_reads/70_xsp_kmer_targets.py <sp>    (~2-5 min per species)
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import random
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam

_s = importlib.util.spec_from_file_location("cn", Path(__file__).with_name("79_xsp_cn_common.py"))
cn = importlib.util.module_from_spec(_s)
_s.loader.exec_module(cn)

N_CAND = 1200
WIN = 2000


def log(*a):
    print("[70]", *a, file=sys.stderr, flush=True)


def busco_targets(sp, cfg, fa):
    cds = cn.gff_cds(cfg["gff"])
    rows = []
    n_single = n_missing = 0
    for ln in open(cfg["compleasm"]):
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 3 or f[1] != "Single":
            continue
        n_single += 1
        tx = f[2].split("|")[2]
        if tx not in cds:
            n_missing += 1
            continue
        c, st, bl = cds[tx]
        bl = cn.merge_blocks(bl)
        rows.append(dict(target_id=f"BUSCO|{f[0]}|{tx}", target_class="busco_cds", feature="CDS", named_type="",
                         locus=f[0], contig=c, strand=st, blocks=cn.blocks_str(bl), note=f"compleasm score {f[3]}"))
    log(f"{sp}: {n_single} compleasm Single genes, {n_missing} without CDS in the GFF3, {len(rows)} BUSCO targets")
    return rows


def locus_targets(sp):
    L = pd.read_csv(cn.LOCI, sep="\t")
    L = L[(L.tag == sp) & (L.family_class.isin(["OAF_member", "oncA_like"]))]
    F = pd.read_csv(cn.FAMLOCI, sep="\t", usecols=["locus", "assembly_tag", "exons", "n_exons"])
    F = F[F.assembly_tag == sp].set_index("locus")
    rows = []
    for _, r in L.iterrows():
        nt = r.named_type_call if isinstance(r.named_type_call, str) and r.named_type_call != "NA" else ""
        base = dict(target_class=r.family_class, named_type=nt, locus=r.locus, contig=r.contig, strand=r.strand,
                    note=f"contig_edge={r.contig_edge}")
        rows.append(dict(base, target_id=f"LOCUS|{r.locus}|span", feature="span",
                         blocks=f"{int(r.start)}-{int(r.end)}"))
        if r.locus in F.index and isinstance(F.loc[r.locus, "exons"], str):
            bl = cn.merge_blocks([tuple(map(int, b.split("-"))) for b in F.loc[r.locus, "exons"].split(",")])
            rows.append(dict(base, target_id=f"LOCUS|{r.locus}|CDS", feature="CDS", blocks=cn.blocks_str(bl)))
    log(f"{sp}: {len(L)} OAF/oncA-like loci, {sum(1 for x in rows if x['feature'] == 'CDS')} with CDS")
    return rows, L


def unit_targets(sp):
    rows = []
    if sp == "tmul":
        U = pd.read_csv(cn.TMUL_UNITS, sep="\t", comment="#")
        for _, r in U.iterrows():
            rows.append(dict(target_id=f"UNIT18|{r.unit_id}", target_class="18K_unit_copy", feature="unit",
                             named_type="18K", locus=r.unit_id, contig=r.contig, strand=r.strand,
                             blocks=f"{int(r.aln_start)}-{int(r.aln_end)}", unit_q_start=int(r.refunit_q_start),
                             unit_q_end=int(r.refunit_q_end), ref_unit=(r.unit_id == "A1-2"),
                             note=f"{r.group}; complete={r.complete}"))
        a = 18184033
        extra = [("UNIT18ARRAYONLY|refunit_173-1253", "18K_array_only", "LG5", a + 172, a + 1252, "+",
                  "reference-unit positions 173-1253 of A1-2: in the assembly carried by array units only "
                  "(A1-1..A1-5, A2-2..A2-5 = 9 copies; X1/X5 start at 1254, X4 at 3755, A2-1 at 1476; X3 is 0.909 identical)"),
                 ("J18|J_arm1", "18K_J_segment", "LG5", 18205497, 18210544, "+", "J segment after arm 1"),
                 ("J18|J_arm2", "18K_J_segment", "LG5", 18229660, 18234753, "-", "J segment before arm 2"),
                 ("J18|J_left", "18K_J_segment", "LG5", 18172122, 18177140, "-", "J segment left of X4"),
                 ("SPACER18|arm1_to_gap1", "18K_spacer", "LG5", 18210545, 18229559, "+",
                  "spacer between J_arm1 and gap run 1 (PacBio depth 0.50)"),
                 ("FLANK18|LG5:18210259-18221957", "18K_flank", "LG5", 18210259, 18221957, "+",
                  "T. solium flank homolog after arm 1")]
        for tid, cl, c, s, e, st, note in extra:
            rows.append(dict(target_id=tid, target_class=cl, feature="segment", named_type="18K", locus=tid.split("|")[1],
                             contig=c, strand=st, blocks=f"{s}-{e}", note=note))
    else:
        H = pd.read_csv(cn.UNIT_HITS, sep="\t", comment="#")
        H = H[(H.genome == sp) & H.method.str.startswith("minimap2")]
        for _, r in H[H.probe == "tmul_refunit"].iterrows():
            uid = f"{r.contig}:{int(r.t_start)}-{int(r.t_end)}{r.strand}"
            rows.append(dict(target_id=f"UNIT18|{uid}", target_class="18K_unit_copy", feature="unit", named_type="18K",
                             locus=uid, contig=r.contig, strand=r.strand, blocks=f"{int(r.t_start)}-{int(r.t_end)}",
                             unit_q_start=int(r.q_start), unit_q_end=int(r.q_end),
                             ref_unit=str(r.unit_class).startswith("unit-length"),
                             note=f"{r.unit_class}; identity to tmul unit {r.identity}; dist to contig ends "
                                  f"{r.dist_to_contig_start}/{r.dist_to_contig_end}"))
        seen = set()
        for _, r in H[H.probe == "tsol_flank"].iterrows():
            uid = f"{r.contig}:{int(r.t_start)}-{int(r.t_end)}{r.strand}"
            if uid in seen:
                continue
            seen.add(uid)
            rows.append(dict(target_id=f"FLANK18|{uid}", target_class="18K_flank", feature="segment", named_type="18K",
                             locus=uid, contig=r.contig, strand=r.strand, blocks=f"{int(r.t_start)}-{int(r.t_end)}",
                             note=f"T. solium flank {int(r.q_start)}-{int(r.q_end)}; identity {r.identity}"))
    return rows


def paf_hits(query_fa, genome_fa, min_len):
    out = cn.run([cn.tool("minimap2"), "-x", "asm20", "-t", "1", "-N", "20", "-p", "0.3", "--secondary=yes",
                  str(genome_fa), str(query_fa)])
    hits = []
    for ln in out.splitlines():
        f = ln.split("\t")
        if int(f[10]) >= min_len:
            hits.append(dict(q=f[0], c=f[5], s=int(f[7]) + 1, e=int(f[8]), st=f[4], alen=int(f[10]),
                             ident=int(f[9]) / int(f[10]), clen=int(f[6])))
    return hits


def control_targets(sp, cfg, fa, L, unit_rows, tmp):
    rows = []
    # mitochondrion
    if cfg["mito"]:
        c = cfg["mito"]
        rows.append(dict(target_id=f"MITO|{c}", target_class="mito", feature="contig", named_type="", locus=c,
                         contig=c, strand="+", blocks=f"1-{fa.get_reference_length(c)}", note="annotated mitochondrion"))
    else:
        tsol = pysam.FastaFile(str(cn.TSOL_MT))
        q = tmp / "tsol_mito.fa"
        q.write_text(">NC_004022.1\n" + tsol.fetch("NC_004022.1") + "\n")
        hits = [h for h in paf_hits(q, cfg["fa"], 2000)]
        for h in hits:
            rows.append(dict(target_id=f"MITO|{h['c']}:{h['s']}-{h['e']}", target_class="mito", feature="segment",
                             named_type="", locus=h["c"], contig=h["c"], strand=h["st"], blocks=f"{h['s']}-{h['e']}",
                             note=f"T. solium NC_004022.1 hit, {h['alen']} columns, identity {h['ident']:.3f}"))
        log(f"{sp}: mito hits {len(hits)}")
    # rDNA
    rd = pd.read_csv(cn.RDNA_TSOL, sep="\t")
    rd = rd[(rd.has_18S.astype(str) == "True") & (rd.has_28S.astype(str) == "True")]
    tsol = pysam.FastaFile(str(cn.TSOL_MT))
    q = tmp / "tsol_rdna.fa"
    with open(q, "w") as fh:
        for c in rd.contig:
            fh.write(f">{c}\n{tsol.fetch(c)}\n")
    hits = sorted(paf_hits(q, cfg["fa"], 1000), key=lambda h: -h["alen"] * h["ident"])
    kept = []
    for h in hits:
        if any(h["c"] == k["c"] and h["s"] <= k["e"] and h["e"] >= k["s"] for k in kept):
            continue
        kept.append(h)
        if len(kept) == 3:
            break
    for h in kept:
        rows.append(dict(target_id=f"RDNA|{h['c']}:{h['s']}-{h['e']}", target_class="rDNA", feature="segment",
                         named_type="", locus=h["c"], contig=h["c"], strand=h["st"], blocks=f"{h['s']}-{h['e']}",
                         note=f"T. solium rDNA contig {h['q']} hit, {h['alen']} columns, identity {h['ident']:.3f}"))
    log(f"{sp}: rDNA targets {len(kept)} (of {len(hits)} hits)")
    # random windows
    Lall = pd.read_csv(cn.LOCI, sep="\t", usecols=["tag", "contig", "start", "end"])
    Lall = Lall[Lall.tag == sp]
    excl = {}
    for _, r in Lall.iterrows():
        excl.setdefault(r.contig, []).append((int(r.start) - 5000, int(r.end) + 5000))
    for r in unit_rows:
        a, e = cn.parse_blocks(r["blocks"])[0]
        excl.setdefault(r["contig"], []).append((a - 5000, e + 5000))
    contigs = [(c, fa.get_reference_length(c)) for c in fa.references if fa.get_reference_length(c) >= 50000
               and c != cfg["mito"]]
    tot = sum(l for _, l in contigs)
    rng = random.Random(cn.SEED)
    n = tries = 0
    while n < N_CAND and tries < 100 * N_CAND:
        tries += 1
        x = rng.randrange(tot)
        for c, l in contigs:
            if x < l:
                break
            x -= l
        s = x + 1
        e = s + WIN - 1
        if e > l:
            continue
        if any(a <= e and s <= b for a, b in excl.get(c, [])):
            continue
        seq = fa.fetch(c, s - 1, e).upper()
        if "N" in seq:
            continue
        n += 1
        excl.setdefault(c, []).append((s, e))
        rows.append(dict(target_id=f"RANDWIN|{n:04d}|{c}:{s}-{e}", target_class="random_window", feature="window",
                         named_type="", locus=f"w{n:04d}", contig=c, strand="+", blocks=f"{s}-{e}",
                         note=f"random order {n}"))
    log(f"{sp}: {n} random candidate windows")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("species", choices=list(cn.SPECIES))
    ap.add_argument("--skip-asm-count", action="store_true")
    a = ap.parse_args()
    sp = a.species
    cfg = cn.SPECIES[sp]
    K = cn.kdir(sp)
    tmp = K / "tmp"
    tmp.mkdir(exist_ok=True)
    fa = pysam.FastaFile(str(cfg["fa"]))
    rows = busco_targets(sp, cfg, fa)
    lrows, L = locus_targets(sp)
    rows += lrows
    urows = unit_targets(sp)
    rows += urows
    rows += control_targets(sp, cfg, fa, L, urows, tmp)
    T = pd.DataFrame(rows)
    # published 18K (TSA18 / HP6) GenBank records as extra k-mer targets (75 'records' writes the FASTA); they are not
    # assembly sequence, so they are kept apart (class published_record) and used only by 75 (form-specific k-mers)
    rec_fa = cn.XDIR / "tsag" / "genbank" / "tsa18_records.fa"
    recseq = {}
    if sp in ("tsag", "tasi") and rec_fa.exists():
        name = None
        for ln in open(rec_fa):
            if ln.startswith(">"):
                name = ln[1:].split()[0]
                recseq[name] = ""
            else:
                recseq[name] += ln.strip().upper()
    T.insert(1, "species", sp)
    for c in ("unit_q_start", "unit_q_end"):
        if c not in T:
            T[c] = pd.NA
    T["ref_unit"] = T.get("ref_unit", False).fillna(False).astype(bool)
    clen = {c: fa.get_reference_length(c) for c in fa.references}
    lens, gcs, dends, kmrows = [], [], [], []
    for acc, sq in recseq.items():
        for off, km in cn.kmers(sq):
            kmrows.append((f"TSA18REC|{acc}", off, km))
    for _, r in T.iterrows():
        bl = cn.parse_blocks(r.blocks)
        seq = "".join(fa.fetch(r.contig, s - 1, e) for s, e in bl).upper()
        lens.append(sum(e - s + 1 for s, e in bl))
        gcs.append(cn.gc_frac(seq))
        dends.append(min(bl[0][0] - 1, clen[r.contig] - bl[-1][1]))
        for off, km in cn.kmers(seq):
            kmrows.append((r.target_id, off, km))
    T["length"] = lens
    T["gc"] = gcs
    T["contig_len"] = T.contig.map(clen)
    T["dist_to_contig_end"] = dends
    edge_note = T.note.astype(str).str.contains("contig_edge=True")
    T["at_scaffold_end"] = (T.dist_to_contig_end < 2000) | edge_note
    T.to_csv(K / "targets.tsv", sep="\t", index=False)
    KM = pd.DataFrame(kmrows, columns=["target_id", "offset0", "kmer"])
    KM.to_csv(K / "kmers.tsv.gz", sep="\t", index=False, compression="gzip")
    u = KM.kmer.unique()
    with open(K / "targets.fa", "w") as fh:
        for i, k in enumerate(u):
            fh.write(f">{i}\n{k}\n")
    log(f"{sp}: {len(T)} targets, {len(KM)} k-mer rows, {len(u)} distinct canonical 25-mers")
    if not a.skip_asm_count:
        j = cn.tool("jellyfish")
        size = max(4_000_000, int(len(u) * 1.5))
        out = K / "asm.jf"
        cmd = (f"set -o pipefail; nice -n 10 {j} count -m {cn.K} -C -s {size} -t 1 --if {K / 'targets.fa'} "
               f"-o {out} {cfg['fa']} && {j} dump -c {out} > {K / 'asm.counts.tmp'} && "
               f"mv {K / 'asm.counts.tmp'} {K / 'asm.counts'} && rm -f {out}")
        subprocess.run(["bash", "-c", cmd], check=True)
        log(f"{sp}: assembly counts written")


if __name__ == "__main__":
    main()
