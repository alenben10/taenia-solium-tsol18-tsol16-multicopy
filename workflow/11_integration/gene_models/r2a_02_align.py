#!/usr/bin/env python3
"""Round 2, evidence layer, step 2: family features, EST / published-record alignments to the four assemblies,
second pass for short unaligned query pieces.

1. Family features on tsol_wbps (round-1 tables): the 95 units (span of every candidate model + unit span) and the
   137 final-family loci (incl. loci without a row) -> data/gene_models_r2/regions.tsv.
2. ESTs examined: every T. solium EST (data/rnaseq/est/tsol_est.fa, 74,730) with any alignment of the existing
   genome-wide minimap2 PAF (data/rnaseq/est/tsol_est.minimap2.paf.gz, primary or secondary) within 1,000 bp of a
   family feature.
3. minimap2 -x splice -G 20000 -c --cs --secondary=yes -N 5 -t 1 (env adhesome-quant, same settings as the
   genome-wide EST run plus --cs) of those ESTs and of all 259 T. solium GenBank records against tsol_wbps, tsol_mex,
   tsol_hua and tsol_pun.
4. Second pass: query pieces >= 15 nt not covered by any primary alignment (ends and internal gaps) are searched with
   blastn -task blastn-short -word_size 11 -evalue 1 -dust no (BLAST+, env adhesome-reads; ESTs vs tsol_wbps,
   records vs all four assemblies). Pieces made of >= 80 % one base (poly-A) are not searched (listed).
5. Genome context of every alignment block and every BLAST hit (12 nt before / after the block and the block's first /
   last 12 nt, all in query orientation) for the splice-site check of the grading layer.
Outputs in data/gene_models_r2/ (alignments for all queries) and the family-relevant subset in the bundle
(r2a_04_bundle.py).
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

D = G.ROOT / "data/gene_models_r2"
ASM = {a: G.ROOT / f"data/antigen_family/genomes_tsol/{a}.fa" for a in L.ASSEMBLIES}
EST_FA = G.ROOT / "data/rnaseq/est/tsol_est.fa"
EST_PAF = G.ROOT / "data/rnaseq/est/tsol_est.minimap2.paf.gz"
EST_FLANK = 1000
ENV_MM2 = "adhesome-quant"
ENV_BLAST = "adhesome-reads"
ONE = {"OMP_NUM_THREADS": "1"}


def regions():
    U = G.read_tsv(G.OUT / "intermediate/units.tsv")
    MA = G.read_round1("intermediate/models_all.tsv")
    S = G.read_round1("model_selection.tsv")
    F = G.read_tsv(G.OUT / "intermediate/final_family_loci_status.tsv")
    loc2unit = {}
    for r in S.itertuples():
        for l in str(r.locus_ids).split(";"):
            loc2unit[l] = r.unit_id
    rows = []
    for u in U.itertuples():
        ms = [m for m in str(u.candidate_models).split(";") if m]
        sub = MA[MA.model_id.isin(ms) | (MA.unit_hint == u.unit_id)]
        lo = min([int(u.start)] + list(sub.span_start.astype(int)))
        hi = max([int(u.end)] + list(sub.span_end.astype(int)))
        rows.append(dict(feature_id=u.unit_id, kind="unit_" + u.row_type, contig=u.contig, start=lo, end=hi,
                         strand=u.strand, family_class=u.family_class, unit_id=u.unit_id))
    for f in F.itertuples():
        rows.append(dict(feature_id=f.locus, kind="locus_" + f.status, contig=f.contig, start=int(f.start),
                         end=int(f.end), strand=f.strand, family_class=f.family_class, unit_id=loc2unit.get(f.locus)))
    R = pd.DataFrame(rows)
    G.write_tsv(R, D / "regions.tsv", sort=["contig", "start", "end", "feature_id"])
    return R


def select_ests(R):
    feat = L.Features(R)
    keep = set()
    with L.open_any(EST_PAF) as fh:
        for line in fh:
            f = line.split("\t", 10)
            if feat.hit(f[5], int(f[7]) + 1, int(f[8]), EST_FLANK):
                keep.add(f[0])
    seqs = G.read_fasta(EST_FA)
    G.write_fasta({k: seqs[k] for k in sorted(keep)}, D / "est_family.fa")
    return sorted(keep)


def mm2(asm):
    out = D / f"align/queries_vs_{asm}.paf"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    q = D / "queries.fa"
    G.run_in_env(ENV_MM2, f"nice -n 10 minimap2 -x splice -G 20000 -c --cs --secondary=yes -N 5 -t 1 "
                          f"'{ASM[asm]}' '{q}' > '{out}.part' && mv '{out}.part' '{out}'",
                 extra_env=ONE, log=D / f"align/minimap2_{asm}.log")
    return out


def blastdb(asm):
    db = D / f"blastdb/{asm}"
    if not Path(str(db) + ".ndb").exists():
        db.parent.mkdir(parents=True, exist_ok=True)
        G.run_in_env(ENV_BLAST, f"nice -n 10 makeblastdb -in '{ASM[asm]}' -dbtype nucl -parse_seqids -out '{db}'",
                     extra_env=ONE, log=D / f"blastdb/makeblastdb_{asm}.log")
    return db


BL_COLS = ["piece_id", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
           "evalue", "bitscore", "slen"]


def blast(pieces_fa, asm):
    out = D / f"align/pieces_vs_{asm}.blast.tsv"
    if not out.exists():
        G.run_in_env(ENV_BLAST, f"nice -n 10 blastn -task blastn-short -word_size 11 -evalue 1 -dust no "
                                f"-max_target_seqs 20 -max_hsps 3 -num_threads 1 -query '{pieces_fa}' -db '{blastdb(asm)}' "
                                f"-outfmt '6 {' '.join(['qseqid'] + BL_COLS[1:])}' > '{out}.part' && mv '{out}.part' '{out}'",
                     extra_env=ONE, log=D / f"align/blast_{asm}.log")
    return out


def ctx(genome, contig, t1, t2, strand, n=12):
    """genome context in QUERY orientation: before, first, last, after (n nt each)."""
    if strand == "+":
        pre = genome.fetch(contig, t1 - n, t1 - 1)
        post = genome.fetch(contig, t2 + 1, t2 + n)
        first, last = genome.fetch(contig, t1, t1 + n - 1), genome.fetch(contig, t2 - n + 1, t2)
    else:
        pre = G.revcomp(genome.fetch(contig, t2 + 1, t2 + n))
        post = G.revcomp(genome.fetch(contig, t1 - n, t1 - 1))
        first, last = G.revcomp(genome.fetch(contig, t2 - n + 1, t2)), G.revcomp(genome.fetch(contig, t1, t1 + n - 1))
    return pre, first, last, post


def main():
    D.mkdir(parents=True, exist_ok=True)
    R = regions()
    ests = select_ests(R)
    est = G.read_fasta(D / "est_family.fa")
    rec = G.read_fasta(D / "records.fna")
    q = dict(est)
    q.update(rec)
    if not (D / "queries.fa").exists() or set(G.read_fasta(D / "queries.fa")) != set(q):
        G.write_fasta({k: q[k] for k in sorted(q)}, D / "queries.fa")
        for a in L.ASSEMBLIES:
            for p in (D / f"align/queries_vs_{a}.paf", D / f"align/pieces_vs_{a}.blast.tsv"):
                if p.exists():
                    p.unlink()
    print(f"{len(ests)} ESTs near family features, {len(rec)} GenBank records", file=sys.stderr)
    blocks, pieces = [], []
    for a in L.ASSEMBLIES:
        g = G.Genome(ASM[a])
        alns = L.read_paf(mm2(a), a)
        cover = {}
        for k, x in enumerate(alns):
            x["aln_id"] = f"{a}:{k}"
            for j, b in enumerate(sorted(L.blocks_of(x), key=lambda b: b["q1"])):
                pre, first, last, post = ctx(g, x["tname"], b["t1"], b["t2"], x["strand"])
                blocks.append(dict(query=x["qname"], qlen=x["qlen"], assembly=a, aln_id=x["aln_id"], tp=x.get("tp", "NA"),
                                   ts=x.get("ts", "NA"), mapq=x["mapq"], aln_ident=x["ident"], aln_q1=x["q1"],
                                   aln_q2=x["q2"], contig=x["tname"], contig_len=x["tlen"], strand=x["strand"],
                                   block_index_query=j + 1, q1=b["q1"], q2=b["q2"], t1=b["t1"], t2=b["t2"],
                                   block_ident=b["ident"], mism=b.get("mism"),
                                   genome_pre12=pre, block_first12=first, block_last12=last, genome_post12=post))
            if x.get("tp") == "P":
                cover.setdefault(x["qname"], []).append((x["q1"], x["q2"]))
        # unaligned pieces of every query (vs this assembly)
        for name in sorted(q):
            if a != "tsol_wbps" and name not in rec:
                continue
            L0 = len(q[name])
            iv = sorted(cover.get(name, []))
            gaps, pos = [], 1
            for s, e in iv:
                if s - pos >= L.MIN_PIECE:
                    gaps.append((pos, s - 1))
                pos = max(pos, e + 1)
            if L0 - pos + 1 >= L.MIN_PIECE:
                gaps.append((pos, L0))
            if not iv:
                continue        # unaligned queries are not pieces
            for s, e in gaps:
                seq = q[name][s - 1:e]
                top = max(seq.count(c) for c in "ACGT") / max(1, len(seq))
                side = "5p_end" if s == 1 else ("3p_end" if e == L0 else "internal")
                pieces.append(dict(piece_id=f"{name}|{a}|{s}-{e}", query=name, assembly=a, piece_q1=s, piece_q2=e,
                                   piece_len=e - s + 1, side=side, low_complexity=bool(top >= 0.8), seq=seq))
    B = pd.DataFrame(blocks)
    G.write_tsv(B, D / "alignment_blocks.tsv", sort=["query", "assembly", "aln_id", "block_index_query"])
    P = pd.DataFrame(pieces)
    hits = []
    for a in L.ASSEMBLIES:
        sub = P[(P.assembly == a) & ~P.low_complexity]
        fa = D / f"align/pieces_{a}.fa"
        body = {r.piece_id: r.seq for r in sub.itertuples()}
        old = G.read_fasta(fa) if fa.exists() else None
        if old != body:
            G.write_fasta(body, fa)
            o = D / f"align/pieces_vs_{a}.blast.tsv"
            if o.exists():
                o.unlink()
        if not body:
            continue
        g = G.Genome(ASM[a])
        H = pd.read_csv(blast(fa, a), sep="\t", names=BL_COLS)
        for h in H.itertuples():
            cname = next((x for x in str(h.sseqid).split("|") if x in g.idx), h.sseqid)
            s1, s2 = sorted((int(h.sstart), int(h.send)))
            st = "+" if int(h.send) >= int(h.sstart) else "-"
            pre, first, last, post = ctx(g, cname, s1, s2, st)
            hits.append(dict(piece_id=h.piece_id, assembly=a, contig=cname, contig_len=int(h.slen), t1=s1, t2=s2,
                             strand=st, pident=h.pident, length=int(h.length), mismatch=int(h.mismatch),
                             gapopen=int(h.gapopen), piece_qstart=int(h.qstart), piece_qend=int(h.qend),
                             evalue=h.evalue, bitscore=h.bitscore, genome_pre12=pre, hit_first12=first,
                             hit_last12=last, genome_post12=post))
    G.write_tsv(P.drop(columns=["seq"]).assign(seq=P.seq), D / "unaligned_pieces.tsv",
                sort=["query", "assembly", "piece_q1"])
    G.write_tsv(pd.DataFrame(hits), D / "piece_hits.tsv", sort=["piece_id", "assembly", "contig", "t1", "t2", "strand"])
    print(f"{len(B)} blocks, {len(P)} pieces, {len(hits)} piece hits", file=sys.stderr)


if __name__ == "__main__":
    main()
