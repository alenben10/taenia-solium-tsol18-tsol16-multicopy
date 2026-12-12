"""Shared helpers for the independent locus-caller benchmarks (gene models, curated loci, miniprot).

Coordinates are 1-based closed intervals throughout (GFF3 / loci.tsv convention).
"""
from __future__ import annotations

import gzip
import json
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd

LEN_CLASSES = ("<90", "90-150", ">150")
FLAG_COLS = ("low_complexity", "mito_contig", "self_only", "repeat_like")


def opn(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def len_class(n: int) -> str:
    """CDS-exon length class (nt): <90, 90-150 (inclusive), >150."""
    return "<90" if n < 90 else ("90-150" if n <= 150 else ">150")


def parse_segs(s) -> list[tuple[int, int]]:
    out = []
    if not isinstance(s, str):
        return out
    for t in s.split(","):
        t = t.strip()
        if "-" in t:
            a, b = t.split("-")[:2]
            out.append((int(a), int(b)))
    return out


def merge(ivs) -> list[tuple[int, int]]:
    out: list[list[int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(a, b) for a, b in out]


def overlap_bp(a, b) -> int:
    """bases shared by two lists of intervals (each merged + sorted)."""
    i = j = n = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s <= e:
            n += e - s + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def total_bp(ivs) -> int:
    return sum(e - s + 1 for s, e in ivs)


def read_list(path) -> set[str]:
    if not path or str(path) == "none" or not Path(path).exists():
        return set()
    return {ln.split()[0] for ln in opn(path) if ln.strip() and not ln.startswith("#")}


def read_gff(path, keep_contigs=None, repeats=True):
    """protein-coding genes with the CDS of their longest-CDS transcript.

    returns genes: dict gene_id(no 'gene:' prefix) -> dict(contig,start,end,strand,biotype,transcript,cds[(s,e)...]),
            rep: dict contig -> merged repeat_region intervals (repeatmasker features of the GFF3)
    """
    genes, tx2gene, cds = {}, {}, defaultdict(list)
    rep = defaultdict(list)
    with opn(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if keep_contigs is not None and f[0] not in keep_contigs:
                continue
            t = f[2]
            if t == "repeat_region":
                if repeats:
                    rep[f[0]].append((int(f[3]), int(f[4])))
                continue
            if t not in ("gene", "mRNA", "transcript", "CDS"):
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if t == "gene":
                gid = a["ID"].replace("gene:", "")
                genes[gid] = dict(gene_id=gid, contig=f[0], start=int(f[3]), end=int(f[4]), strand=f[6],
                                  biotype=a.get("biotype", ""), description=unquote(a.get("description", "")))
            elif t in ("mRNA", "transcript"):
                tx2gene[a["ID"]] = a.get("Parent", "").replace("gene:", "")
            else:
                for p in a.get("Parent", "").split(","):
                    cds[p].append((int(f[3]), int(f[4])))
    best = {}
    for tx, ivs in cds.items():
        g = tx2gene.get(tx, tx.replace("transcript:", ""))
        m = merge(ivs)
        if g not in best or total_bp(m) > total_bp(best[g][1]):
            best[g] = (tx, m)
    out = {}
    for g, (tx, m) in best.items():
        if g in genes:
            d = dict(genes[g])
            d["transcript"] = tx.replace("transcript:", "")
            d["cds"] = m
            d["cds_bp"] = total_bp(m)
            out[g] = d
    return out, {c: merge(v) for c, v in rep.items()}


def exon_rows(gene: dict):
    """CDS exons of a gene in transcript order, with position (first/last/internal/single) and length class."""
    cds = gene["cds"] if gene["strand"] == "+" else list(reversed(gene["cds"]))
    n = len(cds)
    rows = []
    for i, (s, e) in enumerate(cds):
        pos = "single" if n == 1 else ("first" if i == 0 else ("last" if i == n - 1 else "internal"))
        rows.append(dict(gene_id=gene["gene_id"], exon_rank=i + 1, n_exons=n, exon_start=s, exon_end=e, length=e - s + 1,
                         len_class=len_class(e - s + 1), position=pos))
    return rows


def load_loci(loci_dir: Path, prefix: str) -> pd.DataFrame:
    """validation/<prefix>_loci_final.tsv if present (has clean / high_confidence_v0..v2), else loci_annotated.tsv."""
    cands = [Path(loci_dir) / "validation" / f"{prefix}_loci_final.tsv", Path(loci_dir) / f"{prefix}.loci_final.tsv",
             Path(loci_dir) / f"{prefix}.loci_annotated.tsv"]  # 2nd = production layout (data/loci/<ds>/)
    src = next(c for c in cands if c.exists())
    L = pd.read_csv(src, sep="\t", low_memory=False)
    return prepare_loci(L), str(src)


def as_bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1"])


def prepare_loci(L: pd.DataFrame) -> pd.DataFrame:
    L = L.copy()
    for c in FLAG_COLS + ("frame_shift_or_stop", "partial_at_contig_edge"):
        if c in L:
            L[c] = as_bool(L[c])
        else:
            L[c] = False
    L["clean"] = ~L[list(FLAG_COLS)].any(axis=1)
    missing = []
    for v in ("v0", "v1", "v2"):
        c = f"high_confidence_{v}"
        if c in L:
            L[c] = as_bool(L[c])
        elif v == "v0" and "high_confidence" in L:  # original validate_loci (07_run): its single rule is v0
            L[c] = as_bool(L["high_confidence"])
            missing.append(f"{c}=high_confidence(original rule)")
        else:
            L[c] = False
            missing.append(f"{c}=unavailable(False)")
    L.attrs["hc_note"] = ";".join(missing)
    L["segs"] = [merge(parse_segs(s)) or [(int(a), int(b))] for s, a, b in zip(L.segments, L.start, L.end)]
    return L


LOCUS_SETS = ("all", "clean", "hc_v0", "hc_v1", "hc_v2")


def locus_mask(L: pd.DataFrame, name: str) -> pd.Series:
    if name == "all":
        return pd.Series(True, index=L.index)
    if name == "clean":
        return L.clean
    return L[f"high_confidence_{name.split('_')[1]}"].astype(bool)


def overlap_index(genes: dict, L: pd.DataFrame):
    """same-strand CDS overlap (locus aligned segments vs gene CDS, >= 1 nt) and opposite-strand overlaps.

    returns gene_loci: gene -> {locus_id: bp}, locus_genes: locus -> {gene: bp},
            anti: locus -> {gene: bp} (opposite strand CDS), foot: gene -> {locus_id} (same-strand footprint overlap of
            gene span and locus span, CDS or not)
    """
    by = defaultdict(list)
    for g in genes.values():
        by[g["contig"]].append(g)
    for c in by:
        by[c].sort(key=lambda g: g["start"])
    gene_loci, locus_genes, anti, foot = defaultdict(dict), defaultdict(dict), defaultdict(dict), defaultdict(set)
    for r in L[["locus_id", "contig", "start", "end", "strand", "segs"]].itertuples(index=False):
        for g in by.get(r.contig, ()):
            if g["start"] > r.end:
                break
            if g["end"] < r.start:
                continue
            bp = overlap_bp(r.segs, g["cds"])
            if g["strand"] == r.strand:
                foot[g["gene_id"]].add(r.locus_id)
                if bp > 0:
                    gene_loci[g["gene_id"]][r.locus_id] = bp
                    locus_genes[r.locus_id][g["gene_id"]] = bp
            elif bp > 0:
                anti[r.locus_id][g["gene_id"]] = bp
    return gene_loci, locus_genes, anti, foot


def qdist(x, prefix=""):
    x = pd.Series(x, dtype=float).dropna()
    if not len(x):
        return {f"{prefix}n": 0}
    return {f"{prefix}n": len(x), f"{prefix}median": float(x.median()), f"{prefix}q25": float(x.quantile(.25)),
            f"{prefix}q75": float(x.quantile(.75)), f"{prefix}q90": float(x.quantile(.9)), f"{prefix}mean": round(float(x.mean()), 2)}


def frac_le(x, t):
    x = pd.Series(x, dtype=float).dropna()
    return round(float((x.abs() <= t).mean()), 4) if len(x) else np.nan


def read_params(loci_dir: Path, prefix: str) -> dict:
    p = Path(loci_dir) / f"{prefix}.params.json"
    if not p.exists():
        return {}
    j = json.load(open(p))
    d = dict(j.get("params", {}))
    d["anchor_mode"] = j.get("anchor_mode", d.get("anchor_mode", "evalue"))
    return d


def read_fasta(path, keep=None) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with opn(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None and (keep is None or name in keep):
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif keep is None or name in keep:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        seqs[name] = "".join(buf)
    return seqs


TE_RX = re.compile(r"reverse transcriptase|transposase|transposon|transposable|retrotranspos|integrase|\bgag\b|pol polyprotein|"
                   r"RNase H|endonuclease.?reverse|LINE-1|\bORF2\b|piggyBac|tigger|mariner|helitron|\bDDE\b|Pao retro|"
                   r"jerky|crack|pogo|harbinger|zinc knuckle", re.I)
# Pfam accessions typical of TE proteins (RT, integrase, transposases, RNase H, retrotransposon gag/peptidase)
TE_PFAM = {"PF00078", "PF07727", "PF00665", "PF13683", "PF00075", "PF13456", "PF03184", "PF05699", "PF13359", "PF01359",
           "PF02992", "PF03732", "PF00098", "PF13976", "PF17921", "PF03221", "PF04827", "PF13358", "PF01498", "PF14529",
           "PF05380", "PF03564", "PF13966", "PF13650", "PF09337", "PF17919", "PF17917", "PF13843"}
