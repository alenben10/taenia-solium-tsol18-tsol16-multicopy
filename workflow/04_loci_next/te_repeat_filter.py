#!/usr/bin/env python3
"""Repeat / transposon filter for novel loci (R1-30): evidence columns, te_class and novel_locus_filter.

Evidence per locus (all computed here, one CPU thread):
 (a) TE Pfam domain on the translated locus (from <ds>.locus_pfam.tsv of locus_domains.py) and in the
     +-2 kb flanks (six-frame translation of each flank scanned with the TE HMM subset only, --cut_ga);
 (b) TE Pfam domains / TE description keywords among the top-k supporting targets (chains.tsv +
     library metadata `pfam`, `protein_name`), as a fraction of the top-k;
 (c) genomic copy number of the locus exonic sequence: blastn (megablast, word 16) of the concatenated
     exonic segments against the own genome; distinct placements (HSPs clustered per contig/strand within
     20 kb) with >= 80 % identity covering >= 50 % / >= 80 % of the query, own site excluded. Baseline:
     the same statistic for a random sample of annotated WBPS gene models (spliced CDS);
 (d) existing flags (repeat_like, low_complexity, frame_shift_or_stop) and an intact-ORF check over the
     family-defining domain: the Pfam envelope of the locus's best non-TE domain (prefer the family domain)
     is mapped back to the genomic segments; it is intact when no chain of the locus with a frameshift/stop
     (chains.n_fs_stop > 0) overlaps it, the translated envelope has no '*' and the locus is not
     frame_shift_or_stop.  `rnaseq_support` is left empty for the expression team.

Rule (novel_locus_filter = pass only if ALL hold; reasons listed otherwise):
   no strong TE Pfam on the locus  AND  no strong TE Pfam in the flanks  AND
   NOT (te_target_frac >= --te-target-frac AND >= 2 such targets) (strong TE Pfam or TE keyword, top-k)  AND
   copy_number_50 <= --max-copies  AND  intact ORF over the domain (domain present, no fs/stop).
Weak TE Pfams (host-shared) are reported but never fail a locus on their own.

Subcommands: prep (queries), run (blastn + hmmsearch), filter (combine + summaries).
"""
from __future__ import annotations

import argparse
import gzip
import os
import random
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def _load(name, path):
    """import a module from its file without touching sys.path (keeps loci_lib resolution of other tests intact)"""
    import importlib.util
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


_CA = _load("cross_assembly", HERE / "cross_assembly.py")
read_fasta, write_fasta, parse_segments = _CA.read_fasta, _CA.write_fasta, _CA.parse_segments
union, overlap_bp, tot_bp = _CA.union, _CA.overlap_bp, _CA.tot_bp
TE_RX = re.compile(r"reverse transcriptase|transposase|transposon|transposable|retrotranspos|integrase|\bgag\b|"
                   r"pol polyprotein|endonuclease.?reverse|LINE-1|\bORF2\b|piggyBac|tigger|mariner|helitron|"
                   r"Pao retro|jerky|pogo|harbinger|zinc knuckle|RNA-directed DNA polymerase", re.I)
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def load_te_list(path=HERE / "te_pfam_domains.tsv") -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment="#")


def translate(seq: str) -> str:
    seq = seq.upper()
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def six_frames(seq: str):
    rc = seq.translate(COMP)[::-1]
    for f in range(3):
        yield f"+{f}", translate(seq[f:])
        yield f"-{f}", translate(rc[f:])


def te_hits(accs, te: pd.DataFrame) -> tuple[list, list]:
    """split a set of Pfam accessions into strong / weak TE names"""
    m = te.set_index("pfam_acc")
    strong = sorted(m.loc[[a for a in accs if a in m.index and m.loc[a, "strength"] == "strong"], "pfam_name"])
    weak = sorted(m.loc[[a for a in accs if a in m.index and m.loc[a, "strength"] == "weak"], "pfam_name"])
    return strong, weak


def count_placements(hsps: pd.DataFrame, qlen: int, own: tuple | None, min_ident=80.0, window=20000):
    """distinct genomic placements of one query: HSPs (pident >= min_ident) grouped per (contig, strand) into
    clusters (gap <= window); returns query-coverage fractions of all clusters except the own site."""
    h = hsps[hsps.pident >= min_ident]
    if h.empty:
        return []
    h = h.assign(strand=np.where(h.send >= h.sstart, "+", "-"), lo=h[["sstart", "send"]].min(axis=1),
                 hi=h[["sstart", "send"]].max(axis=1)).sort_values(["sseqid", "strand", "lo"])
    covs = []
    for (c, s), g in h.groupby(["sseqid", "strand"], sort=False):
        cur, qiv, lo, hi = None, [], None, None
        clusters = []
        for r in g.itertuples(index=False):
            if hi is not None and r.lo <= hi + window:
                qiv.append((r.qstart, r.qend)); hi = max(hi, r.hi)
            else:
                if hi is not None:
                    clusters.append((lo, hi, qiv))
                lo, hi, qiv = r.lo, r.hi, [(r.qstart, r.qend)]
        clusters.append((lo, hi, qiv))
        for lo, hi, qiv in clusters:
            if own is not None and c == own[0] and lo <= own[2] and hi >= own[1]:
                continue
            covs.append(tot_bp([(min(a, b), max(a, b)) for a, b in qiv]) / max(1, qlen))
    return covs


def classify(row: dict, max_copies: int, te_target_frac: float) -> tuple[str, str, str]:
    """-> (te_class, novel_locus_filter, reasons) from evidence columns of one locus (pure)."""
    cls = []
    if row.get("te_strong_locus"):
        cls.append("te_domain_locus")
    if row.get("te_strong_flank"):
        cls.append("te_domain_flank")
    if (row.get("te_target_frac") or 0) >= te_target_frac and row.get("te_targets_n", 99) >= 2:
        # >= 2 TE targets required: with 1-3 supporting targets one TE-carrying TrEMBL chimera is not evidence
        cls.append("te_domain_targets")
    cn = row.get("copy_number_50")
    if cn is not None and cn == cn and cn > max_copies:
        cls.append("multicopy")
    te_class = "+".join(cls) if cls else "none"
    reasons = list(cls)
    if not row.get("domain_present"):
        reasons.append("no_pfam_domain")
    elif not row.get("orf_intact_over_domain"):
        reasons.append("orf_not_intact_over_domain")
    if cn is None or cn != cn:
        reasons.append("copy_number_missing")
    return te_class, ("pass" if not reasons else "fail"), ";".join(reasons)


# ---------------------------------------------------------------------------------------------- prep

def gene_cds(gff: str) -> dict:
    op = gzip.open if gff.endswith(".gz") else open
    tx = {}
    with op(gff, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"Parent=transcript:([^;]+)", f[8])
            if m:
                tx.setdefault(m.group(1), [f[0], f[6], []])[2].append((int(f[3]), int(f[4])))
    return tx


def cmd_prep(a):
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    L = pd.read_csv(a.loci, sep="\t")
    G = read_fasta(a.genome)
    ex, fl = [], []
    for r in L.itertuples(index=False):
        s = G[r.contig]
        segs = union(parse_segments(r.segments) or [(r.start, r.end)])
        ex.append((r.locus_id, "".join(s[x - 1:y] for x, y in segs)))
        for side, (x, y) in (("L", (max(1, r.start - a.flank), r.start - 1)), ("R", (r.end + 1, min(len(s), r.end + a.flank)))):
            if y - x + 1 >= 90:
                for fr, prot in six_frames(s[x - 1:y]):
                    fl.append((f"{r.locus_id}|{side}|{fr}", prot.replace("*", "X")))
    write_fasta(ex, out / "loci_exonic.fa")
    write_fasta(fl, out / "flanks_6frame.faa")
    # baseline: random annotated gene models (spliced CDS), own coordinates in the name. --gff none (assemblies
    # without WBPS-style gene models, round 2): no baseline; `filter` then needs an explicit --max-copies.
    tx = gene_cds(a.gff) if a.gff != "none" else {}
    random.seed(a.seed)
    pick = random.sample(sorted(tx), min(a.n_baseline, len(tx)))
    bl = []
    for t in pick:
        c, st, cds = tx[t]
        if c not in G:
            continue
        cds = union(cds)
        bl.append((f"{t}|{c}|{cds[0][0]}|{cds[-1][1]}", "".join(G[c][x - 1:y] for x, y in cds)))
    write_fasta(bl, out / "baseline_genes_cds.fa")
    # TE HMM subset (streamed out of Pfam-A.hmm, no index file written into data/pfam)
    want = set(load_te_list().pfam_acc)
    n = 0
    with open(a.pfam_hmm) as fh, open(out / "te_pfam.hmm", "w") as fo:
        buf, keep = [], False
        for ln in fh:
            buf.append(ln)
            if ln.startswith("ACC "):
                keep = ln.split()[1].split(".")[0] in want
            if ln.startswith("//"):
                if keep:
                    fo.writelines(buf); n += 1
                buf, keep = [], False
    print(f"exonic {len(ex)} flanks6 {len(fl)} baseline {len(bl)} TE HMMs {n}/{len(want)}")


def cmd_run(a):
    out = Path(a.outdir)
    db = out / "genome_db"
    if not Path(str(db) + ".nsq").exists() and not Path(str(db) + ".00.nsq").exists():
        subprocess.run(["makeblastdb", "-in", a.genome, "-dbtype", "nucl", "-out", str(db)], check=True,
                       stdout=subprocess.DEVNULL)
    fmt = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"
    if a.what in ("all", "hmm") and not (out / "flanks_6frame.faa").stat().st_size:
        # no flank sequence (zero loci, a RESULT, e.g. a negative control): hmmsearch refuses an empty FASTA
        (out / "flanks_te.domtbl").write_text("# no flank sequences in flanks_6frame.faa (prep): nothing searched\n")
    elif a.what in ("all", "hmm"):
        subprocess.run(["hmmsearch", "--cpu", "1", "--cut_ga", "--noali", "--domtblout", str(out / "flanks_te.domtbl"),
                        "-o", os.devnull, str(out / "te_pfam.hmm"), str(out / "flanks_6frame.faa")], check=True)
    blast = ["blastn", "-task", "megablast", "-word_size", "16", "-num_threads", "1", "-evalue", "1e-10",
             "-max_target_seqs", "2000", "-max_hsps", "50", "-dust", "no", "-outfmt", fmt, "-db", str(db)]
    for q in (["baseline_genes_cds", "loci_exonic"] if a.what in ("all", "blast") else []):
        if not (out / f"{q}.fa").stat().st_size:  # empty baseline (prep --gff none): nothing to search
            (out / f"{q}.blastn.tsv").write_text("")
            continue
        if a.chunk_size <= 0:
            subprocess.run(blast + ["-query", str(out / f"{q}.fa"), "-out", str(out / f"{q}.blastn.tsv")], check=True)
            continue
        # round 2: query chunks of --chunk-size sequences bound blastn memory (10.2 GB peak for the 5,715 WBPS loci in
        # one call); per-query results do not depend on the other queries (checked on WBPS: identical table)
        seqs = list(read_fasta(out / f"{q}.fa").items())
        cdir = out / f"{q}_chunks"
        cdir.mkdir(exist_ok=True)
        parts = []
        for i in range(0, len(seqs), a.chunk_size):
            cf, co = cdir / f"chunk{i // a.chunk_size:04d}.fa", cdir / f"chunk{i // a.chunk_size:04d}.blastn.tsv"
            write_fasta(seqs[i:i + a.chunk_size], cf)
            subprocess.run(blast + ["-query", str(cf), "-out", str(co)], check=True)
            parts.append(co)
        with open(out / f"{q}.blastn.tsv.tmp", "w") as fo:
            for co in parts:
                with open(co) as fi:
                    fo.write(fi.read())
        os.replace(out / f"{q}.blastn.tsv.tmp", out / f"{q}.blastn.tsv")
        for f in cdir.iterdir():
            f.unlink()
        cdir.rmdir()


BL_COLS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen"]


def placement_cov_table(b: pd.DataFrame, own_of: dict, min_ident=80.0, window=20000) -> pd.DataFrame:
    """vectorised count_placements for a whole blast table: one row per (query, placement) with its query
    coverage, own site removed. Same clustering as count_placements (tested for equality)."""
    h = b[b.pident >= min_ident].copy()
    if h.empty:
        return pd.DataFrame(columns=["qseqid", "cov"])
    h["strand"] = np.where(h.send >= h.sstart, "+", "-")
    h["lo"] = np.minimum(h.sstart, h.send); h["hi"] = np.maximum(h.sstart, h.send)
    h = h.sort_values(["qseqid", "sseqid", "strand", "lo"]).reset_index(drop=True)
    key = h.qseqid.astype(str) + "\t" + h.sseqid.astype(str) + "\t" + h.strand
    newkey = key.ne(key.shift())
    prev_hi = h.groupby(key, sort=False).hi.cummax().shift()
    brk = newkey | (h.lo > prev_hi + window)
    h["cl"] = brk.cumsum()
    h["qa"] = np.minimum(h.qstart, h.qend); h["qb"] = np.maximum(h.qstart, h.qend)
    h = h.sort_values(["cl", "qa"])
    h["r"] = h.groupby("cl").qb.cummax()
    prev = h.groupby("cl").r.shift().fillna(0)
    h["add"] = np.maximum(0, h.qb - np.maximum(h.qa - 1, prev))
    g = h.groupby("cl").agg(qseqid=("qseqid", "first"), sseqid=("sseqid", "first"), lo=("lo", "min"),
                            hi=("hi", "max"), u=("add", "sum"), qlen=("qlen", "first"))
    own = [own_of.get(q) for q in g.qseqid]
    is_own = np.array([o is not None and s == o[0] and lo <= o[2] and hi >= o[1]
                       for o, s, lo, hi in zip(own, g.sseqid, g.lo, g.hi)], dtype=bool)
    g = g[~is_own]
    return pd.DataFrame({"qseqid": g.qseqid.values, "cov": (g.u / g.qlen.clip(lower=1)).values})


def copy_numbers(blast_tsv, own_of: dict) -> pd.DataFrame:
    b = pd.read_csv(blast_tsv, sep="\t", names=BL_COLS) if Path(blast_tsv).stat().st_size else pd.DataFrame(columns=BL_COLS)
    t = placement_cov_table(b, own_of)
    t["c50"] = t["cov"] >= 0.5; t["c80"] = t["cov"] >= 0.8
    out = t.groupby("qseqid")[["c50", "c80"]].sum().reset_index().rename(
        columns={"c50": "copy_number_50", "c80": "copy_number_80"})
    allq = pd.DataFrame({"qseqid": b.qseqid.unique()})
    return allq.merge(out, how="left").fillna(0).astype({"copy_number_50": int, "copy_number_80": int})


def baseline_table(names: list, bcn: pd.DataFrame) -> pd.DataFrame:
    """copy numbers of every baseline gene (0 if blastn found no other placement). Empty baseline (prep --gff none):
    an empty table with the same columns (round-2 fix: the merge crashed on the empty, float-typed qseqid column)."""
    if not names:
        return pd.DataFrame({"qseqid": pd.Series(dtype=str), "copy_number_50": pd.Series(dtype=int),
                             "copy_number_80": pd.Series(dtype=int)})
    return pd.DataFrame({"qseqid": names}).merge(bcn.astype({"qseqid": str}), how="left").fillna(0)


def read_domtbl(path) -> pd.DataFrame:
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split()
            rows.append(dict(target=f[0], pfam_name=f[3], pfam_acc=f[4].split(".")[0], i_evalue=float(f[12]),
                             score=float(f[13])))
    return pd.DataFrame(rows, columns=["target", "pfam_name", "pfam_acc", "i_evalue", "score"])


def locus_intervals(segs):
    """copy of locus_domains.locus_intervals (same-frame merge; across frames keep the longer) so that protein
    coordinates of <ds>.locus_pfam.tsv map back to the genome exactly as the protein was built."""
    segs = sorted(set(segs))
    merged = []
    for s, e in segs:
        for m in merged:
            if s <= m[1] and e >= m[0] and (s - m[0]) % 3 == 0:
                m[0], m[1] = min(m[0], s), max(m[1], e)
                break
        else:
            merged.append([s, e])
    merged.sort(key=lambda m: -(m[1] - m[0]))
    kept = []
    for s, e in merged:
        if not any(s <= k[1] and e >= k[0] for k in kept):
            kept.append([s, e])
    return [tuple(k) for k in sorted(kept)]


def aa_to_genome(ivs, strand: str, a_from: int, a_to: int):
    """1-based protein positions [a_from, a_to] -> genomic intervals; each interval was translated on its own
    (floor(len/3) codons), '+' in ascending order, '-' reverse-complemented in descending order."""
    out, k = [], 0
    for s, e in (ivs if strand == "+" else list(reversed(ivs))):
        n = (e - s + 1) // 3
        lo, hi = max(a_from, k + 1), min(a_to, k + n)
        if hi >= lo:
            i0, i1 = lo - k - 1, hi - k - 1      # 0-based codon index within the interval
            if strand == "+":
                out.append((s + 3 * i0, s + 3 * i1 + 2))
            else:
                out.append((e - 3 * i1 - 2, e - 3 * i0))
        k += n
    return out


def domain_intact(r, pf: pd.DataFrame, chains_fs: list, prot: str | None, te_accs: set, fam_accs: set, ivs=None):
    """intact ORF over the family-defining domain. Returns (domain_present, intact, domain_name).

    The domain = best-scoring non-TE Pfam on the translated locus, preferring a family-defining one; its envelope
    is mapped to the genome; intact = no '*' inside the envelope, no frameshift/stop chain (n_fs_stop > 0)
    overlapping it, and the locus not flagged frame_shift_or_stop."""
    d = pf[~pf.pfam_acc.isin(te_accs)]
    if d.empty:
        return False, False, ""
    fam = d[d.pfam_acc.isin(fam_accs)]
    best = (fam if not fam.empty else d).sort_values("domain_score", ascending=False).iloc[0]
    ivs = ivs or union(parse_segments(r.segments) or [(r.start, r.end)])
    giv = aa_to_genome(ivs, r.strand, int(best.env_from), int(best.env_to))
    stop_in = bool(prot and "*" in prot[int(best.env_from) - 1:int(best.env_to)])
    fs_overlap = any(overlap_bp(giv, cs) > 0 for cs in chains_fs)
    intact = not stop_in and not fs_overlap and not bool(r.frame_shift_or_stop)
    return True, intact, str(best.pfam_name)


EV_COLS = ["locus_id", "te_strong_locus", "te_weak_locus", "te_strong_flank", "te_weak_flank", "te_target_frac",
           "te_targets_n", "topk_n", "copy_number_50", "copy_number_80", "domain_present", "domain_checked",
           "orf_intact_over_domain", "repeat_like", "low_complexity", "frame_shift_or_stop", "rnaseq_support", "te_class",
           "novel_locus_filter", "filter_reasons"]


def cmd_filter(a):
    out = Path(a.outdir)
    te = load_te_list()
    te_accs = set(te.pfam_acc); strong_accs = set(te[te.strength == "strong"].pfam_acc)
    L = pd.read_csv(a.loci, sep="\t")
    pf = pd.read_csv(a.locus_pfam, sep="\t")
    pf["pfam_acc"] = pf.pfam_acc.astype(str).str.split(".").str[0]
    pfg = {k: g for k, g in pf.groupby("seq_id")}
    prot = read_fasta(a.locus_protein) if a.locus_protein else {}
    # (a) flanks
    fd = read_domtbl(out / "flanks_te.domtbl")
    fd = fd[fd.i_evalue <= 1e-3]
    fd["locus_id"] = fd.target.str.split("|").str[0]
    fl_strong = fd[fd.pfam_acc.isin(strong_accs)].groupby("locus_id").pfam_name.agg(lambda x: ";".join(sorted(set(x))))
    fl_weak = fd[~fd.pfam_acc.isin(strong_accs)].groupby("locus_id").pfam_name.agg(lambda x: ";".join(sorted(set(x))))
    # (b) targets
    ch = pd.read_csv(a.chains, sep="\t", usecols=["locus_id", "target", "sum_bits", "bridging", "n_fs_stop", "segments"])
    ch = ch[ch.locus_id.notna()]
    nb = ch[~ch.bridging.astype(str).str.lower().eq("true")]
    meta = pd.concat([pd.read_csv(m, sep="\t", usecols=["accession", "protein_name", "pfam"], low_memory=False)
                      for m in a.metadata]).drop_duplicates("accession").set_index("accession")
    mp = meta.pfam.fillna("").astype(str).str.replace(",", ";").str.split(";").apply(lambda x: {v.split(".")[0] for v in x if v})
    mn = meta.protein_name.fillna("")
    topk = (nb.sort_values("sum_bits", ascending=False)
            .drop_duplicates(["locus_id", "target"]).groupby("locus_id").head(a.topk))
    tt = {}
    for lid, g in topk.groupby("locus_id"):
        flags = [bool((mp.get(t, set()) & strong_accs)) or bool(TE_RX.search(str(mn.get(t, "")))) for t in g.target]
        tt[lid] = (round(float(np.mean(flags)), 3), int(sum(flags)), len(flags))
    fs_chains = {lid: [parse_segments(s) for s in g.segments] for lid, g in ch[ch.n_fs_stop > 0].groupby("locus_id")}
    ivs_of = {lid: locus_intervals([x for s in g.segments for x in parse_segments(s)]) for lid, g in nb.groupby("locus_id")}
    # (c) copy number
    own = {r.locus_id: (r.contig, r.start, r.end) for r in L.itertuples(index=False)}
    cn = copy_numbers(out / "loci_exonic.blastn.tsv", own).set_index("qseqid")
    blq = read_fasta(out / "baseline_genes_cds.fa")
    bown = {k: (k.split("|")[1], int(k.split("|")[2]), int(k.split("|")[3])) for k in blq}
    bcn = baseline_table(list(blq), copy_numbers(out / "baseline_genes_cds.blastn.tsv", bown))
    bcn.to_csv(out / "baseline_gene_copy_number.tsv", sep="\t", index=False)
    q = bcn.copy_number_50.quantile([0.5, 0.9, 0.95, 0.99]).to_dict() if len(bcn) else {}
    if a.max_copies < 0 and not len(bcn):
        raise SystemExit("no baseline genes (prep --gff none): pass an explicit --max-copies")
    max_copies = a.max_copies if a.max_copies >= 0 else int(np.ceil(bcn.copy_number_50.quantile(0.95)))
    # family-defining domains
    fam_dom = {}
    if a.families and Path(a.families).exists():
        fdm = pd.read_csv(a.families, sep="\t")
        fam_dom = {r.family_id: {x.split(".")[0] for x in str(r.pfam_accessions).split(";")} - {"nan", ""}
                   for r in fdm.itertuples(index=False)}
    rows = []
    for r in L.itertuples(index=False):
        g = pfg.get(r.locus_id, pf.iloc[0:0])
        accs = set(g.pfam_acc)
        s_l, w_l = te_hits(accs, te)
        dp, intact, dname = domain_intact(r, g, fs_chains.get(r.locus_id, []), prot.get(r.locus_id), te_accs,
                                          fam_dom.get(getattr(r, a.family_column), set()), ivs_of.get(r.locus_id))
        tf = tt.get(r.locus_id, (0.0, 0, 0))
        ev = dict(locus_id=r.locus_id, te_strong_locus=";".join(s_l), te_weak_locus=";".join(w_l),
                  te_strong_flank=fl_strong.get(r.locus_id, ""), te_weak_flank=fl_weak.get(r.locus_id, ""),
                  te_target_frac=tf[0], te_targets_n=tf[1], topk_n=tf[2],
                  copy_number_50=cn.copy_number_50.get(r.locus_id, 0) if r.locus_id in cn.index or len(cn) else np.nan,
                  copy_number_80=cn.copy_number_80.get(r.locus_id, 0) if len(cn) else np.nan,
                  domain_present=dp, domain_checked=dname, orf_intact_over_domain=intact,
                  repeat_like=bool(r.repeat_like), low_complexity=bool(r.low_complexity),
                  frame_shift_or_stop=bool(r.frame_shift_or_stop), rnaseq_support="")
        ev["te_class"], ev["novel_locus_filter"], ev["filter_reasons"] = classify(ev, max_copies, a.te_target_frac)
        rows.append(ev)
    E = pd.DataFrame(rows, columns=EV_COLS)  # explicit columns: zero loci -> header-only, same schema
    keep = ["contig", "start", "end", "strand", "length_nt", a.family_column, "domain_family", "annotation_status", "clean",
            "high_confidence", "adhesome_set", "self_only", "best_target", "best_target_description", "pfam_architecture",
            "te_domain", "family_domain_status", "tier", "gene_ids"]
    E = L[["locus_id"] + [c for c in keep if c in L.columns]].merge(E, on="locus_id")
    E.to_csv(a.out_loci, sep="\t", index=False)
    summarise(E, max_copies, q, bcn, a.out_summary, family_column=a.family_column)
    print(f"max_copies={max_copies} baseline quantiles={q}")


def summarise(E: pd.DataFrame, max_copies, q, bcn, path, family_column="family"):
    nov = E.annotation_status.eq("novel")
    sets = {"all": E.index == E.index, "clean": E.clean.astype(bool), "annotated_clean": E.clean.astype(bool) & ~nov,
            "novel_clean": E.clean.astype(bool) & nov, "novel_high_confidence": E.high_confidence.astype(bool) & nov,
            "novel_all": nov}
    crit = {"te_domain_locus": E.te_strong_locus.fillna("").ne(""), "te_domain_flank": E.te_strong_flank.fillna("").ne(""),
            "te_domain_targets": E.te_class.str.contains("te_domain_targets"),
            "domain_family_confirmed": E.family_domain_status.eq("confirmed") if "family_domain_status" in E else E.index < 0,
            "PASS_and_family_domain_confirmed": E.novel_locus_filter.eq("pass") & (E.family_domain_status.eq("confirmed") if "family_domain_status" in E else False),
            "multicopy": E.copy_number_50 > max_copies,
            "no_pfam_domain": ~E.domain_present.astype(bool),
            "orf_not_intact_over_domain": E.domain_present.astype(bool) & ~E.orf_intact_over_domain.astype(bool),
            "any_te_or_multicopy": E.te_class.ne("none"), "FAIL_any": E.novel_locus_filter.eq("fail"),
            "PASS": E.novel_locus_filter.eq("pass"), "old_repeat_like": E.repeat_like.astype(bool),
            "old_repeat_like_and_te_or_multicopy": E.repeat_like.astype(bool) & E.te_class.ne("none"),
            "te_or_multicopy_not_repeat_like": ~E.repeat_like.astype(bool) & E.te_class.ne("none"),
            "repeat_like_but_single_copy_no_te": E.repeat_like.astype(bool) & E.te_class.eq("none")}
    rows = []
    for sn, sm in sets.items():
        n = int(sm.sum())
        for cn_, cm in crit.items():
            k = int((sm & cm).sum())
            rows.append(dict(subset=sn, n_loci=n, criterion=cn_, n=k, frac=round(k / max(1, n), 4)))
    for k, v in q.items():
        rows.append(dict(subset="baseline_genes", n_loci=len(bcn), criterion=f"copy_number_50_q{int(k * 100)}", n=v, frac=np.nan))
    for cut in (0, 1, 2, 3, 5):
        rows.append(dict(subset="baseline_genes", n_loci=len(bcn), criterion=f"copy_number_50_gt{cut}",
                         n=int((bcn.copy_number_50 > cut).sum()), frac=round(float((bcn.copy_number_50 > cut).mean()), 4)))
    rows.append(dict(subset="rule", n_loci=np.nan, criterion="max_copies", n=max_copies, frac=np.nan))
    # per family (novel clean)
    for f, g in E[sets["novel_clean"]].groupby(family_column):
        rows.append(dict(subset=f"novel_clean_family:{f}", n_loci=len(g), criterion="PASS",
                         n=int(g.novel_locus_filter.eq("pass").sum()), frac=round(float(g.novel_locus_filter.eq("pass").mean()), 4)))
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("prep")
    p.add_argument("--loci", required=True); p.add_argument("--genome", required=True)
    p.add_argument("--gff", required=True, help="gene models for the copy-number baseline; 'none' = no baseline")
    p.add_argument("--pfam-hmm", required=True); p.add_argument("--outdir", required=True)
    p.add_argument("--flank", type=int, default=2000); p.add_argument("--n-baseline", type=int, default=600)
    p.add_argument("--seed", type=int, default=1)
    r = sp.add_parser("run")
    r.add_argument("--genome", required=True); r.add_argument("--outdir", required=True)
    r.add_argument("--what", choices=["all", "hmm", "blast"], default="all")
    r.add_argument("--chunk-size", type=int, default=0, help="blastn query chunk (sequences); 0 = one call (round 1)")
    f = sp.add_parser("filter")
    f.add_argument("--loci", required=True); f.add_argument("--locus-pfam", required=True)
    f.add_argument("--locus-protein"); f.add_argument("--chains", required=True)
    f.add_argument("--metadata", nargs="+", required=True); f.add_argument("--outdir", required=True)
    f.add_argument("--families", default=str(HERE.parents[1] / "config" / "adhesion_families.tsv"),
                   help="family_id -> pfam_accessions (family-defining domains; read only)")
    f.add_argument("--topk", type=int, default=10); f.add_argument("--te-target-frac", type=float, default=0.3)
    f.add_argument("--max-copies", type=int, default=-1, help="-1 = 95th percentile of the baseline genes (ceil)")
    f.add_argument("--out-loci", required=True); f.add_argument("--out-summary", required=True)
    f.add_argument("--family-column", default="family", help="locus family column whose defining Pfam domain is preferred "
                   "for the intact-ORF check (round 2 fixed rule: family_locus)")
    a = ap.parse_args(argv)
    {"prep": cmd_prep, "run": cmd_run, "filter": cmd_filter}[a.cmd](a)


if __name__ == "__main__":
    main()
