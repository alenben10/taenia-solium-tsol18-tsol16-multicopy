#!/usr/bin/env python
"""10_targets.py - target table for depth-based copy number (agent B).

Builds results/read_based/targets.tsv (one row per target; multi-block targets carry their blocks)
and per-base genome-wide helper arrays under data/reads/targets/:
  mapp_k74.npy, mapp_k100.npy : per-base exact-k-mer mappability (uint8, 0-100 = % of the k-mer
                                placements covering the base whose k-mer is unique genome-wide,
                                both strands; see README_depth.md)
  repeat_mask.npy             : per-base repeat/low-complexity mask from the WBPS GFF (bool)
  genome_offsets.tsv          : contig offsets of the concatenated coordinate system
Also: family_pairwise_identity.tsv, family_multimap_groups.tsv, rdna_units.tsv (results/read_based/).

Usage: nice -n 10 python workflow/12_reads/10_targets.py [--force-mapp]
Single-threaded throughout (blastn/barrnap/minimap2 called with 1 thread).
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

_spec = importlib.util.spec_from_file_location("dc", Path(__file__).with_name("19_depth_common.py"))
dc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dc)

TGT, RES, REF = dc.TGT, dc.RES, dc.REF
FLANK = 2000
ARRAY_GAP = 20000  # single-linkage gap for tandem-array windows
WIN = 1000


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def run(cmd, **kw):
    log("RUN", " ".join(map(str, cmd)) if isinstance(cmd, list) else cmd)
    return subprocess.run(cmd, check=True, **kw)


# --------------------------------------------------------------------------------------------
# mappability: exact k-mer uniqueness, canonical (both strands), 64-bit polynomial hash
# --------------------------------------------------------------------------------------------
def kmer_unique_starts(codes: np.ndarray, k: int) -> np.ndarray:
    n = len(codes)
    m = n - k + 1
    B = np.uint64(0x9E3779B97F4A7C15)  # odd 64-bit multiplier; arithmetic mod 2^64
    c64 = codes.astype(np.uint64)
    h = np.zeros(m, dtype=np.uint64)
    for j in range(k):
        np.multiply(h, B, out=h)
        np.add(h, c64[j:j + m], out=h)
    rc = (np.uint64(5) - c64)[::-1].copy()  # complement (A1<->T4, C2<->G3), reversed
    del c64
    hr = np.zeros(m, dtype=np.uint64)
    for j in range(k):
        np.multiply(hr, B, out=hr)
        np.add(hr, rc[j:j + m], out=hr)
    del rc
    np.minimum(h, hr[::-1], out=h)  # canonical hash of window starting at i
    del hr
    isn = (codes == 0).astype(np.int32)
    ncs = dc.prefix(isn)
    valid = (ncs[k:k + m] - ncs[:m]) == 0
    del ncs, isn
    vidx = np.flatnonzero(valid)
    vals = h[vidx]
    del h
    order = np.argsort(vals, kind="quicksort")
    sv = vals[order]
    del vals
    eq = sv[1:] == sv[:-1]
    del sv
    dup = np.zeros(len(order), dtype=bool)
    dup[1:] |= eq
    dup[:-1] |= eq
    del eq
    uniq = np.zeros(m, dtype=bool)
    uniq[vidx[order[~dup]]] = True
    log(f"k={k}: valid windows {len(vidx):,}, unique {int(uniq.sum()):,} ({uniq.sum()/max(len(vidx),1):.4f})")
    return uniq


def per_base_mapp(uniq: np.ndarray, k: int, fai: pd.DataFrame, n: int) -> np.ndarray:
    m = len(uniq)
    cs = dc.prefix(uniq.astype(np.int32))
    p = np.arange(n, dtype=np.int64)
    lo = np.maximum(p - k + 1, 0)
    hi = np.minimum(p, m - 1)
    num = (cs[hi + 1] - cs[lo]).astype(np.float64)
    del cs, lo, hi
    # denominator: windows fully inside the contig that cover p
    den = np.zeros(n, dtype=np.float64)
    for o, L in zip(fai.offset.values, fai.length.values):
        q = np.arange(L, dtype=np.int64)
        d = np.minimum(q, L - k) - np.maximum(0, q - k + 1) + 1
        den[o:o + L] = np.clip(d, 0, None)
    out = np.zeros(n, dtype=np.uint8)
    ok = den > 0
    out[ok] = np.round(100.0 * num[ok] / den[ok]).astype(np.uint8)
    return out


# --------------------------------------------------------------------------------------------
def parse_attrs(s):
    return dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)


def load_wbps_gff():
    genes, cds, rep = {}, {}, []
    tx2gene = {}
    with gzip.open(dc.WBPS_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ = f[2]
            if typ in ("repeat_region", "low_complexity_region", "tandem_repeat"):
                rep.append((f[0], int(f[3]) - 1, int(f[4])))
                continue
            a = parse_attrs(f[8])
            if typ == "gene":
                gid = a["ID"].replace("gene:", "")
                genes[gid] = (f[0], int(f[3]) - 1, int(f[4]), f[6], a.get("biotype", ""))
            elif typ == "mRNA":
                tx2gene[a["ID"].replace("transcript:", "")] = a["Parent"].replace("gene:", "")
            elif typ == "CDS":
                for par in a["Parent"].split(","):
                    cds.setdefault(par.replace("transcript:", ""), []).append((f[0], int(f[3]) - 1, int(f[4])))
    gcds = {}
    for tx, lst in cds.items():
        g = tx2gene.get(tx)
        if g is None:
            continue
        gcds.setdefault(g, []).extend(lst)
    return genes, gcds, rep


def load_busco(path, status="Single"):
    bt = pd.read_csv(path, sep="\t")
    bt = bt[bt.Status == status].copy()
    rows = []
    for _, r in bt.iterrows():
        ex = []
        for part in str(r.Codons).split("|"):
            m = re.match(r"(\d+)_(\d+)_([+-])", part)
            if m:
                ex.append((int(m.group(1)) - 1, int(m.group(2))))
        rows.append(dict(busco=r.Gene, contig=r.Sequence, gstart0=int(r["Gene Start"]), gend=int(r["Gene End"]),
                         strand=r.Strand, exons=dc.merge_blocks(ex), identity=r.Identity, fraction=r.Fraction))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force-mapp", action="store_true")
    ap.add_argument("--barrnap", action="store_true", help="run barrnap (cmsearch, ~1 CPU-hour) if not cached")
    args = ap.parse_args()
    TGT.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)

    log("loading reference", REF)
    codes, fai = dc.load_concat(REF)
    n = len(codes)
    fai.to_csv(TGT / "genome_offsets.tsv", sep="\t", index=False)
    clen = dict(zip(fai.contig, fai.length))
    off = dict(zip(fai.contig, fai.offset))

    # mitochondrial contig(s)
    # every non-WBPS sequence in the reference is the mitochondrial genome added by agent A
    # (data/reads/ref/reference_notes.tsv); checked below against that file when present
    mito = [c for c in fai.contig if not c.startswith("pathogen_TSM")]
    notes = dc.REPO / "data/reads/ref/reference_notes.tsv"
    if notes.exists():
        txt = notes.read_text()
        for c in mito:
            if c not in txt:
                log(f"WARNING: {c} not described in reference_notes.tsv")
    log("mito contigs:", mito)

    # ---------------- mappability ----------------
    for k in (74, 100):
        fn = TGT / f"mapp_k{k}.npy"
        if fn.exists() and not args.force_mapp and np.load(fn, mmap_mode="r").shape[0] == n:
            continue
        t0 = time.time()
        u = kmer_unique_starts(codes, k)
        mp = per_base_mapp(u, k, fai, n)
        del u
        np.save(fn, mp)
        log(f"mappability k={k} done in {time.time()-t0:.0f}s; mean {mp[codes > 0].mean():.2f}%")
        del mp

    # ---------------- WBPS annotation, repeats ----------------
    genes, gcds, rep = load_wbps_gff()
    rmask = np.zeros(n, dtype=bool)
    for c, a, b in rep:
        if c in off:
            rmask[off[c] + a: off[c] + b] = True
    np.save(TGT / "repeat_mask.npy", rmask)
    log(f"repeat mask: {rmask.sum()/ (codes>0).sum():.3f} of ACGT bases")

    # ---------------- family loci ----------------
    fl = pd.read_csv(dc.FAMILY_LOCI, sep="\t")
    fl = fl[fl.assembly_tag == "tsol_wbps"].copy()
    fl["start0"] = fl.start - 1
    cur = {}
    with open(dc.CURATED_GFF) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            a = parse_attrs(f[8])
            m = re.match(r"tsol_wbps_(L\d+)\.t1", a.get("Parent", ""))
            if m:
                cur.setdefault("tsol_wbps:" + m.group(1), []).append((int(f[3]) - 1, int(f[4])))
    onca = pd.read_csv(dc.ONCA, sep="\t")
    onca = onca[onca.tag == "tsol_wbps"].copy()

    # all "family-like" spans to exclude from flanks
    fam_spans = {}
    for r in fl.itertuples():
        fam_spans.setdefault(r.contig, []).append((r.start0, r.end, r.locus))
    for g in onca.gene_id:
        c, a, b, s, _ = genes[g]
        fam_spans.setdefault(c, []).append((a, b, "oncA:" + g))

    rows = []

    def add(**kw):
        bl = kw.pop("blocks")
        bl = [(max(0, a), min(clen[kw["contig"]], b)) for a, b in bl]
        bl = dc.merge_blocks(bl)
        kw.setdefault("strand", ".")
        kw["blocks"] = dc.blocks_to_str(bl)
        kw["start0"] = bl[0][0] if bl else np.nan
        kw["end"] = bl[-1][1] if bl else np.nan
        kw["n_blocks"] = len(bl)
        kw["length"] = int(sum(b - a for a, b in bl))
        kw["contig_len"] = clen[kw["contig"]]
        rows.append(kw)

    def add_flanks(prefix, cls, parent, contig, s0, e, meta):
        others = [(a, b) for a, b, lid in fam_spans.get(contig, []) if lid != parent]
        L = clen[contig]
        for side, (a, b) in (("flank_left", (max(0, s0 - FLANK), s0)), ("flank_right", (e, min(L, e + FLANK)))):
            bl = dc.subtract_blocks([(a, b)], others) if b > a else []
            if not bl:
                rows.append(dict(target_id=f"{prefix}|{side}", cls=cls, contig=contig, strand=".", parent=parent,
                                 feature_type=side, blocks="", start0=np.nan, end=np.nan, n_blocks=0, length=0,
                                 contig_len=L, note="no flank (contig edge or adjacent locus)", **meta))
            else:
                add(target_id=f"{prefix}|{side}", cls=cls, contig=contig, parent=parent, feature_type=side,
                    blocks=bl, **meta)

    for r in fl.itertuples():
        cls = "OAF_modelled" if r.source == "miniprot" else "OAF_orf_fragment"
        meta = dict(subfamily=r.subfamily, subfamily_bestseed=r.subfamily_bestseed, completeness=r.completeness,
                    model_tier=r.model_tier, contig_edge=bool(r.contig_edge), named_antigen=dc.NAMED.get(r.locus, ""),
                    existing_model=r.existing_model if isinstance(r.existing_model, str) else "",
                    locus_start1=int(r.start), locus_end=int(r.end))
        pre = f"OAF|{r.locus}"
        add(target_id=f"{pre}|gene_span", cls=cls, contig=r.contig, strand=r.strand, parent=r.locus,
            feature_type="gene_span", blocks=[(r.start0, r.end)], **meta)
        if r.locus in cur:
            ex = dc.merge_blocks(cur[r.locus])
            add(target_id=f"{pre}|CDS_union", cls=cls, contig=r.contig, strand=r.strand, parent=r.locus,
                feature_type="CDS_union", blocks=ex, **meta)
            order = ex if r.strand == "+" else ex[::-1]
            for i, (a, b) in enumerate(order, 1):
                add(target_id=f"{pre}|CDS_exon{i}", cls=cls, contig=r.contig, strand=r.strand, parent=r.locus,
                    feature_type="CDS_exon", blocks=[(a, b)], **meta)
        else:
            # ORF-only: exons column = ORF interval(s)
            ex = []
            for p in str(r.exons).split(","):
                a, b = p.split("-")
                ex.append((int(a) - 1, int(b)))
            add(target_id=f"{pre}|CDS_union", cls=cls, contig=r.contig, strand=r.strand, parent=r.locus,
                feature_type="CDS_union", blocks=ex, **meta)
        add_flanks(pre, cls, r.locus, r.contig, r.start0, r.end, meta)

    for g in onca.gene_id:
        c, a, b, s, _ = genes[g]
        meta = dict(subfamily="oncA_like", subfamily_bestseed="oncA_like", completeness="WBPS_model", model_tier="",
                    contig_edge=bool(a < 1000 or clen[c] - b < 1000), named_antigen="", existing_model=g,
                    locus_start1=a + 1, locus_end=b)
        pre = f"ONCA|{g}"
        add(target_id=f"{pre}|gene_span", cls="oncA_like", contig=c, strand=s, parent=g, feature_type="gene_span",
            blocks=[(a, b)], **meta)
        ex = dc.merge_blocks([(x, y) for cc, x, y in gcds[g]])
        add(target_id=f"{pre}|CDS_union", cls="oncA_like", contig=c, strand=s, parent=g, feature_type="CDS_union",
            blocks=ex, **meta)
        order = ex if s == "+" else ex[::-1]
        for i, (x, y) in enumerate(order, 1):
            add(target_id=f"{pre}|CDS_exon{i}", cls="oncA_like", contig=c, strand=s, parent=g,
                feature_type="CDS_exon", blocks=[(x, y)], **meta)
        add_flanks(pre, "oncA_like", "oncA:" + g, c, a, b, meta)

    # ---------------- tandem-array windows ----------------
    arrays = []
    for c, grp in fl.sort_values(["contig", "start0"]).groupby("contig"):
        cl = []
        for r in grp.itertuples():
            if cl and r.start0 - max(x.end for x in cl[-1]) <= ARRAY_GAP:
                cl[-1].append(r)
            else:
                cl.append([r])
        for members in cl:
            if len(members) >= 2:
                a = min(x.start0 for x in members)
                b = max(x.end for x in members)
                aid = f"ARRAY|{c}:{a}-{b}"
                arrays.append(aid)
                named = ",".join(sorted({dc.NAMED[x.locus] for x in members if x.locus in dc.NAMED}))
                add(target_id=aid, cls="array_window", contig=c, parent=",".join(x.locus for x in members),
                    feature_type="array_window", blocks=[(a, b)], subfamily=",".join(sorted({x.subfamily for x in members})),
                    subfamily_bestseed=",".join(sorted({x.subfamily_bestseed for x in members})),
                    completeness="", contig_edge=any(bool(x.contig_edge) for x in members), named_antigen=named,
                    note=f"{len(members)} family loci within single-linkage gap <= {ARRAY_GAP} bp")
    log("array windows:", arrays)

    # ---------------- whole contigs ----------------
    named_contigs = {}
    for r in fl.itertuples():
        if r.locus in dc.NAMED:
            named_contigs.setdefault(r.contig, set()).add(dc.NAMED[r.locus])
    fam_contigs = set(fl.contig) | {genes[g][0] for g in onca.gene_id}
    for c in sorted(fam_contigs):
        cls = "antigen_contig" if c in named_contigs else "family_contig"
        add(target_id=f"CONTIG|{c}", cls=cls, contig=c, parent=",".join(sorted(l[2] for l in fam_spans.get(c, []))),
            feature_type="contig", blocks=[(0, clen[c])], named_antigen=",".join(sorted(named_contigs.get(c, []))))

    # ---------------- BUSCO nulls ----------------
    fam_glob = []
    for c, lst in fam_spans.items():
        fam_glob += [(c, a, b) for a, b, _ in lst]

    def overlaps_family(c, a, b):
        return any(cc == c and x < b and a < y for cc, x, y in fam_glob)

    for tag, path in (("busco10", dc.BUSCO10), ("busco12", dc.BUSCO12)):
        for status, cls in (("Single", f"{tag}_single"), ("Duplicated", f"{tag}_duplicated")):
            for b in load_busco(path, status):
                if b["contig"] not in clen or not b["exons"] or overlaps_family(b["contig"], b["gstart0"], b["gend"]):
                    continue
                suffix = "" if status == "Single" else f"@{b['contig']}:{b['gstart0']}"
                pre = f"{tag.upper()}|{b['busco']}{suffix}"
                meta = dict(subfamily="", completeness=f"identity={b['identity']};fraction={b['fraction']:.3f}",
                            locus_start1=b["gstart0"] + 1, locus_end=b["gend"])
                add(target_id=f"{pre}|gene_span", cls=cls, contig=b["contig"], strand=b["strand"], parent=b["busco"],
                    feature_type="gene_span", blocks=[(b["gstart0"], b["gend"])], **meta)
                add(target_id=f"{pre}|CDS_union", cls=cls, contig=b["contig"], strand=b["strand"], parent=b["busco"],
                    feature_type="CDS_union", blocks=b["exons"], **meta)
                if status == "Single":
                    order = b["exons"] if b["strand"] == "+" else b["exons"][::-1]
                    for i, (x, y) in enumerate(order, 1):
                        add(target_id=f"{pre}|CDS_exon{i}", cls=cls, contig=b["contig"], strand=b["strand"],
                            parent=b["busco"], feature_type="CDS_exon", blocks=[(x, y)], **meta)

    # ---------------- positive controls: mito, mito-like WBPS contigs, rDNA ----------------
    for c in mito:
        add(target_id=f"MITO|{c}", cls="mito", contig=c, parent=c, feature_type="contig", blocks=[(0, clen[c])])
    ctrl_dir = TGT / "controls"
    ctrl_dir.mkdir(exist_ok=True)
    if mito:
        mfa = ctrl_dir / "mito.fa"
        with open(mfa, "w") as fh:
            for c in mito:
                r = fai[fai.contig == c].iloc[0]
                fh.write(f">{c}\n{dc.contig_seq(codes, r)}\n")
        paf = ctrl_dir / "mito_vs_ref_allchains.paf"
        if not paf.exists():
            with open(paf, "w") as fh:
                run(["nice", "-n", "10", str(dc.ENVBIN / "minimap2"), "-t", "1", "-x", "asm20", "-c", "-P", str(REF), str(mfa)], stdout=fh)
        p = pd.read_csv(paf, sep="\t", header=None, usecols=range(12))
        p = p[(~p[5].isin(mito)) & (p[10] >= 500)]
        for c, grp in p.groupby(5):
            bl = dc.merge_blocks(list(zip(grp[7], grp[8])))
            pid = (grp[9].sum() / grp[10].sum())
            add(target_id=f"MITOLIKE|{c}", cls="mito_like_wbps", contig=c, parent=",".join(mito),
                feature_type="mito_like_segment", blocks=bl,
                note=f"WBPS sequence aligned to the mitochondrial genome (whole contigs = probably the assembled TsM mitogenome; a segment inside a larger scaffold = NUMT or chimera), identity {pid:.3f}, aligned {int(grp[10].sum())} bp")

    # rDNA: barrnap (euk) + blastn of Taenia rRNA sequences; human 45S identity for host cross-mapping
    bar = ctrl_dir / "barrnap.gff3"
    if not bar.exists() and not args.barrnap:
        log("barrnap output absent and --barrnap not given: rDNA from WBPS Rfam (cmscan) + blastn only")
        bar.with_suffix(".skipped").touch()
    if not bar.exists() and args.barrnap:
        (TGT / "tmp").mkdir(exist_ok=True)
        # barrnap 1.10 has no 'euk' kingdom; 'fun' (fungal) models detect eukaryotic 18S/5.8S/28S
        with open(str(bar) + ".tmp", "w") as fh:
            run(["nice", "-n", "10", str(dc.ENVBIN / "barrnap"), "--kingdom", "fun", "--threads", "1", "--quiet",
                 str(REF)], stdout=fh, env={**os.environ, "PATH": f"{dc.ENVBIN}:" + os.environ.get("PATH", ""),
                                     "TMPDIR": str(TGT / "tmp")})
        os.replace(str(bar) + ".tmp", bar)
    bdb = ctrl_dir / "refdb"
    if not Path(str(bdb) + ".nsq").exists() and not Path(str(bdb) + ".00.nsq").exists():
        run([str(dc.ENVBIN / "makeblastdb"), "-in", str(REF), "-dbtype", "nucl", "-out", str(bdb)],
            stdout=subprocess.DEVNULL)
    rb = ctrl_dir / "taenia_rrna_vs_ref.blastn.tsv"
    if not rb.exists():
        with open(rb, "w") as fh:
            run(["nice", "-n", "10", str(dc.ENVBIN / "blastn"), "-task", "megablast", "-query", str(dc.RRNA_REF),
                 "-db", str(bdb), "-evalue", "1e-20", "-num_threads", "1", "-max_target_seqs", "500",
                 "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"], stdout=fh)
    hb = ctrl_dir / "human45S_vs_ref.blastn.tsv"
    if not hb.exists():
        with open(hb, "w") as fh:
            run(["nice", "-n", "10", str(dc.ENVBIN / "blastn"), "-task", "blastn", "-query", str(dc.HUMAN_RDNA),
                 "-db", str(bdb), "-evalue", "1e-10", "-num_threads", "1", "-max_target_seqs", "500",
                 "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"], stdout=fh)
    rr = []
    with gzip.open(dc.WBPS_GFF, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "nucleotide_match" or "rRNA" not in f[8]:
                continue
            nm = parse_attrs(f[8]).get("Name", "")
            if nm == "5S_rRNA" or float(f[5]) < 100:
                continue  # 5S genes are not in the 45S unit; weak (score < 100) hits are degenerate fragments
            rr.append(dict(contig=f[0], start0=int(f[3]) - 1, end=int(f[4]), strand=f[6],
                           rrna={"SSU": "18S", "LSU": "28S", "5": "5.8S"}.get(nm.split("_")[0], nm),
                           barrnap_note=f"Rfam {nm} score {f[5]}", partial=False, source="WBPS_cmscan_rfam"))
    for line in (open(bar) if bar.exists() else []):
        if True:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            nm = parse_attrs(f[8]).get("Name", "rRNA")
            partial = "partial" in f[8]
            nm = "5.8S" if ("5_8S" in nm or "5.8S" in nm) else ("18S" if "18S" in nm else ("28S" if "28S" in nm else nm))
            if nm not in ("18S", "28S", "5.8S"):
                continue
            rr.append(dict(contig=f[0], start0=int(f[3]) - 1, end=int(f[4]), strand=f[6], rrna=nm,
                           barrnap_note=parse_attrs(f[8]).get("product", ""), partial=partial, source="barrnap"))
    bl6 = pd.read_csv(rb, sep="\t", header=None,
                      names="qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen".split())
    hb6 = pd.read_csv(hb, sep="\t", header=None,
                      names="qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen".split())
    rr = pd.DataFrame(rr)
    if len(rr):
        rr = rr[~rr.contig.isin(mito)]  # mitochondrial rRNAs are not part of the rDNA control
    # contigs with blastn hits of Taenia rRNA sequences (>= 90 % id, >= 200 bp)
    bsig = bl6[(bl6.pident >= 90) & (bl6.length >= 100)]
    rcontigs = sorted(set(bsig.sseqid) | set(rr.contig if len(rr) else []))
    unit_rows = []
    for c in rcontigs:
        sub = rr[rr.contig == c] if len(rr) else pd.DataFrame()
        bs = bsig[bsig.sseqid == c]
        hs = hb6[(hb6.sseqid == c)]
        blk_b = dc.merge_blocks([(min(s, e) - 1, max(s, e)) for s, e in zip(bs.sstart, bs.send)])
        blk_r = dc.merge_blocks([(a, b) for a, b in zip(sub.start0, sub.end)]) if len(sub) else []
        allb = dc.merge_blocks(blk_b + blk_r)
        hblk = dc.merge_blocks([(min(s, e) - 1, max(s, e)) for s, e, pi, ln in zip(hs.sstart, hs.send, hs.pident, hs.length)
                                if pi >= 90 and ln >= 70])
        kinds = set(sub.rrna.str.replace("rRNA", "").str.strip("_")) if len(sub) else set()
        unit_rows.append(dict(contig=c, contig_len=clen[c],
                              rrna_features=";".join(f"{x.source}:{x.rrna}:{x.start0}-{x.end}{'(partial)' if x.partial else ''}"
                                                     for x in sub.itertuples()) if len(sub) else "",
                              has_18S=any(k.startswith("18S") for k in kinds), has_5_8S=any(k.startswith("5_8S") or k.startswith("5.8S") for k in kinds),
                              has_28S=any(k.startswith("28S") for k in kinds),
                              blastn_taenia_rrna_bp=sum(b - a for a, b in blk_b),
                              rdna_bp=sum(b - a for a, b in allb),
                              human45S_ge90_bp=sum(b - a for a, b in hblk),
                              max_identity_taenia_rrna_ge100bp=float(bl6[(bl6.sseqid == c) & (bl6.length >= 100)].pident.max())
                              if ((bl6.sseqid == c) & (bl6.length >= 100)).any() else np.nan))
        # positive control = rDNA that is T. solium/Taenia rDNA (>= 97 % to a Taenia rRNA sequence);
        # other rRNA-like segments (Rfam/barrnap only, or < 97 %) are kept as a separate class
        mx = unit_rows[-1]["max_identity_taenia_rrna_ge100bp"]
        rcls = "rDNA" if (np.isfinite(mx) and mx >= 97) else "rRNA_like_other"
        unit_rows[-1]["control_class"] = rcls
        add(target_id=f"RDNA|{c}", cls=rcls, contig=c, parent="rDNA", feature_type="rRNA_genes", blocks=allb,
            note=f"Rfam/barrnap+blastn rRNA segments; max identity to Taenia rRNA {mx}; {sum(b-a for a,b in hblk)} bp >= 90% identical to human 45S (host cross-mapping possible)")
        nonhost = dc.subtract_blocks(allb, hblk)
        if nonhost and hblk:
            add(target_id=f"RDNA|{c}|not_host_conserved", cls=rcls, contig=c, parent="rDNA",
                feature_type="rRNA_genes_taenia_specific", blocks=nonhost,
                note="rDNA segments excluding >= 90% identity to human 45S over >= 70 bp")
    pd.DataFrame(unit_rows).to_csv(RES / "rdna_units.tsv", sep="\t", index=False)
    if len(rr):
        rr.to_csv(ctrl_dir / "barrnap_rrna.tsv", sep="\t", index=False)
    log(f"rDNA: {len(rcontigs)} contigs; barrnap features: {rr.rrna.value_counts().to_dict() if len(rr) else {}}")

    # ---------------- all WBPS protein-coding genes (CDS union) ----------------
    fam_genes = set(onca.gene_id)
    for g, (c, a, b, s, bt) in genes.items():
        if g not in gcds or c not in clen:
            continue
        ex = dc.merge_blocks([(x, y) for cc, x, y in gcds[g]])
        add(target_id=f"GENE|{g}|CDS_union", cls="wbps_gene", contig=c, strand=s, parent=g, feature_type="CDS_union",
            blocks=ex, locus_start1=a + 1, locus_end=b, existing_model=g,
            note="oncA_like" if g in fam_genes else "")

    # ---------------- genome-wide 1-kb windows ----------------
    for c, L in zip(fai.contig, fai.length):
        for a in range(0, L, WIN):
            b = min(L, a + WIN)
            rows.append(dict(target_id=f"WIN|{c}:{a}", cls="window_1kb", contig=c, strand=".", parent="",
                             feature_type="window", blocks=f"{a}-{b}", start0=a, end=b, n_blocks=1, length=b - a,
                             contig_len=L))

    T = pd.DataFrame(rows)
    T = T.rename(columns={"cls": "class"})
    log(f"{len(T):,} targets")

    # ---------------- per-target sequence features ----------------
    blk = dc.explode_blocks(T, fai)
    N = len(T)
    isgc = ((codes == 2) | (codes == 3)).astype(np.int8)
    isacgt = (codes > 0).astype(np.int8)
    gc = dc.block_sums(dc.prefix(isgc), blk, N)
    acgt_cs = dc.prefix(isacgt)
    acgt = dc.block_sums(acgt_cs, blk, N)
    T["gc"] = np.where(acgt > 0, gc / np.maximum(acgt, 1), np.nan)
    T["frac_N"] = np.where(T.length > 0, 1 - acgt / np.maximum(T.length, 1), np.nan)
    # GC in fragment context: each block extended by 100 bp, clipped to its contig
    ext = blk.copy()
    cid = np.searchsorted(fai.offset.values, blk["gs"].values, side="right") - 1
    ext["gs"] = np.maximum(blk["gs"].values - 100, fai.offset.values[cid])
    ext["ge"] = np.minimum(blk["ge"].values + 100, fai.offset.values[cid] + fai.length.values[cid])
    gcc = dc.block_sums(dc.prefix(isgc), ext, N)
    acc = dc.block_sums(acgt_cs, ext, N)
    T["gc_ctx100"] = np.where(acc > 0, gcc / np.maximum(acc, 1), np.nan)
    del isgc, isacgt
    rm = np.load(TGT / "repeat_mask.npy")
    T["repeat_frac"] = np.where(T.length > 0, dc.block_sums(dc.prefix(rm.astype(np.int8)), blk, N) / np.maximum(T.length, 1), np.nan)
    del rm
    for k in (74, 100):
        mp = np.load(TGT / f"mapp_k{k}.npy")
        T[f"map{k}"] = np.where(T.length > 0, dc.block_sums(dc.prefix(mp), blk, N) / 100.0 / np.maximum(T.length, 1), np.nan)
        # fraction of positions with per-base mappability >= 0.5
        T[f"map{k}_ge50"] = np.where(T.length > 0, dc.block_sums(dc.prefix((mp >= 50).astype(np.int8)), blk, N) / np.maximum(T.length, 1), np.nan)
        del mp

    # ---------------- pairwise identity among family + oncA-like loci ----------------
    loci = T[(T.feature_type == "gene_span") & T["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"])]
    fa = TGT / "family_loci_spans.fa"
    with open(fa, "w") as fh:
        for r in loci.itertuples():
            rr_ = fai[fai.contig == r.contig].iloc[0]
            s = dc.contig_seq(codes, rr_)[int(r.start0):int(r.end)]
            fh.write(f">{r.parent}\n{s}\n")
    pw = TGT / "family_spans_allvsall.blastn.tsv"
    run(["nice", "-n", "10", str(dc.ENVBIN / "blastn"), "-task", "blastn", "-query", str(fa), "-subject", str(fa),
         "-evalue", "1e-5", "-dust", "no",
         "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen",
         "-out", str(pw)])
    gw = TGT / "family_spans_vs_genome.blastn.tsv"
    run(["nice", "-n", "10", str(dc.ENVBIN / "blastn"), "-task", "blastn", "-query", str(fa), "-db", str(bdb),
         "-evalue", "1e-5", "-dust", "no", "-num_threads", "1", "-max_target_seqs", "1000", "-max_hsps", "50",
         "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen",
         "-out", str(gw)])
    cols = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen".split()
    P = pd.read_csv(pw, sep="\t", header=None, names=cols)
    P = P[P.qseqid != P.sseqid]
    P.to_csv(RES / "family_pairwise_identity_hsps.tsv", sep="\t", index=False)
    # loci overlapping in the assembly (e.g. L033/L034) share sequence by construction
    span = {r.parent: (r.contig, int(r.start0), int(r.end)) for r in loci.itertuples()}

    def ovl(a, b):
        ca, xa, ya = span[a]
        cb, xb, yb = span[b]
        return ca == cb and xa < yb and xb < ya

    summ = []
    for (q, s), g in P.groupby(["qseqid", "sseqid"]):
        best = g.sort_values("bitscore", ascending=False).iloc[0]
        q90 = g[(g.pident >= 90) & (g.length >= 70)]
        q95 = g[(g.pident >= 95) & (g.length >= 100)]
        summ.append(dict(locus_a=q, locus_b=s, overlapping_in_assembly=ovl(q, s), best_hsp_pident=best.pident,
                         best_hsp_length=best.length, best_hsp_bitscore=best.bitscore,
                         ge90id_ge70bp_hsps=len(q90), ge90id_aligned_bp_on_a=int(q90.length.sum()),
                         ge95id_ge100bp_hsps=len(q95), max_pident_ge70bp=g[g.length >= 70].pident.max() if (g.length >= 70).any() else np.nan))
    S = pd.DataFrame(summ)
    S.to_csv(RES / "family_pairwise_identity.tsv", sep="\t", index=False)

    def components(edges, nodes):
        parent = {x: x for x in nodes}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a, b in edges:
            parent[find(a)] = find(b)
        comp = {}
        for x in nodes:
            comp.setdefault(find(x), []).append(x)
        return comp

    nodes = list(span)
    groups = {}
    for name, crit in (("mmg90", (S.ge90id_ge70bp_hsps > 0)), ("mmg95", (S.ge95id_ge100bp_hsps > 0))):
        comp = components(list(zip(S[crit].locus_a, S[crit].locus_b)), nodes)
        gid = {}
        k = 0
        for root, mem in sorted(comp.items(), key=lambda kv: (-len(kv[1]), sorted(kv[1])[0])):
            if len(mem) == 1:
                gid[mem[0]] = ""
            else:
                k += 1
                for m in mem:
                    gid[m] = f"{name}_{k:02d}"
        groups[name] = gid
    # per-locus: fraction of CDS covered by >= 90 % / >= 70 bp HSPs to other family loci, and to non-family genome
    cds_by_locus = {r.parent: dc.str_to_blocks(r.blocks) for r in T[(T.feature_type == "CDS_union") &
                    T["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"])].itertuples()}
    G = pd.read_csv(gw, sep="\t", header=None, names=cols)
    G = G[(G.pident >= 90) & (G.length >= 70)]
    fam_iv = [(c, a, b) for c, lst in fam_spans.items() for a, b, _ in lst]
    mm_rows = []
    for l in nodes:
        c0, s0, e0 = span[l]
        cds = cds_by_locus.get(l, [])
        g = G[G.qseqid == l]
        selfhit = (g.sseqid == c0) & (np.minimum(g.sstart, g.send) - 1 < e0) & (np.maximum(g.sstart, g.send) > s0)
        g = g[~selfhit]
        isfam = np.array([any(cc == sc and x < max(ss, se) and min(ss, se) - 1 < y for cc, x, y in fam_iv)
                          for sc, ss, se in zip(g.sseqid, g.sstart, g.send)], dtype=bool) if len(g) else np.zeros(0, bool)

        def cov(sub):
            bl = dc.merge_blocks([(s0 + a - 1, s0 + b) for a, b in zip(sub.qstart, sub.qend)])
            inter = 0
            for a, b in cds:
                for x, y in bl:
                    inter += max(0, min(b, y) - max(a, x))
            return inter / max(1, sum(b - a for a, b in cds))
        mm_rows.append(dict(locus=l, contig=c0, start0=s0, end=e0, mmg90=groups["mmg90"][l], mmg95=groups["mmg95"][l],
                            cds_frac_shared_ge90_family=cov(g[isfam]) if len(g) else 0.0,
                            cds_frac_shared_ge90_nonfamily=cov(g[~isfam]) if len(g) else 0.0,
                            n_nonfamily_ge90_hits=int((~isfam).sum()) if len(g) else 0,
                            nonfamily_hit_contigs=",".join(sorted(set(g[~isfam].sseqid)))[:500] if len(g) else ""))
    MM = pd.DataFrame(mm_rows)
    MM.to_csv(RES / "family_multimap_groups.tsv", sep="\t", index=False)
    mmap = MM.set_index("locus")
    for col in ("mmg90", "mmg95", "cds_frac_shared_ge90_family", "cds_frac_shared_ge90_nonfamily"):
        T[col] = T.parent.map(mmap[col]) if col in mmap else ""
    T.loc[~T["class"].isin(["OAF_modelled", "OAF_orf_fragment", "oncA_like"]), ["mmg90", "mmg95"]] = ""

    # overlaps between family / oncA-like targets (e.g. TsM_000552000 is both)
    olap = []
    for cls_, ft, c, par, a0, e0 in zip(T["class"], T.feature_type, T.contig, T.parent, T.start0, T.end):
        if ft != "gene_span" or cls_ not in ("OAF_modelled", "OAF_orf_fragment", "oncA_like"):
            olap.append("")
            continue
        o = [lid for a, b, lid in fam_spans.get(c, []) if lid not in (par, "oncA:" + str(par)) and a < e0 and a0 < b]
        olap.append(",".join(o))
    T["overlapping_family_loci"] = olap

    order_cols = ["target_id", "class", "contig", "start0", "end", "strand", "parent", "feature_type", "named_antigen",
                  "subfamily", "subfamily_bestseed", "completeness", "model_tier", "contig_edge", "contig_len",
                  "locus_start1", "locus_end", "existing_model", "n_blocks", "blocks", "length", "gc", "gc_ctx100",
                  "frac_N", "repeat_frac", "map74", "map74_ge50", "map100", "map100_ge50", "mmg90", "mmg95",
                  "cds_frac_shared_ge90_family", "cds_frac_shared_ge90_nonfamily", "overlapping_family_loci", "note"]
    for c in order_cols:
        if c not in T:
            T[c] = ""
    T = T[order_cols]
    for c in ("start0", "end", "locus_start1", "locus_end"):
        T[c] = T[c].astype("Int64")
    T.to_csv(RES / "targets.tsv", sep="\t", index=False, float_format="%.4f")
    T[T["class"] != "window_1kb"].assign(bed_start=T.start0, bed_end=T.end)[["contig", "start0", "end", "target_id"]] \
        .dropna().to_csv(TGT / "targets_nonwindow.bed", sep="\t", index=False, header=False)
    log("class counts:\n" + T.groupby(["class", "feature_type"]).size().to_string())


if __name__ == "__main__":
    main()
