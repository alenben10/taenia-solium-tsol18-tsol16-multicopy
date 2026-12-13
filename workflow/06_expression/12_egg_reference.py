#!/usr/bin/env python3
"""Brief A, step 12: genome partition used by the egg-evidence calibration (+ shared helper functions).

Run as a script, it builds data/rnaseq/egg_calibration/reference/:
  contigs.tsv         contig, length, global offset, rDNA / mtDNA-like bp and contig class
  genes.tsv           every WBPS19 gene: span, strand, exons (1-based), exonic length, introns, exonic GC,
                      repeat fraction, salmon-collapsed flag
  introns.tsv         every annotated intron (1-based inclusive first/last intronic base, = junction convention)
  masks.npz           merged global intervals: exons, gene spans, rDNA, mtDNA-like, assembly gaps, repeats,
                      OAF loci, and the eligible intergenic space for the null (two distances)
  minimap2_*.paf      alignments of Taenia rRNA / T. solium mtDNA to the genome (defines rDNA / mtDNA-like)
Imported (importlib), it provides load_reference(), load_fragments(), overlaps_any(), count_fragments().

Definitions
* Genome: data/antigen_family/genomes_tsol/tsol_wbps.fa (= WBPS19 PRJNA170813, the HISAT2 reference).
* Genes/exons: WBPS19 GFF3 `exon` features (models are CDS-only; exon == CDS except for non-translating models),
  merged per gene. Introns: gaps between consecutive exons of each transcript.
* rDNA: regions covered by minimap2 (-x asm20) alignments of the 50 INSDC Taenia 18S/28S/ITS records
  (data/rnaseq/ref/host/Taenia_rRNA.fa) with >= 80 % identity over >= 200 bp, plus the contigs named in the
  module README (scaffold_02185, contig_01891). mtDNA-like: alignments of T. solium mtDNA (AB086256.1,
  MW718881.1) with >= 85 % identity over >= 200 bp. A contig with >= 50 % of its length in such regions is
  classed rDNA / mtDNA-like as a whole.
* Eligible intergenic space for the null (rule): >= D bp from every WBPS19 gene span (any strand) AND from every
  OAF locus of results/antigen_family/family_loci.tsv (assembly_tag tsol_wbps, 71 loci); not on rDNA / mtDNA-like
  contigs and >= 1 kb from any rDNA / mtDNA-like region; >= 50 bp from any assembly gap (N); D = 2,000 (primary)
  and D = 10,000 ("far from genes" variant).
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import gzip, re, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = _ap.env_bin("adhesome-quant")
GENOME = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"
GFF = ROOT / "data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
REFD = ROOT / "data/rnaseq/egg_calibration/reference"
CAL = ROOT / "data/rnaseq/egg_calibration"
NAMED_RDNA = ["pathogen_TSM_scaffold_02185", "pathogen_TSM_contig_01891"]
DISTANCES = {"primary_2kb": 2000, "far_10kb": 10000}
LENGTH_BINS = [0, 300, 500, 1000, 2000, 4000, 10 ** 9]
LENGTH_LABELS = ["<300", "300-499", "500-999", "1000-1999", "2000-3999", ">=4000"]


# ---------------------------------------------------------------- interval helpers (global, 0-based half-open)
def merge(s, e):
    s = np.asarray(s, dtype=np.int64); e = np.asarray(e, dtype=np.int64)
    if len(s) == 0:
        return s, e
    o = np.argsort(s, kind="stable"); s, e = s[o], e[o]
    emax = np.maximum.accumulate(e)
    new = np.ones(len(s), bool); new[1:] = s[1:] > emax[:-1]
    idx = np.flatnonzero(new)
    return s[idx], np.maximum.reduceat(e, idx)


def overlaps_any(qs, qe, ms, me):
    """bool per query interval [qs,qe): overlaps any merged interval [ms,me)."""
    if len(ms) == 0:
        return np.zeros(len(qs), bool)
    i = np.searchsorted(me, qs, side="right")
    ok = i < len(ms)
    out = np.zeros(len(qs), bool)
    out[ok] = ms[i[ok]] < qe[ok]
    return out


def covered_bp(qs, qe, ms, me):
    """bp of each query interval covered by merged intervals (loop-free via prefix sums on boundaries)."""
    # cumulative covered length up to position x: C(x) = sum over intervals of clip(x - s, 0, e - s)
    cum = np.concatenate([[0], np.cumsum(me - ms)])

    def C(x):
        k = np.searchsorted(ms, x, side="right")  # intervals starting before x
        full = cum[np.maximum(k - 1, 0)]
        last_s = ms[np.maximum(k - 1, 0)]; last_e = me[np.maximum(k - 1, 0)]
        part = np.clip(x - last_s, 0, last_e - last_s)
        return np.where(k > 0, full + part, 0)
    return C(qe) - C(qs)


def mask_to_intervals(mask):
    d = np.diff(np.concatenate([[0], mask.view(np.int8), [0]]))
    return np.flatnonzero(d == 1).astype(np.int64), np.flatnonzero(d == -1).astype(np.int64)


# ---------------------------------------------------------------- loaders
def load_genome_arrays():
    import pysam
    fa = pysam.FastaFile(str(GENOME))
    names = list(fa.references); lens = np.array(fa.lengths, dtype=np.int64)
    off = np.concatenate([[0], np.cumsum(lens)[:-1]])
    seq = np.empty(int(lens.sum()), dtype=np.uint8)
    for n, o, L in zip(names, off, lens):
        seq[o:o + L] = np.frombuffer(fa.fetch(n).upper().encode(), dtype=np.uint8)
    return names, lens, off, seq


def load_reference():
    c = pd.read_csv(REFD / "contigs.tsv", sep="\t")
    g = pd.read_csv(REFD / "genes.tsv", sep="\t")
    it = pd.read_csv(REFD / "introns.tsv", sep="\t")
    m = dict(np.load(REFD / "masks.npz"))
    return dict(contigs=c, genes=g, introns=it, masks=m, offset=dict(zip(c.contig, c.offset)))


def load_fragments(label, ref):
    """segments with global coordinates sorted by start; fragment arrays; contig index -> global offset."""
    z = np.load(CAL / f"{label}.fragments.npz")
    names = z["contigs"]; off = np.array([ref["offset"][n] for n in names], dtype=np.int64)
    gs = off[z["seg_ctg"]] + z["seg_s"]; ge = off[z["seg_ctg"]] + z["seg_e"]
    o = np.argsort(gs, kind="stable")
    F = dict(gs=gs[o], ge=ge[o], f=z["seg_f"][o].astype(np.int64), mq=z["seg_mq"][o], nh=z["seg_nh"][o],
             n_frag=len(z["f_unique"]), f_unique=z["f_unique"].astype(bool), f_mq=z["f_mq"],
             f_spliced=z["f_spliced"].astype(bool), f_nm=z["f_nm"] if "f_nm" in z else None,
             f_alen=z["f_alen"] if "f_alen" in z else None)
    F["lmax"] = int((F["ge"] - F["gs"]).max())
    # fragment anchor = leftmost segment start (one point per fragment, for window counts)
    anc = np.full(F["n_frag"], np.iinfo(np.int64).max); np.minimum.at(anc, F["f"], F["gs"]); F["f_anchor"] = anc
    return F


def count_fragments(F, fs, fe, fid, n_feat, return_pairs=False):
    """Number of distinct fragments with >= 1 aligned segment overlapping any interval of each feature.
    fs/fe/fid: global 0-based half-open intervals and their feature index. Returns dict of arrays
    all / unique (fragment NH==1) / mapq10 (fragment max MAPQ >= 10)."""
    fs = np.asarray(fs, np.int64); fe = np.asarray(fe, np.int64); fid = np.asarray(fid, np.int64)
    lo = np.searchsorted(F["gs"], fs - F["lmax"], side="left")
    hi = np.searchsorted(F["gs"], fe, side="left")
    cnt = np.maximum(hi - lo, 0)
    out = {k: np.zeros(n_feat, np.int64) for k in ("all", "unique", "mapq10")}
    tot = int(cnt.sum())
    if tot == 0:
        return (out, np.zeros(0, np.int64), np.zeros(0, np.int64)) if return_pairs else out
    rep = np.repeat(np.arange(len(fs)), cnt)
    start = np.repeat(lo - np.concatenate([[0], np.cumsum(cnt)[:-1]]), cnt)
    cand = np.arange(tot) + start
    keep = F["ge"][cand] > fs[rep]
    rep, cand = rep[keep], cand[keep]
    key = np.unique(fid[rep] * F["n_frag"] + F["f"][cand])
    feat = key // F["n_frag"]; frag = key % F["n_frag"]
    out["all"] = np.bincount(feat, minlength=n_feat)
    out["unique"] = np.bincount(feat, weights=F["f_unique"][frag], minlength=n_feat).astype(np.int64)
    out["mapq10"] = np.bincount(feat, weights=(F["f_mq"][frag] >= 10), minlength=n_feat).astype(np.int64)
    return (out, feat, frag) if return_pairs else out


def length_class(L):
    return pd.cut(np.asarray(L), LENGTH_BINS, right=False, labels=LENGTH_LABELS).astype(str)


# ---------------------------------------------------------------- builder
def parse_gff():
    genes, tx_exons, tx2g = {}, {}, {}
    rep = []
    with gzip.open(GFF, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            p = l.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            t = p[2]
            if t == "gene":
                genes[a["ID"][5:]] = (p[0], int(p[3]), int(p[4]), p[6])
            elif t in ("mRNA", "transcript", "nontranslating_transcript", "pseudogenic_transcript") or \
                    (a.get("ID", "").startswith("transcript:") and a.get("Parent", "").startswith("gene:")):
                tx2g[a["ID"].split(":", 1)[1]] = a["Parent"].split(":", 1)[1]
            elif t == "exon":
                for par in a["Parent"].split(","):
                    tx_exons.setdefault(par.split(":", 1)[1], []).append((int(p[3]), int(p[4])))
            elif t in ("repeat_region", "low_complexity_region", "tandem_repeat"):
                rep.append((p[0], int(p[3]), int(p[4])))
    return genes, tx_exons, tx2g, rep


def run_minimap(query, out, min_id, min_len):
    if not out.exists():
        with open(out, "w") as fh:
            subprocess.run([f"{ENVBIN}/minimap2", "-x", "asm20", "-c", "-t", "1", "-N", "200", "--secondary=yes",
                            str(GENOME), str(query)], stdout=fh, stderr=subprocess.DEVNULL, check=True)
    rows = []
    for l in open(out):
        p = l.split("\t")
        ident = int(p[9]) / max(1, int(p[10]))
        if ident >= min_id and int(p[10]) >= min_len:
            rows.append((p[5], int(p[7]), int(p[8]), ident))
    return rows


def build():
    REFD.mkdir(parents=True, exist_ok=True)
    names, lens, off, seq = load_genome_arrays()
    O = dict(zip(names, off))
    genes, tx_exons, tx2g, rep = parse_gff()
    # salmon-collapsed identical genes (not assessable by salmon; still assessable by alignment)
    col = pd.read_csv(ROOT / "results/expression/salmon_collapsed_identical_genes.tsv", sep="\t")
    collapsed = set(col.astype(str).values.ravel())
    isg = (seq == ord("G")) | (seq == ord("C")); isn = seq == ord("N")
    cgc = np.concatenate([[0], np.cumsum(isg, dtype=np.int64)])
    cn = np.concatenate([[0], np.cumsum(isn, dtype=np.int64)])
    np.save(REFD / "gc_cumsum.npy", cgc); np.save(REFD / "n_cumsum.npy", cn)
    # repeats
    rs, re_ = merge([O[c] + s - 1 for c, s, e in rep if c in O], [O[c] + e for c, s, e in rep if c in O])
    # rDNA / mtDNA-like via minimap2
    H = ROOT / "data/rnaseq/ref/host"
    rd = run_minimap(H / "Taenia_rRNA.fa", REFD / "minimap2_taenia_rRNA.paf", 0.80, 200)
    mt = run_minimap(H / "Tsolium_mtDNA.fa", REFD / "minimap2_tsolium_mtDNA.paf", 0.85, 200)
    rds, rde = merge([O[c] + s for c, s, e, i in rd], [O[c] + e for c, s, e, i in rd])
    mts, mte = merge([O[c] + s for c, s, e, i in mt], [O[c] + e for c, s, e, i in mt])
    cs = off; ce = off + lens
    rd_bp = covered_bp(cs, ce, rds, rde); mt_bp = covered_bp(cs, ce, mts, mte)
    cls = np.where(np.isin(names, NAMED_RDNA) | (rd_bp >= 0.5 * lens), "rDNA",
                   np.where(mt_bp >= 0.5 * lens, "mtDNA_like", "nuclear"))
    contigs = pd.DataFrame(dict(contig=names, length=lens, offset=off, rDNA_bp=rd_bp, mtDNA_like_bp=mt_bp,
                                n_bp=cn[ce] - cn[cs], contig_class=cls))
    contigs.to_csv(REFD / "contigs.tsv", sep="\t", index=False)
    # whole rDNA / mt contigs become regions too
    rds, rde = merge(np.concatenate([rds, cs[cls == "rDNA"]]), np.concatenate([rde, ce[cls == "rDNA"]]))
    mts, mte = merge(np.concatenate([mts, cs[cls == "mtDNA_like"]]), np.concatenate([mte, ce[cls == "mtDNA_like"]]))
    # genes, exons, introns
    g_ex = {}
    irows = []
    for tx, ex in tx_exons.items():
        g = tx2g.get(tx)
        if g is None:
            continue
        ex = sorted(ex)
        g_ex.setdefault(g, []).extend(ex)
        for k in range(len(ex) - 1):
            irows.append((g, tx, genes[g][0], ex[k][1] + 1, ex[k + 1][0] - 1))
    grows = []
    ex_s, ex_e = [], []
    for g, (c, s, e, st) in genes.items():
        ex = g_ex.get(g, [(s, e)])
        ms, me = merge([x[0] - 1 for x in ex], [x[1] for x in ex])
        ex_s.extend(O[c] + ms); ex_e.extend(O[c] + me)
        L = int((me - ms).sum())
        gs_, ge_ = O[c] + ms, O[c] + me
        gc = int(sum(cgc[b] - cgc[a] for a, b in zip(gs_, ge_)))
        nn = int(sum(cn[b] - cn[a] for a, b in zip(gs_, ge_)))
        rp = int(covered_bp(gs_, ge_, rs, re_).sum())
        grows.append(dict(gene_id=g, contig=c, start=s, end=e, strand=st, n_exons=len(ms), exonic_length=L,
                          exons=",".join(f"{a + 1}-{b}" for a, b in zip(ms, me)), gc_exonic=round(gc / max(1, L - nn), 4),
                          repeat_frac_exonic=round(rp / max(1, L), 4), salmon_collapsed=g in collapsed))
    gt = pd.DataFrame(grows)
    gt["n_introns_annotated"] = gt.gene_id.map(pd.Series([r[0] for r in irows]).value_counts()).fillna(0).astype(int)
    gt["contig_class"] = gt.contig.map(dict(zip(names, cls)))
    gsp_s = np.array([O[c] + s - 1 for c, s in zip(gt.contig, gt.start)])
    gsp_e = np.array([O[c] + e for c, e in zip(gt.contig, gt.end)])
    gt["overlaps_rDNA_or_mt_region"] = overlaps_any(gsp_s, gsp_e, *merge(np.r_[rds, mts], np.r_[rde, mte]))
    gt.to_csv(REFD / "genes.tsv", sep="\t", index=False)
    it = pd.DataFrame(irows, columns=["gene_id", "transcript_id", "contig", "intron_start", "intron_end"]).drop_duplicates(
        ["gene_id", "contig", "intron_start", "intron_end"])
    it["length"] = it.intron_end - it.intron_start + 1
    it.to_csv(REFD / "introns.tsv", sep="\t", index=False)
    exs, exe = merge(ex_s, ex_e); gss, gse = merge(gsp_s, gsp_e)
    # OAF loci
    fl = pd.read_csv(ROOT / "results/antigen_family/family_loci.tsv", sep="\t")
    fl = fl[fl.assembly_tag == "tsol_wbps"]
    oafs, oafe = merge([O[c] + s - 1 for c, s in zip(fl.contig, fl.start)], [O[c] + e for c, e in zip(fl.contig, fl.end)])
    # gaps
    gps, gpe = mask_to_intervals(isn)
    total = int(lens.sum())
    masks = dict(exon_s=exs, exon_e=exe, genespan_s=gss, genespan_e=gse, rdna_s=rds, rdna_e=rde, mt_s=mts, mt_e=mte,
                 gap_s=gps, gap_e=gpe, rep_s=rs, rep_e=re_, oaf_s=oafs, oaf_e=oafe, contig_s=cs, contig_e=ce)
    for lab, D in DISTANCES.items():
        ok = np.ones(total, bool)
        for s_, e_, pad in ((gss, gse, D), (oafs, oafe, D), (rds, rde, 1000), (mts, mte, 1000), (gps, gpe, 50)):
            for a, b in zip(np.maximum(s_ - pad, 0), np.minimum(e_ + pad, total)):
                ok[a:b] = False
        for a, b, k in zip(cs, ce, cls):
            if k != "nuclear":
                ok[a:b] = False
        ok[cs] = False   # first base of every contig: eligible runs never cross a contig boundary
        el_s, el_e = mask_to_intervals(ok)
        masks[f"elig_{lab}_s"], masks[f"elig_{lab}_e"] = el_s, el_e
    np.savez_compressed(REFD / "masks.npz", **masks)
    print(f"contigs {len(names)} (rDNA {np.sum(cls == 'rDNA')}, mtDNA-like {np.sum(cls == 'mtDNA_like')}); genes {len(gt)}; "
          f"introns {len(it)}; eligible bp " + ", ".join(f"{k}={int((masks[f'elig_{k}_e'] - masks[f'elig_{k}_s']).sum())}" for k in DISTANCES))


if __name__ == "__main__":
    build()
