#!/usr/bin/env python
"""32: per site x run allele counts, depth context, coding consequence, published-sequence carriers
and classification at the antigen-family loci (agent C2).

Input: bcftools calls from 31 (illumina_q0/q20.bcftools.vcf.gz; union of sites), family BAMs from 30,
depth tables of agent B, curated models (family_loci.tsv exons + protein) and WBPS models (oncA-like).
Output: results/read_based/variants_family_loci.tsv (long: one row per site x run, 7 runs) and helper
tables in data/reads/variants/family/.

Allele counting (primary record; pysam, own code):
  * reads with flag UNMAP/SECONDARY/QCFAIL/DUP are skipped (supplementary kept, as bcftools);
  * counted per FRAGMENT (query name): if both mates (or a primary + supplementary piece) cover the
    site, agreeing alleles count once; disagreeing alleles -> the one with the higher base quality,
    discarded if equal (n_overlap_conflict reported);
  * SNVs: base quality >= 20 (raw qualities, no BAQ); indels: the read must span the whole
    left/right-shift window of the indel (repeat-equivalent placements accepted as the same event);
    no base-quality filter on indels;
  * two MAPQ modes: all alignments (MAPQ >= 0) and MAPQ >= 20.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from pyfaidx import Fasta

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)

OUT = fc.VARDIR
SKIP = 0x4 | 0x100 | 0x200 | 0x400
MIN_BQ = 20
# per-run window null (2.5-97.5 % of GC-corrected 1-kb windows at single-copy BUSCO genes;
# results/read_based/depth_headlines.md section 1)
WIN_NULL = {"SRR524725": (0.71, 1.45), "SRR646564": (0.79, 1.25), "SRR650708": (0.78, 1.30)}
MIN_DP = {"illumina": 10, "454": 5, "zambia": 5}
REF = Fasta(str(fc.REF))


def platform(run):
    return "illumina" if run in fc.ILLUMINA else ("454" if run in fc.R454 else "zambia")


# ------------------------------------------------------------------ sites
def load_sites():
    recs = {}
    for q in (0, 20):
        vf = pysam.VariantFile(str(OUT / f"illumina_q{q}.bcftools.vcf.gz"))
        samples = list(vf.header.samples)
        for r in vf:
            alt = r.alts[0]
            if alt == "<*>":
                continue
            k = (r.chrom, r.pos, r.ref, alt)
            d = recs.setdefault(k, dict(contig=r.chrom, pos=r.pos, ref=r.ref, alt=alt, called_q0=False,
                                        called_q20=False))
            d[f"called_q{q}"] = True
            d[f"qual_q{q}"] = round(r.qual, 1)
            for s in samples:
                gt = r.samples[s]["GT"]
                d[f"bcf_gt_q{q}_{s}"] = "/".join("." if x is None else str(x) for x in gt)
                ad = r.samples[s]["AD"]
                d[f"bcf_ad_q{q}_{s}"] = ",".join(str(x) for x in ad)
    # freebayes (pooled-continuous) sites: union
    for q in (0, 20):
        vf = pysam.VariantFile(str(OUT / f"illumina_q{q}.freebayes.vcf.gz"))
        for r in vf:
            alt = r.alts[0] if r.alts else None
            if alt is None or alt in ("*", "<*>") or "N" in r.ref.upper() or "N" in alt.upper() or alt == r.ref:
                continue
            k = (r.chrom, r.pos, r.ref, alt)
            d = recs.setdefault(k, dict(contig=r.chrom, pos=r.pos, ref=r.ref, alt=alt, called_q0=False,
                                        called_q20=False))
            d[f"called_fb_q{q}"] = True
            d[f"qual_fb_q{q}"] = round(r.qual, 1)
    S = pd.DataFrame(recs.values())
    for c in ("called_fb_q0", "called_fb_q20"):
        S[c] = S[c].fillna(False).astype(bool) if c in S else False
    S["callers"] = [";".join(n for n, f in (("bcftools_q0", a), ("bcftools_q20", b), ("freebayes_q0", c), ("freebayes_q20", d))
                             if f) for a, b, c, d in zip(S.called_q0, S.called_q20, S.called_fb_q0, S.called_fb_q20)]
    S["type"] = np.where((S.ref.str.len() == 1) & (S.alt.str.len() == 1), "SNV", "indel")
    S = S.sort_values(["contig", "pos", "ref", "alt"]).reset_index(drop=True)
    return S


def shift_window(contig, pos, ref, alt):
    """For an indel (VCF, left-aligned, anchor base at pos) return the 1-based anchor positions
    [pos, pos_right] of all equivalent placements plus (type, length, inserted seq)."""
    seq = REF[contig]
    if len(ref) > len(alt):
        typ, L, ins = "D", len(ref) - len(alt), ""
        dseq = ref[len(alt):]
        p = pos
        # shift right while the deleted sequence can rotate
        while True:
            nxt = str(seq[p + L:p + L + 1]).upper()  # base after the deletion (0-based p+L == 1-based p+L+1)
            if nxt and nxt == dseq[0]:
                dseq = dseq[1:] + nxt
                p += 1
            else:
                break
        return pos, p, typ, L, ""
    else:
        typ, L, iseq = "I", len(alt) - len(ref), alt[len(ref):]
        p = pos
        while True:
            nxt = str(seq[p:p + 1]).upper()  # 1-based p+1
            if nxt and nxt == iseq[0]:
                iseq = iseq[1:] + nxt
                p += 1
            else:
                break
        return pos, p, typ, L, alt[len(ref):]


def rotations(s):
    return {s[i:] + s[:i] for i in range(len(s))} if s else {""}


def read_indels(read):
    """list of (anchor_pos1, type, length, inserted_seq) for one alignment."""
    ev = []
    rpos = read.reference_start  # 0-based
    qpos = 0
    seq = read.query_sequence or ""
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            rpos += ln
            qpos += ln
        elif op == 1:
            ev.append((rpos, "I", ln, seq[qpos:qpos + ln].upper()))  # anchor = base before: 1-based rpos
            qpos += ln
        elif op == 2:
            ev.append((rpos, "D", ln, ""))
            rpos += ln
        elif op == 3:
            rpos += ln
        elif op == 4:
            qpos += ln
    return ev


def qpos_at(read, ref0):
    rpos = read.reference_start
    qpos = 0
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            if rpos <= ref0 < rpos + ln:
                return qpos + (ref0 - rpos)
            rpos += ln
            qpos += ln
        elif op in (2, 3):
            if rpos <= ref0 < rpos + ln:
                return None  # deleted / skipped
            rpos += ln
        elif op in (1, 4):
            qpos += ln
    return None


def count_site(bam, site, minmq):
    """returns dict of counts for one site and one MAPQ threshold."""
    contig, pos, ref, alt = site.contig, int(site.pos), site.ref, site.alt
    frag = defaultdict(list)  # qname -> list of (allele, bq, mapq, reverse)
    if site.type == "SNV":
        for rd in bam.fetch(contig, pos - 1, pos):
            if rd.flag & SKIP or rd.mapping_quality < minmq or rd.cigartuples is None:
                continue
            qp = qpos_at(rd, pos - 1)
            if qp is None:
                frag[rd.query_name].append(("del", 0, rd.mapping_quality, rd.is_reverse))
                continue
            b = rd.query_sequence[qp].upper()
            bq = rd.query_qualities[qp] if rd.query_qualities is not None else 40
            a = "ref" if b == ref.upper() else ("alt" if b == alt.upper() else "oth")
            frag[rd.query_name].append((a, bq, rd.mapping_quality, rd.is_reverse))
    else:
        p0, p1, typ, L, iseq = site.shift
        rots = rotations(iseq) if typ == "I" else None
        lo, hi = p0 - 1, p1 + (L if typ == "D" else 0) + 1  # reads must cover [lo, hi) (0-based)
        for rd in bam.fetch(contig, lo, hi):
            if rd.flag & SKIP or rd.mapping_quality < minmq or rd.cigartuples is None:
                continue
            if rd.reference_start > lo or rd.reference_end < hi:
                continue
            ev = [e for e in read_indels(rd) if p0 - 1 <= e[0] - (0 if e[1] == "I" else 0) <= p1 + L]
            hit = [e for e in ev if e[1] == typ and e[2] == L and p0 <= e[0] <= p1 and
                   (typ == "D" or e[3] in rots)]
            if hit:
                a = "alt"
            elif ev:
                a = "oth"
            else:
                a = "ref"
            frag[rd.query_name].append((a, 40, rd.mapping_quality, rd.is_reverse))
    c = Counter()
    for qn, obs in frag.items():
        if len(obs) > 1:
            alls = {o[0] for o in obs}
            if len(alls) > 1:
                c["overlap_conflict"] += 1
                obs = sorted(obs, key=lambda o: -o[1])
                if obs[0][1] == obs[1][1]:
                    continue
            o = max(obs, key=lambda o: o[1])
        else:
            o = obs[0]
        a, bq, mq, rev = o
        if a == "del":
            c["oth"] += 1  # read has a deletion over an SNV site
            continue
        if bq < MIN_BQ:
            c["lowbq"] += 1
            continue
        c[a] += 1
        c[f"{a}_{'rev' if rev else 'fwd'}"] += 1
        if a == "alt" and mq == 0:
            c["alt_mq0"] += 1
    return c


# ------------------------------------------------------------------ models
def build_models():
    fl = fc.load_family_loci()
    faa = fc.read_fasta(fc.CURATED_FAA)
    models = {}
    for r in fl.itertuples():
        ex = fc.parse_exons(r.exons)
        if r.source == "orf_only":
            # ORF fragments: the 'exons' are overlapping ORF hit segments, not a gene model.  Each segment
            # is annotated as a single-exon ORF piece in the frame whose translation best matches the
            # locus protein (shared 5-mers).
            prot = str(r.protein).rstrip("*")
            k5 = {prot[i:i + 5] for i in range(len(prot) - 4)}
            for j, (a, b) in enumerate(ex):
                sq = str(REF[r.contig][a - 1:b]).upper()
                if r.strand == "-":
                    sq = fc.revcomp(sq)
                best = max(((off, sum(1 for t in [fc.translate(sq[off:])] for i in range(len(t) - 4)
                                       if t[i:i + 5] in k5) / max(1, len(sq) // 3 - 4)) for off in (0, 1, 2)),
                           key=lambda x: x[1])
                models[f"{r.locus}#seg{j + 1}"] = dict(
                    model=f"{r.locus}#seg{j + 1}", locus=r.locus, source="ORF fragment segment (family_loci exons)",
                    contig=r.contig, strand=r.strand, exons=[(a, b)], cds=sq, offset=best[0],
                    transl_ident=round(best[1], 3), protein=fc.translate(sq[best[0]:]), curated_faa_match=None,
                    regions=dict(sp_end=0, sp_basis="ORF fragment", domains=[]))
            continue
        seq = "".join(str(REF[r.contig][a - 1:b]) for a, b in ex).upper()
        if r.strand == "-":
            seq = fc.revcomp(seq)
        prot = str(r.protein).rstrip("*")
        best = None
        for off in (0, 1, 2):
            tr = fc.translate(seq[off:])
            n = min(len(tr), len(prot))
            ident = sum(1 for i in range(n) if tr[i] == prot[i]) / max(1, len(prot))
            if best is None or ident > best[1]:
                best = (off, ident, tr)
        models[r.locus] = dict(model=r.locus, locus=r.locus, source="family_loci.tsv exons (curated miniprot/ORF model)",
                               contig=r.contig, strand=r.strand, exons=ex, cds=seq, offset=best[0],
                               transl_ident=round(best[1], 3), protein=prot,
                               curated_faa_match=(faa.get(r.locus, "").rstrip("*") == prot) if r.locus in faa else None,
                               regions=oaf_regions(r))
    on = fc.onca_genes()
    wb = fc.wbps_gene_models(list(on.locus))
    wprot = fc.read_fasta(fc.WBPS_PROT)
    wprot = {k.split("|")[0].replace("transcript:", ""): v for k, v in wprot.items()}
    for r in on.itertuples():
        m = wb[r.locus]
        ex = m["cds"]
        seq = "".join(str(REF[m["contig"]][a - 1:b]) for a, b in ex).upper()
        if m["strand"] == "-":
            seq = fc.revcomp(seq)
        ph = dict(m["phases"])
        first = ex[0][0] if m["strand"] == "+" else ex[-1][0]
        off = ph.get(first, 0)
        tr = fc.translate(seq[off:]).rstrip("*")
        prot = None
        for k, v in wprot.items():
            if k == r.locus or k.startswith(r.locus + "."):
                prot = v.rstrip("*")
                break
        ident = (sum(1 for a, b in zip(tr, prot) if a == b) / len(prot)) if prot else None
        models[r.locus] = dict(model=r.locus, locus=r.locus, source="WBPS19 GFF CDS", contig=m["contig"], strand=m["strand"],
                               exons=ex, cds=seq, offset=off, transl_ident=round(ident, 3) if ident else None,
                               protein=prot or tr, curated_faa_match=None, regions=onca_regions(r, len(prot or tr)))
    return models


def _ranges(s):
    out = []
    for p in str(s).split(";"):
        if "-" in p:
            a, b = p.split("-")[:2]
            try:
                out.append((int(a), int(b)))
            except ValueError:
                pass
    return out


def oaf_regions(r):
    """protein regions: SP = 1..cleave_after (deepsig if available, else sigcleave; only when
    sp_consensus is yes/one_method); FnIII domains from fnIII_domains_OAF; C-terminal = residues
    after the end of the last FnIII domain; linker = everything else after the SP and before the end
    of the last domain."""
    sp = 0
    if str(r.sp_consensus) in ("yes", "one_method"):
        for v in (r.sp_deepsig_cleave_after, r.sp_sigcleave_cleave_after):
            if pd.notna(v):
                sp = int(v)
                break
    doms = _ranges(r.fnIII_domains_OAF)
    return dict(sp_end=sp, sp_basis=str(r.sp_consensus), domains=[("FnIII", a, b) for a, b in doms])


def onca_regions(r, plen):
    doms = []
    for u in str(r.units).split(";"):
        parts = u.split(":")
        if len(parts) >= 2 and "-" in parts[0]:
            a, b = parts[0].split("-")
            doms.append((f"{parts[1]}_unit", int(a), int(b)))
    return dict(sp_end=0, sp_basis=f"deepsig={r.sp_deepsig} (cleavage site not available)", domains=doms)


def protein_region(m, aa):
    reg = m["regions"]
    if reg["sp_end"] and aa <= reg["sp_end"]:
        return "signal_peptide"
    doms = reg["domains"]
    for i, (nm, a, b) in enumerate(doms):
        if a <= aa <= b:
            return f"{nm}{i + 1}" if nm == "FnIII" else f"{nm}{i + 1}"
    if not doms:
        return "ORF_fragment(no domain coordinates)" if reg["sp_basis"] == "ORF fragment" else "no_domain_annotated"
    last = max(b for _, a, b in doms)
    if aa > last:
        return "C_terminal"
    if aa < min(a for _, a, b in doms) and "deepsig=True" in reg["sp_basis"]:
        return "N_terminal(SP_predicted;cleavage_unknown)"
    return "linker"


def annotate(site, m):
    """coding consequence of one site on one model."""
    ex = m["exons"]
    strand = m["strand"]
    pos, ref, alt = int(site.pos), site.ref, site.alt
    # affected reference positions (1-based)
    if site.type == "SNV":
        aff = [pos]
    elif len(ref) > len(alt):
        aff = list(range(pos + 1, pos + len(ref)))
    else:
        aff = [pos, pos + 1]
    gs, ge = ex[0][0], ex[-1][1]
    # map genomic -> cds index
    idx = {}
    k = 0
    order = ex if strand == "+" else ex[::-1]
    for a, b in order:
        rng = range(a, b + 1) if strand == "+" else range(b, a - 1, -1)
        for p in rng:
            idx[p] = k
            k += 1
    in_cds = [p for p in aff if p in idx]
    # splice: intronic positions within 2 bp of internal exon boundaries
    splice = False
    for i in range(len(ex) - 1):
        d1, a2 = ex[i][1], ex[i + 1][0]
        donorish = {d1 + 1, d1 + 2, a2 - 1, a2 - 2}
        if any(p in donorish for p in aff):
            splice = True
    res = dict(model=m["model"])
    if not in_cds:
        if splice:
            res.update(feature="intron", consequence="splice_site(+-2bp)")
        elif gs <= pos <= ge:
            res.update(feature="intron", consequence="intron")
        else:
            res.update(feature="UTR_or_flank", consequence="outside_CDS(UTR_not_annotated)")
        return res
    res["feature"] = "CDS"
    cpos = idx[in_cds[0]]
    off = m["offset"]
    res["cds_pos"] = cpos + 1
    if site.type != "SNV":
        dl = len(alt) - len(ref)
        res["consequence"] = ("frameshift" if dl % 3 else "inframe_indel") + ("+splice_site" if splice else "")
        aa = (cpos - off) // 3 + 1 if cpos >= off else None
        res["aa_pos"] = aa
        res["aa_change"] = f"{'ins' if dl > 0 else 'del'}{abs(dl)}bp@aa{aa}"
        res["protein_region"] = protein_region(m, aa) if aa else "partial_codon"
        return res
    if cpos < off:
        res.update(consequence="partial_first_codon", protein_region="partial_codon")
        return res
    ci = (cpos - off) // 3
    within = (cpos - off) % 3
    codon = m["cds"][off + 3 * ci: off + 3 * ci + 3]
    if len(codon) < 3:
        res.update(consequence="partial_last_codon")
        return res
    b = alt.upper() if strand == "+" else fc.revcomp(alt.upper())
    rb = ref.upper() if strand == "+" else fc.revcomp(ref.upper())
    if codon[within] != rb:
        res["annot_warning"] = f"model base {codon[within]} != ref {rb}"
    new = codon[:within] + b + codon[within + 1:]
    a0, a1 = fc.CODON.get(codon, "X"), fc.CODON.get(new, "X")
    res.update(codon_ref=codon, codon_alt=new, aa_pos=ci + 1, aa_ref=a0, aa_alt=a1,
               aa_change=f"{a0}{ci + 1}{a1}", protein_region=protein_region(m, ci + 1))
    if a0 == a1:
        res["consequence"] = "synonymous"
    elif a1 == "*":
        res["consequence"] = "stop_gained"
    elif a0 == "*":
        res["consequence"] = "stop_lost"
    elif ci == 0 and a0 == "M":
        res["consequence"] = "start_lost"
    else:
        res["consequence"] = "nonsynonymous"
    if splice:
        res["consequence"] += "+splice_site"
    return res


# ------------------------------------------------------------------ depth context
def depth_tables(loci):
    D = pd.read_csv(fc.DEPTH_TABLE, sep="\t", usecols=["sample_id", "target_id", "norm_all_gc", "norm_unique_gc",
                                                      "null_all_lo", "null_all_hi", "cn_call_all", "ci_all_low",
                                                      "ci_all_high", "flags", "frac_mapq0"])
    D = D[D.target_id.str.endswith("|CDS_union")]
    D["locus"] = D.target_id.str.split("|").str[1]
    loc = {(r.sample_id, r.locus): r for r in D.itertuples()}
    win = {}
    for run in fc.ILLUMINA:
        t = pd.read_csv(fc.ROOT / f"data/reads/depth/{run}/target_depth_all.tsv.gz", sep="\t",
                        usecols=["target_id", "norm_all_gc", "norm_all", "frac_mapq0"])
        t = t[t.target_id.str.startswith("WIN|")]
        for r in t.itertuples():
            c, s = r.target_id[4:].rsplit(":", 1)
            win[(run, c, int(s))] = (r.norm_all_gc, r.norm_all)
    return loc, win


def baselines_454():
    """median mean-depth over the 678 single-copy BUSCO odb10 CDS unions (samtools bedcov, dups
    excluded, all MAPQ, deletions not counted) for every run; cached."""
    cache = OUT / "baselines_all_runs_bedcov.tsv"
    if cache.exists():
        return pd.read_csv(cache, sep="\t").set_index("run").baseline_bedcov.to_dict()
    T = pd.read_csv(fc.TARGETS, sep="\t", usecols=["target_id", "class", "contig", "feature_type", "blocks", "parent"])
    T = T[(T["class"] == "busco10_single") & (T.feature_type == "CDS_union")]
    bed = OUT / "busco10_single_cds_blocks.bed"
    with open(bed, "w") as fh:
        for r in T.itertuples():
            for blk in str(r.blocks).split(";"):
                a, b = blk.split("-")
                fh.write(f"{r.contig}\t{a}\t{b}\t{r.target_id}\n")
    rows = []
    for run in fc.RUNS:
        out = subprocess.run(["nice", "-n", "10", f"{fc.ENVBIN}/samtools", "bedcov", "-j", str(bed),
                              str(fc.BAMDIR / f"{run}.bam")], capture_output=True, text=True, check=True).stdout
        s, L = defaultdict(int), defaultdict(int)
        for line in out.splitlines():
            f = line.split("\t")
            s[f[3]] += int(f[4])
            L[f[3]] += int(f[2]) - int(f[1])
        v = np.array([s[k] / L[k] for k in s])
        rows.append(dict(run=run, n_genes=len(v), baseline_bedcov=float(np.median(v))))
    pd.DataFrame(rows).to_csv(cache, sep="\t", index=False)
    return {r["run"]: r["baseline_bedcov"] for r in rows}


def window_raw_454(bams, base, sites):
    """raw (not GC-corrected) depth ratio of the fixed 1-kb window (as agent B's grid) for runs
    without agent-B depth: mean depth (bedcov, dups excluded) / bedcov baseline."""
    wins = sorted({(s.contig, (int(s.pos) - 1) // 1000 * 1000) for s in sites.itertuples()})
    lens = fc.fai_lengths()
    bed = OUT / "site_windows_1kb.bed"
    with open(bed, "w") as fh:
        for c, s in wins:
            fh.write(f"{c}\t{s}\t{min(s + 1000, lens[c])}\n")
    res = {}
    for run in fc.RUNS:
        out = subprocess.run(["nice", "-n", "10", f"{fc.ENVBIN}/samtools", "bedcov", "-j", str(bed),
                              str(fc.FAMBAMDIR / f"{run}.family.bam")], capture_output=True, text=True,
                             check=True).stdout
        for line in out.splitlines():
            f = line.split("\t")
            res[(run, f[0], int(f[1]))] = int(f[3]) / (int(f[2]) - int(f[1])) / base[run]
    return res


# ------------------------------------------------------------------ classification
def classify_run(r, plat, ctx):
    """per-run first-pass class (before cross-isolate rules)."""
    dp, alt, af = r["dp_q0"], r["alt_q0"], r["af_q0"]
    if dp < MIN_DP[plat]:
        return "low_depth"
    if alt == 0:
        return "ref"
    if alt < 3 or af < 0.10:
        return "low_frequency"
    if r["alt_q20"] < 2 and (r["dp_q20"] < MIN_DP[plat] or r["af_q20"] < 0.10):
        return "multimap_only"
    if af >= 0.90:
        return "fixed_alt"
    if ctx == "collapsed":
        return "PSV_candidate"
    if ctx == "single_copy":
        return "polymorphic_single_copy"
    return "intermediate_AF_depth_ambiguous"


def depth_ctx(run, plat, locus_ratio, locus_null, win_ratio, in_span):
    """collapsed if the locus CDS ratio (site inside the locus span) or the 1-kb window ratio >= 1.5;
    single_copy if the window ratio is inside the per-run single-copy window null and (inside a
    locus) the locus ratio is inside its matched null; low if the window ratio < 0.5; else ambiguous.
    454 runs: raw (not GC-corrected) window ratio, thresholds 1.5 / 0.5 only (no null)."""
    r_loc = locus_ratio if in_span else np.nan
    vals = [v for v in (r_loc, win_ratio) if pd.notna(v)]
    if not vals:
        return "unknown"
    if any(v >= 1.5 for v in vals):
        return "collapsed"
    if pd.notna(win_ratio) and win_ratio < 0.5:
        return "low"
    if plat == "illumina":
        lo, hi = WIN_NULL[run]
        ok_w = pd.isna(win_ratio) or lo <= win_ratio <= hi
        ok_l = pd.isna(r_loc) or (locus_null[0] <= r_loc <= locus_null[1])
        return "single_copy" if (ok_w and ok_l) else "ambiguous"
    if plat == "454":
        return "single_copy" if all(0.5 <= v < 1.5 for v in vals) else "ambiguous"
    return "unknown"


def nearest_fraction(af, n):
    if not n or n < 2 or pd.isna(af):
        return ""
    k = int(round(af * n))
    k = min(max(k, 1), n - 1)
    return f"{k}/{n}"


def main():
    t0 = time.time()
    S = load_sites()
    print(len(S), "sites", flush=True)
    S["shift"] = [shift_window(r.contig, r.pos, r.ref, r.alt) if r.type == "indel" else None for r in S.itertuples()]
    loci = fc.all_loci()
    models = build_models()
    # model check table
    mc = pd.DataFrame([dict(model=k, source=m["source"], contig=m["contig"], strand=m["strand"],
                            n_exons=len(m["exons"]), cds_len=len(m["cds"]), frame_offset=m["offset"],
                            translation_identity_to_protein=m["transl_ident"],
                            curated_faa_identical=m["curated_faa_match"], sp_end=m["regions"]["sp_end"],
                            sp_basis=m["regions"]["sp_basis"],
                            domains=";".join(f"{n}:{a}-{b}" for n, a, b in m["regions"]["domains"]))
                       for k, m in models.items()])
    mc.to_csv(OUT / "model_translation_check.tsv", sep="\t", index=False)
    print("models", len(models), "translation identity < 0.98:",
          list(mc[mc.translation_identity_to_protein.fillna(0) < 0.98].model), flush=True)

    # locus assignment
    lspan = defaultdict(list)
    for r in loci.itertuples():
        lspan[r.contig].append(r)
    loc_dp, win_dp = depth_tables(loci)
    base = baselines_454()
    print("bedcov baselines", base, flush=True)
    win454 = window_raw_454(None, base, S)

    # published carriers (named antigen contigs)
    named_contigs = sorted({r.contig for r in loci.itertuples() if r.locus in fc.NAMED})
    pubs = fc.published_alignments(named_contigs, OUT / "published")
    pickle_rows = [{k: v for k, v in p.items() if k not in ("subs", "ins")} for p in pubs]
    pd.DataFrame(pickle_rows).to_csv(OUT / "published_alignments.tsv", sep="\t", index=False)

    lens = fc.fai_lengths()
    bams = {run: pysam.AlignmentFile(str(fc.FAMBAMDIR / f"{run}.family.bam")) for run in fc.RUNS}
    rows = []
    for i, s in enumerate(S.itertuples()):
        # loci within +-2 kb
        near = [l for l in lspan[s.contig] if l.start - 2000 <= s.pos <= l.end + 2000]
        ann = []
        for l in near:
          for m in [mm for mm in models.values() if mm["locus"] == l.locus]:
            a = annotate(s, m)
            a["locus"] = l.locus
            a["named_antigen"] = l.named_antigen
            a["subfamily"] = l.subfamily
            a["in_span"] = l.start <= s.pos <= l.end
            a["dist"] = 0 if a["in_span"] else min(abs(s.pos - l.start), abs(s.pos - l.end))
            ann.append(a)
        if ann:  # keep one annotation per locus (best feature), ORF segments collapse to the best one
            byl = {}
            rk = {"CDS": 0, "intron": 1, "UTR_or_flank": 2}
            for a in ann:
                if a["locus"] not in byl or rk[a["feature"]] < rk[byl[a["locus"]]["feature"]]:
                    byl[a["locus"]] = a
            ann = list(byl.values())
        rank = {"CDS": 0, "intron": 1, "UTR_or_flank": 2}
        ann.sort(key=lambda a: (rank[a["feature"]], a["dist"], 0 if a["locus"] in fc.NAMED else 1))
        prim = ann[0] if ann else None
        site_common = dict(
            contig=s.contig, pos=s.pos, ref=s.ref, alt=s.alt, type=s.type,
            indel_shift_window=f"{s.shift[0]}-{s.shift[1]}" if s.shift else "",
            locus_ids=";".join(a["locus"] for a in ann) if ann else f"none_within_2kb({s.contig})",
            primary_locus=prim["locus"] if prim else "",
            named_antigen=prim["named_antigen"] if prim else "",
            subfamily=prim["subfamily"] if prim else "",
            feature=prim["feature"] if prim else "intergenic(whole-contig region)",
            dist_to_primary_locus=prim["dist"] if prim else "",
            cds_pos=prim.get("cds_pos", "") if prim else "",
            codon_ref=prim.get("codon_ref", "") if prim else "", codon_alt=prim.get("codon_alt", "") if prim else "",
            aa_change=prim.get("aa_change", "") if prim else "",
            consequence=prim.get("consequence", "") if prim else "",
            protein_region=prim.get("protein_region", "") if prim else "",
            annot_warning=prim.get("annot_warning", "") if prim else "",
            other_model_annotations=" | ".join(
                f"{a['locus']}:{a['feature']}:{a.get('consequence', '')}:{a.get('aa_change', '')}:{a.get('protein_region', '')}"
                for a in ann[1:]),
            called_q0=s.called_q0, called_q20=s.called_q20, callers=s.callers,
            qual_q0=getattr(s, "qual_q0", np.nan), qual_q20=getattr(s, "qual_q20", np.nan))
        # published carriers
        alt_c, ref_c, oth_c = [], [], []
        for p in pubs:
            if p["contig"] != s.contig or not (p["tstart0"] < s.pos <= p["tend"]):
                continue
            lab = f"{p['pub_id']}({p['product']};{p['ident']:.3f})"
            if s.type == "SNV":
                b = p["subs"].get(s.pos)
                if b is None:
                    continue
                (alt_c if b == s.alt.upper() else ref_c if b == s.ref.upper() else oth_c).append(lab)
            else:
                lo, hi = s.shift[0], s.shift[1] + (len(s.ref) - len(s.alt) if len(s.ref) > len(s.alt) else 0)
                if not all(q in p["subs"] for q in (lo, hi)):
                    continue
                if len(s.ref) > len(s.alt):
                    ndel = sum(1 for q in range(lo + 1, hi + 1) if p["subs"].get(q) == "-")
                    (alt_c if ndel == len(s.ref) - len(s.alt) else ref_c if ndel == 0 else oth_c).append(lab)
                else:
                    insl = [p["ins"].get(q, "") for q in range(lo, s.shift[1] + 1)]
                    insl = [x for x in insl if x]
                    (alt_c if any(len(x) == len(s.alt) - len(s.ref) for x in insl) else ref_c if not insl else oth_c).append(lab)
        site_common.update(published_carry_alt=";".join(alt_c), published_carry_ref=";".join(ref_c),
                           published_other_base=";".join(oth_c))
        for run in fc.RUNS:
            plat = platform(run)
            row = dict(site_common)
            row.update(run=run, run_label=fc.RUN_LABEL[run], origin=fc.RUN_ORIGIN[run], platform=plat)
            for q in (0, 20):
                c = count_site(bams[run], s, q)
                dp = c["ref"] + c["alt"] + c["oth"]
                row.update({f"ref_q{q}": c["ref"], f"alt_q{q}": c["alt"], f"other_q{q}": c["oth"], f"dp_q{q}": dp,
                            f"af_q{q}": round(c["alt"] / dp, 4) if dp else np.nan,
                            f"alt_fwd_q{q}": c["alt_fwd"], f"alt_rev_q{q}": c["alt_rev"],
                            f"ref_fwd_q{q}": c["ref_fwd"], f"ref_rev_q{q}": c["ref_rev"],
                            f"lowbq_q{q}": c["lowbq"], f"overlap_conflict_q{q}": c["overlap_conflict"]})
                if q == 0:
                    row["alt_mapq0_reads"] = c["alt_mq0"]
            # depth
            pl = row["primary_locus"]
            ld = loc_dp.get((run, pl))
            row["locus_cds_ratio"] = round(ld.norm_all_gc, 3) if ld is not None else np.nan
            row["locus_cds_ratio_ci"] = f"{ld.ci_all_low:.2f}-{ld.ci_all_high:.2f}" if ld is not None else ""
            row["locus_cn_call"] = ld.cn_call_all if ld is not None else ""
            lnull = (ld.null_all_lo, ld.null_all_hi) if ld is not None else (np.nan, np.nan)
            w0 = (int(s.pos) - 1) // 1000 * 1000
            if plat == "illumina":
                wv = win_dp.get((run, s.contig, w0), (np.nan, np.nan))
                row["win1kb_ratio"] = round(wv[0], 3) if pd.notna(wv[0]) else np.nan
                row["win1kb_ratio_basis"] = "agent-B GC-corrected 1-kb window (all alignments)"
            else:
                row["win1kb_ratio"] = round(win454.get((run, s.contig, w0), np.nan), 3)
                row["win1kb_ratio_basis"] = "raw bedcov 1-kb window / BUSCO bedcov baseline (not GC-corrected)"
            in_span = bool(prim and prim["in_span"])
            ctx = depth_ctx(run, plat, row["locus_cds_ratio"], lnull, row["win1kb_ratio"], in_span)
            if plat == "454" and in_span and pd.isna(row["locus_cds_ratio"]):
                pass
            row["depth_context"] = ctx
            ref_ratio = row["locus_cds_ratio"] if in_span and pd.notna(row["locus_cds_ratio"]) else row["win1kb_ratio"]
            row["ratio_used_for_k_over_n"] = ref_ratio
            n = int(round(2 * ref_ratio)) if pd.notna(ref_ratio) and ref_ratio > 0 else None
            row["copies_per_diploid_est"] = n if n else ""
            row["nearest_k_over_n"] = nearest_fraction(row["af_q0"], n) if ctx == "collapsed" else ""
            row["class_first_pass"] = classify_run(row, plat, ctx)
            # quality flags
            fl = []
            if row["alt_q0"] >= 6 and min(row["alt_fwd_q0"], row["alt_rev_q0"]) == 0:
                fl.append("alt_one_strand")
            if row["dp_q0"] and (row["dp_q0"] - row["dp_q20"]) / row["dp_q0"] > 0.2:
                fl.append("mapq0_gt20pct")
            if plat in ("454",) and s.type == "indel":
                fl.append("454_indel_unreliable")
            if run == "SRR522868":
                fl.append("GS20_short_reads")
            if plat == "zambia":
                fl.append("low_depth_sample_0.43x")
            if row["overlap_conflict_q0"]:
                fl.append(f"mate_overlap_conflicts={row['overlap_conflict_q0']}")
            if s.pos <= 100 or s.pos > lens[s.contig] - 100:
                fl.append("contig_edge_100bp")
            row["quality_flags"] = ";".join(fl)
            if plat == "illumina":
                row["bcftools_GT"] = getattr(s, f"bcf_gt_q0_{run}", "") if s.called_q0 else getattr(s, f"bcf_gt_q20_{run}", "")
                row["bcftools_AD_q0"] = getattr(s, f"bcf_ad_q0_{run}", "") if s.called_q0 else ""
                row["bcftools_AD_q20"] = getattr(s, f"bcf_ad_q20_{run}", "") if s.called_q20 else ""
            rows.append(row)
        if i % 200 == 0:
            print(i, round(time.time() - t0), flush=True)
    V = pd.DataFrame(rows)
    V = cross_isolate(V)
    V.to_csv(OUT / "variants_family_loci.unfiltered_cache.tsv.gz", sep="\t", index=False)
    write_final(V)
    print("done", round(time.time() - t0), "s")


def cross_isolate(V):
    """final classes with cross-isolate rules (Illumina runs: Mexico SRR524725 vs Peru SRR646564 +
    SRR650708).  Also site-level summaries."""
    key = ["contig", "pos", "ref", "alt"]
    fp = V.pivot_table(index=key, columns="run", values="class_first_pass", aggfunc="first")
    af = V.pivot_table(index=key, columns="run", values="af_q0", aggfunc="first")
    ctx = V.pivot_table(index=key, columns="run", values="depth_context", aggfunc="first")
    variable = {"fixed_alt", "PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous",
                "multimap_only"}
    absent = {"ref", "low_frequency"}
    final, site_sum = {}, {}
    alt_ = V.pivot_table(index=key, columns="run", values="alt_q0", aggfunc="first")
    mex454 = {k: any(alt_.loc[k][r] >= 2 and af.loc[k][r] >= 0.1 for r in ("SRR522868", "SRR522869")
                     if pd.notna(af.loc[k][r])) for k in fp.index}
    for k in fp.index:
        c = fp.loc[k]
        mex, p1, p2 = c["SRR524725"], c["SRR646564"], c["SRR650708"]
        mex_var = mex in variable - {"multimap_only"}
        peru_var = [x in variable - {"multimap_only"} for x in (p1, p2)]
        peru_abs = [x in absent for x in (p1, p2)]
        coll = any(ctx.loc[k][r] == "collapsed" for r in fc.ILLUMINA)
        out = {}
        for r in fc.RUNS:
            cl = c[r]
            own_coll = ctx.loc[k][r] == "collapsed"
            if r in fc.ILLUMINA and coll and (cl in ("PSV_candidate", "intermediate_AF_depth_ambiguous",
                                                     "polymorphic_single_copy") or (cl == "fixed_alt" and own_coll)):
                # variable in one isolate only: Mexico vs both Peru runs absent, or a Peru run vs Mexico absent
                only = all(peru_abs) if r == "SRR524725" else (mex in absent)
                if only:
                    cl = "sample_specific_in_collapsed"
                    # a Peru-only call is contradicted when the Mexican 454 libraries (same isolate as
                    # SRR524725, independent DNA preparations) carry the alt allele (>= 2 reads, AF >= 0.1)
                    if r != "SRR524725" and mex454[k]:
                        cl = "library_discordant_in_collapsed"
            out[r] = cl
        final[k] = out
        # site-level
        afm = af.loc[k]["SRR524725"]
        fixed_diff = ""
        if mex in absent and p1 == "fixed_alt" and p2 == "fixed_alt":
            fixed_diff = "Peru_alt_fixed_vs_Mexico_ref(both Peru runs)"
        elif mex in absent and (p1 == "fixed_alt") != (p2 == "fixed_alt") and {p1, p2} & {"low_depth"}:
            fixed_diff = "Peru_alt_fixed_vs_Mexico_ref(one Peru run; other low depth)"
        elif mex == "fixed_alt" and p1 in absent and p2 in absent:
            fixed_diff = "Mexico_alt_fixed(reference error in Mexican consensus?)_vs_Peru_ref"
        elif mex in absent and (p1 == "fixed_alt") != (p2 == "fixed_alt"):
            fixed_diff = "one_Peru_run_only(discordant Peru libraries)"
        all_int = all(fp.loc[k][r] in ("PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous")
                      for r in fc.ILLUMINA)
        peru_agree = (p1 in variable) == (p2 in variable) if "low_depth" not in (p1, p2) else None
        site_sum[k] = dict(site_fixed_mex_vs_peru=fixed_diff, site_intermediate_all_illumina=all_int,
                           site_peru_runs_agree=peru_agree, site_collapsed_any_illumina=coll,
                           site_mexico_class=mex, site_peru1_class=p1, site_peru2_class=p2)
    V["class"] = [final[(r.contig, r.pos, r.ref, r.alt)][r.run] for r in V.itertuples()]
    nref = V.ref.str.upper().str.contains("N") | V.alt.str.upper().str.contains("N")
    V.loc[nref, "class"] = "reference_N_artifact"
    # Mexico vs Peru allele-fraction shift (MAPQ>=0 counts). Round 2 (S3-14): no Fisher test; descriptive rule
    # |dAF| >= 0.25 vs both Peru runs, same direction, >= 20 fragments (ref + alt) in each of the three libraries
    key4 = ["contig", "pos", "ref", "alt"]
    cnt = V[V.run.isin(fc.ILLUMINA)].set_index(key4 + ["run"])[["ref_q0", "alt_q0", "af_q0"]]
    extra = {}
    for k in fp.index:
        try:
            m = cnt.loc[k + ("SRR524725",)]
            e = {}
            for pr in ("SRR646564", "SRR650708"):
                pp = cnt.loc[k + (pr,)]
                tab = [[int(m.alt_q0), int(m.ref_q0)], [int(pp.alt_q0), int(pp.ref_q0)]]
                e[f"n_frag_{pr}"] = sum(tab[1])
                e["n_frag_mex"] = sum(tab[0])
                e[f"af_diff_{pr}_minus_mex"] = round(pp.af_q0 - m.af_q0, 3) if pd.notna(pp.af_q0) and pd.notna(m.af_q0) else np.nan
            sig = all(pd.notna(e[f"af_diff_{pr}_minus_mex"]) and min(e["n_frag_mex"], e[f"n_frag_{pr}"]) >= 20 and
                      abs(e[f"af_diff_{pr}_minus_mex"]) >= 0.25 and
                      np.sign(e[f"af_diff_{pr}_minus_mex"]) == np.sign(e["af_diff_SRR646564_minus_mex"])
                      for pr in ("SRR646564", "SRR650708"))
            e["site_af_shift_mex_vs_peru"] = sig
            for x_ in ("n_frag_mex", "n_frag_SRR646564", "n_frag_SRR650708"):
                e.pop(x_)
            extra[k] = e
        except KeyError:
            pass
    ex = pd.DataFrame.from_dict(extra, orient="index")
    ex.index = pd.MultiIndex.from_tuples(ex.index, names=key4)
    V = V.merge(ex.reset_index(), on=key4, how="left")
    ss = pd.DataFrame.from_dict(site_sum, orient="index")
    ss.index = pd.MultiIndex.from_tuples(ss.index, names=key)
    V = V.merge(ss.reset_index(), on=key, how="left")
    # PSV strength
    V["psv_shared_all_illumina"] = V.site_intermediate_all_illumina & V.site_collapsed_any_illumina
    V.loc[(V["class"] == "fixed_alt") & (V.run == "SRR524725"), "class_note"] = \
        "Mexico reads fixed for alt: reference consensus error or variable site in the reference isolate"
    m = (V["class"] == "fixed_alt") & V.run.isin(["SRR646564", "SRR650708"]) & V.site_fixed_mex_vs_peru.str.startswith("Peru")
    V.loc[m, "class_note"] = "candidate fixed Mexico-vs-Peru difference (Mexico AF<=0.1)"
    V.loc[V["class"] == "sample_specific_in_collapsed", "class_note"] = \
        "copy-specific difference in one isolate within a collapsed locus: allele of one copy vs copy gain/loss unresolvable"
    V.loc[V["class"] == "library_discordant_in_collapsed", "class_note"] = \
        ("present in Peruvian Illumina reads, absent (AF<0.1) from the Mexican Illumina library but present in a "
         "Mexican 454 library (same isolate): library / cyst-composition difference, NOT an isolate-specific difference")
    V["mex454_carries_alt"] = [mex454.get((r.contig, r.pos, r.ref, r.alt), False) for r in V.itertuples()]
    V.loc[V["class"] == "PSV_candidate", "class_note"] = np.where(
        V.loc[V["class"] == "PSV_candidate", "psv_shared_all_illumina"],
        fc.PSV_SHARED_NOTE,
        "PSV candidate (intermediate AF at collapsed depth) not intermediate in all Illumina runs")
    return V


COLS_FIRST = ["contig", "pos", "ref", "alt", "type", "indel_shift_window", "primary_locus", "locus_ids", "named_antigen",
              "subfamily", "feature", "dist_to_primary_locus", "cds_pos", "codon_ref", "codon_alt", "aa_change",
              "consequence", "protein_region", "annot_warning", "other_model_annotations", "run", "run_label",
              "origin", "platform", "ref_q0", "alt_q0", "other_q0", "dp_q0", "af_q0", "ref_q20", "alt_q20", "other_q20",
              "dp_q20", "af_q20", "alt_fwd_q0", "alt_rev_q0", "ref_fwd_q0", "ref_rev_q0", "alt_fwd_q20", "alt_rev_q20",
              "ref_fwd_q20", "ref_rev_q20", "alt_mapq0_reads", "lowbq_q0", "lowbq_q20", "overlap_conflict_q0",
              "overlap_conflict_q20", "locus_cds_ratio", "locus_cds_ratio_ci", "locus_cn_call", "win1kb_ratio",
              "win1kb_ratio_basis", "depth_context", "ratio_used_for_k_over_n",
              # copies_per_diploid_est / nearest_k_over_n (round-1 integers from one library's depth) are used for the
              # site class only and not written (final integration 2026-12-13: no current table states an integer copy
              # number of TSOL18/TSOL16; the round-1 file with them: superseded_round1/variants_family_loci.round1.tsv)
              "quality_flags", "class_first_pass", "class", "class_note",
              "site_fixed_mex_vs_peru", "site_intermediate_all_illumina", "psv_shared_all_illumina",
              "site_peru_runs_agree", "site_collapsed_any_illumina", "site_af_shift_mex_vs_peru",
              "af_diff_SRR646564_minus_mex",
              "af_diff_SRR650708_minus_mex", "site_mexico_class", "site_peru1_class",
              "site_peru2_class", "mex454_carries_alt", "diploid_GT_single_copy_only", "bcftools_GT", "bcftools_AD_q0", "bcftools_AD_q20",
              "callers", "called_q0", "called_q20", "qual_q0", "qual_q20", "published_carry_alt", "published_carry_ref",
              "published_other_base"]


def write_final(V):
    # diploid genotype only at single-copy depth (Illumina)
    def gt(r):
        if r.platform != "illumina" or r.depth_context != "single_copy" or r.dp_q0 < 10:
            return ""
        if r.af_q0 >= 0.9:
            return "1/1"
        if r.af_q0 <= 0.1:
            return "0/0"
        if 0.2 <= r.af_q0 <= 0.8:
            return "0/1"
        return "unclear(AF 0.1-0.2 or 0.8-0.9)"
    V["diploid_GT_single_copy_only"] = [gt(r) for r in V.itertuples()]
    for c in COLS_FIRST:
        if c not in V.columns:
            V[c] = ""
    V = V[COLS_FIRST]
    V["count_definition"] = fc.R1_COUNT_DEFINITION   # labelled counts (final integration, 2026-12-13)
    V.to_csv(fc.RES / "variants_family_loci.tsv", sep="\t", index=False)
    print("wrote", fc.RES / "variants_family_loci.tsv", V.shape)


if __name__ == "__main__":
    main()
