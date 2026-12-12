#!/usr/bin/env python
"""Sequence- and position-validated crosswalk between the two T. solium annotations.

The original crosswalk (workflow/01_data/crosswalk_tsol.py) links each GenBank TSMEX_ gene to a WBPS TsM_
gene through the TsM transcript name that NCBI kept as `orig_transcript_id` (locus-tag route). It never
checks that the two proteins are the same gene. This script tests every link with two independent lines
of evidence and writes a NEW file (the original is not touched):

  data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv      one row per GenBank gene
  results/integrated/crosswalk_validation_summary.tsv            counts per class + error rate
  results/integrated/crosswalk_wbps_side.tsv                     one row per WBPS gene (validated partner(s))

Evidence
  (1) sequence: DIAMOND blastp (--more-sensitive, E <= 1e-5) GenBank -> WBPS and WBPS -> GenBank;
      per pair: summed HSP bits, identity, query/subject coverage (union of HSP intervals), RBH.
  (2) genomic position: each GenBank CDS (cds_from_genomic.fna) is aligned to the WBPS19 genome with
      minimap2 -x splice:hq (same isolate, different assembly); overlap (bp, same strand) of the aligned
      exon blocks with every WBPS gene's CDS blocks.
  (3) locus tag: the original link.

Classes (validated_relation)
  identical                 protein identical to the locus-tag partner
  confirmed_variant         locus-tag partner is the best sequence hit (and/or best positional overlap), proteins differ
  gb_spans_multiple_wbps_genes  the GenBank CDS covers CDS of >= 2 WBPS genes (each >= 90 bp and >= 30 % of the
                            smaller CDS, or each the best hit for a disjoint >= 50-aa part of the protein);
                            all partners are listed, primary = partner covering most of the GenBank protein
  relinked                  locus-tag partner contradicted: sequence and position agree on another WBPS gene
  ambiguous_paralog         locus-tag partner is the best sequence hit but < 98 % identical, and the CDS maps onto
                            another WBPS gene (paralogue or assembly duplication; same isolate => expected ~100 %)
  locus_tag_only            no sequence or position evidence either way (kept, flagged)
  no_wbps_counterpart       no locus-tag partner and no evidence
  new_link                  no locus-tag partner, but sequence/position identify one
Error = a locus-tag link that is wrong (relinked) or incomplete (gb_spans_multiple_wbps_genes: the GenBank model fuses >= 2 WBPS models -
a GenBank fusion or a WBPS split, not distinguishable here - and the locus-tag partner explains only part of it).
"""
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (CROSSWALK_ORIG, CROSSWALK_VALID, GB_CDS, OUT, WBPS_GENOME, WORK, proteome,
                    wbps_cds_blocks, write_tsv)

THREADS = "2"
D = WORK / "crosswalk"
D.mkdir(exist_ok=True)
MINIMAP2_CANDIDATES = [os.environ.get("MINIMAP2_BIN"), shutil.which("minimap2")]   # no absolute paths in code


def run(cmd, **kw):
    print("+", " ".join(map(str, cmd)), file=sys.stderr)
    subprocess.run(["nice", "-n", "10"] + [str(c) for c in cmd], check=True, **kw)


def write_faa(d, path, tag):
    with open(path, "w") as fh:
        for g, s in d.items():
            fh.write(f">{tag}|{g}\n{s}\n")


def diamond(gb, wb):
    fa_gb, fa_wb = D / "gb.faa", D / "wbps.faa"
    write_faa(gb, fa_gb, "gb"); write_faa(wb, fa_wb, "wb")
    fmt = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen".split()
    out = {}
    for q, db, name in ((fa_gb, fa_wb, "gb2wb"), (fa_wb, fa_gb, "wb2gb")):
        o = D / f"{name}.tsv"
        if not o.exists() or o.stat().st_size == 0:
            dbp = D / (Path(db).stem + ".dmnd")
            if not dbp.exists():
                run(["diamond", "makedb", "--in", db, "-d", dbp.with_suffix(""), "--threads", THREADS, "--quiet"])
            run(["diamond", "blastp", "-q", q, "-d", dbp.with_suffix(""), "-o", str(o) + ".part", "--more-sensitive",
                 "--evalue", "1e-5", "-k", "10", "--threads", THREADS, "--quiet", "--outfmt"] + fmt)
            Path(str(o) + ".part").replace(o)
        h = pd.read_csv(o, sep="\t", header=None, names=fmt[1:])
        h["q"] = h.qseqid.str.split("|").str[1]; h["s"] = h.sseqid.str.split("|").str[1]
        out[name] = h
    return out


def union_len(iv):
    iv = sorted(iv); tot, cur = 0, None
    for a, b in iv:
        if cur is None or a > cur[1] + 1:
            if cur: tot += cur[1] - cur[0] + 1
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    if cur: tot += cur[1] - cur[0] + 1
    return tot


def pair_table(h):
    """Collapse HSPs per (query, subject): summed bits, length-weighted identity, query/subject coverage."""
    rows = []
    for (q, s), x in h.groupby(["q", "s"]):
        ql, sl = int(x.qlen.iloc[0]), int(x.slen.iloc[0])
        rows.append(dict(q=q, s=s, bits=x.bitscore.sum(), best_evalue=x.evalue.min(),
                         pident=round(float(np.average(x.pident, weights=x.length)), 2),
                         qcov=round(union_len(zip(x.qstart, x.qend)) / ql, 3),
                         scov=round(union_len(zip(x.sstart, x.send)) / sl, 3),
                         qspan=f"{x.qstart.min()}-{x.qend.max()}", qlen=ql, slen=sl))
    return pd.DataFrame(rows)


def find_minimap2():
    for c in MINIMAP2_CANDIDATES:
        if c and Path(c).exists():
            return c
    raise SystemExit("minimap2 not found (needed for the positional check)")


def map_cds():
    sam = D / "gb_cds_vs_wbps.sam"
    if not sam.exists() or sam.stat().st_size == 0:
        mm2 = find_minimap2()
        with open(str(sam) + ".part", "w") as fh:
            run([mm2, "-t", THREADS, "-ax", "splice:hq", "-uf", "-G", "30000", "--secondary=no", WBPS_GENOME, GB_CDS],
                stdout=fh, stderr=subprocess.DEVNULL)
        Path(str(sam) + ".part").replace(sam)
    import re
    blocks = defaultdict(list)   # locus_tag -> [(contig, start, end, strand)]  (all alignments)
    pblocks = defaultdict(list)  # primary alignment only (no supplementary pieces)
    aln_q = defaultdict(int)
    cds_len = {}
    with open(sam) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t")
            qn = f[0]
            flag, contig, pos, cig = int(f[1]), f[2], int(f[3]), f[5]
            lt = LT_OF.get(qn)
            if lt is None:
                continue
            if flag & 4 or cig == "*":
                continue
            strand = "-" if flag & 16 else "+"
            prim_aln = not (flag & 2048)
            p = pos
            cur = None
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cig):
                n = int(n)
                if op in "M=XD":
                    if cur is None: cur = [p, p + n - 1]
                    else: cur[1] = p + n - 1
                    p += n
                    if op in "M=X": aln_q[lt] += n
                elif op == "N":
                    if cur:
                        blocks[lt].append((contig, cur[0], cur[1], strand))
                        if prim_aln: pblocks[lt].append((contig, cur[0], cur[1], strand))
                    cur = None; p += n
            if cur:
                blocks[lt].append((contig, cur[0], cur[1], strand))
                if prim_aln: pblocks[lt].append((contig, cur[0], cur[1], strand))
    return blocks, pblocks, aln_q


def cds_headers():
    import gzip, re
    lt_of, length = {}, {}
    name = None
    with gzip.open(GB_CDS, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                m = re.search(r"\[locus_tag=([^\]]+)\]", line)
                lt_of[name] = m.group(1) if m else None
                length[lt_of[name]] = 0
            else:
                length[lt_of[name]] += len(line.strip())
    return lt_of, length


def positional_overlaps(blocks, wcds):
    idx = defaultdict(list)
    for g, bl in wcds.items():
        for c, a, b, s in bl:
            idx[c].append((a, b, s, g))
    for c in idx:
        idx[c].sort()
    wlen = {g: sum(b - a + 1 for _, a, b, _ in bl) for g, bl in wcds.items()}
    res = {}
    for lt, bl in blocks.items():
        ov = defaultdict(int)
        for c, a, b, s in bl:
            for x0, x1, xs, g in idx.get(c, []):
                if x0 > b: break
                if x1 < a or xs != s: continue
                ov[g] += min(b, x1) - max(a, x0) + 1
        res[lt] = {g: (n, round(n / wlen[g], 3)) for g, n in ov.items() if n > 0}
    return res


def main():
    global LT_OF
    gb, wb = proteome("tsol_gb"), proteome("tsol_wbps")
    cw = pd.read_csv(CROSSWALK_ORIG, sep="\t", dtype=str)
    h = diamond(gb, wb)
    p_gw, p_wg = pair_table(h["gb2wb"]), pair_table(h["wb2gb"])
    best_gw = p_gw.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    best_wg = p_wg.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
    PAIR = {(r.q, r.s): r for r in p_gw.itertuples()}
    LT_OF, cdslen = cds_headers()
    blocks, pblocks, alnq = map_cds()
    wcds = wbps_cds_blocks()
    pos = positional_overlaps(blocks, wcds)
    ppos = positional_overlaps(pblocks, wcds)
    # per-query region attribution (chimera test): best subject per disjoint query segment
    hs = h["gb2wb"].sort_values("bitscore", ascending=False)
    seg_best = defaultdict(list)
    for r in hs.itertuples():
        a, b = r.qstart, r.qend
        if any(min(b, y) - max(a, x) > 0.5 * (b - a) for x, y, _ in seg_best[r.q]):
            continue
        if r.pident >= 95 and (b - a + 1) >= 50:
            seg_best[r.q].append((a, b, r.s))
    rows = []
    for r in cw.itertuples():
        g = r.tsol_gb_gene
        lt = r.tsol_wbps_gene if isinstance(r.tsol_wbps_gene, str) and r.tsol_wbps_gene in wb else ""
        sq = best_gw.loc[g] if g in best_gw.index else None
        s_best = sq.s if sq is not None else ""
        rbh = bool(s_best) and s_best in best_wg.index and best_wg.loc[s_best].s == g
        P = pos.get(g, {})
        PP = ppos.get(g, {})
        p_sorted = sorted(P.items(), key=lambda kv: -kv[1][0])
        pp_sorted = sorted(PP.items(), key=lambda kv: -kv[1][0])
        p_best = pp_sorted[0][0] if pp_sorted else ""
        # chimera: >= 2 WBPS genes overlapped substantially, or >= 2 disjoint >= 50-aa segments with different best subjects
        big = [x for x, (n, f) in PP.items() if n >= 90 and (f >= 0.3 or n >= 0.3 * cdslen.get(g, 1))
               and (g, x) in PAIR]
        segsubj = sorted({s for _, _, s in seg_best.get(g, [])})
        seq_chim = len(segsubj) >= 2
        pos_chim = len(big) >= 2
        chim_partners = sorted(set(big) | (set(segsubj) if seq_chim else set()))
        lt_pair = PAIR.get((g, lt))
        lt_bits = float(lt_pair.bits) if lt_pair is not None else 0.0
        lt_qcov = float(lt_pair.qcov) if lt_pair is not None else 0.0
        lt_pid = float(lt_pair.pident) if lt_pair is not None else np.nan
        lt_pos = P.get(lt, (0, 0.0))[0] if lt else 0
        lt_strong = (lt and lt == s_best and lt_qcov >= 0.9 and lt_pid >= 95 and (p_best in ("", lt) or lt_pid >= 98))
        paralog_amb = bool(lt and lt == s_best and p_best and p_best != lt and not (lt_pid >= 98))
        if lt and r.status == "identical":
            rel, prim = "identical", lt
        elif lt_strong and not seq_chim:
            rel, prim = "confirmed_variant", lt
        elif seq_chim or pos_chim:
            rel = "gb_spans_multiple_wbps_genes"
            cov = {x: (float(PAIR[(g, x)].qcov) if (g, x) in PAIR else 0.0) for x in chim_partners}
            prim = max(chim_partners, key=lambda x: (cov[x], P.get(x, (0, 0))[0]))
        elif paralog_amb:
            rel, prim = "ambiguous_paralog", lt
        elif lt and (s_best == lt or p_best == lt or (lt_bits > 0 and not s_best and not p_best)):
            rel, prim = "confirmed_variant", lt
        elif lt and (s_best or p_best) and lt != s_best and lt != p_best:
            rel, prim = "relinked", (s_best if s_best and (s_best == p_best or not p_best) else (p_best or s_best))
        elif lt:
            rel, prim = "locus_tag_only", lt
        elif s_best or p_best:
            rel, prim = "new_link", (s_best if s_best and (s_best == p_best or not p_best) else (p_best or s_best))
        else:
            rel, prim = "no_wbps_counterpart", ""
        partners = chim_partners if rel == "gb_spans_multiple_wbps_genes" else ([prim] if prim else [])
        pp = PAIR.get((g, prim)) if prim else None
        rows.append(dict(
            tsol_gb_gene=g, tsol_gb_protein=r.tsol_gb_protein, len_gb=int(r.len_gb),
            locus_tag_link=r.tsol_wbps_gene if isinstance(r.tsol_wbps_gene, str) else "", original_status=r.status,
            seq_best_wbps=s_best or "", seq_best_bits=round(float(sq.bits), 1) if sq is not None else np.nan,
            seq_best_pident=float(sq.pident) if sq is not None else np.nan,
            seq_best_qcov=float(sq.qcov) if sq is not None else np.nan,
            seq_best_scov=float(sq.scov) if sq is not None else np.nan, seq_rbh=rbh,
            locus_tag_partner_bits=round(lt_bits, 1), locus_tag_partner_qcov=lt_qcov, locus_tag_partner_pident=lt_pid,
            cds_mapped_bp=int(alnq.get(g, 0)), cds_len=int(cdslen.get(g, 0)),
            pos_best_wbps=p_best, position_discordant=bool(p_best) and p_best != lt and lt != "",
            chimera_evidence=("sequence+position" if seq_chim and pos_chim else "sequence" if seq_chim else
                              "position" if pos_chim else ""), pos_overlap_bp_best=P.get(p_best, (0, 0))[0] if p_best else 0,
            locus_tag_partner_overlap_bp=lt_pos,
            pos_overlaps=";".join(f"{x}:{n}bp/{f:.2f}" for x, (n, f) in p_sorted[:5]),
            seq_segments=";".join(f"{a}-{b}:{s}" for a, b, s in sorted(seg_best.get(g, []))),
            validated_wbps_gene=prim, validated_partners=";".join(partners), validated_relation=rel,
            validated_pident=float(pp.pident) if pp is not None else np.nan,
            validated_qcov=float(pp.qcov) if pp is not None else np.nan,
            validated_scov=float(pp.scov) if pp is not None else np.nan,
            locus_tag_link_correct=("yes" if rel in ("identical", "confirmed_variant") else
                                    "partial" if rel == "gb_spans_multiple_wbps_genes" and lt in partners else
                                    "no" if rel in ("relinked",) or (rel == "gb_spans_multiple_wbps_genes" and lt and lt not in partners) else
                                    "uncertain" if rel == "ambiguous_paralog" else
                                    "unverified" if rel == "locus_tag_only" else "no_link")))
    v = pd.DataFrame(rows)
    # one-to-many on the WBPS side: several GenBank genes validated to one WBPS gene (WBPS model merged / GB split)
    cnt = v[v.validated_wbps_gene != ""].groupby("validated_wbps_gene").size()
    v["n_gb_genes_for_wbps_gene"] = v.validated_wbps_gene.map(cnt).fillna(0).astype(int)
    write_tsv(v, CROSSWALK_VALID)
    # WBPS side
    wrows = []
    part = defaultdict(list)
    for r in v.itertuples():
        for x in filter(None, r.validated_partners.split(";")):
            part[x].append((r.tsol_gb_gene, r.validated_relation))
    origmap = cw.dropna(subset=["tsol_wbps_gene"]).groupby("tsol_wbps_gene").tsol_gb_gene.apply(";".join).to_dict()
    vprim = dict(zip(v.tsol_gb_gene, v.validated_wbps_gene))
    for g in wb:
        ps = part.get(g, [])
        prim = [x for x, rel in ps if vprim[x] == g]
        wrows.append(dict(tsol_wbps_gene=g, tsol_gb_validated=";".join(prim),
                          tsol_gb_all_partners=";".join(f"{x}({rel})" for x, rel in ps),
                          tsol_gb_original=origmap.get(g, ""),
                          changed=";".join(sorted(set(filter(None, origmap.get(g, "").split(";"))))) != ";".join(sorted(prim))))
    W = pd.DataFrame(wrows)
    write_tsv(W, OUT / "crosswalk_wbps_side.tsv")
    # summary
    n = len(v); linked = v[v.locus_tag_link != ""]
    linked_in_wbps = linked[linked.original_status != "TsM_not_in_wbps"]
    s = []
    for k, x in v.groupby("validated_relation"):
        s.append(dict(metric=f"relation:{k}", n=len(x), fraction=round(len(x) / n, 4)))
    err = linked_in_wbps.locus_tag_link_correct.isin(["no", "partial"])
    s += [dict(metric="gb_genes_total", n=n, fraction=1.0),
          dict(metric="locus_tag_links_to_existing_wbps_gene", n=len(linked_in_wbps), fraction=round(len(linked_in_wbps) / n, 4)),
          dict(metric="locus_tag_links_wrong_or_incomplete", n=int(err.sum()), fraction=round(err.mean(), 4)),
          dict(metric="locus_tag_links_wrong", n=int((linked_in_wbps.locus_tag_link_correct == "no").sum()),
               fraction=round((linked_in_wbps.locus_tag_link_correct == "no").mean(), 4)),
          dict(metric="locus_tag_links_partial_gb_spans_multiple_wbps_genes", n=int((linked_in_wbps.locus_tag_link_correct == "partial").sum()),
               fraction=round((linked_in_wbps.locus_tag_link_correct == "partial").mean(), 4)),
          dict(metric="locus_tag_links_unverified", n=int((linked_in_wbps.locus_tag_link_correct == "unverified").sum()),
               fraction=round((linked_in_wbps.locus_tag_link_correct == "unverified").mean(), 4)),
          dict(metric="locus_tag_links_uncertain_paralog", n=int((linked_in_wbps.locus_tag_link_correct == "uncertain").sum()),
               fraction=round((linked_in_wbps.locus_tag_link_correct == "uncertain").mean(), 4)),
          dict(metric="locus_tag_links_confirmed", n=int((linked_in_wbps.locus_tag_link_correct == "yes").sum()),
               fraction=round((linked_in_wbps.locus_tag_link_correct == "yes").mean(), 4)),
          dict(metric="gb_genes_cds_mapped_to_wbps_genome", n=int((v.cds_mapped_bp > 0).sum()), fraction=round((v.cds_mapped_bp > 0).mean(), 4)),
          dict(metric="wbps_genes_with_validated_gb_counterpart", n=int((W.tsol_gb_validated != "").sum()),
               fraction=round((W.tsol_gb_validated != "").mean(), 4)),
          dict(metric="wbps_genes_counterpart_changed_vs_original", n=int(W.changed.sum()), fraction=round(W.changed.mean(), 4))]
    write_tsv(pd.DataFrame(s), OUT / "crosswalk_validation_summary.tsv")
    print(pd.DataFrame(s).to_string(), file=sys.stderr)
    print(v[v.tsol_gb_gene == "TSMEX_007196"].T.to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
