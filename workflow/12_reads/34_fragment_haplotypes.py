#!/usr/bin/env python
"""34: allele combinations within single fragments (agent C2).  NO haplotype reconstruction.

Fragment = all alignments sharing a query name (both mates of a pair, supplementary pieces; one 454
read).  At each variable SNV the fragment's allele is ref / alt (BQ >= 20, flags as in 32, MAPQ >= 0);
'other' bases and mate disagreements make the fragment uninformative at that site.  Duplicates are
excluded, so 'independent fragments' = distinct non-duplicate templates.

Variable sites per locus: SNVs of results/read_based/variants_family_loci.tsv assigned to the locus
(primary_locus) whose class is fixed_alt / PSV_candidate / polymorphic_single_copy /
intermediate_AF_depth_ambiguous / sample_specific_in_collapsed in >= 1 Illumina run (indels and
multimap-only sites excluded).
Windows: every set of consecutive variable sites (i..j) spanning <= 700 bp and every pair of sites
<= 3,000 bp apart on one contig; a fragment counts for a window only if it is informative at ALL sites of the window.
Per window and run: distinct allele combinations and the fragments supporting each; n_hap_ge2 /
n_hap_ge3 = combinations seen in >= 2 / >= 3 fragments.  Per locus x run the window with the most
combinations (ties: more sites, then more fragments) is reported.

Second part: phasing of the published TSO45 (and TSOL16B, TSOL18 AF017788) differences: for every
published sequence aligned at >= 0.95 identity to a named-antigen contig, the positions where it differs
from WBPS (SNVs) are taken; fragments informative at >= 2 of them are classified as
all-published / all-reference / mixed (combination listed).

Outputs: results/read_based/fragment_haplotypes.tsv (locus x run),
data/reads/variants/family/fragment_haplotype_windows.tsv.gz (all windows),
results/read_based/published_variant_phasing.tsv.
"""
from __future__ import annotations

import importlib.util
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from pyfaidx import Fasta

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
OUT, RES = fc.VARDIR, fc.RES
REF = Fasta(str(fc.REF))
SKIP = 0x4 | 0x100 | 0x200 | 0x400
VARCL = {"fixed_alt", "PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous",
         "sample_specific_in_collapsed", "library_discordant_in_collapsed"}
MAX_PAIR_SPAN = 3000   # pairs of sites (mate pairs of SRR650708 reach ~2.5 kb)
MAX_BLOCK_SPAN = 700   # consecutive blocks (PE inserts 300-500 bp; 454 reads <= ~600 bp)


def ranked(c, n=None):
    """Counter items by count (descending), ties by the combination string: deterministic, unlike
    Counter.most_common(), whose tie order follows insertion order (set iteration, hash-seed dependent)."""
    items = sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))
    return items if n is None else items[:n]


def fragment_alleles(bam, contig, sites):
    """sites: list of (pos1, ref, alt).  Returns {qname: {pos: 'R'|'A'}} plus fragment spans."""
    if not sites:
        return {}
    allele = {}
    for p, r, a in sites:  # multiallelic positions: one entry, several alt bases
        allele.setdefault(p, (r.upper()[0], set()))[1].add(a.upper())
    poss = sorted(allele)
    obs = defaultdict(lambda: defaultdict(list))
    for rd in bam.fetch(contig, poss[0] - 1, poss[-1]):
        if rd.flag & SKIP or rd.cigartuples is None:
            continue
        # walk aligned pairs once
        rp, qp = rd.reference_start, 0
        quals, seq = rd.query_qualities, rd.query_sequence
        for op, ln in rd.cigartuples:
            if op in (0, 7, 8):
                for k in range(ln):
                    p1 = rp + k + 1
                    if p1 in allele:
                        b = seq[qp + k].upper()
                        q = quals[qp + k] if quals is not None else 40
                        r, alts = allele[p1]
                        obs[rd.query_name][p1].append(("R" if b == r else b if b in alts else "O", q))
                rp += ln
                qp += ln
            elif op in (2, 3):
                rp += ln
            elif op in (1, 4):
                qp += ln
    res = {}
    for qn, d in obs.items():
        out = {}
        for p, lst in d.items():
            lst = sorted(lst, key=lambda x: -x[1])
            if len({x[0] for x in lst}) > 1:
                if lst[0][1] == lst[1][1]:
                    continue
            b, q = lst[0]
            if q < 20 or b == "O":
                continue
            out[p] = b
        if out:
            res[qn] = out
    return res


def windows_for(sites):
    poss = [p for p, _, _ in sites]
    w = []
    for i in range(len(poss)):
        for j in range(i + 1, len(poss)):
            if poss[j] - poss[i] > MAX_PAIR_SPAN:
                break
            if poss[j] - poss[i] <= MAX_BLOCK_SPAN:
                w.append(tuple(poss[i:j + 1]))  # consecutive block
            if j > i + 1:
                w.append((poss[i], poss[j]))  # pair (non-adjacent)
    return list(dict.fromkeys(w))


def main():
    V = pd.read_csv(RES / "variants_family_loci.tsv", sep="\t", low_memory=False)
    S = V[(V.type == "SNV") & V.run.isin(fc.ILLUMINA) & V["class"].isin(VARCL)]
    S = S[["primary_locus", "contig", "pos", "ref", "alt"]].drop_duplicates()
    S["primary_locus"] = S.primary_locus.fillna("none")
    loci = fc.all_loci().set_index("locus")
    bams = {r: pysam.AlignmentFile(str(fc.FAMBAMDIR / f"{r}.family.bam")) for r in fc.RUNS}
    allw, best = [], []
    for (locus, contig), g in S.groupby(["primary_locus", "contig"]):
        sites = sorted(zip(g.pos, g.ref, g.alt))
        wins = windows_for(sorted({x[0]: x for x in sites}.values()))
        for run in fc.RUNS:
            fa = fragment_alleles(bams[run], contig, sites)
            bysite = defaultdict(set)
            for qn, d in fa.items():
                for p_ in d:
                    bysite[p_].add(qn)
            top = None
            for w in wins:
                combos = Counter()
                cand = bysite[w[0]] & bysite[w[-1]]
                if not cand:
                    continue
                for qn in cand:
                    d = fa[qn]
                    if all(p in d for p in w):
                        combos["".join(d[p] for p in w)] += 1
                if not combos:
                    continue
                n2 = sum(1 for v in combos.values() if v >= 2)
                n3 = sum(1 for v in combos.values() if v >= 3)
                rec = dict(locus=locus, contig=contig, run=run, window_sites=",".join(map(str, w)),
                           n_sites=len(w), span_bp=w[-1] - w[0] + 1, n_fragments=sum(combos.values()),
                           n_combinations=len(combos), n_hap_ge2=n2, n_hap_ge3=n3,
                           combinations=";".join(f"{k}:{v}" for k, v in ranked(combos)))  # R = reference base, letter = alt base
                allw.append(rec)
                key = (n3, n2, len(w), rec["n_fragments"])
                if top is None or key > top[0]:
                    top = (key, rec)
            L = loci.loc[locus] if locus in loci.index else None
            row = dict(locus=locus, named_antigen=fc.NAMED.get(locus, ""), contig=contig, run=run,
                       origin=fc.RUN_ORIGIN[run], n_variable_snvs=len(sites),
                       n_fragments_informative_ge2_sites=sum(1 for d in fa.values() if len(d) >= 2))
            if top:
                r = top[1]
                row.update(max_hap_ge3=r["n_hap_ge3"], max_hap_ge2=r["n_hap_ge2"], best_window_sites=r["window_sites"],
                           best_window_span_bp=r["span_bp"], best_window_fragments=r["n_fragments"],
                           best_window_combinations=r["combinations"])
            else:
                row.update(max_hap_ge3=0, max_hap_ge2=0)
            n3 = row["max_hap_ge3"]
            if n3 > 2:
                row["interpretation"] = (">2 allele combinations each in >= 3 independent fragments at one assembled "
                                         "locus: more than one copy OR pooled genotypes (several worms) - not "
                                         "distinguishable from fragments alone")
            elif n3 == 2:
                row["interpretation"] = "2 combinations: consistent with 2 haplotypes (heterozygous diploid, or 2 copy types)"
            else:
                row["interpretation"] = "<= 1 well-supported combination or no informative fragments"
            best.append(row)
    W = pd.DataFrame(allw)
    W.to_csv(OUT / "fragment_haplotype_windows.tsv.gz", sep="\t", index=False)
    B = pd.DataFrame(best)
    # add depth-based context
    G = pd.read_csv(RES / "isolate_genotypes.tsv", sep="\t", usecols=["locus", "run", "cds_depth_ratio", "copy_call"])
    B = B.merge(G, on=["locus", "run"], how="left")
    B.to_csv(RES / "fragment_haplotypes.tsv", sep="\t", index=False)
    print(B[B.named_antigen != ""][["locus", "named_antigen", "run", "n_variable_snvs", "max_hap_ge3", "max_hap_ge2",
                                     "best_window_sites", "best_window_combinations", "cds_depth_ratio"]].to_string())
    print(B[B.run.isin(fc.ILLUMINA)].groupby("run").max_hap_ge3.value_counts().unstack(fill_value=0))

    # ---------------- published variant phasing
    pubs = fc.published_alignments(sorted({loci.loc[l].contig for l in fc.NAMED}), OUT / "published")
    rows = []
    for p in pubs:
        if p["ident"] < 0.95 or p["pub_id"].endswith("_cds1") or p["pub_id"].endswith("_cds2") or "_cds" in p["pub_id"]:
            continue
        diffs = [(pos, str(REF[p["contig"]][pos - 1]).upper(), b) for pos, b in sorted(p["subs"].items())
                 if b in "ACGT" and b != str(REF[p["contig"]][pos - 1]).upper()]
        if len(diffs) < 2:
            continue
        for run in fc.RUNS:
            fa = fragment_alleles(bams[run], p["contig"], diffs)
            poss = [d[0] for d in diffs]
            pubb = {x[0]: x[2] for x in diffs}
            combos = Counter()
            nall_pub = nall_ref = nmixed = 0
            for qn, d in fa.items():
                cov = [x for x in poss if x in d]
                if len(cov) < 2:
                    continue
                s = "".join(f"{x}{'P' if d[x] == pubb[x] else 'r'}" for x in cov)
                combos[s] += 1
                al = {d[x] for x in cov}
                if all(d[x] == pubb[x] for x in cov):
                    nall_pub += 1
                elif al == {"R"}:
                    nall_ref += 1
                else:
                    nmixed += 1
            # maximum number of published differences seen together on one fragment
            pubb = {x[0]: x[2] for x in diffs}
            maxpub = max((sum(1 for x in poss if d.get(x) == pubb[x]) for d in fa.values()), default=0)
            rows.append(dict(pub_id=p["pub_id"], product=p["product"], contig=p["contig"], aln_identity=p["ident"],
                             n_published_snv_diffs=len(diffs), diff_positions=",".join(map(str, poss)),
                             diff_span_bp=poss[-1] - poss[0] + 1, run=run,
                             fragments_informative_ge2=nall_pub + nall_ref + nmixed,
                             fragments_all_published=nall_pub, fragments_all_reference=nall_ref,
                             fragments_mixed=nmixed, max_published_alleles_on_one_fragment=maxpub,
                             combinations=";".join(f"{k}:{v}" for k, v in ranked(combos, 25))))
    P = pd.DataFrame(rows)
    P.to_csv(RES / "published_variant_phasing.tsv", sep="\t", index=False)
    print(P[["pub_id", "product", "contig", "n_published_snv_diffs", "diff_span_bp", "run", "fragments_informative_ge2",
             "fragments_all_published", "fragments_all_reference", "fragments_mixed",
             "max_published_alleles_on_one_fragment"]].to_string())


if __name__ == "__main__":
    main()
