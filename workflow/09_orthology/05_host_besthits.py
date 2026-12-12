#!/usr/bin/env python3
"""Per-gene host best hits from the DIAMOND --ultra-sensitive searches (task 3).

For each tsol_wbps gene and each host (hsap, sscr):
  best hit (max bit score; E <= 1e-3 reported, significance threshold applied later),
  % identity, alignment length, query / subject coverage of the HSP, bit score, E-value,
  reciprocal-best-hit status (host protein's best T. solium hit is this gene, ties allowed),
  number of host proteins hit at E <= 1e-5,
  and from the gapped alignments of ALL reported hits (<= 50 per query):
  longest ungapped identical aligned run, and longest ungapped aligned window with <= 1
  mismatch ("near-exact"), with the host protein carrying it.
Output: data/orthology/host_besthits.tsv
"""
import gzip
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
D = REPO / "data/orthology/host_diamond"
FWD = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
       "sstart", "send", "evalue", "bitscore", "qlen", "slen", "qcovhsp", "scovhsp",
       "qseq_gapped", "sseq_gapped"]
REV = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qlen", "slen",
       "qcovhsp", "scovhsp"]


def runs(qa, sa):
    """longest identical run and longest window with <=1 mismatch (gaps break windows)"""
    best_exact = best_1mm = 0
    cur = 0
    # segments without gaps
    segs, s = [], []
    for a, b in zip(qa, sa):
        if a == "-" or b == "-":
            if s:
                segs.append(s)
            s = []
        else:
            s.append(a == b)
    if s:
        segs.append(s)
    for seg in segs:
        cur = 0
        for m in seg:
            cur = cur + 1 if m else 0
            best_exact = max(best_exact, cur)
        lo, mm = 0, 0
        for hi, m in enumerate(seg):
            if not m:
                mm += 1
            while mm > 1:
                if not seg[lo]:
                    mm -= 1
                lo += 1
            best_1mm = max(best_1mm, hi - lo + 1)
    return best_exact, best_1mm


def main():
    idmap = pd.read_csv(REPO / "data/orthology/id_map.tsv", sep="\t", dtype=str).fillna("")
    sym = dict(zip(idmap.of_id, idmap.host_gene_symbol))
    pname = dict(zip(idmap.of_id, idmap.host_protein_name))
    hacc = dict(zip(idmap.of_id, idmap.protein_id))
    genes = idmap.loc[idmap.species_tag == "tsol_wbps", "of_id"].tolist()
    out = pd.DataFrame({"gene_id": [g.split("|", 1)[1] for g in genes]}, index=genes)
    for h in ("hsap", "sscr"):
        f = pd.read_csv(D / f"tsol_vs_{h}.tsv.gz", sep="\t", names=FWD, header=None)
        r = pd.read_csv(D / f"{h}_vs_tsol.tsv.gz", sep="\t", names=REV, header=None)
        rmax = r.groupby("qseqid").bitscore.transform("max")
        rbest = r[r.bitscore == rmax].groupby("qseqid").sseqid.apply(set).to_dict()
        f = f.sort_values(["qseqid", "bitscore", "evalue"], ascending=[True, False, True])
        best = f.drop_duplicates("qseqid").set_index("qseqid")
        nsig = f[f.evalue <= 1e-5].groupby("qseqid").sseqid.nunique()
        ex, nx, nxp = {}, {}, {}
        for q, sub in f.groupby("qseqid"):
            be, b1, bp = 0, 0, ""
            for s, qa, sa in zip(sub.sseqid, sub.qseq_gapped, sub.sseq_gapped):
                e, o = runs(qa, sa)
                be = max(be, e)
                if o > b1:
                    b1, bp = o, s
            ex[q], nx[q], nxp[q] = be, b1, bp
        p = f"{h}_"
        out[p + "best_hit"] = best.sseqid.reindex(out.index)
        out[p + "best_hit_acc"] = out[p + "best_hit"].map(hacc)
        out[p + "best_hit_symbol"] = out[p + "best_hit"].map(sym)
        out[p + "best_hit_name"] = out[p + "best_hit"].map(pname)
        out[p + "pident"] = best.pident.reindex(out.index)
        out[p + "aln_len"] = best.length.reindex(out.index)
        out[p + "qcov"] = best.qcovhsp.reindex(out.index)
        out[p + "scov"] = best.scovhsp.reindex(out.index)
        out[p + "bitscore"] = best.bitscore.reindex(out.index)
        out[p + "evalue"] = best.evalue.reindex(out.index)
        out[p + "slen"] = best.slen.reindex(out.index)
        out[p + "n_hits_e1e-5"] = nsig.reindex(out.index).fillna(0).astype(int)
        rbh = []
        for q, s in zip(out.index, out[p + "best_hit"]):
            if not isinstance(s, str):
                rbh.append(False)
                continue
            rbh.append(q in rbest.get(s, set()))
        out[p + "rbh"] = rbh
        out[p + "aln_longest_identical_run"] = pd.Series(ex).reindex(out.index).fillna(0).astype(int)
        out[p + "aln_longest_1mm_window"] = pd.Series(nx).reindex(out.index).fillna(0).astype(int)
        out[p + "aln_longest_1mm_window_host"] = pd.Series(nxp).reindex(out.index).fillna("")
        out[p + "aln_longest_1mm_window_host"] = out[p + "aln_longest_1mm_window_host"].str.split("|").str[1]
        out[p + "best_hit"] = out[p + "best_hit"].str.split("|").str[1]
    out.to_csv(REPO / "data/orthology/host_besthits.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
