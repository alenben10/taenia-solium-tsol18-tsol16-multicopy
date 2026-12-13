#!/usr/bin/env python
"""77_thyd_selfalign.py: assembly-only haplotig test of T. hydatigena (GCA_036345935.2; referee S1-17), analysis of the
outputs of 77_thyd_selfalign.sh.

Subcommands
  selfalign  primary: minimap2 -x asm10 -D -c self-alignment (base-level; both directions); cross-check: the -P run without
             -c with identity = 1 - dv (metrics prefixed crosscheck_dv_). NOTE: the first version of this analysis used
             column 10 of the -P (no -c) PAF as matches; that column is a chaining estimate and understated identity
             (72 instead of 3,932 inter-sequence >= 10-kb blocks at >= 0.97); corrected 2026-12-12 20:40 before any use.
             * block = alignment of >= 10,000 columns at identity >= 0.97 (identity = matching bases / alignment columns,
               gaps included). Fraction of the assembly covered by blocks whose partner is a DIFFERENT sequence (both
               members of a pair are counted: "present twice"), and by off-diagonal blocks on the SAME sequence
               (segmental / tandem duplication); per length class (< 1 Mb, >= 1 Mb); purge_dups-style haplotig
               candidates = sequences with >= 50 % (and >= 80 %) of their length covered by blocks of one longer sequence.
             * OAF / oncA-like loci (genome-level calls, extra_species_family_calls.tsv): every alignment (identity >= 0.90,
               >= 500 columns) that covers the locus; category per locus:
                 'duplicated with flanks, other sequence'  >= 0.97, >= 10 kb, covers the locus and extends >= 5 kb on
                                                           both sides, partner on a different sequence (haplotig signature)
                 'duplicated with flanks, same sequence'   the same with the partner on the same sequence (segmental or
                                                           tandem block duplication)
                 'copy without its flanks'                 an alignment >= 0.90 covers >= 80 % of the locus but no block
                                                           with both flanks (paralogue signature: flanks differ)
                 'no assembled copy'                       none of the above.
               frac_OAF_bp_duplicated_with_flanks_other_sequence = bp of merged OAF spans in loci of the first category /
               all merged OAF bp (criterion H3 of the verdict rule in 78_thyd_kmer.py).
  busco      compleasm summary (S / D / F / I / M) and the placement of the Duplicated genes' copies.
Inputs : data/antigen_family/genomes_r1/thyd/thyd.fa(.fai); data/reads_xspecies/thyd/selfalign/thyd.self.asm10.c.paf.gz,
         thyd.self.asm10.paf.gz;
         results/antigen_family/extra_species_family_calls.tsv; data/reads_xspecies/thyd/compleasm/out/{summary.txt,
         metazoa_odb12/full_table.tsv}
Outputs: results/read_based/r2_thyd_selfalign_summary.tsv, r2_thyd_selfalign_oaf_blocks.tsv, r2_thyd_busco_summary.tsv
Command (repo root): nice -n 10 "$(conda info --base)/envs/adhesome-reads/bin/python" workflow/12_reads/77_thyd_selfalign.py selfalign|busco
"""
from __future__ import annotations

import collections
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results" / "read_based"
T = REPO / "data" / "reads_xspecies" / "thyd"
FAI = REPO / "data/antigen_family/genomes_r1/thyd/thyd.fa.fai"
PAF_C = T / "selfalign" / "thyd.self.asm10.c.paf.gz"     # base-level (-c): exact matches / columns (primary analysis)
PAF_P = T / "selfalign" / "thyd.self.asm10.paf.gz"       # -P, no -c: approximate; identity = 1 - dv (cross-check only)
CALLS = REPO / "results/antigen_family/extra_species_family_calls.tsv"
CMP = T / "compleasm" / "out"
BLOCK_LEN, BLOCK_ID, FLANK = 10_000, 0.97, 5_000


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def bp(iv):
    return sum(b - a for a, b in merge(iv))


def loci():
    L = pd.read_csv(CALLS, sep="\t", low_memory=False)
    L = L[(L.level == "genome") & (L.tag == "thyd") & L.family_class.isin(["OAF_member", "oncA_like"])].copy()
    L["start"] = L.start.astype(int); L["end"] = L.end.astype(int)
    return L


def analyse(paf, mode, prefix):
    """mode 'exact': identity = matches / columns (cg present, -c run); mode 'dv': identity = 1 - dv tag (no -c; column 10
    of such a PAF is only a chaining estimate and must not be used as matches - this was the error of the first analysis)."""
    clen = dict(l.split("\t")[:2] for l in open(FAI))
    clen = {k: int(v) for k, v in clen.items()}
    total = sum(clen.values())
    L = loci()
    byc = collections.defaultdict(list)
    for i, r in L.iterrows():
        byc[r.contig].append((r.start, r.end, i))
    other, same = collections.defaultdict(list), collections.defaultdict(list)
    pair_cov = collections.defaultdict(list)           # (query, partner) -> intervals on the query (blocks)
    lhits = collections.defaultdict(list)
    n_lines = n_blocks = 0
    with gzip.open(paf, "rt") as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            n_lines += 1
            q, qs, qe, st, t, ts, te, nm, al = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
            if mode == "exact":
                ident = nm / al if al else 0.0
            else:
                dv = [x for x in f[12:] if x.startswith("dv:f:")]
                ident = 1 - float(dv[0][5:]) if dv else 0.0
            if al >= BLOCK_LEN and ident >= BLOCK_ID:
                n_blocks += 1
                if q != t:
                    other[q].append((qs, qe)); pair_cov[(q, t)].append((qs, qe))
                else:
                    same[q].append((qs, qe))
            if ident >= 0.90 and al >= 500 and q in byc:
                for a, b, i in byc[q]:
                    if qs < b and qe >= a:
                        lhits[i].append(dict(t=t, ts=ts, te=te, qs=qs, qe=qe, st=st, ident=ident, al=al, same=(q == t)))
    cov_o = {c: bp(v) for c, v in other.items()}; cov_s = {c: bp(v) for c, v in same.items()}
    small = {c for c, l in clen.items() if l < 1_000_000}
    rows = []

    def m(metric, value, definition):
        rows.append(dict(metric=prefix + metric, value=value, definition=definition))
    m("assembly_bp", total, "thyd.fa"); m("n_sequences", len(clen), "")
    m("n_sequences_lt_1Mb", len(small), ""); m("bp_on_sequences_lt_1Mb", sum(clen[c] for c in small), "")
    m("paf_lines", n_lines, f"{paf.name}; identity = {'matches / columns' if mode == 'exact' else '1 - dv (approximate)'}"); m("n_blocks", n_blocks, ">= 10 kb, >= 0.97")
    m("frac_assembly_in_blocks_other_sequence", sum(cov_o.values()) / total,
      "fraction of assembly bp covered by >= 0.97 / >= 10 kb blocks whose partner is a different sequence (both members counted)")
    m("frac_assembly_in_blocks_same_sequence", sum(cov_s.values()) / total, "off-diagonal blocks on the same sequence")
    m("frac_lt1Mb_bp_in_blocks_other_sequence", sum(cov_o.get(c, 0) for c in small) / max(1, sum(clen[c] for c in small)), "")
    m("frac_ge1Mb_bp_in_blocks_other_sequence",
      sum(v for c, v in cov_o.items() if c not in small) / max(1, total - sum(clen[c] for c in small)), "")
    # purge_dups-style haplotig candidates: a sequence covered by blocks of one longer partner
    cand50, cand80 = [], []
    for (q, t), iv in pair_cov.items():
        if clen[t] < clen[q]:
            continue
        f = bp(iv) / clen[q]
        if f >= 0.5:
            cand50.append((q, t, f))
        if f >= 0.8:
            cand80.append((q, t, f))
    c50 = {q for q, _, _ in cand50}; c80 = {q for q, _, _ in cand80}
    m("haplotig_candidates_ge50pct_n", len(c50), "sequences with >= 50 % of their length in blocks of ONE longer sequence")
    m("haplotig_candidates_ge50pct_bp", sum(clen[c] for c in c50), "")
    m("haplotig_candidates_ge80pct_n", len(c80), ">= 80 %")
    m("haplotig_candidates_ge80pct_bp", sum(clen[c] for c in c80), "")
    m("haplotig_candidates_ge50pct_list", ";".join(f"{q}({clen[q]})~{t}:{f:.2f}" for q, t, f in sorted(cand50, key=lambda x: -clen[x[0]])[:40]),
      "first 40 by length: candidate(length)~partner:covered fraction")
    # per locus
    out = []
    for i, r in L.iterrows():
        hs = lhits.get(i, [])
        llen = r.end - r.start + 1
        full = [h for h in hs if h["qs"] <= r.start - 1 and h["qe"] >= r.end]
        for h in full:
            h["left"] = r.start - 1 - h["qs"]; h["right"] = h["qe"] - r.end
        flank = [h for h in full if h["ident"] >= BLOCK_ID and h["al"] >= BLOCK_LEN and h["left"] >= FLANK and h["right"] >= FLANK]
        fo = [h for h in flank if not h["same"]]; fs = [h for h in flank if h["same"]]
        copy = [h for h in hs if min(h["qe"], r.end) - max(h["qs"], r.start - 1) >= 0.8 * llen]
        if fo:
            cat, best = "duplicated with flanks, other sequence", max(fo, key=lambda h: min(h["left"], h["right"]))
        elif fs:
            cat, best = "duplicated with flanks, same sequence", max(fs, key=lambda h: min(h["left"], h["right"]))
        elif copy:
            cat, best = "copy without its flanks", max(copy, key=lambda h: h["ident"] * h["al"])
        else:
            cat, best = "no assembled copy", None
        out.append(dict(locus=r.locus, family_class=r.family_class, contig=r.contig, start=r.start, end=r.end,
                        contig_len=clen[r.contig], on_sequence_lt_1Mb=r.contig in small,
                        contig_is_haplotig_candidate_ge50pct=r.contig in c50, n_alignments_ge0_90=len(hs), category=cat,
                        partner=(f"{best['t']}:{best['ts'] + 1}-{best['te']}({best['st']})" if best else "NA"),
                        partner_len=clen[best["t"]] if best else None,
                        partner_identity=round(best["ident"], 4) if best else None, partner_aln_columns=best["al"] if best else None,
                        left_flank_bp=best.get("left") if best else None, right_flank_bp=best.get("right") if best else None))
    O = pd.DataFrame(out)
    for cls in ("OAF_member", "oncA_like"):
        x = O[O.family_class == cls]
        vc = x.category.value_counts().to_dict()
        m(f"{cls}_n_loci", len(x), "")
        for k in ("duplicated with flanks, other sequence", "duplicated with flanks, same sequence", "copy without its flanks",
                  "no assembled copy"):
            m(f"{cls}_loci_{k.replace(' ', '_').replace(',', '')}", vc.get(k, 0), "")
        m(f"{cls}_loci_on_sequences_lt_1Mb", int(x.on_sequence_lt_1Mb.sum()), "")
        m(f"{cls}_loci_on_haplotig_candidates_ge50pct", int(x.contig_is_haplotig_candidate_ge50pct.sum()), "")
        iv_all = collections.defaultdict(list); iv_dup = collections.defaultdict(list)
        for _, y in x.iterrows():
            iv_all[y.contig].append((y.start - 1, y.end))
            if y.category == "duplicated with flanks, other sequence":
                iv_dup[y.contig].append((y.start - 1, y.end))
        a_bp = sum(bp(v) for v in iv_all.values()); d_bp = sum(bp(v) for v in iv_dup.values())
        key = "OAF" if cls == "OAF_member" else "oncA"
        m(f"{key}_bearing_bp_merged", a_bp, "merged locus spans")
        m(f"frac_{key}_bp_duplicated_with_flanks_other_sequence", d_bp / a_bp if a_bp else float("nan"),
          "criterion H3 (OAF) of the verdict rule in 78_thyd_kmer.py")
        m(f"frac_{key}_bp_on_sequences_in_blocks_other_sequence",
          sum(bp([(max(a, c0), min(b, c1)) for a, b in iv_all[c] for c0, c1 in merge(other.get(c, [])) if min(b, c1) > max(a, c0)])
              for c in iv_all) / a_bp if a_bp else float("nan"),
          "fraction of the locus bp that lies inside any >= 0.97 / >= 10 kb inter-sequence block")
    return rows, O


def stage_selfalign():
    rows, O = analyse(PAF_C, "exact", "")
    rows2, O2 = analyse(PAF_P, "dv", "crosscheck_dv_")
    O = O.merge(O2[["locus", "category", "partner", "partner_identity"]].rename(columns={
        "category": "crosscheck_dv_category", "partner": "crosscheck_dv_partner", "partner_identity": "crosscheck_dv_identity"}),
        on="locus", how="left")
    O.to_csv(RES / "r2_thyd_selfalign_oaf_blocks.tsv", sep="\t", index=False, na_rep="NA")
    keep = [r for r in rows2 if not r["metric"].endswith(("assembly_bp", "n_sequences", "n_sequences_lt_1Mb",
                                                          "bp_on_sequences_lt_1Mb"))]
    pd.DataFrame(rows + keep).to_csv(RES / "r2_thyd_selfalign_summary.tsv", sep="\t", index=False, float_format="%.5g")
    print(pd.DataFrame(rows + keep)[["metric", "value"]].to_string(), file=sys.stderr)


def stage_busco():
    clen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
    txt = (CMP / "summary.txt").read_text()
    rows = [dict(metric="compleasm_summary_txt", value=" ".join(txt.split()), definition="verbatim")]
    ft = []
    for ln in open(CMP / "metazoa_odb12" / "full_table.tsv"):
        if ln.startswith("#") or ln.startswith("Gene\t"):
            continue
        f = ln.rstrip("\n").split("\t")
        ft.append(f)
    genes = collections.defaultdict(list)
    for f in ft:
        genes[f[0]].append(f)
    status = {g: v[0][1] for g, v in genes.items()}
    vc = collections.Counter(status.values())
    n_lineage = sum(1 for l in open(REPO / "data/interpro/compleasm_lib/metazoa_odb12/scores_cutoff"))
    for k in ("Single", "Duplicated", "Fragmented", "Incomplete", "Missing"):
        rows.append(dict(metric=f"{k}_n", value=vc.get(k, 0), definition="genes (full_table.tsv)"))
    # genes absent from full_table are Missing
    miss = n_lineage - len(genes) + vc.get("Missing", 0)
    rows.append(dict(metric="lineage_n_genes", value=n_lineage, definition="metazoa_odb12 scores_cutoff lines"))
    rows.append(dict(metric="Missing_n_incl_absent", value=miss, definition=""))
    for k in ("Single", "Duplicated", "Fragmented", "Incomplete"):
        rows.append(dict(metric=f"{k}_pct", value=100 * vc.get(k, 0) / n_lineage, definition=""))
    rows.append(dict(metric="Missing_pct", value=100 * miss / n_lineage, definition=""))
    comp = vc.get("Single", 0) + vc.get("Duplicated", 0)
    rows.append(dict(metric="duplicated_frac_of_complete", value=vc.get("Duplicated", 0) / comp if comp else float("nan"),
                     definition="criterion H4 part 1 of the verdict rule in 78_thyd_kmer.py"))
    dup = {g: v for g, v in genes.items() if status[g] == "Duplicated"}
    same = sum(1 for v in dup.values() if len({f[2] for f in v}) == 1)
    small = sum(1 for v in dup.values() if any(clen.get(f[2], 0) < 1_000_000 for f in v))
    rows.append(dict(metric="duplicated_genes_all_copies_on_one_sequence", value=same, definition="tandem / same-sequence copies"))
    rows.append(dict(metric="duplicated_genes_with_a_copy_on_a_sequence_lt_1Mb", value=small, definition="haplotig-like placement"))
    single_small = sum(1 for g, v in genes.items() if status[g] == "Single" and clen.get(v[0][2], 0) < 1_000_000)
    rows.append(dict(metric="single_genes_on_sequences_lt_1Mb", value=single_small, definition=""))
    pd.DataFrame(rows).to_csv(RES / "r2_thyd_busco_summary.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(rows).to_string(), file=sys.stderr)


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else ""
    {"selfalign": stage_selfalign, "busco": stage_busco}.get(st, lambda: sys.exit("usage: selfalign|busco"))()
