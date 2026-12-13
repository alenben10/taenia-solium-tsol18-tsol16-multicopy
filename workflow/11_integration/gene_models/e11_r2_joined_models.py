#!/usr/bin/env python3
"""Round 2 grading, step 2: transcript models joined across contigs, fragments, withdrawn models.

Only joins with a supporting transcript row of r2_cross_contig_evidence.tsv are built (verdict
supports_cross_contig_transcript of a cDNA / EST / gene record). Exon coordinates come from the evidence rows (the
breakpoint after the splice-site check) and from the round-1 catalogue models (5' / 3' exons not covered by the
transcript); the reading frame is followed from the catalogue start codon to the first in-frame stop across the
contigs (sequence: inputs_round2/genome_segments.fa).

Writes r2_joined_models.tsv (one row per exon), r2_joined_models.faa / .cds.fna (complete ORFs only: a partial model
is not a protein prediction), r2_withdrawn_models.tsv, intermediate/r2_model_catalogue.tsv (every r2 model with
protein / fragment status, read by e12 / e13).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

SEQ = G.read_fasta(L.BUNDLE / "genome_segments.fa")
ASM_OF = {c: "tsol_wbps" for c in SEQ}
for _k, _v in G.read_fasta(L.BUNDLE / "other_assembly_segments.fa").items():
    _a, _c = _k.split("|", 1)
    SEQ[_c] = _v
    ASM_OF[_c] = _a
EDGE_DIST = 300            # an open 3' model end within 300 bp of a contig end can be completed from another assembly
CANON_DONOR = ("GT", "GC")


def fetch(c, a, b):
    return SEQ[c][a - 1:b].upper()


def exon_seq(c, a, b, st):
    s = fetch(c, a, b)
    return G.revcomp(s) if st == "-" else s


def orf_through(exons, start_offset=0):
    """exons: list of (contig, start, end, strand) in transcript order. Follow the frame from start_offset (0-based in
    the spliced transcript) to the first in-frame stop. Returns (cds_nt, protein, stop_found, cds_exons)."""
    tx, pos = "", []
    for c, a, b, st in exons:
        s = exon_seq(c, a, b, st)
        tx += s
        rng = range(a, b + 1) if st == "+" else range(b, a - 1, -1)
        pos += [(c, p, st) for p in rng]
    j, prot = start_offset, []
    while j + 3 <= len(tx):
        aa = G.CODON.get(tx[j:j + 3], "X")
        if aa == "*":
            end = j + 3
            return tx[start_offset:end], "".join(prot), True, _blocks(pos[start_offset:end])
        prot.append(aa); j += 3
    return tx[start_offset:], "".join(prot), False, _blocks(pos[start_offset:])


def _blocks(pos):
    out = []
    for c, p, st in pos:
        if out and out[-1][0] == c and out[-1][3] == st and (p == out[-1][2] + 1 if st == "+" else p == out[-1][1] - 1):
            if st == "+":
                out[-1][2] = p
            else:
                out[-1][1] = p
        else:
            out.append([c, p, p, st])
    return [tuple(x) for x in out]


def ev_ids(X, cond):
    return ";".join(X[cond].evidence_id) or "none"


def main():
    X = G.read_tsv(G.OUT / "r2_cross_contig_evidence.tsv")
    MA = G.read_round1("intermediate/models_all.tsv").set_index("model_id")
    S = G.read_round1("model_selection.tsv").set_index("unit_id")
    MI = G.read_tsv(G.OUT / "model_intron_evidence.tsv")
    sup = X[X.verdict == "supports_cross_contig_transcript"]
    rows, models, prot, cds = [], [], {}, {}

    def add_model(mid, unit_ids, exons, junction_ev, status, note, start_offset=0, transcripts="NA", trim_last=False):
        if start_offset == "auto":
            # fragment without a start codon: the frame whose first in-frame stop lies furthest 3' (open reading frame)
            cand = []
            for o in (0, 1, 2):
                nt_o, p_o, stop_o, _ = orf_through(exons, o)
                cand.append((len(p_o), -o))
            start_offset = -max(cand)[1]
        nt, p, stop, cblocks = orf_through(exons, start_offset)
        if trim_last and stop:
            c, a, b, st = exons[-1]
            last = [x for x in cblocks if x[0] == c][-1]
            exons = exons[:-1] + [(c, a, last[2], st) if st == "+" else (c, last[1], b, st)]
        complete = stop and nt[:3] == "ATG" and len(nt) % 3 == 0 and "*" not in p
        cum = 0
        for k, (c, a, b, st) in enumerate(exons):
            part = [x for x in cblocks if x[0] == c and x[1] <= b and x[2] >= a]
            ph = (3 - ((cum - start_offset) % 3)) % 3 if (part and cum >= start_offset) else \
                ((0 if part else np.nan) if cum < start_offset else np.nan)
            rows.append(dict(model_id=mid, exon_order=k + 1, assembly=ASM_OF.get(c, "tsol_wbps"), contig=c, start=a, end=b, strand=st,
                             exon_length=b - a + 1, cds_part=";".join(f"{x[1]}-{x[2]}" for x in part) or "none",
                             gff_phase_of_first_cds_base=ph,
                             evidence_junction_to_next=(junction_ev[k] if k < len(junction_ev) else "NA (last exon)")))
            cum += b - a + 1
        models.append(dict(model_id=mid, unit_ids=";".join(unit_ids), n_exons=len(exons),
                           contigs=";".join(dict.fromkeys(c for c, *_ in exons)), cds_length=len(nt),
                           protein_length=len(p), starts_with_met=nt[:3] == "ATG", stop_codon_found=stop,
                           complete_orf=bool(complete), status=status,
                           protein_prediction_status=("complete_protein" if complete and status in ("joined_complete", "completed_from_other_assembly")
                                                      else ("unresolved" if complete and status.startswith(("joined_", "completed_"))
                                                            else "fragment_no_protein_prediction")),
                           supporting_transcripts=transcripts, note=note, protein=p,
                           exons=";".join(f"{c}:{a}-{b}({st})" for c, a, b, st in exons)))
        if complete and status.startswith(("joined_", "completed_")):
            prot[mid] = p
            cds[mid] = nt

    # ---------------- L084 / TsM_000085200 / contig_08084
    jx = sup[(sup.breakpoint.str.startswith("pathogen_TSM_contig_01079:")) & sup.breakpoint.str.contains("contig_02710")]
    if len(jx):
        bp = jx.breakpoint.iloc[0]                       # 'contig_01079:25121+>contig_02710:2537-'
        a_end = int(bp.split(">")[0].split(":")[1][:-1]); b_beg = int(bp.split(">")[1].split(":")[1][:-1])
        w = G.exons_from_str(MA.loc["WBPS:TsM_000085200", "cds_exons"])        # + strand
        up = [(MA.loc["WBPS:TsM_000085200", "contig"], a, min(b, a_end), "+") for a, b in w if a <= a_end]
        t = G.exons_from_str(MA.loc["WBPS:TsM_000120000", "cds_exons"])         # - strand: tail + FnIII exons
        fn3 = [e for e in t if e[1] == b_beg][0]
        tail = sorted([e for e in t if e[1] < fn3[0]], reverse=True)[0]
        c2 = MA.loc["WBPS:TsM_000120000", "contig"]
        # the tail exon is followed to the first in-frame stop; extend it to the GU338867 3' block end for the scan
        tail_tx = (c2, 1695, tail[1], "-")
        e_j = ev_ids(X, (X.breakpoint == bp))
        i2005 = MI[(MI.unit_id == "TsM_000120000") & (MI.intron_start == tail[1] + 1) & (MI.intron_end == fn3[0] - 1)]
        intr = (f"intron {tail[1] + 1}-{fn3[0] - 1}: pooled unique RNA-seq {int(i2005.pooled_unique.max())}, "
                f"EST {int(i2005.est_exact_all.max())} (round-1 model_intron_evidence.tsv); GU338867.1 block "
                f"{fn3[0]}-{fn3[1]},1695-{tail[1]}") if len(i2005) else "NA"
        i1 = MI[(MI.unit_id == "TsM_000085200") & (MI.model_id == "WBPS:TsM_000085200")]
        intr1 = "; ".join(f"intron {int(r.intron_start)}-{int(r.intron_end)}: {r.intron_evidence} (pooled unique {int(r.pooled_unique)}, "
                          f"EST {int(r.est_exact_all)} caveat-library only)" for r in i1.itertuples()) or "NA"
        exons = up + [(c2, fn3[0], fn3[1], "-"), tail_tx]
        add_model("r2:joined:TsM_000085200+TsM_000120000:GU338867_type", ["TsM_000085200", "TsM_000120000"], exons,
                  [intr1, f"cross-contig junction {bp}: {e_j}", intr], "joined_5prime_unresolved",
                  "transcript-supported from contig_01079:25066 (GU338867.1 / GT892870.1) to the 3' end; exons upstream of "
                  "25066 and the start codon = WBPS19 TsM_000085200 (annotation): the only EST over them (GT893206.1, caveat "
                  "library) matches exon 24804-25121 at 90.5 % (a paralogue) and also splices 24048-24277 upstream of the "
                  "WBPS start (module-10 locus model L028 variant below); N-terminus not decided", transcripts="GU338867.1;GT892870.1")
        lm = G.exons_from_str(MA.loc["locus_model:tsol_wbps:L028", "cds_exons"])
        up2 = [(MA.loc["WBPS:TsM_000085200", "contig"], a, min(b, a_end), "+") for a, b in lm if a <= a_end]
        add_model("r2:joined:L028_5prime+TsM_000120000:GU338867_type", ["TsM_000085200", "TsM_000120000"],
                  up2 + [(c2, fn3[0], fn3[1], "-"), tail_tx],
                  ["intron 24048-24277: 1 EST (GT893206.1, caveat library)", intr1, f"cross-contig junction {bp}: {e_j}", intr],
                  "joined_5prime_unresolved",
                  "variant of the joined model with the 5' exons of the module-10 locus model L028 (miniprot homology model; "
                  "extra exon 23756-24047 joined by intron 24048-24277, 1 caveat-library EST); same 3' part; N-terminus "
                  "not decided", transcripts="GU338867.1;GT892870.1;GT893206.1(paralogue-level)")
        # 3' fragment that now stands for the unit TsM_000120000
        add_model("r2:TsM_000120000:3prime_fragment_FnIII_tail", ["TsM_000120000"], [(c2, fn3[0], fn3[1], "-"), tail_tx],
                  [intr], "fragment_3prime",
                  "RNA-supported 3' part of the gene (FnIII exon + tail exon, intron 2005-2222); its 5' exons lie on "
                  "contig_01079 (GU338867-type transcripts) or contig_08084 (GT892185-type); no start codon of its own: "
                  "no signal-peptide / GPI call", start_offset=_frame_offset(exons, up), transcripts="GU338867.1;GT892870.1;GT892185.1")
    jy = sup[(sup.breakpoint.str.startswith("pathogen_TSM_contig_08084:")) & sup.breakpoint.str.contains("contig_02710")]
    if len(jy) and len(jx):
        bp2 = jy.breakpoint.iloc[0]
        a2 = int(bp2.split(">")[0].split(":")[1][:-1])
        # 5' end of the 08084 exon: acceptor at the start of the GT892026.1 block on contig_08084 (558-707, minus strand)
        g26 = X[(X["query"] == "GT892026.1") & X.block_b.str.startswith("pathogen_TSM_contig_08084")]
        hi = L.span_of(g26.block_b.iloc[0])[2] if len(g26) else a2
        exons2 = [("pathogen_TSM_contig_08084", a2, hi, "-"), (c2, fn3[0], fn3[1], "-"), tail_tx]
        add_model("r2:partial:contig_08084+TsM_000120000:GT892185_type", ["TsM_000120000"], exons2,
                  [f"cross-contig junction {bp2}: {ev_ids(X, X.breakpoint == bp2)}", intr], "partial_5prime_unresolved",
                  "GT892185.1 (5'-truncated EST) joins contig_08084:388-692 to the FnIII exon; exon 5' end (acceptor) at "
                  "contig_08084:707 from GT892026.1 (whose upstream exon matches contig_00664 / L007 only at 97.6 %, a "
                  "paralogue; intact at 99.8 % on tsol_pun JSUL01004291.1 / tsol_hua AOMU01014585.1); exons upstream of "
                  "contig_08084 not in tsol_wbps: not a protein prediction",
                  start_offset=_offset_for_frame(exons2, 1, _frame_offset(exons, up)), transcripts="GT892185.1;GT892026.1")

    # ---------------- models completed from another assembly (F1 of the round-2 fix-back): a selected model whose
    # 3' end is open (no stop) within 300 bp of a tsol_wbps contig end, where another assembly (tsol_mex first) carries
    # the contig colinearly and continues, and a transcript (mRNA / EST) on that contig extends the model's last exon
    # beyond the mapped contig end with canonical splice sites. Built from the tsol_wbps CDS up to its open end + the
    # other-assembly segments beyond it. Every attempt is listed in r2_completion_attempts.tsv.
    completions(add_model)
    # ---------------- TSO45-1: L119 (contig_04413) + TsM_000501100 (contig_00392)
    jc = sup[(sup.breakpoint.str.startswith("pathogen_TSM_contig_04413:")) & sup.breakpoint.str.contains("contig_00392")
             & (sup["query"] == "AF267122.1")]
    if len(jc):
        bp = jc.breakpoint.iloc[0]
        a_end = int(bp.split(">")[0].split(":")[1][:-1]); b_beg = int(bp.split(">")[1].split(":")[1][:-1])
        cur = G.exons_from_str(MA.loc["curated:tsol_wbps:L119", "cds_exons"])   # minus strand; first exon = highest
        first = sorted(cur, reverse=True)[0]
        exons = [("pathogen_TSM_contig_04413", a_end, first[1], "-"), ("pathogen_TSM_contig_00392", 74400, b_beg, "-")]
        add_model("r2:joined:L119+TsM_000501100:TSO45-1C_form", ["tsol_wbps:L119", "TsM_000501100"], exons,
                  [f"cross-contig junction {bp}: {ev_ids(X, X.breakpoint == bp)}"], "joined_complete",
                  "C-form transcript of the TSO45-1 gene (GenBank AF267122.1, TSO45-1C; also AF525461.1 TSO45W-C1): signal-"
                  "peptide exon of L119 spliced directly to the last exon on contig_00392; no FnIII unit (C-type). The A- and "
                  "B-form exons 2-3 of the same gene (AF267115.1, AF267121.1; gene record AF267123.1) lie on contig_04413 "
                  "and in a 166-nt assembly gap before the start of contig_00392; the A-form protein cannot be built from "
                  "tsol_wbps alone", transcripts="AF267122.1;AF525461.1", trim_last=True)
    if len(jc):
        # 5' fragment of L119 and 3' fragment of TsM_000501100 as placed by the TSO45-1A mRNA AF267115.1
        b115 = X[(X["query"] == "AF267115.1") & (X.evidence_type == "query_runs_off_contig_end")]
        add_model("r2:tsol_wbps:L119:5prime_fragment_SP_FnIII", ["tsol_wbps:L119"],
                  [("pathogen_TSM_contig_04413", 1034, 1103, "-"), ("pathogen_TSM_contig_04413", 550, 852, "-")],
                  ["intron 853-1033: published cDNAs AF267115.1 and the A-form TSO45 mRNAs (exact splice)"], "fragment_5prime",
                  "signal-peptide exon + first FnIII exon of the TSO45-1 gene (AF267115.1 blocks 1034-1103, 550-852); the "
                  "gene continues 3' beyond the contig_04413 start (gene record AF267123.1); the round-1 curated model ends "
                  "in the intron (stop at 503)", transcripts="AF267115.1;AF267123.1")
        add_model("r2:TsM_000501100:3prime_fragment", ["TsM_000501100"],
                  [("pathogen_TSM_contig_00392", 75034, 75157, "-"), ("pathogen_TSM_contig_00392", 74710, 74817, "-")],
                  ["intron 74818-75033: RNA-seq 10 pooled unique, EST, 9 published B-form cDNAs (round-1 table)"],
                  "fragment_3prime",
                  "3' part of the TSO45-1 gene (end of exon 3 from the contig_00392 end + last exon) as placed by "
                  "AF267115.1; exon 3 starts in the 166-nt assembly gap; reading frame = the open frame through both exons",
                  start_offset="auto",
                  transcripts="AF267115.1;AF267121.1;AF267123.1")
    M = pd.DataFrame(models)
    E = pd.DataFrame(rows)
    G.write_tsv(E, "r2_joined_models.tsv", sort=["model_id", "exon_order"])
    G.write_fasta({k: prot[k] for k in sorted(prot)}, G.OUT / "r2_joined_models.faa")
    G.write_fasta({k: cds[k] for k in sorted(cds)}, G.OUT / "r2_joined_models.cds.fna")
    G.write_tsv(M, "intermediate/r2_model_catalogue.tsv", sort=["model_id"])
    # ---------------- withdrawn models
    W = []
    if "revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084" in set(S.model_selected):
        W.append(dict(model_id="revised:TsM_000120000:curated5p_WBPS3p:tsol_wbps:L084", unit_id="TsM_000120000",
                      round1_status="selected (hybrid_automatic, RNA_partially_supported)",
                      reason="the junction that makes it a hybrid (signal-peptide exon 4195-4264 -> FnIII exon, intron "
                             "2538-4194) has no RNA evidence (0 spliced fragments in 35 libraries, no EST, no cDNA), while "
                             "two transcripts join the FnIII exon's acceptor (contig_02710:2537) to exons on other contigs: "
                             "GU338867.1 and GT892870.1 to contig_01079:25066-25121 (last exon of TsM_000085200, GT donor), "
                             "GT892185.1 to contig_08084:386-692; its signal-peptide and GPI calls therefore have no support",
                      evidence=";".join(sorted(set(sup[sup.breakpoint.str.contains("contig_02710:2537")].evidence_id))),
                      replaced_by="r2:TsM_000120000:3prime_fragment_FnIII_tail (unit representation, fragment, no signal-"
                                  "peptide / GPI call); joined transcript model r2:joined:TsM_000085200+TsM_000120000:"
                                  "GU338867_type; partial model r2:partial:contig_08084+TsM_000120000:GT892185_type"))
    if "revised:TsM_000501100:read_corrected:WBPS:TsM_000501100" in set(S.model_selected) and len(jc):
        W.append(dict(model_id="revised:TsM_000501100:read_corrected:WBPS:TsM_000501100", unit_id="TsM_000501100",
                      round1_status="selected (read_corrected_automatic, RNA_supported)",
                      reason="its intron (74818-75033) is RNA-supported, but the model is the 3' end of the TSO45-1 gene whose "
                             "5' exons lie on contig_04413 (L119) and in an assembly gap (gene record AF267123.1, mRNAs "
                             "AF267115.1 / AF267121.1 / AF267122.1); its start codon (75127) is an internal ATG of exon 3, so "
                             "the 63-aa ORF is not a protein of the gene",
                      evidence=";".join(sorted(set(sup[(sup.units_at_b.astype(str).str.contains("TsM_000501100")) |
                                                       (sup.units_at_a.astype(str).str.contains("TsM_000501100"))].evidence_id))),
                      replaced_by="r2:TsM_000501100:3prime_fragment (fragment, no protein prediction); gene-level: TSO45-1 "
                                  "(L119 + TsM_000501100; complete A-form protein only in the published records); C-form "
                                  "transcript r2:joined:L119+TsM_000501100:TSO45-1C_form"))
    G.write_tsv(pd.DataFrame(W), "r2_withdrawn_models.tsv", sort=["model_id"])
    print(M[["model_id", "protein_length", "complete_orf", "status"]].to_string(), file=sys.stderr)


def try_complete(r, c, tpos, st_c, ex, same, ident, q, blocks, k, ext):
    tgt = c["target"]
    wex = [(r.contig, a, b2, r.strand) for a, b2 in (ex if r.strand == "+" else ex[::-1])]
    seg = [(tgt, tpos + 1, ext, "+")] if st_c == "+" else [(tgt, ext, tpos - 1, "-")]
    more = [(tgt, t1, t2, st_c) for t1, t2 in blocks[k + 1:]]
    bad = []
    chain = [seg[0]] + more
    for (c1, a1, b1, s1), (c2, a2, b2, s2) in zip(chain, chain[1:]):
        don = fetch(tgt, b1 + 1, b1 + 2) if s1 == "+" else G.revcomp(fetch(tgt, a1 - 2, a1 - 1))
        acc = fetch(tgt, a2 - 2, a2 - 1) if s2 == "+" else G.revcomp(fetch(tgt, b2 + 1, b2 + 2))
        if don not in CANON_DONOR or acc != "AG":
            bad.append(f"{don}-{acc}")
    last = more[-1]
    more[-1] = (tgt, last[1], last[2] + 300, "+") if st_c == "+" else (tgt, max(1, last[1] - 300), last[2], "-")
    exons = wex + (seg if (seg[0][2] >= seg[0][1]) else []) + more
    nt, prot, stop, cb = orf_through(exons, 0)
    n_utr = 0
    # the stop codon must lie in an exon on the other assembly; exons after it (3' UTR introns) are dropped
    idx = [n for n, (c0, a0, b0, s0) in enumerate(exons) if cb and c0 == cb[-1][0] and a0 <= cb[-1][2] and b0 >= cb[-1][1]]
    in_last = bool(idx) and exons[idx[-1]][0] == tgt
    if in_last:
        n_utr = len(exons) - idx[-1] - 1
        exons = exons[:idx[-1] + 1]
    ok = (not bad) and stop and in_last and nt[:3] == "ATG" and len(nt) % 3 == 0
    status = "completed_from_other_assembly" if same else "completed_from_other_assembly_paralogue_structure"
    end3 = ex[-1][1] if r.strand == "+" else ex[0][0]
    reason = (f"tsol_wbps CDS to the open end {r.contig}:{end3} (= {c['asm']}:{tgt}:{tpos}); exon continued on {tgt} to the "
              f"donor at {ext}; further exons from {q} ({'same-locus' if same else 'paralogue-level'} identity {ident} on {tgt}); "
              f"splice sites {'canonical' if not bad else 'NON-canonical ' + ','.join(bad)}; "
              f"{(('stop codon in an exon on ' + tgt + (f' ({n_utr} further 3-prime UTR exon(s) of the transcript dropped)' if n_utr else '')) if in_last else 'stop codon before the tsol_wbps contig end') if stop else 'no stop codon'}; "
              f"protein {len(prot)} aa")
    note = (f"complete in {c['asm']} ({tgt}); truncated at the contig end in tsol_wbps. {reason}. "
            + ("" if same else "The exon structure beyond the tsol_wbps contig end comes from a paralogue-level transcript "
                               "(canonical splice sites on " + tgt + "): not a protein prediction."))
    jev = (["tsol_wbps intron of the selected model"] * (len(wex) - 1) +
           ([f"exon continues on {c['asm']}:{tgt} (no intron; same exon across the tsol_wbps contig end)"] if seg[0][2] >= seg[0][1] else []) +
           [f"{c['asm']}:{tgt} intron ({q})"] * (len(more) - 1))
    if seg[0][2] < seg[0][1]:
        jev[len(wex) - 1:len(wex) - 1] = [f"{c['asm']}:{tgt} intron ({q})"]
    jev = jev[:max(0, len(exons) - 1)]
    return dict(ok=ok, q=q, ident=ident, status=status, reason=reason, note=note, exons=exons, jev=jev,
                mid=f"r2:{r.unit_id}:completed_from_{c['asm']}_{tgt}")


def completions(add_model):
    S = G.read_round1("model_selection.tsv")
    MA = G.read_round1("intermediate/models_all.tsv").set_index("model_id")
    CL = dict(zip(*[G.read_tsv(L.BUNDLE / "contig_lengths.tsv")[c] for c in ("contig", "length")]))
    COL = L.Colinearity(G.read_tsv(L.BUNDLE / "contig_colinearity.tsv"), CL)
    B = G.read_tsv(L.BUNDLE / "alignment_blocks.tsv")
    REC = G.read_tsv(L.BUNDLE / "genbank_records_all_tsol.tsv").set_index("accession")
    ESTS = set(G.read_tsv(L.BUNDLE / "est_family_metadata.tsv").accession)
    att = []
    for r in S.itertuples():
        m = MA.loc[r.model_selected]
        if bool(m.has_stop):
            continue
        ex = G.exons_from_str(r.cds_exons)
        clen = CL[r.contig]
        end3 = ex[-1][1] if r.strand == "+" else ex[0][0]          # last CDS base (open 3' end)
        dist = (clen - end3) if r.strand == "+" else (end3 - 1)
        if dist > EDGE_DIST:
            continue
        side = "right" if r.strand == "+" else "left"
        base = dict(unit_id=r.unit_id, model=r.model_selected, contig=r.contig, strand=r.strand, open_3p_end=end3,
                    distance_to_contig_end=dist)
        conts = [c for c in COL.continuation(r.contig, side) if c["ok"] and c["target"] in SEQ]
        if not conts:
            att.append(dict(base, other_assembly="none", transcript="NA", outcome="not_modelled",
                            reason="no other-assembly contig (frozen in the bundle) continues colinearly beyond this contig end"))
            continue
        c = conts[0]
        tpos = COL.map_pos(r.contig, end3, c["asm"], c["target"])
        aln = COL.fw[r.contig]
        a_strand = aln[(aln.target_assembly == c["asm"]) & (aln.target == c["target"])].iloc[0].strand
        st_c = r.strand if a_strand == "+" else ("-" if r.strand == "+" else "+")
        b = B[(B.assembly == c["asm"]) & (B.contig == c["target"]) & (B.strand == st_c)]
        cands = []
        for (q, aid), g in b.groupby(["query", "aln_id"]):
            if q not in ESTS and str(REC.mol_type.get(q, "")) != "mRNA":
                continue
            g = g.sort_values("q1")
            blocks = [(int(x.t1), int(x.t2)) for x in g.itertuples()]
            k = [n for n, (t1, t2) in enumerate(blocks) if t1 <= tpos <= t2]
            if not k:
                continue
            k = k[0]
            ident = float(g.aln_ident.iloc[0])
            # transcript order on C = query order; blocks after k extend the gene beyond the mapped open end
            ext = (blocks[k][1] if st_c == "+" else blocks[k][0])
            beyond = blocks[k + 1:]
            if not beyond:
                continue
            cands.append((ident >= L.SAME_LOCUS_ID, ident, -len(beyond) if False else len(beyond), q, aid, blocks, k, ext))
        if not cands:
            att.append(dict(base, other_assembly=f"{c['asm']}:{c['target']}", transcript="none", outcome="not_modelled",
                            reason=f"continuation present on {c['asm']}:{c['target']} ({c['beyond']} bp beyond the mapped end); "
                                   "no mRNA / EST on it extends the model's last exon"))
            continue
        cands.sort(key=lambda x: (not x[0], -x[1], -x[2], x[3]))
        tried = []
        for same, ident, _, q, aid, blocks, k, ext in cands:
            res = try_complete(r, c, tpos, st_c, ex, same, ident, q, blocks, k, ext)
            tried.append(res)
            if res["ok"]:
                break
        for n, res in enumerate(tried):
            att.append(dict(base, other_assembly=f"{c['asm']}:{c['target']}", transcript=f"{res['q']}({res['ident']})",
                            outcome=("built:" + res["status"]) if res["ok"] else
                            ("not_modelled" if n == len(tried) - 1 else "rejected_candidate"), reason=res["reason"]))
        res = tried[-1]
        if res["ok"]:
            add_model(res["mid"], [r.unit_id], res["exons"], res["jev"], res["status"], res["note"], transcripts=res["q"],
                      trim_last=True)
    G.write_tsv(pd.DataFrame(att), "r2_completion_attempts.tsv", sort=["unit_id"])


def _frame_offset(exons, up):
    """0-based offset of the first complete codon of the 3' fragment = (length of the upstream CDS) mod 3 frame."""
    n = sum(b - a + 1 for _, a, b, _ in up)
    return (3 - n % 3) % 3


def _offset_for_frame(exons2, k_shared, off_shared):
    """offset in exons2 such that exon k_shared (0-based index) is read in the same frame as in the joined model."""
    n_before = sum(b - a + 1 for _, a, b, _ in exons2[:k_shared])
    return (n_before + off_shared) % 3


if __name__ == "__main__":
    main()
