#!/usr/bin/env python
"""61_xsp_unit_align.py - Task 2a (round 2, sub-team B2): the T. solium TSOL18 unit and its flank against T. multiceps.

Inputs (read-only):
  data/reads/ref/tsol_wbps_mt.fa                     T. solium WBPS19 + mito; contig pathogen_TSM_contig_01408 (18,098 bp)
  data/antigen_family/genomes/tmul.fa                T. multiceps WBPS19 PRJNA307624 (chromosome level)
  data/antigen_family/synteny/adhoc/tmul_18K_array.fa  the referee's region LG5:18,170,001-18,270,000 (checked identical)
  results/antigen_family/type18_type16_copies_detail.tsv   18K gene loci (for unit -> gene locus labels)
Method:
  minimap2 2.31 -x asm20 -c --eqx -N 50 -p 0.5 (the referee's preset; plus -N 100 -p 0.1 for catalogues) and
  blastn (megablast, -evalue 1e-10) as a check. identity = matching columns / alignment columns (gaps count as columns,
  N counts as mismatch) for both tools (minimap2 PAF col10/col11; BLAST pident).
Outputs (results/read_based/):
  r2_xsp_18K_tsol_vs_tmul_alignments.tsv  every alignment of the T. solium contig / unit / flank in T. multiceps
                                          (referee region, wide window LG5:18.09-18.28 Mb, whole genome; minimap2 and blastn)
  r2_xsp_18K_tmul_units.tsv               catalogue of T. multiceps unit copies (T. multiceps reference unit and the T. solium
                                          unit as probes), with orientation, completeness, identity, period, gene locus, gaps
  r2_xsp_18K_tmul_unit_pairs.tsv          identity between every pair of T. multiceps unit copies (blastn, best HSP)
  r2_xsp_18K_tsol_self_hits.tsv           internal repeats of the T. solium contig (unit and flank), blastn self-comparison
  r2_xsp_18K_breakpoints_in_tmul.tsv      T. solium breakpoints 4,610 / 5,061 / 5,062 / 5,363 / 5,364 / 9,204 / 9,230 / 10,749
                                          projected through every alignment onto T. multiceps, with the nearest structural feature
  r2_xsp_18K_dotplot_segments.tsv         tidy dot-plot data (query,target,q_start,q_end,t_start,t_end,strand,identity,aln_len)
  r2_xsp_18K_dotplot.png                  quick-look dot plots
  data/reads_xspecies/unit_align/arm_differences_sites.tsv   every difference between the two arms (mirror register),
                                          used by 66_tmul_pacbio_units.py for read support (final table r2_tmul_array_arm_differences.tsv)
Command: $(conda info --base)/envs/adhesome-reads/bin/python workflow/12_reads/61_xsp_unit_align.py   (2 threads, < 1 min)
"""
from __future__ import annotations

import collections
import csv
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

W = X.XDIR / "unit_align"; W.mkdir(parents=True, exist_ok=True)
RES = X.RES
G = X.TMUL
WCTG, WS, WE = X.TMUL_WIDE
RCTG, RS, RE = X.TMUL_REGION
MM_ASM = ["minimap2", "-x", "asm20", "-c", "--eqx", "-t", "2"]
BLAST_FMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident qlen slen"


# ----------------------------------------------------------------------------------------------- sequences
def prepare():
    tsol = X.faidx(X.TSOL_REF, X.TSOL_CONTIG)
    assert len(tsol) == X.TSOL_CONTIG_LEN, len(tsol)
    unit, flank = tsol[:5363], tsol[5363:]
    X.write_fasta(W / "tsol_contig01408.fa", [("tsol_contig01408", tsol)])
    X.write_fasta(W / "tsol_unit.fa", [("tsol_unit_1-5363", unit)])
    X.write_fasta(W / "tsol_flank.fa", [("tsol_flank_5364-18098", flank)])
    X.write_fasta(W / "tsol_queries.fa", [("tsol_contig01408", tsol), ("tsol_unit_1-5363", unit),
                                          ("tsol_flank_5364-18098", flank)])
    reg = X.faidx(G, f"{RCTG}:{RS}-{RE}")
    ref_reg = "".join(X.read_fasta(X.REPO / "data/antigen_family/synteny/adhoc/tmul_18K_array.fa").values()).upper()
    same = reg == ref_reg
    X.write_fasta(W / "tmul_region.fa", [(f"{RCTG}_{RS}-{RE}", reg)])
    wide = X.faidx(G, f"{WCTG}:{WS}-{WE}")
    X.write_fasta(W / "tmul_wide.fa", [(f"{WCTG}_{WS}-{WE}", wide)])
    c, s, e = X.TMUL_REF_UNIT
    ru = X.faidx(G, f"{c}:{s}-{e}")
    X.write_fasta(W / "tmul_refunit.fa", [("tmul_refunit_A1-2", ru)])
    npos = [i + 1 for i, b in enumerate(tsol) if b == "N"]
    return dict(tsol=tsol, unit=unit, flank=flank, reg=reg, wide=wide, refunit=ru, region_identical=same, tsol_N=npos)


def mm(target, query, extra=()):
    return X.parse_paf(X.run(MM_ASM + list(extra) + [target, query]))


def offset_recs(recs, ctg, off):
    """Region-target records -> genome coordinates (off = region start - 1)."""
    for r in recs:
        r["tname_region"] = r["tname"]; r["tname"] = ctg
        r["tstart"] += off; r["tend"] += off
    return recs


def blast(query, subject):
    out = X.run(["blastn", "-query", query, "-subject", subject, "-evalue", "1e-10", "-outfmt", BLAST_FMT, "-dust", "no"])
    rows = []
    for ln in out.splitlines():
        f = ln.split("\t")
        d = dict(zip(BLAST_FMT.split()[1:], f))
        for k in ("length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "nident", "qlen", "slen"):
            d[k] = int(d[k])
        d["pident"] = float(d["pident"]); d["bitscore"] = float(d["bitscore"])
        rows.append(d)
    return rows


# ----------------------------------------------------------------------------------------------- loci
def gene_loci():
    p = X.REPO / "results/antigen_family/type18_type16_copies_detail.tsv"
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    return [r for r in rows if r["assembly_tag"] == "tmul"]


def overl(a1, a2, b1, b2):
    return max(0, min(a2, b2) - max(a1, b1) + 1)


def main():
    S = prepare()
    off_r, off_w = RS - 1, WS - 1
    allrows = []

    def add(recs, scope, method, preset):
        for r in recs:
            allrows.append(dict(query=r["qname"], target=r["tname"], scope=scope, method=method, preset=preset,
                                q_start=r["qstart"] + 1, q_end=r["qend"], strand=r["strand"],
                                t_start=r["tstart"] + 1, t_end=r["tend"], matches=r["nmatch"], aln_columns=r["alen"],
                                identity=round(r["identity"], 5), mapq=r.get("mapq"), tp=r.get("tp", "NA"),
                                NM=r.get("NM", "NA")))

    q = W / "tsol_queries.fa"
    reg_recs = offset_recs(mm(W / "tmul_region.fa", q, ["-N", "50", "-p", "0.5"]), RCTG, off_r)
    add(reg_recs, "referee_region_LG5:18170001-18270000", "minimap2", "asm20 -N 50 -p 0.5")
    wide_recs = offset_recs(mm(W / "tmul_wide.fa", q, ["-N", "100", "-p", "0.1"]), WCTG, off_w)
    add(wide_recs, "wide_window_LG5:18090001-18280000", "minimap2", "asm20 -N 100 -p 0.1")
    gen_recs = mm(G, q, ["-N", "50", "-p", "0.5"])
    add(gen_recs, "whole_genome", "minimap2", "asm20 -N 50 -p 0.5")
    gen_recs_all = mm(G, q, ["-N", "100", "-p", "0.1"])
    add(gen_recs_all, "whole_genome", "minimap2", "asm20 -N 100 -p 0.1")
    for qq in ("tsol_unit.fa", "tsol_flank.fa"):
        for b in blast(W / qq, W / "tmul_wide.fa"):
            s1, s2 = sorted((b["sstart"], b["send"]))
            allrows.append(dict(query=b["qseqid"], target=WCTG, scope="wide_window_LG5:18090001-18280000",
                                method="blastn", preset="megablast evalue 1e-10 dust no", q_start=b["qstart"],
                                q_end=b["qend"], strand="+" if b["sstart"] < b["send"] else "-", t_start=s1 + off_w,
                                t_end=s2 + off_w, matches=b["nident"], aln_columns=b["length"],
                                identity=round(b["nident"] / b["length"], 5), mapq="NA", tp="NA",
                                NM=b["length"] - b["nident"]))
    cols = ["query", "target", "scope", "method", "preset", "q_start", "q_end", "strand", "t_start", "t_end", "matches",
            "aln_columns", "identity", "mapq", "tp", "NM"]
    allrows.sort(key=lambda r: (r["scope"], r["method"], r["preset"], r["query"], r["target"], r["t_start"]))
    X.write_tsv(RES / "r2_xsp_18K_tsol_vs_tmul_alignments.tsv", allrows, cols)

    # ------------------------------------------------------------------ T. multiceps unit catalogue
    # candidates: every hit of either probe (minimap2 -N 1000 -p 0, >= 300 alignment columns), merged; each candidate
    # is then re-aligned locally (window +-1.5 kb) to both probes so that every row is computed the same way.
    ru_hits = mm(G, W / "tmul_refunit.fa", ["-N", "1000", "-p", "0"])
    ts_all = mm(G, W / "tsol_unit.fa", ["-N", "1000", "-p", "0"])
    cand = sorted([(r["tname"], r["tstart"] + 1, r["tend"]) for r in ru_hits + ts_all if r["alen"] >= 300])
    merged = []
    for c, s, e in cand:
        if merged and merged[-1][0] == c and s <= merged[-1][2] - 200:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    loci = gene_loci()
    gaps = X.TMUL_GAPS
    ru_len = len(S["refunit"])
    clen = {ln.split("\t")[0]: int(ln.split("\t")[1]) for ln in open(str(G) + ".fai")}

    def local(probe, c, s, e):
        ws, we = max(1, s - 1500), min(clen[c], e + 1500)
        X.write_fasta(W / "tmpx_win.fa", [("win", X.faidx(G, f"{c}:{ws}-{we}"))])
        hs = X.parse_paf(X.run(MM_ASM + ["-N", "50", "-p", "0", W / "tmpx_win.fa", W / probe]))
        for h in hs:
            h["tstart"] += ws - 1; h["tend"] += ws - 1; h["tname"] = c
        hs = [h for h in hs if overl(h["tstart"] + 1, h["tend"], s, e) > 0]
        return max(hs, key=lambda h: (overl(h["tstart"] + 1, h["tend"], s, e), h["alen"])) if hs else None

    units = []
    for c, s, e in merged:
        r = local("tmul_refunit.fa", c, s, e)
        best = local("tsol_unit.fa", c, s, e)
        if r is None:
            continue
        d = dict(contig=r["tname"], aln_start=r["tstart"] + 1, aln_end=r["tend"], strand=r["strand"],
                 refunit_q_start=r["qstart"] + 1, refunit_q_end=r["qend"], refunit_aln_columns=r["alen"],
                 refunit_matches=r["nmatch"], identity_to_tmul_refunit=round(r["identity"], 5),
                 refunit_coverage=round((r["qend"] - r["qstart"]) / ru_len, 4))
        # extrapolated full unit (refunit coordinates 1..5366 projected linearly beyond the aligned part)
        if r["strand"] == "+":
            d["unit_start_extrap"] = r["tstart"] + 1 - r["qstart"]; d["unit_end_extrap"] = r["tend"] + (ru_len - r["qend"])
        else:
            d["unit_start_extrap"] = r["tstart"] + 1 - (ru_len - r["qend"]); d["unit_end_extrap"] = r["tend"] + r["qstart"]
        d["complete"] = "yes" if d["refunit_coverage"] >= 0.98 else "partial"
        a = X.project(r, 3000)
        d["anchor_refunit3000"] = a[0] if a else None
        if d["contig"] == "LG5":
            d["dist_to_nearest_gap_run"] = min(min(abs(d["aln_start"] - g2), abs(d["aln_end"] - g1)) for g1, g2 in gaps)
        else:
            d["dist_to_nearest_gap_run"] = None
        d["contig_length"] = clen[c]
        d["dist_to_contig_end"] = min(d["aln_start"] - 1, clen[c] - d["aln_end"])
        if best:
            d.update(tsol_unit_q_start=best["qstart"] + 1, tsol_unit_q_end=best["qend"], tsol_aln_columns=best["alen"],
                     tsol_matches=best["nmatch"], identity_to_tsol_unit=round(best["identity"], 5),
                     tsol_strand=best["strand"])
        gl = [l for l in loci if l["contig"] == d["contig"] and overl(int(l["start"]), int(l["end"]), d["aln_start"], d["aln_end"]) > 0]
        d["gene_loci"] = ";".join(f"{l['locus']}({l['strand']},{l['completeness']})" for l in gl) or "none"
        units.append(d)
    # names and periods
    lg5 = [u for u in units if u["contig"] == "LG5"]
    arm1 = [u for u in lg5 if 18178000 <= u["aln_start"] <= 18206000 and u["strand"] == "+"]
    arm2 = [u for u in lg5 if 18234000 <= u["aln_start"] <= 18260200 and u["strand"] == "-"]
    for i, u in enumerate(sorted(arm1, key=lambda u: u["aln_start"])):
        u["unit_id"] = f"A1-{i + 1}"; u["group"] = "array arm 1 (direct; numbered from the outer end)"
    for i, u in enumerate(sorted(arm2, key=lambda u: -u["aln_start"])):
        u["unit_id"] = f"A2-{i + 1}"; u["group"] = "array arm 2 (inverted; numbered from the outer end, gap side)"
    k = 0
    for u in units:
        if "unit_id" not in u:
            k += 1
            u["unit_id"] = f"X{k}"
            u["group"] = {True: "outside the two arms"}[True]
    for grp in (arm1, arm2):
        g = sorted(grp, key=lambda u: u["aln_start"])
        for a, b in zip(g, g[1:]):
            if a["anchor_refunit3000"] and b["anchor_refunit3000"]:
                b["period_to_left_neighbour"] = b["anchor_refunit3000"] - a["anchor_refunit3000"]
    ucols = ["unit_id", "group", "contig", "aln_start", "aln_end", "strand", "unit_start_extrap", "unit_end_extrap",
             "complete", "refunit_q_start", "refunit_q_end", "refunit_coverage", "refunit_aln_columns", "refunit_matches",
             "identity_to_tmul_refunit", "tsol_strand", "tsol_unit_q_start", "tsol_unit_q_end", "tsol_aln_columns",
             "tsol_matches", "identity_to_tsol_unit", "anchor_refunit3000", "period_to_left_neighbour",
             "dist_to_nearest_gap_run", "contig_length", "dist_to_contig_end", "gene_loci"]
    units.sort(key=lambda u: (u["contig"], u["aln_start"]))
    X.write_tsv(RES / "r2_xsp_18K_tmul_units.tsv", units, ucols)

    # ------------------------------------------------------------------ unit-vs-unit identities (oriented copies)
    recs = []
    gseq = {}
    for u in units:
        ctg = u["contig"]
        s = X.faidx(G, f"{ctg}:{u['aln_start']}-{u['aln_end']}")
        if u["strand"] == "-":
            s = X.revcomp(s)
        recs.append((u["unit_id"], s))
    recs.append(("tsol_unit", S["unit"]))
    X.write_fasta(W / "tmul_units_oriented.fa", recs)
    pairs = []
    bl = blast(W / "tmul_units_oriented.fa", W / "tmul_units_oriented.fa")
    best = {}
    for b in bl:
        if b["qseqid"] >= b["sseqid"]:
            continue
        if b["sstart"] > b["send"]:
            continue  # keep same-orientation HSPs only (copies are oriented)
        key = (b["qseqid"], b["sseqid"])
        if key not in best or b["length"] > best[key]["length"]:
            best[key] = b
    grp = {u["unit_id"]: u["unit_id"].split("-")[0] if "-" in u["unit_id"] else "other" for u in units}
    grp["tsol_unit"] = "tsol"
    for (a, b), h in sorted(best.items()):
        pairs.append(dict(unit_a=a, unit_b=b, comparison=("within arm 1" if grp[a] == grp[b] == "A1" else
                                                          "within arm 2" if grp[a] == grp[b] == "A2" else
                                                          "arm 1 vs arm 2" if {grp[a], grp[b]} == {"A1", "A2"} else
                                                          "T. solium vs T. multiceps" if "tsol" in (grp[a], grp[b]) else
                                                          "involving a copy outside the arms"),
                          len_a=h["qlen"], len_b=h["slen"], a_start=h["qstart"], a_end=h["qend"], b_start=h["sstart"],
                          b_end=h["send"], aln_columns=h["length"], matches=h["nident"], mismatches=h["mismatch"],
                          gap_opens=h["gapopen"], identity=round(h["nident"] / h["length"], 5)))
    X.write_tsv(RES / "r2_xsp_18K_tmul_unit_pairs.tsv", pairs,
                ["unit_a", "unit_b", "comparison", "len_a", "len_b", "a_start", "a_end", "b_start", "b_end",
                 "aln_columns", "matches", "mismatches", "gap_opens", "identity"])

    # ------------------------------------------------------------------ arm 1 vs arm 2 (mirror register): differences
    a2s, a2e = 18229660, 18260103
    arm2_seq = X.faidx(G, f"LG5:{a2s}-{a2e}")
    left_seq = X.faidx(G, f"LG5:{WS}-{X.TMUL_GAPS[0][0] - 1}")
    X.write_fasta(W / "arm2.fa", [("arm2_LG5_18229660-18260103", arm2_seq)])
    X.write_fasta(W / "left_of_gap1.fa", [(f"LG5_{WS}-{X.TMUL_GAPS[0][0] - 1}", left_seq)])
    arm_recs = X.parse_paf(X.run(["minimap2", "-x", "asm5", "-c", "--eqx", "-N", "20", "-p", "0.1", "-t", "2",
                                  W / "left_of_gap1.fa", W / "arm2.fa"]))
    for r in arm_recs:
        r["tstart"] += WS - 1; r["tend"] += WS - 1
    arm_summary = [dict(query="arm2 LG5:18229660-18260103", q_start=r["qstart"] + a2s, q_end=r["qend"] + a2s - 1,
                        strand=r["strand"], target="LG5", t_start=r["tstart"] + 1, t_end=r["tend"], matches=r["nmatch"],
                        aln_columns=r["alen"], identity=round(r["identity"], 5), mapq=r["mapq"], NM=r["NM"])
                   for r in arm_recs]
    X.write_tsv(W / "arm2_vs_left_alignments.tsv", arm_summary, list(arm_summary[0].keys()))
    mirror = max(arm_recs, key=lambda r: r["alen"])
    assert mirror["strand"] == "-"
    # J_left: the region left of arm 1 that aligns in direct orientation to the inner part of arm 2
    jl = [r for r in arm_recs if r["strand"] == "+" and r["alen"] > 3000]
    jl = max(jl, key=lambda r: r["alen"]) if jl else None
    # map arm2 query positions -> J_left target bases
    jl_map = {}
    left_seq_full = X.faidx(G, f"LG5:1-{X.TMUL_GAPS[0][0] - 1}")
    if jl:
        for qp, tp, qb, tb in X.aligned_pairs(jl, arm2_seq, left_seq_full):
            if qp is not None and tp is not None:
                jl_map[qp] = (tp, tb)
    # walk mirror alignment; emit one row per difference event
    gfull = left_seq_full
    unit_iv = [(u["unit_id"], u["aln_start"], u["aln_end"], u["strand"], u["refunit_q_start"]) for u in units if u["contig"] == "LG5"]

    def unit_of(pos):
        for uid, s, e, st, _ in unit_iv:
            if s <= pos <= e:
                return uid
        return "non-unit"

    events = []
    cur = None
    last_q = None
    for qp, tp, qb, tb in X.aligned_pairs(mirror, arm2_seq, gfull):
        if qp is not None and tp is not None and qb == tb:
            last_q = qp
        diff = (qb != tb)
        if not diff:
            if cur:
                events.append(cur); cur = None
            continue
        kind = "SNV" if (qp is not None and tp is not None) else ("arm2_insertion" if tp is None else "arm2_deletion")
        if cur and cur["type"] == kind and kind != "SNV":
            cur["arm1_allele"] += tb if tb != "-" else ""
            cur["arm2_allele_arm1orient"] += qb if qb != "-" else ""
            if tp: cur["arm1_end"] = tp
            if qp: cur["arm2_pos_list"].append(qp)
            continue
        if cur:
            events.append(cur)
        cur = dict(type=kind, arm1_start=tp, arm1_end=tp, arm1_allele=tb if tb != "-" else "",
                   arm2_allele_arm1orient=qb if qb != "-" else "", arm2_pos_list=[qp] if qp else [],
                   arm2_anchor=(last_q + a2s - 1) if last_q else None)
        if kind == "arm2_insertion":
            cur["arm1_start"] = cur["arm1_end"] = None
    if cur:
        events.append(cur)
    # fill arm1 coordinate for insertions (base after which the insertion sits) and arm2 genome coords
    last_t = None
    out = []
    for e in events:
        qs = [p + a2s - 1 for p in e["arm2_pos_list"]]
        e["arm2_start"] = min(qs) if qs else None
        e["arm2_end"] = max(qs) if qs else None
        out.append(e)
    # insertion anchor: nearest aligned target base before; recompute by projection of the arm2 position
    for e in out:
        if e["type"] == "arm2_insertion":
            qp = e["arm2_pos_list"][0]
            pr = X.project(mirror, qp)
            e["arm1_start"] = e["arm1_end"] = pr[0] if pr else None
        if e["type"] == "arm2_deletion":
            # arm2 has no bases here: report the last matching arm2 base before the event (arm1 orientation)
            e["arm2_start"] = e["arm2_end"] = e["arm2_anchor"]
        e["arm1_unit"] = unit_of(e["arm1_start"]) if e["arm1_start"] else "NA"
        # J_left base(s) at the arm2 positions
        if e["arm2_pos_list"] and jl_map:
            jb = [jl_map.get(p) for p in e["arm2_pos_list"]]
            e["jleft_pos"] = jb[0][0] if jb[0] else None
            e["jleft_allele"] = "".join(x[1] for x in jb if x) if all(jb) else "NA"
        else:
            e["jleft_pos"] = None; e["jleft_allele"] = "NA"
        e["segment"] = ("arm-1 unit " + e["arm1_unit"]) if e["arm1_unit"].startswith("A") else \
            ("inner non-unit segment (J, spacer side; arm1 18205497-18210544 / arm2 18229660-18234753)"
             if e["arm1_start"] and e["arm1_start"] > 18205496 else "outer non-unit / other")
    sites = []
    for i, e in enumerate(out):
        sites.append(dict(site_id=f"D{i + 1:03d}", type=e["type"], arm1_pos=e["arm1_start"], arm1_end=e["arm1_end"],
                          arm1_allele=e["arm1_allele"] or "-", arm2_pos=e["arm2_start"], arm2_end=e["arm2_end"],
                          arm2_allele_in_arm1_orientation=e["arm2_allele_arm1orient"] or "-",
                          arm2_allele_in_genome_orientation=X.revcomp(e["arm2_allele_arm1orient"]) if e["arm2_allele_arm1orient"] else "-",
                          segment=e["segment"], jleft_pos=e["jleft_pos"], jleft_allele=e["jleft_allele"]))
    X.write_tsv(W / "arm_differences_sites.tsv", sites, list(sites[0].keys()))

    # ------------------------------------------------------------------ T. solium self-comparison
    selfrows = []
    sout = X.run(["blastn", "-task", "blastn", "-word_size", "11", "-query", W / "tsol_contig01408.fa", "-subject",
                  W / "tsol_contig01408.fa", "-evalue", "1e-5", "-dust", "no", "-outfmt", BLAST_FMT])
    sb = []
    for ln in sout.splitlines():
        f = ln.split("\t"); d = dict(zip(BLAST_FMT.split()[1:], f))
        for k in ("length", "qstart", "qend", "sstart", "send", "nident"):
            d[k] = int(d[k])
        sb.append(d)
    for b in sb:
        if b["qstart"] == b["sstart"] and b["qend"] == b["send"]:
            continue  # trivial diagonal
        if b["length"] < 30:
            continue
        selfrows.append(dict(q_start=b["qstart"], q_end=b["qend"], s_start=b["sstart"], s_end=b["send"],
                             orientation="direct" if b["sstart"] < b["send"] else "inverted", aln_columns=b["length"],
                             identity=round(b["nident"] / b["length"], 5), evalue=b["evalue"],
                             q_part="unit" if b["qend"] <= 5363 else ("flank" if b["qstart"] >= 5364 else "unit+flank"),
                             s_part="unit" if max(b["sstart"], b["send"]) <= 5363 else ("flank" if min(b["sstart"], b["send"]) >= 5364 else "unit+flank")))
    X.write_tsv(RES / "r2_xsp_18K_tsol_self_hits.tsv", selfrows, list(selfrows[0].keys()) if selfrows else
                ["q_start", "q_end", "s_start", "s_end", "orientation", "aln_columns", "identity", "evalue", "q_part", "s_part"])

    # ------------------------------------------------------------------ breakpoints projected onto T. multiceps
    features = []
    for u in units:
        if u["contig"] != "LG5":
            continue
        features += [(u["unit_start_extrap"], f"{u['unit_id']} extrapolated unit start (low coord)"),
                     (u["unit_end_extrap"], f"{u['unit_id']} extrapolated unit end (high coord)"),
                     (u["aln_start"], f"{u['unit_id']} aligned start"), (u["aln_end"], f"{u['unit_id']} aligned end")]
    features += [(18229560, "gap run 1 start"), (18229659, "gap run 1 end"), (18260104, "gap run 2 start"),
                 (18260203, "gap run 2 end"), (18180142, "inverted self-hit arm1 start"),
                 (18210544, "inverted self-hit arm1 end (inside spacer)"), (18229660, "inverted self-hit arm2 start (= gap 1 end + 1)"),
                 (18260103, "inverted self-hit arm2 end (= gap 2 start - 1)"),
                 (round((18180142 + 18260103) / 2), "palindrome centre (midpoint of the inverted self-hit)"),
                 (18205496, "arm1 inner end (last unit end) = arm1-spacer junction"),
                 (18234754, "arm2 inner end (first unit start) = spacer-arm2 junction")]
    bps = [4610, 5061, 5062, 5363, 5364, 9204, 9230, 10749]
    brow = []
    contig_recs = [r for r in gen_recs_all if r["qname"] == "tsol_contig01408"]
    for bp in bps:
        for r in contig_recs:
            pr = X.project(r, bp)
            if not pr:
                continue
            tp, exact = pr
            near = sorted(((abs(tp - f), f, lab) for f, lab in features), key=lambda x: x[0])[:2] if r["tname"] == "LG5" else []
            brow.append(dict(tsol_pos=bp, tsol_part="unit" if bp <= 5363 else "flank", tsol_base=S["tsol"][bp - 1],
                             tmul_contig=r["tname"], tmul_pos=tp, exact_column=exact, aln_strand=r["strand"],
                             aln_t_start=r["tstart"] + 1, aln_t_end=r["tend"], aln_q_start=r["qstart"] + 1,
                             aln_q_end=r["qend"], aln_identity=round(r["identity"], 4), aln_mapq=r["mapq"],
                             nearest_feature=f"{near[0][2]} ({near[0][1]}, {tp - near[0][1]:+d} bp)" if near else "NA",
                             second_feature=f"{near[1][2]} ({near[1][1]}, {tp - near[1][1]:+d} bp)" if len(near) > 1 else "NA"))
    X.write_tsv(RES / "r2_xsp_18K_breakpoints_in_tmul.tsv", brow, list(brow[0].keys()))

    # ------------------------------------------------------------------ dot-plot segments
    dots = []

    def dotadd(recs, qname, tname, qoff=0, toff=0, sel=None):
        for r in recs:
            if sel and not sel(r):
                continue
            dots.append(dict(query=qname, target=tname, q_start=r["qstart"] + 1 + qoff, q_end=r["qend"] + qoff,
                             t_start=r["tstart"] + 1 + toff, t_end=r["tend"] + toff, strand=r["strand"],
                             identity=round(r["identity"], 5), aln_len=r["alen"]))
    # 1. T. solium contig vs T. multiceps wide window (genome coordinates)
    d1 = mm(W / "tmul_wide.fa", W / "tsol_contig01408.fa", ["-N", "200", "-p", "0.05", "-P"])
    dotadd(d1, "tsol_contig01408", f"tmul_{WCTG}:{WS}-{WE}", toff=WS - 1)
    # 2. T. multiceps wide window self (off-diagonal only)
    d2 = X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-t", "2", "-DP", "-N", "500", "-p", "0.05",
                            W / "tmul_wide.fa", W / "tmul_wide.fa"]))
    dotadd(d2, f"tmul_{WCTG}:{WS}-{WE}", f"tmul_{WCTG}:{WS}-{WE}", qoff=WS - 1, toff=WS - 1,
           sel=lambda r: not (r["qstart"] == r["tstart"] and r["qend"] == r["tend"]))
    # 3. T. solium contig self
    for s in selfrows:
        dots.append(dict(query="tsol_contig01408", target="tsol_contig01408", q_start=s["q_start"], q_end=s["q_end"],
                         t_start=min(s["s_start"], s["s_end"]), t_end=max(s["s_start"], s["s_end"]),
                         strand="+" if s["orientation"] == "direct" else "-", identity=s["identity"], aln_len=s["aln_columns"]))
    # 4. T. solium contig vs the single-unit locus LG5:15.43-15.47 Mb and tig00000413_pilon
    for nm, regn in (("tmul_LG5:15430001-15470000", "LG5:15430001-15470000"), ("tmul_tig00000413_pilon", "tig00000413_pilon")):
        s = X.faidx(G, regn)
        X.write_fasta(W / f"{nm.replace(':', '_')}.fa", [(nm, s)])
        dd = mm(W / f"{nm.replace(':', '_')}.fa", W / "tsol_contig01408.fa", ["-N", "200", "-p", "0.05", "-P"])
        dotadd(dd, "tsol_contig01408", nm, toff=(15430000 if "LG5" in nm else 0))
    X.write_tsv(RES / "r2_xsp_18K_dotplot_segments.tsv", dots,
                ["query", "target", "q_start", "q_end", "t_start", "t_end", "strand", "identity", "aln_len"])
    plot(dots, units)

    # console summary
    print("region file identical to referee FASTA:", S["region_identical"])
    print("N positions in contig_01408:", S["tsol_N"])
    for u in units:
        print(u["unit_id"], u["contig"], u["aln_start"], u["aln_end"], u["strand"], u["complete"],
              u["identity_to_tmul_refunit"], u.get("identity_to_tsol_unit"), u.get("period_to_left_neighbour"), u["gene_loci"])
    print("mirror arm alignment:", mirror["qstart"], mirror["qend"], mirror["tstart"] + 1, mirror["tend"], mirror["nmatch"],
          mirror["alen"], round(mirror["identity"], 5), "difference events:", len(sites),
          collections.Counter(s["segment"].split(" (")[0] for s in sites))


def plot(dots, units):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    panels = [("tsol_contig01408", f"tmul_{WCTG}:{WS}-{WE}", "T. solium contig_01408 vs T. multiceps LG5:18.09-18.28 Mb"),
              (f"tmul_{WCTG}:{WS}-{WE}", f"tmul_{WCTG}:{WS}-{WE}", "T. multiceps LG5:18.09-18.28 Mb self (off-diagonal)"),
              ("tsol_contig01408", "tmul_LG5:15430001-15470000", "T. solium contig_01408 vs T. multiceps LG5:15.43-15.47 Mb"),
              ("tsol_contig01408", "tsol_contig01408", "T. solium contig_01408 self (off-diagonal)")]
    fig, axs = plt.subplots(2, 2, figsize=(13, 11))
    for ax, (q, t, title) in zip(axs.flat, panels):
        for d in dots:
            if d["query"] != q or d["target"] != t:
                continue
            x = (d["t_start"], d["t_end"]); y = (d["q_start"], d["q_end"]) if d["strand"] == "+" else (d["q_end"], d["q_start"])
            if q.startswith("tmul") and q == t:
                x = (d["t_start"] / 1e6, d["t_end"] / 1e6)
                y = (d["q_start"] / 1e6, d["q_end"] / 1e6) if d["strand"] == "+" else (d["q_end"] / 1e6, d["q_start"] / 1e6)
            elif t.startswith("tmul_LG5"):
                x = (d["t_start"] / 1e6, d["t_end"] / 1e6)
            col = "tab:blue" if d["strand"] == "+" else "tab:red"
            ax.plot(x, y, color=col, lw=1.2 if d["identity"] >= 0.9 else 0.7, alpha=0.9 if d["identity"] >= 0.85 else 0.5)
        if t == f"tmul_{WCTG}:{WS}-{WE}":
            for g1, g2 in X.TMUL_GAPS:
                ax.axvspan(g1 / 1e6, g2 / 1e6, color="k", alpha=0.3)
            for u in units:
                if u["contig"] == "LG5" and WS <= u["aln_start"] <= WE:
                    ax.axvspan(u["aln_start"] / 1e6, u["aln_end"] / 1e6, color="tab:green", alpha=0.08)
        if q == "tsol_contig01408":
            ax.axhline(5363.5, color="grey", lw=0.6, ls="--")
            ax.set_ylabel("T. solium contig_01408 (bp; unit 1-5,363 | flank)")
        else:
            ax.set_ylabel(q)
        ax.set_xlabel(t + (" (Mb)" if "LG5" in t else " (bp)"))
        ax.set_title(title, fontsize=9)
    fig.suptitle("18K unit dot plots (minimap2 asm20 / blastn; blue = same strand, red = inverted; green = unit copies; grey = N gap runs)", fontsize=9)
    fig.tight_layout()
    fig.savefig(RES / "r2_xsp_18K_dotplot.png", dpi=130)


if __name__ == "__main__":
    main()
