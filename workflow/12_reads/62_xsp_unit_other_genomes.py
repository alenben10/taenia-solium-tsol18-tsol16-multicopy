#!/usr/bin/env python
"""62_xsp_unit_other_genomes.py - Task 2b (round 2, sub-team B2): the T. solium 18K unit and flank in other genomes.

Probes: T. solium contig_01408 unit (1-5,363) and flank (5,364-18,098) (written by 61_xsp_unit_align.py) and the
T. multiceps reference unit LG5:18,184,033-18,189,398 (arm-1 unit 2).
Genomes (read-only): T. multiceps tmul, T. saginata tsag, T. asiatica tasi, Hydatigera taeniaeformis htae,
E. granulosus egra, E. multilocularis emul (data/antigen_family/genomes/); T. crassiceps tcra, T. pisiformis tpis,
T. hydatigena thyd (data/antigen_family/genomes_r1/); T. solium tsol_wbps (control), tsol_mex, tsol_hua, tsol_pun
(data/antigen_family/genomes_tsol/).
Method: minimap2 2.31 -x asm20 -c --eqx -N 1000 -p 0 (every chain); hits with >= 200 alignment columns kept.
Check: blastn (megablast, evalue 1e-20, dust off) and dc-megablast (evalue 1e-10) of the T. solium unit against a BLAST
database of each genome (written to data/reads_xspecies/unit_align/blastdb/). dc-megablast finds the divergent
(~65-75 %) unit-homologous segments that minimap2 asm20 and megablast miss.
identity = matching columns / alignment columns.
Per hit: contig length, distance to contig ends, N runs within 1 kb, 18K gene loci overlapping (round-1 tables),
spacing to the next same-strand unit hit (projection of T. solium unit position 3,000), adjacency of a flank hit
(flank alignment starting within 6 kb (+ its own flank start offset) after the unit end, in the orientation of the T. solium
contig; the gap in bp is reported: T. multiceps has a ~4.3-kb segment there that T. solium lacks).
Outputs: results/read_based/r2_xsp_18K_unit_hits.tsv, r2_xsp_18K_unit_summary.tsv (one row per genome)
Command: $(conda info --base)/envs/adhesome-reads/bin/python workflow/12_reads/62_xsp_unit_other_genomes.py  (2 threads, ~15 min)
"""
from __future__ import annotations

import csv
import importlib.util
import re
from pathlib import Path

spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))
X = importlib.util.module_from_spec(spec); spec.loader.exec_module(X)

W = X.XDIR / "unit_align"
BDB = W / "blastdb"; BDB.mkdir(parents=True, exist_ok=True)
AF = X.REPO / "data/antigen_family"
GENOMES = [
    ("tsol_wbps", "Taenia solium (WBPS19, control)", AF / "genomes_tsol/tsol_wbps.fa"),
    ("tsol_mex", "Taenia solium (Mexico)", AF / "genomes_tsol/tsol_mex.fa"),
    ("tsol_hua", "Taenia solium (Huang)", AF / "genomes_tsol/tsol_hua.fa"),
    ("tsol_pun", "Taenia solium (Puno)", AF / "genomes_tsol/tsol_pun.fa"),
    ("tmul", "Taenia multiceps", AF / "genomes/tmul.fa"),
    ("tsag", "Taenia saginata", AF / "genomes/tsag.fa"),
    ("tasi", "Taenia asiatica", AF / "genomes/tasi.fa"),
    ("tcra", "Taenia crassiceps", AF / "genomes_r1/tcra/tcra.fa"),
    ("tpis", "Taenia pisiformis", AF / "genomes_r1/tpis/tpis.fa"),
    ("thyd", "Taenia hydatigena", AF / "genomes_r1/thyd/thyd.fa"),
    ("htae", "Hydatigera taeniaeformis", AF / "genomes/htae.fa"),
    ("egra", "Echinococcus granulosus", AF / "genomes/egra.fa"),
    ("emul", "Echinococcus multilocularis", AF / "genomes/emul.fa"),
]
PROBES = [("tsol_unit", W / "tsol_unit.fa", 5363), ("tsol_flank", W / "tsol_flank.fa", 12735),
          ("tmul_refunit", W / "tmul_refunit.fa", 5366)]
MINCOLS = 200
import os
THREADS = os.environ.get("XSP_THREADS", "2")  # set XSP_THREADS=1 when another 2-thread job runs


def load_loci():
    loci = []
    for r in csv.DictReader(open(X.REPO / "results/antigen_family/type18_type16_copies_detail.tsv"), delimiter="\t"):
        if r["type"] == "18K":
            loci.append((r["assembly_tag"], r["contig"], int(r["start"]), int(r["end"]), r["locus"] + "(18K," + r["strand"] + ")"))
    for r in csv.DictReader(open(X.REPO / "results/antigen_family/extra_species_family_calls.tsv"), delimiter="\t"):
        if r["level"] == "genome" and r["tag"] in ("tcra", "tpis", "thyd") and r["start"] not in ("NA", ""):
            loci.append((r["tag"], r["contig"], int(float(r["start"])), int(float(r["end"])),
                         f"{r['locus']}({r['family_class']},{r['strand']},best={r['best_query']})"))
    return loci


def nruns(fa_seqcache, ctg, s, e, seqs):
    seq = seqs[ctg]
    lo, hi = max(0, s - 1001), min(len(seq), e + 1000)
    return [(m.start() + lo + 1, m.end() + lo) for m in re.finditer(r"N+", seq[lo:hi])]


def inv_pairs(hs):
    """pairs of hits on one contig, opposite strands, start-to-start <= 20 kb, each >= 500 columns"""
    hs = sorted([h for h in hs if h["aln_columns"] >= 500], key=lambda h: (h["contig"], h["t_start"]))
    out = []
    for i, a in enumerate(hs):
        for b in hs[i + 1:]:
            if b["contig"] != a["contig"] or b["t_start"] - a["t_start"] > 20000:
                break
            if a["strand"] != b["strand"]:
                out.append(f"{a['contig']}:{a['t_start']}({a['strand']})~{b['t_start']}({b['strand']})")
    return ";".join(out) or "none"


def main():
    loci = load_loci()
    hits, summary = [], []
    for tag, species, fa in GENOMES:
        seqs = X.read_fasta(fa)
        seqs = {k: v.upper() for k, v in seqs.items()}
        clen = {k: len(v) for k, v in seqs.items()}
        rows = []
        for pname, pfa, plen in PROBES:
            recs = X.parse_paf(X.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-N", "1000", "-p", "0", "-t", THREADS, fa, pfa]))
            for r in recs:
                if r["alen"] < MINCOLS:
                    continue
                a = X.project(r, 3000) if pname != "tsol_flank" else None
                nr = nruns(None, r["tname"], r["tstart"] + 1, r["tend"], seqs)
                ov = [l[4] for l in loci if l[0] == tag and l[1] == r["tname"] and min(l[3], r["tend"]) >= max(l[2], r["tstart"] + 1)]
                rows.append(dict(genome=tag, species=species, probe=pname, method="minimap2 asm20 -N 1000 -p 0",
                                 contig=r["tname"], contig_length=clen[r["tname"]], t_start=r["tstart"] + 1, t_end=r["tend"],
                                 strand=r["strand"], q_start=r["qstart"] + 1, q_end=r["qend"],
                                 probe_coverage=round((r["qend"] - r["qstart"]) / plen, 4), aln_columns=r["alen"],
                                 matches=r["nmatch"], identity=round(r["identity"], 5), mapq=r["mapq"], tp=r.get("tp"),
                                 unit_class=("unit-length (>= 90 % of probe)" if (r["qend"] - r["qstart"]) >= 0.9 * plen else "partial")
                                 if pname != "tsol_flank" else "flank segment",
                                 dist_to_contig_start=r["tstart"], dist_to_contig_end=clen[r["tname"]] - r["tend"],
                                 n_runs_within_1kb=";".join(f"{a_}-{b_}" for a_, b_ in nr) or "none",
                                 anchor_pos3000=a[0] if a else None, gene_loci_overlapping=";".join(ov) or "none"))
        # spacing between consecutive same-strand unit hits (tsol_unit probe) on one contig
        uh = sorted([h for h in rows if h["probe"] == "tsol_unit"], key=lambda h: (h["contig"], h["t_start"]))
        for a, b in zip(uh, uh[1:]):
            if a["contig"] == b["contig"] and a["strand"] == b["strand"] and a["anchor_pos3000"] and b["anchor_pos3000"]:
                b["spacing_to_previous_same_strand_unit"] = b["anchor_pos3000"] - a["anchor_pos3000"]
            elif a["contig"] == b["contig"]:
                b["spacing_to_previous_same_strand_unit"] = f"previous hit on {a['strand']} strand, start-to-start {b['t_start'] - a['t_start']}"
        # flank adjacency: unit end (tsol 5363) -> flank start (tsol 5364) in contig orientation
        fh = [h for h in rows if h["probe"] == "tsol_flank"]
        for u in uh:
            adj = []
            for f in fh:
                if f["contig"] != u["contig"] or f["strand"] != u["strand"]:
                    continue
                if u["strand"] == "+" and u["q_end"] >= 5000 and 0 <= f["t_start"] - u["t_end"] <= 6000 + f["q_start"]:
                    adj.append(f"{f['t_start']}-{f['t_end']}(flank {f['q_start']}-{f['q_end']},{f['identity']},gap {f['t_start'] - u['t_end'] - 1} bp)")
                if u["strand"] == "-" and u["q_end"] >= 5000 and 0 <= u["t_start"] - f["t_end"] <= 6000 + f["q_start"]:
                    adj.append(f"{f['t_start']}-{f['t_end']}(flank {f['q_start']}-{f['q_end']},{f['identity']},gap {u['t_start'] - f['t_end'] - 1} bp)")
            u["flank_adjacent"] = ";".join(adj) or "no"
        # blastn check of the unit probe
        db = BDB / tag
        if not Path(str(db) + ".nsq").exists() and not Path(str(db) + ".00.nsq").exists():
            X.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db, "-parse_seqids"])
        bl_tasks = [("megablast", "1e-20"), ("dc-megablast", "1e-10")]
        for task, ev in bl_tasks:
            out = X.run(["blastn", "-task", task, "-query", W / "tsol_unit.fa", "-db", db, "-evalue", ev, "-dust", "no",
                         "-num_threads", THREADS, "-max_target_seqs", "500",
                         "-outfmt", "6 sseqid pident length nident qstart qend sstart send evalue bitscore slen"])
            for ln in out.splitlines():
                f = ln.split("\t")
                s1, s2 = sorted((int(f[6]), int(f[7])))
                if int(f[2]) < MINCOLS:
                    continue
                rows.append(dict(genome=tag, species=species, probe="tsol_unit", method=f"blastn {task} evalue {ev}",
                                 contig=f[0], contig_length=int(f[10]), t_start=s1, t_end=s2,
                                 strand="+" if int(f[6]) < int(f[7]) else "-", q_start=int(f[4]), q_end=int(f[5]),
                                 probe_coverage=round((int(f[5]) - int(f[4]) + 1) / 5363, 4), aln_columns=int(f[2]),
                                 matches=int(f[3]), identity=round(int(f[3]) / int(f[2]), 5), mapq=None, tp=None,
                                 unit_class="unit-length (>= 90 % of probe)" if (int(f[5]) - int(f[4]) + 1) >= 0.9 * 5363 else "partial",
                                 dist_to_contig_start=s1 - 1, dist_to_contig_end=int(f[10]) - s2, n_runs_within_1kb="NA",
                                 gene_loci_overlapping="NA"))
        hits += rows
        # summary
        mm_unit = [h for h in rows if h["probe"] == "tsol_unit" and h["method"].startswith("minimap2")]
        mm_flank = [h for h in rows if h["probe"] == "tsol_flank" and h["method"].startswith("minimap2")]
        bl_unit = [h for h in rows if h["probe"] == "tsol_unit" and h["method"].startswith("blastn megablast")]
        dc_unit = [h for h in rows if h["probe"] == "tsol_unit" and "dc-megablast" in h["method"]]
        full = [h for h in mm_unit if h["unit_class"].startswith("unit-length")]
        sp = [h.get("spacing_to_previous_same_strand_unit") for h in mm_unit if isinstance(h.get("spacing_to_previous_same_strand_unit"), int)]
        edge = [h for h in mm_unit if min(h["dist_to_contig_start"], h["dist_to_contig_end"]) < 1000]
        neargap = [h for h in mm_unit if h["n_runs_within_1kb"] != "none"]
        summary.append(dict(
            genome=tag, species=species, genome_file=str(fa.relative_to(X.REPO)), n_contigs=len(clen),
            unit_hits_minimap2=len(mm_unit), unit_length_hits=len(full), partial_unit_hits=len(mm_unit) - len(full),
            unit_identity_range=(f"{min(h['identity'] for h in mm_unit):.4f}-{max(h['identity'] for h in mm_unit):.4f}" if mm_unit else "NA"),
            unit_aligned_columns_range=(f"{min(h['aln_columns'] for h in mm_unit)}-{max(h['aln_columns'] for h in mm_unit)}" if mm_unit else "NA"),
            unit_strands="".join(h["strand"] for h in sorted(mm_unit, key=lambda h: (h["contig"], h["t_start"]))) or "NA",
            contigs_with_unit_hits=len({h["contig"] for h in mm_unit}),
            same_strand_spacings=";".join(map(str, sp)) or "NA",
            unit_hits_within_1kb_of_contig_end=len(edge), unit_hits_with_N_run_within_1kb=len(neargap),
            unit_hits_with_adjacent_flank=sum(1 for h in mm_unit if h.get("flank_adjacent", "no") != "no"),
            flank_hits_minimap2=len(mm_flank), flank_aligned_columns_total=sum(h["aln_columns"] for h in mm_flank),
            flank_best_identity=(max(h["identity"] for h in mm_flank) if mm_flank else "NA"),
            unit_hits_blastn_megablast=len(bl_unit),
            unit_blastn_identity_range=(f"{min(h['identity'] for h in bl_unit):.4f}-{max(h['identity'] for h in bl_unit):.4f}" if bl_unit else "NA"),
            unit_hits_blastn_dcmegablast=len(dc_unit),
            dcmegablast_contigs=len({h["contig"] for h in dc_unit}),
            dcmegablast_identity_range=(f"{min(h['identity'] for h in dc_unit):.4f}-{max(h['identity'] for h in dc_unit):.4f}" if dc_unit else "NA"),
            dcmegablast_columns_range=(f"{min(h['aln_columns'] for h in dc_unit)}-{max(h['aln_columns'] for h in dc_unit)}" if dc_unit else "NA"),
            dcmegablast_unit_positions_covered=(f"{min(h['q_start'] for h in dc_unit)}-{max(h['q_end'] for h in dc_unit)}" if dc_unit else "NA"),
            dcmegablast_inverted_pairs_within_20kb=inv_pairs(dc_unit),
            dcmegablast_best_hits=";".join(f"{h['contig']}:{h['t_start']}-{h['t_end']}({h['strand']},q{h['q_start']}-{h['q_end']},{h['identity']:.3f})"
                                           for h in sorted(dc_unit, key=lambda h: -h["aln_columns"])[:6]) or "none",
            gene_loci_18K_in_round1=";".join(sorted({l[4] for l in loci if l[0] == tag and "18K" in l[4]})) or "none listed"))
        print(tag, summary[-1]["unit_hits_minimap2"], summary[-1]["unit_length_hits"], summary[-1]["unit_identity_range"],
              summary[-1]["unit_strands"], summary[-1]["same_strand_spacings"], summary[-1]["flank_hits_minimap2"],
              summary[-1]["unit_hits_blastn_megablast"], summary[-1].get("unit_hits_blastn_dcmegablast"), flush=True)
    cols = ["genome", "species", "probe", "method", "contig", "contig_length", "t_start", "t_end", "strand", "q_start", "q_end",
            "probe_coverage", "aln_columns", "matches", "identity", "mapq", "tp", "unit_class", "dist_to_contig_start",
            "dist_to_contig_end", "n_runs_within_1kb", "anchor_pos3000", "spacing_to_previous_same_strand_unit",
            "flank_adjacent", "gene_loci_overlapping"]
    X.write_tsv(X.RES / "r2_xsp_18K_unit_hits.tsv", hits, cols)
    X.write_tsv(X.RES / "r2_xsp_18K_unit_summary.tsv", summary, list(summary[0].keys()))


if __name__ == "__main__":
    main()
