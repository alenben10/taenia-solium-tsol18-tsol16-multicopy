#!/usr/bin/env python3
"""R2-06: genomic context of the family_associated_noFnIII genes (no FnIII unit; signal-peptide / tail
exons only).  For each gene: contig, exons, strand; every genome locus (06_call_loci, final class from
locus_membership_r1.tsv) on the same contig within CONTEXT_BP; the nearest final-OAF locus with distance and
orientation; whether the gene could be terminal exon(s) of that locus; spliced reads (WBPS genes only: the
egg/cyst BAMs are aligned to the WBPS assembly).  Rows are added (idempotently) to membership_named_cases.tsv
with case 'R2-06 genomic context'; details in results/antigen_family/noFnIII_genomic_context.tsv.

Verdict rules (stated, applied identically; "OAF locus" = final class OAF_member / OAF_oncA_mixed):
  part of OAF locus <X> (interleaved / alternative or mis-predicted model): the gene span overlaps a
      same-strand OAF locus (its exons lie inside or between that locus' exons);
  probable terminal exon(s) of <X>: a same-strand OAF locus within TERMINAL_MAX_BP that does not overlap, and
      either (i) >= 2 spliced reads join a gene exon to an exon of X (exon boundaries +-10 bp), or (ii) geometry:
      X lacks its N-terminal part (query coverage starts > 10) and the gene lies upstream of X in transcription
      order, or X lacks its C-terminal part (coverage ends > 10 aa before the query end) and the gene lies
      downstream;
  independent gene: no same-strand OAF locus within TERMINAL_MAX_BP, own introns supported by >= 5 spliced reads
      in total, and no spliced read joining it to an FnIII locus exon;
  unresolved: anything else (incl. genes without RNA-seq data and without a compatible neighbour).
Run: nice -n 10 python3 -I workflow/10_antigen_family/29_noFnIII_context.py
"""
import collections, gzip, os, re, subprocess
from pathlib import Path
import pandas as pd
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

ROOT = Path(__file__).resolve().parents[2]
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
RES = RESDIR
SAMTOOLS = _ap.env_tool("samtools", "adhesome-antigen")
BAMS = {"SRR14668032": "egg_rep1", "SRR14668033": "egg_rep2", "SRR28956998": "cyst", "SRR28957002": "cyst",
        "SRR32203151": "cyst"}
GFF = {"tsol_wbps": "data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz",
       "tsol_mex": "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz",
       "tmul": "data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz"}
PROT2ASM = {"tsol_wbps": "tsol_wbps", "tsol_gb": "tsol_mex", "tmul": "tmul"}
CONTEXT_BP = 20000
TERMINAL_MAX_BP = 5000
OAF = ["OAF_member", "OAF_oncA_mixed"]


def sh(c):
    return subprocess.run(c, shell=True, check=True, executable="/bin/bash", capture_output=True, text=True).stdout


def cds_of(tag, gene):
    ex = []
    with gzip.open(ROOT / GFF[tag], "rt") as f:
        for l in f:
            if gene not in l:
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "CDS":
                continue
            if tag == "tsol_mex":
                ok = f"locus_tag={gene}" in x[8]
            else:
                ok = f"transcript:{gene}" in x[8]
            if ok:
                ex.append((x[0], int(x[3]), int(x[4]), x[6]))
    return sorted(set(ex), key=lambda e: e[1])


def junctions(ctg, a, b):
    out = {}
    for run in BAMS:
        bam = ROOT / f"data/antigen_family/rnaseq/{run}.tsol_wbps.bam"
        cnt = collections.Counter()
        for l in sh(f"nice -n 10 {SAMTOOLS} view -F 0x904 {bam} {ctg}:{max(1, a)}-{b}").splitlines():
            x = l.split("\t"); pos = int(x[3])
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", x[5]):
                n = int(n)
                if op == "N":
                    cnt[(pos, pos + n - 1)] += 1
                if op in "MDN=X":
                    pos += n
        out[run] = cnt
    return out


def exon_reads(ctg, exons):
    res = {}
    for run in BAMS:
        bam = ROOT / f"data/antigen_family/rnaseq/{run}.tsol_wbps.bam"
        res[run] = [int(sh(f"{SAMTOOLS} view -c -F 0x904 {bam} {ctg}:{s}-{e}").strip()) for s, e in exons]
    return res


def near(p, exons, tol=10):
    return any(abs(p - s) <= tol or abs(p - e) <= tol for s, e in exons)


def main():
    P = pd.read_csv(RES / "profile_specificity.tsv", sep="\t")
    genes = P[P.family_class == "family_associated_noFnIII"][["protein", "tag", "gene_id", "length"]]
    genes = genes[genes.tag.isin(PROT2ASM)]
    L = pd.read_csv(RES / "locus_membership_r1.tsv", sep="\t")
    A = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t").set_index("locus")
    rows, cases = [], []
    for g in genes.itertuples():
        asm = PROT2ASM[g.tag]
        ex = cds_of(asm, g.gene_id)
        if not ex:
            rows.append(dict(gene_id=g.gene_id, tag=g.tag, assembly=asm, verdict="unresolved", evidence="no CDS in GFF"))
            continue
        ctg, strand = ex[0][0], ex[0][3]
        gs, ge = ex[0][1], ex[-1][2]
        gex = [(s, e) for _, s, e, _ in ex]
        introns = [(gex[i][1] + 1, gex[i + 1][0] - 1) for i in range(len(gex) - 1)]
        loc = L[(L.tag == asm) & (L.contig == ctg) & (L.end >= gs - CONTEXT_BP) & (L.start <= ge + CONTEXT_BP)].copy()
        loc["distance_bp"] = [0 if (e >= gs and s <= ge) else (s - ge if s > ge else gs - e) for s, e in zip(loc.start, loc.end)]
        loc["same_strand"] = loc.strand == strand
        # orientation relative to the gene's transcription direction
        loc["position"] = ["overlapping" if d == 0 else
                           ("downstream" if (s > ge) == (strand == "+") else "upstream") for d, s in zip(loc.distance_bp, loc.start)]
        oaf = loc[loc.family_class.isin(OAF)].sort_values(["distance_bp", "locus"])
        ctx = ";".join(f"{r.locus}({r.family_class},{r.strand},{r.position},{r.distance_bp}bp,{r.unit_order})"
                       for r in loc.sort_values("start").itertuples()) or "none"
        nb = oaf[oaf.same_strand & (oaf.distance_bp <= TERMINAL_MAX_BP)]
        geo, link_reads, own_reads, rna_txt, er_txt = "", 0, 0, "no RNA-seq for this assembly", "NA"
        best = nb.iloc[0] if len(nb) else None
        if best is not None:
            lex = [tuple(map(int, e.split("-"))) for e in str(A.loc[best.locus, "exons"]).split(",")]
            # transcription-ordered exon lists
            order = sorted([("gene", s, e) for s, e in gex] + [("locus", s, e) for s, e in lex], key=lambda t: t[1],
                           reverse=(strand == "-"))
            seq = "-".join(k for k, _, _ in order)
            qf, qt, ql = A.loc[best.locus, ["q_from", "q_to", "best_query_len"]]
            geo = (f"exon order (5'->3'): {seq}; locus query coverage {qf:.0f}-{qt:.0f}/{ql:.0f}"
                   if pd.notna(qf) else f"exon order (5'->3'): {seq}; ORF-only locus")
        if asm == "tsol_wbps":
            lo = min([gs] + ([best.start] if best is not None else [])) - 2000
            hi = max([ge] + ([best.end] if best is not None else [])) + 2000
            J = junctions(ctg, lo, hi)
            lex = [tuple(map(int, e.split("-"))) for e in str(A.loc[best.locus, "exons"]).split(",")] if best is not None else []
            parts = []
            for run, cnt in J.items():
                own = sum(n for (a, b), n in cnt.items() if any(abs(a - i0) <= 3 and abs(b - i1) <= 3 for i0, i1 in introns))
                link = sum(n for (a, b), n in cnt.items() if (near(a - 1, gex) and near(b + 1, lex)) or (near(a - 1, lex) and near(b + 1, gex)))
                other = sum(cnt.values()) - own - link
                own_reads += own; link_reads += link
                top = ",".join(f"{a}-{b}:{n}" for (a, b), n in cnt.most_common(3))
                parts.append(f"{BAMS[run]} {run}: own introns {own}, gene-locus links {link}, other {other} [{top}]")
            rna_txt = " | ".join(parts)
            ER = exon_reads(ctg, gex + lex)
            er_txt = " | ".join(f"{BAMS[r]}: gene exons {v[:len(gex)]} locus exons {v[len(gex):]}" for r, v in ER.items())
        geo_ok = False
        if best is not None and best.distance_bp > 0 and pd.notna(A.loc[best.locus, "q_from"]):
            qf, qt, ql = A.loc[best.locus, ["q_from", "q_to", "best_query_len"]]
            geo_ok = (qf > 10 and best.position == "upstream") or (qt < ql - 10 and best.position == "downstream")
        if best is not None and best.distance_bp == 0:
            verdict = f"part of OAF locus {best.locus} (interleaved / alternative or mis-predicted model)"
        elif best is not None and (link_reads >= 2 or geo_ok):
            verdict = f"probable terminal exon(s) of {best.locus}"
        elif best is None and own_reads >= 5 and link_reads == 0:
            verdict = "independent gene"
        else:
            verdict = "unresolved"
        r = dict(gene_id=g.gene_id, tag=g.tag, assembly=asm, contig=ctg, strand=strand, start=gs, end=ge,
                 cds_exons=",".join(f"{s}-{e}" for s, e in gex), length=g.length,
                 nearest_OAF_locus=oaf.iloc[0].locus if len(oaf) else "none within %d bp" % CONTEXT_BP,
                 nearest_OAF_locus_distance_bp=int(oaf.iloc[0].distance_bp) if len(oaf) else "NA",
                 nearest_OAF_locus_strand_position=(f"{'same' if oaf.iloc[0].same_strand else 'opposite'} strand, {oaf.iloc[0].position}"
                                                    if len(oaf) else "NA"),
                 compatible_neighbour=best.locus if best is not None else "none",
                 geometry=geo or "NA", spliced_reads=rna_txt, exon_read_counts=er_txt,
                 own_intron_reads_total=own_reads if asm == "tsol_wbps" else "NA",
                 gene_locus_link_reads_total=link_reads if asm == "tsol_wbps" else "NA",
                 loci_within_20kb=ctx, verdict=verdict)
        rows.append(r)
        cases.append(dict(case="R2-06 genomic context", gene_id=g.gene_id, tag=g.tag, length=g.length,
                          new_family_class="family_associated_noFnIII",
                          evidence=f"{ctg}:{gs}-{ge}({strand}) exons {r['cds_exons']}; nearest final-OAF locus {r['nearest_OAF_locus']} "
                                   f"({r['nearest_OAF_locus_strand_position']}, {r['nearest_OAF_locus_distance_bp']} bp); {geo}; "
                                   f"RNA: {rna_txt}; exon reads: {er_txt}; VERDICT: {verdict}"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "noFnIII_genomic_context.tsv", sep="\t", index=False, na_rep="NA")
    NC = pd.read_csv(RES / "membership_named_cases.tsv", sep="\t")
    NC = NC[NC.case != "R2-06 genomic context"]
    NC = pd.concat([NC, pd.DataFrame(cases)], ignore_index=True)
    NC.to_csv(RES / "membership_named_cases.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 400)
    print(T[["gene_id", "assembly", "contig", "strand", "cds_exons", "nearest_OAF_locus", "nearest_OAF_locus_distance_bp",
             "nearest_OAF_locus_strand_position", "verdict"]].to_string())
    for r in T.itertuples():
        print(r.gene_id, "|", r.geometry, "|", r.spliced_reads, "|", r.exon_read_counts, "|", r.loci_within_20kb)


if __name__ == "__main__":
    main()
