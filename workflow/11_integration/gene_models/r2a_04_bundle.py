#!/usr/bin/env python3
"""Round 2, evidence layer, step 4: freeze the family-relevant evidence into the tracked bundle
workflow/11_integration/gene_models/inputs_round2/ (read by the grading scripts e10-e14; no BAM, no network there).

Family-relevant query = an EST of data/gene_models_r2/est_family.fa (selected in r2a_02) or a GenBank record with a
primary tsol_wbps alignment within 1 kb of a family feature (unit or final-family locus).
Also frozen: genome sequence of the contigs that carry a joined / fragment model (genome_segments.fa), lengths of all
tsol_wbps contigs (contig_lengths.tsv), library metadata, the lines of files outside
results/integrated/gene_models/ that mention TsM_000120000 / TsM_000334200 (downstream_mentions.tsv), tool versions
and md5 of every file (MANIFEST.tsv).
"""
import datetime
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

D = G.ROOT / "data/gene_models_r2"
OUTB = L.BUNDLE
FAM_FLANK = 1000
# contigs whose sequence the grading layer needs (joined models / fragments with transcript evidence); every contig
# that a supporting junction of the scan touches is added automatically below
SEED_CONTIGS = ["pathogen_TSM_contig_01079", "pathogen_TSM_contig_08084", "pathogen_TSM_contig_02710",
                "pathogen_TSM_contig_01878"]
DOWNSTREAM_GLOBS = ["results/*/SUMMARY.md", "results/host_interface/*.tsv", "results/host_interface/*.md",
                    "results/integrated/*.tsv", "results/integrated/*.md", "workflow/11_integration/synthesis_template.md"]
DOWNSTREAM_IDS = ("TsM_000120000", "TsM_000334200")


def tool_versions():
    out = []
    for env, cmd, name in (("adhesome-quant", "minimap2 --version", "minimap2"),
                           ("adhesome-reads", "blastn -version | head -1", "blastn"),
                           ("adhesome-reads", "samtools --version | head -1", "samtools"),
                           ("adhesome-reads", "python -c 'import pysam;print(pysam.__version__)'", "pysam"),
                           ("adhesome-reads", "python -c 'import Bio;print(Bio.__version__)'", "biopython")):
        try:
            v = G.run_in_env(env, cmd).stdout.strip().splitlines()[0]
        except Exception as e:  # pragma: no cover
            v = f"unavailable ({e.__class__.__name__})"
        out.append(dict(tool=name, env=env, version=v))
    return pd.DataFrame(out)


def main():
    OUTB.mkdir(parents=True, exist_ok=True)
    R = G.read_tsv(D / "regions.tsv")
    feat = L.Features(R)
    B = G.read_tsv(D / "alignment_blocks.tsv")
    est_ids = set(G.read_fasta(D / "est_family.fa"))
    rec = G.read_tsv(D / "records.tsv")
    wb = B[(B.assembly == "tsol_wbps") & (B.tp == "P")]
    fam_rec = sorted({r.query for r in wb.itertuples() if r.query in set(rec.accession)
                      and feat.hit(r.contig, int(r.t1), int(r.t2), FAM_FLANK)})
    rec["family_relevant"] = rec.accession.isin(fam_rec)
    keep = est_ids | set(fam_rec)
    G.write_tsv(R, OUTB / "regions.tsv", sort=["contig", "start", "end", "feature_id"])
    G.write_tsv(rec, OUTB / "genbank_records_all_tsol.tsv", sort=["accession"])
    # GenBank flatfiles of the family-relevant records
    recs = {}
    for p in (D / "genbank/tsol_mrna.gb", G.ROOT / "data/antigen_family/refseqs/published_nuccore.gb"):
        for r in SeqIO.parse(str(p), "genbank"):
            if r.id in fam_rec and r.id not in recs:
                recs[r.id] = r
    SeqIO.write([recs[k] for k in sorted(recs)], str(OUTB / "genbank_family_records.gb"), "genbank")
    q = G.read_fasta(D / "queries.fa")
    G.write_fasta({k: q[k] for k in sorted(keep)}, OUTB / "family_queries.fa")
    (OUTB / "genbank_search.txt").write_text(
        "query\t" + (D / "genbank/esearch_query.txt").read_text().strip() + "\n"
        "n_ids\t" + str(len((D / "genbank/esearch_ids.txt").read_text().split())) + "\n"
        "retrieved_utc_mRNA\t" + (D / "genbank/retrieved_utc.txt").read_text().strip() + "\n"
        "retrieved_utc_module10_published_set\t" +
        (G.ROOT / "data/antigen_family/refseqs/retrieved_utc.txt").read_text().strip() + "\n")
    # EST metadata
    ER = G.read_tsv(G.EST_RECORDS, dtype=str)
    ER = ER[ER.accession.isin(est_ids)][["accession", "length", "definition", "clone_lib", "dev_stage", "tissue_type",
                                         "est_end", "stage_group_est", "est_stage_caveat"]]
    G.write_tsv(ER, OUTB / "est_family_metadata.tsv", sort=["accession"])
    G.write_tsv(G.read_tsv(G.SE / "est_libraries.tsv"), OUTB / "est_libraries.tsv")
    G.write_tsv(G.read_tsv(G.SE / "libraries.tsv"), OUTB / "rnaseq_libraries.tsv")
    # alignments (family-relevant queries only)
    G.write_tsv(B[B["query"].isin(keep)], OUTB / "alignment_blocks.tsv",
                sort=["query", "assembly", "aln_id", "block_index_query"])
    P = G.read_tsv(D / "unaligned_pieces.tsv")
    H = G.read_tsv(D / "piece_hits.tsv")
    P = P[P["query"].isin(keep)]
    G.write_tsv(P, OUTB / "unaligned_pieces.tsv", sort=["query", "assembly", "piece_q1"])
    G.write_tsv(H[H.piece_id.isin(set(P.piece_id))], OUTB / "piece_hits.tsv",
                sort=["piece_id", "assembly", "contig", "t1", "t2", "strand"])
    # RNA-seq
    for f in ("candidate_junctions.tsv", "junction_keys_counted.tsv", "rnaseq_junction_span.tsv",
              "rnaseq_region_counts.tsv", "rnaseq_mate_links.tsv", "softclip_hits.tsv"):
        T = G.read_tsv(D / f)
        if f == "candidate_junctions.tsv":
            T = T[T["query"].isin(keep)]
        G.write_tsv(T, OUTB / f)
    S = G.read_tsv(D / "rnaseq_softclip_groups.tsv")
    G.write_tsv(S[S.n_reads >= 2], OUTB / "rnaseq_softclip_groups.tsv")
    # genome: contig lengths of family contigs + sequences of contigs used by joined models / supported junctions
    g = G.Genome()
    K = G.read_tsv(D / "junction_keys_counted.tsv")
    contigs = set(SEED_CONTIGS) | set(K.contig_a) | set(K.contig_b)
    G.write_fasta({c: g.fetch(c, 1, g.length(c)) for c in sorted(contigs)}, OUTB / "genome_segments.fa")
    G.write_tsv(pd.DataFrame([dict(contig=c, length=g.length(c)) for c in sorted(g.idx)]), OUTB / "contig_lengths.tsv")
    # downstream mentions (list only; the files are owned by other teams)
    rows = []
    for pat in DOWNSTREAM_GLOBS:
        for p in sorted(G.ROOT.glob(pat)):
            try:
                lines = p.read_text(errors="replace").splitlines()
            except Exception:
                continue
            for i, line in enumerate(lines, 1):
                ids = [x for x in DOWNSTREAM_IDS if x in line]
                if not ids:
                    continue
                low = line.lower()
                terms = [t for t, rx in (("signal_peptide", r"signal[ _-]?peptide|\bsp_|secretory_sp|\bsp\b"),
                                         ("GPI", r"gpi"), ("restored", r"restored"), ("secreted", r"secret"),
                                         ("hybrid", r"hybrid|curated5p"))
                         if re.search(rx, low)]
                rows.append(dict(file=G.rel(p), line=i, ids=";".join(ids), terms=";".join(terms) or "none",
                                 text=line[:600]))
    G.write_tsv(pd.DataFrame(rows).drop_duplicates(["file", "line"]), OUTB / "downstream_mentions.tsv", sort=["file", "line"])
    G.write_tsv(tool_versions(), OUTB / "tool_versions.tsv")
    # manifest
    man = []
    for p in sorted(OUTB.iterdir()):
        if p.name == "MANIFEST.tsv":
            continue
        man.append(dict(file=p.name, bytes=p.stat().st_size, md5=G.md5(p)))
    man.append(dict(file="(frozen_utc)", bytes=0,
                    md5=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")))
    G.write_tsv(pd.DataFrame(man), OUTB / "MANIFEST.tsv")
    print(f"bundle: {len(man) - 1} files, {len(keep)} queries ({len(fam_rec)} GenBank records)", file=sys.stderr)


if __name__ == "__main__":
    main()
