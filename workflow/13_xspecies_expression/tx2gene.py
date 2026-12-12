#!/usr/bin/env python3
"""tx2gene from a WBPS19 GFF3 (+ FASTA-header fallback), as in workflow/06_expression/01_prepare_refs.sh,
plus a check that the gene ids of data/proteomes/<tag>.gene_map.tsv are tx2gene gene ids.
Usage: tx2gene.py annotations.gff3.gz mRNA_transcripts.fa.gz gene_map.tsv out_tx2gene.tsv out_check.tsv"""
import csv, gzip, re, sys

gff, fa, gmap, out, chk = sys.argv[1:6]
t2g = {}
for l in gzip.open(gff, "rt"):
    if l.startswith("#"):
        continue
    p = l.rstrip("\n").split("\t")
    if len(p) < 9:
        continue
    a = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
    if a.get("ID", "").startswith("transcript:") and a.get("Parent", "").startswith("gene:"):
        t2g[a["ID"][11:]] = a["Parent"][5:]
fa_ids = {}
for l in gzip.open(fa, "rt"):
    if l.startswith(">"):
        tid = l[1:].split()[0]
        m = re.search(r"gene=(\S+)", l)
        fa_ids[tid] = m.group(1) if m else tid
n_fb = 0
with open(out, "w") as o:
    o.write("transcript_id\tgene_id\n")
    for tid, g in fa_ids.items():
        if tid not in t2g:
            n_fb += 1
        o.write(f"{tid}\t{t2g.get(tid, g)}\n")
dis = sum(1 for t in fa_ids if t in t2g and t2g[t] != fa_ids[t])
genes = {t2g.get(t, g) for t, g in fa_ids.items()}
gm = list(csv.DictReader(open(gmap), delimiter="\t"))
gm_genes = {r["gene_id"] for r in gm}
gm_tx = {r["transcript_id"] for r in gm}
n_gene_ok = len(gm_genes & genes)
n_tx_ok = len(gm_tx & set(fa_ids))
tx_gene_agree = sum(1 for r in gm if r["transcript_id"] in fa_ids and t2g.get(r["transcript_id"], fa_ids[r["transcript_id"]]) == r["gene_id"])
with open(chk, "w") as o:
    o.write("metric\tvalue\n")
    for k, v in [("transcripts_in_fasta", len(fa_ids)), ("genes_in_tx2gene", len(genes)),
                 ("transcripts_gene_from_fasta_header_only", n_fb), ("gff_fasta_gene_disagreements", dis),
                 ("gene_map_genes", len(gm_genes)), ("gene_map_genes_in_tx2gene", n_gene_ok),
                 ("gene_map_transcripts_in_fasta", n_tx_ok), ("gene_map_rows_tx_to_gene_agree", tx_gene_agree),
                 ("gene_map_genes_missing_from_tx2gene", ";".join(sorted(gm_genes - genes)[:50]))]:
        o.write(f"{k}\t{v}\n")
print(f"tx2gene: {len(fa_ids)} transcripts, {len(genes)} genes; {n_fb} from FASTA header only; {dis} GFF/FASTA "
      f"disagreements; gene_map genes in tx2gene {n_gene_ok}/{len(gm_genes)}", file=sys.stderr)
