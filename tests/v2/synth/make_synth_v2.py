#!/usr/bin/env python3
"""Synthetic truth set for validating workflow/03_search and workflow/04_loci.

Extends the audit generator (scratchpad agentA/make_synth.py; its gene models are kept, same
seed logic) with the cases the locus stage must handle:

  * multi-exon genes (+/- strand), short exons, a long contig (>196,605 nt), a transcript-like contig
  * tandem domains inside one ORF; in-frame stop pseudogene; NEW frameshift pseudogene
  * NEW tandem paralogues: 3 multi-exon FnIII-like gene copies a few kb apart (oncosphere-antigen-like)
  * NEW overlapping genes on opposite strands (a minus-strand gene nested in a plus-strand intron)
  * NEW a gene split across two contigs (partial at contig edges)
  * NEW multi-family multidomain genes: FN3+CADHERIN (library has a fused FN3+CAD protein) and
        LECTIN+INTEGRIN (no fused protein in the library -> known-hard case)
  * NEW low-complexity decoy (S/T/P-rich ORF vs mucin-like library entries; no true homologue)
  * NEW one gene with 4 exon-encoded repeats of one domain (single-domain + same-architecture library
        proteins): must stay ONE locus; tandem copies above have a fused two-copy library protein
  * NEW self-only gene (homologue only among T. solium "self/controls" proteins)
  * NEW mitochondrial contig (gene encoded with the flatworm mito code, table 9)
  * a redundant family (601 homologues) and NEW a big family with --bigfam-size homologues
    (default 3000, i.e. more true homologues than the pass-1 --max-seqs cap)

Outputs in OUTDIR:
  db.faa                     library (UniProt-style headers; MMseqs target id = accession)
  self.faa                   'self/controls' proteins (OS=Taenia solium)
  library_metadata.tsv.gz    accession, primary_family, families, taxon_group, organism, description, is_self, length
  genome.fna                 contigs
  truth.json                 gene models (1-based inclusive genomic exon coordinates + protein coords)
  truth_models.gff3          gene models given to annotate_loci (some deliberately missing/partial)
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
AAF = [8.25, 1.37, 5.45, 6.75, 3.86, 7.07, 2.27, 5.96, 5.84, 9.66, 2.42, 4.06, 4.70, 3.93, 5.53, 6.56, 5.34, 6.87, 1.08, 2.92]
CODONS = {
    "A": ["GCT", "GCC", "GCA", "GCG"], "C": ["TGT", "TGC"], "D": ["GAT", "GAC"], "E": ["GAA", "GAG"],
    "F": ["TTT", "TTC"], "G": ["GGT", "GGC", "GGA", "GGG"], "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"],
    "K": ["AAA", "AAG"], "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"], "M": ["ATG"], "N": ["AAT", "AAC"],
    "P": ["CCT", "CCC", "CCA", "CCG"], "Q": ["CAA", "CAG"], "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], "T": ["ACT", "ACC", "ACA", "ACG"], "V": ["GTT", "GTC", "GTA", "GTG"],
    "W": ["TGG"], "Y": ["TAT", "TAC"], "*": ["TAA", "TAG", "TGA"],
}
# flatworm mitochondrial code (NCBI table 9) differences: TGA=W, AGA/AGG=S, AAA=N, (ATA=M in some; not in 9)
CODONS_MITO9 = dict(CODONS)
CODONS_MITO9.update({"W": ["TGA", "TGG"], "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC", "AGA", "AGG"],
                     "N": ["AAT", "AAC", "AAA"], "K": ["AAG"], "R": ["CGT", "CGC", "CGA", "CGG"], "*": ["TAA", "TAG"]})
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


class Gen:
    def __init__(self, seed=42):
        self.r = random.Random(seed)

    def prot(self, n):
        return "".join(self.r.choices(AA, weights=AAF, k=n))

    def mutate(self, p, ident):
        return "".join(c if self.r.random() < ident else self.r.choices(AA, weights=AAF)[0] for c in p)

    def bt(self, p, table=CODONS):
        return "".join(self.r.choice(table[c]) for c in p)

    def dna(self, n, gc=0.425):
        at, g = (1 - gc) / 2, gc / 2
        return "".join(self.r.choices("ATGC", weights=[at, at, g, g], k=n))

    def intron(self, n):
        blk = "TAAATAAATAAA"  # a stop codon in all three frames
        return "GT" + blk + self.dna(max(0, n - 28)) + blk + "AG"

    def collagen(self, n):
        out = []
        for _ in range(n // 3):
            x = "P" if self.r.random() < 0.45 else self.r.choice("AEKLRQDS")
            y = "P" if self.r.random() < 0.45 else self.r.choice("AEKLRQDS")
            out.append("G" + x + y)
        return "".join(out)

    def stp(self, n):
        return "".join(self.r.choices("STPSTPSTPAGEQ", k=n))


def build_gene(g: Gen, prot: str, cuts: list[int], introns: list[int]):
    """Return (coding-orientation nt, exon list [(nt_off0, nt_end0, aa_start1, aa_end1)])."""
    nt, exons = "", []
    for k in range(len(cuts) - 1):
        seg = prot[cuts[k]:cuts[k + 1]]
        s = len(nt)
        nt += g.bt(seg)
        exons.append((s, len(nt), cuts[k] + 1, cuts[k + 1]))
        if k < len(cuts) - 2:
            nt += g.intron(introns[k])
    return nt, exons


class Contig:
    def __init__(self, name, seq, desc=""):
        self.name, self.seq, self.desc = name, seq, desc

    def place(self, pos0, gene_nt, strand):
        s = gene_nt if strand == "+" else rc(gene_nt)
        assert pos0 + len(s) <= len(self.seq), (self.name, pos0, len(s))
        self.seq = self.seq[:pos0] + s + self.seq[pos0 + len(s):]


def genomic_exons(pos0, L, exons, strand):
    out = []
    for a, b, ta, tb in exons:
        if strand == "+":
            out.append([pos0 + a + 1, pos0 + b, ta, tb])
        else:
            out.append([pos0 + (L - b) + 1, pos0 + (L - a), ta, tb])
    return sorted(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("--bigfam-size", type=int, default=3000, help="homologues of the big-family locus (> pass-1 cap)")
    ap.add_argument("--n-decoys", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    g = Gen(a.seed)

    lib: dict[str, tuple[str, dict]] = {}   # acc -> (seq, meta)
    selfp: dict[str, tuple[str, dict]] = {}

    def add(acc, seq, fam, desc, org="Synthetica alpha", taxon="Metazoa_other", families=None, is_self=0, where=lib):
        assert acc not in lib and acc not in selfp, acc
        where[acc] = (seq, dict(primary_family=fam, families=families or fam, taxon_group=taxon, organism=org,
                                description=desc, is_self=is_self))

    truth = []
    gff_genes = []  # (truth_id, annotate_mode) where mode in full|partial|none

    def T(gid, contig, strand, exons, family, targets, cls="gene", flags=(), annot="full", **kw):
        d = dict(id=gid, contig=contig, strand=strand, exons=exons, span=[exons[0][0], exons[-1][1]],
                 family=family, targets=list(targets), cls=cls, flags=list(flags), annot=annot)
        d.update(kw)
        truth.append(d)

    # ---------------- base proteins (as in audit generator) ----------------
    fams10 = ["FN3", "FN3", "FN3", "FN3", "FN3", "IG", "IG", "LECTIN", "LECTIN", "FN3"]
    B = {}
    for i in range(1, 11):
        B[i] = g.prot(g.r.randint(220, 420))
        add(f"T{i:04d}", B[i], fams10[i - 1], f"Synthetic {fams10[i-1]} domain protein {i}")
    R0 = g.prot(300)
    add("R0000", R0, "CADHERIN", "Cadherin redundant root")
    for j in range(1, 601):
        add(f"R{j:04d}", g.mutate(R0, g.r.uniform(0.60, 0.97)), "CADHERIN", f"Cadherin redundant variant {j}",
            org=f"Synthetica sp{j % 7}", taxon=["Vertebrata", "Arthropoda", "Nematoda", "Platyhelminthes"][j % 4])
    C0 = g.collagen(330)
    add("C0000", g.prot(40) + C0 + g.prot(40), "COLLAGEN", "Collagen alpha-1 chain")
    for j in range(1, 21):
        add(f"C{j:04d}", g.prot(40) + g.mutate(C0, 0.6) + g.prot(40), "COLLAGEN", f"Collagen alpha chain variant {j}")
    for j in range(a.n_decoys):
        add(f"D{j:05d}", g.prot(g.r.randint(100, 900)), "OTHER", f"Uncharacterized protein {j}", taxon="Fungi")

    contigs: dict[str, Contig] = {}

    # ---------------- contig1 (audit genes A-E + frameshift) ----------------
    c1 = Contig("contig1", g.dna(100_000), "synthetic test contig one")
    nt, ex = build_gene(g, B[1], [0, 90, 170, len(B[1])], [600, 600])
    c1.place(10_000, nt, "+")
    T("geneA_plus_3exons", "contig1", "+", genomic_exons(10_000, len(nt), ex, "+"), "FN3", ["T0001"])
    nt = g.bt(B[2])
    c1.place(40_000, nt, "-")
    T("geneB_minus", "contig1", "-", genomic_exons(40_000, len(nt), [(0, len(nt), 1, len(B[2]))], "-"), "FN3", ["T0002"])
    d = B[3][:120]
    pC = d + g.prot(20) + g.mutate(d, 0.9)
    nt = g.bt(pC)
    c1.place(60_000, nt, "+")
    T("geneC_tandem_domains_one_ORF", "contig1", "+", [[60_001, 60_000 + len(nt), 1, 120]], "FN3", ["T0003"])
    nt = g.bt(B[4][:120]) + "TAA" + g.bt(B[4][121:])
    c1.place(75_000, nt, "+")
    T("geneD_pseudogene_inframe_stop", "contig1", "+", [[75_001, 75_000 + len(nt), 1, len(B[4])]], "FN3", ["T0004"],
      flags=["frame_shift_or_stop"], annot="none")
    nt, ex = build_gene(g, B[5], [0, 120, 142, 182, len(B[5])], [300, 300, 300])
    c1.place(85_000, nt, "+")
    T("geneE_short_exons", "contig1", "+", genomic_exons(85_000, len(nt), ex, "+"), "FN3", ["T0005"], annot="partial")
    # frameshift pseudogene: 1-nt deletion after codon 150
    P11 = g.prot(330)
    add("T0011", P11, "IG", "Synthetic IG protein 11")
    full = g.bt(g.mutate(P11, 0.9))
    nt = full[:450] + full[451:]
    c1.place(25_000, nt, "+")
    T("geneFS_frameshift", "contig1", "+", [[25_001, 25_000 + len(nt), 1, 330]], "IG", ["T0011"],
      flags=["frame_shift_or_stop"], annot="none")
    contigs["contig1"] = c1

    # ---------------- contig2 long ----------------
    c2 = Contig("contig2", g.dna(300_000), "long 300kb")
    for gid, bi, pos, strand in [("geneF_plus_far", 6, 250_000, "+"), ("geneG_minus_far", 7, 280_000, "-"),
                                 ("geneH_plus_near_start", 8, 5_000, "+")]:
        nt = g.bt(B[bi])
        c2.place(pos, nt, strand)
        T(gid, "contig2", strand, [[pos + 1, pos + len(nt), 1, len(B[bi])]], fams10[bi - 1], [f"T{bi:04d}"])
    contigs["contig2"] = c2

    # ---------------- contig3 transcript-like ----------------
    nt = g.bt(B[9])
    contigs["contig3"] = Contig("contig3", g.dna(60) + nt + "TAA" + g.dna(80), "transcript-like")
    T("transcript_T0009", "contig3", "+", [[61, 60 + len(nt), 1, len(B[9])]], "LECTIN", ["T0009"], annot="none")

    # ---------------- contig4 redundant family; contig5 collagen ----------------
    nt = g.bt(g.mutate(R0, 0.85))
    contigs["contig4"] = Contig("contig4", g.dna(3000) + nt + g.dna(3000), "redundant family")
    T("redundant_family_R0", "contig4", "+", [[3001, 3000 + len(nt), 1, 300]], "CADHERIN", ["R*"], n_db_homologs=601)
    nt = g.bt(g.mutate(C0, 0.8))
    contigs["contig5"] = Contig("contig5", g.dna(2000) + nt + g.dna(2000), "collagen")
    T("collagen_like", "contig5", "+", [[2001, 2000 + len(nt), 41, 370]], "COLLAGEN", ["C*"], flags=["low_complexity"])

    # ---------------- contig6: three single-exon tandem copies (audit) ----------------
    c6 = Contig("contig6", g.dna(20_000), "tandem copies")
    for k, p in enumerate([5000, 9000, 13000]):
        nt = g.bt(g.mutate(B[10], 0.9))
        c6.place(p, nt, "+")
        T(f"tandem_copy{k+1}_T0010", "contig6", "+", [[p + 1, p + len(nt), 1, len(B[10])]], "FN3", ["T0010"])
    contigs["contig6"] = c6

    # ---------------- contig7: multi-exon tandem paralogues (oncosphere-antigen-like FN3) ----------------
    O0 = g.prot(260)
    add("O0000", O0, "FN3", "Oncosphere antigen-like FnIII protein (Taenia saginata)", org="Taenia saginata", taxon="Cestoda")
    add("O0001", g.mutate(O0, 0.75), "FN3", "Oncosphere protein-like (Echinococcus)", org="Echinococcus granulosus", taxon="Cestoda")
    add("O0002", g.mutate(O0, 0.6), "FN3", "FnIII protein (Schistosoma)", org="Schistosoma mansoni", taxon="Trematoda")
    add("O0003", g.mutate(O0, 0.45), "FN3", "FnIII domain-containing protein", org="Homo sapiens", taxon="Vertebrata")
    add("O0004", g.mutate(O0, 0.8), "FN3", "Activated oncosphere antigen (T. solium)", org="Taenia solium",
        taxon="Cestoda", is_self=1)
    # a fused two-copy protein from a distant species: its alignment can bridge two tandem copies
    add("O0005", g.mutate(O0, 0.6) + g.prot(10) + g.mutate(O0, 0.6), "FN3", "Fused two-copy FnIII protein",
        org="Hymenolepis microstoma", taxon="Cestoda")
    c7 = Contig("contig7", g.dna(26_000), "tandem paralogues FN3")
    pos = 2000
    for k in range(3):
        pk = g.mutate(O0, [0.85, 0.8, 0.75][k])
        nt, ex = build_gene(g, pk, [0, 70, 160, 260], [g.r.randint(300, 900), g.r.randint(300, 900)])
        c7.place(pos, nt, "+")
        T(f"paralog{k+1}_FN3", "contig7", "+", genomic_exons(pos, len(nt), ex, "+"), "FN3", ["O*"], tandem_group="contig7")
        pos += len(nt) + g.r.randint(2000, 4000)
    contigs["contig7"] = c7

    # ---------------- contig8: opposite-strand nested genes ----------------
    P13, P14 = g.prot(300), g.prot(250)
    add("T0013", P13, "LECTIN", "C-type lectin 13")
    add("T0014", P14, "INTEGRIN", "Integrin beta-like 14")
    c8 = Contig("contig8", g.dna(16_000), "opposite strand overlap")
    ntP, exP = build_gene(g, g.mutate(P13, 0.85), [0, 150, 300], [3600])
    c8.place(4000, ntP, "+")
    gP = genomic_exons(4000, len(ntP), exP, "+")
    T("geneP_plus_host", "contig8", "+", gP, "LECTIN", ["T0013"])
    ntQ = g.bt(g.mutate(P14, 0.85))
    qpos = gP[0][1] + 1200  # inside P's intron
    assert qpos + len(ntQ) < gP[1][0] - 200
    c8.place(qpos, ntQ, "-")
    T("geneQ_minus_nested", "contig8", "-", [[qpos + 1, qpos + len(ntQ), 1, 250]], "INTEGRIN", ["T0014"])
    contigs["contig8"] = c8

    # ---------------- contig9/10: gene split across two contigs ----------------
    P15 = g.prot(400)
    add("T0015", P15, "LECTIN", "Galectin-like 15")
    ntS, exS = build_gene(g, g.mutate(P15, 0.85), [0, 100, 200, 300, 400], [500, 800, 500])
    # contig9 ends inside intron 2 (after exon 2); contig10 starts inside intron 2
    cut = exS[1][1] + 300
    head, tail = ntS[:cut], ntS[cut:]
    c9 = Contig("contig9", g.dna(8000) + head, "split gene left part")
    c10 = Contig("contig10", tail + g.dna(8000), "split gene right part")
    e9 = [[8000 + a + 1, 8000 + b, ta, tb] for a, b, ta, tb in exS[:2]]
    e10 = [[a - cut + 1, b - cut, ta, tb] for a, b, ta, tb in exS[2:]]
    T("geneS_split_left", "contig9", "+", e9, "LECTIN", ["T0015"], flags=["partial_at_contig_edge"], split_group="geneS")
    T("geneS_split_right", "contig10", "+", e10, "LECTIN", ["T0015"], flags=["partial_at_contig_edge"], split_group="geneS")
    contigs["contig9"], contigs["contig10"] = c9, c10

    # ---------------- contig11: multidomain genes ----------------
    A, Bd = g.prot(200), g.prot(220)
    add("M0001", A + g.prot(30), "FN3", "FnIII-only protein M1")
    for j in range(2, 5):
        add(f"M{j:04d}", g.mutate(A, 0.7) + g.prot(30), "FN3", f"FnIII-only protein M{j}")
    add("M0005", g.prot(20) + Bd, "CADHERIN", "Cadherin-only protein M5")
    for j in range(6, 9):
        add(f"M{j:04d}", g.prot(20) + g.mutate(Bd, 0.7), "CADHERIN", f"Cadherin-only protein M{j}")
    add("M0009", g.mutate(A, 0.6) + g.prot(15) + g.mutate(Bd, 0.6), "FN3", "Fused FnIII-cadherin protein M9",
        families="FN3;CADHERIN")
    Cd, Dd = g.prot(200), g.prot(200)
    add("M0010", Cd, "LECTIN", "Lectin-only protein M10")
    add("M0011", g.mutate(Cd, 0.7), "LECTIN", "Lectin-only protein M11")
    add("M0012", Dd, "INTEGRIN", "Integrin-only protein M12")
    add("M0013", g.mutate(Dd, 0.7), "INTEGRIN", "Integrin-only protein M13")
    c11 = Contig("contig11", g.dna(30_000), "multidomain genes")
    pm = g.mutate(A, 0.85) + g.prot(15) + g.mutate(Bd, 0.85)
    nt, ex = build_gene(g, pm, [0, 110, 200, 320, len(pm)], [400, 700, 500])
    c11.place(3000, nt, "+")
    T("multidomain_FN3_CAD", "contig11", "+", genomic_exons(3000, len(nt), ex, "+"), "FN3|CADHERIN",
      ["M*"], multifamily=["FN3", "CADHERIN"])
    pm2 = g.mutate(Cd, 0.85) + g.prot(15) + g.mutate(Dd, 0.85)
    nt, ex = build_gene(g, pm2, [0, 100, 200, 310, len(pm2)], [400, 600, 500])
    c11.place(15_000, nt, "+")
    T("multidomain_LEC_INT_nofused", "contig11", "+", genomic_exons(15_000, len(nt), ex, "+"), "LECTIN|INTEGRIN",
      ["M*"], multifamily=["LECTIN", "INTEGRIN"], known_hard=True)
    contigs["contig11"] = c11

    # ---------------- contig12: low-complexity decoy ----------------
    for j in range(1, 11):
        add(f"U{j:04d}", g.prot(60) + g.stp(g.r.randint(150, 300)) + g.prot(60), "MUCIN", f"Mucin-like S/T/P-rich protein {j}")
    c12 = Contig("contig12", g.dna(10_000), "low complexity decoy")
    nt = g.bt(g.stp(240))
    c12.place(4000, nt, "+")
    T("lowcomplexity_decoy", "contig12", "+", [[4001, 4000 + len(nt), 1, 240]], "NONE", [], cls="decoy",
      flags=["low_complexity"], annot="none")
    contigs["contig12"] = c12

    # ---------------- contig13: self-only gene ----------------
    X1 = g.prot(280)
    add("X0001", X1, "FN3", "Taenia-specific oncosphere protein X1", org="Taenia solium", taxon="Cestoda",
        is_self=1, where=selfp)
    c13 = Contig("contig13", g.dna(9000), "self only")
    nt, ex = build_gene(g, g.mutate(X1, 0.97), [0, 140, 280], [450])
    c13.place(3000, nt, "-")
    T("selfonly_X1", "contig13", "-", genomic_exons(3000, len(nt), ex, "-"), "FN3", ["X0001"], flags=["self_only"])
    contigs["contig13"] = c13

    # ---------------- contig14: mitochondrial contig ----------------
    MT = g.prot(510).replace("W", "F")
    MTw = "".join(c if i % 23 else "W" for i, c in enumerate(MT))  # W-rich so TGA appears under table 9
    add("Y0001", MTw, "OTHER", "Cytochrome c oxidase subunit 1 (mito)", taxon="Platyhelminthes")
    c14 = Contig("contig14", g.dna(14_000, gc=0.3), "Taenia solium mitochondrion, complete genome")
    nt = "".join(g.r.choice(CODONS_MITO9[c]) for c in g.mutate(MTw, 0.9))
    c14.place(1000, nt, "+")
    T("mito_cox1", "contig14", "+", [[1001, 1000 + len(nt), 1, len(MTw)]], "OTHER", ["Y0001"], flags=["mito_contig", "frame_shift_or_stop"],
      annot="none")
    contigs["contig14"] = c14

    # ---------------- contig15: big family (> pass-1 cap) ----------------
    G0 = g.prot(320)
    add("G00000", G0, "IG", "Big-family Ig-like root")
    for j in range(1, a.bigfam_size + 1):
        add(f"G{j:05d}", g.mutate(G0, g.r.uniform(0.25, 0.95)), "IG", f"Big-family Ig-like variant {j}",
            taxon=["Vertebrata", "Arthropoda", "Nematoda", "Platyhelminthes", "Cnidaria"][j % 5])
    nt = g.bt(g.mutate(G0, 0.9))
    contigs["contig15"] = Contig("contig15", g.dna(2500) + nt + g.dna(2500), "big family")
    T("bigfamily_G0", "contig15", "+", [[2501, 2500 + len(nt), 1, 320]], "IG", ["G*"], n_db_homologs=a.bigfam_size + 1)

    # ---------------- contig16: one gene with 4 exon-encoded repeats of the same domain ----------------
    Dm = g.prot(90)
    rep = "".join(g.mutate(Dm, 0.75) + g.prot(12) for _ in range(4))
    for j in range(1, 4):
        add(f"S{j:04d}", g.prot(15) + g.mutate(Dm, 0.65) + g.prot(15), "IG", f"Single-domain Ig-like protein {j}")
    add("S0010", g.mutate(rep, 0.75), "IG", "Four-domain Ig-like protein (same architecture)")
    c16 = Contig("contig16", g.dna(12_000), "repeated-domain gene")
    nt, ex = build_gene(g, rep, [0, 102, 204, 306, len(rep)], [500, 700, 600])
    c16.place(3000, nt, "+")
    T("repeat_domain_gene", "contig16", "+", genomic_exons(3000, len(nt), ex, "+"), "IG", ["S*"])
    contigs["contig16"] = c16

    # ---------------- write ----------------
    def wfa(path, d):
        with open(path, "w") as fh:
            for acc, (s, m) in d.items():
                os_ = m["organism"]
                fh.write(f">sp|{acc}|{acc}_SYNTH {m['description']} OS={os_} OX=1\n")
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")
    wfa(out / "db.faa", lib)
    wfa(out / "self.faa", selfp)
    with gzip.open(out / "library_metadata.tsv.gz", "wt") as fh:
        cols = ["accession", "primary_family", "families", "taxon_group", "organism", "description", "is_self", "length"]
        fh.write("\t".join(cols) + "\n")
        for d in (lib, selfp):
            for acc, (s, m) in d.items():
                fh.write("\t".join([acc, m["primary_family"], m["families"], m["taxon_group"], m["organism"],
                                    m["description"], str(m["is_self"]), str(len(s))]) + "\n")
    with open(out / "genome.fna", "w") as fh:
        for c in contigs.values():
            fh.write(f">{c.name} {c.desc}\n")
            for i in range(0, len(c.seq), 80):
                fh.write(c.seq[i:i + 80] + "\n")
    # GFF3 gene models: annot full -> all CDS; partial -> only first half of the exons; none -> omitted
    with open(out / "truth_models.gff3", "w") as fh:
        fh.write("##gff-version 3\n")
        for t in truth:
            if t["annot"] == "none" or t["cls"] != "gene":
                continue
            ex = t["exons"] if t["annot"] == "full" else t["exons"][: max(1, len(t["exons"]) // 2)]
            if t["annot"] == "partial" and len(t["exons"]) == 1:
                e = t["exons"][0]
                ex = [[e[0], e[0] + (e[1] - e[0]) // 4, e[2], e[3]]]
            gid = "gene:" + t["id"]
            s, e = ex[0][0], ex[-1][1]
            fh.write(f"{t['contig']}\tsynth\tgene\t{s}\t{e}\t.\t{t['strand']}\t.\tID={gid};Name={t['id']}\n")
            fh.write(f"{t['contig']}\tsynth\tmRNA\t{s}\t{e}\t.\t{t['strand']}\t.\tID=tx:{t['id']};Parent={gid}\n")
            for x in ex:
                fh.write(f"{t['contig']}\tsynth\tCDS\t{x[0]}\t{x[1]}\t.\t{t['strand']}\t0\tID=cds:{t['id']};Parent=tx:{t['id']}\n")
    (out / "truth.json").write_text(json.dumps(truth, indent=1))
    print(f"{len(lib)} library proteins, {len(selfp)} self proteins, {len(contigs)} contigs, {len(truth)} truth records")


if __name__ == "__main__":
    main()
