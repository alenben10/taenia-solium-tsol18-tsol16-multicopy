#!/usr/bin/env python3
"""Egg-transcript-based check of the curated WBPS models.
StringTie (2.2.3; -m 150 -c 2) transcripts assembled from each egg HISAT2 BAM are intersected with the
curated core loci (tsol_wbps). For each overlapping transcript the longest ORF (ATG..stop, >= 60 aa,
on the transcript strand, or both strands when StringTie gives '.') is translated, scored with the OAF
profiles, mapped back to genome coordinates and its CDS intron chain compared with the curated model.
Output: results/antigen_family/egg_transcript_models.tsv, data/antigen_family/rnaseq/egg_orfs.faa
"""
import re, subprocess, collections
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "data/antigen_family/rnaseq"; RES = ROOT / "results/antigen_family"
G = ROOT / "data/antigen_family/genomes_tsol/tsol_wbps.fa"
P = ROOT / "data/antigen_family/search"


def sh(c, **k):
    return subprocess.run(c, shell=True, check=True, executable="/bin/bash", **k)


def gtf(p):
    tx = collections.defaultdict(lambda: dict(exons=[]))
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.rstrip("\n").split("\t")
        if x[2] != "exon":
            continue
        tid = re.search(r'transcript_id "([^"]+)"', x[8]).group(1)
        cov = re.search(r'cov "([^"]+)"', x[8])
        tx[tid].update(contig=x[0], strand=x[6]); tx[tid]["exons"].append((int(x[3]), int(x[4])))
    for v in tx.values():
        v["exons"].sort()
    return tx


def longest_orf(seq):
    best = (0, 0, 0)
    for f in range(3):
        aa = str(Seq(seq[f:len(seq) - (len(seq) - f) % 3]).translate())
        for m in re.finditer(r"M[^*]*\*", aa):
            if m.end() - m.start() > best[0]:
                best = (m.end() - m.start(), f + 3 * m.start(), f + 3 * m.end())
    return best


def main():
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    gen = {}
    name = None
    for l in open(G):
        if l.startswith(">"):
            name = l[1:].split()[0]; gen[name] = []
        else:
            gen[name].append(l.strip())
    gen = {k: "".join(v) for k, v in gen.items()}
    M = pd.read_csv(ROOT / "data/antigen_family/curation/tsol_models.tsv", sep="\t")
    M = M[M.assembly == "tsol_wbps"]
    rows, orfs = [], {}
    for run, lab in [("SRR14668032", "egg_rep1"), ("SRR14668033", "egg_rep2")]:
        f = R / f"{run}.stringtie.gtf"
        if not f.exists():
            continue
        T = gtf(f)
        for r in M.itertuples():
            cds = [tuple(map(int, x.split("-"))) for x in r.exons.split(",")]
            cint = [(cds[i][1] + 1, cds[i + 1][0] - 1) for i in range(len(cds) - 1)]
            for tid, t in T.items():
                if t["contig"] != r.contig or not any(a <= e and b >= s for a, b in t["exons"] for s, e in cds):
                    continue
                strands = [t["strand"]] if t["strand"] in "+-" else ["+", "-"]
                for st in strands:
                    ex = t["exons"] if st == "+" else t["exons"][::-1]
                    seq = "".join(gen[t["contig"]][a - 1:b] for a, b in t["exons"])
                    gpos = [p for a, b in t["exons"] for p in range(a, b + 1)]
                    if st == "-":
                        seq = str(Seq(seq).reverse_complement()); gpos = gpos[::-1]
                    L, s0, e0 = longest_orf(seq.upper())
                    if L < 60:
                        continue
                    cp = sorted(gpos[s0:e0])
                    blocks = []
                    for p in cp:
                        if blocks and p == blocks[-1][1] + 1:
                            blocks[-1][1] = p
                        else:
                            blocks.append([p, p])
                    tint = [(blocks[i][1] + 1, blocks[i + 1][0] - 1) for i in range(len(blocks) - 1)]
                    prot = str(Seq(seq[s0:e0]).translate()).rstrip("*")
                    ov = sum(max(0, min(b, e) - max(a, s) + 1) for a, b in blocks for s, e in cds)
                    key = f"{lab}|{tid}|{st}"
                    orfs[key] = prot
                    same_frame = ov > 0 and (blocks[0][0] - cds[0][0]) % 3 == 0 if st == "+" else ov > 0
                    rows.append(dict(locus=r.locus, library=lab, transcript=tid, strand=st, n_tx_exons=len(t["exons"]),
                                     tx_span=f"{t['exons'][0][0]}-{t['exons'][-1][1]}", orf_aa=L - 1, orf_id=key,
                                     orf_cds=",".join(f"{a}-{b}" for a, b in blocks), orf_cds_overlap_bp=ov,
                                     same_strand_as_model=(st == r.strand),
                                     orf_introns_equal_curated=(tint == cint), curated_introns_in_tx=sum(1 for i in cint if i in
                                     [(t['exons'][k][1] + 1, t['exons'][k + 1][0] - 1) for k in range(len(t['exons']) - 1)]),
                                     curated_n_introns=len(cint), curated_protein_len=r.protein_len,
                                     orf_equals_curated_protein=(prot == r.protein)))
    D = pd.DataFrame(rows)
    with open(R / "egg_orfs.faa", "w") as f:
        for k, s in orfs.items():
            f.write(f">{k}\n{s}\n")
    if len(D):
        sh(f"hmmscan -E 1e-3 --noali -o /dev/null --tblout {R}/egg_orfs.tbl {P}/OAF_all.hmm {R}/egg_orfs.faa")
        best = {}
        for l in open(R / "egg_orfs.tbl"):
            if l.startswith("#"):
                continue
            x = l.split()
            if x[2] not in best or float(x[5]) > best[x[2]][1]:
                best[x[2]] = (x[0], float(x[5]), float(x[4]))
        D["orf_best_hmm"] = [best.get(k, ("", 0, 1))[0] for k in D.orf_id]
        D["orf_best_hmm_bits"] = [best.get(k, ("", 0, 1))[1] for k in D.orf_id]
        D = D[D.same_strand_as_model | (D.orf_best_hmm != "")]
    D.to_csv(RES / "egg_transcript_models.tsv", sep="\t", index=False)
    print(D.sort_values(["locus", "library"]).to_string())


if __name__ == "__main__":
    main()
