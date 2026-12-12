#!/usr/bin/env python3
"""Define the seed set of the taeniid oncosphere-antigen (OAF) family and build profiles.

1. Family seed component: UniProt candidates (02_fetch_reference_sequences.sh) linked by
   phmmer E < 1e-5 (single linkage) to the literature-validated control antigens.
2. Subfamily labels for seeds: highest phmmer bit score to a labelled anchor, accepted only
   at >= 50 % identity (within-subfamily identities are 60-100 %, between <= 43 %).
3. Per-subfamily full-length HMMs (MAFFT L-INS-i -> hmmbuild) and one domain-level HMM of the
   family FnIII units (envelopes from Pfam fn3 at a relaxed threshold, +-5 aa, L-INS-i).
4. Diagnostic: jackhmmer from TSOL18 against proteomes + seeds, recording at which iteration
   non-family (generic) FnIII proteins enter the inclusion set (profile drift).

Run in env `adhesome`:  python3 -I workflow/10_antigen_family/03_build_profiles.py
"""
import os, re, subprocess, sys, collections
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "data/antigen_family/refseqs"
W = ROOT / "data/antigen_family/profiles"; W.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results/antigen_family"; RES.mkdir(parents=True, exist_ok=True)
PFAM = ROOT / "data/pfam/Pfam-A.hmm"
CPU = "4"

ANCHORS = {  # literature-named prototypes (positive_controls.tsv + UniProt names)
    "OAF18": ["O96346", "O01361", "O76992"],          # TSOL18, To18, TSA-18
    "OAF16": ["Q867R3", "Q868Z5"],                    # TSOL16A, To16
    "OAF45W": ["P19617", "Q9BH49", "O76993"],         # To45W, TSOL45-1A, TSA-9
    "OAF31": ["Q08EV8"],                              # Tso31a
    "OAF95": ["Q24797", "Q8MLX6"],                    # EG95, EM95
    "OAFhtA": ["P22080"],                             # H. taeniaeformis oncosphere antigen A
    "OAFhtB": ["P22081"],                             # H. taeniaeformis oncosphere antigen B
}
CONTROLS_FN3 = [a for v in ANCHORS.values() for a in v]


def sh(cmd, **kw):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def read_fasta(p):
    seqs, name = collections.OrderedDict(), None
    for line in open(p):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")


def tbl(p):
    out = []
    for l in open(p):
        if l.startswith("#"):
            continue
        x = l.split()
        out.append(x)
    return out


def main():
    raw = read_fasta(REF / "uniprot_candidates.fasta")
    seqs = {re.sub(r"^(sp|tr)\|([^|]+)\|.*", r"\2", k): v for k, v in raw.items()}
    write_fasta(seqs, W / "uniprot_candidates.fa")
    meta = {}
    with open(REF / "uniprot_candidates.tsv") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for l in f:
            x = dict(zip(hdr, l.rstrip("\n").split("\t")))
            meta[x["Entry"]] = x
    # 1. all-vs-all phmmer, single-linkage component of the anchors
    sh(f"phmmer --cpu {CPU} --noali -E 1e-3 --tblout {W}/ava.tbl {W}/uniprot_candidates.fa {W}/uniprot_candidates.fa > /dev/null")
    edges = [(x[0], x[2], float(x[4]), float(x[5])) for x in tbl(W / "ava.tbl")]
    par = {k: k for k in seqs}

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for t, q, e, b in edges:
        if e < 1e-5:
            par[find(t)] = find(q)
    comp = find("O96346")
    fam = [k for k in seqs if find(k) == comp]
    assert all(find(a) == comp for a in CONTROLS_FN3), "anchors not in one component"
    # 2. identity to anchors via blastp (global-ish identity over the alignment)
    write_fasta({k: seqs[k] for k in fam}, W / "family_uniprot.fa")
    write_fasta({k: seqs[k] for a in CONTROLS_FN3 for k in [a]}, W / "anchors.fa")
    sh(f"blastp -query {W}/family_uniprot.fa -subject {W}/anchors.fa -outfmt '6 qseqid sseqid pident length evalue bitscore qlen slen' -evalue 1e-3 > {W}/fam_vs_anchor.bl")
    best = {}
    a2s = {a: s for s, v in ANCHORS.items() for a in v}
    for l in open(W / "fam_vs_anchor.bl"):
        q, s, pid, ln, e, b, ql, sl = l.split()
        cov = int(ln) / min(int(ql), int(sl))
        if q not in best or float(b) > best[q][2]:
            best[q] = (a2s[s], float(pid), float(b), cov, s)
    rows = []
    for k in fam:
        m = meta.get(k, {})
        sub, pid, b, cov, anc = best.get(k, ("NA", 0, 0, 0, ""))
        genome_pred = bool(m.get("Proteomes", "").strip()) and not k in CONTROLS_FN3
        frag = len(seqs[k]) < 90  # UniProt "Fragment" flags many complete cDNA precursors; use length
        is_seed = (pid >= 50 and cov >= 0.5 and not frag) or k in CONTROLS_FN3
        rows.append(dict(accession=k, protein_name=m.get("Protein names", ""), organism=m.get("Organism", ""),
                         length=len(seqs[k]), best_anchor=anc, anchor_subfamily=sub, anchor_pident=pid,
                         anchor_cov=round(cov, 2), genome_predicted=genome_pred, fragment=frag,
                         seed_subfamily=sub if is_seed else "unassigned",
                         signal_uniprot=m.get("Signal peptide", "")))
    import pandas as pd
    df = pd.DataFrame(rows)
    excluded = sorted(set(seqs) - set(fam))
    df.to_csv(W / "family_uniprot_seed_table.tsv", sep="\t", index=False)
    pd.DataFrame([dict(accession=k, protein_name=meta.get(k, {}).get("Protein names", ""),
                       organism=meta.get(k, {}).get("Organism", ""), length=len(seqs[k]))
                  for k in excluded]).to_csv(W / "uniprot_candidates_not_in_family.tsv", sep="\t", index=False)
    print("family component:", len(fam), "excluded:", len(excluded))
    print(df.seed_subfamily.value_counts().to_string())
    # 3a. subfamily HMMs (seed = labelled, cDNA/gene-derived preferred; genome-predicted allowed only if >=80% id)
    hmms = []
    for sub in ANCHORS:
        sel = df[(df.seed_subfamily == sub) & (~df.genome_predicted | (df.anchor_pident >= 80))]
        ids = list(sel.accession)
        write_fasta({k: seqs[k] for k in ids}, W / f"{sub}.seed.fa")
        if len(ids) == 1:
            sh(f"cp {W}/{sub}.seed.fa {W}/{sub}.seed.afa")
        else:
            sh(f"mafft --quiet --localpair --maxiterate 1000 --thread {CPU} {W}/{sub}.seed.fa > {W}/{sub}.seed.afa")
        sh(f"hmmbuild --cpu {CPU} -n {sub} --informat afa {W}/{sub}.hmm {W}/{sub}.seed.afa > {W}/{sub}.hmmbuild.log")
        hmms.append(W / f"{sub}.hmm")
        print(sub, "seeds:", len(ids))
    sh(f"cat {' '.join(map(str, hmms))} > {W}/OAF_subfamilies.hmm && hmmpress -f {W}/OAF_subfamilies.hmm > /dev/null")
    # 3b. domain HMM: Pfam fn3 envelopes (relaxed: i-Evalue < 1) on all seed-labelled sequences
    sh(f"hmmfetch {PFAM} fn3 > {W}/pfam_fn3.hmm")
    seedids = list(df[df.seed_subfamily != "unassigned"].accession)
    write_fasta({k: seqs[k] for k in seedids}, W / "seeds_all.fa")
    sh(f"hmmsearch --cpu {CPU} --domE 1 -E 10 --domtblout {W}/seeds_fn3.domtbl {W}/pfam_fn3.hmm {W}/seeds_all.fa > /dev/null")
    doms = {}
    for x in tbl(W / "seeds_fn3.domtbl"):
        if float(x[12]) < 1:
            s, a, b = x[0], int(x[19]), int(x[20])
            L = len(seqs[s])
            doms[f"{s}/{max(1, a - 5)}-{min(L, b + 5)}"] = seqs[s][max(0, a - 6):min(L, b + 5)]
    write_fasta(doms, W / "OAF_FN3.domains.fa")
    sh(f"mafft --quiet --localpair --maxiterate 1000 --thread {CPU} {W}/OAF_FN3.domains.fa > {W}/OAF_FN3.domains.afa")
    sh(f"hmmbuild --cpu {CPU} -n OAF_FN3 --informat afa {W}/OAF_FN3.hmm {W}/OAF_FN3.domains.afa > {W}/OAF_FN3.hmmbuild.log")
    print("FnIII domain units:", len(doms))
    # 4. jackhmmer drift diagnostic (TSOL18 vs 15 proteomes + family seeds)
    prots = sorted((ROOT / "data/proteomes").glob("*.longest_isoform.faa"))
    sh(f"cat {' '.join(map(str, prots))} {W}/family_uniprot.fa > {W}/jack_db.fa")
    write_fasta({"O96346": seqs["O96346"]}, W / "TSOL18.fa")
    sh(f"jackhmmer --cpu {CPU} -N 5 --incE 1e-5 --incdomE 1e-5 --noali --tblout {W}/jack_TSOL18.tbl -o {W}/jack_TSOL18.out {W}/TSOL18.fa {W}/jack_db.fa")
    write_fasta({"P19617": seqs["P19617"]}, W / "To45W.fa")
    sh(f"jackhmmer --cpu {CPU} -N 5 --incE 1e-5 --incdomE 1e-5 --noali --tblout {W}/jack_To45W.tbl -o {W}/jack_To45W.out {W}/To45W.fa {W}/jack_db.fa")


if __name__ == "__main__":
    main()
