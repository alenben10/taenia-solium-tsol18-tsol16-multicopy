#!/usr/bin/env python3
"""Protein features for curated models: signal peptide by two independent methods, FnIII domain
boundaries, N-glycosylation sequons, cysteines, C-terminal hydrophobic (GPI-like) tail.
  SP method 1: DeepSig 1.2.5 (euk model; conda env adhesome-deepsig, created by module 08 —
               used read-only).
  SP method 2: EMBOSS sigcleave 6.6 (von Heijne 1986 weight matrix): best site in residues 12-40
               with weight >= 3.5, AND a hydrophobic h-region (max Kyte-Doolittle mean >= 1.6 over
               an 8-aa window in residues 1-30).
  FnIII: hmmscan OAF_FN3 (family domain HMM, i-Evalue <= 1e-3) and Pfam fn3 PF00041 (i-Evalue <= 1,
         i.e. below GA, reported for comparison).
Usage: 09_protein_features.py IN.faa OUT.tsv
"""
import re, subprocess, sys, tempfile, os
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "data/antigen_family/profiles"
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v).replace("*", "") for k, v in d.items()}


def kdmax(s, w=8):
    v = [sum(KD.get(c, 0) for c in s[i:i + w]) / w for i in range(0, max(1, len(s) - w + 1))]
    return max(v) if v else 0


def main(inp, out):
    seqs = fasta(inp)
    tmp = Path(tempfile.mkdtemp(dir=ROOT / "data/antigen_family"))
    clean = tmp / "in.faa"
    with open(clean, "w") as f:
        for k, s in seqs.items():
            f.write(f">{k.replace(':', '__')}\n{s}\n")
    # sigcleave rejects X/B/Z/U: give it a copy with those replaced by A (only the N-terminus matters)
    with open(tmp / "in_sc.faa", "w") as f:
        for k, s in seqs.items():
            f.write(f">{k.replace(':', '__')}\n{re.sub('[XBZUJO]', 'A', s)}\n")
    # DeepSig
    sh(f"source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome-deepsig && "
       f"nice -n 10 deepsig -f {clean} -o {tmp}/deepsig.gff3 -k euk -t 2 > {tmp}/deepsig.log 2>&1")
    ds = {}
    for l in open(tmp / "deepsig.gff3"):
        x = l.rstrip("\n").split("\t")
        if len(x) > 3 and x[2] == "Signal peptide":
            ds[x[0].replace("__", ":")] = int(x[4])
    # sigcleave
    sh(f"source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome-antigen && sigcleave -sequence {tmp}/in_sc.faa -minweight 3.5 -rformat excel -outfile {tmp}/sc.txt > /dev/null 2>&1")
    sc = {}
    for l in open(tmp / "sc.txt"):
        x = l.rstrip("\n").split("\t")
        if len(x) < 5 or x[0] == "SeqName":
            continue
        name, st, en, score = x[0].replace("__", ":"), int(x[1]), int(x[2]), float(x[3])
        # sigcleave reports the 13-aa window [-13..-1]; cleavage after residue `en`
        cut = en
        if 12 <= cut <= 40 and (name not in sc or score > sc[name][1]):
            sc[name] = (cut, score)
    # FnIII domains
    sh(f"hmmpress -f {P}/OAF_FN3.hmm > /dev/null; hmmscan --domE 1e-3 -E 1 --noali -o /dev/null --domtblout {tmp}/oaf.dom {P}/OAF_FN3.hmm {clean}")
    if not Path(f"{P}/pfam_fn3.hmm.h3m").exists():
        sh(f"hmmpress -f {P}/pfam_fn3.hmm > /dev/null")
    sh(f"hmmscan --domE 1 -E 10 --noali -o /dev/null --domtblout {tmp}/pf.dom {P}/pfam_fn3.hmm {clean}")

    def dom(p, maxE):
        r = {}
        for l in open(p):
            if l.startswith("#"):
                continue
            x = l.split()
            if float(x[12]) <= maxE:
                r.setdefault(x[3].replace("__", ":"), []).append((int(x[19]), int(x[20]), float(x[13])))
        return {k: sorted(v) for k, v in r.items()}
    od, pd_ = dom(tmp / "oaf.dom", 1e-3), dom(tmp / "pf.dom", 1)
    rows = []
    for k, s in seqs.items():
        h = kdmax(s[:30])
        sc_ok = k in sc and h >= 1.6
        tail = s[-25:]
        rows.append(dict(id=k, length=len(s), starts_M=s.startswith("M"),
                         sp_deepsig=k in ds, sp_deepsig_cleave_after=ds.get(k, ""),
                         sp_sigcleave=sc_ok, sp_sigcleave_cleave_after=sc[k][0] if k in sc else "",
                         sp_sigcleave_weight=round(sc[k][1], 2) if k in sc else "", nterm_kd_max=round(h, 2),
                         sp_consensus=("yes" if (k in ds and sc_ok) else "one_method" if (k in ds or sc_ok) else "no"),
                         fn3_oaf_domains=";".join(f"{a}-{b}" for a, b, _ in od.get(k, [])),
                         n_fn3_oaf=len(od.get(k, [])),
                         fn3_pfam_subGA=";".join(f"{a}-{b}({sc_:.1f})" for a, b, sc_ in pd_.get(k, [])),
                         nglyc_sequons=";".join(str(m.start() + 1) for m in re.finditer(r"(?=N[^P][ST])", s)),
                         n_nglyc=len(re.findall(r"(?=N[^P][ST])", s)),
                         cysteines=";".join(str(i + 1) for i, c in enumerate(s) if c == "C"), n_cys=s.count("C"),
                         cterm_hydrophobic_kd=round(kdmax(tail, 12), 2)))
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    sh(f"rm -rf {tmp}")
    print(len(rows), "proteins;", sum(r["sp_consensus"] == "yes" for r in rows), "SP by both methods")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
