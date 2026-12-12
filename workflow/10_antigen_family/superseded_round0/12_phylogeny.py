#!/usr/bin/env python3
"""FnIII-domain phylogeny of the OAF core family across species.

Taxa: (a) core members from the annotated proteomes of T. saginata, T. asiatica, T. multiceps,
H. taeniaeformis, E. multilocularis, E. granulosus (annotation-based); (b) T. solium curated models
from the WBPS assembly (annotation-independent; plus loci present only in other T. solium
assemblies); (c) published sequences of species without a genome here (T. ovis To18/To16/45W
family, T. pisiformis 18 kDa) and the EG95/EM95, TSA-18/TSA-9 and H. taeniaeformis oncB prototypes;
(d) outgroup: 4 generic FnIII domains of human fibronectin (FN1) and tenascin-C (TNC).
Domain units: OAF_FN3 domain HMM envelopes (i-Evalue <= 1e-3, >= 50 aa); proteins with two units give
_d1/_d2 tips. Exact-duplicate units are collapsed (the tip keeps the first name; the
duplicates are listed in phylogeny_tip_duplicates.tsv).
Alignment: MAFFT L-INS-i; trimming: trimAl -gappyout (documented in phylogeny_alignment_stats.tsv);
tree: IQ-TREE 3, ModelFinder (-m MFP, candidate set -mset LG,WAG,JTT,VT,Q.pfam,Blosum62 x -mrate E,I,G,I+G,R to bound CPU on a shared host), 1000 ultrafast bootstraps (-B) + 1000 SH-aLRT, -T 4.
"""
import collections, re, subprocess
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"; P = ROOT / "data/antigen_family/profiles"
O = ROOT / "data/antigen_family/phylogeny"; O.mkdir(parents=True, exist_ok=True)
SP = {"tsag": "Tsag", "tasi": "Tasi", "tmul": "Tmul", "htae": "Htae", "emul": "Emul", "egra": "Egra", "tsol": "Tsol"}
PUB = {"O01361": "Tovi_To18", "M4QSH9": "Tpis_18kDa", "Q868Z5": "Tovi_To16", "P19617": "Tovi_45W", "Q94808": "Tovi_ToW6",
       "Q94809": "Tovi_ToW4", "Q94810": "Tovi_ToW5-7", "Q24797": "Egra_EG95_cDNA", "Q8MLX6": "Emul_EM95_cDNA",
       "O76992": "Tsag_TSA18_cDNA", "O76993": "Tsag_TSA9_cDNA", "P22081": "Htae_oncB_cDNA", "Q08EV8": "Tsol_Tso31a_cDNA",
       "O96346": "Tsol_TSOL18_cDNA", "Q867R3": "Tsol_TSOL16A_cDNA", "Q9BH49": "Tsol_TSO45-1A_cDNA", "Q9BKD7": "Tsol_TSO45-4B_cDNA"}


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


def main():
    prot = {}
    meta = []
    mem = pd.read_csv(RES / "proteome_family_members.tsv", sep="\t", index_col=0)
    for tag in ["tsag", "tasi", "tmul", "htae", "emul", "egra"]:
        seqs = fasta(ROOT / f"data/proteomes/{tag}.longest_isoform.faa")
        for pid, r in mem[mem.tag == tag].iterrows():
            name = f"{SP[tag]}|{r.gene_id}"
            prot[name] = seqs[pid]
            meta.append(dict(tip_protein=name, species=SP[tag], source="proteome", subfamily_hmm=r.best_subfamily_hmm,
                             confidence=r.confidence))
    cur = pd.read_csv(ROOT / "data/antigen_family/curation/tsol_models.tsv", sep="\t")
    og = pd.read_csv(ROOT / "data/antigen_family/variation/orthogroups.tsv", sep="\t")
    refs = set(og[og.reference == og.locus].locus)  # one locus per orthogroup
    cs = fasta(ROOT / "data/antigen_family/curation/tsol_curated.faa")
    for r in cur[cur.locus.isin(refs)].itertuples():
        nm = r.model_basis.split("cDNA ")[1].split(" ")[0] if "cDNA" in r.model_basis else ""
        name = f"Tsol|{r.locus.replace('tsol_', '').replace(':', '_')}" + (f"_{nm}" if nm else "")
        prot[name] = cs[r.locus]
        meta.append(dict(tip_protein=name, species="Tsol", source=f"curated_{r.model_tier}", subfamily_hmm=r.subfamily_bestseed,
                         confidence=""))
    u = fasta(P / "family_uniprot.fa")
    for a, nm in PUB.items():
        if a in u and not nm.startswith("Tsol"):
            prot[nm] = u[a]
            meta.append(dict(tip_protein=nm, species=nm.split("_")[0], source=f"published UniProt {a}", subfamily_hmm="", confidence=""))
    hs = fasta(ROOT / "data/proteomes/hsap.longest_isoform.faa")
    fn1 = [k for k in hs if "HGNC:3778" in k]; tnc = [k for k in hs if "HGNC:5318" in k]
    with open(O / "outgroup_src.faa", "w") as f:
        for k in fn1 + tnc:
            f.write(f">{k.split('|')[1].replace(':', '')}\n{hs[k]}\n")
    with open(O / "tips_full.faa", "w") as f:
        for k, s in prot.items():
            f.write(f">{k}\n{s}\n")
    # domain units
    sh(f"hmmscan --domE 1e-3 -E 1 --noali -o /dev/null --domtblout {O}/units.dom {P}/OAF_FN3.hmm {O}/tips_full.faa")
    sh(f"hmmscan --domE 1e-3 -E 1 --noali -o /dev/null --domtblout {O}/og.dom {P}/pfam_fn3.hmm {O}/outgroup_src.faa")
    units = collections.OrderedDict()
    dd = collections.defaultdict(list)
    for l in open(O / "units.dom"):
        if l.startswith("#"):
            continue
        x = l.split()
        dd[x[3]].append((int(x[19]), int(x[20])))
    for k, v in dd.items():
        v = [d for d in sorted(v) if d[1] - d[0] + 1 >= 50]
        for i, (a, b) in enumerate(v):
            units[k + (f"_d{i + 1}" if len(v) > 1 else "")] = prot[k][a - 1:b]
    og_src = fasta(O / "outgroup_src.faa")
    n = 0
    for l in open(O / "og.dom"):
        if l.startswith("#") or n >= 4:
            continue
        x = l.split()
        if float(x[12]) < 1e-10 and int(x[20]) - int(x[19]) > 70:
            n += 1
            nm = "OUT_" + ("FN1" if "3778" in x[3] else "TNC") + f"_fn3_{x[19]}"
            units[nm] = og_src[x[3]][int(x[19]) - 1:int(x[20])]
    # collapse exact duplicates
    seen, dup, keep = {}, [], collections.OrderedDict()
    for k, s in units.items():
        if s in seen:
            dup.append(dict(kept_tip=seen[s], duplicate=k))
        else:
            seen[s] = k; keep[k] = s
    pd.DataFrame(dup).to_csv(RES / "phylogeny_tip_duplicates.tsv", sep="\t", index=False)
    with open(O / "fn3_units.faa", "w") as f:
        for k, s in keep.items():
            f.write(f">{k.replace('|', '__')}\n{s}\n")
    if __import__("os").environ.get("TREE_ONLY") != "1":
        sh(f"mafft --quiet --localpair --maxiterate 1000 --thread 4 {O}/fn3_units.faa > {O}/fn3_units.mafft.afa")
    sh(f"trimal -in {O}/fn3_units.mafft.afa -out {O}/fn3_units.trim.afa -gappyout -htmlout {O}/trimal_report.html")
    def alnstats(p):
        a = fasta(p); L = len(next(iter(a.values())))
        return len(a), L
    s0, s1 = alnstats(O / "fn3_units.mafft.afa"), alnstats(O / "fn3_units.trim.afa")
    pd.DataFrame([dict(step="mafft L-INS-i", n_seq=s0[0], columns=s0[1]), dict(step="trimAl -gappyout", n_seq=s1[0], columns=s1[1])]
                 ).to_csv(RES / "phylogeny_alignment_stats.tsv", sep="\t", index=False)
    pd.DataFrame(meta).to_csv(RES / "phylogeny_tip_metadata.tsv", sep="\t", index=False)
    out = [k for k in keep if k.startswith("OUT_")]
    sh(f"cd {O} && nice -n 10 iqtree3 -s fn3_units.trim.afa -m MFP -mset LG,WAG,JTT,VT,Q.pfam,Blosum62 -mrate E,I,G,I+G,R -B 1000 -alrt 1000 -T 4 -o {','.join(out)} --prefix fn3_tree -redo > iqtree.stdout 2>&1")
    print("units:", len(units), "unique:", len(keep), "aln:", s0, "->", s1)


if __name__ == "__main__":
    main()
