#!/usr/bin/env python3
"""R1 step 1a: build the FnIII-like UNIT detector set (referee points R1-02, R1-04).

Detector library  data/antigen_family/r1/detectors/detectors.hmm  =
  (1) Pfam-A 39.0 FnIII-type models of clan CL0159 (E-set): every CL0159 family whose name or
      description matches /fn3|fn-?iii|fibronectin/i, minus two that are not FnIII units
      (Fn3_assoc = 'Fn3 associated' linker region; FP-Ig-like = an Ig-like domain).  The list is
      written to detector_models.tsv.
  (2) the module's OAF_FN3 domain HMM (data/antigen_family/profiles/OAF_FN3.hmm, unchanged).
  (3) one UNIT HMM per prototype group (U_OAF18, U_OAF16, U_OAF45W, U_OAF31, U_OAF95, U_oncB) and
      one oncA unit HMM (U_oncA): units = OAF_FN3 envelopes (domain score >= 10 bits) in the
      labelled UniProt seeds of that group (family_uniprot_seed_table.tsv, seed_subfamily), MAFFT
      L-INS-i, hmmbuild.  U_oncB and U_oncA are built from the single H. taeniaeformis sequence
      (P22081 1 unit; P22080 3 units).
The full-length prototype HMMs (OAF_subfamilies.hmm) are NOT unit detectors (their envelopes span
signal peptide + tail); they are used only for the 'family_associated_noFnIII' test (22_*).

Run:  nice -n 10 python3 -I workflow/10_antigen_family/20_build_unit_detectors.py
"""
import gzip, re, subprocess
import os
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
P = ROOT / "data/antigen_family/profiles"
D = R1 / "detectors"; D.mkdir(parents=True, exist_ok=True)
PFAM = ROOT / "data/pfam/Pfam-A.hmm"
CPU = "2"
FNIII_RE = re.compile(r"fn3|fn-?iii|fibronectin", re.I)
EXCLUDE = {"Fn3_assoc": "not an FnIII unit (linker region associated with fn3)",
           "FP-Ig-like": "Ig-like domain of FnIII-containing proteins, not an FnIII unit"}
TYPE_UNIT_MODELS = {"OAF18": "U_OAF18", "OAF16": "U_OAF16", "OAF45W": "U_OAF45W", "OAF31": "U_OAF31",
                    "OAF95": "U_OAF95", "OAFhtB": "U_oncB", "OAFhtA": "U_oncA"}
SEED_UNIT_MIN_BITS = 10.0


def sh(c):
    subprocess.run(c, shell=True, check=True, executable="/bin/bash")


def read_fasta(p):
    d, n = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def pfam_ga():
    ga, cur = {}, {}
    for l in open(PFAM):
        if l.startswith("NAME"):
            cur = {"name": l.split()[1]}
        elif l.startswith("ACC"):
            cur["acc"] = l.split()[1]
        elif l.startswith("LENG"):
            cur["leng"] = int(l.split()[1])
        elif l.startswith("GA"):
            ga[cur["name"]] = (cur["acc"], float(l.split()[2].rstrip(";")), cur["leng"])
    return ga


def main():
    clans = pd.read_csv(ROOT / "data/pfam/Pfam-A.clans.tsv.gz", sep="\t", header=None,
                        names=["acc", "clan", "clan_name", "name", "description"])
    sel = clans[(clans.clan == "CL0159") & (clans.name.str.contains(FNIII_RE) | clans.description.str.contains(FNIII_RE))]
    ga = pfam_ga()
    rows = []
    for r in sel.itertuples():
        keep = r.name not in EXCLUDE
        rows.append(dict(model=r.name, source="Pfam-A 39.0", accession=ga[r.name][0], clan=r.clan,
                         description=r.description, model_length=ga[r.name][2], pfam_ga_domain_bits=ga[r.name][1],
                         used=keep, note=EXCLUDE.get(r.name, "CL0159 family named FnIII/fn3/fibronectin")))
    pf = [r["model"] for r in rows if r["used"]]
    (D / "pfam_fnIII.list").write_text("\n".join(pf) + "\n")
    sh(f"hmmfetch -f {PFAM} {D}/pfam_fnIII.list > {D}/pfam_fnIII.hmm")
    # per-type unit models from the labelled seeds
    useq = read_fasta(P / "family_uniprot.fa")
    seeds = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    seeds = seeds[seeds.seed_subfamily != "unassigned"]
    write_fasta({a: useq[a] for a in seeds.accession}, D / "seed_seqs.fa")
    sh(f"hmmsearch --cpu {CPU} -Z 250000 --domZ 250000 --domT {SEED_UNIT_MIN_BITS} -T {SEED_UNIT_MIN_BITS} --noali "
       f"-o /dev/null --domtblout {D}/seeds_vs_OAF_FN3.domtbl {P}/OAF_FN3.hmm {D}/seed_seqs.fa")
    env = {}
    for l in open(D / "seeds_vs_OAF_FN3.domtbl"):
        if l.startswith("#"):
            continue
        x = l.split()
        if float(x[13]) >= SEED_UNIT_MIN_BITS:
            env.setdefault(x[0], []).append((int(x[19]), int(x[20])))
    sub = dict(zip(seeds.accession, seeds.seed_subfamily))
    models = [D / "pfam_fnIII.hmm", P / "OAF_FN3.hmm"]
    for s, name in TYPE_UNIT_MODELS.items():
        u = {}
        for a in seeds[seeds.seed_subfamily == s].accession:
            for a0, a1 in env.get(a, []):
                u[f"{a}/{a0}-{a1}"] = useq[a][a0 - 1:a1]
        write_fasta(u, D / f"{name}.units.fa")
        if len(u) == 1:
            sh(f"cp {D}/{name}.units.fa {D}/{name}.afa")
        else:
            sh(f"mafft --quiet --localpair --maxiterate 1000 --thread {CPU} {D}/{name}.units.fa > {D}/{name}.afa")
        sh(f"hmmbuild --cpu {CPU} -n {name} --informat afa {D}/{name}.hmm {D}/{name}.afa > {D}/{name}.hmmbuild.log")
        models.append(D / f"{name}.hmm")
        leng = int([l.split()[1] for l in open(D / f"{name}.hmm") if l.startswith("LENG")][0])
        rows.append(dict(model=name, source="this study (r1)", accession="NA", clan="NA",
                         description=f"unit HMM of {s} seeds ({len(u)} units: OAF_FN3 envelopes >= {SEED_UNIT_MIN_BITS} bits)",
                         model_length=leng, pfam_ga_domain_bits="NA", used=True, note="per-type unit model"))
    leng = int([l.split()[1] for l in open(P / "OAF_FN3.hmm") if l.startswith("LENG")][0])
    rows.append(dict(model="OAF_FN3", source="module 10 round 0 (03_build_profiles.py)", accession="NA", clan="NA",
                     description="FnIII-unit HMM of 138 OAF seed units (Pfam fn3 relaxed envelopes)", model_length=leng,
                     pfam_ga_domain_bits="NA", used=True, note="module OAF unit model"))
    sh(f"cat {' '.join(map(str, models))} > {D}/detectors.hmm && hmmpress -f {D}/detectors.hmm > /dev/null")
    pd.DataFrame(rows).to_csv(D / "detector_models.tsv", sep="\t", index=False)
    print("Pfam FnIII-type models used:", len(pf), "; excluded:", list(EXCLUDE))
    print(pd.DataFrame(rows)[["model", "model_length", "used"]].tail(10).to_string())


if __name__ == "__main__":
    main()
