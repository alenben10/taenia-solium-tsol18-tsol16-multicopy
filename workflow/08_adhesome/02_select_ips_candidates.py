#!/usr/bin/env python
"""Select the proteins that are sent to InterProScan (runtime budget: full-proteome InterProScan with the
chosen member databases measured 1.34 s/protein (500-protein timing test, 6 workers, shared machine)
-> ~75 h for the ~250k proteins, not affordable; see README).

A protein is a candidate if ANY of:
  (a) SMART 9.0 prefilter: pyhmmer hmmsearch of the SMART models (the very HMMs InterProScan uses, taken
      from the InterProScan 5.78-109.0 data directory) whose integrated InterPro entry belongs to a non-legacy
      family of config/adhesion_families.tsv (member lists from the InterPro API, data/interpro/api/*.json),
      lenient cut-off: domain i-Evalue <= 1 (Z = 1322 models x proteome), far below SMART's own thresholds,
      so the final call is always made by InterProScan's own post-processing;
  (b) any Pfam hit (GA or sub-GA) to a non-legacy adhesion family (30_assign_families.py, Pfam-only pass);
  (c) any phmmer hit (E <= 1e-2) to the oncosphere-antigen controls;
  (e) PANTHER 19.0 family HMMs of the five InterPro entries that are PANTHER-only in the config
      (catenin IPR013284/IPR028435, CTNNAL1 IPR030046, claudin IPR006187, integrin beta IPR015812:
      PTHR45976, PTHR10372, PTHR46342, PTHR12002, PTHR10082; extracted with hmmfetch into
      data/interpro/prefilter/panther_adhesion.hmm), full-sequence E <= 1e-5;
  (f) any Pfam GA domain in clan CL0001 (EGF superfamily) or CL0056 (C-type lectin) (profile-only EGF /
      CTLD calls occur in such proteins);
  (d) [T. solium WBPS only] DeepSig-predicted signal peptide (secretome; catches divergent secreted
      domains that only Gene3D / SUPERFAMILY recognise).
Writes data/interpro/candidates/<tag>.faa and candidates.tsv (reason per protein).
"""
import json, glob, sys, os
from pathlib import Path
import pandas as pd
import pyhmmer
from pyhmmer.easel import SequenceFile, Alphabet
from pyhmmer.plan7 import HMMFile

R = Path(__file__).resolve().parents[2]
IPS = R / "data/interpro/interproscan-5.78-109.0"
OUT = R / "data/interpro/candidates"; OUT.mkdir(parents=True, exist_ok=True)
TAGS = "tsol_wbps tsol_gb tsag tasi tmul htae emul egra hmic mcor sman smed mlig hsap sscr".split()
fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
iprs = {a for _, r in fam[fam.tier != "legacy_not_adhesion"].iterrows() for a in r.interpro_accessions.split(";") if a}
smart = set()
for i in iprs:
    d = json.load(open(R / f"data/interpro/api/{i}.json"))
    smart |= set((d["metadata"].get("member_databases") or {}).get("smart", {}))
print("SMART models used:", len(smart), sorted(smart), file=sys.stderr)
alpha = Alphabet.amino()
with HMMFile(str(next(IPS.glob("data/smart/*/smart.HMMs")))) as hf:
    hmms = [h for h in hf if h.accession and (h.accession if isinstance(h.accession, str) else h.accession.decode()) in smart]
print("loaded", len(hmms), file=sys.stderr)
W = R / "data/interpro/adhesome_work"
ag = pd.read_csv(R / "results/adhesome/onco_antigen_homology.tsv", sep="\t")
rows = []
for tag in TAGS:
    with SequenceFile(str(R / f"data/proteomes/{tag}.longest_isoform.faa"), digital=True, alphabet=alpha) as sf:
        seqs = sf.read_block()
    reason = {}
    for hits in pyhmmer.hmmer.hmmsearch(hmms, seqs, cpus=int(os.environ.get("THREADS", 4)), E=10, domE=1, Z=1322 * len(seqs)):
        for h in hits:
            if any(d.i_evalue <= 1 for d in h.domains):
                n = h.name if isinstance(h.name, str) else h.name.decode()
                reason.setdefault(n, set()).add("smart_prefilter")
    with HMMFile(str(R / "data/interpro/prefilter/panther_adhesion.hmm")) as hf2:
        ph = list(hf2)
    for hits in pyhmmer.hmmer.hmmsearch(ph, seqs, cpus=int(os.environ.get("THREADS", 4)), E=1e-5):
        for h in hits:
            n = h.name if isinstance(h.name, str) else h.name.decode()
            reason.setdefault(n, set()).add("panther_prefilter")
    pfc = pd.read_csv(R / f"results/domains/{tag}.pfam.tsv", sep="\t", usecols=["seq_id", "clan_acc"])
    for n in pfc[pfc.clan_acc.isin(["CL0001", "CL0056"])].seq_id.unique():
        reason.setdefault(n, set()).add("pfam_clan_EGF_CTLD")
    gf = pd.read_csv(W / f"{tag}.gene_families.tsv", sep="\t", dtype=str)
    for g in gf.gene_id:
        reason.setdefault(f"{tag}|{g}|", set()).add("pfam_any")
    for s in ag[ag.species_tag == tag].seq_id:
        reason.setdefault(s, set()).add("antigen_phmmer")
    if tag == "tsol_wbps":
        for line in open(R / "data/topology/deepsig/tsol_wbps.deepsig.gff3"):
            f = line.split("\t")
            if f[2] == "Signal peptide": reason.setdefault(f[0], set()).add("deepsig_sp")
    # resolve gene-only keys
    names = [s.name if isinstance(s.name, str) else s.name.decode() for s in seqs]
    bygene = {n.split("|")[1]: n for n in names}
    final = {}
    for k, v in reason.items():
        n = bygene[k.split("|")[1]] if k.endswith("|") else k
        final.setdefault(n, set()).update(v)
    keep = set(final)
    with open(OUT / f"{tag}.faa", "w") as fh:
        for s in seqs:
            n = s.name if isinstance(s.name, str) else s.name.decode()
            if n in keep:
                fh.write(f">{n}\n{s.textize().sequence}\n")
    for n, v in final.items():
        rows.append(dict(species_tag=tag, seq_id=n, reasons=";".join(sorted(v))))
    print(tag, len(seqs), len(keep), file=sys.stderr, flush=True)
pd.DataFrame(rows).to_csv(OUT / "candidates.tsv", sep="\t", index=False)
