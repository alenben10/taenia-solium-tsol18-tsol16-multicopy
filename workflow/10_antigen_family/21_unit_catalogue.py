#!/usr/bin/env python3
"""R1 step 1b: FnIII-like UNIT catalogue of all 15 proteomes + reference sequences (R1-02, R1-04).

Targets: 15 proteomes (data/proteomes/<tag>.longest_isoform.faa) + the 166 UniProt family-component
sequences (ref_uniprot|ACC|ACC) + 96 published GenBank CDS translations (ref_genbank|CDS|CDS).
Detection = 22_classify_units.detect(): detector library (20_*) with uniform domain bit-score threshold,
envelope merging, min length, then ONE homology sweep (MMseqs2 -s 7.5, all HMM-detected units vs all
targets).  Named literature prototypes are labelled per unit (d1, d2, ... in N->C order).

Outputs
  results/antigen_family/fn3_units.tsv          unit catalogue (schema: docs/r1_membership.md)
  data/antigen_family/r1/units/fn3_units.faa    unit sequences (id = protein/start-end)
  data/antigen_family/r1/units/detector_threshold_check.tsv   false-unit proxy per score bin
Run: nice -n 10 python3 -I workflow/10_antigen_family/21_unit_catalogue.py
"""
import collections, glob, hashlib, importlib.util
import os
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
spec = importlib.util.spec_from_file_location("r1c", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
W = R1 / "units"; W.mkdir(parents=True, exist_ok=True)
RES = RESDIR
TAGS = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor",
        "sman", "smed", "mlig", "hsap", "sscr"]
CPU = "2"
# literature-named prototypes (UniProt accessions as in 03_build_profiles.py ANCHORS)
NAMED = {"O96346": ("TSOL18", "18K"), "O01361": ("To18", "18K"), "O76992": ("TSA-18", "18K"),
         "Q867R3": ("TSOL16A", "16K"), "Q868Z5": ("To16", "16K"),
         "P19617": ("To45W", "45W"), "Q9BH49": ("TSO45-1A", "45W"), "O76993": ("TSA-9", "45W"),
         "Q08EV8": ("Tso31a", "Tso31"), "Q24797": ("EG95", "EG95"), "Q8MLX6": ("EM95", "EG95"),
         "P22081": ("oncB", "oncB"), "P22080": ("oncA", "oncA")}
GENERIC_NAMED = {"hsap|HGNC:3778|P02751": ("human_FN1", "generic_FN1"),
                 "hsap|HGNC:12403|Q8WZ42": ("human_TTN", "generic_TTN")}
ORG2SP = lambda o: " ".join(str(o).split()[:2]) if isinstance(o, str) and o else "NA"


def build_targets():
    out = W / "targets.faa"
    if out.exists():
        return C.read_fasta(out)
    seqs = {}
    for t in TAGS:
        seqs.update(C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa"))
    for k, s in C.read_fasta(ROOT / "data/antigen_family/profiles/family_uniprot.fa").items():
        seqs[f"ref_uniprot|{k}|{k}"] = s
    for k, s in C.read_fasta(ROOT / "data/antigen_family/refseqs/published_proteins.faa").items():
        seqs[f"ref_genbank|{k}|{k}"] = s
    C.write_fasta(seqs, out)
    return seqs


def threshold_check(raw, R):
    """Proxy false-unit rate per detector score bin: merged units (all hits >= 8 bits) whose envelope
    overlaps (> 50 %) a Pfam-GA domain of another clan (module-05 tables)."""
    R2 = dict(R); R2["detect_min_domain_bits"] = R["detect_report_bits"]
    U = C.merge_units(raw, R2)
    pf = pd.concat([pd.read_csv(f, sep="\t", usecols=["seq_id", "pfam_name", "clan_acc", "env_from", "env_to"])
                    for f in sorted(glob.glob(str(ROOT / "results/domains/*.pfam.tsv")))])
    pf = pf[pf.clan_acc != "CL0159"]
    pfg = {k: g[["pfam_name", "env_from", "env_to"]].values for k, g in pf.groupby("seq_id")}
    U = U[~U.protein.str.startswith("ref_")]
    def other(r):
        for n, a, b in pfg.get(r.protein, []):
            if C._overlap(a, b, r.unit_start, r.unit_end) > 0.5 * min(b - a + 1, r.unit_len):
                return n
        return ""
    U["other_pfam"] = [other(r) for r in U.itertuples()]
    U["bin"] = pd.cut(U.best_detector_bits, [8, 10, 12, 15, 20, 25, 1e4], right=False)
    t = U.groupby("bin", observed=False).agg(n_units=("protein", "size"),
                                             n_overlap_nonFnIII_pfam_GA=("other_pfam", lambda s: (s != "").sum()))
    t["frac_overlap"] = (t.n_overlap_nonFnIII_pfam_GA / t.n_units).round(4)
    t.index = [f"[{i.left:g},{i.right:g})" for i in t.index]
    t.index.name = "best_detector_bits_bin"
    t.to_csv(W / "detector_threshold_check.tsv", sep="\t")
    print(t.to_string())


def pfam_other(units):
    pf = pd.concat([pd.read_csv(f, sep="\t", usecols=["seq_id", "pfam_name", "clan_acc", "env_from", "env_to"])
                    for f in sorted(glob.glob(str(ROOT / "results/domains/*.pfam.tsv")))])
    pf = pf[pf.clan_acc != "CL0159"]
    pfg = {k: g[["pfam_name", "env_from", "env_to"]].values for k, g in pf.groupby("seq_id")}
    out = []
    for r in units.itertuples():
        hit = ""
        for n, a, b in pfg.get(r.protein, []):
            if C._overlap(a, b, r.unit_start, r.unit_end) > 0.5 * min(b - a + 1, r.unit_len):
                hit = n; break
        out.append(hit)
    return out


def sweep_check(U, qb, R):
    """False-unit proxy (overlap with a non-FnIII Pfam GA domain) of sweep units for a grid of
    query-score and hit-score thresholds (same MMseqs2 result, filtered)."""
    rows = []
    for qmin in [15, 20, 25]:
        for smin in [30, 40, 50, 60]:
            R2 = dict(R); R2["sweep_query_min_bits"] = qmin
            S = C.homology_sweep(W / "hmm_units.faa", W / "targets.faa", U, W / "sweep", CPU, R2, qbits=qb, min_bits=smin)
            S = S[~S.protein.str.startswith("ref_")]
            o = pfam_other(S)
            rows.append(dict(sweep_query_min_bits=qmin, sweep_min_bits=smin, n_sweep_units=len(S),
                             n_overlap_nonFnIII_pfam_GA=sum(1 for x in o if x),
                             frac_overlap=round(sum(1 for x in o if x) / max(len(S), 1), 4),
                             production=(qmin == R["sweep_query_min_bits"] and smin == R["sweep_min_bits"])))
    pd.DataFrame(rows).to_csv(W / "sweep_threshold_check.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string())


def main():
    R = C.rule()
    seqs = build_targets()
    C.run_detectors(W / "targets.faa", W / "targets_vs_detectors.domtbl", CPU, R)
    raw = C.parse_domtbl(W / "targets_vs_detectors.domtbl")
    threshold_check(raw, R)
    U = C.merge_units(raw, R)
    C.write_fasta({f"{p}/{a}-{b}": seqs[p][a - 1:b] for p, a, b in zip(U.protein, U.unit_start, U.unit_end)},
                  W / "hmm_units.faa")
    qb = {f"{p}/{a}-{b}": x for p, a, b, x in zip(U.protein, U.unit_start, U.unit_end, U.best_detector_bits)}
    # one MMseqs2 run with every HMM unit as query; production keeps queries >= sweep_query_min_bits
    S = C.homology_sweep(W / "hmm_units.faa", W / "targets.faa", U, W / "sweep", CPU, R, qbits=qb)
    sweep_check(U, qb, R)
    C.write_fasta({k: seqs[k.rsplit("/", 1)[0]][int(k.rsplit("/", 1)[1].split("-")[0]) - 1:int(k.rsplit("/", 1)[1].split("-")[1])]
                   for k, x in qb.items() if x >= R["sweep_query_min_bits"]}, W / "sweep_queries.faa")
    print("HMM units:", len(U), "sweep units:", len(S))
    U = C.finish_units(pd.concat([U, S], ignore_index=True), seqs)
    # annotations
    useed = pd.read_csv(ROOT / "data/antigen_family/profiles/family_uniprot_seed_table.tsv", sep="\t")
    pub = pd.read_csv(ROOT / "data/antigen_family/refseqs/published_records.tsv", sep="\t")
    org = {**{f"ref_uniprot|{a}|{a}": o for a, o in zip(useed.accession, useed.organism)},
           **{f"ref_genbank|{a}|{a}": o for a, o in zip(pub.cds_id, pub.organism)}}
    rname = {**{f"ref_uniprot|{a}|{a}": n for a, n in zip(useed.accession, useed.protein_name)},
             **{f"ref_genbank|{a}|{a}": n for a, n in zip(pub.cds_id, pub["product"])}}
    rsub = {f"ref_uniprot|{a}|{a}": s for a, s in zip(useed.accession, useed.seed_subfamily)}
    U["source"] = ["reference_uniprot" if t == "ref_uniprot" else "reference_genbank" if t == "ref_genbank" else "proteome"
                   for t in U.tag]
    U["species"] = [C.SPECIES.get(t, ORG2SP(org.get(p))) for t, p in zip(U.tag, U.protein)]
    U["ref_name"] = [rname.get(p, "NA") for p in U.protein]
    U["seed_subfamily_round0"] = [rsub.get(p, "NA") for p in U.protein]
    names, types = [], []
    for p, i, n in zip(U.protein, U.unit_index, U.n_units_in_protein):
        acc = p.split("|")[1]
        if p.startswith("ref_uniprot") and acc in NAMED:
            nm, ty = NAMED[acc]
            if ty in ("45W", "Tso31"):  # two-unit types: d1 / d2 are separate named types
                ty = f"{ty}_d{i}" if n == 2 else ty
            names.append(f"{nm}_d{i}" if n > 1 else nm); types.append(ty)
        elif p in GENERIC_NAMED:
            nm, ty = GENERIC_NAMED[p]
            names.append(f"{nm}_d{i}"); types.append(ty)
        else:
            names.append("NA"); types.append("NA")
    U["named_prototype"] = names
    U["named_type"] = types
    U["unit_md5"] = [hashlib.md5(s.encode()).hexdigest() for s in U.unit_seq]
    C.write_fasta(dict(zip(U.unit_id, U.unit_seq)), W / "fn3_units.faa")
    cols = ["unit_id", "protein", "tag", "source", "species", "protein_len", "unit_index", "n_units_in_protein",
            "unit_start", "unit_end", "unit_len", "detected_by", "best_detector", "best_detector_bits",
            "best_detector_ievalue_fixedZ", "hmm_from", "hmm_to", "model_len", "hmm_coverage", "n_detectors",
            "detector_classes", "detectors", "named_prototype", "named_type", "ref_name", "seed_subfamily_round0", "unit_md5"]
    U[cols].to_csv(RES / "fn3_units.tsv", sep="\t", index=False, na_rep="NA")
    print("units:", len(U), "proteins:", U.protein.nunique())
    print(U.groupby(["tag", "detected_by"]).size().unstack(fill_value=0).to_string())
    print(U[U.named_prototype != "NA"][["unit_id", "named_prototype", "named_type", "best_detector", "best_detector_bits", "detectors"]].to_string())


if __name__ == "__main__":
    main()
