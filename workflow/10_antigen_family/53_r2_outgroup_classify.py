#!/usr/bin/env python3
"""Round 2 (S1-09 iii): FnIII-unit catalogue detectors + FROZEN classifier on five outgroup gene sets that were
never used for anything in module 10 (Capitella teleta, Lottia gigantea, Magallana gigas, Gyrodactylus salaris,
Fasciola hepatica; data/outgroups/<tag>.longest_isoform.faa).

The logic is that of 22_classify_units.py (imported by path, functions unchanged): HMM detector library
(r1/detectors/detectors.hmm, >= 15 bits, merge, >= 40 aa), ONE MMseqs2 homology sweep with the production sweep
queries (r1/units/sweep_queries.faa, >= 40 bits), phmmer of every unit against the FROZEN reference units
(r1/reference/reference_units.faa), frozen rule (r1_family_rule.tsv: OAF floor 32, margin 10).  The species are
not in the reference, so no same-species reference unit is excluded.  Only the thread settings differ from
22_classify_units.classify(): HMMER --cpu 0 (serial, 1 thread), MMseqs2 --threads 1.

Writes ONLY to data/antigen_family/r2/outgroups/:
  <tag>.units.tsv, <tag>.proteins.tsv, <tag>.units.faa  (same columns as data/antigen_family/r1/classify/<tag>.*)
  <tag>.work/   cached searches (md5 sidecars as in 22_*)
  runtime_seconds.tsv
Run (repository root, env adhesome):  nice -n 10 python3 -I workflow/10_antigen_family/53_r2_outgroup_classify.py
"""
import sys; sys.dont_write_bytecode = True  # never write __pycache__ into the module directory
import hashlib, importlib.util, os, sys, time
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("r1c22", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
OUT = ROOT / "data/antigen_family/r2/outgroups"
OUTGROUPS = {"ctel": "Capitella teleta", "lgig": "Lottia gigantea", "mgig": "Magallana gigas",
             "gsal": "Gyrodactylus salaris", "fhep": "Fasciola hepatica"}
HMMER_CPU = "0"   # serial HMMER (one thread)
MMSEQS_THREADS = "1"


def classify_1thread(faa, tag, out, species):
    """= 22_classify_units.classify() with single-thread settings (same functions, same order)."""
    R = C.rule()
    out = Path(out); out.parent.mkdir(parents=True, exist_ok=True)
    work = Path(str(out) + ".work"); work.mkdir(parents=True, exist_ok=True)
    seqs = C.read_fasta(faa)
    clean = work / "input.clean.faa"
    C.write_fasta(seqs, clean)
    C.run_detectors(clean, work / "detectors.domtbl", HMMER_CPU, R)
    raw = C.parse_domtbl(work / "detectors.domtbl")
    U = C.merge_units(raw, R)
    S = C.homology_sweep(C.SWEEP_QUERIES, clean, U, work / "sweep", MMSEQS_THREADS, R)
    U = pd.concat([U, S], ignore_index=True) if len(S) else U
    U = C.finish_units(U, seqs)
    U["unit_md5"] = [hashlib.md5(s.encode()).hexdigest() for s in U.unit_seq]
    C.write_fasta(dict(zip(U.unit_id, U.unit_seq)), Path(str(out) + ".units.faa"))
    lab = C.load_reference()
    hits = C.phmmer_units(Path(str(out) + ".units.faa"), C.REF_DIR / "reference_units.faa", work / "units_vs_ref.tbl",
                          HMMER_CPU, R)
    U = C.score_units(U, hits, lab, {u: species for u in U.unit_id}, R)
    fh = C.full_length_hits(clean, work / "full_hmm.domtbl", HMMER_CPU, R)
    sp = C.signal_peptides(tag)
    sf = C.short_fragments(raw, U, R)
    P = C.protein_table(U, seqs, fh, sf, sp, R)
    P2 = C.protein_table(U, seqs, fh, sf, sp, R, cls_col="unit_class_incl_same_species", margin_col="margin_incl_same_species")
    P["family_class_incl_same_species"] = P2.set_index("protein").family_class.reindex(P.protein).values
    P["call_depends_on_same_species_exclusion"] = P.family_class != P.family_class_incl_same_species
    P["species"] = species
    P["n_proteins_in_input"] = len(seqs)
    U.drop(columns=["unit_seq"]).to_csv(Path(str(out) + ".units.tsv"), sep="\t", index=False, na_rep="NA")
    P.to_csv(Path(str(out) + ".proteins.tsv"), sep="\t", index=False, na_rep="NA")
    return U, P


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tags = sys.argv[1:] or list(OUTGROUPS)
    rt = OUT / "runtime_seconds.tsv"
    old = pd.read_csv(rt, sep="\t") if rt.exists() else pd.DataFrame(columns=["tag", "seconds"])
    rows = []
    for t in tags:
        t0 = time.time()
        U, P = classify_1thread(ROOT / f"data/outgroups/{t}.longest_isoform.faa", t, OUT / t, OUTGROUPS[t])
        dt = round(time.time() - t0, 1)
        rows.append(dict(tag=t, seconds=dt))
        print(t, "units", len(U), "unit classes", U.unit_class.value_counts().to_dict(),
              "proteins", P.family_class.value_counts().to_dict(), f"{dt} s", flush=True)
    new = pd.DataFrame(rows)
    pd.concat([old[~old.tag.isin(new.tag)], new]).to_csv(rt, sep="\t", index=False)


if __name__ == "__main__":
    main()
