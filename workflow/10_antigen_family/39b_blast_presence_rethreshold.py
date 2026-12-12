#!/usr/bin/env python3
"""R3-06 hand-over: database-size-independent re-threshold of the module-09 DIAMOND presence calls.

Module 09 (workflow/09_orthology/07b_blast_presence.py; NOT edited, read only) calls a T. solium gene
"present" in species X when its best OrthoFinder DIAMOND hit (--ultra-sensitive, BLOSUM62 11/1, -e 0.001,
no --dbsize) against X's proteome has E <= 1e-5. DIAMOND E-values scale with the size of the searched
database (residues of X's proteome), so the same bit score gives different calls in different species.

Here, for every T. solium query x target species (Blast13_<i>.txt.gz of the OrthoFinder WorkingDirectory):
  * best hit by bit score, its E-value and the original call (E <= 1e-5 at that species' database size);
  * the empirical E-value model is checked on best hits with 1e-10 < E <= 1e-3: log2(E) = log2(m * n) - bits + c,
    m = query length, n = residues in the target database (Species<i>.fa); offset c (median, IQR) is reported;
  * the database-size-independent call: E_ref = E_orig * n_ref / n  (n_ref = 5.5e6 residues, a fixed
    reference ~ a 12,000-protein cestode proteome; equivalent to a bit-score threshold
    bits >= log2(m * n_ref / 1e-5) + c that depends on the query length only), present if E_ref <= 1e-5.
  Rows absent from the DIAMOND files (E > 1e-3) stay absent under both rules (n / n_ref <= 4.5 for every
  database here, so E_ref > 2e-4).
Outputs: results/antigen_family/blast_presence_bitscore_rethreshold.tsv
         results/antigen_family/blast_presence_rethreshold_summary.tsv
Run:  nice -n 10 python3 -I workflow/10_antigen_family/39b_blast_presence_rethreshold.py
"""
import gzip, importlib, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, RES = C.ROOT, C.RES
WD = ROOT / "data/orthology/orthofinder/run/Results_ultrasens/WorkingDirectory"
E = 1e-5
N_REF = 5.5e6


def main():
    sp = {}
    for l in open(WD / "SpeciesIDs.txt"):
        i, f = l.strip().split(": ")[:2]
        sp[f.replace(".fa", "")] = i
    sid = {}
    for l in open(WD / "SequenceIDs.txt"):
        k, v = l.rstrip("\n").split(": ", 1)
        sid[k] = v.split()[0]
    t = sp["tsol_wbps"]
    qlen = {k: len(v) for k, v in C.read_fasta(WD / f"Species{t}.fa").items()}
    dbn = {s: sum(len(v) for v in C.read_fasta(WD / f"Species{i}.fa").values()) for s, i in sp.items()}
    rows, fit = [], []
    for s, i in sp.items():
        if s == "tsol_wbps":
            continue
        best = {}
        with gzip.open(WD / f"Blast{t}_{i}.txt.gz", "rt") as fh:
            for l in fh:
                f = l.rstrip("\n").split("\t")
                q, ev, bs = f[0], float(f[10]), float(f[11])
                if q not in best or bs > best[q][1]:
                    best[q] = (ev, bs, sid[f[1]])
        for q, (ev, bs, hit) in best.items():
            if 1e-10 < ev <= 1e-3:  # near the decision boundary (very small E-values are rounded/underflow)
                fit.append(dict(species=s, c=np.log2(ev) - np.log2(qlen[q] * dbn[s]) + bs))
            rows.append(dict(gene_id=sid[q].split("|", 1)[1], target_species=s, query_len=qlen[q], db_residues=dbn[s],
                             best_hit=hit, best_bits=bs, best_evalue=ev))
    D = pd.DataFrame(rows)
    Fi = pd.DataFrame(fit)
    cs = Fi.groupby("species").c.median()
    print("E-value model offset c (log2 units), median per species:", cs.round(3).to_dict(),
          "IQR all:", np.percentile(Fi.c, [25, 75]).round(3), "n =", len(Fi))
    # complete gene x species grid (absent = no DIAMOND row at E <= 1e-3)
    genes = [v.split("|", 1)[1] for k, v in sid.items() if k.startswith(f"{t}_")]
    grid = pd.MultiIndex.from_product([genes, [s for s in sp if s != "tsol_wbps"]], names=["gene_id", "target_species"])
    D = D.set_index(["gene_id", "target_species"]).reindex(grid).reset_index()
    D["db_residues"] = D.target_species.map(dbn)
    D["query_len"] = D.gene_id.map({v.split("|", 1)[1]: qlen[k] for k, v in sid.items() if k in qlen})
    D["present_original_E1e-5"] = D.best_evalue <= E
    D["evalue_at_ref_db"] = D.best_evalue * N_REF / D.db_residues
    c = float(np.median(Fi.c))
    D["bits_threshold_ref_db"] = (np.log2(D.query_len * N_REF / E) + c).round(2)
    D["present_fixed_ref_db"] = D.evalue_at_ref_db <= E
    D["call_change"] = np.select([D["present_original_E1e-5"] & ~D.present_fixed_ref_db,
                                  ~D["present_original_E1e-5"] & D.present_fixed_ref_db], ["present_to_absent", "absent_to_present"], "unchanged")
    D["reference_db_residues"] = N_REF
    D.to_csv(RES / "blast_presence_bitscore_rethreshold.tsv", sep="\t", index=False, na_rep="NA")
    # check against the module-09 table
    m9 = pd.read_csv(ROOT / "data/orthology/tsol_blast_presence.tsv", sep="\t").set_index("gene_id")
    chk = [(r.gene_id, r.target_species, r["present_original_E1e-5"], m9.at[r.gene_id, f"blast_bits_{r.target_species}"] > 0)
           for _, r in D.sample(5000, random_state=1).iterrows() if r.gene_id in m9.index]
    agree = np.mean([a == b for _, _, a, b in chk])
    print("agreement of original calls with data/orthology/tsol_blast_presence.tsv (5,000 random cells):", round(agree, 4))
    U = pd.read_csv(RES / "family_union_genes.tsv", sep="\t")
    union = set(U[U.tag == "tsol_wbps"].gene_id)
    S = []
    for s, g in D.groupby("target_species"):
        pa, ap = g[g.call_change == "present_to_absent"], g[g.call_change == "absent_to_present"]
        S.append(dict(target_species=s, db_residues=dbn[s], db_over_ref=round(dbn[s] / N_REF, 3),
                      evalue_model_offset_c_log2=round(cs.get(s, np.nan), 3), n_genes=len(g),
                      n_present_original=int(g["present_original_E1e-5"].sum()), n_present_fixed=int(g.present_fixed_ref_db.sum()),
                      n_present_to_absent=len(pa), n_absent_to_present=len(ap),
                      union_family_genes_present_to_absent=";".join(sorted(set(pa.gene_id) & union)) or "none",
                      union_family_genes_absent_to_present=";".join(sorted(set(ap.gene_id) & union)) or "none"))
    S = pd.DataFrame(S)
    S.to_csv(RES / "blast_presence_rethreshold_summary.tsv", sep="\t", index=False)
    print(S.drop(columns=["union_family_genes_present_to_absent", "union_family_genes_absent_to_present"]).to_string())
    print(S[["target_species", "union_family_genes_present_to_absent", "union_family_genes_absent_to_present"]].to_string())


if __name__ == "__main__":
    main()
