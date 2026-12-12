#!/usr/bin/env python3
"""Host-similarity classes (task 3), independent of orthogroup inference.

Input: data/orthology/host_besthits.tsv (05_host_besthits.py), data/orthology/host_kmers.tsv
(03_host_kmers.py). Output: results/orthology/tsol_host_similarity.tsv and
results/orthology/host_similarity_distribution.tsv (data behind the identity figure).

host_similarity_class (computed on the better of the human and pig best hits, by bit score;
per-host classes are also given). Cut-offs were chosen after inspecting the observed
distribution (see SUMMARY.md / host_identity figure): among T. solium genes with a host hit at
E <= 1e-5 the best-hit identity is unimodal (median ~39 %, upper quartile ~50 %), with a tail
above 60 %; query coverage is bimodal-ish with a mode at > 90 % and a long low-coverage
shoulder (partial, domain-level hits).
  no_detectable_host_homologue  no hit with E <= 1e-5 in either host (DIAMOND --ultra-sensitive)
  remote_domain_level           hit E <= 1e-5 but query coverage < 50 % or identity < 30 %
  moderate                      query coverage >= 50 % and identity >= 30 %, not 'high'
  high_identity_full_length     identity >= 60 % and query AND subject coverage >= 70 %
Flags: weak_hit_only (only hits with 1e-5 < E <= 1e-3), high_identity_segment
(identity >= 60 % over >= 50 aligned residues but not full-length).
The shared-peptide columns are a CRUDE HEURISTIC for possible cross-reactivity / mimicry
(identical 8/9-mers, longest identical stretch); they are not epitope predictions.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthlib import REPO, RES

E_SIG = 1e-5
CLASSES = ["no_detectable_host_homologue", "remote_domain_level", "moderate",
           "high_identity_full_length"]


def host_class(pid, qcov, scov, ev):
    if not (ev <= E_SIG):
        return CLASSES[0]
    if pid >= 60 and qcov >= 70 and scov >= 70:
        return CLASSES[3]
    if qcov >= 50 and pid >= 30:
        return CLASSES[2]
    return CLASSES[1]


def main():
    b = pd.read_csv(REPO / "data/orthology/host_besthits.tsv", sep="\t")
    k = pd.read_csv(REPO / "data/orthology/host_kmers.tsv", sep="\t", keep_default_na=False)
    d = b.merge(k, on="gene_id", how="left")
    for h in ("hsap", "sscr"):
        # reciprocal-best-hit only counted between significant (E <= 1e-5) hits
        d[f"{h}_rbh"] = d[f"{h}_rbh"].astype(bool) & (d[f"{h}_evalue"] <= E_SIG)
        d[f"{h}_class"] = [host_class(*x) for x in
                           zip(d[f"{h}_pident"], d[f"{h}_qcov"], d[f"{h}_scov"], d[f"{h}_evalue"])]
    hb = d.hsap_bitscore.fillna(0)
    sb = d.sscr_bitscore.fillna(0)
    best = np.where(hb >= sb, "hsap", "sscr")
    d["best_host"] = np.where((hb == 0) & (sb == 0), "", best)
    for c in ("best_hit_acc", "best_hit_symbol", "best_hit_name", "pident", "aln_len", "qcov",
              "scov", "bitscore", "evalue", "rbh"):
        d[f"host_{c}"] = np.where(d.best_host == "hsap", d[f"hsap_{c}"],
                                  np.where(d.best_host == "sscr", d[f"sscr_{c}"], None))
    d["host_similarity_class"] = [
        host_class(p, q, s, e) if bh else CLASSES[0]
        for p, q, s, e, bh in zip(d.host_pident, d.host_qcov, d.host_scov, d.host_evalue, d.best_host)]
    # if either host individually reaches a higher class, take the higher one
    rank = {c: i for i, c in enumerate(CLASSES)}
    d["host_similarity_class"] = [max((a, x, y), key=rank.get) for a, x, y in
                                  zip(d.host_similarity_class, d.hsap_class, d.sscr_class)]
    ev = d[["hsap_evalue", "sscr_evalue"]].min(axis=1)
    d["flag_weak_hit_only"] = (ev > E_SIG) & (ev <= 1e-3)
    seg = False
    for h in ("hsap", "sscr"):
        seg = seg | ((d[f"{h}_pident"] >= 60) & (d[f"{h}_aln_len"] >= 50) & (d[f"{h}_evalue"] <= E_SIG))
    d["flag_high_identity_segment"] = seg & (d.host_similarity_class != CLASSES[3])
    d["rbh_any_host"] = d.hsap_rbh.astype(bool) | d.sscr_rbh.astype(bool)
    for h in ("hsap", "sscr"):
        d[f"{h}_longest_exact"] = pd.to_numeric(d[f"{h}_longest_exact"])
    d["max_shared_9mers_complex"] = d[["hsap_n_shared_9mers_complex", "sscr_n_shared_9mers_complex"]].max(axis=1)
    d["max_longest_exact"] = d[["hsap_longest_exact", "sscr_longest_exact"]].max(axis=1)
    d["max_aln_1mm_window"] = d[["hsap_aln_longest_1mm_window", "sscr_aln_longest_1mm_window"]].max(axis=1)
    # thresholds from the composition-shuffled null (03_host_kmers.py --shuffle): the longest
    # identical stretch never exceeded 12 aa and shared complex 9-mers never exceeded 5 in the
    # shuffled proteome, so >= 13 aa / >= 6 complex 9-mers is "beyond chance" for this proteome
    nullp = REPO / "data/orthology/host_kmers_shuffled_null.tsv"
    if nullp.exists():
        nl = pd.read_csv(nullp, sep="\t", keep_default_na=False)
        null_exact = int(nl[["hsap_longest_exact", "sscr_longest_exact"]].max().max())
        null_9 = int(nl[["hsap_n_shared_9mers_complex", "sscr_n_shared_9mers_complex"]].max().max())
    else:
        null_exact, null_9 = 12, 5
    d["peptide_sharing_beyond_null"] = (d.max_longest_exact > null_exact) | (d.max_shared_9mers_complex > null_9)
    print("null maxima", null_exact, null_9, file=sys.stderr)
    lead = ["gene_id", "host_similarity_class", "best_host", "host_best_hit_acc", "host_best_hit_symbol",
            "host_best_hit_name", "host_pident", "host_aln_len", "host_qcov", "host_scov",
            "host_bitscore", "host_evalue", "host_rbh", "rbh_any_host", "flag_weak_hit_only",
            "flag_high_identity_segment", "max_shared_9mers_complex", "max_longest_exact",
            "max_aln_1mm_window", "peptide_sharing_beyond_null"]
    d = d[lead + [c for c in d.columns if c not in lead]]
    d.to_csv(RES / "tsol_host_similarity.tsv", sep="\t", index=False)
    # distribution table (data for the identity figure)
    s = d[d.host_evalue.astype(float) <= E_SIG]
    dist = pd.DataFrame({"gene_id": s.gene_id, "pident": s.host_pident.astype(float),
                         "qcov": s.host_qcov.astype(float), "scov": s.host_scov.astype(float),
                         "host_similarity_class": s.host_similarity_class})
    dist.to_csv(RES / "host_similarity_distribution.tsv", sep="\t", index=False)
    print(d.host_similarity_class.value_counts(), file=sys.stderr)
    print("weak only", d.flag_weak_hit_only.sum(), "segment", d.flag_high_identity_segment.sum(),
          file=sys.stderr)


if __name__ == "__main__":
    main()
