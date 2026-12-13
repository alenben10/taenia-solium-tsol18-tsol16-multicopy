#!/usr/bin/env python3
"""S3-10 (round 2): host-similarity classes under E <= 1e-5 versus a database-size-independent threshold. NO new search.

What the module-09 host classes are (08_host_similarity.py, unchanged): DIAMOND --ultra-sensitive (-e 1e-3, -k 50) of the
12,356 T. solium WBPS19 proteins against the human and the pig UniProt reference proteomes (one protein per gene,
data/orthology/of_input/{hsap,sscr}.fa); per host the best hit by bit score; class of the gene = the higher of (class of
the better host by bit score, class of each host):
  no_detectable_host_homologue  no hit with E <= 1e-5 in either host
  remote_domain_level           E <= 1e-5, query coverage < 50 % or identity < 30 %
  moderate                      query coverage >= 50 % and identity >= 30 %, not high
  high_identity_full_length     identity >= 60 % and query AND subject coverage >= 70 % (and E <= 1e-5)
The E-value cut depends on the size of the searched database (DIAMOND E scales with database residues).

Sensitivity rule (the rule of workflow/10_antigen_family/39b_blast_presence_rethreshold.py, applied here to the same
host hits): E_ref = E x n_ref / n_db with n_ref = 5.5e6 residues and n_db = residues of the host proteome
(results/antigen_family/blast_presence_rethreshold_summary.tsv: hsap 11,453,412; sscr 11,678,053), present if
E_ref <= 1e-5. This is equivalent to a bit-score threshold that depends on the query length only. Identity and coverage
cut-offs are unchanged. 39b itself re-thresholds PHYLETIC PRESENCE calls (best OrthoFinder DIAMOND hit per T. solium
gene x 13 target proteomes, incl. hsap / sscr); its host rows are used here as a cross-check of the presence call.

Gene sets: the canonical permissive adhesome (results/integrated/tsol_adhesome_master.tsv, row_type adhesome_gene; 356
genes), its strict subset on the T. solium topology (in_strict == 1), the OAF unit-bearing genes (oaf_unit_bearing ==
1) and the whole gene set (12,356).
Outputs:
  results/orthology/r2_host_similarity_sensitivity.tsv   gene set x host class x rule: n, fraction, use
  results/orthology/r2_host_similarity_definition.tsv    the robust statement: definition, n tested, n high-identity
Run from the repository root:  nice -n 10 python3 workflow/09_orthology/26_r2_host_similarity_sensitivity.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
RES = R / "results/orthology"
HOSTSIM = RES / "tsol_host_similarity.tsv"
MASTER = R / "results/integrated/tsol_adhesome_master.tsv"
RT_SUM = R / "results/antigen_family/blast_presence_rethreshold_summary.tsv"
RT = R / "results/antigen_family/blast_presence_bitscore_rethreshold.tsv"
E_SIG = 1e-5
N_REF = 5.5e6
CLASSES = ["no_detectable_host_homologue", "remote_domain_level", "moderate", "high_identity_full_length"]
RANK = {c: i for i, c in enumerate(CLASSES)}
USE_CLASS = "supplementary sensitivity; depends on database size; not for the main text"
USE_ZERO = "main text: the robust statement (independent of the E-value rule)"


def host_class(pid, qcov, scov, ev):
    if not (ev <= E_SIG):
        return CLASSES[0]
    if pid >= 60 and qcov >= 70 and scov >= 70:
        return CLASSES[3]
    if qcov >= 50 and pid >= 30:
        return CLASSES[2]
    return CLASSES[1]


def classify(d, scale):
    """module-09 composite class with the E-value of each host multiplied by scale[host]."""
    per = {}
    for h in ("hsap", "sscr"):
        e = d[f"{h}_evalue"].astype(float) * scale[h]
        per[h] = [host_class(*x) for x in zip(d[f"{h}_pident"], d[f"{h}_qcov"], d[f"{h}_scov"], e)]
    hb, sb = d.hsap_bitscore.fillna(0), d.sscr_bitscore.fillna(0)
    best = np.where(hb >= sb, "hsap", "sscr")
    none = (hb == 0) & (sb == 0)
    out = []
    for i, (b, nn) in enumerate(zip(best, none)):
        cb = CLASSES[0] if nn else per[b][i]
        out.append(max((cb, per["hsap"][i], per["sscr"][i]), key=RANK.get))
    return pd.Series(out, index=d.index)


def main():
    d = pd.read_csv(HOSTSIM, sep="\t", low_memory=False)
    rs = pd.read_csv(RT_SUM, sep="\t").set_index("target_species")
    ndb = {h: float(rs.loc[h, "db_residues"]) for h in ("hsap", "sscr")}
    d["class_E1e-5_recomputed"] = classify(d, {"hsap": 1.0, "sscr": 1.0})
    if not (d["class_E1e-5_recomputed"] == d.host_similarity_class).all():
        raise SystemExit("recomputed E <= 1e-5 classes differ from tsol_host_similarity.tsv")
    d["class_fixed_ref_db"] = classify(d, {h: N_REF / ndb[h] for h in ndb})
    # cross-check of the presence call against 39b's own host rows (OrthoFinder DIAMOND, same proteomes)
    rt = pd.read_csv(RT, sep="\t", usecols=["gene_id", "target_species", "present_fixed_ref_db"])
    rt = rt[rt.target_species.isin(["hsap", "sscr"])].pivot(index="gene_id", columns="target_species",
                                                            values="present_fixed_ref_db").fillna(False)
    any39 = rt.any(axis=1).reindex(d.gene_id).fillna(False).values
    here = (d.class_fixed_ref_db != CLASSES[0]).values
    m = pd.read_csv(MASTER, sep="\t", low_memory=False)
    G = m[m.row_type == "adhesome_gene"]
    sets = {
        "genome_all_genes": set(d.gene_id),
        "adhesome_permissive_canonical": set(G.gene_id),
        "adhesome_strict_tsol_topology": set(G.gene_id[G.in_strict == 1]),
        "OAF_unit_bearing_genes": set(G.gene_id[G.oaf_unit_bearing == 1]),
    }
    rows = []
    for name, ids in sets.items():
        sub = d[d.gene_id.isin(ids)]
        if len(sub) != len(ids):
            raise SystemExit(f"{name}: {len(ids) - len(sub)} genes missing from {HOSTSIM.name}")
        for rule, col, desc in (
                ("E<=1e-5_at_host_db_size", "host_similarity_class",
                 "module-09 rule: E <= 1e-5 at the size of each host proteome (hsap 11.45 M, sscr 11.68 M residues)"),
                ("E_ref<=1e-5_fixed_5.5M_residue_db", "class_fixed_ref_db",
                 "39b rule: E x 5.5e6 / host-proteome residues <= 1e-5 (query-length-dependent bit-score threshold)")):
            vc = sub[col].value_counts()
            for c in CLASSES:
                n = int(vc.get(c, 0))
                rows.append(dict(gene_set=name, n_genes=len(sub), rule=rule, host_class=c, n=n,
                                 fraction=round(n / len(sub), 4), use=USE_ZERO if c == CLASSES[3] else USE_CLASS,
                                 rule_definition=desc))
        moved = sub[sub.host_similarity_class != sub.class_fixed_ref_db]
        rows.append(dict(gene_set=name, n_genes=len(sub), rule="change_between_rules", host_class="any", n=len(moved),
                         fraction=round(len(moved) / len(sub), 4), use=USE_CLASS,
                         rule_definition="genes whose class differs between the two rules: " +
                         ("; ".join(f"{a}->{b} {k}" for (a, b), k in
                                    moved.groupby(["host_similarity_class", "class_fixed_ref_db"]).size().items()) or "none")))
    agree = int((any39 == here).sum())
    rows.append(dict(gene_set="genome_all_genes", n_genes=len(d), rule="crosscheck_vs_39b_host_rows", host_class="present_in_any_host",
                     n=agree, fraction=round(agree / len(d), 4), use="method check",
                     rule_definition="genes whose fixed-database host presence call here equals 39b's (OrthoFinder DIAMOND "
                     "hits, present_fixed_ref_db for hsap or sscr); differences come from the two DIAMOND runs, not the rule"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "r2_host_similarity_sensitivity.tsv", sep="\t", index=False)
    a = d[d.gene_id.isin(sets["adhesome_permissive_canonical"])]
    hi = a[(a.host_pident >= 60) & (a.host_qcov >= 70) & (a.host_scov >= 70)]
    perhost = sum(int(((a[f"{h}_pident"] >= 60) & (a[f"{h}_qcov"] >= 70) & (a[f"{h}_scov"] >= 70)).sum()) for h in ("hsap", "sscr"))
    seg = int(a.flag_high_identity_segment.astype(str).eq("True").sum())
    D = pd.DataFrame([dict(
        statement="no adhesion-domain gene has high identity to a host protein over its full length",
        n_genes_tested=len(a), n_high_identity_full_length=int((a.host_similarity_class == CLASSES[3]).sum()),
        n_high_identity_full_length_any_evalue=len(hi), n_high_identity_full_length_either_host_any_evalue=perhost,
        n_high_identity_full_length_fixed_ref_db=int((a.class_fixed_ref_db == CLASSES[3]).sum()),
        n_high_identity_segment_not_full_length=seg,
        max_identity_among_hits_E1e5=float(a.loc[a.host_evalue.astype(float) <= E_SIG, "host_pident"].max()),
        definition=("identity >= 60 % AND query coverage >= 70 % AND subject coverage >= 70 % of the best DIAMOND "
                    "--ultra-sensitive hit (E <= 1e-5) in the human or the pig UniProt reference proteome (one protein per "
                    "gene), checked for each host separately and for the better host by bit score"),
        gene_set="canonical permissive adhesome (results/integrated/tsol_adhesome_master.tsv, row_type adhesome_gene)",
        hosts="Homo sapiens, Sus scrofa", source=str(HOSTSIM.relative_to(R)),
        segment_flag_definition="identity >= 60 % over >= 50 aligned residues (E <= 1e-5) but not full length")])
    D.to_csv(RES / "r2_host_similarity_definition.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
