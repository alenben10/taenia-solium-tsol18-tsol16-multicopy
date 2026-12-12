#!/usr/bin/env python3
"""R1-03 (d): simulated divergence. Family FnIII units and full-length seed proteins are evolved in
silico along a single branch of length t (expected substitutions per site) and searched with the
production profiles (and, for units, with the leave-one-type-out unit model of their own type).

Model: LG (PAML lg.dat) + discrete gamma (alpha = 1, 4 equal-probability categories; each site draws
one category), substitution probabilities P(t r) by matrix exponentiation (eigendecomposition);
indels: Poisson number of events with rate 0.03 per site per unit t (insertions and deletions equally
likely, geometric length mean 2, inserted residues drawn from the LG frequencies). Fixed seed
(C.SEED); replicates: 5 per unit and distance, 3 per protein and distance.
Distances t: 0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0.
Identity of each simulated sequence to its ancestor = identical / homologous (aligned) positions,
tracked through the simulation (no re-alignment).
Positive control for scale: 60 human generic FnIII units (Pfam fn3 domains of the human background
proteins of rbh_ref.fa, i-E < 1e-3, random sample with the fixed seed) searched with Pfam fn3.
Searches: hmmsearch, fixed -Z/--domZ 12000, default filters, reporting E <= 1000.
Outputs: data/antigen_family/r1_recall/sim/{sim_units.fa, sim_proteins.fa, sim_scores.tsv}
         results/antigen_family/recall_simulated_divergence.tsv
Run:  nice -n 10 python3 -I workflow/10_antigen_family/34_simulate_divergence.py
"""
import collections, importlib, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, S, RES, RW = C.ROOT, C.PROF, C.SRCH, C.RES, C.RW
O = RW / "sim"; O.mkdir(parents=True, exist_ok=True)
TS = [0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]
INDEL = 0.03
ALPHA = 1.0


class Sim:
    def __init__(self, rng):
        self.lg = C.LG(alpha=ALPHA, ncat=4)
        self.rng = rng
        self.cache = {}
        self.idx = {c: i for i, c in enumerate(C.AA)}

    def Pcat(self, t):
        if t not in self.cache:
            self.cache[t] = [self.lg.P(t * r) for r in self.lg.rates]
        return self.cache[t]

    def evolve(self, seq, t):
        rng = self.rng
        seq = C.clean(seq)
        Ps = self.Pcat(t)
        cats = rng.integers(0, len(Ps), len(seq))
        out = []  # (residue, ancestral index or -1)
        for i, (a, k) in enumerate(zip(seq, cats)):
            if a not in self.idx:
                out.append((a, i)); continue
            p = Ps[k][self.idx[a]]
            out.append((C.AA[rng.choice(20, p=p / p.sum())], i))
        # indels
        n_ev = rng.poisson(INDEL * t * len(seq))
        for _ in range(n_ev):
            ln = int(rng.geometric(0.5))
            pos = int(rng.integers(0, max(1, len(out))))
            if rng.random() < 0.5:
                ins = [(C.AA[rng.choice(20, p=self.lg.pi)], -1) for _ in range(ln)]
                out = out[:pos] + ins + out[pos:]
            else:
                out = out[:pos] + out[pos + ln:]
        s = "".join(x for x, _ in out)
        hom = [(x, seq[j]) for x, j in out if j >= 0]
        ident = sum(1 for x, y in hom if x == y) / len(hom) if hom else 0.0
        return s, ident, len(hom)


def main():
    rng = np.random.default_rng(C.SEED)
    sim = Sim(rng)
    seedtab = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    acc_type = dict(zip(seedtab.accession, seedtab.seed_subfamily.map(C.SUB2TYPE)))
    units = C.read_fasta(P / "OAF_FN3.domains.fa")
    useq = C.read_fasta(P / "family_uniprot.fa")
    prot = collections.OrderedDict()
    for s in C.ALL_SUBS:
        for a in C.read_fasta(P / f"{s}.seed.fa"):
            prot[a] = useq[a]
    # human generic FnIII units (positive control)
    ref = C.read_fasta(S / "rbh_ref.fa")
    hs = {k: v for k, v in ref.items() if k.startswith("BG|hsap|")}
    C.write_fasta(hs, O / "hsap_bg.fa")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/hsap_bg_fn3.domtbl {P}/pfam_fn3.hmm {O}/hsap_bg.fa")
    hu = []
    for r in C.domtbl(O / "hsap_bg_fn3.domtbl"):
        if r["iE"] < 1e-3:
            s = hs[r["target"]]; a5, b5 = max(1, r["env_from"] - 5), min(len(s), r["env_to"] + 5)
            hu.append((f"{r['target']}/{a5}-{b5}", s[a5 - 1:b5]))
    pick = rng.choice(len(hu), size=min(60, len(hu)), replace=False)
    hu = collections.OrderedDict(hu[i] for i in sorted(pick))

    meta, simU, simP = {}, collections.OrderedDict(), collections.OrderedDict()
    for kind, src, reps, store in (("unit", units, 5, simU), ("protein", prot, 3, simP), ("generic_unit", hu, 5, simU)):
        for k, s in src.items():
            ty = "generic_FnIII_human" if kind == "generic_unit" else acc_type[k.split("/")[0]]
            for t in TS:
                for r in range(reps if t > 0 else 1):
                    ns, ident, nh = sim.evolve(s, t) if t > 0 else (C.clean(s), 1.0, len(s))
                    sid = f"sim{len(meta):06d}"
                    store[sid] = ns
                    meta[sid] = dict(sim_id=sid, kind=kind, ancestor=k, type=ty, t=t, replicate=r,
                                     identity_to_ancestor=round(100 * ident, 2), homologous_sites=nh, length=len(ns))
    C.write_fasta(simU, O / "sim_units.fa"); C.write_fasta(simP, O / "sim_proteins.fa")
    hm = [P / "OAF_FN3.hmm"] + [P / f"{s}.hmm" for s in C.ALL_SUBS] + [P / "pfam_fn3.hmm"] + \
         [RW / f"models/FN3__LOTO_{t}.hmm" for t in C.TYPES]
    C.sh(f"cat {' '.join(map(str, hm))} > {O}/sim_models.hmm")
    for f in ("sim_units", "sim_proteins"):
        C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/{f}.domtbl {O}/sim_models.hmm {O}/{f}.fa")
    D = pd.DataFrame(C.domtbl(O / "sim_units.domtbl") + C.domtbl(O / "sim_proteins.domtbl"))
    dom = D.groupby(["target", "model"]).dbits.max().unstack()
    seqb = D.drop_duplicates(["target", "model"]).pivot(index="target", columns="model", values="bits")
    seqE = D.drop_duplicates(["target", "model"]).pivot(index="target", columns="model", values="E")
    M = pd.DataFrame(meta.values()).set_index("sim_id")
    M["domain_hmm_bits"] = dom.get("OAF_FN3").reindex(M.index)
    M["pfam_fn3_bits"] = dom.get("fn3").reindex(M.index)
    M["pertype_dom_bits"] = dom[[s for s in C.ALL_SUBS if s in dom]].max(axis=1).reindex(M.index)
    M["pertype_seq_bits"] = seqb[[s for s in C.ALL_SUBS if s in seqb]].max(axis=1).reindex(M.index)
    M["pertype_seq_E"] = seqE[[s for s in C.ALL_SUBS if s in seqE]].min(axis=1).reindex(M.index)
    M["any_hmm_dom_bits"] = M[["domain_hmm_bits", "pertype_dom_bits"]].max(axis=1)
    M["loto_domain_hmm_bits"] = [dom.at[i, f"FN3__LOTO_{ty}"] if i in dom.index and f"FN3__LOTO_{ty}" in dom and ty in C.TYPES else np.nan
                                 for i, ty in zip(M.index, M.type)]
    M.reset_index().to_csv(O / "sim_scores.tsv", sep="\t", index=False, na_rep="NA")
    modes = [("domain_hmm", "domain_hmm_bits"), ("pertype_hmm_dom", "pertype_dom_bits"), ("pertype_hmm_seq", "pertype_seq_bits"),
             ("any_hmm_dom", "any_hmm_dom_bits"), ("loto_domain_hmm", "loto_domain_hmm_bits"), ("pfam_fn3_generic", "pfam_fn3_bits")]
    rec = []
    for (kind, ty, t), g in list(M.groupby(["kind", "type", "t"])) + \
            [((k, "all_OAF_core", t), g) for (k, t), g in M[M.type.isin(["18K", "16K", "45W_Tso31", "EG95", "oncB"])].groupby(["kind", "t"])]:
        base = dict(sequence_kind=kind, type=ty, subs_per_site=t, n=len(g), n_ancestors=g.ancestor.nunique(),
                    mean_identity=round(g.identity_to_ancestor.mean(), 2), median_identity=g.identity_to_ancestor.median())
        for mode, col in modes:
            if mode == "loto_domain_hmm" and ty not in C.TYPES:
                continue
            for th in C.BIT_GRID:
                k = int((g[col].fillna(-np.inf) >= th).sum())
                rec.append(dict(base, search_mode=mode, model_set="leave_one_type_out" if mode.startswith("loto") else "production",
                                threshold_kind="bits", threshold=th, n_detected=k, recall=round(k / len(g), 4),
                                median_bits=g[col].median()))
        k = int((g.pertype_seq_E.fillna(np.inf) <= C.PROD_E).sum())
        rec.append(dict(base, search_mode="pertype_hmm_seq", model_set="production", threshold_kind="E_fixedZ12000",
                        threshold=C.PROD_E, n_detected=k, recall=round(k / len(g), 4), median_bits=g.pertype_seq_bits.median()))
    R = pd.DataFrame(rec)
    R.to_csv(RES / "recall_simulated_divergence.tsv", sep="\t", index=False, na_rep="NA")
    x = R[(R.threshold == 20) & (R.search_mode.isin(["domain_hmm", "pfam_fn3_generic", "loto_domain_hmm"]))]
    print(x.pivot_table(index=["sequence_kind", "type", "search_mode"], columns="subs_per_site", values="recall").round(2).to_string())


if __name__ == "__main__":
    main()
