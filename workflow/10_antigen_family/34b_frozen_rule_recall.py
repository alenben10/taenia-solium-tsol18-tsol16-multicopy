#!/usr/bin/env python3
"""Phase 2b item 3: recall and detection limit UNDER THE FROZEN RULE (22_classify_units.py, unmodified; its
functions are imported, not copied, so the decision logic is the frozen one).

(0) Verification: unit calls of the 15 production proteomes are recomputed from their cached phmmer tables
    (data/antigen_family/r1/classify/<tag>.work/units_vs_ref.tbl) with the imported class_scores/call_units
    and the unmodified reference; must equal the production unit_class (reported).
(a) Simulation: ancestors = frozen reference units of each MCL I=4.0 OAF sub-cluster (18K, 16K, 45W_d1,
    45W_d2+Tso31, EG95+oncB) and of the oncA_like class, up to 10 per type (fixed seed), plus 10 human generic FnIII
    units; each evolved with the LG+G4 / indel model of 34_simulate_divergence.py to t = 0-5 substitutions/site,
    4 replicates per distance (<= 40 units per type x distance), and run through the full classifier (unit
    detection + classification; tag 'sim' = no same-species exclusion; at t > 0 the ancestor stays in the
    reference, i.e. 'distance from a known member', as in 34_). Outcome per simulated unit: OAF / oncA_like / generic_FnIII /
    unassigned (top class family = FnIII_ambiguous-like, or not) / no_unit_detected; recall = unit called OAF
    (oncA type: oncA_like). 90 % / 50 % points by linear interpolation.
(b) Leave-one-TYPE-out / leave-one-GENUS-out: held-out = reference OAF units of one MCL I=4.0 sub-cluster
    (Step-2 clustering, results/antigen_family/fn3_unit_clusters.tsv): 18K = cluster 14, 16K = 27,
    45W_d1 = 11, 45W_d2+Tso31 = 4, EG95+oncB = 3 (labelled by the named prototypes they contain; OAF units in
    other small clusters stay in the reference); plus all oncA_like reference units. They are removed from the
    reference and re-classified (phmmer vs the reference, same settings; production exclusions: self,
    identical sequences, same species). LOGO: every reference unit (all classes) of Taenia / Echinococcus /
    Hydatigera removed; held-out = that genus' OAF and oncA_like units.
(c) Predicted recall at the expected orthologue distance (35_divergence_reference.py, within-genus orthologue
    rate) from the frozen-rule simulation curves.
(d) False positives: reversed and shuffled (1 shuffle, seed) OAF and oncA reference units, and the 2,194 generic
    FnIII units of the non-cestode background (r1_recall/targets/refU.fa BGU) through the full classifier.
Outputs: data/antigen_family/r1_recall/frozen/{frozen_rule_rows.tsv, sim_calls.tsv, leave_out_calls.tsv,
         fp_calls.tsv, verification.tsv}; frozen_rule_rows.tsv is merged into results/antigen_family/detection_limit.tsv
         by 36_detection_limit.py.
Run:  nice -n 10 python3 -I workflow/10_antigen_family/34b_frozen_rule_recall.py [--cpu 1]
"""
import argparse, collections, hashlib, importlib, importlib.util, random, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, RES, RW = C.ROOT, C.RES, C.RW
spec = importlib.util.spec_from_file_location("cls22", Path(__file__).resolve().parent / "22_classify_units.py")
K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K)
O = RW / "frozen"; O.mkdir(parents=True, exist_ok=True)
MCL4 = {14: "18K", 27: "16K", 11: "45W_d1", 4: "45W_d2+Tso31", 3: "EG95+oncB"}
SIMTYPE = {"18K": "18K", "16K": "16K", "45W_Tso31": "45W_Tso31", "EG95": "EG95", "oncB": "oncB", "oncA": "oncA",
           "generic_FnIII_human": "generic_FnIII_human"}
PROD_TAGS = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor", "sman", "smed", "mlig", "hsap", "sscr"]


def crossing(t, r, level):
    t, r = np.asarray(t, float), np.asarray(r, float)
    if r[0] < level:
        return 0.0
    for i in range(1, len(t)):
        if r[i] < level <= r[i - 1]:
            return t[i - 1] + (r[i - 1] - level) / (r[i - 1] - r[i]) * (t[i] - t[i - 1])
    return np.inf


def calls_from_hits(hits, units, lab, sp_of_unit, R):
    B, H = K.class_scores(hits, units, lab, True, sp_of_unit)
    cls, top, best, marg, sub = K.call_units(B, R)
    G, _ = K.group_scores(B)
    return pd.DataFrame({"unit_id": units.unit_id.values, "call": cls.values, "top_class": top.values, "best_bits": best.values,
                         "margin": marg.values, "OAF_bits": G["OAF"].values, "oncA_like_bits": G["oncA_like"].values,
                         "generic_bits": G["generic_FnIII"].values})


def verify(R, lab):
    rows = []
    for t in PROD_TAGS:
        u = K.R1 / "classify" / f"{t}.units.tsv"
        h = K.R1 / "classify" / f"{t}.work" / "units_vs_ref.tbl"
        if not (u.exists() and h.exists()):
            continue
        U = pd.read_csv(u, sep="\t")
        hits = K.phmmer_units(None, None, h, "1", R)
        sp = K.SPECIES.get(t)
        X = calls_from_hits(hits, U, lab, {x: sp for x in U.unit_id}, R)
        same = (X.call.values == U.unit_class.values)
        rows.append(dict(tag=t, n_units=len(U), n_identical_calls=int(same.sum()), n_different=int((~same).sum())))
    V = pd.DataFrame(rows); V.to_csv(O / "verification.tsv", sep="\t", index=False)
    print(V.to_string(), flush=True)
    return V


def run_classifier(fa, name, cpu):
    out = O / name
    if not Path(str(out) + ".units.tsv").exists():
        K.classify(fa, "sim" if name.startswith("sim") else "fpcheck", out, cpu, None)
    return pd.read_csv(str(out) + ".units.tsv", sep="\t"), pd.read_csv(str(out) + ".proteins.tsv", sep="\t")


def per_sequence_outcome(U, ids):
    """one outcome per input sequence: the best-scoring unit's call (OAF > oncA_like > generic > unassigned)"""
    rank = {"OAF": 0, "oncA_like": 1, "generic_FnIII": 2, "unassigned": 3}
    out = {}
    for p, g in U.groupby("protein"):
        g = g.assign(r=g.unit_class.map(rank)).sort_values(["r", "best_bits"], ascending=[True, False])
        x = g.iloc[0]
        lab = x.unit_class
        if lab == "unassigned":
            lab = "unassigned_family_top" if x.top_class in ("OAF", "oncA_like") else "unassigned_generic_top"
        out[p] = (lab, x.class_OAF_bits, x.class_oncA_like_bits, x.class_generic_FnIII_bits, x.unit_coverage)
    return {i: out.get(i, ("no_unit_detected", 0.0, 0.0, 0.0, np.nan)) for i in ids}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cpu", default="1"); a = ap.parse_args()
    R = K.rule(); lab = K.load_reference()
    rows = []
    V = verify(R, lab)
    # ---------------- (a) simulation ----------------
    # ancestors = frozen reference units of each MCL I=4.0 OAF sub-cluster (as in (b)) and the oncA_like
    # reference units; up to 10 ancestors per type (fixed seed) x 4 replicates per distance -> <= 40 units per
    # type x distance; human generic FnIII units (34_*) as the generic control. LG+G4 + low indel rate of 34_.
    S34 = importlib.import_module("34_simulate_divergence")
    cl = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t", usecols=["unit_id", "mcl_I4.0"])
    labx = lab.merge(cl.rename(columns={"unit_id": "ref_unit"}), on="ref_unit", how="left")
    labx["loo_type"] = np.where(labx.ref_subclass == "OAF", labx["mcl_I4.0"].map(MCL4).fillna("OAF_other"),
                                np.where(labx.ref_subclass.str.startswith("oncA"), "oncA_like", "generic"))
    rseq0 = C.read_fasta(K.REF_DIR / "reference_units.faa")
    rng = np.random.default_rng(C.SEED)
    sim = S34.Sim(np.random.default_rng(C.SEED + 1))
    anc = {}
    for ty in list(MCL4.values()) + ["oncA_like"]:
        ids = sorted(labx[labx.loo_type == ty].drop_duplicates("ref_seq_md5").ref_unit)
        anc[ty] = list(rng.choice(ids, min(10, len(ids)), replace=False))
    hu = C.read_fasta(RW / "sim/hsap_bg.fa")
    hsu = [l for l in pd.read_csv(RW / "sim/sim_scores.tsv", sep="\t").query("kind == 'generic_unit'").ancestor.unique()]
    gen_units = {}
    for k in hsu:  # human generic units (key protein/a-b) re-excised from the background proteins
        prot, ab = k.rsplit("/", 1); a_, b_ = map(int, ab.split("-"))
        gen_units[k] = hu[prot][a_ - 1:b_]
    anc["generic_FnIII_human"] = list(rng.choice(sorted(gen_units), min(10, len(gen_units)), replace=False))
    meta, seqs_ = [], {}
    for ty, ids in anc.items():
        for k in ids:
            s0 = gen_units[k] if ty == "generic_FnIII_human" else rseq0[k]
            for t in S34.TS:
                for rep in range(4 if t > 0 else 1):
                    ns, ident, nh = sim.evolve(s0, t) if t > 0 else (C.clean(s0), 1.0, len(s0))
                    sid = f"fz{len(meta):06d}"
                    seqs_[sid] = ns
                    meta.append(dict(sim_id=sid, type=ty, ancestor=k, t=t, replicate=rep, identity_to_ancestor=round(100 * ident, 2)))
    S = pd.DataFrame(meta)
    C.write_fasta(seqs_, O / "sim_frozen_input.fa")
    U, P = run_classifier(O / "sim_frozen_input.fa", "sim_frozen", a.cpu)
    oc = per_sequence_outcome(U, list(S.sim_id))
    S["outcome"] = S.sim_id.map(lambda k: oc[k][0]); S["OAF_bits"] = S.sim_id.map(lambda k: oc[k][1])
    S["oncA_like_bits"] = S.sim_id.map(lambda k: oc[k][2]); S["generic_bits"] = S.sim_id.map(lambda k: oc[k][3])
    S["unit_coverage"] = S.sim_id.map(lambda k: oc[k][4])
    S["hit"] = np.where(S.type == "oncA_like", S.outcome == "oncA_like", S.outcome == "OAF")
    S.to_csv(O / "sim_calls.tsv", sep="\t", index=False, na_rep="NA")
    core = S[S.type.isin(list(MCL4.values()))].assign(type="all_OAF_core")
    curves = {}
    for ty, g in pd.concat([S, core]).groupby("type"):
        c = g.groupby("t").agg(n=("hit", "size"), recall=("hit", "mean"), mean_identity=("identity_to_ancestor", "mean"))
        fr = g.groupby("t").outcome.value_counts(normalize=True).unstack(fill_value=0)
        curves[ty] = c
        t90, t50 = crossing(c.index, c.recall, 0.9), crossing(c.index, c.recall, 0.5)
        idt = lambda x: float(np.interp(x, c.index, c.mean_identity)) if np.isfinite(x) else np.nan
        for t_, r_ in c.iterrows():
            rows.append(dict(source="frozen_rule_simulation", level="unit", type=ty, search_mode="frozen_rule_unit_call",
                             threshold_kind="frozen_rule", threshold=np.nan, subs_per_site=t_, n=int(r_.n), recall=round(r_.recall, 4),
                             mean_identity=round(r_.mean_identity, 2),
                             **{f"frac_{k}": round(float(fr.loc[t_].get(k, 0)), 4) for k in
                                ["OAF", "oncA_like", "generic_FnIII", "unassigned_family_top", "unassigned_generic_top", "no_unit_detected"]}))
        rows.append(dict(source="frozen_rule_simulation_limits", level="unit", type=ty, search_mode="frozen_rule_unit_call",
                         threshold_kind="frozen_rule", n=int(c.n.sum()),
                         subs_per_site_at_recall90=round(t90, 3) if np.isfinite(t90) else ">5",
                         subs_per_site_at_recall50=round(t50, 3) if np.isfinite(t50) else ">5",
                         identity_at_recall90=round(idt(t90), 1) if np.isfinite(t90) else np.nan,
                         identity_at_recall50=round(idt(t50), 1) if np.isfinite(t50) else np.nan))
    print(pd.DataFrame([r for r in rows if r["source"] == "frozen_rule_simulation_limits"]).to_string(), flush=True)
    # ---------------- (b) leave-one-type / genus-out ----------------
    cl = pd.read_csv(RES / "fn3_unit_clusters.tsv", sep="\t", usecols=["unit_id", "mcl_I4.0"])
    lab = lab.merge(cl.rename(columns={"unit_id": "ref_unit"}), on="ref_unit", how="left")
    lab["genus"] = lab.ref_species.astype(str).str.split().str[0]
    lab["loo_type"] = np.where(lab.ref_subclass == "OAF", lab["mcl_I4.0"].map(MCL4).fillna("OAF_other"),
                               np.where(lab.ref_subclass.str.startswith("oncA"), "oncA_like", "generic"))
    ref_fa = K.REF_DIR / "reference_units.faa"
    rseq = C.read_fasta(ref_fa)
    held_all = lab[lab.ref_class.isin(["OAF", "oncA_like"])]
    C.write_fasta({k: rseq[k] for k in held_all.ref_unit}, O / "family_reference_units.faa")
    hits = K.phmmer_units(O / "family_reference_units.faa", ref_fa, O / "family_units_vs_ref.tbl", a.cpu, R)
    Uh = pd.DataFrame({"unit_id": held_all.ref_unit.values, "unit_md5": held_all.ref_seq_md5.values})
    spu = dict(zip(held_all.ref_unit, held_all.ref_species))
    lab0 = lab.drop(columns=["mcl_I4.0", "genus", "loo_type"])
    base = calls_from_hits(hits, Uh, lab0, spu, R).set_index("unit_id")
    det = []
    scen = [(f"LOTO_{x}", lab.loo_type == x, held_all.loo_type == x) for x in list(MCL4.values()) + ["oncA_like"]] + \
           [(f"LOGO_{g}", lab.genus == g, (held_all.genus == g)) for g in ["Taenia", "Echinococcus", "Hydatigera"]]
    for name, drop, hmask in scen:
        hu = held_all[hmask.values]
        Uq = pd.DataFrame({"unit_id": hu.ref_unit.values, "unit_md5": hu.ref_seq_md5.values})
        X = calls_from_hits(hits[hits.unit_id.isin(set(hu.ref_unit))], Uq, lab0[~drop.values], spu, R)
        X["scenario"] = name; X["unit_type"] = hu.loo_type.values; X["unit_class_full_reference"] = base.reindex(X.unit_id).call.values
        X["tag"] = hu.tag.values; X["genus"] = hu.genus.values
        det.append(X)
        for ty, g in [("all", X)] + list(X.groupby("unit_type")):
            want = "oncA_like" if ty == "oncA_like" or (ty == "all" and name == "LOTO_oncA_like") else "OAF"
            if ty == "all" and name.startswith("LOGO"):
                want = None
            hit = (g.call == want) if want else (((g.unit_type == "oncA_like") & (g.call == "oncA_like")) | ((g.unit_type != "oncA_like") & (g.call == "OAF")))
            vc = g.call.value_counts(normalize=True)
            rows.append(dict(source="frozen_rule_" + ("leave_one_type_out" if name.startswith("LOTO") else "leave_one_genus_out"),
                             level="unit", type=f"{name}:{ty}", search_mode="frozen_rule_unit_call", threshold_kind="frozen_rule",
                             n=len(g), n_detected=int(hit.sum()), recall=round(hit.mean(), 4),
                             recall_full_reference=round(((g.unit_class_full_reference == (want or "OAF"))).mean(), 4),
                             **{f"frac_{k}": round(float(vc.get(k, 0)), 4) for k in ["OAF", "oncA_like", "generic_FnIII", "unassigned"]},
                             median_OAF_bits=round(g.OAF_bits.median(), 1), median_margin=round(g.margin.median(), 1)))
    D = pd.concat(det, ignore_index=True); D.to_csv(O / "leave_out_calls.tsv", sep="\t", index=False, na_rep="NA")
    print(pd.DataFrame([r for r in rows if "leave" in r["source"] and r["type"].endswith(":all")])[["source", "type", "n", "recall", "frac_OAF",
          "frac_oncA_like", "frac_generic_FnIII", "frac_unassigned"]].to_string(), flush=True)
    # ---------------- (c) predicted recall at the expected orthologue distance ----------------
    dv = pd.read_csv(RES / "divergence_reference_points.tsv", sep="\t")
    ex = dv[dv.kind == "expected_oaf_orthologue_distance_orthologue_rate"]
    TMAP = {"16K": "16K", "18K": "18K", "Tso31": "45W_d2+Tso31", "EG95": "EG95+oncB", "all_types": "all_OAF_core"}
    for r in ex.itertuples():
        if str(r.type).endswith("cross_genus_EG95_rbh") or str(r.type).endswith("cross_genus_rbh") or r.level != "fnIII_unit":
            continue
        st = TMAP.get(str(r.type).split(":")[0])
        if st not in curves:
            continue
        c = curves[st]
        lo, hi = [float(v) for v in str(r.expected_ml_distance_iqr).split("-")]
        f = lambda d: float(np.interp(d, c.index, c.recall))
        rows.append(dict(source="frozen_rule_expected_orthologue_recall", level="unit", type=st, search_mode="frozen_rule_unit_call",
                         threshold_kind="frozen_rule", split=r.split, rate_basis=f"orthologue_rate:{r.type}", n=int(r.n),
                         expected_subs_per_site=r.expected_ml_distance, expected_interval=f"{lo:.2f}-{hi:.2f}",
                         recall=round(f(r.expected_ml_distance), 4), predicted_recall_interval=f"{f(hi):.3f}-{f(lo):.3f}"))
    # ---------------- (d) false positives ----------------
    fam_seq = {k: rseq[k] for k in held_all.ref_unit}
    r_ = random.Random(C.SEED)
    fp = {}
    for k, v in fam_seq.items():
        fp[f"rev|{k}"] = v[::-1]
        l_ = list(v); r_.shuffle(l_); fp[f"shuf|{k}"] = "".join(l_)
    bg = {k[4:]: v for k, v in C.read_fasta(RW / "targets/refU.fa").items() if k.startswith("BGU|")}
    fp.update({f"bg|{k}": v for k, v in bg.items()})
    C.write_fasta({k.replace("/", "_"): v for k, v in fp.items()}, O / "fp_input.fa")
    Uf, Pf = run_classifier(O / "fp_input.fa", "fp_frozen", a.cpu)
    ids = [k.replace("/", "_") for k in fp]
    ocf = per_sequence_outcome(Uf, ids)
    F = pd.DataFrame({"input": ids, "set": [i.split("|")[0] for i in ids], "outcome": [ocf[i][0] for i in ids],
                      "OAF_bits": [ocf[i][1] for i in ids], "oncA_like_bits": [ocf[i][2] for i in ids]})
    pc = Pf.set_index("protein").family_class
    F["family_class"] = F.input.map(pc).fillna("none")
    F.to_csv(O / "fp_calls.tsv", sep="\t", index=False)
    for st, g in F.groupby("set"):
        lab_ = {"rev": "reversed_OAF_oncA_reference_units", "shuf": "shuffled_OAF_oncA_reference_units", "bg": "noncestode_generic_FnIII_units"}[st]
        rows.append(dict(source="frozen_rule_false_positive", level="unit", type=lab_, search_mode="frozen_rule_unit_call",
                         threshold_kind="frozen_rule", n=len(g), n_detected=int(g.outcome.isin(["OAF", "oncA_like"]).sum()),
                         recall=round(g.outcome.isin(["OAF", "oncA_like"]).mean(), 5),
                         frac_OAF=round((g.outcome == "OAF").mean(), 5), frac_oncA_like=round((g.outcome == "oncA_like").mean(), 5),
                         frac_unassigned=round(g.outcome.str.startswith("unassigned").mean(), 5),
                         frac_no_unit_detected=round((g.outcome == "no_unit_detected").mean(), 5),
                         max_OAF_bits=round(g.OAF_bits.max(), 1), max_oncA_like_bits=round(g.oncA_like_bits.max(), 1)))
    Rw = pd.DataFrame(rows)
    Rw.to_csv(O / "frozen_rule_rows.tsv", sep="\t", index=False, na_rep="NA")
    print(Rw[Rw.source.isin(["frozen_rule_expected_orthologue_recall", "frozen_rule_false_positive"])].dropna(axis=1, how="all").to_string())


if __name__ == "__main__":
    main()
