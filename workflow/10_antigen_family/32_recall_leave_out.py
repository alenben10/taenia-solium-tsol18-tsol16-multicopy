#!/usr/bin/env python3
"""R1-03 (a, b proteome level, c): leave-one-TYPE-out and leave-one-GENUS-out recall of the OAF
profiles, at FnIII-unit (domain) level and at protein level, plus identity / ML distance of every
held-out unit and protein to its nearest training sequence.

Scenarios (training = labelled UniProt seeds of family_uniprot_seed_table.tsv minus the held-out set):
  full               production profiles (resubstitution reference)
  LOTO_<type>        type in 18K, 16K, 45W_Tso31 (OAF45W + OAF31), EG95, oncB, oncA
  LOGO_<genus>       Taenia, Echinococcus, Hydatigera (seed organism column)
Profiles per scenario (same settings as 03_build_profiles.py: MAFFT L-INS-i, hmmbuild defaults):
  * unit-level domain HMM  FN3__<scenario>: OAF_FN3.domains.fa units of the training seeds
  * per-type full-length HMMs: production seeds minus held-out seeds (rebuilt only if the seed
    set changes; with the present seed set no type mixes genera, so every per-type HMM is either
    unchanged or removed).
Targets (all searched against all models; held-out subsets selected afterwards):
  seedP / seedU   labelled UniProt seeds (full length) and their FnIII units (OAF_FN3.domains.fa)
  memP  / memU    proteome members (proteome_family_members.tsv, type = subfamily of best core seed)
                  and oncA-like proteins (proteome_oncA_like.tsv, type oncA), and their units
                  (production OAF_FN3 envelopes >= 5 bits, plus Pfam fn3 envelopes not overlapping
                  them; +-5 aa as in 03).
Searches: hmmsearch (fixed -Z/--domZ 12000, default filters), phmmer and blastp of protein targets
against REF = family seeds (FAM) + generic FnIII background proteins (BG, rbh_ref.fa), and of unit
targets against seed units (FAMU) + Pfam-fn3 units of the background proteins (BGU).
Outputs:
  data/antigen_family/r1_recall/heldout_scores.tsv            all scenario x target rows
  results/antigen_family/recall_vs_identity.tsv               held-out rows (one per scenario x target)
  results/antigen_family/recall_leave_one_out.tsv            proteome-level recall summary (the genome-level
                                                              rows are appended by 33_recall_genome_logo.py)
Run (repo root, env adhesome):  nice -n 10 python3 -I workflow/10_antigen_family/32_recall_leave_out.py
"""
import collections, importlib, sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, S, RES, RW = C.ROOT, C.PROF, C.SRCH, C.RES, C.RW
M = RW / "models"; M.mkdir(parents=True, exist_ok=True)
T = RW / "targets"; T.mkdir(parents=True, exist_ok=True)


def genus_of(org):
    return str(org).split()[0]


def build_hmm(name, seqs, out_hmm):
    fa, afa = M / f"{name}.fa", M / f"{name}.afa"
    if out_hmm.exists() and afa.exists() and set(C.read_fasta(afa)) == set(seqs):
        return  # unchanged training set: keep the existing model (MAFFT/hmmbuild are deterministic)
    C.write_fasta(seqs, fa)
    if len(seqs) == 1:
        C.write_fasta(seqs, afa)
    else:
        C.sh(f"mafft --quiet --localpair --maxiterate 1000 --thread 1 {fa} > {afa}")
    C.sh(f"hmmbuild --cpu 0 -n {name} --informat afa {out_hmm} {afa} > {M}/{name}.hmmbuild.log")


def main():
    seedtab = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
    lab = seedtab[seedtab.seed_subfamily != "unassigned"].copy()
    lab["genus"] = lab.organism.map(genus_of)
    lab["type"] = lab.seed_subfamily.map(C.SUB2TYPE)
    useq = C.read_fasta(P / "family_uniprot.fa")
    units = C.read_fasta(P / "OAF_FN3.domains.fa")
    prod_seeds = {s: list(C.read_fasta(P / f"{s}.seed.fa")) for s in C.ALL_SUBS}
    acc_type = dict(zip(lab.accession, lab.type)); acc_genus = dict(zip(lab.accession, lab.genus))
    acc_sub = dict(zip(lab.accession, lab.seed_subfamily))

    # ---------------- scenarios ----------------
    scen = collections.OrderedDict(full=set())
    for t, subs in C.TYPES.items():
        scen[f"LOTO_{t}"] = set(lab[lab.seed_subfamily.isin(subs)].accession)
    for g in C.GENERA:
        scen[f"LOGO_{g}"] = set(lab[lab.genus == g].accession)
    models = {}  # scenario -> dict(domain=name, pertype={sub: name})
    hmm_files = []
    for sc, excl in scen.items():
        if sc == "full":
            dom = "OAF_FN3"; hmm_files.append(P / "OAF_FN3.hmm")
        else:
            dom = f"FN3__{sc}"
            tr = {k: v for k, v in units.items() if k.split("/")[0] not in excl}
            build_hmm(dom, tr, M / f"{dom}.hmm"); hmm_files.append(M / f"{dom}.hmm")
        pt = {}
        for s in C.ALL_SUBS:
            ids = [a for a in prod_seeds[s] if a not in excl]
            if not ids:
                continue
            if len(ids) == len(prod_seeds[s]):
                pt[s] = s
            else:
                nm = f"{s}__{sc}"; build_hmm(nm, {a: useq[a] for a in ids}, M / f"{nm}.hmm")
                pt[s] = nm; hmm_files.append(M / f"{nm}.hmm")
        models[sc] = dict(domain=dom, pertype=pt, excluded=excl)
        print(sc, "excluded seeds", len(excl), "domain units", sum(1 for k in units if k.split('/')[0] not in excl),
              "per-type", pt, flush=True)
    hmm_files += [P / f"{s}.hmm" for s in C.ALL_SUBS] + [P / "pfam_fn3.hmm"]
    allm = RW / "all_models.hmm"
    C.sh(f"cat {' '.join(map(str, dict.fromkeys(hmm_files)))} > {allm}")

    # ---------------- targets ----------------
    mem = pd.read_csv(C.MEMBERS, sep="\t")
    mem["type"] = C.member_type(mem)
    mem["named"] = mem.best_core_bits >= 100 if "best_core_bits" in mem else False
    onc = pd.read_csv(C.ONCA_LIKE, sep="\t")
    onc["type"] = "oncA"; onc["named"] = onc.best_oncA_bits >= 100 if "best_oncA_bits" in onc else False
    mem["member_class"] = "core"; onc["member_class"] = "oncA_like"
    members = pd.concat([mem, onc], ignore_index=True)
    members["genus"] = members.tag.map(C.TAG2GENUS)
    pseq = {}
    for t in members.tag.unique():
        pseq.update(C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa"))
    memP = {p: pseq[p].rstrip("*") for p in members.protein}
    C.write_fasta(memP, T / "members.fa")
    # member units: production OAF_FN3 envelopes (>= 5 bits) + non-overlapping Pfam fn3 envelopes
    C.sh(f"cat {P}/OAF_FN3.hmm {P}/pfam_fn3.hmm > {T}/unitdef.hmm")
    C.sh(f"{C.HMMSEARCH} --domE 1000 -E 1000 --noali -o /dev/null --domtblout {T}/members_unitdef.domtbl "
         f"{T}/unitdef.hmm {T}/members.fa")
    env = collections.defaultdict(list)
    rows = C.domtbl(T / "members_unitdef.domtbl")
    for pref in ("OAF_FN3", "fn3"):
        for r in sorted([r for r in rows if r["model"] == pref and r["dbits"] >= 5], key=lambda r: -r["dbits"]):
            a, b = r["env_from"], r["env_to"]
            if all(min(b, y) - max(a, x) + 1 < 0.3 * min(b - a + 1, y - x + 1) for x, y in env[r["target"]]):
                env[r["target"]].append((a, b))
    memU = collections.OrderedDict()
    for p, ivs in env.items():
        s = memP[p]
        for a, b in sorted(ivs):
            a5, b5 = max(1, a - 5), min(len(s), b + 5)
            memU[f"{p}/{a5}-{b5}"] = s[a5 - 1:b5]
    # reference sets for single-sequence searches / RBH
    ref = C.read_fasta(S / "rbh_ref.fa")
    C.write_fasta(ref, T / "refP.fa")
    bgp = {k: v for k, v in ref.items() if k.startswith("BG|")}
    C.write_fasta(bgp, T / "bg_proteins.fa")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {T}/bg_fn3.domtbl {P}/pfam_fn3.hmm {T}/bg_proteins.fa")
    refU = collections.OrderedDict((f"FAMU|{acc_sub[k.split('/')[0]]}|{k}", v) for k, v in units.items())
    for r in C.domtbl(T / "bg_fn3.domtbl"):
        if r["iE"] < 1:  # same relaxed Pfam fn3 rule as for the seed units in 03
            s = bgp[r["target"]]; a5, b5 = max(1, r["env_from"] - 5), min(len(s), r["env_to"] + 5)
            refU[f"BGU|{r['target'][3:]}/{a5}-{b5}"] = s[a5 - 1:b5]
    C.write_fasta(refU, T / "refU.fa")
    tg = collections.OrderedDict()
    for a in lab.accession:
        tg[f"seedP|{a}"] = useq[a]
    for k, v in units.items():
        tg[f"seedU|{k}"] = v
    for k, v in memP.items():
        tg[f"memP|{k}"] = v
    for k, v in memU.items():
        tg[f"memU|{k}"] = v
    # specificity reference: generic FnIII units (Pfam fn3, relaxed) of the background proteins
    bgU = collections.OrderedDict((k[4:], v) for k, v in refU.items() if k.startswith("BGU|"))
    for k, v in bgU.items():
        tg[f"bgU|{k}"] = v
    C.write_fasta(tg, T / "targets.fa")
    print("targets: seedP", len(lab), "seedU", len(units), "memP", len(memP), "memU", len(memU), "bgU", len(bgU), flush=True)

    # ---------------- searches ----------------
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {RW}/targets_vs_models.domtbl {allm} {T}/targets.fa")
    protT = {k: v for k, v in tg.items() if k.startswith(("seedP|", "memP|"))}
    unitT = {k: v for k, v in tg.items() if k.startswith(("seedU|", "memU|", "bgU|"))}
    C.write_fasta(protT, T / "targets_prot.fa"); C.write_fasta(unitT, T / "targets_unit.fa")
    for q, db in (("prot", "refP"), ("unit", "refU")):
        if not (RW / f"phmmer_{q}.tbl").exists():
            C.sh(f"{C.PHMMER} -E 1000 --noali -o /dev/null --tblout {RW}/phmmer_{q}.tmp {T}/targets_{q}.fa {T}/{db}.fa && mv {RW}/phmmer_{q}.tmp {RW}/phmmer_{q}.tbl")
        if not (RW / f"blastp_{q}.tsv").exists():
            C.sh(f"makeblastdb -in {T}/{db}.fa -dbtype prot -out {T}/{db} > /dev/null")
            C.sh(f"blastp -num_threads 1 -evalue 10 -max_target_seqs 1000 -dbsize 4000000 -outfmt '6 qseqid sseqid evalue bitscore' "
                 f"-query {T}/targets_{q}.fa -db {T}/{db} > {RW}/blastp_{q}.tmp && mv {RW}/blastp_{q}.tmp {RW}/blastp_{q}.tsv")

    # ---------------- per-target scores ----------------
    D = pd.DataFrame(C.domtbl(RW / "targets_vs_models.domtbl"))
    seqbest = D.sort_values("bits", ascending=False).drop_duplicates(["target", "model"]).set_index(["target", "model"])
    dombest = D.groupby(["target", "model"]).dbits.max()
    single = collections.defaultdict(list)  # target -> [(bits, ref, method)]
    for q in ("prot", "unit"):
        for r in C.tblout(RW / f"phmmer_{q}.tbl"):
            single[r["query"]].append((r["bits"], r["target"], "phmmer"))
        for l in open(RW / f"blastp_{q}.tsv"):
            a, b, e, bits = l.split()
            single[a].append((float(bits), b, "blastp"))

    def ref_acc(r):  # FAM|sub|acc  or FAMU|sub|acc/a-b  -> acc
        return r.split("|")[2].split("/")[0]

    meta = {}
    for r in lab.itertuples():
        meta[f"seedP|{r.accession}"] = dict(target_set="seed_protein", target_id=r.accession, type=r.type, genus=r.genus,
                                            tag="uniprot", member_class="seed", named=True)
    for k in units:
        a = k.split("/")[0]
        meta[f"seedU|{k}"] = dict(target_set="seed_unit", target_id=k, type=acc_type[a], genus=acc_genus[a], tag="uniprot",
                                  member_class="seed", named=True)
    mi = members.set_index("protein")
    for k in memP:
        r = mi.loc[k]
        meta[f"memP|{k}"] = dict(target_set="member_protein", target_id=k, type=r.type, genus=r.genus, tag=r.tag,
                                 member_class=r.member_class, named=bool(r.named))
    for k in memU:
        r = mi.loc[k.rsplit("/", 1)[0]]
        meta[f"memU|{k}"] = dict(target_set="member_unit", target_id=k, type=r.type, genus=r.genus, tag=r.tag,
                                 member_class=r.member_class, named=bool(r.named))

    for k in bgU:
        tag = k.split("|")[0]
        meta[f"bgU|{k}"] = dict(target_set="background_unit", target_id=k, type="generic_FnIII", genus=C.TAG2GENUS.get(tag, tag),
                                tag=tag, member_class="background", named=False)

    # training sequences for nearest-neighbour identity
    lg = C.LG(alpha=1.0, ncat=4)
    out = []
    for sc, md in models.items():
        excl = md["excluded"]
        trainU = {k: v for k, v in units.items() if k.split("/")[0] not in excl}
        trainP = {a: useq[a] for a in lab.accession if a not in excl}
        for tid, m in meta.items():
            if m["target_set"] == "background_unit":
                held = True  # specificity reference, scored in every scenario
            elif sc.startswith("LOTO_"):
                held = m["type"] == sc[5:]
            elif sc.startswith("LOGO_"):
                held = m["genus"] == sc[5:]
            else:
                held = False
            if sc != "full" and not held:
                continue
            row = dict(scenario=sc, held_out=sc.split("_", 1)[1] if sc != "full" else "none", **m)
            # domain model
            row["domain_hmm_bits"] = dombest.get((tid, md["domain"]), np.nan)
            # per-type HMMs
            best = (np.nan, np.nan, "", np.nan)
            for s, nm in md["pertype"].items():
                if (tid, nm) in seqbest.index:
                    x = seqbest.loc[(tid, nm)]
                    if not best[0] >= x.bits:
                        best = (x.bits, x.E, s, dombest.get((tid, nm), np.nan))
            row.update(pertype_seq_bits=best[0], pertype_seq_E=best[1], pertype_best_model=best[2], pertype_dom_bits=best[3])
            row["pfam_fn3_bits"] = dombest.get((tid, "fn3"), np.nan)
            # single-sequence: best training family hit, best background hit (phmmer / blastp)
            for meth in ("phmmer", "blastp"):
                h = [x for x in single.get(tid, []) if x[2] == meth]
                own = m["target_id"].split("/")[0] if m["tag"] == "uniprot" else None
                fam = [x for x in h if x[1].startswith(("FAM|", "FAMU|")) and ref_acc(x[1]) not in excl and ref_acc(x[1]) != own]
                bg = [x for x in h if x[1].startswith(("BG|", "BGU|")) and x[1] != "BGU|" + m["target_id"]]
                fb = max(fam) if fam else (0.0, "", meth); bb = max(bg) if bg else (0.0, "", meth)
                row[f"{meth}_family_bits"] = fb[0]; row[f"{meth}_family_hit"] = fb[1]
                row[f"{meth}_background_bits"] = bb[0]
            # production rule analogue (protein targets): per-type HMM E <= 1e-5 (Z = 12000) AND best training
            # family seed (phmmer) > best generic-FnIII background; class oncA_like if the best HMM is OAFhtA
            hmm_ok = best[1] <= C.PROD_E if best[1] == best[1] else False
            rbh_ok = row["phmmer_family_bits"] > row["phmmer_background_bits"]
            row["production_rule_pass"] = bool(hmm_ok and rbh_ok) if m["target_set"].endswith("protein") else np.nan
            row["production_rule_class"] = ("oncA_like" if best[2] == "OAFhtA" else "core") if row["production_rule_pass"] is True else ""
            # nearest training sequence: identity + ML distance (LG+G4, alpha 1)
            q = tg[tid]
            tr = trainU if m["target_set"].endswith("unit") else trainP
            selfid = m["target_id"].split("/")[0] if m["tag"] == "uniprot" else None
            want = (sc == "full") == (m["target_set"] == "background_unit")
            cand = [] if not want else sorted(((C.aln_score(q, v), k) for k, v in tr.items() if k.split("/")[0] != selfid), reverse=True)[:5]
            bestn = None
            for sc_, k in cand:
                sa, sb, pid, n, cov = C.pair_aln(q, tr[k])
                if cov >= 0.5 and (bestn is None or pid > bestn[1]):
                    bestn = (k, pid, n, cov, sa, sb)
            if bestn:
                d, nsite = lg.ml_distance(bestn[4], bestn[5])
                row.update(nearest_training=bestn[0], nearest_identity=round(100 * bestn[1], 2), nearest_aligned_cols=bestn[2],
                           nearest_coverage=round(bestn[3], 3), nearest_p_distance=round(1 - bestn[1], 4),
                           nearest_poisson_distance=round(-np.log(max(bestn[1], 1e-6)), 4) if bestn[1] > 0 else np.nan,
                           nearest_ml_distance_lg_g4=round(d, 4))
            else:
                row.update(nearest_training="NA", nearest_identity=np.nan, nearest_aligned_cols=0, nearest_coverage=np.nan,
                           nearest_p_distance=np.nan, nearest_poisson_distance=np.nan, nearest_ml_distance_lg_g4=np.nan)
            out.append(row)
        print("scored", sc, flush=True)
    H = pd.DataFrame(out)
    H["any_hmm_dom_bits"] = H[["domain_hmm_bits", "pertype_dom_bits"]].max(axis=1)
    H.to_csv(RW / "heldout_scores.tsv", sep="\t", index=False, na_rep="NA")
    HO = H[(H.scenario != "full") | (H.target_set == "background_unit")]
    HO.to_csv(RES / "recall_vs_identity.tsv", sep="\t", index=False, na_rep="NA")

    # ---------------- recall summary ----------------
    modes = [("domain_hmm", "domain_hmm_bits"), ("pertype_hmm_dom", "pertype_dom_bits"),
             ("pertype_hmm_seq", "pertype_seq_bits"), ("any_hmm_dom", "any_hmm_dom_bits"),
             ("phmmer_single", "phmmer_family_bits"), ("blastp_single", "blastp_family_bits"),
             ("pfam_fn3_generic", "pfam_fn3_bits"), ("domain_hmm+unit_rbh", "domain_rbh_bits")]
    H["domain_rbh_bits"] = H.domain_hmm_bits.where(H.phmmer_family_bits > H.phmmer_background_bits)
    rec = []

    def summ(sub, base):
        n = len(sub)
        if n == 0:
            return
        for mode, col in modes:
            v = sub[col].fillna(-np.inf)
            bm = ""
            if mode.startswith("pertype"):
                bm = ";".join(f"{k}:{c}" for k, c in sub.loc[v >= 20, "pertype_best_model"].value_counts().items())
            for th in C.BIT_GRID:
                k = int((v >= th).sum())
                rec.append(dict(**base, search_mode=mode, threshold_kind="bits", threshold=th, n_held_out=n, n_detected=k,
                                recall=round(k / n, 4), best_score=float(v.max()) if np.isfinite(v.max()) else np.nan,
                                median_score=float(sub[col].median()) if sub[col].notna().any() else np.nan,
                                detecting_models_at_20bits=bm))
        e = sub.pertype_seq_E.fillna(np.inf)
        k = int((e <= C.PROD_E).sum())
        rec.append(dict(**base, search_mode="pertype_hmm_seq", threshold_kind="E_fixedZ12000", threshold=C.PROD_E, n_held_out=n,
                        n_detected=k, recall=round(k / n, 4), best_score=float(e.min()), median_score=float(e.median()),
                        detecting_models_at_20bits=";".join(f"{a}:{b}" for a, b in sub.loc[e <= C.PROD_E, "pertype_best_model"].value_counts().items())))
        if base["target_set"].endswith("protein"):
            pr = sub.production_rule_pass.astype(bool)
            k = int(pr.sum())
            rec.append(dict(**base, search_mode="production_rule", threshold_kind="E_fixedZ12000+RBH", threshold=C.PROD_E,
                            n_held_out=n, n_detected=k, recall=round(k / n, 4), best_score=np.nan, median_score=np.nan,
                            detecting_models_at_20bits=";".join(f"{a}:{b}" for a, b in sub.loc[pr, "production_rule_class"].value_counts().items())))

    for (sc, ts), g in H.groupby(["scenario", "target_set"]):
        mode = "resubstitution" if sc == "full" else ("leave_one_type_out" if sc.startswith("LOTO") else "leave_one_genus_out")
        base = dict(level="proteome", design=mode, scenario=sc, held_out=g.held_out.iloc[0], target_set=ts)
        strata = [("all", g)]
        if ts.startswith("member") or ts == "background_unit":
            strata += [(f"genus:{x}", gg) for x, gg in g.groupby("genus")]
            strata += [("named_only", g[g.named.astype(bool)])]
        if sc.startswith("LOGO") or sc == "full":
            strata += [(f"type:{x}", gg) for x, gg in g.groupby("type")]
        for st, gg in strata:
            summ(gg, dict(base, stratum=st))
    R = pd.DataFrame(rec)
    R.to_csv(RES / "recall_leave_one_out.tsv", sep="\t", index=False, na_rep="NA")
    print(R[(R.stratum == "all") & (R.search_mode.isin(["domain_hmm", "any_hmm_dom", "production_rule"])) &
            (R.threshold.isin([20, C.PROD_E]))][["scenario", "target_set", "search_mode", "threshold", "n_held_out", "n_detected", "recall", "best_score"]].to_string())


if __name__ == "__main__":
    main()
