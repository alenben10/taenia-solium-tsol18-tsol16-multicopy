#!/usr/bin/env python3
"""Phase 2a item 3: is the small M. corti FnIII family (MCU_013283 ...) a diverged relative of the OAF
(or of the oncA-like group), or noise? Sequence-level tests with nulls.

Groups (units = production OAF_FN3 envelopes >= 5 bits plus non-overlapping Pfam fn3 envelopes, i-E < 1,
+-5 aa, as in 32_recall_leave_out.py):
  MCOR_FAM         MCU_013283, MCU_013284, MCU_013220, MCU_005641, MCU_005639, MCU_014664, MCU_000941
  null_hmic_OG0005527, null_hmic_OG0010616   the only H. microstoma-specific OrthoFinder orthogroups with
                   >= 2 Pfam-fn3 (GA) members (chosen by that rule only; no M. corti-specific orthogroup
                   has a Pfam fn3 member)
  null_MCOR_reversed, null_MCOR_shuffled      MCOR_FAM units reversed / shuffled (3 shuffles per unit, seed)
(a) group unit HMM (MAFFT L-INS-i + hmmbuild) searched (fixed Z 12000) against: OAF seed units, oncA
    (P22080) units, non-cestode generic FnIII units (rbh_ref background), proteomes of the 7 taeniids,
    M. corti, H. microstoma, H. diminuta (GCA + WBPS), H. nana, T. crassiceps, and six-frame ORFs (>= 20 aa)
    of D. caninum (contigs >= 50 % aligned at >= 90 % identity to T. multiceps excluded), M. expansa,
    H. diminuta, H. nana. Best score per target class.
    Bridging: every non-taeniid homologue (proteome or ORF) of the group at >= 20 domain bits (group
    members, and the group's own species for the H. microstoma nulls, excluded) is searched with phmmer
    against OAF seed units, oncA units, non-cestode generic units and cestode generic units (Pfam fn3 GA
    proteins of T. solium, E. multilocularis, H. microstoma, M. corti minus OAF/oncA members and minus
    the tested group) -> does the homologue hit OAF units better than generic FnIII?
(b) reciprocal: production OAF HMMs (7 per-type + OAF_FN3) vs the M. corti and H. microstoma proteomes;
    rank of every group protein among all proteins of its species, and the gap to the best generic FnIII
    protein (Pfam fn3 GA, not OAF, not oncA-like, not in the group) of M. corti / H. microstoma.
(c) HMM-HMM (HH-suite hhalign, if installed in env adhesome-antigen): group unit MSA vs OAF_FN3, per-type
    OAF unit MSAs, oncA units, Pfam fn3 and the other groups.
Output: results/antigen_family/nontaeniid_candidate_bridging.tsv (+ work files in
        data/antigen_family/r1_recall/bridging/).
Run:  nice -n 10 python3 -I workflow/10_antigen_family/37b_nontaeniid_bridging.py
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import collections, importlib, random, re, shutil, sys
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env names from config/paths.yml, S3-23)

sys.path.insert(0, str(Path(__file__).resolve().parent))
C = importlib.import_module("39_r1_common")
ROOT, P, S, RES, RW = C.ROOT, C.PROF, C.SRCH, C.RES, C.RW
O = RW / "bridging"; O.mkdir(parents=True, exist_ok=True)
GS = ROOT / "data/antigen_family/genome_search_r1"
OF = ROOT / "data/orthology/orthofinder/run/Results_ultrasens/Orthogroups"
MCOR_IDS = ["MCU_013283", "MCU_013284", "MCU_013220", "MCU_005641", "MCU_005639", "MCU_014664", "MCU_000941"]
NULL_OGS = {"null_hmic_OG0005527": "OG0005527", "null_hmic_OG0010616": "OG0010616"}
TAENIID = ["tsol_wbps", "tsag", "tasi", "tmul", "emul", "egra", "htae"]
NEWPROT = {"hdim": GS / "hdim.proteins.fa", "hdim_wbps": GS / "hdim_wbps.proteins.fa", "hnan": GS / "hnan.proteins.fa",
           "tcra": GS / "tcra.proteins.fa"}
GENOMES = {"dcan": "genomes_r1/dcan/dcan.fa", "mexp": "genomes_r1/mexp/mexp.fa", "hdim": "genomes_r1/hdim/hdim.fa",
           "hnan": "genomes_r1/hnan/hnan.fa"}
HH = Path(os.path.join(_ap.env_prefix("adhesome-antigen"), "bin/hhalign"))


def units(prot, tag):
    """unit envelopes (OAF_FN3 >= 5 bits, then non-overlapping Pfam fn3 i-E < 1), +-5 aa"""
    f = O / f"{tag}.prot.fa"; C.write_fasta(prot, f)
    C.sh(f"cat {P}/OAF_FN3.hmm {P}/pfam_fn3.hmm > {O}/unitdef.hmm")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/{tag}.unitdef.domtbl {O}/unitdef.hmm {f}")
    env = collections.defaultdict(list)
    rows = C.domtbl(O / f"{tag}.unitdef.domtbl")
    for pref, ok in (("OAF_FN3", lambda r: r["dbits"] >= 5), ("fn3", lambda r: r["iE"] < 1)):
        for r in sorted([r for r in rows if r["model"] == pref and ok(r)], key=lambda r: -r["dbits"]):
            a, b = r["env_from"], r["env_to"]
            if all(min(b, y) - max(a, x) + 1 < 0.3 * min(b - a + 1, y - x + 1) for x, y in env[r["target"]]):
                env[r["target"]].append((a, b))
    U = collections.OrderedDict()
    for p, ivs in env.items():
        s = prot[p]
        for a, b in sorted(ivs):
            a5, b5 = max(1, a - 5), min(len(s), b + 5)
            U[f"{p}/{a5}-{b5}"] = s[a5 - 1:b5]
    return U


def build_hmm(name, U):
    C.write_fasta(U, O / f"{name}.units.fa")
    if len(U) > 1:
        C.sh(f"mafft --quiet --localpair --maxiterate 1000 --thread 1 {O}/{name}.units.fa > {O}/{name}.afa")
    else:
        shutil.copy(O / f"{name}.units.fa", O / f"{name}.afa")
    C.sh(f"hmmbuild --cpu 0 -n {name} --informat afa {O}/{name}.hmm {O}/{name}.afa > /dev/null")


def main():
    rng = random.Random(C.SEED)
    sq = {}
    for t in TAENIID + ["mcor", "hmic"]:
        sq.update(C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa"))
    by_gene = {k.split("|")[1]: k for k in sq}
    og = pd.read_csv(OF / "Orthogroups.tsv", sep="\t", index_col=0)
    groups = collections.OrderedDict()
    groups["MCOR_FAM"] = {by_gene[g]: sq[by_gene[g]].rstrip("*") for g in MCOR_IDS}
    for name, o in NULL_OGS.items():
        ids = [x.strip() for x in str(og.at[o, "hmic"]).split(",")]
        groups[name] = {by_gene[x.split("|")[1]]: sq[by_gene[x.split("|")[1]]].rstrip("*") for x in ids}
    GU = {g: units(p, g) for g, p in groups.items()}
    GU = {g: u for g, u in GU.items() if u}
    mu = GU["MCOR_FAM"]
    GU["null_MCOR_reversed"] = collections.OrderedDict((f"rev|{k}", v[::-1]) for k, v in mu.items())
    sh_ = collections.OrderedDict()
    for k, v in mu.items():
        for i in range(3):
            l_ = list(v); rng.shuffle(l_); sh_[f"shuf{i}|{k}"] = "".join(l_)
    GU["null_MCOR_shuffled"] = sh_
    for g, u in GU.items():
        build_hmm(g, u)
    print({g: len(u) for g, u in GU.items()}, flush=True)
    member_prot = {g: set(groups[g]) for g in groups}  # every protein of the group, with or without a detected unit
    member_prot["null_MCOR_reversed"] = member_prot["null_MCOR_shuffled"] = member_prot["MCOR_FAM"]
    no_unit = {g: sorted(set(groups[g]) - {k.split("/")[0] for k in GU.get(g, {})}) for g in groups}
    print("group proteins without a detected FnIII unit:", no_unit, flush=True)
    # ---------------- target database ----------------
    mem = pd.read_csv(C.MEMBERS, sep="\t"); onc = pd.read_csv(C.ONCA_LIKE, sep="\t")
    core, onca = set(mem.protein), set(onc.protein)
    pfga = set()
    for t in TAENIID + ["mcor", "hmic"]:
        d = pd.read_csv(ROOT / f"results/domains/{t}.pfam.tsv", sep="\t", usecols=["seq_id", "pfam_name"])
        pfga |= set(d[d.pfam_name == "fn3"].seq_id)
    refU = C.read_fasta(RW / "targets/refU.fa")  # FAMU|sub|acc/a-b, BGU|...
    db, cls = collections.OrderedDict(), {}
    for k, v in refU.items():
        db[k] = v
        cls[k] = "oncA_seed_unit" if k.startswith("FAMU|OAFhtA") else ("OAF_seed_unit" if k.startswith("FAMU|") else "noncestode_generic_unit")
    for k, v in sq.items():
        t = k.split("|")[0]
        db[k] = v.rstrip("*")
        cls[k] = (f"{t}:OAF_member" if k in core else f"{t}:oncA_like" if k in onca else
                  f"{t}:generic_FnIII_PfamGA" if k in pfga else f"{t}:other")
    for t, f in NEWPROT.items():
        for k, v in C.read_fasta(f).items():
            db[f"{t}|{k}"] = v.rstrip("*"); cls[f"{t}|{k}"] = f"{t}:protein"
    C.write_fasta(db, O / "target_db.fa")
    allh = O / "groups.hmm"
    C.sh(f"cat {' '.join(str(O / f'{g}.hmm') for g in GU)} > {allh}")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/groups_vs_db.domtbl {allh} {O}/target_db.fa")
    # six-frame ORFs of the non-taeniid genomes (D. caninum: T. multiceps-derived contigs excluded)
    bad = set()
    paf = collections.defaultdict(list)
    for l in open(GS / "contam_genomewide_dcan_vs_tmul.paf"):
        x = l.split("\t")
        if "tp:A:P" in l:
            paf[x[0]].append((int(x[1]), int(x[2]), int(x[3]), int(x[9]), int(x[10])))
    for q, v in paf.items():
        iv = sorted((a, b) for _, a, b, _, _ in v); cov = 0; cs = ce = -1
        for a, b in iv:
            if a > ce:
                cov += max(0, ce - cs); cs, ce = a, b
            else:
                ce = max(ce, b)
        cov += max(0, ce - cs); lg_ = max(v, key=lambda x: x[4])
        if cov / v[0][0] >= 0.5 and lg_[3] / lg_[4] >= 0.90:
            bad.add(q)
    (O / "dcan_excluded_contigs.txt").write_text("\n".join(sorted(bad)) + "\n")
    orfrows = []
    for t, gp in GENOMES.items():
        dt, hf = O / f"{t}.orf_groups.domtbl", O / f"{t}.orf_groups.hits.faa"
        if not hf.exists():
            orf = O / f"{t}.orf.faa"
            C.sh(f"esl-translate -W -l 20 {ROOT / 'data/antigen_family' / gp} | seqkit seq -j 1 -M 30000 > {orf}")
            C.sh(f"{C.HMMSEARCH} -T 5 --domT 5 --noali -o /dev/null --domtblout {dt} {allh} {orf}")
            C.sh(f"grep -v '^#' {dt} | awk '{{print $1}}' | sort -u > {O}/{t}.orf_groups.ids")
            C.sh(f"esl-sfetch --index {orf} > /dev/null && esl-sfetch -f {orf} {O}/{t}.orf_groups.ids > {hf}.tmp && mv {hf}.tmp {hf}")
            C.sh(f"rm -f {orf} {orf}.ssi")
        hdr = {}
        for l in open(hf):
            if l.startswith(">"):
                m = re.search(r"^>(\S+) .*source=(\S+) coords=(\d+)\.\.(\d+)", l)
                hdr[m.group(1)] = (m.group(2), int(m.group(3)), int(m.group(4)))
        oseq = C.read_fasta(hf)
        for r in C.domtbl(dt):
            ctg = hdr[r["target"]][0]
            if t == "dcan" and ctg in bad:
                continue
            s_ = oseq[r["target"]]
            orfrows.append(dict(model=r["model"], target=f"{t}|{r['target']}|{r['env_from']}-{r['env_to']}", cls=f"{t}:orf",
                                dbits=r["dbits"], contig=ctg, seq=s_[max(0, r["env_from"] - 6):r["env_to"] + 5]))
    D = pd.DataFrame(C.domtbl(O / "groups_vs_db.domtbl"))
    D["cls"] = D.target.map(cls)
    out = []
    for g in GU:
        own = member_prot[g]
        d = D[(D.model == g) & ~D.target.isin(own)]
        if g.startswith("null_hmic"):
            d = d[~d.cls.str.startswith("hmic:")]  # lineage-specific null: own species excluded
        best = d.groupby("cls").dbits.max().sort_values(ascending=False)
        top = d.sort_values("dbits", ascending=False).drop_duplicates("cls").set_index("cls").target
        o = pd.DataFrame([x for x in orfrows if x["model"] == g])
        if len(o):
            for c_, v in o.groupby("cls").dbits.max().items():
                best[c_] = v; top[c_] = o.loc[o[o.cls == c_].dbits.idxmax(), "target"]
        for c_, v in best.sort_values(ascending=False).items():
            out.append(dict(group=g, analysis="a_group_hmm_search", target_class=c_, metric="best_domain_bits", value=v,
                            detail=top.get(c_, "")))
    # bridging: non-taeniid homologues at >= 20 bits -> phmmer vs OAF / oncA / generic units
    cref = C.read_fasta(GS / "readout_ref_units.fa")  # FAMU / BGU / CGU (cestode generic)
    homol = collections.OrderedDict()
    nontaen = ("mcor:", "hmic:", "hdim:", "hdim_wbps:", "hnan:", "dcan:", "mexp:")
    for g in GU:
        own = member_prot[g]
        d = D[(D.model == g) & ~D.target.isin(own) & D.cls.str.startswith(nontaen) & (D.dbits >= 20)]
        if g.startswith("null_hmic"):
            d = d[~d.cls.str.startswith("hmic:")]
        for r in d.itertuples():
            s_ = db[r.target]
            homol[f"{g}#{r.target}/{r.env_from}-{r.env_to}"] = s_[max(0, r.env_from - 6):r.env_to + 5]
        for x in orfrows:
            if x["model"] == g and x["dbits"] >= 20:
                homol[f"{g}#{x['target']}"] = x["seq"]
    if homol:
        C.write_fasta(homol, O / "bridging_queries.fa")
        C.write_fasta(cref, O / "bridging_ref.fa")
        C.sh(f"{C.PHMMER} -E 1000 --noali -o /dev/null --tblout {O}/bridging.tbl {O}/bridging_queries.fa {O}/bridging_ref.fa")
        hits = collections.defaultdict(list)
        for r in C.tblout(O / "bridging.tbl"):
            hits[r["query"]].append((r["bits"], r["target"]))
        for q in homol:
            g, tgt = q.split("#", 1)
            own = member_prot[g]
            # drop references that are units of the tested group or of the homologue itself
            base = tgt.split("/")[0].split("|", 1)[-1] if tgt.startswith(("mcor|", "hmic|")) else tgt.split("/")[0]
            excl = {o_.split("|")[1] for o_ in own} | {base.split("|")[1] if "|" in base else base}
            h = sorted([x for x in hits.get(q, []) if not any(e in x[1] for e in excl)], reverse=True)
            def best(f):
                y = [z for z in h if f(z[1])]
                return y[0] if y else (0.0, "")
            oaf = best(lambda t: t.startswith("FAMU|") and not t.startswith("FAMU|OAFhtA"))
            oa = best(lambda t: t.startswith("FAMU|OAFhtA"))
            ge = best(lambda t: t.startswith(("BGU|", "CGU|")))
            out.append(dict(group=g, analysis="a_bridging_homologue", target_class=tgt.split("|")[0], metric="OAF_minus_generic_bits",
                            value=round(oaf[0] - ge[0], 1),
                            detail=f"{tgt}; OAF {oaf[0]} {oaf[1]}; oncA {oa[0]} {oa[1]}; generic {ge[0]} {ge[1]}"))
    # (b) reciprocal ranking with the production OAF HMMs in M. corti and H. microstoma
    pm = {k: v.rstrip("*") for k, v in sq.items() if k.startswith(("mcor|", "hmic|"))}
    C.write_fasta(pm, O / "mcor_hmic.fa")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/prod_vs_mcor_hmic.domtbl {S}/OAF_all.hmm {O}/mcor_hmic.fa")
    B = pd.DataFrame(C.domtbl(O / "prod_vs_mcor_hmic.domtbl"))
    pt = B[B.model.isin(C.CORE_SUBS)].groupby("target").bits.max()
    pa = B[B.model == "OAFhtA"].groupby("target").bits.max()
    fu = B[B.model == "OAF_FN3"].groupby("target").dbits.max()
    allg = set().union(*member_prot.values())
    for sp_ in ("mcor", "hmic"):
        ids = [k for k in pm if k.startswith(sp_ + "|")]
        generic = [k for k in ids if k in pfga and k not in core and k not in onca and k not in allg]
        for lab, ser in (("core_per_type_HMM_seq_bits", pt), ("oncA_HMM_seq_bits", pa), ("OAF_FN3_unit_bits", fu)):
            s_ = ser.reindex(ids).fillna(0).sort_values(ascending=False)
            rank = {k: i + 1 for i, k in enumerate(s_.index)}
            gmax = s_.reindex(generic).max()
            gtop = s_.reindex(generic).idxmax() if len(generic) else ""
            for g in GU:
                if g.startswith("null_MCOR"):
                    continue
                for k in member_prot[g]:
                    if k.startswith(sp_ + "|"):
                        out.append(dict(group=g, analysis="b_reciprocal_rank", target_class=f"{sp_}:{lab}", metric="rank_in_proteome",
                                        value=rank[k], detail=f"{k}: {s_[k]:.1f} bits; best generic FnIII {gtop} {gmax:.1f}; gap {s_[k] - gmax:+.1f}; n={len(ids)}"))
    # null scores of reversed/shuffled units under the production models
    C.write_fasta(dict(list(GU["null_MCOR_reversed"].items()) + list(GU["null_MCOR_shuffled"].items()) + list(GU["MCOR_FAM"].items())), O / "mcor_units_and_nulls.fa")
    C.sh(f"{C.HMMSEARCH} -E 1000 --domE 1000 --noali -o /dev/null --domtblout {O}/prod_vs_mcor_units.domtbl {S}/OAF_all.hmm {O}/mcor_units_and_nulls.fa")
    Bu = pd.DataFrame(C.domtbl(O / "prod_vs_mcor_units.domtbl"))
    for g, pre in (("MCOR_FAM", "mcor|"), ("null_MCOR_reversed", "rev|"), ("null_MCOR_shuffled", "shuf")):
        x = Bu[Bu.target.str.startswith(pre)]
        for mdl, lab in (("OAF_FN3", "OAF_FN3"), ("OAFhtA", "oncA_HMM")):
            v = x[x.model == mdl].groupby("target").dbits.max().reindex(list(GU[g])).fillna(0)
            out.append(dict(group=g, analysis="b_unit_scores_production_models", target_class=lab, metric="median_max_bits_per_unit",
                            value=f"{v.median():.1f}/{v.max():.1f}", detail=f"n_units={len(v)}"))
    # (c) HMM-HMM with hhalign (HH-suite 3.3.0, env adhesome-antigen) if available. hhalign does not accept
    # HMMER models, so every reference is an MSA: OAF_FN3 units, per-type OAF unit MSAs (incl. oncA = P22080
    # units), and generic FnIII = 200 random non-cestode and 200 random cestode generic units aligned to Pfam fn3
    # with hmmalign (a2m).
    if HH.exists():
        seedtab = pd.read_csv(P / "family_uniprot_seed_table.tsv", sep="\t")
        sub = dict(zip(seedtab.accession, seedtab.seed_subfamily))
        dom = C.read_fasta(P / "OAF_FN3.domains.fa")
        shutil.copy(P / "OAF_FN3.domains.afa", O / "OAF_FN3_all.fas")
        refs = {"OAF_FN3_all_units": O / "OAF_FN3_all.fas"}
        for t_, subs in C.TYPES.items():
            u = {k: v for k, v in dom.items() if sub.get(k.split("/")[0]) in subs}
            if u:
                build_hmm(f"OAFunits_{t_}", u)
                shutil.copy(O / f"OAFunits_{t_}.afa", O / f"OAFunits_{t_}.fas")
                refs[f"OAF_units_{t_}"] = O / f"OAFunits_{t_}.fas"
        for lab, pref in (("generic_noncestode_fn3", "BGU|"), ("generic_cestode_fn3", "CGU|")):
            ks = sorted(k for k in cref if k.startswith(pref) and not any(e in k for e in member_prot["MCOR_FAM"]))
            pick = random.Random(C.SEED).sample(ks, min(200, len(ks)))
            C.write_fasta({k.replace("|", "_"): cref[k] for k in pick}, O / f"{lab}.fa")
            C.sh(f"hmmalign --trim --outformat A2M {P}/pfam_fn3.hmm {O}/{lab}.fa > {O}/{lab}.a2m")
            refs[lab] = O / f"{lab}.a2m"
        for g in GU:
            shutil.copy(O / f"{g}.afa", O / f"{g}.fas")
            refs[f"group_{g}"] = O / f"{g}.fas"
        hh = f"bash -c 'source ${{ADHESOME_CONDA_BASE:-$(conda info --base)}}/etc/profile.d/conda.sh && conda activate adhesome-antigen && hhalign"
        for g in GU:
            for rn, rf in refs.items():
                if rn == f"group_{g}":
                    continue
                o_ = O / f"hh_{g}__{rn}.hhr"
                C.sh(f"{hh} -i {O / (g + '.fas')} -t {rf} -o {o_} -v 0' > /dev/null 2>&1 || true")
                prob = ev = sc = np.nan
                if o_.exists():
                    for l in open(o_):
                        m = re.match(r"\s*1\s+\S.*?\s+([\d.]+)\s+([\deE.+-]+)\s+([\deE.+-]+)\s+([\d.-]+)\s", l)
                        if m:
                            prob, ev, sc = float(m.group(1)), float(m.group(2)), float(m.group(4)); break
                out.append(dict(group=g, analysis="c_hhalign", target_class=rn, metric="probability", value=prob,
                                detail=f"E={ev}; score={sc}"))
    else:
        out.append(dict(group="all", analysis="c_hhalign", target_class="NA", metric="not_run", value=np.nan,
                        detail="HH-suite not installed in env adhesome-antigen"))
    R = pd.DataFrame(out)
    R.to_csv(RES / "nontaeniid_candidate_bridging.tsv", sep="\t", index=False, na_rep="NA")
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120); pd.set_option("display.max_rows", 400)
    print(R.to_string())


if __name__ == "__main__":
    main()
