#!/usr/bin/env python3
"""R1 step 3b/4: apply the domain-level rule (22_classify_units.py) to the 15 proteomes and to the
genome-locus proteins of the 13 genomes; margin sweep (R3-40), Z effect of the round-0 rule (R3-06),
old-vs-new membership, per-species counts with artefact checks (R1-05), union gene list (R2-20),
rule-vs-cluster concordance (R1-02).

Run: nice -n 10 python3 -I workflow/10_antigen_family/25_apply_rule.py
Outputs: see docs/r1_membership.md (results/antigen_family/*.tsv; per-input classifier tables in
data/antigen_family/r1/classify/).
"""
import collections, gzip, hashlib, importlib.util, re
import os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
# working roots (override for a clean re-run: R1_WORKDIR, R1_RESULTS)
R1 = Path(os.environ.get("R1_WORKDIR", ROOT / "data/antigen_family/r1"))
RESDIR = Path(os.environ.get("R1_RESULTS", ROOT / "results/antigen_family"))
spec = importlib.util.spec_from_file_location("r1c", ROOT / "workflow/10_antigen_family/22_classify_units.py")
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
RES = RESDIR
OLD = ROOT / "data/antigen_family/round0_snapshot/results_antigen_family"
CL = R1 / "classify"; CL.mkdir(parents=True, exist_ok=True)
TAGS = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra", "hmic", "mcor",
        "sman", "smed", "mlig", "hsap", "sscr"]
TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
LOCUS_TAGS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun", "tsag", "tasi", "tmul", "htae", "emul", "egra",
              "hmic", "mcor", "ssol"]
MARGINS = [0, 5, 10, 20]
GROUP_CLASSES = ["OAF_member", "oncA_like", "OAF_oncA_mixed", "family_associated_noFnIII"]
GFF = {"tsol_wbps": "data/rnaseq/ref/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz",
       "tsol_gb": "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz",
       "tsag": "data/annotation/raw/wbps/taenia_saginata.PRJNA71493/taenia_saginata.PRJNA71493.WBPS19.annotations.gff3.gz",
       "tasi": "data/annotation/raw/wbps/taenia_asiatica.PRJNA299871/taenia_asiatica.PRJNA299871.WBPS19.annotations.gff3.gz",
       "tmul": "data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz",
       "htae": "data/annotation/raw/wbps/hydatigera_taeniaeformis.PRJEB534/hydatigera_taeniaeformis.PRJEB534.WBPS19.annotations.gff3.gz",
       "emul": "data/annotation/raw/wbps/echinococcus_multilocularis.PRJEB122/echinococcus_multilocularis.PRJEB122.WBPS19.annotations.gff3.gz",
       "egra": "data/annotation/raw/wbps/echinococcus_granulosus.PRJNA754835/echinococcus_granulosus.PRJNA754835.WBPS19.annotations.gff3.gz",
       "hmic": "data/annotation/raw/wbps/hymenolepis_microstoma.PRJEB124/hymenolepis_microstoma.PRJEB124.WBPS19.annotations.gff3.gz",
       "mcor": "data/annotation/raw/wbps/mesocestoides_corti.PRJEB510/mesocestoides_corti.PRJEB510.WBPS19.annotations.gff3.gz"}
TANDEM_MAX_RANK_GAP = 2  # <= 1 intervening gene


# ------------------------------------------------------------------ run classifier
def run_all():
    for t in TAGS:
        if not (CL / f"{t}.proteins.tsv").exists():
            print("classify", t, flush=True)
            C.classify(ROOT / f"data/proteomes/{t}.longest_isoform.faa", t, CL / t)
    seqs = C.read_fasta(ROOT / "data/antigen_family/loci/locus_proteins.faa")
    for t in LOCUS_TAGS:
        if (CL / f"loci_{t}.proteins.tsv").exists():
            continue
        sub = {k: v.replace("*", "X") for k, v in seqs.items() if k.split(":")[0] == t}
        C.write_fasta(sub, CL / f"loci_{t}.faa")
        print("classify loci", t, len(sub), flush=True)
        C.classify(CL / f"loci_{t}.faa", t, CL / f"loci_{t}")


def load(prefix_list):
    P = pd.concat([pd.read_csv(CL / f"{p}.proteins.tsv", sep="\t") for p in prefix_list], ignore_index=True)
    U = pd.concat([pd.read_csv(CL / f"{p}.units.tsv", sep="\t").assign(input=p) for p in prefix_list], ignore_index=True)
    return P, U


# ------------------------------------------------------------------ margin / minimum-score sweeps
def subclasses():
    return sorted(C.load_reference().ref_subclass.unique())


def reclass(U, P, R, margin=None, incl_same_species=False, min_override=None):
    sfx = "_incl_same_species" if incl_same_species else ""
    subs = subclasses()
    B = U[[f"best_{c}_bits{sfx}" for c in subs]].copy(); B.columns = subs
    cls, top, best, marg, _ = C.call_units(B, R, margin, min_override)
    V = U[["protein", "input"]].copy(); V["cls"] = cls.values; V["top"] = top.values
    out = {}
    for p, g in V.groupby("protein"):
        tu = [t for c, t in zip(g.cls, g.top) if c == "unassigned"]
        out[p] = C.protein_class(list(g.cls), tu, True, np.nan, R)
    fc = P.protein.map(out)
    fc = fc.where(fc.notna(), P.family_class.where(P.family_class.isin(["family_associated_noFnIII", "none"]), "none"))
    return fc


def _count_row(fc, P, t, **kw):
    s = fc[P.tag == t]
    r = dict(tag=t, **kw)
    for c in ["OAF_member", "oncA_like", "OAF_oncA_mixed", "FnIII_ambiguous", "generic_FnIII", "family_associated_noFnIII"]:
        r[f"n_{c}"] = int((s == c).sum())
    r["n_OAF_sensu_stricto_incl_mixed"] = r["n_OAF_member"] + r["n_OAF_oncA_mixed"]
    r["n_oncA_like_incl_mixed"] = r["n_oncA_like"] + r["n_OAF_oncA_mixed"]
    r["n_union_OAF_oncA"] = r["n_OAF_member"] + r["n_oncA_like"] + r["n_OAF_oncA_mixed"]
    return r


def margin_sweep(P, U, R):
    rows = []
    for incl in [False, True]:
        for m in MARGINS:
            fc = reclass(U, P, R, m, incl)
            for t in TAGS:
                rows.append(_count_row(fc, P, t, margin_bits=m, same_species_reference_excluded=not incl,
                                       production=(m == R["margin_bits"] and not incl)))
    S = pd.DataFrame(rows)
    S.to_csv(RES / "membership_margin_sweep.tsv", sep="\t", index=False)
    return S


def minscore_sweep(P, U, R):
    """flat minimum class score 25/30/40/50 bits for every class vs the production per-class L_G floors."""
    rows = []
    for incl in [False, True]:
        for floor in [25, 30, "L_G", 40, 50]:
            fc = reclass(U, P, R, None, incl, None if floor == "L_G" else float(floor))
            for t in TAGS:
                rows.append(_count_row(fc, P, t, min_score=("per-class ceil(L_G): OAF %d, oncA_N/C %d, oncA_M %d" %
                                                            (R["min_bits_OAF"], R["min_bits_oncA_N"], R["min_bits_oncA_M"])
                                                            if floor == "L_G" else f"{floor} bits (all classes)"),
                                       same_species_reference_excluded=not incl,
                                       production=(floor == "L_G" and not incl)))
    S = pd.DataFrame(rows)
    S.to_csv(RES / "membership_minscore_sweep.tsv", sep="\t", index=False)
    return S


def margin_distribution(U):
    """margins of units whose top class is OAF or oncA_like (production scoring), 2-bit bins."""
    V = U[U.input.isin(TAGS)].copy()
    V["group"] = np.where(V.tag.isin(TAENIID), "taeniid", np.where(V.tag.isin(["hmic", "mcor"]), "other_cestode", "non_cestode"))
    bins = list(range(-60, 62, 2))
    V["margin_bin"] = pd.cut(V.margin.clip(-60, 59.9), bins, right=False)
    D = V.groupby(["top_class", "group", "margin_bin"], observed=False).size().rename("n_units").reset_index()
    D["margin_bin_left"] = [b.left for b in D.margin_bin]
    D = D.drop(columns="margin_bin")
    D.to_csv(RES / "unit_margin_distribution.tsv", sep="\t", index=False)
    return V


# ------------------------------------------------------------------ old rule / Z effect
def old_table():
    o = pd.read_csv(OLD / "profile_specificity.tsv", sep="\t", index_col=0)
    m = {"OAF core family": "OAF_member", "oncA-like (separate group)": "oncA_like",
         "generic FnIII (Pfam fn3 GA)": "generic_FnIII_PfamGA", "profile hit, closer to generic FnIII": "profile_hit_closer_to_generic",
         "other": "other"}
    o["old_class"] = o.category.map(m)
    return o


def z_effect(R):
    """Round-0 rule re-evaluated with fixed Z (hmmsearch of OAF_subfamilies.hmm, -Z 250000) vs the
    original per-proteome Z; RBH part unchanged (its blastp/phmmer DB is fixed)."""
    o = old_table()
    W = R1 / "work"; W.mkdir(parents=True, exist_ok=True)
    tbl = W / "oldrule_fixedZ.tbl"
    if not tbl.exists():
        C.sh(f"cat {' '.join(str(ROOT / f'data/proteomes/{t}.longest_isoform.faa') for t in TAGS)} > {W}/all15.faa")
        C.sh(f"hmmsearch --cpu 2 -Z {int(R['hmmer_fixed_Z'])} -E 1 --noali -o /dev/null --tblout {tbl}.tmp "
             f"{ROOT}/data/antigen_family/profiles/OAF_subfamilies.hmm {W}/all15.faa && mv {tbl}.tmp {tbl}")
        (W / "all15.faa").unlink()
    rows = []
    for l in open(tbl):
        if not l.startswith("#"):
            x = l.split(); rows.append((x[0], x[2], float(x[4]), float(x[5])))
    f = pd.DataFrame(rows, columns=["protein", "hmm", "E_fixedZ", "bits"]).sort_values(
        ["protein", "bits", "hmm"], ascending=[True, False, True], kind="mergesort").drop_duplicates("protein").set_index("protein")
    nseq = {t: sum(1 for l in open(ROOT / f"data/proteomes/{t}.longest_isoform.faa") if l.startswith(">")) for t in TAGS}
    CORE = ["OAF18", "OAF16", "OAF45W", "OAF31", "OAF95", "OAFhtB"]
    o["Z_per_proteome"] = o.tag.map(nseq)
    o["best_subfamily_E_fixedZ"] = f.E_fixedZ.reindex(o.index)
    o["best_subfamily_E_fixedZ_calc"] = o.best_subfamily_E * R["hmmer_fixed_Z"] / o.Z_per_proteome
    hmm_fix = o.best_subfamily_E_fixedZ <= 1e-5
    o["old_member_fixedZ"] = hmm_fix & o.best_subfamily_hmm.isin(CORE) & (o.best_core_bits > o.best_background_bits)
    o["old_oncA_fixedZ"] = hmm_fix & (o.best_subfamily_hmm == "OAFhtA") & (o.best_oncA_bits > o.best_background_bits)
    ch = o[(o.family_member != o.old_member_fixedZ) | (o.oncA_like != o.old_oncA_fixedZ)].copy()
    ch["call_per_proteome_Z"] = np.where(ch.family_member, "OAF_member", np.where(ch.oncA_like, "oncA_like", "not_member"))
    ch["call_fixed_Z"] = np.where(ch.old_member_fixedZ, "OAF_member", np.where(ch.old_oncA_fixedZ, "oncA_like", "not_member"))
    ch["gene_id"] = [i.split("|")[1] for i in ch.index]
    ch["bits_threshold_equiv_note"] = "E<=1e-5 at per-proteome Z vs Z=250000"
    cols = ["tag", "gene_id", "length", "Z_per_proteome", "best_subfamily_hmm", "best_subfamily_bits", "best_subfamily_E",
            "best_subfamily_E_fixedZ", "best_subfamily_E_fixedZ_calc", "core_minus_background_bits", "call_per_proteome_Z", "call_fixed_Z"]
    ch.index.name = "protein"
    ch[cols].sort_values(["tag", "gene_id"]).to_csv(RES / "membership_Z_effect.tsv", sep="\t", na_rep="NA")
    return o, ch


# ------------------------------------------------------------------ gene order / artefacts
def gene_order(tag):
    p = GFF.get(tag)
    if not p or not (ROOT / p).exists():
        return {}
    genes = []
    with gzip.open(ROOT / p, "rt") as f:
        for l in f:
            if l.startswith("#"):
                continue
            x = l.split("\t")
            if len(x) < 9 or x[2] != "gene":
                continue
            a = dict(kv.split("=", 1) for kv in x[8].strip().split(";") if "=" in kv)
            gid = a.get("locus_tag") or a.get("Name") or a.get("ID", "").replace("gene:", "")
            genes.append((x[0], int(x[3]), gid))
    genes.sort()
    order, last, k = {}, None, 0
    for ctg, s, gid in genes:
        k = k + 1 if ctg == last else 0
        last = ctg
        order[gid] = (ctg, k)
    return order


def artefacts(P, seqs_by_tag, members_mask, tag):
    m = P[members_mask & (P.tag == tag)]
    seqs = seqs_by_tag[tag]
    s = [seqs.get(p, "") for p in m.protein]
    cnt = collections.Counter(s)
    dup = sum(1 for x in s if cnt[x] > 1)
    order = gene_order(tag)
    pos = [order.get(g) for g in m.gene_id]
    known = [(c, k) for c in pos if c is not None for k in [c[1]]]
    tandem = 0
    if pos and any(x is not None for x in pos):
        bycontig = collections.defaultdict(list)
        for x in pos:
            if x is not None:
                bycontig[x[0]].append(x[1])
        for ks in bycontig.values():
            ks.sort()
            for i, k in enumerate(ks):
                if (i > 0 and k - ks[i - 1] <= TANDEM_MAX_RANK_GAP) or (i < len(ks) - 1 and ks[i + 1] - k <= TANDEM_MAX_RANK_GAP):
                    tandem += 1
        n_pos = sum(1 for x in pos if x is not None)
    else:
        tandem, n_pos = np.nan, 0
    fl = m.integrity_flags.fillna("")
    return dict(n_exact_duplicate_proteins=dup, n_in_tandem_arrays=tandem, n_with_gene_position=n_pos,
                n_possible_split_model=int(fl.str.contains("possible_split_model").sum()),
                n_possible_merged_model=int(fl.str.contains("possible_merged_model").sum()),
                n_unit_truncated=int(fl.str.contains("unit_truncated").sum()))


def counts_by_species(P, o, seqs_by_tag):
    rows = []
    nseq = {t: len(seqs_by_tag[t]) for t in TAGS}
    for t in TAGS:
        p = P[P.tag == t]; oo = o[o.tag == t]
        r = dict(tag=t, species=C.SPECIES[t], annotation=("GenBank GCA_001870725.1" if t == "tsol_gb" else "WBPS19" if t in TAENIID + ["hmic", "mcor", "sman", "smed", "mlig"] else "UniProt/Ensembl reference proteome"),
                 genes_in_proteome=nseq[t],
                 old_OAF_members=int(oo.family_member.sum()), old_oncA_like=int(oo.oncA_like.sum()))
        for c in ["OAF_member", "oncA_like", "OAF_oncA_mixed", "family_associated_noFnIII", "FnIII_ambiguous", "generic_FnIII"]:
            r[f"new_{c}"] = int((p.family_class == c).sum())
        oaf = p[p.family_class.isin(["OAF_member", "OAF_oncA_mixed"])]
        onc = p[p.family_class.isin(["oncA_like", "OAF_oncA_mixed"])]
        r["OAF_genes_total"] = len(oaf)
        r["OAF_only"] = int(oaf.architecture.str.startswith("OAF_only").sum())
        r["OAF_canonical_small_antigen"] = int(oaf.canonical_small_antigen.astype(str).eq("True").sum())
        r["OAF_with_generic_FnIII_units"] = int((oaf.n_generic_units > 0).sum())
        r["OAF_oncA_mixed"] = int((oaf.family_class == "OAF_oncA_mixed").sum())
        r["oncA_like_genes_total"] = len(onc)
        r["oncA_only"] = int(onc.architecture.str.startswith("oncA_only").sum())
        r["oncA_like_with_generic_FnIII_units"] = int((onc.n_generic_units > 0).sum())
        r["family_associated_noFnIII"] = int((p.family_class == "family_associated_noFnIII").sum())
        for c in ["OAF_genes_total", "OAF_only", "OAF_canonical_small_antigen", "OAF_with_generic_FnIII_units", "OAF_oncA_mixed",
                  "oncA_like_genes_total", "oncA_only", "oncA_like_with_generic_FnIII_units", "family_associated_noFnIII"]:
            r[f"{c}_per_10k_genes"] = round(r[c] / nseq[t] * 1e4, 2)
        r["new_OAF_sensu_stricto_incl_mixed"] = r["new_OAF_member"] + r["new_OAF_oncA_mixed"]
        r["new_oncA_like_incl_mixed"] = r["new_oncA_like"] + r["new_OAF_oncA_mixed"]
        r["new_union_OAF_oncA"] = r["new_OAF_member"] + r["new_oncA_like"] + r["new_OAF_oncA_mixed"]
        for c in ["old_OAF_members", "old_oncA_like", "new_OAF_member", "new_oncA_like", "new_OAF_oncA_mixed",
                  "new_family_associated_noFnIII", "new_generic_FnIII", "new_union_OAF_oncA"]:
            r[f"{c}_per_10k_genes"] = round(r[c] / nseq[t] * 1e4, 2)
        for grp, mask in [("OAF", P.family_class.isin(["OAF_member", "OAF_oncA_mixed"])),
                          ("oncA_like", P.family_class.isin(["oncA_like", "OAF_oncA_mixed"]))]:
            for k, v in artefacts(P, seqs_by_tag, mask, t).items():
                r[f"{grp}_{k}"] = v
        rows.append(r)
    D = pd.DataFrame(rows)
    D.columns = [c.replace("old_", "round0_", 1) if c.startswith("old_") else c.replace("new_", "final_", 1) if c.startswith("new_") else c
                 for c in D.columns]
    D.to_csv(RES / "family_counts_by_species_r1.tsv", sep="\t", index=False, na_rep="NA")
    return D


# ------------------------------------------------------------------ WBPS / GenBank
def wbps_gb_concordance(P):
    cw = pd.read_csv(ROOT / "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", sep="\t")
    w = P[P.tag == "tsol_wbps"].set_index("gene_id"); g = P[P.tag == "tsol_gb"].set_index("gene_id")
    fam = set(GROUP_CLASSES)
    rows = []
    for r in cw.itertuples():
        wb = r.validated_wbps_gene if isinstance(r.validated_wbps_gene, str) else None
        gc = g.family_class.get(r.tsol_gb_gene, "none")
        wc = w.family_class.get(wb, "none") if wb else "no_validated_partner"
        if gc in fam or wc in fam:
            rows.append(dict(tsol_gb_gene=r.tsol_gb_gene, len_gb=r.len_gb, tsol_wbps_gene=wb or "NA",
                             len_wbps=w.length.get(wb, np.nan) if wb else np.nan, relation=r.validated_relation,
                             class_gb=gc, class_wbps=wc, concordant=gc == wc,
                             units_gb=g.units.get(r.tsol_gb_gene, "NA"), units_wbps=w.units.get(wb, "NA") if wb else "NA"))
    T = pd.DataFrame(rows)
    T.to_csv(RES / "membership_wbps_gb_concordance.tsv", sep="\t", index=False, na_rep="NA")
    return T


# ------------------------------------------------------------------ old vs new
COMPARABLE = {"OAF_member": "OAF_member", "oncA_like": "oncA_like"}


def reason(r):
    oc, nc = r.old_class, r.family_class
    if nc == "family_associated_noFnIII":
        return "no FnIII unit (whole-protein old test matched signal peptide/tail only); full-length prototype HMM hit"
    if nc == "none":
        return "no FnIII-like unit and no full-length prototype-HMM hit >= threshold"
    if nc in ("OAF_member", "OAF_oncA_mixed") and oc != "OAF_member":
        return (f"unit-level: >=1 unit closer to OAF reference units (margin {r.best_OAF_unit_margin}) "
                f"whereas whole-protein old test gave {oc}")
    if nc == "oncA_like" and oc != "oncA_like":
        return f"unit-level: >=1 unit closer to oncA-like reference units (margin {r.best_oncA_like_unit_margin}); old {oc}"
    if oc == "OAF_member" and nc in ("generic_FnIII", "FnIII_ambiguous"):
        return f"no unit passes the OAF test (unit classes {r.unit_classes}; units {r.units})"
    if oc == "OAF_member" and nc == "oncA_like":
        return "units closer to oncA-like than to OAF reference units"
    if oc == "oncA_like" and nc in ("generic_FnIII", "FnIII_ambiguous"):
        return f"no unit passes the oncA-like test (unit classes {r.unit_classes})"
    if nc == "OAF_oncA_mixed":
        return "units of both groups in one model"
    return f"{oc} -> {nc}"


def main():
    R = C.rule()
    run_all()
    P, U = load(TAGS)
    seqs_by_tag = {t: C.read_fasta(ROOT / f"data/proteomes/{t}.longest_isoform.faa") for t in TAGS}
    o, zch = z_effect(R)
    P = P.merge(o[["old_class", "best_subfamily_hmm", "best_subfamily_bits", "core_minus_background_bits", "confidence"]]
                .rename(columns={"best_subfamily_hmm": "old_best_subfamily_hmm", "best_subfamily_bits": "old_best_subfamily_bits",
                                 "core_minus_background_bits": "old_core_minus_background_bits", "confidence": "old_confidence"}),
                left_on="protein", right_index=True, how="left")
    P["old_class"] = P.old_class.fillna("not_in_round0_table")
    # proteins that were old members/oncA-like but have no row now (no unit, no full-length hit)
    miss = o[(o.family_member | o.oncA_like) & ~o.index.isin(P.protein)]
    if len(miss):
        add = pd.DataFrame({"protein": miss.index, "tag": miss.tag, "gene_id": [i.split("|")[1] for i in miss.index],
                            "length": miss.length, "family_class": "none", "old_class": miss.old_class,
                            "integrity_flags": "none", "n_units": 0})
        P = pd.concat([P, add], ignore_index=True)
    P = P.sort_values(["tag", "gene_id"]).reset_index(drop=True)
    # ---- tables
    keep = ["protein", "tag", "gene_id", "length", "family_class", "family_class_incl_same_species",
            "call_depends_on_same_species_exclusion", "architecture", "canonical_small_antigen", "unit_order", "n_units", "n_OAF_units",
            "n_oncA_like_units", "n_generic_units", "n_unassigned_units", "unit_classes", "units", "unit_coverages",
            "best_OAF_unit_margin", "best_oncA_like_unit_margin", "full_hmm_best", "full_hmm_seq_bits", "full_hmm_hit",
            "signal_peptide_deepsig", "integrity_flags", "old_class", "old_best_subfamily_hmm", "old_core_minus_background_bits",
            "old_confidence"]
    P[keep].to_csv(RES / "profile_specificity.tsv", sep="\t", index=False, na_rep="NA")
    P[P.family_class.isin(["OAF_member", "OAF_oncA_mixed"])][keep].to_csv(RES / "proteome_family_members.tsv", sep="\t", index=False, na_rep="NA")
    P[P.family_class.isin(["oncA_like", "OAF_oncA_mixed"])][keep].to_csv(RES / "proteome_oncA_like.tsv", sep="\t", index=False, na_rep="NA")
    un = P[P.family_class.isin(GROUP_CLASSES)].copy()
    un["species"] = un.tag.map(C.SPECIES)
    un[["gene_id", "tag", "species", "protein"] + keep[3:]].to_csv(RES / "family_union_genes.tsv", sep="\t", index=False, na_rep="NA")
    ch = P[(P.family_class.map(lambda c: COMPARABLE.get(c, "x" + c)) != P.old_class)
           & ~((P.old_class.isin(["generic_FnIII_PfamGA", "profile_hit_closer_to_generic", "other", "not_in_round0_table"]))
               & P.family_class.isin(["generic_FnIII", "FnIII_ambiguous", "none"]))].copy()
    ch["reason"] = [reason(r) for r in ch.itertuples()]
    ch[["protein", "tag", "gene_id", "length", "old_class", "family_class", "old_core_minus_background_bits",
        "best_OAF_unit_margin", "best_oncA_like_unit_margin", "unit_classes", "units", "integrity_flags", "reason"]] \
        .to_csv(RES / "membership_old_vs_new.tsv", sep="\t", index=False, na_rep="NA")
    D = counts_by_species(P, o, seqs_by_tag)
    S = margin_sweep(P, U, R)
    margin_distribution(U)
    print(D[["tag", "round0_OAF_members", "OAF_genes_total", "OAF_only", "OAF_canonical_small_antigen", "OAF_with_generic_FnIII_units",
             "OAF_oncA_mixed", "round0_oncA_like", "oncA_like_genes_total", "oncA_only", "oncA_like_with_generic_FnIII_units",
             "family_associated_noFnIII", "final_FnIII_ambiguous", "final_generic_FnIII"]].to_string())
    print(S[S.same_species_reference_excluded].pivot(index="tag", columns="margin_bits", values="n_OAF_sensu_stricto_incl_mixed").to_string())
    print("Z effect changes:", len(zch))
    # ---- loci
    LP, LU = load([f"loci_{t}" for t in LOCUS_TAGS])
    L = pd.read_csv(ROOT / "data/antigen_family/loci/all_loci.tsv", sep="\t")
    LP["locus"] = LP.protein
    M = L[["locus", "tag", "source", "contig", "start", "end", "strand", "class", "subfamily", "best_query", "contig_edge"]] \
        .rename(columns={"class": "old_class", "subfamily": "old_subfamily"}).merge(
        LP[["locus", "length", "family_class", "family_class_incl_same_species", "call_depends_on_same_species_exclusion",
            "architecture", "canonical_small_antigen", "unit_order", "n_units", "n_OAF_units", "n_oncA_like_units",
            "n_generic_units", "unit_classes", "units", "unit_coverages", "best_OAF_unit_margin", "best_oncA_like_unit_margin",
            "full_hmm_best", "full_hmm_seq_bits", "integrity_flags"]], on="locus", how="left")
    M["family_class"] = M.family_class.fillna("none")
    M.to_csv(RES / "locus_membership_r1.tsv", sep="\t", index=False, na_rep="NA")
    print(M.groupby(["tag", "family_class"]).size().unstack(fill_value=0).to_string())
    # new proteome members absent from the old miniprot query set
    q = C.read_fasta(ROOT / "data/antigen_family/search/family_queries.fa")
    qseq = set(q.values())
    qid = {k.split("|")[0].replace("~", "|") for k in q}
    nm = un[un.family_class.isin(["OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII"])].copy()
    nm["in_old_query_set"] = [p in qid or seqs_by_tag[t].get(p, "").rstrip("*") in qseq for p, t in zip(nm.protein, nm.tag)]
    nm = nm[~nm.in_old_query_set]
    nm[["protein", "tag", "gene_id", "length", "family_class", "old_class", "units", "integrity_flags"]] \
        .to_csv(R1 / "new_members_not_in_old_miniprot_queries.tsv", sep="\t", index=False, na_rep="NA")
    print("new members not in old miniprot queries:", len(nm), nm.groupby(["tag", "family_class"]).size().to_dict())
    # ---- concordance rule vs cluster
    D2 = pd.read_csv(R1 / "reference/cluster_derived_classes.tsv", sep="\t").set_index("unit_id")
    cat = pd.read_csv(RES / "fn3_units.tsv", sep="\t")
    key = dict(zip(cat.protein + "|" + cat.unit_start.astype(str) + "|" + cat.unit_end.astype(str), cat.unit_id))
    V = U[U.input.isin(TAGS)].copy()
    V["catalogue_unit"] = (V.protein + "|" + V.unit_start.astype(str) + "|" + V.unit_end.astype(str)).map(key)
    rows = []
    for g in D2.columns:
        x = V[V.catalogue_unit.notna()]
        cc = x.catalogue_unit.map(D2[g])
        for incl, col in [(False, "unit_class"), (True, "unit_class_incl_same_species")]:
            t = pd.crosstab(x[col], cc)
            for rc in t.index:
                for kc in t.columns:
                    rows.append(dict(granularity=g, same_species_reference_excluded=not incl, rule_unit_class=rc,
                                     cluster_derived_class=kc, n_units=int(t.loc[rc, kc])))
    CC = pd.DataFrame(rows)
    CC.to_csv(RES / "fn3_rule_cluster_concordance.tsv", sep="\t", index=False)
    MS = minscore_sweep(P, U, R)
    print(MS[MS.same_species_reference_excluded].pivot(index="tag", columns="min_score", values="n_OAF_sensu_stricto_incl_mixed").to_string())
    print(MS[MS.same_species_reference_excluded].pivot(index="tag", columns="min_score", values="n_oncA_like_incl_mixed").to_string())
    T = wbps_gb_concordance(P)
    print("WBPS/GB pairs involving family classes:", len(T), "discordant:", (~T.concordant).sum())
    print(T[~T.concordant].to_string())
    print("units in classifier runs not in catalogue:", V.catalogue_unit.isna().sum(), "of", len(V))


if __name__ == "__main__":
    main()
