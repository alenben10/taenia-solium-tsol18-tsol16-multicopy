#!/usr/bin/env python
"""How much does the InterProScan CANDIDATE prefilter (02_select_ips_candidates.py) miss? (R3-23)

(a) No-compute truth sets: UniProt InterPro cross-references (UniProt 2026_04, InterPro 111.0; already on disk,
    data/topology/uniprot/, fetched by 03_fetch_annotations.sh) for human UP000005640, pig UP000008227 and the
    T. solium GenBank proteome UP001732900 (= gene set tsol_gb; mapped by ORF name). Truth for family F = a
    protein of the one-protein-per-gene set whose UniProt entry carries an InterPro accession listed for F in
    config/adhesion_families.tsv (+ family_definition_supplement.tsv). Prefilter recall = fraction of truth
    proteins in data/interpro/candidates/candidates.tsv, split into
      pfam_ga_hit     the protein has a Pfam-GA domain of F anyway (counted for F without InterProScan)
      non_pfam_only   no Pfam-GA domain of F: only InterProScan could have found it -> what the prefilter is for
    Caveats: UniProt's InterPro (111.0) differs from InterProScan's (109.0); an InterPro ENTRY in UniProt may
    rest on a member-database signature that our InterProScan run does not use (we run SMART, PROSITE profiles,
    CDD, Gene3D, SUPERFAMILY, PANTHER; Pfam comes from workflow/05_domains; PRINTS, PIRSF, NCBIfam, HAMAP,
    SFLD, ProDom, PROSITE patterns are not run), so "truth" over-states what the pipeline could ever find:
    recall here is a LOWER bound for the prefilter step alone.
(b) Random sample: full InterProScan (04_run_ips_ascertainment.sh) on 500 random NON-candidate proteins each of
    smed and tsag (04_ips_ascertainment_sample.py, seed 20261211). A non-candidate is MISSED for family F if
    InterProScan reports a non-Pfam member-database match whose integrated InterPro entry is one of F's
    accessions (exactly the ipr_other rule of 30_assign_families.py; legacy_not_adhesion families do not make a
    gene part of the adhesome). Non-candidates by construction have no adhesion Pfam evidence (GA or sub-GA) and
    no antigen homology, so every such gene would be a NEW adhesome gene. Rates with exact (Clopper-Pearson)
    95 % CIs, extrapolated to all non-candidates of the species (point and upper bound), compared with the
    permissive family counts; and an upper-bound check of the calls (ips_ascertainment_call_check.tsv):
      depletion: add the upper bound of missed genes (rate x non-candidates, from the tsag sample) to EVERY
                 Taeniidae set, nothing to the comparators;   expansion: add the upper bound from the smed
                 sample to every non-taeniid flatworm set, nothing to the Taeniidae; then re-apply the legacy rule
                 (per 10k genes, mlig collapsed and excluded).
    Partial results are used if not all chunks are finished (n_sampled_done is reported).
Outputs: results/adhesome/ips_ascertainment.tsv, results/adhesome/ips_ascertainment_call_check.tsv,
         results/adhesome/ips_ascertainment.run.json
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

sys.path.insert(0, str(Path(__file__).resolve().parent))
import comparative_lib as cl  # noqa: E402

R = cl.R
O = R / "results/adhesome"
A = R / "data/interpro/ascertainment"
UP = {"hsap": ("hsap.UP000005640.tsv", "protein"), "sscr": ("sscr.UP000008227.tsv", "protein"),
      "tsol_gb": ("UP001732900.tsv", "orf")}


def clopper_pearson(k, n, alpha=0.05):
    """Exact two-sided (1 - alpha) CI for a binomial proportion."""
    if n == 0:
        return (np.nan, np.nan)
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


def family_maps():
    fam = pd.read_csv(R / "config/adhesion_families.tsv", sep="\t", dtype=str).fillna("")
    sup = pd.read_csv(R / "workflow/08_adhesome/family_definition_supplement.tsv", sep="\t", dtype=str).fillna("")
    fam = fam[fam.tier != "legacy_not_adhesion"]
    ipr, pf = defaultdict(set), defaultdict(set)
    for r in fam.itertuples():
        for a in filter(None, r.interpro_accessions.split(";")):
            ipr[a].add(r.family_id)
        for a in filter(None, r.pfam_accessions.split(";")):
            pf[a].add(r.family_id)
    for r in sup.itertuples():
        if r.family_id not in set(fam.family_id):
            continue
        for a in filter(None, r.add_interpro_accessions.split(";")):
            ipr[a].add(r.family_id)
        for a in filter(None, r.add_pfam_accessions.split(";")):
            pf[a].add(r.family_id)
    return list(fam.family_id), ipr, pf


RUN_DBS = {"smart": "SMART", "profile": "PROSITE", "cdd": "CDD", "panther": "PANTHER", "cathgene3d": "Gene3D"}


def signature_map(ipr):
    """Member signatures (of the databases our InterProScan run uses) of each config InterPro entry, from the
    InterPro API entry JSONs on disk (data/interpro/api; InterPro 111.0). Gene3D ids without 'G3DSA:'."""
    sig = defaultdict(set)
    for a, fs in ipr.items():
        p = R / f"data/interpro/api/{a}.json"
        if not p.exists():
            continue
        md = (json.load(open(p))["metadata"].get("member_databases") or {})
        for db, sigs in md.items():
            if db in RUN_DBS:
                for s_ in sigs:
                    for f in fs:
                        sig[s_.replace("G3DSA:", "")].add(f)
    return sig


def pfam_families(tag, pf):
    d = pd.read_csv(R / f"results/domains/{tag}.pfam.tsv", sep="\t", usecols=["seq_id", "pfam_acc"])
    out = defaultdict(set)
    for s, a in zip(d.seq_id, d.pfam_acc):
        for f in pf.get(a, ()):
            out[s].add(f)
    return out


XREF = {"hsap": "data/interpro/ascertainment/uniprot/hsap.UP000005640.xrefs.tsv",
        "sscr": "data/interpro/ascertainment/uniprot/sscr.UP000008227.xrefs.tsv",
        "tsol_gb": "data/topology/uniprot/UP001732900.tsv"}


def part_a(fams, ipr, pf, cand):
    rows = []
    sigmap = signature_map(ipr)
    for tag, (fn, how) in UP.items():
        up = pd.read_csv(R / f"data/topology/uniprot/{fn}", sep="\t", dtype=str).fillna("")
        xr = pd.read_csv(R / XREF[tag], sep="\t", dtype=str).fillna("")
        sigcols = [c for c in ("SMART", "PROSITE", "CDD", "PANTHER", "Gene3D") if c in xr.columns]
        sig_of = {}
        keys_ = xr["Entry"] if how == "protein" else xr["Gene Names (ORF)"]
        for j, k_ in enumerate(keys_):
            ss = {x for c in sigcols for x in xr[c].iat[j].split(";") if x}
            for kk in k_.split():
                sig_of.setdefault(kk, ss)
        seqs = [l[1:].split()[0] for l in open(R / f"data/proteomes/{tag}.longest_isoform.faa") if l.startswith(">")]
        if how == "protein":
            key = {s: s.split("|")[2] for s in seqs}
            upi = dict(zip(up.Entry, up.InterPro))
        else:
            key = {s: s.split("|")[1] for s in seqs}
            upi = {}
            for orf, i in zip(up["Gene Names (ORF)"], up.InterPro):
                for o in orf.split():
                    upi.setdefault(o, i)
        pff = pfam_families(tag, pf)
        cs = set(cand.loc[cand.species_tag == tag, "seq_id"])
        truth = defaultdict(lambda: defaultdict(list))
        n_mapped = 0
        for s in seqs:
            i = upi.get(key[s])
            if i is None:
                continue
            n_mapped += 1
            fs = {f for a in filter(None, i.split(";")) for f in ipr.get(a, ())}
            att = {f for x in sig_of.get(key[s], ()) for f in sigmap.get(x, ())}
            for f in fs:
                truth[f]["pfam_ga_hit" if f in pff.get(s, set()) else "non_pfam_only"].append(s)
                if f not in pff.get(s, set()) and f in att:
                    truth[f]["non_pfam_attainable"].append(s)
        for f in fams + ["ANY_FAMILY"]:
            for st in ("pfam_ga_hit", "non_pfam_only", "non_pfam_attainable", "all"):
                if f == "ANY_FAMILY":
                    if st == "all":
                        pool = {s for ff in truth for k in ("pfam_ga_hit", "non_pfam_only") for s in truth[ff][k]}
                    else:   # a protein counts in a stratum if it is so for >= 1 family
                        pool = {s for ff in truth for s in truth[ff][st]}
                else:
                    pool = (set(truth[f]["pfam_ga_hit"] + truth[f]["non_pfam_only"]) if st == "all"
                            else set(truth[f][st]))
                n = len(pool)
                if n == 0 and f != "ANY_FAMILY":
                    continue
                k = len(pool & cs)
                lo, hi = clopper_pearson(k, n)
                rows.append(dict(layer="a_uniprot_interpro_truth", species_tag=tag, family_id=f, stratum=st,
                                 signature_dbs_available=("+".join(sigcols) if st == "non_pfam_attainable" else ""),
                                 n_truth=n, n_in_candidates=k, recall=round(k / n, 4) if n else np.nan,
                                 recall_ci95_lo=round(lo, 4), recall_ci95_hi=round(hi, 4),
                                 missed_examples=",".join(sorted(s.split("|")[1] for s in pool - cs)[:10]),
                                 n_proteins_mapped_to_uniprot=n_mapped, n_proteins=len(seqs)))
    return rows


def read_ips(path):
    cols = ["seq_id", "md5", "length", "analysis", "sig_acc", "sig_desc", "start", "end", "score", "status", "date",
            "ipr_acc", "ipr_desc", "go", "pathways"]
    return pd.read_csv(path, sep="\t", header=None, names=cols, dtype=str, quoting=csv.QUOTE_NONE, usecols=range(13))


def part_b(fams, ipr, cand, counts):
    rows, missed = [], {}
    psum = pd.read_csv(R / "manifests/data_proteome_summary.tsv", sep="\t").set_index("species_tag").n_longest_isoform
    for tag in ("smed", "tsag"):
        samp = A / f"sample/{tag}.noncandidate_sample.tsv"
        if not samp.exists():
            continue
        s = pd.read_csv(samp, sep="\t")
        done_ids, hits = set(), []
        for ok in sorted((A / "ips_out").glob(f"{tag}.noncandidate_sample.part_*.ok")):
            b = ok.name[:-3]
            fa = A / "ips_out" / f"fa_{tag}" / f"{b}.faa"
            done_ids |= {l[1:].split()[0] for l in open(fa) if l.startswith(">")}
            t = A / "ips_out" / f"{b}.tsv"
            if t.exists() and t.stat().st_size:
                hits.append(read_ips(t))
        n_done = len(done_ids)
        if n_done == 0:
            continue
        h = pd.concat(hits) if hits else pd.DataFrame(columns=["seq_id", "analysis", "ipr_acc"])
        h = h[(h.analysis != "Pfam") & h.ipr_acc.isin(ipr)]
        byfam = defaultdict(set)
        for sid, a, an in zip(h.seq_id, h.ipr_acc, h.analysis):
            for f in ipr[a]:
                byfam[f].add(sid)
        n_nc = int(psum[tag] - (cand.species_tag == tag).sum())
        anyg = set().union(*byfam.values()) if byfam else set()
        missed[tag] = dict(n_done=n_done, n_nc=n_nc, byfam={f: len(v) for f, v in byfam.items()}, any=len(anyg))
        perm = counts[(counts.species_tag == tag) & (counts.definition == "permissive")
                      & counts.count_mode.isin(["multilabel", "genes"])].set_index("family_id").n_genes
        for f in fams + ["ANY_FAMILY"]:
            k = len(anyg) if f == "ANY_FAMILY" else len(byfam.get(f, ()))
            if f != "ANY_FAMILY" and k == 0 and perm.get(f, 0) == 0:
                continue
            lo, hi = clopper_pearson(k, n_done)
            cur = int(perm.get("ALL_ADHESOME" if f == "ANY_FAMILY" else f, 0))
            ex_hi = hi * n_nc
            rows.append(dict(layer="b_random_noncandidate_interproscan", species_tag=tag, family_id=f, stratum="non_candidates",
                             n_sampled_done=n_done, n_missed_in_sample=k, miss_rate=round(k / n_done, 5),
                             miss_rate_ci95_lo=round(lo, 5), miss_rate_ci95_hi=round(hi, 5), n_noncandidates=n_nc,
                             extrapolated_missed_genes=round(k / n_done * n_nc, 1),
                             extrapolated_missed_genes_upper95=round(ex_hi, 1),
                             permissive_count_current=cur,
                             upper_bound_as_fraction_of_current=(round(ex_hi / cur, 3) if cur else np.nan),
                             missed_examples=",".join(sorted(x.split("|")[1] for x in (anyg if f == "ANY_FAMILY" else byfam.get(f, ())))[:10]),
                             signatures=";".join(sorted(set(f"{an}:{sa}" for sid, an, sa, ia in zip(h.seq_id, h.analysis, h.sig_acc, h.ipr_acc)
                                                           if (f == "ANY_FAMILY" or f in ipr[ia]))))[:300]))
    return rows, missed


def call_check(missed, counts, ipr_fams=None):
    """Two scenarios on the legacy rule (per 10k genes; M. lignano collapsed and excluded):
    point  = observed per-family miss rate x non-candidates of each gene set;
    upper  = exact 95 % upper bound of the per-family miss rate x non-candidates (a worst case that puts the
             whole bound into ONE family; with 0 misses in n sampled proteins this is still ~3.7/n).
    Depletion calls: missed genes added to every Taeniidae set (rate from the tsag sample), nothing to the
    comparators. Expansion calls: added to every non-taeniid flatworm (rate from the smed sample).
    Verdict: no / only_at_upper_bound / YES_at_point_estimate."""
    if "tsag" not in missed or "smed" not in missed:
        return pd.DataFrame()
    policy = cl.load_policy()
    cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
    c = counts[counts.count_mode.isin(["multilabel", "genes"])].copy()
    present = set(c.species_tag)
    ncand = cand.species_tag.value_counts().to_dict()
    ncand["mlig_c95"] = ncand.get("mlig", 0)
    rows = []
    for (f, d), x in c.groupby(["family_id", "definition"], sort=False):
        n = dict(zip(x.species_tag, x.n_genes)); pg = dict(zip(x.species_tag, x.proteome_genes))
        out = dict(family_id=f, definition=d)
        base = []
        for mp in ("collapsed", "excluded"):
            S = cl.Sets(policy, present, mp)
            v = {t: 1e4 * n[t] / pg[t] for t in n}
            base.append(cl.legacy_rule(v, S.taen, S.otherflat, S.free, S.hosts, cl.PSEUDO_PER_10K)["call"])
        out["calls_without_adjustment"] = "/".join(base)
        b = set(base) - {"none"}
        want = next(iter(b)) if b else None
        for scen in ("point", "upper"):
            for side, sample_tag in (("depletion", "tsag"), ("expansion", "smed")):
                m = missed[sample_tag]
                k = m["any"] if f == "ALL_ADHESOME" else m["byfam"].get(f, 0)
                rate = k / m["n_done"] if scen == "point" else clopper_pearson(k, m["n_done"])[1]
                calls = []
                for mp in ("collapsed", "excluded"):
                    S = cl.Sets(policy, present, mp)
                    tgt = S.taen if side == "depletion" else S.otherflat
                    v = {t: 1e4 * (n[t] + (rate * (pg[t] - ncand.get(t, 0)) if t in tgt else 0.0)) / pg[t] for t in n}
                    calls.append(cl.legacy_rule(v, S.taen, S.otherflat, S.free, S.hosts, cl.PSEUDO_PER_10K)["call"])
                out[f"{side}_{scen}_rate_{sample_tag}"] = round(rate, 5)
                out[f"{side}_{scen}_calls_collapsed_excluded"] = "/".join(calls)
        if ipr_fams is not None and f not in ipr_fams and f not in ("ALL_ADHESOME", "fn3_excl_onco_antigen",
                                                                    "fn3_excl_oaf_and_oncA_like"):
            out["ips_upper_bound_could_change_call"] = "not_applicable (family has no InterPro accession; InterProScan cannot assign it)"
        elif want is None:
            out["ips_upper_bound_could_change_call"] = "no call to change"
        else:
            side = "depletion" if want == "depleted" else "expansion"
            keep = lambda scen: all(g_ == want for g_, b_ in zip(out[f"{side}_{scen}_calls_collapsed_excluded"].split("/"), base) if b_ == want)  # noqa: E731
            out["ips_upper_bound_could_change_call"] = ("no" if keep("upper") else
                                                       "only_at_upper_bound" if keep("point") else "YES_at_point_estimate")
        # break-even: smallest per-family miss rate (fraction of non-candidates, same for every target set) at
        # which the call is lost under either M. lignano policy (bisection; informative where the upper bound is not)
        if want is not None and not out["ips_upper_bound_could_change_call"].startswith("not_applicable"):
            side_t = "depletion" if want == "depleted" else "expansion"

            def holds(rate):
                for mp in ("collapsed", "excluded"):
                    S = cl.Sets(policy, present, mp)
                    tgt = S.taen if side_t == "depletion" else S.otherflat
                    v = {t: 1e4 * (n[t] + (rate * (pg[t] - ncand.get(t, 0)) if t in tgt else 0.0)) / pg[t] for t in n}
                    b0 = cl.legacy_rule({t: 1e4 * n[t] / pg[t] for t in n}, S.taen, S.otherflat, S.free, S.hosts,
                                        cl.PSEUDO_PER_10K)["call"]
                    if b0 == want and cl.legacy_rule(v, S.taen, S.otherflat, S.free, S.hosts, cl.PSEUDO_PER_10K)["call"] != want:
                        return False
                return True
            lo_, hi_ = 0.0, 0.05
            if holds(hi_):
                out["break_even_miss_rate"] = "> 0.05"
                out["break_even_genes_per_target_set_median"] = np.nan
            else:
                for _ in range(40):
                    mid = (lo_ + hi_) / 2
                    lo_, hi_ = (mid, hi_) if holds(mid) else (lo_, mid)
                S = cl.Sets(policy, present, "collapsed")
                tgt = S.taen if side_t == "depletion" else S.otherflat
                out["break_even_miss_rate"] = round(hi_, 6)
                out["break_even_genes_per_target_set_median"] = round(float(np.median(
                    [hi_ * (pg[t] - ncand.get(t, 0)) for t in tgt])), 1)
        rows.append(out)
    return pd.DataFrame(rows)


def main():
    fams, ipr, pf = family_maps()
    cand = pd.read_csv(R / "data/interpro/candidates/candidates.tsv", sep="\t")
    counts = pd.read_csv(O / "family_counts_by_species_v2.tsv", sep="\t")
    rows = part_a(fams, ipr, pf, cand)
    rb, missed = part_b(fams, ipr, cand, counts)
    out = pd.DataFrame(rows + rb)
    out.to_csv(O / "ips_ascertainment.tsv", sep="\t", index=False)
    cc = call_check(missed, counts, ipr_fams={f for fs in ipr.values() for f in fs})
    if len(cc):
        cc.to_csv(O / "ips_ascertainment_call_check.tsv", sep="\t", index=False)
    man = json.load(open(A / "sample/sample_manifest.json")) if (A / "sample/sample_manifest.json").exists() else {}
    json.dump(dict(uniprot_release="2026_04 (x-uniprot-release header in data/topology/uniprot/*.headers)",
                   interpro_in_uniprot="111.0", interproscan="5.78-109.0 (InterPro 109.0)",
                   appl_random_sample="SMART,ProSiteProfiles,CDD,Gene3D,PANTHER (SUPERFAMILY dropped: never maps to a config entry)",
                   sample_manifest=man, missed_summary=missed,
                   inputs={p: cl.md5(R / p) for p in ["data/interpro/candidates/candidates.tsv",
                                                       "data/topology/uniprot/hsap.UP000005640.tsv",
                                                       "data/topology/uniprot/sscr.UP000008227.tsv",
                                                       "data/topology/uniprot/UP001732900.tsv",
                                                       "results/adhesome/family_counts_by_species_v2.tsv"]}),
              open(O / "ips_ascertainment.run.json", "w"), indent=1, default=str)
    print(out[out.family_id == "ANY_FAMILY"].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
