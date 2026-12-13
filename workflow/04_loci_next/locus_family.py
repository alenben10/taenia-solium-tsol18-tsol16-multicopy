#!/usr/bin/env python3
"""Round 2 (R1-32, S3-07): family of a locus from the domains encoded by the locus ITSELF.

The locus protein is the translation of the chained alignment footprint (`locus_domains.py`:
`<ds>.locus_protein.faa`). Two routes confirm a family on it:

1. Pfam route. GA-passing, clan-resolved Pfam-A domains on the locus protein (`<ds>.locus_pfam.tsv`) are mapped to
   adhesion families through `config/adhesion_families.tsv` `pfam_accessions`, using EXACTLY the family set of the
   gene-level Pfam-GA truth set (`validation/benchmark_gene_models.py::pfam_truth`): rows with `b_route == yes` and
   a non-empty `pfam_accessions`. Config rows that carry Pfam accessions but are not route-B adhesion families
   (today: the three `legacy_not_adhesion` rows dystrophin, vimentin, ph_domain) never confirm a family; they are
   listed in the informational column `non_adhesion_config_families_on_locus`.
   InterPro: only the Pfam member signatures are scanned on loci (InterProScan on every locus is out of budget).
   Families whose config route is InterPro-only or name-only (selectin, alpha_catulin, catenin, cam_named,
   lectin_other) therefore CANNOT be confirmed on a locus; such loci are `family_unconfirmed` unless another
   family is confirmed.
2. Unit route (the family without a Pfam signature). The frozen module-10 classifier
   (`workflow/10_antigen_family/22_classify_units.py`, rule `r1_family_rule.tsv`: floor 32 bits for OAF, 54/40/54
   for the oncA subclasses, margin 10 bits; not re-tuned) is run on the locus proteins with `--tag <dataset>`, i.e.
   with the same-species reference exclusion of module 10's production call. Then:
     >= 1 OAF unit                         -> `taeniid_onco_antigen` (config precedence 1), basis `oaf_unit_rule`
     >= 1 oncA-like unit and no OAF unit   -> `oncA_like_fn3` (the "oncA-like FnIII group", ruling 3; not a config
                                              row), precedence just before `fn3`, basis `oncA_like_unit_rule`
   `generic_FnIII`, `FnIII_ambiguous`, unassigned units and `family_associated_noFnIII` confirm nothing; `fn3` is
   confirmed only by Pfam PF00041 at GA (as in the gene-level census). The unit class is recorded regardless.

Primary family (`family_locus`) = the confirmed family of highest precedence (lowest config `precedence`;
`oncA_like_fn3` = precedence(fn3) - 0.5); `family_unconfirmed` when nothing is confirmed. A locus with an OAF unit
and an oncA-like unit (OAF_oncA_mixed) is `taeniid_onco_antigen`; `oncA_like_fn3` is then NOT listed in
`families_on_locus` (the oncA route requires the absence of an OAF unit); `n_oncA_like_units` still shows it.

Output columns (contract; see README "Round 2"):
  family_locus, family_locus_basis (pfam_domain | oaf_unit_rule | oncA_like_unit_rule | none), families_on_locus,
  domain_confirmed, fn3_unit_class, fn3_unit_class_incl_same_species, n_fn3_units, n_oaf_units, n_oncA_like_units,
  best_oaf_unit_bits, best_oaf_unit_margin, best_oncA_like_unit_bits, best_oncA_like_unit_margin,
  best_family_unit_top_class, best_family_unit_bits, best_family_unit_margin, non_adhesion_config_families_on_locus,
  library_vote_family, library_vote_frac, library_best_target_family, library_vote_agrees,
  library_vote_family_confirmable_on_locus, family_locus_tier.
In the final table the old columns are renamed (RENAME) or dropped (DROP) so that no column called `family`,
`family_vote_frac`, `best_target_family`, `family_cluster`, `adhesome_set*`, `family_confirmed` or
`family_domain_status` remains (FORBIDDEN). `domain_confirmed_set` = `high_confidence` AND `domain_confirmed`
(replaces the old `adhesome_set`). `high_confidence` itself is NOT changed: it is copied from validate_loci.py
(`hc_versions()`, rule v1, incl. its low-complexity excuse based on the OLD vote-family confirmation, which is kept
under the name `library_vote_family_domain_confirmed`).

  python -B workflow/04_loci_next/locus_family.py assign --dataset tsol_wbps \
      --loci-final <validation>/<ds>_loci_final.tsv --locus-pfam <loci>/<ds>.locus_pfam.tsv \
      --units-prefix <units>/<ds>.loci --out-final <ds>.loci_family_pre_te.tsv --out-json <ds>.locus_family.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

UNCONFIRMED = "family_unconfirmed"
OAF_FAMILY = "taeniid_onco_antigen"
ONCA_FAMILY = "oncA_like_fn3"
BASIS = {"pfam": "pfam_domain", "oaf": "oaf_unit_rule", "onca": "oncA_like_unit_rule", "none": "none"}
FN3_UNIT_CLASSES = ("OAF_member", "oncA_like", "OAF_oncA_mixed", "FnIII_ambiguous", "generic_FnIII",
                    "family_associated_noFnIII", "none")
LOCUS_RULE_ID = "bits63_43_supportv1_domainfamily_r2"

# old column -> new name in the final table (the vote label survives only as secondary, explicitly named columns)
RENAME = {
    "family": "library_vote_family",
    "family_vote_frac": "library_vote_frac",
    "best_target_family": "library_best_target_family",
    "family_basis": "library_vote_basis",
    "family_distribution_topk": "library_vote_distribution_topk",
    "family_distribution_all": "library_vote_distribution_all",
    "family_cluster": "library_vote_family_cluster",
    "family_vote_frac_cluster": "library_vote_frac_cluster",
    "family_distribution_topk_cluster": "library_vote_distribution_topk_cluster",
    "tier": "library_vote_tier",
    "family_domain_status": "library_vote_family_domain_status",
    "family_confirmed": "library_vote_family_domain_confirmed",  # = what hc's LC excuse uses (unchanged)
}
# dropped: the old adhesome set (replaced by domain_confirmed_set) and locus_domains.py's family columns that mix
# adhesion and legacy config rows (replaced by families_on_locus / non_adhesion_config_families_on_locus)
DROP = ("adhesome_set", "adhesome_set_v0", "adhesome_set_v1", "adhesome_set_v2", "domain_family",
        "adhesion_families_with_domain")
FORBIDDEN = ("family", "family_vote_frac", "best_target_family", "family_cluster", "adhesome_set", "family_confirmed",
             "family_domain_status")


# ------------------------------------------------------------------------------------------------ configuration
def load_config(path=REPO / "config/adhesion_families.tsv") -> dict:
    """family routes from the config: pfam route = b_route yes + Pfam (= gene-level truth set), informational = other
    rows with Pfam (legacy), unit route = OAF / oncA-like, no route = the rest (InterPro-/name-only)."""
    fam = pd.read_csv(path, sep="\t").sort_values("precedence")
    pf = {r.family_id: set(str(r.pfam_accessions).split(";")) - {"nan", ""} for r in fam.itertuples()}
    broute = {r.family_id for r in fam.itertuples() if str(r.b_route).lower() == "yes" and pf[r.family_id]}
    info = {f for f, s in pf.items() if s and f not in broute}
    prec = dict(zip(fam.family_id, fam.precedence.astype(float)))
    tier = dict(zip(fam.family_id, fam.tier))
    if "fn3" not in prec or OAF_FAMILY not in prec:
        raise SystemExit("config lacks fn3 or taeniid_onco_antigen")
    prec[ONCA_FAMILY] = prec["fn3"] - 0.5
    tier[ONCA_FAMILY] = tier["fn3"]
    unit = {OAF_FAMILY, ONCA_FAMILY}
    no_route = [f for f in fam.family_id if f not in broute and f not in unit and f not in info]
    acc2fam, acc2info = {}, {}
    for f in broute:
        for a in pf[f]:
            acc2fam.setdefault(a, set()).add(f)
    for f in info:
        for a in pf[f]:
            acc2info.setdefault(a, set()).add(f)
    return dict(precedence=prec, tier=tier, pfam_route={f: pf[f] for f in broute}, info_route={f: pf[f] for f in info},
                acc2fam=acc2fam, acc2info=acc2info, unit_route=unit, no_route=no_route, path=str(path))


def order(fams, cfg) -> list:
    return sorted(set(fams), key=lambda f: (cfg["precedence"].get(f, 1e9), f))


# ------------------------------------------------------------------------------------------------ unit tables
def read_units(prefix) -> tuple[pd.DataFrame, pd.DataFrame]:
    """module-10 classifier outputs <prefix>.proteins.tsv / .units.tsv (missing or empty -> empty frames)."""
    P = U = None
    pp, up = Path(f"{prefix}.proteins.tsv"), Path(f"{prefix}.units.tsv")
    if pp.exists() and pp.stat().st_size:
        P = pd.read_csv(pp, sep="\t", low_memory=False)
    if up.exists() and up.stat().st_size:
        U = pd.read_csv(up, sep="\t", low_memory=False)
    if P is None:
        P = pd.DataFrame(columns=["protein", "family_class", "family_class_incl_same_species", "n_units", "n_OAF_units",
                                  "n_oncA_like_units"])
    if U is None:
        U = pd.DataFrame(columns=["protein", "unit_class", "top_class", "best_bits", "margin", "class_OAF_bits",
                                  "class_oncA_like_bits"])
    P["protein"] = P.protein.astype(str)
    U["protein"] = U.protein.astype(str)
    return P, U


def unit_summary(P: pd.DataFrame, U: pd.DataFrame) -> pd.DataFrame:
    """per protein: class, unit counts, best OAF / oncA-like unit bits + margin, and the best family-class unit
    (top class OAF or oncA_like, whether assigned or not) for diagnosing unconfirmed loci."""
    rows = {}
    for r in P.itertuples(index=False):
        rows[r.protein] = dict(fn3_unit_class=r.family_class,
                               fn3_unit_class_incl_same_species=getattr(r, "family_class_incl_same_species", np.nan),
                               n_fn3_units=int(r.n_units), n_oaf_units=int(r.n_OAF_units),
                               n_oncA_like_units=int(r.n_oncA_like_units))
    for p, g in U.groupby("protein"):
        d = rows.setdefault(p, dict(fn3_unit_class="none", fn3_unit_class_incl_same_species="none", n_fn3_units=len(g),
                                    n_oaf_units=0, n_oncA_like_units=0))
        for cls, key in (("OAF", "oaf"), ("oncA_like", "oncA_like")):
            x = g[g.unit_class == cls]
            if len(x):
                b = x.sort_values(["best_bits", "margin"], ascending=False).iloc[0]
                d[f"best_{key}_unit_bits"] = float(b.best_bits)
                d[f"best_{key}_unit_margin"] = float(b.margin)
        fam = g[g.top_class.isin(["OAF", "oncA_like"])]
        if len(fam):
            b = fam.sort_values(["best_bits", "margin"], ascending=False).iloc[0]
            d["best_family_unit_top_class"] = b.top_class
            d["best_family_unit_bits"] = float(b.best_bits)
            d["best_family_unit_margin"] = float(b.margin)
            d["best_family_unit_assigned"] = b.unit_class
    return pd.DataFrame.from_dict(rows, orient="index")


# ------------------------------------------------------------------------------------------------ assignment
def assign_one(pfam_accs: set, n_oaf: int, n_onca: int, cfg: dict) -> dict:
    """pure rule for one locus -> family_locus, basis, families_on_locus, non-adhesion config families"""
    pf_fams = set().union(*[cfg["acc2fam"].get(a, set()) for a in pfam_accs]) if pfam_accs else set()
    info = set().union(*[cfg["acc2info"].get(a, set()) for a in pfam_accs]) if pfam_accs else set()
    conf = {f: "pfam" for f in pf_fams}
    if n_oaf > 0:
        conf[OAF_FAMILY] = "oaf"
    elif n_onca > 0:
        conf[ONCA_FAMILY] = "onca"
    fams = order(conf, cfg)
    if fams:
        prim = fams[0]
        basis = BASIS[conf[prim]]
    else:
        prim, basis = UNCONFIRMED, BASIS["none"]
    return dict(family_locus=prim, family_locus_basis=basis, families_on_locus=";".join(fams),
                domain_confirmed=prim != UNCONFIRMED, non_adhesion_config_families_on_locus=";".join(order(info, cfg)))


def _int(x) -> int:
    return int(x) if x is not None and pd.notna(x) else 0


def assign(loci: pd.DataFrame, pfam: pd.DataFrame, units: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """loci: needs locus_id (+ family, family_vote_frac, best_target_family for the library columns).
    pfam: locus_pfam.tsv (seq_id, pfam_acc). units: unit_summary() indexed by locus id."""
    acc = pfam.assign(pfam_acc=pfam.pfam_acc.astype(str).str.split(".").str[0]).groupby(
        pfam.seq_id.astype(str)).pfam_acc.apply(set).to_dict() if len(pfam) else {}
    rows = []
    for r in loci.itertuples(index=False):
        lid = str(r.locus_id)
        u = units.loc[lid].to_dict() if lid in units.index else {}
        n_oaf, n_onca = _int(u.get("n_oaf_units")), _int(u.get("n_oncA_like_units"))
        d = assign_one(acc.get(lid, set()), n_oaf, n_onca, cfg)
        cls = u.get("fn3_unit_class", "none")
        cls = "none" if not isinstance(cls, str) or cls in ("", "NA") else cls
        vote = getattr(r, "family", np.nan)
        d.update(locus_id=r.locus_id, fn3_unit_class=cls,
                 fn3_unit_class_incl_same_species=u.get("fn3_unit_class_incl_same_species", "none") if u else "none",
                 n_fn3_units=_int(u.get("n_fn3_units")), n_oaf_units=n_oaf, n_oncA_like_units=n_onca,
                 best_oaf_unit_bits=u.get("best_oaf_unit_bits", np.nan), best_oaf_unit_margin=u.get("best_oaf_unit_margin", np.nan),
                 best_oncA_like_unit_bits=u.get("best_oncA_like_unit_bits", np.nan),
                 best_oncA_like_unit_margin=u.get("best_oncA_like_unit_margin", np.nan),
                 best_family_unit_top_class=u.get("best_family_unit_top_class", ""),
                 best_family_unit_bits=u.get("best_family_unit_bits", np.nan),
                 best_family_unit_margin=u.get("best_family_unit_margin", np.nan),
                 library_vote_family=vote, library_vote_frac=getattr(r, "family_vote_frac", np.nan),
                 library_best_target_family=getattr(r, "best_target_family", np.nan))
        d["library_vote_agrees"] = (str(vote) == d["family_locus"]) if d["domain_confirmed"] else pd.NA
        d["library_vote_family_confirmable_on_locus"] = bool(vote in cfg["pfam_route"] or vote in cfg["unit_route"])
        d["family_locus_tier"] = cfg["tier"].get(d["family_locus"], "")
        if d["fn3_unit_class"] not in FN3_UNIT_CLASSES:
            raise ValueError(f"unexpected unit class {d['fn3_unit_class']} for {lid}")
        rows.append(d)
    cols = ["locus_id", "family_locus", "family_locus_basis", "families_on_locus", "domain_confirmed", "family_locus_tier",
            "fn3_unit_class", "fn3_unit_class_incl_same_species", "n_fn3_units", "n_oaf_units", "n_oncA_like_units",
            "best_oaf_unit_bits", "best_oaf_unit_margin", "best_oncA_like_unit_bits", "best_oncA_like_unit_margin",
            "best_family_unit_top_class", "best_family_unit_bits", "best_family_unit_margin",
            "non_adhesion_config_families_on_locus", "library_vote_family", "library_vote_frac",
            "library_best_target_family", "library_vote_agrees", "library_vote_family_confirmable_on_locus"]
    return pd.DataFrame(rows, columns=cols)


# ------------------------------------------------------------------------------------------------ final table
def as_bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1"])


def build_final(loci_final: pd.DataFrame, fam: pd.DataFrame, rule_id: str = LOCUS_RULE_ID,
                annotated: bool = True) -> pd.DataFrame:
    """validate_loci loci_final + family columns -> final per-locus table (renamed/dropped old columns,
    domain_confirmed_set*, locus_rule_id). `annotated=False`: annotation_status = not_applicable_no_annotation."""
    L = loci_final.copy()
    for c in ("high_confidence", "high_confidence_v0", "high_confidence_v1", "high_confidence_v2", "clean"):
        if c in L:
            L[c] = as_bool(L[c])
    L = L.drop(columns=[c for c in DROP if c in L.columns])
    L = L.rename(columns={k: v for k, v in RENAME.items() if k in L.columns})
    newcols = [c for c in fam.columns if c != "locus_id" and c not in L.columns]
    L = L.merge(fam[["locus_id"] + newcols], on="locus_id", how="left", validate="one_to_one")
    L["domain_confirmed"] = L.domain_confirmed.fillna(False).astype(bool)
    L["domain_confirmed_set"] = L.high_confidence & L.domain_confirmed
    for v in ("v0", "v1", "v2"):
        if f"high_confidence_{v}" in L:
            L[f"domain_confirmed_set_{v}"] = L[f"high_confidence_{v}"] & L.domain_confirmed
    if not annotated:
        L["annotation_status_validate"] = L["annotation_status"]  # 'novel' for every locus (validate_loci convention)
        L["annotation_status"] = "not_applicable_no_annotation"
    L["locus_rule_id"] = rule_id
    bad = forbidden_columns(L.columns)
    if bad:
        raise AssertionError(f"forbidden columns in final table: {bad}")
    return L


def forbidden_columns(cols) -> list:
    return [c for c in cols if c in FORBIDDEN or c.startswith("adhesome_set")]


# ------------------------------------------------------------------------------------------------ hc sensitivity
def _validate_module():
    spec = importlib.util.spec_from_file_location("validate_loci_next", HERE / "validate_loci.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def hc_args(rule="v1", ecol="auto"):
    return argparse.Namespace(hc_evalue=1e-20, hc_evalue_column=ecol, hc_tcov=0.30, hc_tcov_column="best_tcov",
                              hc_min_targets=3, hc_min_clusters=3, hc_min_taxon_groups=2, hc_min_nonplaty=1,
                              hc_support_rule=rule)


def hc_excuse_sensitivity(loci_final: pd.DataFrame, domain_confirmed: pd.Series, rule="v1", ecol="auto") -> dict:
    """REPORT ONLY (not adopted): recompute high_confidence with validate_loci.hc_versions() (i) as is (must equal the
    file: reproducibility check) and (ii) with the low-complexity excuse based on domain_confirmed instead of the old
    vote-family confirmation. Returns counts and the changed locus ids."""
    V = _validate_module()
    a = hc_args(rule, ecol)
    base = loci_final.copy()
    for f in ("low_complexity", "mito_contig", "self_only", "repeat_like"):
        base[f] = as_bool(base[f])
    base["family_confirmed"] = as_bool(base["family_confirmed"])
    if "te_domain" in base:
        base["te_domain"] = as_bool(base["te_domain"])
    x0 = base.copy()
    V.hc_versions(x0, a)
    file_hc = as_bool(loci_final["high_confidence"])
    x1 = base.copy()
    x1["family_confirmed"] = domain_confirmed.values.astype(bool)
    V.hc_versions(x1, a)
    gain = x1.high_confidence & ~x0.high_confidence
    loss = x0.high_confidence & ~x1.high_confidence
    novel = base.annotation_status.eq("novel")
    lc = base.low_complexity
    return dict(rule=rule, hc_evalue_column=ecol, n_loci=len(base), hc_file=int(file_hc.sum()),
                hc_recomputed=int(x0.high_confidence.sum()),
                hc_recomputed_equals_file=bool((x0.high_confidence.values == file_hc.values).all()),
                hc_with_domain_confirmed_excuse=int(x1.high_confidence.sum()),
                n_changed=int((gain | loss).sum()), n_gain=int(gain.sum()), n_loss=int(loss.sum()),
                n_changed_novel=int(((gain | loss) & novel).sum()),
                n_low_complexity=int(lc.sum()), n_lc_vote_confirmed=int((lc & base.family_confirmed).sum()),
                n_lc_domain_confirmed=int((lc & x1.family_confirmed).sum()),
                gained_loci=";".join(base.locus_id[gain].astype(str)), lost_loci=";".join(base.locus_id[loss].astype(str)))


# header-only outputs of the frozen module-10 classifier (22_classify_units.py) for an input WITHOUT any protein: the
# classifier itself cannot read an empty FASTA (hmmsearch refuses it). The columns are those the classifier writes when
# its input has proteins but no FnIII-like unit (its own zero-unit schema; e.g. negctrl_rev, 2026-12-13).
UNITS_EMPTY_COLS = (
    "protein protein_len unit_start unit_end best_detector best_detector_bits best_detector_ievalue_fixedZ hmm_from "
    "hmm_to model_len hmm_coverage detectors unit_len n_detectors detector_classes detected_by unit_id unit_index "
    "n_units_in_protein tag unit_md5 unit_class top_class top_subclass unit_subclass best_bits margin "
    "unit_class_incl_same_species top_class_incl_same_species margin_incl_same_species unit_coverage generic_subtype "
    "best_OAF_bits best_OAF_ref best_OAF_bits_incl_same_species best_generic_FnIII_bits best_generic_FnIII_ref "
    "best_generic_FnIII_bits_incl_same_species best_oncA_M_bits best_oncA_M_ref best_oncA_M_bits_incl_same_species "
    "best_oncA_N+oncA_C_bits best_oncA_N+oncA_C_ref best_oncA_N+oncA_C_bits_incl_same_species class_OAF_bits "
    "class_OAF_bits_incl_same_species class_oncA_like_bits class_oncA_like_bits_incl_same_species "
    "class_generic_FnIII_bits class_generic_FnIII_bits_incl_same_species").split()
PROTEINS_EMPTY_COLS = (
    "protein tag gene_id length family_class n_units n_OAF_units n_oncA_like_units n_generic_units n_unassigned_units "
    "architecture canonical_small_antigen unit_order unit_classes units unit_coverages best_OAF_unit_margin "
    "best_oncA_like_unit_margin full_hmm_best full_hmm_seq_bits full_hmm_hit signal_peptide_deepsig integrity_flags "
    "family_class_incl_same_species call_depends_on_same_species_exclusion species n_proteins_in_input").split()


def empty_units(faa: str, loci_final: str, out_prefix: str) -> int:
    """Zero loci (a RESULT, e.g. a negative control): write the classifier's outputs header-only instead of running it.
    Refuses unless the locus table exists with a header and no row AND the locus FASTA exists and holds no sequence,
    so a missing or truncated input still fails."""
    L = pd.read_csv(loci_final, sep="\t", nrows=5)  # EmptyDataError on a 0-byte / header-less file
    if "locus_id" not in L.columns or len(L):
        raise SystemExit(f"empty-units: {loci_final} is not a header-only locus table ({len(L)} rows)")
    if any(line.startswith(">") for line in open(faa)):
        raise SystemExit(f"empty-units: {faa} holds sequences; run 22_classify_units.py")
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(columns=UNITS_EMPTY_COLS).to_csv(f"{out_prefix}.units.tsv", sep="\t", index=False)
    pd.DataFrame(columns=PROTEINS_EMPTY_COLS).to_csv(f"{out_prefix}.proteins.tsv", sep="\t", index=False)
    open(f"{out_prefix}.units.faa", "w").close()
    print(f"[locus_family empty-units] 0 loci, 0 proteins: header-only {out_prefix}.units.tsv / .proteins.tsv")
    return 0


# ------------------------------------------------------------------------------------------------ CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("assign")
    p.add_argument("--dataset", required=True)
    p.add_argument("--loci-final", required=True, help="validate_loci.py <prefix>_loci_final.tsv")
    p.add_argument("--locus-pfam", required=True, help="locus_domains.py <ds>.locus_pfam.tsv")
    p.add_argument("--units-prefix", required=True, help="22_classify_units.py --out prefix (on <ds>.locus_protein.faa)")
    p.add_argument("--families", default=str(REPO / "config/adhesion_families.tsv"))
    p.add_argument("--annotated", choices=["yes", "no"], default="yes", help="no = assembly without gene models")
    p.add_argument("--rule-id", default=LOCUS_RULE_ID)
    p.add_argument("--hc-support-rule", default="v1", help="as given to validate_loci.py (only for the sensitivity check)")
    p.add_argument("--hc-evalue-column", default="auto", help="as given to validate_loci.py")
    p.add_argument("--out-family", required=True, help="per-locus family columns only")
    p.add_argument("--out-final", required=True, help="final per-locus table before the TE filter")
    p.add_argument("--out-json", required=True)
    e = sp.add_parser("empty-units", help="header-only classifier outputs for a locus table without any locus")
    e.add_argument("--faa", required=True, help="<ds>.locus_protein.faa (must hold no sequence)")
    e.add_argument("--loci-final", required=True, help="validate_loci.py <prefix>_loci_final.tsv (must be header-only)")
    e.add_argument("--out", required=True, help="the --out prefix 22_classify_units.py would have been given")
    a = ap.parse_args(argv)
    if a.cmd == "empty-units":
        return empty_units(a.faa, a.loci_final, a.out)
    cfg = load_config(a.families)
    L = pd.read_csv(a.loci_final, sep="\t", low_memory=False)
    pf = pd.read_csv(a.locus_pfam, sep="\t", dtype={"seq_id": str}) if Path(a.locus_pfam).stat().st_size else \
        pd.DataFrame(columns=["seq_id", "pfam_acc"])
    P, U = read_units(a.units_prefix)
    US = unit_summary(P, U)
    F = assign(L, pf, US, cfg)
    F.to_csv(a.out_family, sep="\t", index=False)
    final = build_final(L, F, a.rule_id, annotated=a.annotated == "yes")
    final.to_csv(a.out_final, sep="\t", index=False)
    sens = hc_excuse_sensitivity(L, final.domain_confirmed, a.hc_support_rule, a.hc_evalue_column)
    info = dict(dataset=a.dataset, rule_id=a.rule_id, n_loci=len(final), n_domain_confirmed=int(final.domain_confirmed.sum()),
                n_high_confidence=int(final.high_confidence.sum()), n_domain_confirmed_set=int(final.domain_confirmed_set.sum()),
                basis_counts=final.family_locus_basis.value_counts().to_dict(),
                fn3_unit_class_counts=final.fn3_unit_class.value_counts().to_dict(),
                config=dict(path=cfg["path"], pfam_route=sorted(cfg["pfam_route"]), info_route=sorted(cfg["info_route"]),
                            unit_route=sorted(cfg["unit_route"]), no_route_unconfirmable=cfg["no_route"],
                            oncA_like_fn3_precedence=cfg["precedence"][ONCA_FAMILY]),
                hc_excuse_sensitivity=sens)
    Path(a.out_json).write_text(json.dumps(info, indent=1, default=str))
    print(json.dumps({k: v for k, v in info.items() if k != "config"}, indent=1, default=str)[:3000])
    if not sens["hc_recomputed_equals_file"]:
        raise SystemExit("hc recomputed from validate_loci.hc_versions differs from the loci_final table")
    return 0


if __name__ == "__main__":
    sys.exit(main())
