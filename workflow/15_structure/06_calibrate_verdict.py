"""Calibration, ESMFold-vs-AFDB cross-check, unit outcomes and group verdicts, exactly as in DECISION_RULE.md.

Inputs: data/structure/unit_scores_raw.tsv, data/structure/unit_scores_loto.tsv (05), results/structure/*.tsv
Outputs
  results/structure/calibration.tsv            name, value, definition
  results/structure/calibration_units.tsv      every Delta used in the calibration (role, Delta)
  results/structure/esmfold_vs_afdb.tsv        per pair; adequacy call in calibration.tsv
  results/structure/unit_structure_scores.tsv  per unit incl. outcome and secondary single-linkage label
  results/structure/verdict.tsv                group verdicts
  results/structure/candidate_units.tsv        the six M. corti candidate units (+ other units of their genes)
"""
from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DAT, MODELS, RES, SEED, TMALIGN  # noqa: E402

U = pd.read_csv(DAT / "unit_scores_raw.tsv", sep="\t")
L = pd.read_csv(DAT / "unit_scores_loto.tsv", sep="\t")
S = pd.read_csv(RES / "structure_set.tsv", sep="\t")
cal = []


def put(name, value, definition):
    cal.append((name, value, definition))


# ------------------------------------------------------------------ calibration
pos = U[(U.set == "OAF") & (U.split == "heldout") & U.confident]
neg = U[(U.set == "generic_FnIII") & (U.split == "heldout") & U.confident]
lot = L[L.Delta_LOTO.notna()]
CU = pd.concat([
    pos.assign(role="positive_heldout_OAF")[["model_id", "role", "named_type", "stratum", "S_OAF", "S_GEN", "Delta"]],
    neg.assign(role="negative_heldout_generic")[["model_id", "role", "named_type", "stratum", "S_OAF", "S_GEN", "Delta"]],
    lot.assign(role="positive_LOTO_named_type", stratum=lot.type_group).rename(
        columns={"S_OAF_LOTO": "S_OAF", "S_GEN_LOTO": "S_GEN", "Delta_LOTO": "Delta"})[
        ["model_id", "role", "named_type", "stratum", "S_OAF", "S_GEN", "Delta"]],
])
CU.to_csv(RES / "calibration_units.tsv", sep="\t", index=False, na_rep="NA")


def auc(p, n):
    y = np.r_[np.ones(len(p)), np.zeros(len(n))]
    return roc_auc_score(y, np.r_[p, n])


def boot_ci(p, n, B=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    v = [auc(rng.choice(p, len(p)), rng.choice(n, len(n))) for _ in range(B)]
    return np.percentile(v, 2.5), np.percentile(v, 97.5)


P, N, PL = pos.Delta.values, neg.Delta.values, lot.Delta_LOTO.values
A = auc(P, N); lo, hi = boot_ci(P, N)
AL = auc(PL, N); llo, lhi = boot_ci(PL, N)
t_gen95 = float(np.percentile(N, 95)); t_oaf05 = float(np.percentile(PL, 5))
t_hi, t_lo = max(t_gen95, t_oaf05), min(t_gen95, t_oaf05)
can = bool(A >= 0.90 and lo >= 0.80 and AL >= 0.80)
put("n_positives_heldout_OAF", len(P), "confident held-out OAF units (Delta vs reference halves)")
put("n_negatives_heldout_generic", len(N), "confident held-out generic FnIII units")
put("n_positives_LOTO", len(PL), "confident named-type OAF units (both halves) scored with their own type group "
    "(both domains of 45W / Tso31) removed from the OAF reference")
put("AUC", round(A, 4), "ROC AUC of Delta, held-out OAF vs held-out generic (sklearn roc_auc_score)")
put("AUC_CI95_low", round(lo, 4), "2.5th percentile of 2,000 bootstrap AUCs (positives and negatives resampled "
    "separately with replacement; numpy default_rng(20261212))")
put("AUC_CI95_high", round(hi, 4), "97.5th percentile of the same bootstrap")
put("AUC_LOTO", round(AL, 4), "ROC AUC of LOTO Delta (named-type units) vs the same held-out generic negatives")
put("AUC_LOTO_CI95_low", round(llo, 4), "bootstrap as above (reported, not part of the rule)")
put("AUC_LOTO_CI95_high", round(lhi, 4), "bootstrap as above (reported, not part of the rule)")
put("can_discriminate", can, "AUC >= 0.90 and AUC_CI95_low >= 0.80 and AUC_LOTO >= 0.80")
put("t_gen95", round(t_gen95, 4), "95th percentile of Delta among held-out generic units (numpy.percentile, linear)")
put("t_oaf05", round(t_oaf05, 4), "5th percentile of LOTO Delta among named-type OAF units (numpy.percentile, linear)")
put("t_hi", round(t_hi, 4), "max(t_gen95, t_oaf05)")
put("t_lo", round(t_lo, 4), "min(t_gen95, t_oaf05)")

# ------------------------------------------------------------------ ESMFold vs AFDB
AF = pd.read_csv(RES / "afdb_models.tsv", sep="\t")
AF = AF[AF.afdb_status == "model"]
cutd = DAT / "afdb/cut"; cutd.mkdir(exist_ok=True)
Q = pd.read_csv(RES / "model_quality.tsv", sep="\t").set_index("model_id")


def ca_bfactors(lines):
    return [float(x[60:66]) for x in lines if x.startswith("ATOM") and x[12:16].strip() == "CA"]


xrows = []
for r in S[S.tag == "ref_uniprot"].itertuples():
    acc = r.protein.split("|")[1]
    a = AF[AF.accession == acc]
    if a.empty:
        continue
    a = a.iloc[0]
    afseq = a.afdb_sequence
    pos0 = afseq.find(r.sequence)
    if pos0 < 0:
        xrows.append(dict(model_id=r.model_id, accession=acc, status="segment not found in AFDB sequence")); continue
    s0, e0 = pos0 + 1, pos0 + len(r.sequence)       # AFDB residue numbers (1-based) of the ESMFold segment
    lines = (DAT.parents[1] / a.local_file).read_text().splitlines()
    keep = [x for x in lines if x.startswith("ATOM") and s0 <= int(x[22:26]) <= e0]
    cut = cutd / f"{r.model_id}.afdb.pdb"
    cut.write_text("\n".join(keep + ["TER", "END"]) + "\n")
    b = ca_bfactors(keep)
    ea, eb = r.env_start - r.seg_start, r.env_end - r.seg_start + 1
    af_env = float(np.mean(b[ea:eb]))
    out = subprocess.run([TMALIGN, str(MODELS / f"{r.model_id}.pdb"), str(cut), "-outfmt", "2"],
                         capture_output=True, text=True, check=True).stdout.splitlines()
    vals = [x for x in out if x and not x.startswith("#")][0].split("\t")
    es_env = Q.loc[r.model_id, "mean_plddt_envelope"]
    xrows.append(dict(model_id=r.model_id, accession=acc, afdb_entry=a.entry_id, afdb_version=a.model_version,
                      afdb_residues=f"{s0}-{e0}", esmfold_plddt_envelope=es_env, afdb_plddt_envelope=round(af_env, 2),
                      TM_norm_esmfold=float(vals[2]), TM_norm_afdb=float(vals[3]), RMSD=float(vals[4]),
                      both_plddt_ge70=bool(es_env >= 70 and af_env >= 70), status="compared"))
X = pd.DataFrame(xrows)
X.to_csv(RES / "esmfold_vs_afdb.tsv", sep="\t", index=False, na_rep="NA")
used = X[X.both_plddt_ge70 == True]  # noqa: E712
med = float(used.TM_norm_esmfold.median()) if len(used) else float("nan")
adequacy = ("adequate" if med >= 0.70 else "unreliable" if med < 0.50 else "flagged (0.50-0.70)") \
    if len(used) else "not assessable (no pair)"
put("esmfold_vs_afdb_n_pairs_compared", len(X), "ESMFold unit models of UniProt-named units with an AFDB model")
put("esmfold_vs_afdb_n_pairs_used", len(used), "pairs with ESMFold envelope pLDDT >= 70 and AFDB envelope pLDDT >= 70")
put("esmfold_vs_afdb_median_TM", round(med, 4), "median TM-score (TM-align, normalised by the ESMFold model) "
    "of the used pairs; AFDB model cut to the same residues")
put("predictor_adequacy", adequacy, ">= 0.70 adequate; < 0.50 unreliable (structure does not decide); else flagged")
speak = can and adequacy != "unreliable"

# ------------------------------------------------------------------ secondary: single-linkage on Foldseek TM-mode
FT = pd.read_csv(DAT / "foldseek_tm.tsv.gz", sep="\t")
for c in ("query", "target"):
    FT[c] = FT[c].astype(str).str.replace(r"\.pdb$", "", regex=True)
ids = list(U[U.confident].model_id); ix = {m: i for i, m in enumerate(ids)}
M = np.zeros((len(ids), len(ids)))
for qq, tt, a_, b_ in zip(FT["query"], FT.target, FT.qtmscore, FT.ttmscore):
    if qq in ix and tt in ix and qq != tt:
        v = (a_ + b_) / 2
        M[ix[qq], ix[tt]] = max(M[ix[qq], ix[tt]], v); M[ix[tt], ix[qq]] = M[ix[qq], ix[tt]]
np.fill_diagonal(M, 1.0)
D = np.clip(1 - M, 0, 1)
Z = linkage(squareform(D, checks=False), method="single")
coph = squareform(cophenet(Z))
cls_of = dict(zip(U.model_id, U.set + "|" + U.split.fillna("NA")))
g_idx = [ix[m] for m in ids if cls_of[m] == "generic_FnIII|heldout"]
o_idx = [ix[m] for m in ids if cls_of[m] == "OAF|reference"]
sep_d = coph[np.ix_(g_idx, o_idx)].min()                 # merge distance of the first held-out generic/OAF-ref join
cut_at = sep_d - 1e-9
lab = fcluster(Z, t=cut_at, criterion="distance")
put("secondary_SL_separation_TM", round(1 - sep_d, 4), "single linkage on Foldseek TM-mode similarity "
    "(mean of qTM and tTM, max over directions): similarity at which the first held-out generic unit joins an "
    "OAF reference unit; clusters read just above it")
sl = {}
for m in ids:
    mem = [ids[j] for j in np.where(lab == lab[ix[m]])[0] if ids[j] != m]
    has_o = any(cls_of[x] == "OAF|reference" for x in mem)
    has_g = any(cls_of[x].startswith("generic_FnIII") for x in mem)
    sl[m] = "with_OAF_reference" if has_o and not has_g else "with_generic" if has_g and not has_o else \
        "mixed" if has_o else "without_OAF_or_generic"

# ------------------------------------------------------------------ unit outcomes
def outcome(r):
    if not r.confident:
        return "undecided (no confident model)"
    if not speak:
        return "not issued (structure does not decide)"
    if r.Delta >= t_hi and r.S_OAF >= 0.60 and r.best_hit_class == "OAF":
        return "OAF-like"
    if r.Delta <= t_lo:
        return "generic-like"
    return "undecided"


U["outcome"] = [outcome(r) for r in U.itertuples()]
U["secondary_SL_cluster"] = U.model_id.map(sl).fillna("NA")
cols = ["model_id", "set", "split", "confident", "S_OAF", "S_GEN", "Delta", "best_hit_model", "best_hit_class",
        "best_TM", "foldseek_best_bits_OAF", "foldseek_best_bits_GEN", "foldseek_best_evalue_OAF",
        "foldseek_best_evalue_GEN", "n_ref_OAF_used", "n_ref_GEN_used", "outcome", "stratum", "named_type",
        "species", "mean_plddt_envelope", "foldseek_tmmode_best_qtm_OAF", "foldseek_tmmode_best_qtm_GEN",
        "secondary_SL_cluster"]
U = U.merge(L[["model_id", "S_OAF_LOTO", "S_GEN_LOTO", "Delta_LOTO"]], on="model_id", how="left")
U[cols + ["S_OAF_LOTO", "S_GEN_LOTO", "Delta_LOTO"]].to_csv(RES / "unit_structure_scores.tsv", sep="\t",
                                                            index=False, na_rep="NA")


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(c - h, 3), round(c + h, 3))


V = []
c = U[U.set == "candidate_primary"]
nc = int(c.confident.sum()); no = int((c.outcome == "OAF-like").sum()); ng = int((c.outcome == "generic-like").sum())
nu = int((c.confident & (c.outcome == "undecided")).sum())   # confident and undecided; no-model units = n_units - n_confident
if not speak:
    v = "structure does not decide" + (" (predictor unreliable on this fold)" if adequacy == "unreliable" else
                                       " (method cannot discriminate)")
elif nc >= 3 and no >= 2 / 3 * nc and ng == 0:
    v = "member by structure"
elif nc >= 3 and ng >= 2 / 3 * nc and no == 0:
    v = "not a member by structure"
else:
    v = "undecided by structure"
V.append(dict(question="M_corti_candidates_primary", n_units=len(c), n_confident=nc, n_OAF_like=no,
              n_generic_like=ng, n_undecided=nu, verdict=v,
              basis=f"member: >=3 confident, >=2/3 of confident OAF-like, none generic-like; not member: mirror; "
                    f"else undecided. t_hi={t_hi:.4f}, t_lo={t_lo:.4f}, can_discriminate={can}, adequacy={adequacy}"
                    + ("; a 'not a member' outcome is weaker evidence than 'member' (candidates more remote than "
                       "any calibration positive)" if v == "not a member by structure" else "")))
o = U[U.set == "oncA_like"]
nc = int(o.confident.sum()); no = int((o.outcome == "OAF-like").sum()); ng = int((o.outcome == "generic-like").sum())
nu = int((o.confident & (o.outcome == "undecided")).sum())
oc = o[o.confident]
auc_onc = auc(oc.Delta.values, N) if len(oc) else float("nan")
if not speak:
    vo = "structure does not decide"
elif no > nc / 2 and ng < 0.10 * nc:
    vo = "closer to OAF than to generic FnIII"
elif ng > nc / 2:
    vo = "not closer"
else:
    vo = "intermediate / undecided"
V.append(dict(question="oncA_like_secondary", n_units=len(o), n_confident=nc, n_OAF_like=no, n_generic_like=ng,
              n_undecided=nu, verdict=vo,
              basis=f"fractions of confident: OAF-like {no}/{nc} Wilson95 {wilson(no, nc)}, generic-like {ng}/{nc} "
                    f"{wilson(ng, nc)}, undecided {nu}/{nc} {wilson(nu, nc)}; AUC(oncA-like vs held-out generic)="
                    f"{auc_onc:.4f}; rule: >1/2 OAF-like and <10 % generic-like -> closer; >1/2 generic-like -> "
                    f"not closer; else intermediate"))
put("AUC_oncA_vs_heldout_generic", round(auc_onc, 4), "ROC AUC of Delta, confident oncA-like vs held-out generic")
for sname in sorted(x for x in U.set.unique() if x.startswith("context")):
    g = U[U.set == sname]
    V.append(dict(question=sname, n_units=len(g), n_confident=int(g.confident.sum()),
                  n_OAF_like=int((g.outcome == "OAF-like").sum()), n_generic_like=int((g.outcome == "generic-like").sum()),
                  n_undecided=int((g.confident & (g.outcome == "undecided")).sum()), verdict="context: counts only",
                  basis="no group statement (rule)"))
pd.DataFrame(V).to_csv(RES / "verdict.tsv", sep="\t", index=False)
cand = U[U.set.isin(["candidate_primary", "context_candidate_gene_units"])].merge(
    S[["model_id", "protein", "env_start", "env_end", "seg_len"]], on="model_id")
cand[["model_id", "set", "protein", "env_start", "env_end", "seg_len", "mean_plddt_envelope", "confident", "S_OAF",
      "S_GEN", "Delta", "best_hit_model", "best_hit_class", "best_TM", "foldseek_best_bits_OAF",
      "foldseek_best_bits_GEN", "secondary_SL_cluster", "outcome"]].to_csv(RES / "candidate_units.tsv", sep="\t",
                                                                           index=False, na_rep="NA")
C = pd.DataFrame(cal, columns=["name", "value", "definition"])
C.to_csv(RES / "calibration.tsv", sep="\t", index=False)
print(C[["name", "value"]].to_string(index=False))
print(pd.DataFrame(V)[["question", "n_units", "n_confident", "n_OAF_like", "n_generic_like", "n_undecided",
                       "verdict"]].to_string(index=False))
print(cand[["model_id", "set", "mean_plddt_envelope", "S_OAF", "S_GEN", "Delta", "best_hit_class", "outcome"]]
      .to_string(index=False))
