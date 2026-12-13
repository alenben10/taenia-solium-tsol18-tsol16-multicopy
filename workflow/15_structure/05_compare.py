"""Model quality, TM-align (query vs reference halves), Foldseek (secondary) and per-unit structure scores.

TM(q, r) = TM-align TM-score normalised by the length of q (chain 1 = query model = full segment PDB as written
by 04). Exclusions per query (DECISION_RULE.md): reference units of the same species as q, and reference units
with >= 90 % sequence identity to q (identity of the catalogue envelopes: identical aligned positions / length of
the shorter envelope, global alignment BLOSUM62 10/0.5, free end gaps), and q itself.
S_OAF / S_GEN = mean of the 5 highest TM over the confident OAF / generic reference half; Delta = S_OAF - S_GEN.
LOTO (for named-type OAF units): the OAF reference additionally loses every unit of the query's type group
(both domains of the two-domain types 45W and Tso31).

Outputs
  results/structure/model_quality.tsv, results/structure/plddt_filter_counts.tsv
  data/structure/tm_pairs.tsv.gz (long table), data/structure/foldseek_{3diaa,tm}.tsv.gz
  results/structure/unit_structure_scores.tsv (outcome column is filled by 06)
  data/structure/unit_scores_loto.tsv (LOTO Deltas, read by 06)
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DAT, FOLDSEEK, MODELS, RES, TMALIGN, seq_identity  # noqa: E402

FORCE = "--force" in sys.argv
TYPE_GROUP = {"18K": "18K", "16K": "16K", "45W_d1": "45W", "45W_d2": "45W", "Tso31_d1": "Tso31",
              "Tso31_d2": "Tso31", "EG95": "EG95", "oncB": "oncB"}
TOPK = 5
work = DAT / "compare"; work.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------ model quality
S = pd.read_csv(RES / "structure_set.tsv", sep="\t")
q = []
for r in S.itertuples():
    jf = MODELS / f"{r.model_id}.json"
    if not jf.exists():
        q.append(dict(model_id=r.model_id, seg_len=r.seg_len, mean_plddt_segment=np.nan, mean_plddt_envelope=np.nan,
                      ptm=np.nan, seconds=np.nan, device="not_predicted", confident=False)); continue
    m = json.loads(jf.read_text())
    pl = np.array(m["plddt"])
    assert len(pl) == r.seg_len and m["sequence"] == r.sequence
    a, b = r.env_start - r.seg_start, r.env_end - r.seg_start + 1
    env = pl[a:b]
    q.append(dict(model_id=r.model_id, seg_len=r.seg_len, mean_plddt_segment=round(pl.mean(), 2),
                  mean_plddt_envelope=round(env.mean(), 2), ptm=round(m["ptm"], 4), seconds=m["seconds"],
                  device=m["device"], confident=bool(env.mean() >= 70)))
Q = pd.DataFrame(q)
Q.to_csv(RES / "model_quality.tsv", sep="\t", index=False)
S = S.merge(Q[["model_id", "confident", "mean_plddt_envelope"]], on="model_id")
S["env_seq"] = [s[a - b:c - b + 1] for s, a, b, c in zip(S.sequence, S.env_start, S.seg_start, S.env_end)]
fc = S.groupby(["set", "split"], dropna=False).agg(n=("model_id", "size"), n_confident=("confident", "sum")).reset_index()
fc["n_discarded_plddt_lt70"] = fc.n - fc.n_confident
fc["fraction_confident"] = (fc.n_confident / fc.n).round(3)
fc.to_csv(RES / "plddt_filter_counts.tsv", sep="\t", index=False, na_rep="NA")
print(fc.to_string(index=False))

conf = S[S.confident].copy()
ref = conf[conf.split.eq("reference") & conf.set.isin(["OAF", "generic_FnIII"])].copy()
ref["rclass"] = ref.set.map({"OAF": "OAF", "generic_FnIII": "generic_FnIII"})
print(f"confident models {len(conf)}; confident reference-half models: OAF {sum(ref.set == 'OAF')}, "
      f"generic {sum(ref.set == 'generic_FnIII')}")

# ------------------------------------------------------------------ TM-align: every confident model vs reference
lists_changed = False
for fn, ids in (("query.list", conf.model_id), ("ref.list", ref.model_id)):
    txt = "".join(f"{m}.pdb\n" for m in ids)
    if not (work / fn).exists() or (work / fn).read_text() != txt:
        (work / fn).write_text(txt); lists_changed = True
raw = work / "tmalign_raw.tsv"
if FORCE or lists_changed or not raw.exists():
    with open(raw, "w") as fo:
        subprocess.run([TMALIGN, "-dir1", f"{MODELS}/", str(work / "query.list"), "-dir2", f"{MODELS}/",
                        str(work / "ref.list"), "-outfmt", "2"], stdout=fo, check=True)
T = pd.read_csv(raw, sep="\t")
T = T[T.PDBchain2.notna()].copy()          # drop the "#Total CPU time" footer line
T.columns = [c.lstrip("#") for c in T.columns]
T["query"] = T.PDBchain1.map(lambda s: Path(s.split(":")[0]).stem)
T["target"] = T.PDBchain2.map(lambda s: Path(s.split(":")[0]).stem)
T = T[T["query"] != T["target"]].copy()
T = T.rename(columns={"TM1": "TM_q", "TM2": "TM_t"})[["query", "target", "TM_q", "TM_t", "RMSD", "L1", "L2", "Lali"]]
assert len(T) == len(conf) * len(ref) - len(set(conf.model_id) & set(ref.model_id)), "TM-align pairs missing"
sp = dict(zip(S.model_id, S.species)); env = dict(zip(S.model_id, S.env_seq))
T["target_class"] = T.target.map(dict(zip(ref.model_id, ref.rclass)))
T["target_named_type"] = T.target.map(dict(zip(ref.model_id, ref.named_type)))
T["same_species"] = [sp[a] == sp[b] for a, b in zip(T["query"], T.target)]
T["env_identity"] = [round(seq_identity(env[a], env[b]), 4) for a, b in zip(T["query"], T.target)]
T["excluded"] = T.same_species | (T.env_identity >= 0.90)
T.to_csv(DAT / "tm_pairs.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})  # byte-stable re-run

# ------------------------------------------------------------------ Foldseek (secondary): 3Di+AA and TM mode
fs_cols = "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,fident,qlen,tlen"
fsd = work / "foldseek_all"; fsd.mkdir(exist_ok=True)
for m in conf.model_id:   # all confident models, all-vs-all
    dst = fsd / f"{m}.pdb"
    if not dst.exists():
        dst.symlink_to(MODELS / f"{m}.pdb")
for mode, extra in [("3diaa", []), ("tm", ["--alignment-type", "1"])]:
    out = DAT / f"foldseek_{mode}.tsv"
    if FORCE or not (DAT / f"foldseek_{mode}.tsv.gz").exists():
        subprocess.run([FOLDSEEK, "easy-search", str(fsd), str(fsd), str(out), str(work / f"tmp_fs_{mode}"),
                        "--exhaustive-search", "1", "-e", "10", "--threads", "1", "-v", "1",
                        "--format-output", fs_cols] + extra, check=True)
        F = pd.read_csv(out, sep="\t", header=None, names=fs_cols.split(","))
        F.to_csv(DAT / f"foldseek_{mode}.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0}); out.unlink()
F3 = pd.read_csv(DAT / "foldseek_3diaa.tsv.gz", sep="\t")
FT = pd.read_csv(DAT / "foldseek_tm.tsv.gz", sep="\t")
for F in (F3, FT):
    for c in ("query", "target"):
        F[c] = F[c].astype(str).str.replace(r"\.pdb$", "", regex=True)
excl = set(zip(T.loc[T.excluded, "query"], T.loc[T.excluded, "target"]))


def ref_hits(F, qid, cls, drop_types=()):
    g = F[(F["query"] == qid) & (F.target != qid) & F.target.isin(ref.model_id)]
    g = g[[(qid, t) not in excl for t in g.target]]
    g = g[g.target.map(dict(zip(ref.model_id, ref.rclass))) == cls]
    if drop_types:
        g = g[~g.target.map(dict(zip(ref.model_id, ref.named_type))).isin(drop_types)]
    return g


# ------------------------------------------------------------------ per-unit scores
def scores(qid, drop_types=()):
    g = T[(T["query"] == qid) & ~T.excluded]
    go = g[(g.target_class == "OAF") & ~g.target_named_type.isin(drop_types)]
    gg = g[g.target_class == "generic_FnIII"]
    s_oaf = go.TM_q.nlargest(TOPK).mean() if len(go) else np.nan
    s_gen = gg.TM_q.nlargest(TOPK).mean() if len(gg) else np.nan
    both = pd.concat([go, gg])
    best = both.loc[both.TM_q.idxmax()] if len(both) else None
    return dict(S_OAF=s_oaf, S_GEN=s_gen, Delta=s_oaf - s_gen,
                best_hit_model=best.target if best is not None else "NA",
                best_hit_class=best.target_class if best is not None else "NA",
                best_TM=best.TM_q if best is not None else np.nan, n_ref_OAF_used=len(go), n_ref_GEN_used=len(gg))


rows, loto = [], []
for r in S.itertuples():
    base = dict(model_id=r.model_id, set=r.set, split=r.split, stratum=r.stratum, named_type=r.named_type,
                species=r.species, mean_plddt_envelope=r.mean_plddt_envelope, confident=r.confident)
    if not r.confident:
        rows.append({**base, "S_OAF": np.nan, "S_GEN": np.nan, "Delta": np.nan, "best_hit_model": "NA",
                     "best_hit_class": "NA", "best_TM": np.nan, "n_ref_OAF_used": 0, "n_ref_GEN_used": 0}); continue
    sc = scores(r.model_id)
    fo, fg = ref_hits(F3, r.model_id, "OAF"), ref_hits(F3, r.model_id, "generic_FnIII")
    to, tg = ref_hits(FT, r.model_id, "OAF"), ref_hits(FT, r.model_id, "generic_FnIII")
    rows.append({**base, **sc,
                 "foldseek_best_bits_OAF": fo.bits.max() if len(fo) else np.nan,
                 "foldseek_best_bits_GEN": fg.bits.max() if len(fg) else np.nan,
                 "foldseek_best_evalue_OAF": fo.evalue.min() if len(fo) else np.nan,
                 "foldseek_best_evalue_GEN": fg.evalue.min() if len(fg) else np.nan,
                 "foldseek_tmmode_best_qtm_OAF": to.qtmscore.max() if len(to) else np.nan,
                 "foldseek_tmmode_best_qtm_GEN": tg.qtmscore.max() if len(tg) else np.nan})
    if r.set == "OAF" and r.named_type in TYPE_GROUP:
        grp = TYPE_GROUP[r.named_type]
        drop = tuple(k for k, v in TYPE_GROUP.items() if v == grp)
        loto.append({"model_id": r.model_id, "split": r.split, "named_type": r.named_type, "type_group": grp,
                     **{f"{k}_LOTO": v for k, v in scores(r.model_id, drop).items()}})
U = pd.DataFrame(rows)
for c in ("S_OAF", "S_GEN", "Delta", "best_TM"):
    U[c] = U[c].round(4)
U.to_csv(DAT / "unit_scores_raw.tsv", sep="\t", index=False, na_rep="NA")
L = pd.DataFrame(loto)
L.to_csv(DAT / "unit_scores_loto.tsv", sep="\t", index=False, na_rep="NA")
print(U.groupby(["set", "split"], dropna=False).Delta.describe().round(3).to_string())
print(f"LOTO units {len(L)}")
