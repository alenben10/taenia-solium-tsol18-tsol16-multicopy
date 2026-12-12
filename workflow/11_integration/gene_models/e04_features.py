#!/usr/bin/env python3
"""E2 (second part): re-derive the protein features of the models with the tools and rules of modules 08 and 10.

Proteins: every catalogue model of every unit (WBPS, curated, locus model) and every selected revised model, so
that (i) old (round-0 model) and new (selected model) values come from one pipeline and (ii) the WBPS and the
curated model of a homology-only locus can be shown side by side.
Tools (same settings as module 08, CPU only, cached by sequence-set md5 in work/tools/):
  * DeepSig 1.2.5, eukaryotic model (env adhesome-deepsig): deepsig -f in.faa -o out.gff3 -k euk -t 1
  * TMbed 1.0.2 on CPU (env adhesome-tmbed; ProtT5 from data/topology/hf_cache, offline; CUDA_VISIBLE_DEVICES=""):
    tmbed predict -f in.faa -p out.pred --out-format 0 --no-use-gpu -t 2
  * PredGPI (data/topology/predgpi, env adhesome-deepsig): predgpi.py -f in.faa -o out.gff3 -m gff3
  * module-08 topology rule: functions topo(), tm_segments(), kd_segments() are loaded from
    workflow/08_adhesome/40_topology_classify.py (AST import of the function definitions, not re-implemented);
    the SP / GPI composition (lines of that script's per-gene loop) is reproduced in module08_call() and
    validated against the stored module-08 calls.
  * module-10 FnIII unit rule: workflow/10_antigen_family/22_classify_units.py --tag tsol_wbps (frozen rule,
    reference units and detectors of data/antigen_family/r1 read-only), output in work/classify/; named type by
    the rule of 28_locus_tables_r1.py (r1_named_type_label.tsv thresholds), validated on unchanged proteins.
Writes revised_model_features.tsv, model_features_all.tsv, checks/check_feature_rederivation.tsv.
"""
import ast
import hashlib
import importlib.util
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402

TOOLS = G.WORK / "tools"


# ----------------------------------------------------------------------------------- module-08 rule (imported)
def load_module08_rule():
    src = (G.MOD08 / "40_topology_classify.py").read_text()
    tree = ast.parse(src)
    keep = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ("topo", "tm_segments", "kd_segments")]
    keep += [n for n in tree.body if isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "KD" for t in n.targets)]
    ns = {"re": re}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(G.MOD08 / "40_topology_classify.py"), "exec"), ns)
    return ns, hashlib.md5(src.encode()).hexdigest()


def module08_call(ns, seq, ds_end, lab, gp):
    """SP / TM / GPI / topology as in 40_topology_classify.py (per-gene loop: SP block, TM block, GPI block)."""
    L = len(seq)
    met = seq[:1] == "M"
    sp_ds = ds_end is not None
    sp_tmb = None if lab is None else lab.startswith("S")
    sp_end = ds_end if sp_ds else 0
    if sp_tmb:
        sp_end = max(sp_end, len(lab) - len(lab.lstrip("S")))
    n_sp = int(sp_ds) + int(bool(sp_tmb))
    sp_call = "yes" if n_sp > 0 else ("unknown" if not met else "no")
    if lab is not None:
        segs = [s for s in ns["tm_segments"](lab) if s[0] > sp_end]
        tm_source = "TMbed"
    else:
        segs, tm_source = ns["kd_segments"](seq, sp_end), "KD_hydropathy_fallback"
    gpi_call = bool(gp and gp[1] >= 0.70 and sp_call == "yes")
    if gpi_call and segs and segs[-1][0] >= L - 40:
        segs = segs[:-1]
    tclass, _ = ns["topo"](sp_call, gpi_call, segs, L)
    # uniform variant (DeepSig + Kyte-Doolittle), as topology_class_uniform of module 08
    sp_u = "yes" if sp_ds else ("unknown" if not met else "no")
    segs_u = ns["kd_segments"](seq, ds_end if sp_ds else 0)
    gpi_u = bool(gp and gp[1] >= 0.70 and sp_u == "yes")
    if gpi_u and segs_u and segs_u[-1][0] >= L - 40:
        segs_u = segs_u[:-1]
    tclass_u, _ = ns["topo"](sp_u, gpi_u, segs_u, L)
    return dict(starts_with_met=met, sp_deepsig="yes" if sp_ds else "no", sp_deepsig_end=ds_end if sp_ds else np.nan,
                sp_tmbed=("NA" if sp_tmb is None else ("yes" if sp_tmb else "no")), n_sp_tools=n_sp, sp_call=sp_call,
                tm_source=tm_source, n_tm=len(segs), tm_segments=";".join(f"{a}-{b}{o}" for a, b, o in segs),
                predgpi_score=(gp[1] if gp else np.nan), predgpi_omega=(gp[0] if gp else np.nan),
                gpi_call="yes" if gpi_call else "no", topology_class=tclass, topology_class_uniform=tclass_u)


# ----------------------------------------------------------------------------------- tool runs (cached)
def tool_input(seqs):
    """seqs: dict id -> protein. Returns (fasta path, md5). Internal stops are written as X."""
    TOOLS.mkdir(parents=True, exist_ok=True)
    body = "".join(f">{k}\n{v.replace('*', 'X')}\n" for k, v in sorted(seqs.items()))
    h = hashlib.md5(body.encode()).hexdigest()
    p = TOOLS / f"proteins.{h}.faa"
    if not p.exists():
        p.write_text(body)
    return p, h


def run_deepsig(fa, h):
    out = TOOLS / f"deepsig.{h}.gff3"
    if not out.exists():
        G.run_in_env(G.env_name("env_adhesome_deepsig", "adhesome-deepsig"),
                     f"nice -n 10 deepsig -f '{fa}' -o '{out}.part' -k euk -t 1 && mv '{out}.part' '{out}'",
                     log=TOOLS / f"deepsig.{h}.log")
    d = {}
    for line in open(out):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[2] == "Signal peptide":
            d[f[0]] = int(f[4])
    return d


def run_predgpi(fa, h):
    out = TOOLS / f"predgpi.{h}.gff3"
    home = G.ROOT / (G.cfg("predgpi_dir") or "data/topology/predgpi")
    if not out.exists():
        wd = TOOLS / f"predgpi_wd.{h}"
        wd.mkdir(exist_ok=True)
        G.run_in_env(G.env_name("env_adhesome_deepsig", "adhesome-deepsig"),
                     f"nice -n 10 python '{home}/predgpi.py' -f '{fa}' -o '{out}.part' -m gff3 && mv '{out}.part' '{out}'",
                     cwd=wd, extra_env={"PREDGPI_HOME": str(home)}, log=TOOLS / f"predgpi.{h}.log")
    d = {}
    for line in open(out):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[2] == "GPI-anchor":
            d[f[0]] = (int(f[3]), float(f[5]))
    return d


def run_tmbed(fa, h):
    out = TOOLS / f"tmbed.{h}.pred"
    if not out.exists():
        hf = G.ROOT / (G.cfg("prott5_cache") or "data/topology/hf_cache")
        G.run_in_env(G.env_name("env_adhesome_tmbed", "adhesome-tmbed"),
                     f"nice -n 10 tmbed predict -f '{fa}' -p '{out}.part' --out-format 0 --no-use-gpu -t 2 "
                     f"&& mv '{out}.part' '{out}'",
                     extra_env={"HF_HOME": str(hf), "HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1"},
                     log=TOOLS / f"tmbed.{h}.log")
    lab = {}
    lines = open(out).read().split("\n")
    for j in range(0, len(lines) - 2, 3):
        if lines[j].startswith(">"):
            lab[lines[j][1:].split()[0]] = lines[j + 2].strip()
    return lab


def run_classifier(fa, h):
    pre = G.WORK / "classify" / f"proteins.{h}"
    if not Path(str(pre) + ".proteins.tsv").exists():
        pre.parent.mkdir(parents=True, exist_ok=True)
        G.run_in_env(G.env_name("env_adhesome", "adhesome"),
                     f"nice -n 10 python3 -I '{G.MOD10 / '22_classify_units.py'}' --faa '{fa}' --tag tsol_wbps "
                     f"--out '{pre}' --cpu 1", cwd=G.ROOT, log=G.WORK / "classify" / f"classify.{h}.log")
    P = pd.read_csv(str(pre) + ".proteins.tsv", sep="\t")
    U = pd.read_csv(str(pre) + ".units.tsv", sep="\t")
    return P, U, pre


def named_types(U, pre):
    """nearest named OAF type per protein, rule of workflow/10_antigen_family/28_locus_tables_r1.py named_types()."""
    spec = importlib.util.spec_from_file_location("r1c", G.MOD10 / "22_classify_units.py")
    C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
    p = pd.read_csv(G.MOD10 / "r1_named_type_label.tsv", sep="\t")
    Pn = dict(zip(p.name, p.value))
    tmin, marg = float(Pn["named_type_min_bits"]), float(Pn["named_type_margin_bits"])
    OAF_TYPES = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2", "EG95", "oncB"]
    cat = pd.read_csv(G.AF / "fn3_units.tsv", sep="\t")
    named = cat[(cat.source == "reference_uniprot") & cat.named_type.isin(OAF_TYPES)]
    ntype = dict(zip(named.unit_id, named.named_type))
    Uo = U[U.unit_class == "OAF"]
    tbl = Path(str(pre) + ".work/units_vs_ref.tbl")
    if not len(Uo) or not tbl.exists():
        return pd.DataFrame(columns=["protein", "nearest_named_type", "nearest_named_type_bits", "named_type_call"])
    h = C.phmmer_units(None, None, tbl, "1", None)
    h = h[h.ref_unit.isin(ntype) & h.unit_id.isin(Uo.unit_id)].copy()
    h["named_type"] = h.ref_unit.map(ntype)
    h = h.sort_values(["unit_id", "named_type", "bits", "ref_unit"], ascending=[True, True, False, True], kind="mergesort") \
         .drop_duplicates(["unit_id", "named_type"])
    best = {u: g.sort_values(["bits", "named_type"], ascending=[False, True], kind="mergesort") for u, g in h.groupby("unit_id")}
    rows = []
    for u in Uo.itertuples():
        g = best.get(u.unit_id)
        if g is None or not len(g):
            t1, b1, t2, b2 = "none", 0.0, "none", 0.0
        else:
            t1, b1 = g.iloc[0].named_type, g.iloc[0].bits
            t2, b2 = (g.iloc[1].named_type, g.iloc[1].bits) if len(g) > 1 else ("none", 0.0)
        rows.append(dict(protein=u.protein, unit_start=u.unit_start, nearest_named_type=t1, nearest_named_type_bits=b1,
                         named_type_call=(t1 if (b1 >= tmin and b1 - b2 > marg) else "divergent_unnamed")))
    N = pd.DataFrame(rows)
    return N.sort_values(["protein", "nearest_named_type_bits", "unit_start"], ascending=[True, False, True],
                         kind="mergesort").drop_duplicates("protein")


FEATURES = ["protein_length", "starts_with_met", "sp_deepsig", "sp_deepsig_end", "sp_tmbed", "sp_call", "n_tm",
            "tm_segments", "predgpi_score", "gpi_call", "topology_class", "topology_class_uniform",
            "family_class", "architecture", "unit_order", "canonical_small_antigen", "n_OAF_units",
            "fn3_units", "integrity_flags_module10_rule", "nearest_named_type", "named_type_call", "prediction_wording"]


def wording(r):
    """plain-language prediction label (never 'surface')."""
    t = r["topology_class"]
    if t == "gpi_anchored":
        return "predicted GPI-anchored (signal peptide + PredGPI omega site)"
    if t == "secreted":
        return "predicted secreted (signal peptide, no TM segment)"
    if t in ("type_I_single_pass", "other_single_pass", "multi_pass"):
        return f"predicted membrane ({t.replace('_', ' ')})"
    if t == "unknown_nterm_incomplete":
        return "unknown (N-terminally incomplete model)"
    if t == "no_sp_no_tm":
        return "no signal peptide predicted"
    return "NA"


def main():
    (G.OUT / "checks").mkdir(parents=True, exist_ok=True)
    MA = G.read_tsv(G.OUT / "intermediate/models_all.tsv").set_index("model_id")
    S = G.read_tsv(G.OUT / "model_selection.tsv")
    UN = G.read_tsv(G.OUT / "intermediate/units_with_revised.tsv")
    want = set()
    for u in UN.itertuples():
        for m in str(u.candidate_models).split(";"):
            if m and not m.startswith("revised:"):
                want.add(m)
    want |= set(S.model_selected)
    seq_of = {m: MA.loc[m].protein for m in sorted(want)}
    by_md5 = {}
    for m, s in seq_of.items():
        by_md5.setdefault(hashlib.md5(s.encode()).hexdigest()[:16], s)
    pid = {m: "p" + hashlib.md5(s.encode()).hexdigest()[:16] for m, s in seq_of.items()}
    seqs = {"p" + k: v for k, v in by_md5.items()}
    fa, h = tool_input(seqs)
    ds = run_deepsig(fa, h)
    gp = run_predgpi(fa, h)
    tmb = run_tmbed(fa, h)
    P, U, pre = run_classifier(fa, h)
    NT = named_types(U, pre).set_index("protein")
    ns, md5_08 = load_module08_rule()
    Pi = P.set_index("protein")
    feats = {}
    for p, s in seqs.items():
        f = module08_call(ns, s, ds.get(p), tmb.get(p), gp.get(p))
        f["protein_length"] = len(s)
        if p in Pi.index:
            r = Pi.loc[p]
            f.update(family_class=r.family_class, architecture=r.architecture, unit_order=r.unit_order,
                     canonical_small_antigen=r.canonical_small_antigen, n_OAF_units=r.n_OAF_units,
                     fn3_units=r.units, integrity_flags_module10_rule=r.integrity_flags)
        else:
            f.update(family_class="none", architecture="NA", unit_order="NA", canonical_small_antigen=False,
                     n_OAF_units=0, fn3_units="NA", integrity_flags_module10_rule="NA")
        if p in NT.index:
            f.update(nearest_named_type=NT.loc[p].nearest_named_type, named_type_call=NT.loc[p].named_type_call)
        else:
            f.update(nearest_named_type="NA", named_type_call="NA")
        f["prediction_wording"] = wording(f)
        feats[p] = f
    # ---- every model
    rows = []
    for m in sorted(want):
        rows.append(dict(model_id=m, protein_id=pid[m], **{k: feats[pid[m]][k] for k in FEATURES}))
    A = pd.DataFrame(rows)
    G.write_tsv(A, "model_features_all.tsv", sort=["model_id"])
    Ai = A.set_index("model_id")

    # ---- old (round-0 model) vs new (selected model), all units
    snap = G.read_tsv(G.SNAP / "master_round0_model_columns.tsv", dtype=str)
    snap = snap[snap.gene_id.astype(str).str.startswith("TsM_")].drop_duplicates("gene_id").set_index("gene_id")
    FU = G.read_tsv(G.AF / "family_union_genes.tsv")
    FU = FU[FU.tag == "tsol_wbps"].set_index("gene_id")
    out = []
    for r in S.sort_values(["row_type", "unit_id"]).itertuples():
        r0 = r.round0_model if r.round0_model in Ai.index else None
        new = Ai.loc[r.model_selected]
        old = Ai.loc[r0] if r0 else None
        d = dict(unit_id=r.unit_id, row_type=r.row_type, gene_id=r.gene_id, locus_ids=r.locus_ids,
                 round0_model=r.round0_model, model_selected=r.model_selected,
                 protein_changed=(old is None) or (MA.loc[r.model_selected].protein != MA.loc[r0].protein))
        for k in FEATURES:
            o = old[k] if old is not None else np.nan
            n = new[k]
            d[f"{k}_round0_model"] = o
            d[f"{k}_selected"] = n
            d[f"{k}_changed"] = (str(o) != str(n)) if old is not None else np.nan
        # stored round-0 values (as used in round-0 tables), for reference
        if r.row_type == "gene" and r.gene_id in snap.index:
            sn = snap.loc[r.gene_id]
            d.update(round0_stored_sp_effective=sn.get("sp_effective"), round0_stored_topology_class_WBPS=sn.get("topology_class"),
                     round0_stored_C2_call_effective=sn.get("surface_candidate_effective"))
        else:
            d.update(round0_stored_sp_effective=np.nan, round0_stored_topology_class_WBPS=np.nan,
                     round0_stored_C2_call_effective=np.nan)
        d["module10_family_class_WBPS_protein"] = FU.family_class.get(r.gene_id, np.nan) if r.row_type == "gene" else np.nan
        out.append(d)
    O = pd.DataFrame(out)
    O["n_features_changed"] = O[[c for c in O.columns if c.endswith("_changed") and c != "protein_changed"]].apply(
        lambda x: int(sum(v is True for v in x)), axis=1)
    G.write_tsv(O, "revised_model_features.tsv", sort=["row_type", "unit_id"])

    # ---- validation: unchanged WBPS proteins vs stored module-08 / module-10 calls
    T8 = G.read_tsv(G.ADH / "tsol_adhesome_genes.tsv").set_index("gene_id")
    GW = G.read_tsv(G.ORTH / "tsol_gene_annotation_genomewide.tsv").set_index("gene_id")
    chk = []
    for g in sorted(FU.index):
        m = f"WBPS:{g}"
        if m not in Ai.index:
            continue
        a = Ai.loc[m]
        row = dict(gene_id=g, in_module08_adhesome=g in T8.index)
        if g in T8.index:
            t = T8.loc[g]
            for k, tk in (("sp_deepsig", "sp_deepsig"), ("sp_tmbed", "sp_tmbed"), ("sp_call", "sp_call"),
                          ("n_tm", "n_tm"), ("gpi_call", "gpi_call"), ("topology_class", "topology_class")):
                sv = t[tk]
                sv = str(int(float(sv))) if k == "n_tm" and pd.notna(sv) else str(sv)
                av = str(int(a[k])) if k == "n_tm" else str(a[k])
                row[f"{k}_stored"] = sv; row[f"{k}_rederived"] = av; row[f"{k}_agree"] = sv == av
            ps = t["predgpi_score"]
            row["predgpi_score_stored"] = ps; row["predgpi_score_rederived"] = a["predgpi_score"]
            row["predgpi_score_agree"] = (pd.isna(ps) and pd.isna(a["predgpi_score"])) or \
                (pd.notna(ps) and pd.notna(a["predgpi_score"]) and abs(float(ps) - float(a["predgpi_score"])) < 1e-3)
        if g in GW.index:
            w = GW.loc[g]
            row["sp_deepsig_genomewide_stored"] = w.sp_deepsig
            row["sp_deepsig_genomewide_agree"] = str(w.sp_deepsig) == str(a.sp_deepsig)
            row["topology_class_uniform_stored"] = w.topology_class_uniform
            row["topology_class_uniform_agree"] = str(w.topology_class_uniform) == str(a.topology_class_uniform)
        f = FU.loc[g]
        norm = lambda v: "NA" if (v is None or (isinstance(v, float) and np.isnan(v)) or str(v) in ("nan", "NA", "")) else str(v)
        for k in ("family_class", "architecture", "unit_order", "canonical_small_antigen", "named_type_call"):
            sv, av = norm(f[k]), norm(a[k])
            row[f"{k}_m10_stored"] = sv; row[f"{k}_m10_rederived"] = av; row[f"{k}_m10_agree"] = sv == av
        chk.append(row)
    K = pd.DataFrame(chk)
    G.write_tsv(K, "checks/check_feature_rederivation.tsv", sort=["gene_id"])
    summ = []
    for c in [c for c in K.columns if c.endswith("_agree")]:
        x = K[c].dropna()
        summ.append(dict(feature=c[:-6], n_compared=len(x), n_agree=int(x.astype(bool).sum()),
                         n_disagree=int((~x.astype(bool)).sum())))
    G.write_tsv(pd.DataFrame(summ), "checks/check_feature_rederivation_summary.tsv")
    pd.DataFrame([dict(item="module08_rule_source", value=G.rel(G.MOD08 / "40_topology_classify.py"), md5=md5_08),
                  dict(item="module10_classifier", value=G.rel(G.MOD10 / "22_classify_units.py"),
                       md5=G.md5(G.MOD10 / "22_classify_units.py")),
                  dict(item="module10_rule", value=G.rel(G.MOD10 / "r1_family_rule.tsv"), md5=G.md5(G.MOD10 / "r1_family_rule.tsv")),
                  dict(item="tool_input_fasta", value=G.rel(fa), md5=h)]).to_csv(
        G.OUT / "checks/feature_tool_provenance.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string())


if __name__ == "__main__":
    main()
