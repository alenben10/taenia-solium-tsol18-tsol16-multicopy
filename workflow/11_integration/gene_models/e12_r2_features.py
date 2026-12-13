#!/usr/bin/env python3
"""Round 2 grading, step 3: protein features of the models whose sequence changed in round 2, with the round-1
machinery of e04_features.py (same tools, same settings, same work/ cache keyed by the md5 of the protein set):
  * complete joined / completed proteins (r2_joined_models.faa): DeepSig (euk), PredGPI, TMbed (CPU, CUDA_VISIBLE_DEVICES="",
    1 thread), module-08 topology rule (imported), module-10 FnIII unit classifier + named-type rule;
  * fragments / partial models (not protein predictions): module-10 unit classifier and named type only; no signal
    peptide, TM or GPI call is made for a sequence without its own N-terminus;
  * CDS translations of the family GenBank records (for the architecture form of r2_cdna_records.tsv): classifier only.
All topology terms are 'predicted'. Writes r2_changed_model_features.tsv and intermediate/r2_record_architecture.tsv.
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402
import e04_features as F4  # noqa: E402

_run = G.run_in_env


def _run_1thread(env, cmd, cwd=None, extra_env=None, log=None):
    """G.run_in_env with one OpenMP / BLAS thread (round-2 runs: one CPU thread)."""
    e = dict(extra_env or {})
    e.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
              "TF_NUM_INTRAOP_THREADS": "1", "TF_NUM_INTEROP_THREADS": "1", "CUDA_VISIBLE_DEVICES": ""})
    return _run(env, cmd, cwd=cwd, extra_env=e, log=log)


G.run_in_env = _run_1thread


def run_tmbed_1thread(fa, h):
    """as e04_features.run_tmbed, one CPU thread (cache file name differs from the 2-thread round-1 runs)."""
    out = F4.TOOLS / f"tmbed_t1.{h}.pred"
    if not out.exists():
        hf = G.ROOT / (G.cfg("prott5_cache") or "data/topology/hf_cache")
        G.run_in_env(G.env_name("env_adhesome_tmbed", "adhesome-tmbed"),
                     f"nice -n 10 tmbed predict -f '{fa}' -p '{out}.part' --out-format 0 --no-use-gpu -t 1 "
                     f"&& mv '{out}.part' '{out}'",
                     extra_env={"HF_HOME": str(hf), "HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1",
                                "OMP_NUM_THREADS": "1"},
                     log=F4.TOOLS / f"tmbed_t1.{h}.log")
    lab = {}
    lines = open(out).read().split("\n")
    for j in range(0, len(lines) - 2, 3):
        if lines[j].startswith(">"):
            lab[lines[j][1:].split()[0]] = lines[j + 2].strip()
    return lab


def pid(s):
    return "p" + hashlib.md5(s.encode()).hexdigest()[:16]


def classify(seqs):
    fa, h = F4.tool_input(seqs)
    P, U, pre = F4.run_classifier(fa, h)
    NT = F4.named_types(U, pre).set_index("protein")
    return P.set_index("protein"), NT, h


def main():
    M = G.read_tsv(G.OUT / "intermediate/r2_model_catalogue.tsv")
    # full tool set: complete joined proteins and complete ORFs of joined models whose N-terminus is unresolved (the
    # latter reported with presentable_as_prediction = no)
    full = M.complete_orf.astype(str).eq("True") & M.status.astype(str).str.startswith(("joined_", "completed_"))
    complete = M[full]
    other = M[~full]
    # ---- records: CDS translations of the family GenBank records
    recs, partial = {}, {}
    for r in SeqIO.parse(str(L.BUNDLE / "genbank_family_records.gb"), "genbank"):
        for k, f in enumerate([f for f in r.features if f.type == "CDS"]):
            t = f.qualifiers.get("translation", [""])[0]
            if t:
                recs[f"{r.id}|cds{k + 1}"] = t
                partial[f"{r.id}|cds{k + 1}"] = (type(f.location.start).__name__ != "ExactPosition" or
                                                 type(f.location.end).__name__ != "ExactPosition")
    # ---- full tool set on complete joined proteins
    seqA = {pid(s): s for s in complete.protein}
    faA, hA = F4.tool_input(seqA)
    ds = F4.run_deepsig(faA, hA)
    gp = F4.run_predgpi(faA, hA)
    tmb = run_tmbed_1thread(faA, hA)
    ns, md5_08 = F4.load_module08_rule()
    # ---- classifier on everything (one set)
    allseq = dict(seqA)
    allseq.update({pid(s): s for s in other.protein if isinstance(s, str) and s})
    allseq.update({pid(s): s for s in recs.values()})
    PI, NT, hC = classify(allseq)
    rows = []
    for m in M.itertuples():
        s = m.protein
        p = pid(s)
        d = dict(model_id=m.model_id, unit_ids=m.unit_ids, status=m.status,
                 protein_prediction_status=m.protein_prediction_status, sequence_length=len(s), protein_id=p)
        if p in seqA:
            f = F4.module08_call(ns, s, ds.get(p), tmb.get(p), gp.get(p))
            d.update({k: f[k] for k in ("starts_with_met", "sp_deepsig", "sp_deepsig_end", "sp_tmbed", "sp_call", "n_tm",
                                        "tm_segments", "predgpi_score", "gpi_call", "topology_class")})
            if m.protein_prediction_status == "complete_protein":
                d["prediction_wording"] = F4.wording(f)
                d["presentable_as_prediction"] = "yes"
            else:
                d["prediction_wording"] = (("exons beyond the tsol_wbps contig end follow a paralogue-level transcript: "
                                            if str(m.status).startswith("completed_") else "N-terminus unresolved: ") +
                                           "tool output for this variant only, not a protein prediction (" + F4.wording(f) + ")")
                d["presentable_as_prediction"] = "no"
        else:
            for k in ("starts_with_met", "sp_deepsig", "sp_deepsig_end", "sp_tmbed", "sp_call", "n_tm", "tm_segments",
                      "predgpi_score", "gpi_call", "topology_class"):
                d[k] = "not_called_fragment"
            d["prediction_wording"] = "fragment: no signal-peptide, TM or GPI call (not a protein prediction)"
            d["presentable_as_prediction"] = "no"
        if p in PI.index:
            r = PI.loc[p]
            d.update(family_class=r.family_class, architecture=r.architecture, unit_order=r.unit_order,
                     canonical_small_antigen=r.canonical_small_antigen, n_OAF_units=r.n_OAF_units, fn3_units=r.units)
        else:
            d.update(family_class="none", architecture="NA", unit_order="NA", canonical_small_antigen=False,
                     n_OAF_units=0, fn3_units="NA")
        d["nearest_named_type"] = NT.nearest_named_type.get(p, "NA") if len(NT) else "NA"
        d["named_type_call"] = NT.named_type_call.get(p, "NA") if len(NT) else "NA"
        rows.append(d)
    out = pd.DataFrame(rows)
    out["tools"] = ("DeepSig 1.2.5 euk; PredGPI (>= 0.70 and SP); TMbed 1.0.2 CPU 1 thread; module-08 rule md5 " + md5_08[:8] +
                    "; module-10 22_classify_units.py --tag tsol_wbps; tool input md5 " + hA[:8] + " / classifier " + hC[:8])
    G.write_tsv(out, "r2_changed_model_features.tsv", sort=["model_id"])
    ra = []
    for k, s in sorted(recs.items()):
        p = pid(s)
        r = PI.loc[p] if p in PI.index else None
        ra.append(dict(record_cds=k, accession=k.split("|")[0], protein_length=len(s), cds_partial=partial.get(k, False),
                       family_class=(r.family_class if r is not None else "none"),
                       architecture=(r.architecture if r is not None else "NA"),
                       unit_order=(r.unit_order if r is not None else "NA"),
                       n_OAF_units=(int(r.n_OAF_units) if r is not None else 0),
                       n_oncA_like_units=(int(r.n_oncA_like_units) if r is not None and "n_oncA_like_units" in r else 0),
                       canonical_small_antigen=(r.canonical_small_antigen if r is not None else False),
                       nearest_named_type=(NT.nearest_named_type.get(p, "NA") if len(NT) else "NA"),
                       named_type_call=(NT.named_type_call.get(p, "NA") if len(NT) else "NA")))
    G.write_tsv(pd.DataFrame(ra), "intermediate/r2_record_architecture.tsv", sort=["record_cds"])
    print(out[["model_id", "sp_call", "gpi_call", "topology_class", "family_class", "unit_order", "n_OAF_units",
               "named_type_call"]].to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
