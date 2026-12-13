"""Key numbers of module 15 (structure comparison), every value read from a table in results/structure/ (final
integration of round 2, 2026-12-13). No structure is predicted and nothing is recomputed from models: the script only
reads the result tables (and hashes DECISION_RULE.md).

Output: results/structure/r2_key_numbers.tsv (columns name, value, definition, source_file; one row per key; no
        duplicate names). Values derived here from table values (a sum, a min-max, a Wilson interval from two counts)
        say so in the definition ("derived").
Check : every number of results/structure/SUMMARY.md listed in SUMMARY_CHECKS must occur there in the stated form,
        and SUMMARY.md must not carry retired wording (final-integration rules); exit status 1 otherwise (nothing is
        written then).
Command (repo root): nice -n 10 python -I -B workflow/15_structure/08_r2_key_numbers.py      (seconds; any env with
        pandas; deterministic and idempotent: run twice, identical bytes)
"""
from __future__ import annotations

import hashlib
import math
import re
import sys
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parents[2]
RES = R / "results/structure"
W = R / "workflow/15_structure"
OUT = RES / "r2_key_numbers.tsv"
ROWS: list[dict] = []
ERR: list[str] = []


def T(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def K(name, value, definition, src):
    if any(r["name"] == name for r in ROWS):
        ERR.append(f"duplicate key {name}")
    ROWS.append(dict(name=name, value=str(value), definition=definition,
                     source_file=src if src.startswith(("results/", "workflow/")) else f"results/structure/{src}"))


def wilson(k, n, z=1.959963984540054):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    # ---- sets and confident models per class
    pc = T("plddt_filter_counts.tsv")
    cls = {"OAF": ["OAF"], "generic_FnIII": ["generic_FnIII"], "oncA_like": ["oncA_like"],
           "Mcorti_candidates": ["candidate_primary"], "context": [s for s in pc.set.unique() if s.startswith("context_")]}
    for k, sets in cls.items():
        x = pc[pc.set.isin(sets)]
        K(f"struct_set_n__{k}", int(x.n.sum()), f"models in the structure set, class {k} ({', '.join(sets)})", "plddt_filter_counts.tsv")
        K(f"struct_confident_n__{k}", int(x.n_confident.sum()),
          f"confident models (envelope mean pLDDT >= 70), class {k}", "plddt_filter_counts.tsv")
    for r in pc.itertuples():
        sp = "" if pd.isna(r.split) or str(r.split) == "NA" else f"__{r.split}"
        K(f"struct_confident__{r.set}{sp}", f"{int(r.n_confident)} of {int(r.n)}",
          f"confident / all models, set {r.set}{(' split ' + str(r.split)) if sp else ''}", "plddt_filter_counts.tsv")
    K("struct_models_total", int(pc.n.sum()), "unit / protein models predicted (ESMFold v1), all sets (derived: sum)", "plddt_filter_counts.tsv")
    K("struct_models_confident_total", int(pc.n_confident.sum()), "confident models, all sets (derived: sum)", "plddt_filter_counts.tsv")
    # ---- predictor check
    cal = T("calibration.tsv").set_index("name")["value"]
    K("struct_predictor_median_TM", cal["esmfold_vs_afdb_median_TM"],
      "median TM-score ESMFold vs AlphaFold DB v6 over the pairs with both envelope pLDDT >= 70", "calibration.tsv")
    K("struct_predictor_n_pairs_used", cal["esmfold_vs_afdb_n_pairs_used"], "ESMFold / AFDB pairs used (both pLDDT >= 70)", "calibration.tsv")
    K("struct_predictor_n_pairs_compared", cal["esmfold_vs_afdb_n_pairs_compared"], "ESMFold / AFDB pairs compared", "calibration.tsv")
    K("struct_predictor_adequacy", cal["predictor_adequacy"], "rule: median TM >= 0.70 adequate", "calibration.tsv")
    ea = T("esmfold_vs_afdb.tsv")
    used = ea[ea.both_plddt_ge70.astype(str) == "True"]
    K("struct_predictor_TM_range_used", f"{used.TM_norm_esmfold.min():.3f}-{used.TM_norm_esmfold.max():.3f}",
      "range of TM (normalised by the ESMFold model) over the used pairs (derived: min-max)", "esmfold_vs_afdb.tsv")
    o = ea[ea.accession == "O96346"]
    K("struct_predictor_TM_TSOL18_O96346", f"{float(o.TM_norm_esmfold.iloc[0]):.3f}", "TM ESMFold vs AFDB for the TSOL18 unit (UniProt O96346)", "esmfold_vs_afdb.tsv")
    # ---- calibration
    for k in ("AUC", "AUC_CI95_low", "AUC_CI95_high", "AUC_LOTO", "n_positives_heldout_OAF", "n_negatives_heldout_generic",
              "n_positives_LOTO", "can_discriminate", "t_hi", "t_lo", "t_gen95", "t_oaf05", "AUC_oncA_vs_heldout_generic",
              "secondary_SL_separation_TM"):
        K(f"struct_calibration_{k}", cal[k], T("calibration.tsv").set_index("name").loc[k, "definition"], "calibration.tsv")
    cu = T("calibration_units.tsv")
    for role, s in (("positive_heldout_OAF", "heldout_OAF"), ("positive_LOTO_named_type", "LOTO"), ("negative_heldout_generic", "heldout_generic")):
        d = cu[cu.role == role].Delta
        K(f"struct_calibration_Delta_range__{s}", f"{d.min():.4f} to {d.max():.4f}", f"Delta (S_OAF - S_GEN) range, {role} (derived: min-max)",
          "calibration_units.tsv")
    # ---- M. corti candidates
    cand = T("candidate_units.tsv")
    cp = cand[cand.set == "candidate_primary"]
    conf = cp[cp.confident.astype(str) == "True"]
    K("struct_candidates_Delta_range", f"{conf.Delta.min():+.3f} to {conf.Delta.max():+.3f}",
      "Delta of the confident M. corti candidate units (derived: min-max)", "candidate_units.tsv")
    v = T("verdict.tsv").set_index("question")
    m = v.loc["M_corti_candidates_primary"]
    no_model = int((cp.confident.astype(str) != "True").sum())
    K("struct_candidates_outcomes", f"{int(m.n_OAF_like)} OAF-like, {int(m.n_generic_like)} generic-like, {int(m.n_undecided)} undecided, "
      f"{no_model} without a confident model", "outcomes of the six candidate units under the decision rule", "verdict.tsv; candidate_units.tsv")
    K("struct_candidates_confident", f"{int(m.n_confident)} of {int(m.n_units)}", "confident candidate units", "verdict.tsv")
    K("struct_verdict_Mcorti", m.verdict, "verdict on the M. corti group under DECISION_RULE.md", "verdict.tsv")
    hg = cu[cu.role == "negative_heldout_generic"].Delta
    K("struct_candidates_above_heldout_generic", f"{int((hg < conf.Delta.min()).sum())} of {len(hg)}",
      "held-out generic units with Delta below the lowest confident candidate Delta (derived)", "calibration_units.tsv; candidate_units.tsv")
    # ---- oncA-like
    a = v.loc["oncA_like_secondary"]
    lo, hi = wilson(int(a.n_generic_like), int(a.n_confident))
    K("struct_oncA_generic_like", f"{int(a.n_generic_like)} of {int(a.n_confident)} confident ({100 * lo:.1f}-{100 * hi:.1f} %, Wilson 95 %)",
      "oncA-like units judged generic-like (derived: Wilson interval from the two counts)", "verdict.tsv")
    if f"({lo:.3f}, {hi:.3f})" not in str(a.basis):
        ERR.append(f"Wilson interval {lo:.3f}-{hi:.3f} not in verdict.tsv basis")
    K("struct_oncA_OAF_like", f"{int(a.n_OAF_like)} of {int(a.n_confident)}", "oncA-like units judged OAF-like", "verdict.tsv")
    K("struct_oncA_undecided", f"{int(a.n_undecided)} of {int(a.n_confident)}", "oncA-like units undecided", "verdict.tsv")
    K("struct_oncA_AUC_vs_heldout_generic", f"{float(cal['AUC_oncA_vs_heldout_generic']):.3f}",
      "ROC AUC of Delta, confident oncA-like vs held-out generic", "calibration.tsv")
    K("struct_verdict_oncA", "not closer to OAF than to generic FnIII" if a.verdict == "not closer" else a.verdict,
      "verdict on the oncA-like group under DECISION_RULE.md (table value 'not closer')", "verdict.tsv")
    K("struct_verdict_Mcorti_with_sequence", "undecided by sequence and by predicted structure",
      "combined wording: structure verdict 'undecided by structure' with the sequence status 'undecided_by_sequence'",
      "verdict.tsv; results/antigen_family/r2_boundary_mcorti_candidates.tsv")
    mc = pd.read_csv(R / "results/antigen_family/r2_boundary_mcorti_candidates.tsv", sep="\t", dtype=str)
    if m.verdict != "undecided by structure" or not mc.apply(lambda r: r.astype(str).str.contains("undecided_by_sequence").any(), axis=1).any():
        ERR.append("combined M. corti wording not supported by the two tables")
    # ---- GPU burst (header lines '# key<TAB>value')
    hdr = {}
    for line in (RES / "gpu_burst.tsv").read_text().splitlines():
        if line.startswith("# ") and "\t" in line:
            k, val = line[2:].split("\t", 1)
            hdr[k.strip()] = val.strip()
    for k in ("start", "end", "wall_seconds", "gpu_seconds_in_inference", "n_predicted", "peak_allocated_GiB", "peak_reserved_GiB",
              "memory_fraction_cap", "status", "gpu"):
        K(f"struct_gpu_{k}", hdr[k], f"GPU burst of the structure prediction: {k} (one burst, ruling 8)", "gpu_burst.tsv")
    # ---- decision rule
    sha = hashlib.sha256((W / "DECISION_RULE.md").read_bytes()).hexdigest()
    rec = (W / "DECISION_RULE.sha256").read_text().split()[0]
    if sha != rec:
        ERR.append("DECISION_RULE.md sha256 differs from DECISION_RULE.sha256")
    K("struct_decision_rule_sha256", sha, "sha256 of workflow/15_structure/DECISION_RULE.md (equals DECISION_RULE.sha256)",
      "workflow/15_structure/DECISION_RULE.md")
    # ---- SUMMARY.md: numbers equal the keys, no retired wording
    kv = {r["name"]: r["value"] for r in ROWS}
    summ = (RES / "SUMMARY.md").read_text()
    flat = re.sub(r"\s+", " ", summ)
    f3 = lambda x: f"{float(x):.3f}"  # noqa: E731
    checks = [
        (f"one GPU burst of {float(kv['struct_gpu_wall_seconds']):.0f} s wall clock ({float(kv['struct_gpu_gpu_seconds_in_inference']):.0f} s inference), "
         f"peak {float(kv['struct_gpu_peak_allocated_GiB']):.2f} GiB allocated"),
        f"{kv['struct_models_total']} unit / protein models",
        (f"OAF {kv['struct_confident_n__OAF']} / {kv['struct_set_n__OAF']}, generic FnIII {kv['struct_confident_n__generic_FnIII']} / "
         f"{kv['struct_set_n__generic_FnIII']}, oncA-like {kv['struct_confident_n__oncA_like']} / {kv['struct_set_n__oncA_like']}, M. corti "
         f"candidates {kv['struct_confident_n__Mcorti_candidates']} / {kv['struct_set_n__Mcorti_candidates']}, context "
         f"{kv['struct_confident_n__context']} / {kv['struct_set_n__context']}"),
        f"median TM {kv['struct_predictor_median_TM']} over {kv['struct_predictor_n_pairs_used']} pairs",
        f"({kv['struct_predictor_n_pairs_compared']} compared)",
        f"range {kv['struct_predictor_TM_range_used']}",
        (f"AUC {f3(kv['struct_calibration_AUC'])} (95 % bootstrap {f3(kv['struct_calibration_AUC_CI95_low'])}-{f3(kv['struct_calibration_AUC_CI95_high'])}; "
         f"{kv['struct_calibration_n_positives_heldout_OAF']} held-out OAF vs {kv['struct_calibration_n_negatives_heldout_generic']} held-out generic units)"),
        f"AUC_LOTO {f3(kv['struct_calibration_AUC_LOTO'])} ({kv['struct_calibration_n_positives_LOTO']} named-type units)",
        f"t_hi = {kv['struct_calibration_t_hi']}", f"t_lo = {kv['struct_calibration_t_lo']}",
        f"Delta {kv['struct_candidates_Delta_range']}",
        kv["struct_candidates_outcomes"].replace(" without a confident model", " unit without a confident model").replace(", 1 unit", "; 1 unit"),
        f"above {kv['struct_candidates_above_heldout_generic'].replace(' of ', ' of the ')} held-out",
        f"{kv['struct_oncA_generic_like'].split(' confident')[0]} confident units are generic-like",
        f"AUC of Delta, oncA-like vs held-out generic, {kv['struct_oncA_AUC_vs_heldout_generic']}",
        "M. corti group: undecided by structure", "oncA-like group: not closer to OAF than to generic FnIII",
        "undecided by sequence and by predicted structure",
        f"sha256 `{kv['struct_decision_rule_sha256'][:8]}...{kv['struct_decision_rule_sha256'][-4:]}`",
        f"{kv['struct_models_confident_total']} of {kv['struct_models_total']} models are confident",
        f"TM {float(kv['struct_calibration_secondary_SL_separation_TM']):.3f}",
    ]
    for c in checks:
        if c not in flat:
            ERR.append(f"SUMMARY.md does not state: {c!r}")
    lo95 = kv["struct_oncA_generic_like"]
    w = re.search(r"\(([\d.]+)-([\d.]+) %", lo95)
    if f"38 generic-like ({w.group(1)}-{w.group(2)} %)" not in flat:
        ERR.append(f"SUMMARY.md oncA-like Wilson interval differs from {lo95}")
    retired = [r"single-copy TSOL1[68]", r"tandem array of five", r"copies, not alleles", r"in every isolate",
               r"Taeniidae-(restricted|specific)", r"taeniid-specific", r"only expansion", r"zero false positives",
               r"pre-specified", r"\b0\.051\b", r"\bp ?[<=] ?0\.\d", r"candidate tier", r"TSO45-4B", r"egg_detected"]
    for pat in retired:
        for mm in re.finditer(pat, summ, flags=re.I):
            ERR.append(f"retired wording /{pat}/ in results/structure/SUMMARY.md: {summ[max(0, mm.start() - 40): mm.end() + 40]!r}")
    if ERR:
        print("08_r2_key_numbers: FAILED\n  " + "\n  ".join(ERR), file=sys.stderr)
        sys.exit(1)
    pd.DataFrame(ROWS)[["name", "value", "definition", "source_file"]].to_csv(OUT, sep="\t", index=False, lineterminator="\n")
    print(f"08_r2_key_numbers: {len(ROWS)} keys -> {OUT.relative_to(R)}; {len(checks) + 1} SUMMARY.md statements equal the keys")


if __name__ == "__main__":
    main()
