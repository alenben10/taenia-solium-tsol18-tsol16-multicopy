"""Generate results/loci_next/SCHEMA.md from the REAL files (column lists, types, values) + schema_meanings.py.
Fails if a column present in a file has no documented meaning (nothing missing, nothing invented).
    python -B workflow/04_loci_next/schema/make_schema.py results/loci_next/SCHEMA.md
(moved from data/loci_next/join_loci_patch/ on 2026-12-12; REPO = parents[2] in both places)"""
import glob
import json
import sys
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import schema_meanings as SM  # noqa: E402

R = REPO / "results/loci_next"
DS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
missing = []
ROLE = {"K": "key", "R": "**rule**", "E": "evid", "S": "*sens*", "L": "**LEGACY**", "T": "TE", "P": "prov"}


def kind(s):
    nn = s.dropna()
    if not len(nn):
        return "str (empty)"
    u = set(nn.astype(str).str.lower())
    if u <= {"true", "false"}:
        return "bool"
    x = pd.to_numeric(nn, errors="coerce")
    if x.notna().all():
        return "int" if (x % 1 == 0).all() else "float"
    return "str"


def values(s, k):
    nn = s.dropna()
    if not len(nn):
        return "(empty)"
    if k in ("int", "float"):
        x = pd.to_numeric(nn)
        u = sorted(set(x))
        f = (lambda v: f"{int(v):d}") if k == "int" else (lambda v: f"{v:g}")
        if len(u) <= 4:
            return ", ".join(f(v) for v in u)
        return f"{f(x.min())} .. {f(x.max())}"
    if k == "bool":
        return "True/False"
    u = sorted(set(nn.astype(str)))
    if len(u) <= 7 and max(map(len, u)) <= 40:
        return " \\| ".join(f"`{v}`" for v in u)
    return f"text ({len(u)} distinct)"


def table(paths, dicts, extra=()):
    frames = [pd.read_csv(p, sep="\t", low_memory=False, keep_default_na=False, na_values=[""]) for p in paths]
    cols = list(dict.fromkeys(c for f in frames for c in f.columns))
    out = ["| column | type | values in the files | role | meaning |", "|---|---|---|---|---|"]
    for c in cols:
        s = pd.concat([f[c] for f in frames if c in f.columns], ignore_index=True)
        k = kind(s)
        m = next((d[c] for d in dicts if c in d), None)
        if m is None:
            missing.append((paths[0], c))
            m = ("?", "UNDOCUMENTED")
        nempty = int(s.isna().sum())
        v = values(s, k) + (f"; {nempty} empty" if nempty else "")
        out.append(f"| `{c}` | {k} | {v} | {ROLE.get(m[0], m[0])} | {m[1]} |")
    for c, k, v, role, mean in extra:
        out.append(f"| `{c}` | {k} | {v} | {ROLE[role]} | {mean} |")
    return "\n".join(out), len(cols)


def rel(ps):
    return ", ".join(f"`{Path(p).relative_to(REPO)}`" for p in ps)


def per_ds(suffix):
    return [str(R / d / f"{d}.{suffix}") for d in DS if (R / d / f"{d}.{suffix}").exists()]


secs = []
lf = per_ds("loci_final.tsv")
t, n = table(lf, [SM.LOCUS], extra=[("annotation_status_validate", "str", "`novel`", "E",
                                     "NOT in the current files: added only for assemblies without gene models "
                                     "(tsol_hua, tsol_pun; locus_family.build_final(annotated=False)) -- "
                                     + SM.LOCUS["annotation_status_validate"][1])])
secs.append(("loci_final", f"### 3.1 `<ds>/<ds>.loci_final.tsv` -- THE per-locus table\n\nOne row = one locus of one "
             f"assembly under the fixed rule. Key: `locus_id` (unique within the file; join across files/rules by "
             f"`contig,start,end,strand`). {n} columns, profiled from {rel(lf)} (identical headers).\n\n{t}\n"))
for suf, title, desc in [
        ("domain_confirmed_loci.tsv", "3.2 `<ds>/<ds>.domain_confirmed_loci.tsv`",
         "Rows of loci_final with `domain_confirmed` True (all of them, hc or not); a column subset of loci_final, "
         "same meanings. Key `locus_id`."),
        ("novel_loci.tsv", "3.3 `<ds>/<ds>.novel_loci.tsv`",
         "Domain-confirmed loci with `annotation_status == novel` (annotated assemblies only; header-only/empty for "
         "unannotated ones), sorted domain_confirmed_set first, then bits; column subset of loci_final. Key `locus_id`.")]:
    ps = per_ds(suf)
    t, n = table(ps, [SM.LOCUS])
    secs.append((suf, f"### {title}\n\n{desc} Files: {rel(ps)}.\n\n{t}\n"))
for suf, title, desc in [
        ("class_counts.tsv", "3.4 `<ds>/<ds>.class_counts.tsv`",
         "One row = one metric (`metric` unique): locus classes of the assembly (loci, clean, flags, annotation "
         "classes, hc v0/v1/v2, domain_confirmed, domain_confirmed_set, basis and unit-class counts, TE filter, "
         "old-vote agreement, hc-excuse sensitivity). `loci_basis_*`/`loci_fn3_unit_class_*` rows appear only for "
         "values present (WBPS 38 rows, Mexico 39)."),
        ("family_counts.tsv", "3.5 `<ds>/<ds>.family_counts.tsv`",
         "One row = one `family_locus` value (+ `family_unconfirmed`). Key `dataset,family_locus`. INTERNAL QC: per-family "
         "locus counts are not reported in the paper and must not be copied into any summary."),
        ("sensitivity_rules.tsv", "3.6 `<ds>/<ds>.sensitivity_rules.tsv`",
         "One row = one rule (key `dataset,rule`); the row with `is_fixed_rule` True is the fixed rule, all others are "
         "SENSITIVITY rows (production E-value anchors + v0 is the round-1 production rule). No `E-value + v1` row "
         "(E-value loci have no support clusters)."),
        ("saturation.tsv", "3.7 `<ds>/<ds>.saturation.tsv`",
         "Long format, one row = one metric of one search run (key `search,metric`), copied from "
         "`data/search/<ds>_{c50,self}/*.saturation.tsv`; `value` is text (numbers and rule strings)."),
        ("positive_controls.tsv", "3.8 `<ds>/<ds>.positive_controls.tsv`",
         "One row = one control x method x reference (key `control,method,reference`). Multi-locus cells are "
         "comma lists in the order of `loci`.")]:
    ps = per_ds(suf)
    t, n = table(ps, [{"sensitivity_rules.tsv": SM.SENS, "positive_controls.tsv": SM.PC}.get(suf, {}), SM.SMALL])
    secs.append((suf, f"### {title}\n\n{desc} Files: {rel(ps)}.\n\n{t}\n"))
t, n = table([str(R / "assembly_summary.tsv")], [SM.SUMMARY, SM.SMALL])
secs.append(("as", f"### 3.9 `assembly_summary.tsv`\n\nOne row per assembly (key `dataset`; a re-run replaces its row). "
             f"Not-applicable cells for unannotated assemblies hold `not_applicable_no_annotation`.\n\n{t}\n"))
t, n = table([str(R / "r2_key_numbers.tsv")], [SM.SMALL])
secs.append(("kn", "### 3.10 `r2_key_numbers.tsv`\n\nOne row per key (`name` unique; upserted by `key_numbers.py`; "
             "other writers' rows kept). Names: `<short>_<metric>` per assembly (e.g. `wbps_domain_confirmed_set`, "
             "`mex_hc_bits_v0`); WBPS benchmark keys `family_precision_*`, `family_recall_*`, `curated_oaf_*`. Keys "
             "`<short>_domain_confirmed_set_<family>` are per-family counts: internal only (paper policy). Keys with "
             "`bits_v0|bits_v2|evalue_v0|evalue_v2` and `loci_evalue_anchors` are SENSITIVITY values.\n\n" + t + "\n"))
bt = []
for p in sorted(glob.glob(str(R / "benchmark/*.tsv"))):
    t, n = table([p], [SM.BENCH, SM.LOCUS, SM.SMALL])
    bt.append(f"**`benchmark/{Path(p).name}`**\n\n{t}\n")
secs.append(("bench", "### 3.11 `benchmark/*.tsv` (WBPS only; report tables of `validation/benchmark_*.py`)\n\n"
             "Pivot tables: columns named after a group (e.g. `OAF(taeniid_onco_antigen)`) hold counts. "
             "`bench_curated_family_unconfirmed_reasons_tsol_wbps.tsv` is header-only (no unconfirmed curated loci).\n\n"
             + "\n".join(bt)))

# ---- crossasm/ and saturation/ (written by a parallel agent): profiled when present
def xlookup(c):
    for pre in ("state__", "reason__", "subtype__", "reciprocal__", "locus_id__", "wga__"):
        if c.startswith(pre):
            m = SM.XMAT[pre]
            return (m[0], m[1].replace("assembly B", f"assembly `{c[len(pre):]}`"))
    return None


xs = []
for pat, title, desc, dicts in [
        ("crossasm/*.locus_presence_matrix.tsv", "`crossasm/<A>.locus_presence_matrix.tsv`",
         "One row per fixed-rule locus of A (key `locus_id`; ids and coordinates = A's loci_final).", [SM.XMAT, SM.LOCUS]),
        ("crossasm/*__vs__*.summary.tsv", "`crossasm/<A>__vs__<B>.summary.tsv`",
         "One row = region x subset x state x reason (key `region,subset,state,reason`).", [SM.XSUM]),
        ("crossasm/*__vs__*.wga_concordance.tsv", "`crossasm/<A>__vs__<B>.wga_concordance.tsv` (not in the brief)",
         "One row = subset x state x WGA state.", [SM.XSUM]),
        ("crossasm/calibration_same_isolate.tsv", "`crossasm/calibration_same_isolate.tsv`",
         "One row = direction x subset (WBPS and Mexico = one isolate: every `absent` is a method/assembly error).", [SM.XSUM]),
        ("saturation/saturation_per_stratum_*.tsv", "`saturation/saturation_per_stratum_<ds>.tsv` (not in the brief)",
         "One row = stratum (key `dataset,stratum`); input of the stratified bound.", [SM.SAT, SM.SMALL]),
        ("saturation/saturation_stratified_bound.tsv", "`saturation/saturation_stratified_bound.tsv`",
         "Per-stratum rows + TOTAL_<class> (row_type total_stratified) and POOLED_NAIVE_<class> rows.", [SM.SAT, SM.SMALL])]:
    ps = sorted(glob.glob(str(R / pat)))
    if not ps:
        xs.append(f"**{title}** -- NOT PRESENT when this file was generated: **to be verified** (contract: section 5/6 below).\n")
        continue
    frames = [pd.read_csv(p, sep="\t", nrows=0) for p in ps]
    extra = {c: xlookup(c) for f in frames for c in f.columns if xlookup(c)}
    t, n = table(ps, [extra] + dicts)
    xs.append(f"**{title}** -- verified against {rel(ps)}. {desc}\n\n{t}\n")
secs.append(("x", "### 3.12 `crossasm/` and `saturation/` (parallel agent; generated from the files present)\n\n"
             + "\n".join(xs)))

# ---- round-2 phase-B files (negative control, paper table, migration preflight, search-parameter check)
def plookup(c):
    for pre, key in (("per_genome_", "per_genome_<ds>"), ("ub95_one_sided_per_genome_", "ub95_one_sided_per_genome_<ds>"),
                     ("observed_no_gene_model_", "observed_no_gene_model_<ds>"), ("in_class_", "in_class_<class>")):
        if c.startswith(pre) and c not in SM.NEGCTRL:
            m = SM.NEGCTRL[key]
            return (m[0], m[1].replace("<suffix>", f"`{c[len(pre):]}`"))
    return None


ps_ = []
for pat, title, desc, dicts in [
        ("negctrl/negctrl_summary.tsv", "`negctrl/negctrl_summary.tsv`",
         "One row = control x class (key `control,class`); section 7.", [SM.NEGCTRL]),
        ("negctrl/negctrl_loci.tsv", "`negctrl/negctrl_loci.tsv`",
         "One row = one false locus of a control (key `control,locus_id`); evidence columns as loci_final.",
         [SM.NEGCTRL, SM.LOCUS]),
        ("negctrl/negctrl_search_counts.tsv", "`negctrl/negctrl_search_counts.tsv`",
         "One row = sequence x metric (controls and the same contigs forward).", [SM.NEGCTRL, SM.SMALL]),
        ("negctrl/negctrl_params_identity.tsv", "`negctrl/negctrl_params_identity.tsv`",
         "One row = compared field (run.params / versions.txt) of a control run vs production.", [SM.PCHK]),
        ("negctrl/negctrl_rule_identity.tsv", "`negctrl/negctrl_rule_identity.tsv`",
         "One row = rule-defining file of the control view vs fixed_rule.json.", [SM.NEGCTRL, SM.SMALL]),
        ("search_params_check.tsv", "`search_params_check.tsv`",
         "One row = compared field of the four assemblies' searches (gate of run_post_driver.sh).", [SM.PCHK]),
        ("table_S_locus_layer.tsv", "`table_S_locus_layer.tsv` (paper table)",
         "One row per assembly (key `assembly`); make_table_s_locus_layer.py.", [SM.TABLE_S]),
        ("migration_preflight.tsv", "`migration_preflight.tsv`",
         "One row = a test whose outcome differs between the preflight runs, or a `__summary__:` row.", [SM.MIGR])]:
    ps = sorted(glob.glob(str(R / pat)))
    if not ps:
        ps_.append(f"**{title}** -- NOT PRESENT when this file was generated (written by run_post_driver.sh).\n")
        continue
    frames = [pd.read_csv(p, sep="\t", nrows=0) for p in ps]
    extra = {c: plookup(c) for f in frames for c in f.columns if plookup(c)}
    t, n = table(ps, [extra] + dicts)
    ps_.append(f"**{title}** -- verified against {rel(ps)}. {desc}\n\n{t}\n")
secs.append(("pb", "### 3.13 Round-2 phase-B files (`workflow/03_search_next/run_post_driver.sh`)\n\n" + "\n".join(ps_)))

if missing:
    sys.exit("undocumented columns: " + "; ".join(f"{Path(p).name}:{c}" for p, c in missing))

fr = json.loads((REPO / "workflow/04_loci_next/fixed_rule.json").read_text())
rj = json.loads((REPO / "data/loci_next/tsol_wbps/RULE.json").read_text())
head = (HERE / "schema_head.md").read_text().replace("{RULE_ID}", fr["locus_rule_id"]).replace(
    "{FR_KEYS}", ", ".join(f"`{k}`" for k in fr)).replace("{RJ_KEYS}", ", ".join(f"`{k}`" for k in rj if k not in fr))
tail = (HERE / "schema_tail.md").read_text()
Path(sys.argv[1]).write_text(head + "\n".join(s for _, s in secs) + "\n" + tail)
print("written", sys.argv[1])
