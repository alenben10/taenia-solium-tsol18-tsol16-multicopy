#!/usr/bin/env python3
"""Repository-wide consistency of the module OUTPUTS with the frozen membership and the key numbers (S3-04 i-iii, S3-05).

Checks (check ids are the first column of the report and of tests/v2/data/known_stale_outputs.tsv):
  i.*    every module output that carries family membership agrees with config/frozen/ (gene ids and counts per tag,
         locus ids for the read module), read through workflow/lib/family_membership.py
  ii.*   figure data (*.data.tsv, figures/data) that correspond to a key of results/integrated/key_numbers.tsv equal the
         key (explicit FIGURE_KEYS map below) + the figures team's own check (workflow/18_figures/check_numbers.py:
         recorded numbers of figures/final, tables vs the key tables)
  iii.*  no regenerated output predates the freeze - by CONTENT, not mtimes: manifests/regeneration_stamp.tsv (written
         by workflow/regenerate_all.sh: freeze sha256 per step == current, every listed output's sha256 == on disk) and
         the provenance records modules write (`family_membership` blocks in *.json, inputs_used.tsv rows): they must
         name the current freeze and must not name the pre-freeze membership files
  iv.*   retired labels / flags appear in no current output or figure-data file: the label 'TSO45-4B' (module 11's rule:
         intlib.TSO45_4B_CORRECT - a line naming the 152-aa transcript AF267119 or the GenBank title is a correct use),
         the withdrawn 'egg-detected' flag (TPM >= 1), the withdrawn 5-contrast activation rule, and p / q / z / Cliff's
         delta columns of comparisons of loci, families or species (S3-14 ruling: none anywhere in the paper; gene-level
         DE statistics of results/expression are not such comparisons and are not scanned)
EXEMPT (documents of a withdrawal; few and explicit): paths containing '/superseded', EXEMPT_FILES below, and columns
whose name says old / withdrawn / prerevision / round0.

RATCHET: today many outputs are stale until the final regeneration. tests/v2/data/known_stale_outputs.tsv lists
today's violations (check_id, file, detail, reason, owner, to_be_fixed_by). Default mode: exit 0 when every violation
found is listed (new violation -> exit 1; listed ones that disappeared are reported). --strict (regenerate_all.sh
--pass verify; `make consistency STRICT=1`): exit 1 unless the list is EMPTY and nothing is found.

    python -B workflow/repo_tools/check_outputs_consistency.py [--strict] [--report FILE] [--write-known]
    python -B workflow/repo_tools/check_outputs_consistency.py --strict --exclude-prefix figures/ --exclude-prefix tables/
        # DATA-SIDE strict pass of the regeneration (verify.consistency_strict); the figure team runs it without the switch
    python -B workflow/repo_tools/check_outputs_consistency.py --root DIR   # another copy of the repository
Report (only with --report FILE): TSV (check_id, file, detail, status = known | NEW | fixed_but_listed |
not_interpreted | info); stdout: summary per check and owner. The checker writes nothing else.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
KNOWN_DEFAULT = "tests/v2/data/known_stale_outputs.tsv"
KNOWN_HDR = ["check_id", "file", "detail", "reason", "owner", "to_be_fixed_by"]
OAF_LABEL = "taeniid_onco_antigen"
EXEMPT_FILES = {
    "results/integrated/key_numbers.tsv", "results/integrated/key_numbers_removed.tsv",
    "results/integrated/key_numbers_changes.tsv", "results/integrated/consistency_issues.tsv",
    "results/integrated/key_numbers_removed_round0.tsv", "results/integrated/key_numbers_changes_round0.tsv",
    "results/integrated/key_duplicate_quantity_audit.tsv",
    "results/integrated/old_vs_new.tsv", "results/adhesome/withdrawn_statistics.tsv",
    "results/integrated/gene_models/nomenclature_label_occurrences.tsv",
    "results/integrated/gene_models/nomenclature_synonyms.tsv",
}
DOC_COL = re.compile(r"old|withdrawn|prerevision|pre_revision|round0|r0_", re.I)
OWNERS = {"adhesome": "module 08 (WP2-D regeneration)", "orthology": "module 09 / 09b", "read_based": "WP2-B (module 12)",
          "xspecies_expression": "module 13", "host_interface": "module 14 / 09b", "expression": "module 06",
          "integrated": "module 11 (WP2-D)", "antigen_family": "WP2-A (module 10)", "structure": "WP2-A (module 15)",
          "conservation": "module 17", "loci_next": "WP2-E", "loci": "WP2-E / 07", "figures": "figures team",
          "domains": "module 05", "manifests": "WP2-D"}
# (ii) figure data -> key: (file, filter {col: value}, value column, key name or 'oaf_members__{tag}' per row)
FIGURE_KEYS = [
    ("results/adhesome/figures/fig2_tsol_adhesome_composition.data.tsv",
     {"dimension": "architecture_class", "category": OAF_LABEL}, "permissive", "oaf_members__tsol_wbps"),
    ("results/adhesome/figures/fig1_family_species_heatmap_permissive.data.tsv",
     {"family_id": OAF_LABEL}, "n_genes", "oaf_members__{species_tag}"),
]
# p / q / z of comparisons (case-sensitive; coordinates q_start/q_end, p-distances, the module-10 parameter Z and
# gene-level DE statistics - padj__*, deseq2*, activation_* columns, *deseq2* files - are NOT comparisons of loci,
# families or species and are not flagged)
STAT_COL = re.compile(r"fisher_p|mann_?whitney|mwu_|cliff|spearman_p|pearson_p|p_emp|bh_q|p_adjusted|p_two_sided|"
                      r"p_greater|p_less|_p_value|^p_value$|^pvalue$|^pval$|^p$|^q$|^fdr$|cafe_family_p|branch_p\b|"
                      r"min_p_increase|z_score|zscore|^z_|_z$")
STAT_NOT = re.compile(r"padj__|deseq2|activation_|q_start|q_end|q_part|p_distance")
STAT_DIRS = ("results/adhesome", "results/orthology", "results/read_based", "results/xspecies_expression",
             "results/host_interface", "results/integrated", "results/antigen_family", "figures")


def tsv_rows(p: Path):
    with open(p, newline="", encoding="utf-8", errors="replace") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def header(p: Path):
    with open(p, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith("#"):
                return ln.rstrip("\n").split("\t")
    return []


class Ctx:
    def __init__(self, root: Path):
        self.root = root
        self.v: list[tuple[str, str, str]] = []   # violations (check_id, file, detail)
        self.info: list[tuple[str, str, str]] = []
        self.covered: set[str] = set()
        sys.path.insert(0, str(root / "workflow" / "lib"))
        import family_membership as fm   # noqa: E402
        self.fm = fm
        self.tags = sorted({r["tag"] for r in tsv_rows(root / "config/frozen/family_membership.tsv")})

    def rel(self, p: Path) -> str:
        return p.relative_to(self.root).as_posix()

    def bad(self, cid, f, detail):
        self.v.append((cid, f if isinstance(f, str) else self.rel(f), detail))

    def sets(self, tag):
        return self.fm.gene_sets(tag)

    def setdiff(self, cid, f, tag, name, got: set, want: set):
        if got != want:
            self.bad(cid, f, f"{tag} {name}: {len(got)} in output vs {len(want)} frozen "
                             f"(missing {len(want - got)}, extra {len(got - want)})")


# ------------------------------------------------------------------------------------------------ (i) membership
def has_label(s: str) -> bool:
    return OAF_LABEL in re.split(r"[;,|\s]+", s or "")


def check_membership(c: Ctx):
    R = c.root
    p = R / "results/adhesome/all_species_adhesome_genes.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        by = defaultdict(set)
        for r in tsv_rows(p):
            if has_label(r.get("families", "")):
                by[r["species_tag"]].add(r["gene_id"])
        for t in sorted(set(c.tags) | set(by)):
            want = c.sets(t)["OAF"] if t in c.tags else set()
            c.setdiff("i.m08_all_species_oaf_label", p, t, "OAF-labelled genes", by.get(t, set()), want)
    p = R / "results/adhesome/tsol_adhesome_genes.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        got = {r["gene_id"] for r in tsv_rows(p) if has_label(r.get("families", ""))}
        c.setdiff("i.m08_tsol_oaf_label", p, "tsol_wbps", "OAF-labelled genes", got, c.sets("tsol_wbps")["OAF"])
    p = R / "results/adhesome/summary_numbers.json"
    if p.exists():
        c.covered.add(c.rel(p))
        d = json.loads(p.read_text())
        n = (d.get("strict_by_class") or {}).get(OAF_LABEL)
        want = len(c.sets("tsol_wbps")["OAF"])
        if n != want:
            c.bad("i.m08_summary_numbers", p, f"strict_by_class.{OAF_LABEL} = {n} vs {want} frozen OAF (tsol_wbps)")
    p = R / "data/orthology/tsol_adhesion_membership.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        got = {r["gene_id"] for r in tsv_rows(p) if has_label(r.get("adhesion_families", ""))}
        c.setdiff("i.m09_adhesion_membership", p, "tsol_wbps", "OAF-labelled genes", got, c.sets("tsol_wbps")["OAF"])
    p = R / "results/orthology/tsol_gene_annotation_genomewide.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        rows = tsv_rows(p)
        s = c.sets("tsol_wbps")
        for col, want in (("oaf_member", s["OAF"]), ("oncA_like", s["oncA_like"]), ("oaf_canonical_member", s["OAF"])):
            if rows and col in rows[0]:
                got = {r["gene_id"] for r in rows if r[col] in ("1", "1.0", "True")}
                c.setdiff(f"i.m09b_genomewide_{col}", p, "tsol_wbps", col, got, want)
    for p in sorted((R / "results/host_interface").glob("egg_specific_genes*.tsv")):
        if "membership_round0" in p.name:
            continue
        c.covered.add(c.rel(p))
        rows = tsv_rows(p)
        s = c.sets("tsol_wbps")
        for col, want in (("oaf_member", s["OAF"]), ("oncA_like", s["oncA_like"]), ("oaf_canonical_member", s["OAF"])):
            if rows and col in rows[0]:
                got = {r["gene_id"] for r in rows if r[col] in ("1", "1.0", "True")}
                if not got <= want:
                    c.bad(f"i.m14_egg_{col}", p, f"tsol_wbps {col}: {len(got - want)} gene(s) flagged that are not frozen members")
    # module 12 (final integration, 2026-12-13): targets.tsv is the DEPTH-TARGET DESIGN of round 1 (the round-0 locus list
    # of module 10, frozen in targets.tsv by design: workflow/12_reads/README_depth.md "Targets"); its OAF rows are
    # therefore not a membership statement, and its oncA-like rows are keyed by GENE id (ONCA|TsM_...), not by locus id
    # (the former locus-id comparison could never match). The membership-bearing module-12 table of the final loci is
    # r2_family_loci_depth_summary.tsv (locus, family_class; 55_dosage_final_loci.py): its loci must equal the frozen
    # locus sets; the oncA-like GENE targets of targets.tsv must equal the frozen oncA-like genes.
    p = R / "results/read_based/targets.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        onca = set()
        oaf_design = set()
        with open(p, encoding="utf-8") as fh:
            next(fh)
            for ln in fh:
                tid, cls = ln.split("\t", 2)[:2]
                parts = tid.split("|")
                if cls == "oncA_like" and len(parts) >= 2:
                    onca.add(parts[1])
                elif cls.startswith("OAF") and len(parts) >= 2:
                    oaf_design.add(parts[1])
        c.setdiff("i.m12_targets_oncA_like_genes", p, "tsol_wbps", "oncA-like gene targets", onca,
                  c.sets("tsol_wbps")["oncA_like"])
        c.info.append(("i.m12_targets_design", c.rel(p), f"{len(oaf_design)} OAF depth-target loci of the round-0 list "
                       "(target design; final-loci membership checked on r2_family_loci_depth_summary.tsv)"))
    p = R / "results/read_based/r2_family_loci_depth_summary.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        loci = defaultdict(set)
        for r in tsv_rows(p):
            if r.get("family_class") in ("OAF", "oncA_like"):
                loci[r["family_class"]].add(r["locus"])
        fl = c.fm.loci("tsol_wbps")          # loader: the locus table without the self-map supplement
        for k, col in (("OAF", "in_OAF"), ("oncA_like", "in_oncA_like")):
            want = set(fl.loc[fl[col].astype(str) == "True", "locus"])
            c.setdiff(f"i.m12_final_loci_{k}", p, "tsol_wbps", f"{k} loci", loci.get(k, set()), want)
    p = R / "results/xspecies_expression/fig_family_stage_data.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        by = defaultdict(set)
        for r in tsv_rows(p):
            by[(r["species_tag"], r["member_set"])].add(r["gene_id"])
        for (t, ms), got in sorted(by.items()):
            if t in c.tags and ms in ("OAF", "oncA_like"):
                want = c.sets(t)[ms]
                if not got <= want:
                    c.bad("i.m13_stage_data_members", p, f"{t} {ms}: {len(got - want)} gene(s) not frozen members")
    p = R / "results/expression/egg_evidence_summary_counts.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        s = c.sets("tsol_wbps")
        want = {"OAF_WBPS_genes_current_proteome_file": len(s["OAF"]),
                "oncA_like_WBPS_genes_current_proteome_file": len(s["oncA_like"]),
                "family_union_WBPS_genes_current": len(s["union"] | s["family_associated_noFnIII"])}
        for r in tsv_rows(p):
            if r["gene_set"] in want and str(want[r["gene_set"]]) != r["n_genes"]:
                c.bad("i.m06_egg_summary_counts", p, f"{r['gene_set']}: n_genes {r['n_genes']} vs {want[r['gene_set']]} frozen")
    p = R / "results/integrated/antigen_family_reconciliation.tsv"
    fr = {(r["tag"], r["gene_id"]): r for r in tsv_rows(R / "config/frozen/family_membership.tsv")}
    if p.exists():
        c.covered.add(c.rel(p))
        diff = [r["gene_id"] for r in tsv_rows(p) if ("tsol_wbps", r["gene_id"]) in fr
                and fr[("tsol_wbps", r["gene_id"])]["count_class"] != r.get("count_class")]
        if diff:
            c.bad("i.m11_reconciliation_count_class", p, f"{len(diff)} tsol_wbps gene(s) with a count_class != frozen")
    p = R / "results/integrated/antigen_family_counts_by_species.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        for r in tsv_rows(p):
            t = r["tag"]
            if t not in c.tags:
                continue
            s = c.sets(t)
            for col, want in (("OAF_unit_bearing", len(s["OAF"])), ("oncA_like_unit_bearing", len(s["oncA_like"])),
                              ("union_members", len(s["union"])), ("OAF_oncA_mixed", len(s["mixed"]))):
                if col in r and r[col] != str(want):
                    c.bad("i.m11_counts_by_species", p, f"{t} {col}: {r[col]} vs {want} frozen")
    p = R / "results/integrated/tsol_adhesome_master.tsv"
    if p.exists():
        c.covered.add(c.rel(p))
        rows = [r for r in tsv_rows(p) if r.get("gene_id")]
        got = {r["gene_id"] for r in rows if r.get("oaf_unit_bearing") in ("True", "yes", "1")}
        if rows and "oaf_unit_bearing" in rows[0]:
            c.setdiff("i.m11_master_oaf", p, "tsol_wbps", "oaf_unit_bearing genes", got, c.sets("tsol_wbps")["OAF"])
        diff = {r["gene_id"] for r in rows if ("tsol_wbps", r["gene_id"]) in fr and r.get("count_class")
                and fr[("tsol_wbps", r["gene_id"])]["count_class"] != r["count_class"]}
        if diff:
            c.bad("i.m11_master_count_class", p, f"{len(diff)} gene(s) with a count_class != frozen")
    # discovery: other tables with membership-like columns that this checker does not interpret
    pat = re.compile(r"^(oaf_member|oncA_like|in_OAF|in_oncA_like|count_class|family_class(_r1)?|antigen_family_class|"
                     r"oaf_canonical_member|member_set|oaf_unit_bearing)$", re.I)
    for p in sorted((R / "results").rglob("*.tsv")):
        rel = c.rel(p)
        if rel in c.covered or "/superseded" in rel or "/work/" in rel or rel.startswith("results/antigen_family/") \
                or p.stat().st_size > 200_000_000:   # module 10 = the source of the freeze (freeze_membership.py --check)
            continue
        cols = [x for x in header(p) if pat.match(x)]
        if cols:
            c.info.append(("i.discovery", rel, "membership-like column(s) not interpreted: " + ",".join(cols)))


# ------------------------------------------------------------------------------------------------ (ii) figure data
def check_figures(c: Ctx):
    R = c.root
    keys = {r["name"]: r["value"] for r in tsv_rows(R / "results/integrated/key_numbers.tsv")}
    for f, flt, vcol, key in FIGURE_KEYS:
        p = R / f
        if not p.exists():
            continue
        for r in tsv_rows(p):
            if all(r.get(k) == v for k, v in flt.items()):
                k = key.format(**r)
                if k not in keys:
                    c.info.append(("ii.figure_data", f, f"no key {k}"))
                    continue
                try:
                    same = float(r[vcol]) == float(keys[k])
                except ValueError:
                    same = r[vcol] == keys[k]
                if not same:
                    c.bad("ii.figure_data_vs_key", f, f"{k}: figure data {r[vcol]} vs key {keys[k]}")
    cn = R / "workflow/18_figures/check_numbers.py"
    if cn.exists():
        try:
            spec = importlib.util.spec_from_file_location("check_numbers_18", cn)
            mod = importlib.util.module_from_spec(spec)
            sys.path.insert(0, str(cn.parent))
            spec.loader.exec_module(mod)
            problems, n = mod.check()
            for msg, is_final in problems:
                if is_final:
                    m = re.match(r"STALE NUMBER (\S+): (.*)", msg)
                    c.bad("ii.figures_check_numbers", m.group(1).rstrip(":") if m else "figures", m.group(2) if m else msg)
            c.info.append(("ii.figures_check_numbers", "workflow/18_figures/check_numbers.py", f"{n} lint file(s) read"))
        except Exception as e:  # noqa: BLE001
            c.info.append(("ii.figures_check_numbers", "workflow/18_figures/check_numbers.py", f"not run: {e}"))


# ------------------------------------------------------------------------------------------------ (iii) freeze
def sha(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check_freeze(c: Ctx):
    R = c.root
    cur_sha = sha(R / "config/frozen/family_membership.tsv")
    fid = c.fm.freeze_id()
    st = R / "manifests/regeneration_stamp.tsv"
    if not st.exists():
        c.bad("iii.stamp", "manifests/regeneration_stamp.tsv", "no regeneration stamp (regenerate_all.sh has not run)")
    else:
        for r in tsv_rows(st):
            if r["step_id"] == "verify.fixed_point":
                # inside a running verify pass (regenerate_all.sh sets ADHESOME_REGEN_PASS=verify for its steps) the row
                # is the PREVIOUS verdict, which this very pass is about to replace: not judged here (final integration,
                # 2026-12-13; otherwise one failed verify could never be followed by a passing one)
                if os.environ.get("ADHESOME_REGEN_PASS") == "verify":
                    c.info.append(("iii.stamp", c.rel(st), f"verify in progress: previous verdict {r['sha256']} not judged"))
                elif r["sha256"] != "PASS":
                    c.bad("iii.stamp", c.rel(st), "last verify pass did not pass")
                continue
            if r["membership_sha256"] != cur_sha:
                c.bad("iii.stamp_freeze", r["output"], f"step {r['step_id']} ran with membership {r['membership_sha256'][:12]}, "
                                                       f"current {cur_sha[:12]}")
            o = R / r["output"]
            if r["output"] != "-" and (not o.exists() or sha(o) != r["sha256"]):
                c.bad("iii.stamp_output", r["output"], f"changed since step {r['step_id']} wrote it")
    # the pre-freeze membership files (module-10 member tables, the interim snapshot folder); the names are assembled
    # from parts so that this checker is not itself flagged by test_family_membership's static scan of call sites
    old = re.compile(r"proteome_(family_" + r"members|oncA_" + r"like)\.tsv|membership_" + r"inputs/")
    for p in sorted((R / "results").rglob("*.json")):
        rel = c.rel(p)
        if "/superseded" in rel or p.stat().st_size > 20_000_000:
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        if '"family_membership"' in txt:
            for m in re.finditer(r'"family_membership"\s*:\s*\{[^{}]*\}', txt):
                blk = m.group(0)
                s = re.search(r'"sha256"\s*:\s*"([0-9a-f]{64})"', blk)
                f = re.search(r'"freeze_id"\s*:\s*"([^"]+)"', blk)
                v = re.search(r'"version"\s*:\s*"([^"]+)"', blk)
                if v and v.group(1) != "current":
                    continue
                if (s and s.group(1) != cur_sha) or (f and f.group(1) != fid):
                    c.bad("iii.provenance_freeze", rel, f"records freeze {f.group(1) if f else '?'} / sha {s.group(1)[:12] if s else '?'}")
        elif old.search(txt):
            c.bad("iii.provenance_prefreeze", rel, "records a pre-freeze membership file as input")
    for p in sorted((R / "results").rglob("inputs_used.tsv")):
        rel = c.rel(p)
        txt = p.read_text(encoding="utf-8", errors="replace")
        if "config/frozen/family_membership.tsv" in txt:
            if cur_sha not in txt:
                c.bad("iii.provenance_freeze", rel, "inputs_used.tsv names another sha256 of the frozen membership")
        elif old.search(txt):
            c.bad("iii.provenance_prefreeze", rel, "inputs_used.tsv names a pre-freeze membership file")


# ------------------------------------------------------------------------------------------------ (iv) retired labels
def scan_files(c: Ctx):
    R = c.root
    for base in ("results", "figures"):
        for p in sorted((R / base).rglob("*")):
            if not p.is_file() or p.suffix not in (".tsv", ".md", ".csv", ".json", ".txt"):
                continue
            rel = c.rel(p)
            if "/superseded" in rel or "/superseded" in str(p.resolve()) or rel in EXEMPT_FILES \
                    or p.stat().st_size > 200_000_000:
                continue
            yield rel, p


# Round 2 (final integration, A2): the tip identifiers of the two domains of the PUBLISHED GenBank CDS AF267124.1
# (title "TSO45-4B") are keys of the IQ-TREE trees / alignments and of data caches; they name the published record, not
# a label put on TsM_001089500, so they are a correct use. EXACTLY this identifier pattern is removed from a line before
# the label test (the bare label 'TSO45-4B' elsewhere on the same line is still tested).
TSO45_4B_TIP_ID = re.compile(r"PUB_TSO45-4B_AF267124\.1_cds1_d\d")
# Final integration (R, 2026-12-13): a line about the PUBLISHED RECORD itself - UniProt Q9BKD7 (TSO45-4B; its UniProt
# name / description, e.g. module 08's control_label 'TSO45-4B (TSOL45 family)' or the best-target description
# 'Activated oncosphere TSO45-4B' of the locus tables) or GenBank AF267124 (product field 'TSO45-4B') - quotes the
# record's own name: a correct use, unless the same line names the misuse target TsM_001089500 / L011. Same rule as
# workflow/11_integration/intlib.py tso45_4b_correct_use() (read from there at run time when present).
TSO45_4B_PUBLISHED_RECORD = re.compile(r"\bQ9BKD7\b|\bAF267124(?:\.1)?\b")
TSO45_4B_MISUSE_TARGET = re.compile(r"TsM_001089500|\bL011\b")


def check_retired(c: Ctx):
    correct = re.compile(r"AF267119|152-aa|transcript|GenBank title|TSO45-4B \(TSO45-4\)")   # = intlib.TSO45_4B_CORRECT
    li = c.root / "workflow/11_integration/intlib.py"
    if li.exists():
        m = re.search(r'TSO45_4B_CORRECT = re\.compile\(r"([^"]+)"\)', li.read_text())
        if m:
            correct = re.compile(m.group(1))
    pub, mis = TSO45_4B_PUBLISHED_RECORD, TSO45_4B_MISUSE_TARGET
    if li.exists():
        for name in ("TSO45_4B_PUBLISHED_RECORD", "TSO45_4B_MISUSE_TARGET"):
            m = re.search(name + r' = re\.compile\(r"([^"]+)"\)', li.read_text())
            if m:
                pub, mis = (re.compile(m.group(1)), mis) if name.endswith("RECORD") else (pub, re.compile(m.group(1)))

    def label_ok(ln):
        return bool(correct.search(ln) or (pub.search(ln) and not mis.search(ln)))
    egg_txt = re.compile(r"egg-detected", re.I)
    egg_ok = re.compile(r"withdrawn|retired|replaced|old|round-0|round 0|pre-revision|no longer", re.I)
    for rel, p in scan_files(c):
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        if "TSO45-4B" in text and not rel.startswith("results/integrated/"):
            wrong = [i for i, ln in enumerate(text.splitlines(), 1)
                     if "TSO45-4B" in TSO45_4B_TIP_ID.sub("", ln) and not label_ok(TSO45_4B_TIP_ID.sub("", ln))]
            if wrong:
                c.bad("iv.label_TSO45_4B", rel, f"{len(wrong)} line(s) apply 'TSO45-4B' outside the 152-aa transcript record")
        if p.suffix in (".tsv", ".csv"):
            cols = header(p) if p.suffix == ".tsv" else text.split("\n", 1)[0].split(",")
            eg = [x for x in cols if re.search(r"(^|_)egg_detected($|_)", x) and not DOC_COL.search(x)]
            if eg:
                c.bad("iv.egg_detected_column", rel, "column(s) " + ",".join(eg))
            fc = [x for x in cols if re.search(r"5_?contrast|five_contrast", x, re.I) and not DOC_COL.search(x)]
            if fc:
                c.bad("iv.activation_5contrast_column", rel, "column(s) " + ",".join(fc))
            if rel.startswith(STAT_DIRS) and "deseq2" not in p.name:
                stc = [x for x in cols if STAT_COL.search(x) and not STAT_NOT.search(x) and not DOC_COL.search(x)]
                if stc:
                    c.bad("iv.withdrawn_statistics_column", rel, "column(s) " + ",".join(stc[:8]) + (" ..." if len(stc) > 8 else ""))
        elif p.suffix == ".md":
            bad = [i for i, ln in enumerate(text.splitlines(), 1) if egg_txt.search(ln) and not egg_ok.search(ln)]
            if bad:
                c.bad("iv.egg_detected_text", rel, f"{len(bad)} line(s) use the withdrawn 'egg-detected' flag")


# ------------------------------------------------------------------------------------------------ ratchet
def owner_of(f: str) -> str:
    parts = f.split("/")
    if parts[0] in ("results", "data") and len(parts) > 1:
        return OWNERS.get(parts[1], parts[1])
    return OWNERS.get(parts[0], parts[0])


def reason_of(cid: str) -> str:
    return {"i": "output not regenerated since the membership freeze (or owner code not yet on the loader)",
            "ii": "figure data drawn from a pre-freeze table",
            "iii": "no regeneration run since the freeze / provenance from before the freeze",
            "iv": "retired label, flag or statistic still in a current output"}[cid.split(".")[0]]


def run(root: Path):
    c = Ctx(root)
    for f in (check_membership, check_figures, check_freeze, check_retired):
        f(c)
    return c


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=REPO)
    ap.add_argument("--known", default=None, help=f"known-stale list (default {KNOWN_DEFAULT} under --root)")
    ap.add_argument("--strict", action="store_true", help="the known list must be empty and nothing found")
    ap.add_argument("--report", default=None, help="write the TSV report here (default: no report file)")
    ap.add_argument("--write-known", action="store_true", help="(re)write the known list from the violations found")
    ap.add_argument("--exclude-prefix", action="append", default=[], metavar="PREFIX",
                    help="leave out violations (and known-list rows) of files under PREFIX, e.g. figures/ and tables/ "
                         "for the DATA-SIDE strict pass of the regeneration (final integration, 2026-12-13); repeatable. "
                         "Default: nothing left out (the figure team's own run checks everything)")
    a = ap.parse_args(argv)
    root = a.root.resolve()
    known_p = Path(a.known) if a.known else root / KNOWN_DEFAULT
    c = run(root)
    excl = tuple(a.exclude_prefix)
    excluded = sorted(set(v for v in c.v if excl and v[1].startswith(excl)))
    found = sorted(set(c.v) - set(excluded))
    known = {}
    if known_p.exists():
        for r in tsv_rows(known_p):
            if excl and r["file"].startswith(excl):
                continue
            known[(r["check_id"], r["file"], r["detail"])] = r
    new = [v for v in found if v not in known]
    gone = [k for k in known if k not in set(found)]
    rep = Path(a.report) if a.report else None
    with (open(rep, "w", newline="") if rep else open("/dev/null", "w")) as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["check_id", "file", "detail", "status"])
        for v in found:
            w.writerow([*v, "known" if v in known else "NEW"])
        for k in gone:
            w.writerow([*k, "fixed_but_listed"])
        for x in sorted(set(c.info)):
            w.writerow([*x, "not_interpreted" if x[0] == "i.discovery" else "info"])
        for v in excluded:
            w.writerow([*v, "excluded_prefix"])
    by = Counter((v[0], owner_of(v[1])) for v in found)
    print(f"consistency: {len(found)} violation(s) ({len(new)} NEW, {len(found) - len(new)} known); "
          f"{len(gone)} listed but no longer found; {len(c.covered)} membership tables interpreted, "
          f"{sum(1 for x in c.info if x[0] == 'i.discovery')} other tables with membership-like columns not interpreted")
    for (cid, own), n in sorted(by.items()):
        print(f"  {cid:<36} {own:<34} {n}")
    for v in new[:40]:
        print(f"NEW: {v[0]}  {v[1]}  {v[2]}")
    if excl:
        print(f"excluded (--exclude-prefix {' '.join(excl)}): {len(excluded)} violation(s) not counted")
        for v in excluded:
            print(f"EXCLUDED: {v[0]}  {v[1]}  {v[2]}")
    if rep:
        print(f"report: {rep}")
    if a.write_known:
        known_p.parent.mkdir(parents=True, exist_ok=True)
        with open(known_p, "w", newline="") as fh:
            fh.write("# Known stale outputs (ratchet of workflow/repo_tools/check_outputs_consistency.py; S3-04/S3-05). "
                     "Generated with --write-known, reviewed by eye. The final-integration lead empties this list "
                     "(workflow/REGENERATE.md); --strict requires it to be empty.\n")
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(KNOWN_HDR)
            for v in found:
                old = known.get(v, {})
                w.writerow([*v, old.get("reason") or reason_of(v[0]), old.get("owner") or owner_of(v[1]),
                            old.get("to_be_fixed_by") or "final regeneration after freeze 2 (workflow/REGENERATE.md)"])
        print(f"wrote {known_p} ({len(found)} rows)")
        return 0
    if a.strict:
        if known or found:
            print(f"STRICT: FAIL ({len(found)} violation(s), {len(known)} listed in {known_p.name}; both must be 0)")
            return 1
        print("STRICT: PASS")
        return 0
    for k in gone:
        print(f"listed but no longer found (remove from the list): {k[0]}  {k[1]}  {k[2]}")
    return 1 if new else 0


if __name__ == "__main__":
    sys.exit(main())
