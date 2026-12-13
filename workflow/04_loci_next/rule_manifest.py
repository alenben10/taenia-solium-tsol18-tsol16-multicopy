#!/usr/bin/env python3
"""Machine-readable record of the round-2 FIXED locus rule.

  python -B workflow/04_loci_next/rule_manifest.py freeze            # writes workflow/04_loci_next/fixed_rule.json
  python -B workflow/04_loci_next/rule_manifest.py check             # current code sha256 vs fixed_rule.json
  python -B workflow/04_loci_next/rule_manifest.py dataset --dataset tsol_mex --workdir data/loci_next/tsol_mex \
      --hits <copied c50 hits> --hits <copied self hits>          # writes <workdir>/RULE.json

`freeze` is run ONCE, after the rule worked on WBPS and BEFORE anything is run on another assembly. RULE.json of a
dataset = fixed_rule.json + sha256 of its input hit tables + sha256 of the code as run + tool versions + timestamp
+ `code_matches_fixed_rule` (false if any rule-defining file changed after the freeze).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
FIXED = HERE / "fixed_rule.json"
RULE_ID = "bits63_43_supportv1_domainfamily_r2"

# every file whose content defines the rule (code, parameters, frozen reference data)
RULE_FILES = [
    "workflow/04_loci_next/hsp_to_loci.py", "workflow/04_loci_next/loci_lib.py", "workflow/04_loci_next/annotate_loci.py",
    "workflow/04_loci_next/locus_domains.py", "workflow/04_loci_next/validate_loci.py",
    "workflow/04_loci_next/build_support_clusters.py", "workflow/04_loci_next/locus_family.py",
    "workflow/04_loci_next/te_repeat_filter.py", "workflow/04_loci_next/te_pfam_domains.tsv",
    "workflow/04_loci_next/cross_assembly.py",  # te_repeat_filter imports its FASTA/interval helpers
    "workflow/04_loci_next/rerun_dataset.sh", "workflow/04_loci_next/rederive_fixed_rule.sh",
    "workflow/04_loci_next/export_fixed_rule.py", "workflow/04_loci_next/assemblies_r2.tsv",
    "workflow/04_loci_next/rule_manifest.py", "workflow/04_loci_next/key_numbers.py",
    "workflow/05_domains/pfam_scan.py", "config/adhesion_families.tsv",
    "workflow/10_antigen_family/22_classify_units.py", "workflow/10_antigen_family/r1_family_rule.tsv",
    "data/antigen_family/r1/detectors/detectors.hmm", "data/antigen_family/r1/units/sweep_queries.faa",
    "data/antigen_family/r1/reference/reference_units.tsv", "data/antigen_family/r1/reference/reference_units.faa",
    "data/antigen_family/profiles/OAF_subfamilies.hmm",
    "data/search_validation/support_clusters/support_clusters.tsv.gz",
    "data/library/library_metadata.tsv.gz", "data/library/self_set_metadata.tsv",
    "data/pfam/Pfam-A.hmm.gz",
]
# files used to report/benchmark the rule (not part of its definition; recorded, never compared)
REPORT_FILES = ["workflow/04_loci_next/validation/benchmark_family.py", "workflow/04_loci_next/validation/bench_lib.py",
                "workflow/04_loci_next/validation/benchmark_gene_models.py",
                "workflow/04_loci_next/validation/benchmark_curated.py"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def code_hashes(files) -> dict:
    return {f: (sha256(REPO / f) if (REPO / f).exists() else "MISSING") for f in files}


def tool_versions() -> dict:
    def out(cmd):
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            return (r.stdout or r.stderr).strip().splitlines()[0]
        except Exception as e:  # noqa: BLE001
            return f"unavailable ({e.__class__.__name__})"
    import numpy
    import pandas
    try:
        import pyhmmer
        ph = pyhmmer.__version__
    except Exception:  # noqa: BLE001
        ph = "unavailable"
    try:
        hm = [x for x in subprocess.run(["hmmsearch", "-h"], capture_output=True, text=True).stdout.splitlines()
              if x.startswith("# HMMER")][0]
    except Exception:  # noqa: BLE001
        hm = "unavailable"
    return dict(python=sys.version.split()[0], pandas=pandas.__version__, numpy=numpy.__version__, pyhmmer=ph,
                mmseqs_cpu_module10=out(["mmseqs", "version"]), hmmer=hm, blastn=out(["blastn", "-version"]),
                pfam_release=_pfam_release())


def _pfam_release() -> str:
    import gzip
    p = REPO / "data/pfam/Pfam.version.gz"
    if not p.exists():
        return "unknown"
    with gzip.open(p, "rt") as fh:
        return "; ".join(l.strip() for l in fh if l.strip())


def fixed_spec() -> dict:
    return {
        "locus_rule_id": RULE_ID,
        "developed_on": "tsol_wbps only (WBPS19 PRJNA170813); written before any locus of tsol_mex/tsol_hua/tsol_pun was looked at",
        "anchor": {"mode": "bits", "min_bits": 63, "min_pident": 30, "min_alnlen_aa": 50},
        "member": {"min_bits": 43, "strict_members": False, "note": "a chain needs >= 1 anchor"},
        "chaining_and_loci": "hsp_to_loci.py defaults (max intron 10 kb, exon overlap 0.2, over-merge guard) -- params.json of each run",
        "db_residues": {"main_c50": 268904741, "self": 237604, "ref_for_standardised_E": 268904741},
        "support_clusters": "data/search_validation/support_clusters/support_clusters.tsv.gz (50 % id / 0.8 cov)",
        "high_confidence": {
            "implementation": "validate_loci.py hc_versions(), rule v1 (unchanged from round 1)",
            "definition": "not mito_contig/self_only/repeat_like; not low_complexity unless the OLD vote family is "
                          "Pfam-confirmed on the locus (family_confirmed, kept as library_vote_family_domain_confirmed); "
                          "best_chain_evalue_std <= 1e-20; best_tcov >= 0.30; novel loci additionally: "
                          ">= 3 non-self support clusters (v1), no TE Pfam domain (te_domain), not antisense to a gene model",
            "support_rule": "v1", "evalue": 1e-20, "evalue_column": "best_chain_evalue_std", "tcov": 0.30,
            "tcov_column": "best_tcov", "min_support_clusters_novel": 3,
            "unannotated_assemblies": "every locus is treated as novel by validate_loci (no gene models)"},
        "family_assignment": {
            "implementation": "locus_family.py",
            "locus_protein": "locus_domains.py: translation of the merged same-frame HSP segments of the locus's non-bridging chains",
            "pfam_route": "GA-passing clan-resolved Pfam-A domains on the locus protein -> config families with b_route == yes "
                          "and non-empty pfam_accessions (= the gene-level Pfam-GA truth set)",
            "not_confirming": "legacy_not_adhesion config rows (dystrophin, vimentin, ph_domain: informational column only); "
                              "InterPro-/name-only families (selectin, alpha_catulin, catenin, cam_named, lectin_other) cannot "
                              "be confirmed on a locus; generic_FnIII / FnIII_ambiguous / unassigned units and "
                              "family_associated_noFnIII confirm nothing",
            "unit_route": "frozen module-10 classifier 22_classify_units.py (--tag <dataset>: same-species reference units "
                          "excluded), rule file r1_family_rule.tsv unchanged: >= 1 OAF unit -> taeniid_onco_antigen "
                          "(precedence 1); oncA-like unit(s) and no OAF unit -> oncA_like_fn3 (precedence just before fn3)",
            "fn3": "confirmed only by PF00041 at GA",
            "primary": "family_locus = confirmed family of highest config precedence; family_unconfirmed if none",
            "domain_confirmed_set": "high_confidence AND domain_confirmed (replaces adhesome_set)"},
        "te_filter": {"implementation": "te_repeat_filter.py prep/run/filter",
                      "rule": "novel_locus_filter = pass iff no strong TE Pfam on locus, none in +-2 kb flanks, not (>= 30 % "
                              "of top-10 targets TE AND >= 2 such targets), genomic copy number (blastn megablast, >= 80 % id, "
                              ">= 50 % of the exonic query) <= 3, intact ORF over a non-TE Pfam domain (family_locus domain "
                              "preferred)", "max_copies": 3,
                      "max_copies_basis": "95th percentile of 600 random WBPS19 gene models (round 1); fixed for every assembly"},
        "module10_rule_file": "workflow/10_antigen_family/r1_family_rule.tsv",
        "pfam_release": _pfam_release(),
        "threads": 1,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    f = sp.add_parser("freeze")
    f.add_argument("--force", action="store_true", help="overwrite an existing fixed_rule.json (never after Mexico)")
    am = sp.add_parser("amend", help="record a post-freeze BUG FIX of a rule file (old/new sha256 + reason kept)")
    am.add_argument("--file", required=True, action="append")
    am.add_argument("--reason", required=True)
    sp.add_parser("check")
    d = sp.add_parser("dataset")
    d.add_argument("--dataset", required=True)
    d.add_argument("--workdir", required=True)
    d.add_argument("--hits", action="append", default=[])
    a = ap.parse_args(argv)
    if a.cmd == "freeze":
        if FIXED.exists() and not a.force:
            raise SystemExit(f"{FIXED} exists (frozen); refusing to overwrite")
        spec = fixed_spec()
        spec["frozen_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
        spec["rule_file_sha256"] = code_hashes(RULE_FILES)
        spec["report_file_sha256_at_freeze"] = code_hashes(REPORT_FILES)
        FIXED.write_text(json.dumps(spec, indent=1) + "\n")
        print(f"wrote {FIXED}")
        return 0
    if a.cmd == "amend":
        fx = json.loads(FIXED.read_text())
        for f in a.file:
            if f not in fx["rule_file_sha256"]:
                raise SystemExit(f"{f} is not a rule file")
            new = sha256(REPO / f)
            fx.setdefault("amendments", []).append(dict(at=datetime.now().astimezone().isoformat(timespec="seconds"), file=f,
                                                        old_sha256=fx["rule_file_sha256"][f], new_sha256=new, reason=a.reason))
            fx["rule_file_sha256"][f] = new
        FIXED.write_text(json.dumps(fx, indent=1) + "\n")
        print(f"amended {a.file}")
        return 0
    if a.cmd == "check":
        fx = json.loads(FIXED.read_text())
        cur = code_hashes(fx["rule_file_sha256"])
        diff = {k: (fx["rule_file_sha256"][k], v) for k, v in cur.items() if v != fx["rule_file_sha256"][k]}
        print(json.dumps(diff, indent=1) if diff else "all rule files match fixed_rule.json")
        return 1 if diff else 0
    W = REPO / a.workdir if not Path(a.workdir).is_absolute() else Path(a.workdir)
    if FIXED.exists():
        rule = json.loads(FIXED.read_text())
        cur = code_hashes(rule["rule_file_sha256"])
        mism = sorted(k for k, v in cur.items() if v != rule["rule_file_sha256"][k])
    else:
        rule = dict(fixed_spec(), note="fixed_rule.json not yet written (development run on WBPS)")
        cur = code_hashes(RULE_FILES)
        mism = ["fixed_rule.json_missing"]
    out = dict(rule)
    out.update(dataset=a.dataset, written_at=datetime.now().astimezone().isoformat(timespec="seconds"),
               input_hits_sha256={Path(h).name: sha256(Path(h)) for h in a.hits},
               code_sha256_as_run=cur, report_code_sha256=code_hashes(REPORT_FILES),
               code_matches_fixed_rule=not mism, code_mismatches=mism, tool_versions=tool_versions())
    for h in a.hits:  # compare with the production .sha256 next to the original table
        p = REPO / "data/search" / Path(h).name.replace(".hits.tsv.gz", "") / (Path(h).name + ".sha256")
        if p.exists():
            want = p.read_text().split()[0]
            out.setdefault("input_hits_sha256_matches_production", {})[Path(h).name] = want == out["input_hits_sha256"][Path(h).name]
    (W / "RULE.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(dict(code_matches_fixed_rule=out["code_matches_fixed_rule"], mismatches=mism,
                          hits=out.get("input_hits_sha256_matches_production")), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
