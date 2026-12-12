#!/usr/bin/env python
"""Figure/table plan (before rendering) and integration manifests (after rendering) — review point R3-28.

    python workflow/11_integration/09_inventory_manifest.py --plan       # results/integrated/figure_table_plan.tsv
    python workflow/11_integration/09_inventory_manifest.py --manifest   # manifests/integration_outputs.tsv + _versions.tsv
    python workflow/11_integration/09_inventory_manifest.py              # = --plan then --manifest (only if rendered)

Order in run_all.sh: 08_key_numbers.py -> 09 --plan -> 10_render_synthesis.py (embeds the plan via {{TABLE:figures}})
-> 11_lint_summaries.py -> 12_render_response.py -> 09 --manifest. The plan never checks SYNTHESIS.md, the document
that embeds it (its row reads `this document`); the manifest step refuses to run unless SYNTHESIS.md, old_vs_new.tsv,
figure_table_plan.tsv and key_numbers.tsv exist, checksums ALL outputs of the module - every file under
results/integrated/ (incl. gene_models/, superseded_round0/, the lint reports numbers_lint_*.tsv) except the tool caches
and logs listed in MANIFEST_EXCLUDE, the three rendered response files under reviews/round1/ and the two files the
module wrote outside its directories - never globs manifests/ (it is never one of its own inputs) and writes no
timestamps, so one clean run reaches the fixed point and a second run is byte-identical.
The plan text carries no result numbers (R3-27 (a)/I-6): content and status describe, the numbers are in the
tables named in `files`; the number of slots to regenerate is computed from the plan where it is quoted.
Round 1: candidate-tier slots withdrawn (replaced by results/integrated/gene_models/family_member_table.tsv);
figA/figS of module 10 moved to results/antigen_family/superseded_round0/ (replaced by the r1 figures).
"""
import argparse
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import MAN, OUT, REPO, write_tsv  # noqa: E402

SELF = "results/integrated/SYNTHESIS.md"
REQUIRED_FOR_MANIFEST = ("SYNTHESIS.md", "old_vs_new.tsv", "figure_table_plan.tsv", "key_numbers.tsv")

# (proposed slot, file(s), content, status / what must change) -- no result numbers in content or status
PLAN = [
    ("Fig. 1 (main)", "(new)", "study design: data sets, family definitions, strict/permissive rules, canonical OAF definition",
     "to draw; no existing figure"),
    ("Fig. 2 (main)", "results/adhesome/figures/fig1_family_species_heatmap_strict.*",
     "family x gene-set rates with completeness strip",
     "REGENERATE: shows module-08 OAF counts; use results/integrated/family_counts_by_species_canonical.tsv and add the oncA-like row"),
    ("Fig. 3 (main)", "results/antigen_family/phylogeny_r1_tree_figure.* + results/antigen_family/figB_tsol_locus_map.*",
     "OAF phylogeny (r1 tree; few stable clades) and T. solium arrays",
     "usable; panel B must show read-depth copy number (results/read_based/), not assembled loci, as copy number"),
    ("Fig. 4 (main)", "results/antigen_family/figC_gene_structure_rnaseq.*",
     "OAF gene structures with spliced reads; WBPS vs curated models",
     "REDRAW from results/integrated/gene_models/ (evidence-graded models; restored L084 / L060 hybrids; spliced-read arcs, R2-33)"),
    ("Fig. 5 (main)", "results/expression/fig_egg_evidence.*",
     "calibrated egg-evidence scale: composition, intergenic null, spliced support, detection power", "usable"),
    ("Fig. S1", "results/orthology/figures/fig_species_tree_gains.*", "species tree, gains", "usable"),
    ("Fig. S2", "results/orthology/figures/fig_host_identity.*", "best-host-hit identity distribution, class cut-offs", "usable"),
    ("Fig. S3", "results/antigen_family/figE_fn3_unit_clustering.*", "FnIII-unit clustering of OAF and generic FnIII domains",
     "usable (replaces the superseded family-specificity figure)"),
    ("Fig. S4", "results/adhesome/figures/fig2_tsol_adhesome_composition.*", "T. solium adhesion-domain repertoire, composition",
     "REGENERATE with the canonical classes"),
    ("Fig. S5", "results/adhesome/figures/fig3_architecture_schematics.*", "architecture schematics", "check OAF examples; otherwise usable"),
    ("Fig. S6", "results/adhesome/figures/fig4_tsol_adhesome_expression.*", "expression heatmap of the strict adhesion-domain set",
     "REGENERATE with the canonical strict set; egg strip is the calibrated egg RNA evidence (r1)"),
    ("Fig. S7", "results/antigen_family/figD_variant_map.*", "assembly-based isolate variation at OAF loci",
     "DO NOT USE: assembly-based isolate variation is withdrawn; read-backed variation is Fig. S13"),
    ("Fig. S8", "results/expression/sample_pca_correlation.png", "RNA-seq QC (PCA, correlation)", "usable"),
    ("Fig. S9", "results/orthology/figures/fig_adhesion_composition.*", "phyletic x host composition",
     "REGENERATE: interim membership; use adhesion_phyletic_x_host_canonical.tsv"),
    ("Fig. S10", "results/antigen_family/figF_recall_calibration.*", "recall calibration of the OAF search", "usable"),
    ("Fig. S11", "results/antigen_family/figG_array_synteny.*", "array synteny across taeniid assemblies", "usable"),
    ("Fig. S12", "results/read_based/fig_copy_number_overview.* + results/read_based/fig_read_depth_loci.*",
     "read-depth copy number of family loci", "usable"),
    ("Fig. S13", "results/read_based/fig_read_variants.*", "read-based variation at family loci", "usable"),
    ("Fig. S14", "results/xspecies_expression/fig_family_stage_heatmap.*", "cross-species stage expression of family members",
     "usable (single libraries per stage: descriptive)"),
    ("Fig. S15", "results/orthology/figures/fig_large_family_share.*", "large-family share control (genome-wide)", "usable"),
    ("Fig. S16", "results/adhesome/figures/fig_counts_on_tree.*", "family counts, gains and losses on the species tree", "usable"),
    ("Fig. S17", "(new) from results/host_interface/panel_counts_by_species.tsv",
     "host-interface comparator panel beside the adhesion families (R2-36)", "to draw (next revision round)"),
    ("Table 1 (main)", "manifests/data_manifest.tsv, results/assembly_qc/completeness.tsv, manifests/rnaseq_samples.tsv",
     "data sources, versions, completeness", "to assemble"),
    ("Table 2 (main)", "config/adhesion_families.tsv", "family definitions (incl. the integrin amendment)", "usable"),
    ("Table 3 (main)", "results/integrated/SYNTHESIS.md (claims section)", "claims of the 2024 draft vs evidence", "usable"),
    ("Table 4 (main)", "results/integrated/gene_models/family_member_table.tsv",
     "descriptive per-member table of the OAF / oncA-like members (replaces the withdrawn candidate tiers)", "usable"),
    ("Table S1", "results/integrated/tsol_adhesome_master.tsv + results/integrated/tsol_adhesome_master.data_dictionary.tsv",
     "master gene table", "locus columns pending"),
    ("Table S2", "results/integrated/key_numbers.tsv", "every quoted number with source", "locus numbers pending"),
    ("Table S3", "results/integrated/comparative_stats_canonical.tsv", "per-family comparative counts", "usable"),
    ("Table S4", "results/integrated/antigen_family_reconciliation.tsv + results/antigen_family/family_loci.tsv",
     "OAF membership and loci", "usable"),
    ("Table S5", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", "validated annotation crosswalk", "usable"),
    ("Table S6", "results/integrated/consistency_issues.tsv", "cross-module audit", "usable"),
    ("Table S7", "results/expression/de_results.tsv + results/expression/activation_response.tsv",
     "differential expression and the activation definition", "usable"),
    ("Table S8", "results/host_interface/panel_counts_by_species.tsv + results/host_interface/panel_calls_same_rules.tsv",
     "host-interface comparator panel, counts and calls under the adhesion-family rules", "usable"),
    ("Table S9", "results/expression/egg_evidence_genes.tsv + results/host_interface/egg_specific_genes.calibrated.tsv",
     "egg RNA evidence per gene and egg-specific genes (calibrated scale)", "usable"),
]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def exists(spec):
    if spec.startswith("("):
        return "new"
    if spec.startswith(SELF):
        return "this document"
    ok = []
    for part in spec.split(" + "):
        part = part.split(" (")[0].split(",")[0].strip()
        ok.append(bool(list(REPO.glob(part))))
    return "yes" if all(ok) else "MISSING"


def plan_frame():
    P = pd.DataFrame(PLAN, columns=["slot", "files", "content", "status"])
    P["files_exist"] = P.files.map(exists)
    return P


def write_plan():
    P = plan_frame()
    write_tsv(P, OUT / "figure_table_plan.tsv")
    n = int(P.status.str.startswith("REGENERATE").sum())
    print(P[["slot", "files_exist"]].to_string(), file=sys.stderr)
    print(f"figure_table_plan.tsv: {len(P)} slots, {n} to regenerate, "
          f"{int((P.files_exist == 'MISSING').sum())} with missing files", file=sys.stderr)
    return P


PRODUCED = {
    "tsol_adhesome_master.tsv": "04_build_master.py + join_loci.py", "tsol_adhesome_master.data_dictionary.tsv": "04b_data_dictionary.py",
    "key_numbers.tsv": "08_key_numbers.py", "SYNTHESIS.md": "10_render_synthesis.py", "old_vs_new.tsv": "10_render_synthesis.py",
    "consistency_issues.tsv": "07_consistency_checks.py",
    "antigen_family_reconciliation.tsv": "02_antigen_reconcile.py", "antigen_family_counts_by_species.tsv": "02_antigen_reconcile.py",
    "antigen_family_gb_wbps_consistency.tsv": "02_antigen_reconcile.py", "crosswalk_validation_summary.tsv": "01_validate_crosswalk.py",
    "crosswalk_wbps_side.tsv": "01_validate_crosswalk.py", "adhesome_counts_canonical.tsv": "03_recompute_adhesome.py",
    "family_counts_by_species_canonical.tsv": "03_recompute_adhesome.py", "comparative_stats_canonical.tsv": "03_recompute_adhesome.py",
    "parasite_specific_adhesion_canonical.tsv": "05_orthology_recompute.py", "parasite_specific_adhesion_dropped_vs_module09.tsv": "05_orthology_recompute.py",
    "adhesion_phyletic_x_host_canonical.tsv": "05_orthology_recompute.py", "adhesion_enrichment_tests_canonical.tsv": "05_orthology_recompute.py",
    "oaf_orthogroup_composition.tsv": "05_orthology_recompute.py", "loci_join_summary.tsv": "join_loci.py",
    "figure_table_plan.tsv": "09_inventory_manifest.py --plan", "wbps_adhesome_set_loci.tsv": "join_loci.py",
    "wbps_novel_loci.tsv": "join_loci.py", "model_plugin_effect.tsv": "04_build_master.py",
    "key_numbers_removed.tsv": "08_key_numbers.py", "key_numbers_changes.tsv": "08_key_numbers.py",
    "comparative_effects_canonical.tsv": "03b_comparative_effects.py",
    "adhesion_enrichment_prespecified_canonical.tsv": "05_orthology_recompute.py",
    "numbers_lint_report.tsv": "11_lint_summaries.py", "numbers_lint_summary.tsv": "11_lint_summaries.py"}


def _minimap2():
    """minimap2 as used by 01_validate_crosswalk.py: tool_minimap2 (env > config/paths.local.yml > PATH), else the
    binary of env adhesome-antigen under the conda base ($CONDA_EXE), else plain `minimap2`."""
    try:
        sys.path.insert(0, str(REPO / "workflow" / "lib"))
        import adhesome_paths as ap
        found = ap.tool("minimap2", required=False)
        if found:
            return found
    except Exception:  # noqa: BLE001
        pass
    base = os.environ.get("ADHESOME_CONDA_BASE") or (os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"]))
                                                     if os.environ.get("CONDA_EXE") else "")
    cand = os.path.join(base, "envs", "adhesome-antigen", "bin", "minimap2") if base else ""
    return cand if cand and os.access(cand, os.X_OK) else "minimap2"


# tool caches and logs (reused or rewritten by the steps; not results): not in the manifest
MANIFEST_EXCLUDE = ("gene_models/work/", "work/assembly_map/", "work/crosswalk/")
RESPONSE_FILES = ("reviews/round1/response_to_reviewers.tsv", "reviews/round1/response_status_counts.tsv",
                  "reviews/round1/response_summary.md")
OUTSIDE_FILES = ("data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv", "config/adhesion_families.tsv",
                 "config/adhesion_families.README.md")


def produced_by(rel):
    name = rel.rsplit("/", 1)[-1]
    if rel.startswith("results/integrated/gene_models/"):
        return "gene_models/run_all.sh"
    if rel.startswith("results/integrated/superseded_round0/"):
        return "(frozen round-0 files; superseded_round0/README.md)"
    if rel.startswith("reviews/round1/"):
        return "12_render_response.py"
    if rel.startswith("results/integrated/work/m08_51_canonical/"):
        return "03b_comparative_effects.py"
    if rel.startswith("results/integrated/work/m09_13_canonical/"):
        return "05_orthology_recompute.py"
    if rel.startswith("results/integrated/work/"):
        return "03_recompute_adhesome.py" if name in ("all_species_adhesome_canonical.tsv", "recompute_regression.tsv") else "(see README)"
    return PRODUCED.get(name, "01_validate_crosswalk.py" if "crosswalk" in name else "(see README)")


def manifest_files():
    """every output of the module (paths relative to the repository root), sorted."""
    out = []
    for p in sorted(OUT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(OUT).as_posix()
        if rel.startswith(MANIFEST_EXCLUDE) or p.suffix in (".log", ".tmp") or "__pycache__" in rel:
            continue
        out.append(p)
    return out + [REPO / f for f in RESPONSE_FILES + OUTSIDE_FILES]


def write_manifest():
    for req in REQUIRED_FOR_MANIFEST:
        if not (OUT / req).exists():
            raise SystemExit(f"manifest step needs results/integrated/{req}; run 09 --plan and 10_render_synthesis.py first")
    rows = []
    for p in manifest_files():
        if not p.exists():
            continue
        with open(p, "rb") as fh:
            n = sum(c.count(b"\n") for c in iter(lambda: fh.read(1 << 20), b"")) - (1 if p.suffix == ".tsv" else 0)
        rel = str(p.relative_to(REPO))
        rows.append(dict(path=rel, bytes=p.stat().st_size, rows_or_lines=n, sha256=sha(p),
                         produced_by="workflow/11_integration/" + produced_by(rel)))
    write_tsv(pd.DataFrame(rows), MAN / "integration_outputs.tsv")
    vers = []
    for tool, cmd in [("python", [sys.executable, "--version"]),
                      ("pandas", [sys.executable, "-c", "import pandas;print(pandas.__version__)"]),
                      ("scipy", [sys.executable, "-c", "import scipy;print(scipy.__version__)"]),
                      ("statsmodels", [sys.executable, "-c", "import statsmodels;print(statsmodels.__version__)"]),
                      ("diamond", ["diamond", "version"]),
                      ("minimap2", [_minimap2(), "--version"])]:
        try:
            v = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, CUDA_VISIBLE_DEVICES="")).stdout.strip().splitlines()[0]
        except Exception as e:  # noqa: BLE001
            v = f"unavailable ({type(e).__name__})"
        vers.append(dict(tool=tool, version=v))
    write_tsv(pd.DataFrame(vers), MAN / "integration_versions.tsv")
    print(f"integration_outputs.tsv: {len(rows)} files", file=sys.stderr)


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = a.add_mutually_exclusive_group()
    g.add_argument("--plan", action="store_true", help="write the figure/table plan only (before rendering)")
    g.add_argument("--manifest", action="store_true", help="write the manifests only (after rendering)")
    args = a.parse_args(argv)
    if args.plan or not args.manifest:
        write_plan()
    if args.manifest or not args.plan:
        write_manifest()


if __name__ == "__main__":
    main()
