#!/usr/bin/env python3
"""Pfam-only (GA, clan-resolved) counts of the adhesion families, depletion-claim architectures, lectin domains
and host-interface panel families in all 20 gene sets; calibration against the pipeline counts; 20-set tree.

    python -I workflow/08_adhesome/outgroups/20_pfam_only_counts.py

Counting rule (definition = 'pfam_ga', count_mode = 'multilabel'): a gene is counted for a row when its
one-protein-per-gene protein carries clan-resolved Pfam-A 39.0 GA domains satisfying the row's expression
(hilib.is_member). Config families: OR over the family's pfam_accessions (+ the documented module-08
supplement, family_definition_supplement.tsv). A gene is counted once in every row it satisfies.
Domain tables: 15 core sets = full Pfam-A scans (results/domains/<tag>.pfam.tsv); 5 outgroups = clan-complete
subset (results/domains/<tag>.pfam.clansubset.tsv), shown identical to the full scan for every family used here
by 12_clansubset_check.py.
Rows: config_family (non-legacy config families with >= 1 Pfam accession), architecture
(adhesion_gpcr_7tm2_gps = 7tm_2 PF00002 AND a GAIN/GPS family in the same protein; 7tm_2_any), lectin_domain
(each lectin-type Pfam of results/adhesome/lectin_domains_by_species.tsv + lectin_any), panel
(config/host_interface_families.tsv).
Rates: per_10k_genes = 1e4 * n_genes / proteome_genes; per_10k_complete_adj = per_10k_genes / (busco_C/100)
(compleasm metazoa_odb12, results/adhesome/outgroups/outgroup_completeness.tsv).
Outputs (results/adhesome/outgroups/):
  pfam_only_family_counts.tsv, families_not_countable_by_pfam.tsv, pfam_only_vs_pipeline_counts.tsv,
  species_tree_20taxa.nwk (+ species_tree_20taxa_alt_cercomeromorphae.nwk), pfam_only_counts.run.json
"""
from __future__ import annotations

import json
import sys

sys.dont_write_bytecode = True   # never write __pycache__ next to imported read-only modules
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "workflow" / "14_host_interface"))
import hilib  # noqa: E402

OUT = REPO / "results" / "adhesome" / "outgroups"
GAIN_SET = ["PF01825", "PF16489", "PF18619", "PF22259", "PF22261", "PF26574", "PF26588", "PF42329"]
ARCH = [
    ("adhesion_gpcr_7tm2_gps", "Adhesion-GPCR architecture: 7tm_2 (PF00002) AND GAIN/GPS domain in one protein",
     "PF00002 AND (" + " OR ".join(GAIN_SET) + ")"),
    ("7tm_2_any", "Any secretin-family 7TM (7tm_2, PF00002) protein", "PF00002"),
]
NWK = ("((hsap,sscr)Mammalia,(((mgig,lgig)Mollusca,ctel)Mollusca_Annelida,"
       "(mlig,(smed,(gsal,((sman,fhep)Trematoda,(mcor,(hmic,((htae,(tsol_wbps,(tmul,(tsag,tasi)))Taenia)"
       "Hydatigera_Taenia,(emul,egra)Echinococcus)Taeniidae))Cestoda)Trematoda_Cestoda)Neodermata)"
       "smed_Neodermata)Platyhelminthes)Spiralia)root;")
NWK_ALT = ("((hsap,sscr)Mammalia,(((mgig,lgig)Mollusca,ctel)Mollusca_Annelida,"
           "(mlig,(smed,((sman,fhep)Trematoda,(gsal,(mcor,(hmic,((htae,(tsol_wbps,(tmul,(tsag,tasi)))Taenia)"
           "Hydatigera_Taenia,(emul,egra)Echinococcus)Taeniidae))Cestoda)Monogenea_Cestoda)Neodermata)"
           "smed_Neodermata)Platyhelminthes)Spiralia)root;")


def config_rows():
    fam = hilib.read_tsv(REPO / "config/adhesion_families.tsv")
    sup = {r["family_id"]: [a for a in r["add_pfam_accessions"].split(";") if a]
           for r in hilib.read_tsv(REPO / "workflow/08_adhesome/family_definition_supplement.tsv")}
    rows, notc = [], []
    for r in fam:
        if r["tier"] == "legacy_not_adhesion":
            continue
        accs = list(dict.fromkeys([a for a in r["pfam_accessions"].split(";") if a] + sup.get(r["family_id"], [])))
        if not accs:
            why = ("no Pfam accession in config/adhesion_families.tsv; membership is by "
                   + ("curated positive controls + antigen-family homology (OAF; see results/antigen_family/)"
                      if r["family_id"] == "taeniid_onco_antigen" else
                      f"InterPro only ({r['interpro_accessions']})" if r["interpro_accessions"] else
                      "UniProt protein-name route only (no domain signature)"))
            notc.append(dict(family_id=r["family_id"], family_label=r["family_label"], tier=r["tier"],
                             interpro_accessions=r["interpro_accessions"], reason=why))
            continue
        rows.append(dict(family_id=r["family_id"], family_label=r["family_label"], row_type="config_family",
                         expr=" OR ".join(accs)))
    return rows, notc


def lectin_rows():
    seen = {}
    for r in hilib.read_tsv(REPO / "results/adhesome/lectin_domains_by_species.tsv"):
        if r["pfam_acc"].startswith("PF"):
            seen[r["pfam_acc"]] = r["lectin_type"]
    rows = [dict(family_id=f"lectin_{a}", family_label=lab, row_type="lectin_domain", expr=a) for a, lab in seen.items()]
    rows.append(dict(family_id="lectin_any", family_label="any lectin-type Pfam domain (union of the rows above)",
                     row_type="lectin_domain", expr=" OR ".join(seen)))
    return rows


def main() -> int:
    t0 = time.time()
    cfg, notc = config_rows()
    panel = [dict(family_id=r["family_id"], family_label=r["family_label"], row_type="panel",
                  expr=r["membership_expression"]) for r in hilib.load_panel()]
    defs = cfg + [dict(family_id=a, family_label=b, row_type="architecture", expr=c) for a, b, c in ARCH] \
        + lectin_rows() + panel
    for d in defs:
        d["clauses"] = hilib.parse_expression(d["expr"])
    # every accession used must be in the clan-complete subset T (else outgroup counts would be invalid)
    T = {r["pfam_acc"] for r in hilib.read_tsv(OUT / "clansubset_families.tsv")}
    missing = sorted(set().union(*[hilib.expression_accessions(d["clauses"]) for d in defs]) - T)
    if missing:
        raise SystemExit(f"accessions not in the clan subset T: {missing} (re-run 10_ and 11_)")
    comp = {r["species_tag"]: r for r in hilib.read_tsv(OUT / "outgroup_completeness.tsv")}
    rows, inputs = [], {}
    for tag in hilib.ALL20:
        dt = hilib.domain_table_path(tag)
        inputs[tag] = dict(domain_table=str(dt.relative_to(REPO)), md5=hilib.md5(dt),
                           proteome=str(hilib.proteome_path(tag).relative_to(REPO)))
        doms = hilib.load_domains(tag)
        ng = hilib.n_genes(tag)
        C = float(comp[tag]["busco_C"])
        for d in defs:
            n = len(hilib.members(doms, d["clauses"]))
            rate = hilib.per_10k(n, ng)
            rows.append(dict(family_id=d["family_id"], family_label=d["family_label"], row_type=d["row_type"],
                             species_tag=tag, clade=hilib.GROUP[tag], definition="pfam_ga", count_mode="multilabel",
                             n_genes=n, proteome_genes=ng, per_10k_genes=round(rate, 3), busco_C=round(C, 2),
                             per_10k_complete_adj=round(rate / (C / 100), 3),
                             domain_source="full_pfam_scan" if tag in hilib.CORE15 else "clan_complete_subset",
                             pfam_accessions_used=d["expr"]))
        print(tag, ng, flush=True)
    cols = ["family_id", "family_label", "row_type", "species_tag", "clade", "definition", "count_mode", "n_genes",
            "proteome_genes", "per_10k_genes", "busco_C", "per_10k_complete_adj", "pfam_accessions_used",
            "domain_source"]
    hilib.write_tsv(OUT / "pfam_only_family_counts.tsv", rows, cols)
    hilib.write_tsv(OUT / "families_not_countable_by_pfam.tsv", notc,
                    ["family_id", "family_label", "tier", "interpro_accessions", "reason"])

    # ---------------- calibration vs the pipeline (canonical) counts, 15 core sets
    canon = {}
    for r in hilib.read_tsv(REPO / "results/integrated/family_counts_by_species_canonical.tsv"):
        if r["count_mode"] == "multilabel":
            canon[(r["family_id"], r["species_tag"], r["definition"])] = int(r["n_genes"])
    pga = {}
    for r in hilib.read_tsv(REPO / "results/integrated/work/all_species_adhesome_canonical.tsv"):
        if str(r["removed_from_permissive"]) in ("1", "1.0"):
            continue
        for fe in filter(None, r["family_evidence"].split(";")):
            f, ev = fe.split(":")
            if ev == "pfam_ga":
                pga[(f, r["species_tag"])] = pga.get((f, r["species_tag"]), 0) + 1
    cal = []
    for r in rows:
        if r["row_type"] != "config_family" or r["species_tag"] not in hilib.CORE15:
            continue
        k = (r["family_id"], r["species_tag"])
        perm, strict = canon.get(k + ("permissive",)), canon.get(k + ("strict",))
        po = r["n_genes"]
        cal.append(dict(family_id=k[0], species_tag=k[1], clade=r["clade"], pfam_only_n=po,
                        pipeline_permissive_n=perm, pipeline_strict_n=strict,
                        pipeline_permissive_with_pfam_ga_evidence_n=pga.get(k, 0),
                        pfam_only_minus_permissive=(po - perm) if perm is not None else "",
                        pfam_only_minus_strict=(po - strict) if strict is not None else "",
                        pfam_only_over_permissive=round(po / perm, 3) if perm else "",
                        pfam_only_over_strict=round(po / strict, 3) if strict else "",
                        pfam_accessions_used=r["pfam_accessions_used"]))
    hilib.write_tsv(OUT / "pfam_only_vs_pipeline_counts.tsv", cal, list(cal[0].keys()))

    # ---------------- trees
    (OUT / "species_tree_20taxa.nwk").write_text(NWK + "\n")
    (OUT / "species_tree_20taxa_alt_cercomeromorphae.nwk").write_text(NWK_ALT + "\n")

    run = dict(script="workflow/08_adhesome/outgroups/20_pfam_only_counts.py",
               config_md5=hilib.md5(REPO / "config/adhesion_families.tsv"),
               panel_md5=hilib.md5(REPO / "config/host_interface_families.tsv"),
               canonical_counts_md5=hilib.md5(REPO / "results/integrated/family_counts_by_species_canonical.tsv"),
               inputs=inputs)
    (OUT / "pfam_only_counts.run.json").write_text(json.dumps(run, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
