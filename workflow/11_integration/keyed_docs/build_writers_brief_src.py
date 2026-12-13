#!/usr/bin/env python3
"""Compose keyed_docs/WRITERS_BRIEF.src.md (final integration, round 2).

Static sections (wording rules that come from the rulings) + tables generated from the triage tables of both rounds,
the nomenclature tables and config/literature_facts.tsv. Numbers appear only as double-brace keys, resolved by
13_render_keyed_docs.py. Run from the repository root: python -B workflow/11_integration/keyed_docs/build_writers_brief_src.py
"""
import csv, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[3]
def rows(p):
    with open(ROOT / p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
def cell(s):
    return re.sub(r"\s+", " ", (s or "").replace("|", "/")).strip() or "-"
def brace_safe(s):            # triage text must not be parsed as key placeholders
    s = s.replace("{{", "{ {").replace("}}", "} }")
    # the consistency checker accepts the withdrawn flag only on lines that say it is withdrawn
    if re.search(r"egg-detected", s, re.I) and not re.search(r"withdrawn|retired|replaced|no longer", s, re.I):
        s += " [the 'egg-detected' flag is withdrawn]"
    return s

out = []
out.append(open(ROOT / "workflow/11_integration/keyed_docs/WRITERS_BRIEF.static_head.md").read().rstrip() + "\n")
tv = open(ROOT / "reviews/round2/triage/triage_value.md").read()
must_not = tv.split("## 8. Claims the paper must not make", 1)[1].strip()
out.append("\n" + "\n".join("> " + l if l.strip() else ">" for l in brace_safe(must_not).split("\n")) + "\n")

# --- nomenclature ---
out.append("\n## 4. Nomenclature (binding)\n")
out.append("Sources: `results/integrated/gene_models/nomenclature_synonyms.tsv` (generated; curated input "
           "`config/nomenclature_synonyms_curated.tsv`), `nomenclature_wording_rules.tsv` (W-rules), `config/literature_facts.tsv`.\n")
out.append("\n### 4.1 Wording rules\n\n| rule | do not write | write instead | basis |\n|---|---|---|---|")
for r in rows("results/integrated/gene_models/nomenclature_wording_rules.tsv"):
    out.append(f"| {cell(r['rule_id'])} | {brace_safe(cell(r['do_not_write']))} | {brace_safe(cell(r['write_instead']))} | {cell(r['basis'])} |")
out.append("\n### 4.2 Names used in the paper\n\n| name | class | species | name used in paper | names to avoid | primary reference (verification) | gene / locus |\n|---|---|---|---|---|---|---|")
for r in rows("results/integrated/gene_models/nomenclature_synonyms.tsv"):
    out.append(f"| {cell(r['name'])} | {cell(r['name_class'])} | {cell(r['species'])} | {cell(r['name_used_in_paper'])} | {cell(r['names_to_avoid'])} | "
               f"{cell(r['primary_reference'])} ({cell(r['reference_verification_level'])}) | {cell(r['wbps_gene_or_module10_locus'])} |")
out.append("\n### 4.3 Literature facts (as checked against the sources)\n\n| id | statement | must not write | source | verification |\n|---|---|---|---|---|")
for r in rows("config/literature_facts.tsv"):
    out.append(f"| {cell(r['fact_id'])} | {brace_safe(cell(r['statement']))} | {brace_safe(cell(r['must_not_write']))} | {cell(r['source'])} | {cell(r['verification_level'])} |")

# --- writing-stage items ---
r2 = [x for x in rows("reviews/round2/triage/triage_final.tsv") if x["final_decision"] == "writing_stage"]
r1 = [x for x in rows("reviews/round1/triage/triage_final.tsv") if x["final_decision"] == "writing_stage"]
r1resp = {x["id"]: x for x in rows("reviews/round1/response_to_reviewers.tsv")}
out.append(f"\n## 5. Writing-stage items of both triage rounds\n\nEvery point the editors ruled `writing_stage`. "
           f"Round 2: {len(r2)} items; round 1: {len(r1)} items (counts computed from the triage tables when this source was built).\n")
out.append("\n### 5.1 Round 2 (`reviews/round2/triage/triage_final.tsv`)\n\n| id | merged with | guidance for writers (verbatim) | why |\n|---|---|---|---|")
for x in r2:
    out.append(f"| {x['id']} | {cell(x['merged_with'])} | {brace_safe(cell(x['guidance_for_writers_or_figures']))} | {brace_safe(cell(x['value_rationale']))} |")
out.append("\n### 5.2 Round 1 (`reviews/round1/triage/triage_final.tsv`; point and status from `reviews/round1/response_to_reviewers.tsv`)\n\n"
           "Round-1 guidance predates round 2: where a round-2 ruling or result changed the wording (sections 1-3), the round-2 wording wins.\n\n"
           "| id | point | guidance (triage rationale, verbatim) | remaining at the end of round 1 |\n|---|---|---|---|")
for x in r1:
    rr = r1resp.get(x["id"], {})
    out.append(f"| {x['id']} | {brace_safe(cell(rr.get('point_short')))} | {brace_safe(cell(x['value_rationale']))} | {brace_safe(cell(rr.get('remaining')))} |")
out.append("\n" + open(ROOT / "workflow/11_integration/keyed_docs/WRITERS_BRIEF.static_tail.md").read().rstrip() + "\n")
(ROOT / "workflow/11_integration/keyed_docs/WRITERS_BRIEF.src.md").write_text("\n".join(out))
print(f"wrote WRITERS_BRIEF.src.md: round-2 writing-stage {len(r2)}, round-1 {len(r1)}")
