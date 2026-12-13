"""ts_claims - The claims of this study and where their evidence is shown.

The plan row (tables_plan.tsv, Table S24: 'The 2024 approach and this study', rows = claims of the 2024 draft, source
SYNTHESIS.md section 7) conflicts with the brief and the owner decision that the paper is not framed as a correction
and does not refer to that draft. This table is therefore built as the list of claims of THIS study.
Inputs (registry names):
  triage_claims      reviews/round2/triage/triage_value.md, section 6: the headline paragraph and the claim table
                     (#, claim, wording that is supported, constraints). The constraints column lists forbidden words and
                     is not printed.
  structure_verdict  results/structure/verdict.tsv: fills the placeholder '[outcome of S1-13]' of claim 1
Wording of the binding text is kept; retired words inside it are translated (_suppB.retire, 'absent from' ->
'not present in'); every change is listed in STATUS_B.md.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_claims"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["no", "topic", "claim", "shown_in"]
LABELS = {"no": "No.", "topic": "Topic", "claim": "Claim of this study (wording supported by the data)",
          "shown_in": "Evidence shown in"}
# editorial cross-references, symbolic (CONTRIBUTING 7.3): keys of figures/FIGURE_SET_FINAL.tsv
SHOWN_IN = {"0": "{ref:locus}–{ref:stage_taeniids}; {ref:t_copy_number}; {ref:t_named_members}",
            "1": "{ref:family}; {ref:s_boundary}–{ref:s_adhesion_census}; {ref:ts_membership}–{ref:ts_host_panel}",
            "2": "{ref:locus}; {ref:copy_number}; {ref:s_contigs}–{ref:s_genome_collapse}; {ref:t_copy_number}; "
                 "{ref:ts_junctions}; {ref:ts_locus_copy_number}",
            "3": "{ref:unit_species}; {ref:s_longread}; {ref:s_xsp_copy_number}; {ref:ts_unit_species}",
            "4": "{ref:copy_number}; {ref:s_read_variants}; {ref:ts_variant_reads}; {ref:ts_genotypes}",
            "5": "{ref:gene_models}; {ref:s_other_gene_structures}; {ref:t_named_members}; {ref:ts_gene_models}; "
                 "{ref:ts_mixed_architecture}",
            "6": "{ref:stage_tsol}; {ref:stage_taeniids}; {ref:s_egg_calibration}–{ref:s_comparator_onca_genes}; "
                 "{ref:ts_egg_evidence}; {ref:ts_adhesion_gene_expression}; {ref:ts_comparator_calls}"}


def clean(s: str) -> str:
    s = s.strip().replace("**", "").replace("positions tested", "positions examined")
    s = re.sub(r"\*([^*]+)\*", r"\1", s)
    s = s.replace("“", '"').replace("”", '"')
    s = re.sub(r'^"|"$', "", s)
    s = s.replace('" "', " ").replace('""', "")
    s = re.sub(r"\bmay be absent from\b", "may be missing from", s)
    s = re.sub(r"\babsent from\b", "not present in", s)
    s = re.sub(r"\bmay be absent\b", "may be missing", s)
    for short, tag in (("M. corti", "mcor"), ("H. microstoma", "hmic"), ("H. taeniaeformis", "htae")):
        s = s.replace(short, B.species_name(tag))              # only Taenia / Echinococcus are abbreviated
    s = re.sub(r"\bis not expanded in Taeniidae\b", "is not larger in taeniid gene sets than in the other gene sets", s)
    return B.retire(s)


def main():
    text = figio.path("triage_claims").read_text(encoding="utf-8")
    sv = figio.load("structure_verdict")
    gm = figio.load("key_numbers_r2_gene_models")
    gk = dict(zip(gm["name"].astype(str), gm["value"].astype(str)))
    m = re.search(r"^## 6\. Headline and claims\s*$(.*?)^## 7\.", text, re.S | re.M)
    if not m:
        raise figio.PendingInput("triage_claims", "section '## 6. Headline and claims' not found")
    sec = m.group(1)
    head = re.search(r"\*\*Headline\.\*\*(.*?)\n\n", sec, re.S)
    if not head:
        raise figio.PendingInput("triage_claims", "headline paragraph not found in section 6")
    verdict = sv.loc[sv["question"].str.startswith("M_corti"), "verdict"]
    mcorti = ("undecided by sequence and by predicted structure" if len(verdict) and
              str(verdict.iloc[0]).startswith("undecided") else None)
    rows = [dict(no="headline", topic="Headline", claim=clean(" ".join(head.group(1).split())), shown_in=SHOWN_IN["0"])]
    for line in sec.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 4 or not re.fullmatch(r"\d+", cells[0]):
            continue
        claim = clean(cells[2])
        if "[outcome of S1-13]" in claim:
            if mcorti is None:
                raise figio.PendingInput("structure_verdict", "M. corti outcome not decided in the verdict table")
            claim = claim.replace("[outcome of S1-13]", mcorti)
        if "(n probable fragments of the same gene;" in claim:
            kp = "n_OAF_annotated_gene_models_with_fragment_flag_proven"
            kq = "n_OAF_annotated_gene_models_with_fragment_flag_probable"
            if kp not in gk or kq not in gk:
                raise figio.PendingInput("key_numbers_r2_gene_models", f"{kp} / {kq} missing")
            claim = claim.replace("(n probable fragments of the same gene;",
                                  f"(of these, {int(float(gk[kp]))} joined to another model by transcript evidence "
                                  f"and {int(float(gk[kq]))} further probable "
                                  f"fragment{'' if int(float(gk[kq])) == 1 else 's'} of the same gene;")
        if re.search(r"\[[^\]]*S\d-\d+[^\]]*\]|\(n ", claim):
            raise figio.PendingInput("triage_claims", f"claim {cells[0]} still holds a placeholder: {claim}")
        rows.append(dict(no=cells[0], topic=clean(cells[1]), claim=claim, shown_in=SHOWN_IN[cells[0]]))
    if len(rows) < 2:
        raise figio.PendingInput("triage_claims", "claim table of section 6 not found")
    df = B.frame(rows, COLS)
    foot = (
        "Claims as worded for the paper; each is descriptive and rests on the analyses shown in the listed figures "
        "and tables. OAF, FnIII-like oncosphere-antigen family; FnIII, fibronectin type III.",
        "Copy numbers are per haploid genome from read depth and k-mers in the libraries usable for depth; "
        "'not detected' means that no gene model or locus passed the family rule in that gene set or assembly.",
    )
    B.write(TID, df, title="The claims of this study and where their evidence is shown", footnotes=foot,
            column_labels=LABELS)


if __name__ == "__main__":
    figio.main_guard(main, TID)
