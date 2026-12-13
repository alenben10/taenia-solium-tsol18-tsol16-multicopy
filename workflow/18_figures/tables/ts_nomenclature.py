"""ts_nomenclature - Nomenclature: names, synonyms and accessions of the antigens.

Inputs (registry names):
  nomenclature_synonyms  name, name_type, species, accessions_verified_locally, wbps_gene_or_module10_locus,
                         convention_adopted, note (one row per name; binding for all labels)
  wording_rules          W1-W9 do-not-write / write-instead rules (footnote: the rules that concern names)
  (label_occurrences, the checklist of retired labels in working documents, is not used: it is not reader content)
Rows in the order of the source (T. solium names, other species, then family names). The source column 'note'
(literature quotations, with p values and retired words) is not printed. Retired words inside the source
text are translated ('isolate' -> 'genotype'); 'TSO45-4B' is always qualified as the name of the 152-aa transcript;
the abbreviation of the earlier family name of Gonzalez et al. 2007 is written out (the table wording check refuses
the abbreviation, consistency_rules section 3 allows it once in the text).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, NS, figio  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_nomenclature"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
COLS = ["name", "name_type", "species", "accessions", "wbps", "convention", "reference", "note"]
LABELS = {"name": "Name", "name_type": "Type of name", "species": "Species", "accessions": "Accessions (checked "
          "against local sequence files)", "wbps": "Position in WBPS19 (gene, locus or contig)",
          "convention": "Convention adopted in this study", "reference": "Primary reference",
          "note": "Scope of the name"}


def text(s) -> str:
    s = str(s)
    s = s.replace("pathogen_TSM_", "").replace("protein_id ", "protein ")
    s = re.sub(r"\s*\(?(?:data|workflow|results)/[^\s);\]]*\)?", "", s)
    s = re.sub(r"TSO45-4B(?![^;]*\b152\b)", "TSO45-4B (name of the 152-aa transcript)", s)
    s = re.sub(r"\bTAF \(Taenia adhesion family\)", "Taenia adhesion family", s)
    s = re.sub(r"\bthe TAF of\b", "the Taenia adhesion family of", s)
    s = re.sub(r"\bTAF\b", "Taenia adhesion family", s)
    return B.retire(s)


def accessions(s):
    s = str(s)
    if s in ("nan", ""):
        return NS
    if s == "accession_not_verified_locally":
        return "not verified against a local sequence file"
    s = re.sub(r"\[verified_locally:[^\]]*\]", "", s)
    s = re.sub(r"\[verified_online_[0-9-]+:[^\]]*\]", " (checked online)", s)
    s = s.replace("[not_verified]", " (not verified against a local sequence file)")
    s = re.sub(r"\[[^\]]*\]", "", s)
    s = re.sub(r"module-10 locus (?:tsol_wbps:)?(L\d+)", r"(\1)", s)
    if s.startswith("a family name has no accession"):
        return NA
    parts = []
    for a in s.split(";"):
        a = a.strip()
        m = re.fullmatch(r"(GenBank|UniProt):([^()]+)\((?:([^,]+),)?([^)]+)\)", a)
        if m:
            src, acc, mol, ln = m.groups()
            inner = f"{mol.replace('_', ' ')}, {ln.strip()}" if mol else ln.strip()
            parts.append(f"{'UniProt ' if src == 'UniProt' else ''}{acc} ({inner})")
        else:
            parts.append(text(re.sub(r"\bGenBank:", "", a)).replace("UniProt:", "UniProt "))
    return "; ".join(parts)


def wbps(s):
    s = str(s)
    if s in ("not_applicable_other_species", "not_applicable_curated_row"):
        return NA
    if s in ("no_alignment_on_disk", "nan", ""):
        return NS
    s = s.replace("tsol_wbps:", "").replace(" -> ", " → ").replace(" | ", "; ")
    return text(s)


def species_and_note(sp: str, note):
    sp = str(sp)
    m = re.fullmatch(r"(.+?) \((.+)\)", sp)
    extra = m.group(2) if m else ""
    sp = m.group(1) if m else sp
    nt = "" if note is None or (isinstance(note, float) and pd.isna(note)) else str(note)
    nt = "; ".join(x for x in (extra, nt) if x)
    return sp, (text(nt) if nt else NA)


def main():
    syn = figio.load("nomenclature_synonyms")
    rules = figio.load("wording_rules")
    rows = []
    for r in syn.itertuples():
        sp, note = species_and_note(r.species, None)     # the source note (literature quotes) is not printed
        rows.append(dict(name=text(r.name), name_type=text(r.name_type), species=sp,
                         accessions=accessions(r.accessions_curated if str(r.accessions_verified_locally).startswith(
                             "see accessions_curated") else r.accessions_verified_locally),
                         wbps=wbps(r.wbps_gene_or_module10_locus),
                         reference=text(r.primary_reference) if pd.notna(r.primary_reference) else NS,
                         convention=text(r.convention_adopted) if pd.notna(r.convention_adopted) else NS, note=note))
    df = B.frame(rows, COLS)
    name_rules = rules[rules["rule_id"].isin(["W5", "W9"])]    # W4 is the convention of the TSO45-4B row
    foot = (
        f"{len(df)} names. Protein names (vaccine antigens) TSOL18, TSOL16A, TSOL16B, TSOL45-1A; gene and transcript "
        "names TSO45-n with the splice-form letter; Tso31 as published. The 18K, 16K, 45W, Tso31 and EG95 types are "
        "the rule-based named types of this study.",
        "Rules for names: " + "; ".join(f"write {text(w.write_instead)} (not: {text(w.do_not_write)})"
                                        for w in name_rules.itertuples()) + ".",
        "aa, amino acids; CDS, coding sequence; nt, nucleotides. Position in WBPS19: alignment of the record's coding "
        "sequence to the WBPS19 assembly and the gene model or locus it falls on.",
    )
    B.write(TID, df, title="Nomenclature: names, synonyms and accessions of the antigens", footnotes=foot,
            column_labels=LABELS, species_columns=("species",))


if __name__ == "__main__":
    figio.main_guard(main, TID)
