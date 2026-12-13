"""ts_absence - Species in which no member was called, with data level and best candidate.

The 'not detected' statement species by species. Rows: the 12 non-taeniid species of consistency_rules section 1
(rows 12-19, 22, 23, 27, 28) in canonical order, then the extra Taenia genomes (presence expected; T. hydatigena
without totals, ruling S1-17).
Inputs: absence_statement (results/antigen_family/absence_statement_by_species.tsv), dcan_contamination
(results/conservation/dcaninum_contamination/dcan_contamination_summary.tsv: the contaminant contigs removed before
counting in D. caninum), mcorti_candidates (the M. corti units 'undecided by sequence and by predicted structure').
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_absence"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Species in which no member was called, with data level and best candidate"


def _sum_counts(v):
    if A.missing(v):
        return None
    return sum(float(x.split(":")[-1]) for x in str(v).split(";"))


def _cand(s: str) -> str:
    s = str(s)
    m = re.search(r"([^|:/ ]+)[ /](\d+)-(\d+)$", s)
    if not m:
        raise ValueError(f"unparsed candidate {s!r}")
    head = s[:m.start(2) - 1]
    parts = [p for p in re.split(r"[|: ]", head) if p]
    ident = parts[-1]
    kind = "locus " if s.startswith("dcan:") else ""
    return f"{kind}{ident}, residues {m.group(2)}{A.EN}{m.group(3)}"


def _pct(x: str) -> str:
    return A.num(100 * float(x), 1)


def _recall(s) -> str:
    if A.missing(s):
        return NA
    s = str(s)
    m = re.match(r"<= ([\d.]+) \(upper bound: deeper split\)", s)
    if m:
        return f"at most {_pct(m.group(1))} % (split deeper than Taeniidae to Hymenolepididae)"
    m = re.match(r"([\d.]+) \(IQR ([\d.]+)-([\d.]+)\)(?:; by type: (.*))?", s)
    if not m:
        raise ValueError(f"unparsed recall statement {s!r}")
    out = f"{_pct(m.group(1))} % (inter-quartile range of rates {_pct(m.group(2))}{A.EN}{_pct(m.group(3))} %)"
    if m.group(4):
        parts = []
        for p in m.group(4).split(";"):
            t, v = p.strip().rsplit(" ", 1)
            lab = "/".join(re.sub(r"_d\d$", "", x) for x in t.split("+")) + " type"
            parts.append(f"{A.translate(lab)} {A.num(100 * float(v))} %")
        out += "; by type: " + ", ".join(parts)
    return out


def _distance(s) -> str:
    s = str(s)
    m = re.match(r"([\d.]+) \(IQR ([\d.]+)-([\d.]+)\)( \[Tae-Hym used as proxy\])?", s)
    if m:
        return (f"{m.group(1)} (inter-quartile range of rates {m.group(2)}{A.EN}{m.group(3)})" +
                ("; Taeniidae to Hymenolepididae value used" if m.group(4) else ""))
    s = re.sub(r"^[\w-]+: ", "", s).replace("Taeniidae-Hymenolepididae", "Taeniidae to Hymenolepididae")
    return A.translate(s)


def main():
    ab = figio.load("absence_statement").set_index("tag")
    dc = figio.load("dcan_contamination")
    mc = figio.load("mcorti_candidates")
    flag = dc[(dc.metric == "contigs") & (dc.contig_class == "flagged_tmul_derived")].iloc[0]
    dcan_mark = (f"after removal of {A.num(flag.n)} contigs ({A.num(flag.total / 1e6, 1)} Mb) of T. multiceps "
                 "sequence")
    order = list(sem.OTHER_TWELVE) + [k for k in ("tpis", "thyd", "tcra") if k in ab.index]
    order = sorted(order, key=lambda k: (k not in sem.OTHER_TWELVE, sem.SPECIES[k].order))
    rows = []
    for k in order:
        r = ab.loc[k]
        sp = sem.SPECIES[k]
        hide = "no totals shown" in sp.note
        taeniid = k not in sem.OTHER_TWELVE

        def cnt(v):
            s = _sum_counts(v)
            if s is None:
                return NA
            if hide:
                return "detected" if s > 0 else A.ND
            return A.zero_nd(s)
        has_cand = not A.missing(r.best_OAF_like_candidate)
        note = []
        if k == "dcan":
            note.append(dcan_mark)
        elif str(r.contamination_note).startswith("screened"):
            note.append(A.translate(r.contamination_note).replace(">=", "≥"))
        elif str(r.contamination_note) == "not screened":
            note.append("not screened for taeniid contamination")
        if k == "mcor":
            note.append(f"{A.num(mc.unit_id.nunique())} sub-threshold units in {A.num(mc.gene_id.nunique())} gene "
                        "models: undecided by sequence and by predicted structure ({ref:ts_structure})")
        if hide:
            note.append("genome search only; totals not shown")
        asm = str(r.assembly)
        if not A.missing(r.assembly_n50):
            asm += f"; N50 {A.num(r.assembly_n50 / 1e3, 1)} kb"
        rows.append(dict(species=sp.full, family=str(r.family_order), level=r.data_level.replace("+", " and "),
                         assembly=asm, oaf=cnt(r.n_OAF_genes) if r.annotated else NA,
                         onca=cnt(r.n_oncA_like_genes) if r.annotated else NA,
                         loci_oaf=cnt(r.n_OAF_loci) if not A.missing(r.n_OAF_loci) else NA,
                         loci_onca=cnt(r.n_oncA_like_loci) if not A.missing(r.n_oncA_like_loci) else NA,
                         cand=_cand(r.best_OAF_like_candidate)
                         if has_cand else (NA if taeniid else A.ND),
                         cand_oaf=A.fx(r.best_candidate_OAF_bits, 1, NA if taeniid else A.ND),
                         cand_other=(f"{A.num(r.best_candidate_generic_bits, 1)} ("
                                     f"{A.type_label(r.best_candidate_class)})") if has_cand else NA,
                         dist=_distance(r.expected_orthologue_distance), recall=_recall(r.predicted_recall_frozen_rule),
                         note="; ".join(note) if note else NA))
    df = A.frame(rows, ["species", "family", "level", "assembly", "oaf", "onca", "loci_oaf", "loci_onca", "cand",
                        "cand_oaf", "cand_other", "dist", "recall", "note"])
    labels = {"species": "Species", "family": "Family (order)", "level": "Data level", "assembly": "Assembly",
              "oaf": "OAF gene models (n)", "onca": "oncA-like gene models (n)", "loci_oaf": "OAF loci (n)",
              "loci_onca": "oncA-like loci (n)", "cand": "Best OAF-like unit (gene, residues)",
              "cand_oaf": "Its OAF score (bits)", "cand_other": "Its best other score (bits, class)",
              "dist": "Expected orthologue divergence (substitutions per site)",
              "recall": "Predicted recall of the rule used in this study", "note": "Note"}
    foot = (
        "No OAF gene model or locus was called in the 12 non-taeniid species ('0 (not detected)'); this does not "
        "show that the family is missing: the rule recovers few homologues diverged at the family's rate ({ref:ts_recall}). "
        "The Taenia genomes at the end are searched for comparison (presence expected).",
        "Best OAF-like unit: the unit with the highest OAF score in the species; membership needs at least 32 bits "
        "and a margin of 10 bits over every other class. Predicted recall: point value with the inter-quartile range "
        "of rates (not a confidence interval).",
        "OAF, FnIII-like oncosphere-antigen family; N50, length such that sequences of at least this length hold "
        "half of the assembly.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, species_columns=("species",),
            number_formats=A.numeric_formats(df))


if __name__ == "__main__":
    figio.main_guard(main, TID)
