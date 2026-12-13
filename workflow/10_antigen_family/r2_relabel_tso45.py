#!/usr/bin/env python3
"""Final integration (freeze 2), task B4: remove the misused label 'TSO45-4B' from the CURRENT module-10 outputs.

Why a relabel and not a re-run: module 10 is never re-run as a whole (REGENERATE.md); after
reviews/round2/implementation/wp2d_parts/patches/module10_tso45_labels.patch the three label-writing scripts
(08_curate_tsol.py, 47_phylogeny_r1_units_final.py, fig_maps.py) no longer write the label, but re-running them would
re-run curation / phylogeny steps (IQ-TREE) or rename phylogeny tip identifiers. This script edits ONLY the label cells
listed in RULES (exact old value -> new value, per file and column), and records every changed cell and the md5 of each
file before / after.

Naming rule (module 11, intlib.TSO45_4B_CORRECT; team_reproducibility.md section 9): the name 'TSO45-4B' belongs to the
152-aa B-type transcript AF267119 (UniProt Q9BKD7). The gene record AF267124 (UniProt Q9BKD3; GenBank title
'TSO45-4B (TSO45-4) gene', 252-aa two-FnIII CDS) is 'TSO45-4 gene'; WBPS TsM_001089500 / locus L011 and its
counterparts in the other assemblies are 'TSO45-4-type'. OPEN OWNER QUESTION: which published record keeps the name
TSO45-4B (module 11's rule: AF267119; an earlier brief: Q9BKD7 / AF267124).
  * labels made by this study (figure / tree / curation labels) take the label the patched scripts now write
    ('TSO45-4-type', 'TSO45-4 (AF267124 CDS)', 'TSO45-4(gene record AF267124)');
  * verbatim database names (UniProt protein name, GenBank CDS product) are KEPT and qualified with the record they
    belong to (no database name is rewritten);
  * free text (SUMMARY.md, key definitions) names the record.
Identifiers are NOT changed: the phylogeny tip ids 'PUB_TSO45-4B_AF267124.1_cds1_d1/_d2' are keys shared with the
IQ-TREE outputs, alignments and caches under data/ (never re-run); they name the AF267124 record (GenBank title).

Usage: python -B workflow/10_antigen_family/r2_relabel_tso45.py [--check]
  default  applies the rules; writes results/antigen_family/superseded_r2_labels/r2_relabel_tso45_cells.tsv (one row
           per changed cell, old and new value) and r2_relabel_tso45_files.tsv (file, md5 before / after, cells changed). A second run finds every new value in
           place, changes nothing and leaves both logs untouched (identical bytes).
  --check  exit 1 if any rule's old value is still present.
Exit 1 also when a rule matches neither its old nor its new value (the file moved on: review the rule).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
AF = REPO / "results/antigen_family"
# the logs quote the retired label (old values): kept under a superseded* directory (exempt from the retired-label check)
LOGDIR = AF / "superseded_r2_labels"
CELLS = LOGDIR / "r2_relabel_tso45_cells.tsv"
FILES = LOGDIR / "r2_relabel_tso45_files.tsv"

GENE_REC = "TSO45-4 gene record AF267124 (GenBank title 'TSO45-4B (TSO45-4) gene')"
UNI_Q9BKD3 = "TSO45-4B [UniProt name of Q9BKD3 = TSO45-4 gene record AF267124, GenBank title 'TSO45-4B (TSO45-4) gene']"
UNI_Q9BKD7 = "Activated oncosphere TSO45-4B [UniProt name of Q9BKD7 = the 152-aa transcript AF267119]"
PUB_LABEL = "TSO45-4 (AF267124 CDS)"            # 47_phylogeny_r1_units_final.py after the patch
CUR_LABEL = "T. solium cDNA TSO45-4(gene record AF267124) (Q9BKD3)"   # 08_curate_tsol.py after the patch

# (file relative to the repository, kind, column, key column, key value or None, old, new)
#   kind 'tsv': the cell in `column` of rows whose `key column` equals key (None = any row)
#   kind 'gff': attribute value inside column 9 (exact substring of that column)
#   kind 'text': an exact substring of one line
RULES = [
    ("results/antigen_family/family_loci.tsv", "tsv", "model_basis", None, None,
     "T. solium cDNA TSO45-4B(gene) (Q9BKD3)", CUR_LABEL),
    ("results/antigen_family/tsol_curated.gff3", "gff", "attributes", None, None,
     "basis=T. solium cDNA TSO45-4B(gene) (Q9BKD3)", "basis=" + CUR_LABEL),
    ("results/antigen_family/family_seed_set.tsv", "tsv", "protein_name", "accession", "Q9BKD3", "TSO45-4B", UNI_Q9BKD3),
    ("results/antigen_family/family_seed_set.tsv", "tsv", "protein_name", "accession", "Q9BKD7",
     "Activated oncosphere TSO45-4B", UNI_Q9BKD7),
    ("results/antigen_family/fn3_units.tsv", "tsv", "ref_name", "protein", "ref_genbank|AF267124.1_cds1|AF267124.1_cds1",
     "TSO45-4B", GENE_REC),
    ("results/antigen_family/fn3_units.tsv", "tsv", "ref_name", "protein", "ref_uniprot|Q9BKD3|Q9BKD3", "TSO45-4B", UNI_Q9BKD3),
    ("results/antigen_family/fn3_units.tsv", "tsv", "ref_name", "protein", "ref_uniprot|Q9BKD7|Q9BKD7",
     "Activated oncosphere TSO45-4B", UNI_Q9BKD7),
    ("results/antigen_family/isolate_variation.tsv", "tsv", "compared", None, None, "AF267124.1 TSO45-4B",
     "AF267124.1 " + GENE_REC),
    ("results/antigen_family/figB_tracks_data.tsv", "tsv", "label", None, None, "TSO45-4B", "TSO45-4-type"),
    ("results/antigen_family/figB_tracks_data.tsv", "tsv", "label", None, None, "TSO45-4B (edge)", "TSO45-4-type (edge)"),
    ("results/antigen_family/phylogeny_r1_tips.tsv", "tsv", "labels", None, None, "TSO45-4B d1", PUB_LABEL + " d1"),
    ("results/antigen_family/phylogeny_r1_tips.tsv", "tsv", "labels", None, None, "TSO45-4B d2", PUB_LABEL + " d2"),
    ("results/antigen_family/phylogeny_r1_tree_figure_data.tsv", "tsv", "label", None, None, "TSO45-4B d1 x5",
     PUB_LABEL + " d1 x5"),
    ("results/antigen_family/phylogeny_r1_tree_figure_data.tsv", "tsv", "label", None, None, "TSO45-4B d2 x4",
     PUB_LABEL + " d2 x4"),
    ("results/antigen_family/r2_key_numbers.tsv", "tsv", "definition", "name", "stable_named_45W_d2_tips",
     "S001, 45W second units (To45W, TSA-9, TSO45-1A, TSO45-4B + Taenia units): tips (min SH-aLRT 98.0 / UFBoot 99)",
     "S001, 45W second units (To45W, TSA-9, TSO45-1A, TSO45-4 gene AF267124 + Taenia units): tips (min SH-aLRT 98.0 / UFBoot 99)"),
    ("results/antigen_family/SUMMARY.md", "text", None, None, None,
     "  TSA-9, TSO45-1A and TSO45-4B; min 98.0 / 99)", "  TSA-9, TSO45-1A and the TSO45-4 gene AF267124; min 98.0 / 99)"),
]


def md5b(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def split_lines(data: str):
    return data.split("\n")


def apply_rule(lines, header, rule):
    """returns list of (line_no, column, old, new) and the edited lines; counts of old / new matches"""
    rel, kind, col, kcol, kval, old, new = rule
    changes, n_old, n_new = [], 0, 0
    if kind == "text":
        for i, ln in enumerate(lines):
            if old in ln and new not in ln:
                lines[i] = ln.replace(old, new)
                changes.append((i + 1, "line", old, new))
                n_old += 1
            elif new in ln:
                n_new += 1
        return changes, n_old, n_new
    if kind == "gff":
        for i, ln in enumerate(lines):
            if ln.startswith("#") or not ln:
                continue
            f = ln.split("\t")
            if len(f) == 9 and old in f[8].split(";"):
                f[8] = ";".join(new if a == old else a for a in f[8].split(";"))
                lines[i] = "\t".join(f)
                changes.append((i + 1, "attributes", old, new))
                n_old += 1
            elif len(f) == 9 and new in f[8].split(";"):
                n_new += 1
        return changes, n_old, n_new
    ci = header.index(col)
    ki = header.index(kcol) if kcol else None
    for i, ln in enumerate(lines[1:], start=1):
        if not ln:
            continue
        f = ln.split("\t")
        if ki is not None and f[ki] != kval:
            continue
        if f[ci] == old:
            f[ci] = new
            lines[i] = "\t".join(f)
            changes.append((i + 1, col, old, new))
            n_old += 1
        elif f[ci] == new:
            n_new += 1
    return changes, n_old, n_new


def write_tsv(path, header, rows):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    w.writerow(header)
    w.writerows(rows)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(buf.getvalue())
    tmp.replace(path)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if an old label is still present; change nothing")
    a = ap.parse_args(argv)
    files = sorted({r[0] for r in RULES}, key=[r[0] for r in RULES].index)
    cell_rows, file_rows, problems, pending, to_write = [], [], [], 0, []
    for rel in files:
        p = REPO / rel
        raw = p.read_bytes()
        text = raw.decode("utf-8")
        lines = split_lines(text)
        header = lines[0].split("\t")
        n_changed = 0
        for rule in [r for r in RULES if r[0] == rel]:
            changes, n_old, n_new = apply_rule(lines, header, rule)
            if n_old == 0 and n_new == 0:
                problems.append(f"{rel}: rule {rule[5]!r} -> {rule[6]!r} matches neither value")
            pending += n_old
            n_changed += len(changes)
            cell_rows += [(rel, ln, col, old, new) for ln, col, old, new in changes]
        new_bytes = "\n".join(lines).encode("utf-8")
        file_rows.append((rel, md5b(raw), md5b(new_bytes), n_changed))
        if n_changed:
            to_write.append((p, new_bytes))
    if problems:
        print("r2_relabel_tso45: " + "\n  ".join(problems), file=sys.stderr)
        return 1
    if a.check:
        print(f"r2_relabel_tso45 --check: {pending} old label cell(s) still present")
        return 1 if pending else 0
    for p, new_bytes in to_write:           # only after every rule of every file has been checked
        tmp = p.with_name("." + p.name + ".relabel.tmp")
        tmp.write_bytes(new_bytes)
        tmp.replace(p)
    if pending:
        LOGDIR.mkdir(parents=True, exist_ok=True)
        write_tsv(CELLS, ["file", "line", "column", "old_value", "new_value"], cell_rows)
        write_tsv(FILES, ["file", "md5_before", "md5_after", "cells_changed"], file_rows)
        print(f"r2_relabel_tso45: {pending} cell(s) relabelled in {sum(1 for r in file_rows if r[3])} file(s); "
              f"log {CELLS.relative_to(REPO)}, {FILES.relative_to(REPO)}")
    else:
        print("r2_relabel_tso45: nothing to change (every rule already applied); logs untouched")
    return 0


if __name__ == "__main__":
    sys.exit(main())
