"""ts_synteny - Synteny groups with positional evidence and the outgroup intervals.

Numbers behind Fig 2D and Fig S6. Part A: the 149 placed synteny groups (reference interval in T. multiceps; family
types; positional evidence per taeniid genus; genera with positional OAF evidence; anchors). Part B: the tested
outgroup positions (bracketed H. microstoma intervals and the other tested targets): interval, anchors, genes, family
loci, best six-frame hit and verdict. Part C: positions of the M. corti candidate genes.
Inputs: synteny_groups_positional, positional_absence_summary, positional_interval_genes (cross-check of the gene
counts), mcorti_gene_positions, key_numbers_r2_synteny (the count of groups with positional OAF evidence in two
genera is checked against its key).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_synteny"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Synteny groups with positional evidence and the outgroup intervals"


def _where(tag: str) -> str:
    sp = sem.species_entry(tag)
    name = sp.short
    return f"{name} {sem.ASSEMBLY[tag].label}" if tag in sem.ASSEMBLY else name


def _evidence(s) -> str:
    s = str(s)
    if s in ("none", "nan", ""):
        return A.ND
    out = []
    for part in s.split(");"):
        m = re.match(r"(\w+)\((\w+);(\d+)\)?", part.strip())
        if not m:
            raise ValueError(f"unparsed evidence {part!r}")
        out.append(f"{_where(m.group(1))} {m.group(2).replace('_', ' ')}, {m.group(3)} anchors")
    return "; ".join(out)


def _types(s: str) -> str:
    out = []
    for t in str(s).split("+"):
        if t == "noFnIII":
            out.append("no FnIII unit")
        elif t == "OAF_divergent":
            out.append(sem.FAMILY["oaf"].label)
        else:
            out.append(A.type_label(t))
    return "; ".join(dict.fromkeys(out))


def main():
    sg = figio.load("synteny_groups_positional")
    pa = figio.load("positional_absence_summary")
    ig = figio.load("positional_interval_genes")
    mg = figio.load("mcorti_gene_positions")
    kn = figio.load("key_numbers_r2_synteny", dtype=str).set_index("name")["value"]
    n2 = int((sg.n_genera_positional_OAF >= 2).sum())
    A.check(n2 == int(kn["synteny_groups_OAF_in_ge2_genera_positional"]),
            f"groups with positional OAF evidence in two genera: table {n2} vs key "
            f"{kn['synteny_groups_OAF_in_ge2_genera_positional']}")
    base = dict(ref=NA, types=NA, taenia=NA, echino=NA, hyd=NA, ngen=NA, interval=NA, anchors=NA, genes=NA,
                loci=NA, sixframe=NA, verdict=NA)
    rows = []
    for _, r in sg.iterrows():
        ref = re.sub(r"^tmul:", "T. multiceps ", r.ref_interval)
        c, rest = ref.rsplit(":", 1)
        a, b = rest.split("-")
        rows.append(dict(base, part="A. Placed synteny groups", group=r.synteny_group,
                         ref=f"{c}:{A.num(float(a))}{A.EN}{A.num(float(b))}", types=_types(r.group_types),
                         taenia=_evidence(r.Taenia_positional_OAF), echino=_evidence(r.Echinococcus_positional_OAF),
                         hyd=_evidence(r.Hydatigera_positional_OAF), ngen=int(r.n_genera_positional_OAF),
                         anchors=A.integer(r.Taenia_max_shared_anchors_positional_rows, NA)))
    for _, r in pa.iterrows():
        sp = sem.species_entry(r.target).full
        if r.interval_status == "bracketed":
            interval = f"{str(r.contig).replace('pathogen_', '')}:{A.num(r.start)}{A.EN}{A.num(r.end)} ({A.num(r.interval_len / 1e3, 1)} kb)"
            n_in = int((ig.interval == f"{r.contig}:{int(r.start)}-{int(r.end)}").sum()) if "interval" in ig else None
            A.check(n_in is None or n_in == int(r.n_genes_table) or n_in == 0,
                    f"{r.group} {r.target}: interval genes {n_in} vs summary {r.n_genes_table}")
            genes = int(r.n_genes_strictly_inside_non_anchor)
            loci = A.zero_nd(r.n_family_loci_any_class)
            six = (A.ND if float(r.best_interval_6frame_bits) == 0 else
                   f"{A.num(r.best_interval_6frame_bits, 1)} bits ({A.translate(str(r.best_interval_6frame_hit).split(':')[0]).replace('fn3', 'generic FnIII profile')})")
        else:
            interval, genes, loci, six = "no interval: one side lies beyond the contig end", NA, NA, NA
        rows.append(dict(base, part="B. Outgroup positions examined", group=f"{r.group}: {sp}",
                         ref=" and ".join(x.replace("tmul:", "T. multiceps array ") for x in str(r.reference_arrays).split(";")),
                         taenia=_evidence(r.taeniid_positional_rows) if "tmul" in str(r.taeniid_positional_rows) else NA,
                         interval=interval, anchors=str(r.anchors_left_right).replace("/", " left, ") + " right",
                         genes=genes, loci=loci, sixframe=six,
                         verdict=A.translate(re.sub(r"\s*\(.*?\)", "", str(r.verdict))).replace("tested", "examined")))
    for _, r in mg.iterrows():
        rows.append(dict(base, part="C. Mesocestoides corti candidate genes", group=r.gene,
                         ref=r.tmul_position.replace("not_found", "not found").replace("LG", "T. multiceps LG")
                         if r.tmul_position != "not_found" else "not found",
                         anchors=int(r.tmul_n_anchors), verdict=A.translate(str(r.position_class)).replace("tested", "examined")))
    df = A.frame(rows, ["part", "group", "ref", "types", "taenia", "echino", "hyd", "ngen", "interval", "anchors",
                        "genes", "loci", "sixframe", "verdict"])
    labels = {"part": "Part", "group": "Synteny group, examined position or gene",
              "ref": "Reference interval or position", "types": "Family types in the group",
              "taenia": "Positional OAF evidence, Taenia (Part B: all taeniid assemblies)", "echino": "Positional OAF evidence, Echinococcus",
              "hyd": "Positional OAF evidence, Hydatigera", "ngen": "Genera with positional OAF evidence (n)",
              "interval": "Outgroup interval", "anchors": "Anchor genes (n)",
              "genes": "Genes inside the interval, anchors excluded (n)", "loci": "Family loci in the interval (n)",
              "sixframe": "Best six-frame hit in the interval", "verdict": "Verdict"}
    foot = (
        f"{A.num(len(sg))} synteny groups are placed on the T. multiceps reference; {A.num(n2)} of them have "
        "positional OAF evidence in two genera (Taenia and Echinococcus): two, not three.",
        "Positional evidence: the group's array sits between anchor genes shared with the reference array "
        "('strong', 'moderate'); 'inherited' and 'projection only' rows are not positional. Part B: the outgroup "
        "interval is the stretch between the outermost anchor genes on both sides; genes, family loci and a "
        "six-frame translated search of the interval are reported.",
        "OAF, FnIII-like oncosphere-antigen family; kb, kilobases.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, identifier_columns=("ref",))


if __name__ == "__main__":
    figio.main_guard(main, TID)
