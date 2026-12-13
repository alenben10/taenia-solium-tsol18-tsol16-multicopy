"""ts_boundary - Boundary of the family: sensitivity band and held-out specificity.

Replaces 'zero false positives'. One table in five parts (column 'Part'):
  A  held-out specificity: false OAF calls / units tested with the upper 95 % binomial bound, per held-out set
     (non-cestode species left out one at a time, random halves, the five outgroup gene sets never used, cestode
     gene sets outside the Taeniidae)                                       <- heldout_specificity
  B  leave-one-unit-out: join levels of the first non-cestode and non-taeniid cestode unit after successive removal
     of the bridging units, and the summary of the single-unit removals      <- boundary_leave_one_out
  C  join levels and largest cluster by linkage method                       <- boundary_linkage
  D  floor x margin grid per gene set: OAF gene models at the frozen point (floor 32 bits, margin 10 bits), range over
     the core band and over the whole grid; gene models robust over the band <- boundary_grid, boundary_member_robustness
Species in canonical order; gene sets by tag sub-row.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _tablesA as A  # noqa: E402
from _tablesA import NA, NS, figio, sem  # noqa: E402
import tablelib  # noqa: E402

KEY = "ts_boundary"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv

TITLE = "Boundary of the family: sensitivity band and held-out specificity"
PART_A = {"i_leave_one_noncestode_species_out": "A. Held-out specificity: one non-cestode species left out",
          "ii_random_half_holdout_canonical_split": "A. Held-out specificity: random half held out",
          "ii_random_half_holdout_200_splits": "A. Held-out specificity: random half held out",
          "iii_outgroup_gene_sets_never_used": "A. Held-out specificity: gene sets never used",
          "iv_cestode_outside_Taeniidae_frozen": "A. Cestode gene sets outside the Taeniidae"}


def _set_name(s: str) -> str:
    s = str(s)
    m = re.match(r"^([a-z_]+) \(([^;)]+)(;[^)]*)?\)$", s)
    if m:
        try:
            sp = sem.species_entry(m.group(1))
            extra = m.group(3)[1:].strip() if m.group(3) else ""
            return sp.full + (f" ({extra})" if extra else "")
        except KeyError:
            pass
    s = re.sub(r"\b(hmic|mcor|ssol|dcan|hdim|hnan|mexp) (\d+)", lambda m: f"{sem.species_entry(m.group(1)).full} "
               f"{m.group(2)}", s)
    s = s.replace("hmic/mcor generic half", "Hymenolepis microstoma and Mesocestoides corti generic FnIII half")
    return A.translate(s)


def _unit(u: str) -> str:
    tag, gene = str(u).split("|")[:2]
    rng = str(u).split("/")[-1]
    try:
        name = sem.species_entry(tag).full
    except KeyError:
        name = {"ref_genbank": "published GenBank record", "ref_uniprot": "published UniProt record"}.get(tag, tag)
    return f"{name} {gene} (residues {rng.replace('-', A.EN)})"


def main():
    ho = figio.load("heldout_specificity")
    lo = figio.load("boundary_leave_one_out")
    lk = figio.load("boundary_linkage")
    grid = figio.load("boundary_grid")
    rob = figio.load("boundary_member_robustness")
    base = dict(units=NA, calls=NA, upper=NA, floor=NA, j_nc=NA, j_ntc=NA, models=NA, robust=NA, note=NA)
    rows = []

    # A held-out specificity
    for _, r in ho.iterrows():
        d = dict(base, part=PART_A[r.analysis], item=_set_name(r.held_out_set))
        nu = str(r.n_units)
        if nu.isdigit():
            d["units"] = int(nu)
            d["calls"] = f"{A.num(float(r.n_OAF_calls))}/{A.num(float(nu))}"
            d["upper"] = A.Fx(100 * float(r.upper95), 2)
        else:
            d["units"] = A.translate(nu)
            d["calls"] = A.translate(str(r.n_OAF_calls))
            d["upper"] = NA
        d["floor"] = re.sub(r"(\d)-(\d)", "\\1\u2013\\2", str(r.floor_used).replace(";", ", ").replace(":", ": ").replace(",  ", ", "))
        # negative margins carry the typographic minus (U+2212), as tablelib prints numbers
        d["note"] = re.sub(r"(?<=\s)-(?=\d)", "\u2212", A.translate(str(r.note))) if not A.missing(r.note) else NA
        rows.append(d)

    # B leave-one-unit-out
    steps = lo[lo.analysis.str.startswith("successive_removal_step")].sort_values("analysis")
    prev = set()
    for _, r in steps.iterrows():
        rem = [u for u in str(r.removed_units).split(";") if u and u != "none"]
        new = [u for u in rem if u not in prev]
        prev = set(rem)
        k = r.analysis.rsplit("step", 1)[1]
        rows.append(dict(base, part="B. Successive removal of the bridging unit", item=f"step {k}" + (
            f": removed {', '.join(_unit(u) for u in new)}" if new else ": no unit removed"),
            j_nc=A.Fx(r.L_noncestode_bits, 2), j_ntc=A.Fx(r.L_nontaeniid_cestode_bits, 2),
            note=f"first unit outside: {_unit(r.first_noncestode_unit)} (non-cestode); "
                 f"{_unit(r.first_nontaeniid_cestode_unit)} (non-taeniid cestode)"))
    single = lo[lo.analysis == "leave_one_unit_out"]
    n_ch = int(single.changes_L_noncestode.astype(str).eq("True").sum())
    rows.append(dict(base, part="B. Single units left out", item=f"each of {A.num(len(single))} units of the join "
                     "path left out once", units=len(single),
                     j_nc=(A.Fx(single.L_noncestode_bits.min(), 2), A.Fx(single.L_noncestode_bits.max(), 2)),
                     j_ntc=(A.Fx(single.L_nontaeniid_cestode_bits.min(), 2),
                            A.Fx(single.L_nontaeniid_cestode_bits.max(), 2)),
                     note=f"join level changed in {A.num(n_ch)} of {A.num(len(single))} removals"))

    # C linkage
    for _, r in lk.iterrows():
        m = str(r.method).replace("_", " ").replace("mcl I", "MCL inflation ")
        cs = "clusters without non-cestode units" if r.cluster_set.startswith("outgroup_free") else "all clusters"
        lev = re.sub(r";?\s*\d+_\w+\.py partition", "", str(r.level_or_partition))
        rows.append(dict(base, part="C. Linkage methods", item=f"{m}; {cs}: {A.translate(lev)}",
                         units=A.integer(r.largest_cluster_units),
                         j_nc=A.fx(r.first_noncestode_join_bits, 2, NA), j_ntc=A.fx(r.first_nontaeniid_cestode_join_bits,
                                                                                    2, NA)))

    # D grid and robustness
    for tag in sorted(grid.tag.unique(), key=A.row_key):
        g = grid[grid.tag == tag]
        fp = g[g.frozen_point.astype(str) == "True"].n_OAF_genes
        core = g[g.core_band.astype(str) == "True"].n_OAF_genes
        rb = rob[rob.tag == tag].robustness_class.value_counts()
        rtxt = "; ".join(f"{k.replace('_', ' ')} {A.num(v)}" for k, v in rb.items()) if len(rb) else A.ND
        name = A.species_name(tag) + (f", {A.subrow_label(tag)}" if tag in A.SUBROW_ORDER or tag.startswith("hdim")
                                      else "")
        rows.append(dict(base, part="D. Floor and margin grid", item=name,
                         models=(f"{A.num(int(fp.iloc[0]))} (core band {A.num(core.min())}{A.EN}{A.num(core.max())}; "
                                 f"grid {A.num(g.n_OAF_genes.min())}{A.EN}{A.num(g.n_OAF_genes.max())})"),
                         robust=rtxt))
    cols = ["part", "item", "units", "calls", "upper", "floor", "j_nc", "j_ntc", "models", "robust", "note"]
    df = A.frame(rows, cols)
    cb = grid[grid.core_band.astype(str) == "True"]
    labels = {"part": "Part", "item": "Held-out set, step, method or gene set", "units": "Units scored (n)",
              "calls": "False OAF calls / units", "upper": "Upper 95 % binomial bound (%)",
              "floor": "Floor used (bits)", "j_nc": "Join level of the first non-cestode unit (bits)",
              "j_ntc": "Join level of the first non-taeniid cestode unit (bits)",
              "models": "OAF gene models at floor 32, margin 10 (range)", "robust": "Gene models by robustness over "
              "the grid (n)", "note": "Note"}
    foot = (
        "Part A: every unit of the held-out set is scored with the rule used in this study after the set is removed from the "
        "graph and the reference; upper bound: one-sided 95 % binomial (Clopper-Pearson) bound on the call rate. "
        "Calls outside the Taeniidae are not provably false; they are shown as calls.",
        "Parts B and C: single-linkage join level (bits) at which the first unit of a non-cestode species, or of a "
        "cestode outside the Taeniidae, joins the cluster of the published reference units; ranges are over the "
        "single-unit removals.",
        f"Part D: OAF gene models over floors {A.num(grid.floor_bits.min())}{A.EN}{A.num(grid.floor_bits.max())} bits "
        f"and margins {A.num(grid.margin_bits.min())}{A.EN}{A.num(grid.margin_bits.max())} bits; core band: floors "
        f"{A.num(cb.floor_bits.min())}{A.EN}{A.num(cb.floor_bits.max())} bits and margins {A.num(cb.margin_bits.min())}"
        f"{A.EN}{A.num(cb.margin_bits.max())} bits. The rule is not re-tuned; the boundary is reported as this band. "
        "Robust: called at every core-band point; boundary: lost at some core-band point.",
        "MCL, Markov clustering; OAF, FnIII-like oncosphere-antigen family; UPGMA, average linkage.",
    )
    A.write(TID, df, title=TITLE, footnotes=foot, column_labels=labels, number_formats=A.numeric_formats(df),
            printed="all")   # a key evidential table: printed in full although it has more than 60 rows


if __name__ == "__main__":
    figio.main_guard(main, TID)
