#!/usr/bin/env python3
"""C2 / R1-10: genome-wide 'share of copies in large families' control.

UNIT LEVELS (stated everywhere in the outputs, column `level`):
  N7_Taeniidae_HOG  OrthoFinder 3.2 phylogenetic hierarchical orthogroups at node N7 (= Taeniidae;
                    Phylogenetic_Hierarchical_Orthogroups/N7.tsv). PRIMARY level for the taeniid comparison.
  root_OG           root-level hierarchical orthogroups (Orthogroups/Orthogroups.tsv = results/orthology/
                    hog_counts.tsv); used to reproduce the reviewer's check (>= 56 taeniid copies, n = 86).
  root_OG_flatworms11  root OGs counted over the 11 flatworm gene sets without M. lignano (7 taeniids + hmic,
                    mcor, sman, smed); gives the per-species relative yields used to normalise counts in C3.
For every unit: copies per species, total, size bin, per-species share (copies / total), TE flags.
SIZE BINS on total copies over the species of the level: 2-6, 7-13, 14-27, 28-55, >=56, plus the baseline
'single_copy_all7' (exactly one copy in every species of the level; share = 1/k by construction).
Per bin and species: n units, median and IQR of the per-unit share, pooled share (sum of the species' copies /
sum of all copies) and relative yield (= pooled share x k; 1 = parity). Three TE filters: all units,
excl_TE (units with any member carrying a TE Pfam domain removed; te_pfam_accessions.tsv), excl_TE_and_suspect
(also te_suspect_no_domain: >= 80 % of members without any Pfam-GA domain AND >= 56 taeniid copies).

FOCAL FAMILIES (large_family_share_focal_families.tsv): the OAF as a whole (all member genes of
the frozen membership, --membership), the oncA-like group as a whole (same source), each N7 HOG and each root OG holding >= 1 OAF or
oncA-like member, each host-interface panel family (--panel-membership, when agent A's table exists), and the
reviewer-named host-interface Pfam families (Pfam-GA gene counts: tetraspanin, 8-kDa Taeniidae antigen,
Kunitz, cathepsin L/C1, CAP). For each, the observed share per taeniid species is compared with the shares in
the k = 50 reference units nearest in log(total taeniid copies) (reference = N7 HOGs excluding TE-derived
HOGs and HOGs holding OAF / oncA-like members; sensitivity: all N7 HOGs; root OGs for the root-OG units):
percentile of the observed share among the matched units (mid-rank), ratio observed / matched median share,
ratio observed / matched pooled share ('family size as a ratio to the species' share in size-matched
orthogroups') and the expected copy number (matched pooled share x family total).
Caveat: shares measure assembled, annotated copies: collapsed arrays, split models and haplotigs all act here;
there is no read-depth correction (another team does that).
"""
import argparse
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import screenlib as sl  # noqa: E402

K_MATCH = 50
FLAT11 = sl.TAENIIDAE + sl.REF_FLATWORMS


def read_units(path, species, unit_col):
    d = pd.read_csv(path, sep="\t", dtype=str)
    d = d.rename(columns={c: c.replace(".fa", "") for c in d.columns})
    members = {}
    for r in d.itertuples(index=False):
        rr = r._asdict()
        ms = []
        for s in sl.SPECIES:
            for x in sl.split_ids(rr.get(s)):
                ms.append((s, x.split("|", 1)[1]))
        members[rr[unit_col]] = (rr.get("OG", rr[unit_col]), ms)
    return members


def unit_table(members, level, species, pfam, te_flag, oaf, onc, panel_genes):
    rows = []
    for u, (og, ms) in members.items():
        cnt = defaultdict(int)
        for t, _ in ms:
            cnt[t] += 1
        tot_t = sum(cnt[s] for s in sl.TAENIIDAE)
        n = len(ms)
        n_te = sum(sl.te_flag_gene(pfam.get(m, ()), te_flag) for m in ms)
        n_nodom = sum(1 for m in ms if not pfam.get(m))
        row = dict(level=level, unit=u, root_og=og, **{f"n_{s}": cnt[s] for s in species})
        row["total"] = sum(cnt[s] for s in species)
        row["total_taeniid"] = tot_t
        row["n_members_all_species"] = n
        row["n_te_members"] = n_te
        row["te_member_frac"] = n_te / n if n else 0.0
        row["te_derived"] = int(sl.te_flag_unit([n_te > 0]))
        row["frac_members_no_pfam"] = n_nodom / n if n else 0.0
        row["te_suspect_no_domain"] = int(sl.te_suspect_no_domain(n, n_nodom, tot_t))
        row["n_oaf_members"] = sum(1 for m in ms if m in oaf)
        row["n_oncA_like_members"] = sum(1 for m in ms if m in onc)
        row["panel_families"] = ";".join(sorted({f for m in ms for f in panel_genes.get(m, ())}))
        rows.append(row)
    d = pd.DataFrame(rows)
    cc = d[[f"n_{s}" for s in species]]
    single = (cc == 1).all(axis=1)
    d["size_bin"] = [sl.BASELINE_BIN if s else sl.size_bin(t) for s, t in zip(single, d.total)]
    for s in species:
        d[f"share_{s}"] = cc[f"n_{s}"] / d.total.where(d.total > 0)
    return d


def bins_long(d, level, species):
    out = []
    filters = {"all": np.ones(len(d), bool), "excl_TE": (d.te_derived == 0).values,
               "excl_TE_and_suspect": ((d.te_derived == 0) & (d.te_suspect_no_domain == 0)).values}
    for fname, m in filters.items():
        x = d[m & (d.size_bin != "").values]
        bs = sl.bin_summary(x[[f"n_{s}" for s in species]].rename(columns=lambda c: c[2:]), x.size_bin)
        bs.insert(0, "te_filter", fname)
        bs.insert(0, "level", level)
        out.append(bs)
    r = pd.concat(out, ignore_index=True)
    order = {b: i for i, b in enumerate([sl.BASELINE_BIN] + [b for b, _, _ in sl.SIZE_BINS])}
    r["_o"] = r.size_bin.map(order)
    r["_s"] = r.species.map({s: i for i, s in enumerate(species)})
    r = r.sort_values(["level", "te_filter", "_o", "_s"]).drop(columns=["_o", "_s"])
    r.insert(r.columns.get_loc("species") + 1, "species_name", r.species.map(sl.LABEL))
    return r


def focal_rows(name, kind, unit, counts, ref, ref_name, extra=None):
    res, win = sl.size_matched_expectation(counts, ref, k=K_MATCH)
    res.insert(0, "reference", ref_name)
    res.insert(0, "unit", unit)
    res.insert(0, "focal_kind", kind)
    res.insert(0, "focal_family", name)
    for k, v in win.items():
        res[k] = v
    res["species_name"] = res.species.map(sl.LABEL)
    for k, v in (extra or {}).items():
        res[k] = v
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--membership", default=sl.DEFAULT_MEMBERSHIP, choices=sl.MEMBERSHIP_VERSIONS,
                    help="family membership version (frozen loader; round0 = named baseline)")
    ap.add_argument("--panel-membership", default=str(sl.DEFAULT_PANEL))
    ap.add_argument("--outdir", default=str(sl.RES))
    ap.add_argument("--focal-only-suffix", default="",
                    help="membership sensitivity run (e.g. .membership_round0): write only the focal table and its "
                         "run.json with this suffix; the membership-independent tables are not rewritten")
    a = ap.parse_args()
    sfx = a.focal_only_suffix
    t0 = time.time()
    out = Path(a.outdir)

    te_flag, te_ctx, _ = sl.load_te_accessions()
    pfam = sl.gene_pfam_sets()
    oaf = sl.load_membership(a.membership, "OAF")
    onc = sl.load_membership(a.membership, "oncA_like")
    panel = sl.load_panel(a.panel_membership)
    panel_genes = defaultdict(set)
    if panel is not None:
        for t, g, f in panel.itertuples(index=False):
            panel_genes[(t, g)].add(f)

    n7 = read_units(sl.OF_DIR / "Phylogenetic_Hierarchical_Orthogroups/N7.tsv", sl.TAENIIDAE, "HOG")
    root = read_units(sl.OF_DIR / "Orthogroups/Orthogroups.tsv", sl.SPECIES, "Orthogroup")
    U7 = unit_table(n7, "N7_Taeniidae_HOG", sl.TAENIIDAE, pfam, te_flag, oaf, onc, panel_genes)
    UR = unit_table(root, "root_OG", sl.TAENIIDAE, pfam, te_flag, oaf, onc, panel_genes)
    UF = unit_table(root, "root_OG_flatworms11", FLAT11, pfam, te_flag, oaf, onc, panel_genes)
    # consistency with module 09's hog_counts.tsv (root counts)
    hc = pd.read_csv(sl.RES / "hog_counts.tsv", sep="\t").set_index("HOG")
    chk = UR.set_index("unit")[[f"n_{s}" for s in sl.TAENIIDAE]]
    assert (hc.loc[chk.index, chk.columns] == chk).all().all(), "root counts differ from hog_counts.tsv"

    # ---------- per-unit table (N7 + root OG, taeniid view)
    per = pd.concat([U7, UR], ignore_index=True)
    per = per[per.total_taeniid > 0]
    if not sfx:
        sl.write_tsv(per, out / "large_family_share_per_hog.tsv", float_format="%.5g")

    # ---------- by bin
    byb = pd.concat([bins_long(U7[U7.total > 0], "N7_Taeniidae_HOG", sl.TAENIIDAE),
                     bins_long(UR[UR.total > 0], "root_OG", sl.TAENIIDAE),
                     bins_long(UF[UF.total > 0], "root_OG_flatworms11", FLAT11)], ignore_index=True)
    if not sfx:
        sl.write_tsv(byb, out / "large_family_share_by_bin.tsv", float_format="%.5g")

    # reviewer's check: root OGs with >= 56 copies summed over the 7 taeniids (no TE filter)
    rv = UR[UR.total_taeniid >= 56]
    rv_sh = rv[[f"share_{s}" for s in sl.TAENIIDAE]]
    rv_pool = rv[[f"n_{s}" for s in sl.TAENIIDAE]].sum() / rv.total_taeniid.sum()
    print(f"reviewer check: root OGs with >= 56 taeniid copies: n = {len(rv)}; median share "
          + ", ".join(f"{s} {v:.3f}" for s, v in zip(sl.TAENIIDAE, rv_sh.median()))
          + "; pooled " + ", ".join(f"{v:.3f}" for v in rv_pool), file=sys.stderr)

    # ---------- focal families
    taen_cols = [f"n_{s}" for s in sl.TAENIIDAE]
    ren = {f"n_{s}": s for s in sl.TAENIIDAE}
    focal_flag7 = (U7.n_oaf_members > 0) | (U7.n_oncA_like_members > 0)
    ref7 = U7[(U7.total_taeniid > 0) & (U7.te_derived == 0) & ~focal_flag7][taen_cols].rename(columns=ren)
    ref7_all = U7[(U7.total_taeniid > 0) & ~focal_flag7][taen_cols].rename(columns=ren)
    focal_flagR = (UR.n_oaf_members > 0) | (UR.n_oncA_like_members > 0)
    refR = UR[(UR.total_taeniid > 0) & (UR.te_derived == 0) & ~focal_flagR][taen_cols].rename(columns=ren)
    rows = []

    def whole(name, kind, genes):
        c = {s: sum(1 for t, _ in genes if t == s) for s in sl.TAENIIDAE}
        if sum(c.values()) == 0:
            return
        rows.append(focal_rows(name, kind, "whole_family(gene set)", c, ref7, "N7_excl_TE_excl_focal"))
        rows.append(focal_rows(name, kind, "whole_family(gene set)", c, ref7_all, "N7_all_excl_focal"))
        rows.append(focal_rows(name, kind, "whole_family(gene set)", c, refR, "rootOG_excl_TE_excl_focal"))

    whole("OAF", "membership_table", oaf)
    whole("oncA_like", "membership_table", onc)
    whole("OAF+oncA_like", "membership_table", oaf | onc)
    if panel is not None:
        for f, sub in panel.groupby("panel_family"):
            whole(f"panel:{f}", "host_interface_panel", set(zip(sub.tag, sub.gene_id)))
    if panel is None:   # fallback only: reviewer-named Pfam families counted from the Pfam-GA tables
        for acc, nm in sl.PFAM_HOST_INTERFACE_HINT.items():
            genes = {k for k, v in pfam.items() if acc in v and k[0] in sl.TAENIIDAE}
            whole(f"pfam_hint:{nm}({acc})", "pfam_ga_gene_count", genes)
    for U, ref, rname, lvl in ((U7, ref7, "N7_excl_TE_excl_focal", "N7"), (UR, refR, "rootOG_excl_TE_excl_focal", "root")):
        for r in U[(U.n_oaf_members > 0) | (U.n_oncA_like_members > 0)].itertuples(index=False):
            c = {s: getattr(r, f"n_{s}") for s in sl.TAENIIDAE}
            if sum(c.values()) == 0:
                continue
            lab = "OAF_unit" if r.n_oaf_members > 0 else "oncA_like_unit"
            if r.n_oaf_members > 0 and r.n_oncA_like_members > 0:
                lab = "OAF+oncA_like_unit"
            rows.append(focal_rows(lab, f"{lvl}_unit", r.unit, c, ref, rname,
                                   extra=dict(unit_n_oaf=r.n_oaf_members, unit_n_oncA_like=r.n_oncA_like_members,
                                              unit_te_derived=r.te_derived)))
    foc = pd.concat(rows, ignore_index=True)
    foc.insert(0, "membership", "round0" if "round0" in sfx else ("custom" + sfx if sfx else "round1_frozen"))
    if sfx:   # compact sensitivity table: only the membership-dependent rows
        foc = foc[foc.focal_family.str.contains("OAF|oncA_like")]
    sl.write_tsv(foc, out / f"large_family_share_focal_families{sfx}.tsv", float_format="%.5g")

    run = dict(script="workflow/09_orthology/21_large_family_share.py", k_matched=K_MATCH,
               size_bins=[b for b, _, _ in sl.SIZE_BINS], baseline_bin=sl.BASELINE_BIN,
               te_suspect_rule=dict(min_frac_members_without_pfam=sl.TE_SUSPECT_MIN_FRAC_NODOM,
                                    min_total_taeniid_copies=sl.TE_SUSPECT_MIN_TOTAL),
               reviewer_check=dict(n_root_ogs_ge56=int(len(rv)),
                                   median_share={s: round(float(v), 4) for s, v in zip(sl.TAENIIDAE, rv_sh.median())},
                                   pooled_share={s: round(float(v), 4) for s, v in zip(sl.TAENIIDAE, rv_pool)}),
               n_units={"N7_Taeniidae_HOG": int((U7.total > 0).sum()), "root_OG_with_taeniid": int((UR.total > 0).sum())},
               versions=sl.tool_versions(),
               inputs=sl.membership_inputs_record(membership=a.membership,
                                                  panel_membership=a.panel_membership,
                                                  te_pfam_accessions=sl.TE_TABLE,
                                                  n7=sl.OF_DIR / "Phylogenetic_Hierarchical_Orthogroups/N7.tsv",
                                                  orthogroups=sl.OF_DIR / "Orthogroups/Orthogroups.tsv"))
    run["n_multilabel_oaf_and_oncA_like"] = len(oaf & onc)
    sl.write_json(run, out / f"large_family_share{sfx}.run.json")
    print(f"done in {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
