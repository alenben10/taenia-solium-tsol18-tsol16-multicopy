#!/usr/bin/env python
"""Oncosphere-antigen family (OAF) membership: one definition, one counting rule (revision round 1).

Canonical definition = the module-10 ROUND-1 unit-level rule (results/antigen_family/family_union_genes.tsv; every
FnIII-like unit is classified against reference units of other species with fixed bit floors and a 10-bit margin).
Counting rule (intlib.COUNTING_RULE): one gene = one class among OAF_only / OAF_oncA_mixed / oncA_like_only;
"OAF unit-bearing" = OAF_only + mixed (the family's gene count), "oncA-like unit-bearing" = oncA_like_only + mixed;
these two overlap by the mixed genes and are never added; union = the three classes. family_associated_noFnIII genes
are listed separately, they are not members.

Outputs (results/integrated/)
  antigen_family_reconciliation.tsv      every T. solium WBPS gene called by any module or round (module 08 homology
                                         label, module 09 profile rule, module 10 round 0 and round 1, or a round-1
                                         family locus over its CDS), with round-0 and round-1 class
  antigen_family_counts_by_species.tsv   per gene set / genome: exclusive classes, unit-bearing aggregates, union,
                                         canonical small antigens, per-10k rates, loci per genome; extra species of
                                         round 1 as separate rows (extra_species_r1); non-taeniids 'not_detected'
                                         with the detection-limit reference (never 'absent')
  antigen_family_gb_wbps_consistency.tsv WBPS vs GenBank annotation of the same genome (module-10 concordance table)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from intlib import (COUNTING_RULE, NAMED_ANTIGENS, OUT, TAGS, family_class_counts, interval_index,  # noqa: E402
                    load_family_union, overlaps, read_input, wbps_cds_blocks, write_tsv)

W = "tsol_wbps"
R0_CAT = {"OAF core family": "OAF_member", "oncA-like (separate group)": "oncA_like",
          "profile hit, closer to generic FnIII": "profile_hit_closer_to_generic_FnIII",
          "generic FnIII (Pfam fn3 GA)": "generic_FnIII", "other": "other"}
FAMILY_LOCUS_CLASSES = ("OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII")


def wbps_family_loci():
    """Round-1 module-10 loci of the WBPS assembly (main table + supplement) with their final class."""
    lm = read_input("locus_membership")
    lm = lm[lm.tag == W][["locus", "source", "contig", "start", "end", "strand", "family_class", "architecture",
                          "canonical_small_antigen", "unit_order", "integrity_flags"]]
    sp = read_input("locus_membership_supp")
    sp = sp[sp.tag == W][["locus", "source", "contig", "start", "end", "strand", "family_class", "architecture",
                          "canonical_small_antigen", "unit_order", "integrity_flags"]]
    L = pd.concat([lm, sp], ignore_index=True)
    L["start"] = L.start.astype(float).astype(int)
    L["end"] = L.end.astype(float).astype(int)
    return L.sort_values("locus").reset_index(drop=True)


def gene_locus_map(L):
    """WBPS gene -> family loci whose span overlaps one of its CDS blocks on the same strand (>= 1 bp)."""
    idx = interval_index((r.locus, r.contig, r.start, r.end, r.strand) for r in L.itertuples())
    cls = dict(zip(L.locus, L.family_class))
    out = {}
    for g, blocks in wbps_cds_blocks().items():
        hits = set()
        for c, s, e, st in blocks:
            hits.update(overlaps(idx, c, s, e, st))
        if hits:
            out[g] = sorted(hits)
    return out, cls


def main():
    U = load_family_union()
    Uw = U[U.tag == W].set_index("gene_id")
    prof = read_input("profile_r1", dtype={"gene_id": str})
    profw = prof[prof.tag == W].set_index("gene_id")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
    import family_membership as _fm      # round-0 baseline = named version of the frozen-membership loader (S3-04)
    r0m = _fm.oaf_members_frame(W, version="round0", dtype={"gene_id": str})[["tag", "gene_id", "confidence"]].set_index("gene_id")
    r0o = _fm.gene_sets(W, version="round0")["oncA_like"]
    r0p = read_input("r0_profile"); r0p = r0p[r0p.tag == W].copy()
    r0p["gene_id"] = r0p.protein.str.split("|").str[1]
    r0p = r0p.set_index("gene_id")
    m08 = read_input("m08_tsol").set_index("gene_id")
    m09 = read_input("m09_antigen_check").set_index("gene_id")
    ovn = read_input("membership_old_vs_new")
    ovn = ovn[ovn.tag == W].set_index("gene_id")
    mwl = read_input("members_without_locus")
    mwl = mwl[mwl.assembly == W].drop_duplicates("gene_id").set_index("gene_id")
    gbc = read_input("gb_concordance", dtype=str)
    L = wbps_family_loci()
    g2l, lcls = gene_locus_map(L[L.family_class.isin(FAMILY_LOCUS_CLASSES)])

    lab08 = set(m08[m08.families.fillna("").str.contains("taeniid_onco_antigen")].index)
    cls08 = set(m08[m08.architecture_class == "taeniid_onco_antigen"].index)
    mem09 = set(m09[m09.family_member.astype(str) == "True"].index)
    genes = sorted(set(Uw.index) | set(r0m.index) | r0o | lab08 | mem09 | set(g2l))
    rows = []
    for g in genes:
        u = Uw.loc[g] if g in Uw.index else None
        r1 = u.family_class if u is not None else (profw.family_class.get(g, "no FnIII-like unit / not scored")
                                                   if g in profw.index else "no FnIII-like unit / not scored")
        if g in r0m.index:
            r0 = "OAF_member"
        elif g in r0o:
            r0 = "oncA_like"
        else:
            r0 = R0_CAT.get(r0p.category.get(g, ""), "not_called") if g in r0p.index else "not_called"
        gb = gbc[gbc.tsol_wbps_gene == g]
        mw = mwl.loc[g] if g in mwl.index else None
        loci = g2l.get(g, [])
        rows.append(dict(
            gene_id=g, named_antigen=NAMED_ANTIGENS.get(g, ""),
            count_class=(u.count_class if u is not None else "not_member"),
            round1_family_class=r1, round0_class=r0,
            round0_confidence=(str(r0m.confidence.get(g, "")).split(" ")[0] if g in r0m.index else ""),
            round0_core_minus_background_bits=r0p.core_minus_background_bits.get(g, np.nan) if g in r0p.index else np.nan,
            membership_change=(f"{ovn.old_class.get(g)} -> {ovn.family_class.get(g)}" if g in ovn.index else
                               ("unchanged" if r0 in ("OAF_member", "oncA_like") and r0 == {"OAF_only": "OAF_member",
                                "oncA_like_only": "oncA_like"}.get(u.count_class if u is not None else "", "") else "")),
            membership_change_reason=(ovn.reason.get(g, "") if g in ovn.index else ""),
            architecture=(u.architecture if u is not None else profw.architecture.get(g, "") if g in profw.index else ""),
            canonical_small_antigen=(bool(u.canonical_small_antigen) if u is not None else False),
            unit_order=(u.unit_order if u is not None else ""),
            units=(u.units if u is not None else profw.units.get(g, "") if g in profw.index else ""),
            n_OAF_units=(u.n_OAF_units if u is not None else np.nan),
            n_oncA_like_units=(u.n_oncA_like_units if u is not None else np.nan),
            integrity_flags=(u.integrity_flags if u is not None else ""),
            call_depends_on_same_species_exclusion=(u.call_depends_on_same_species_exclusion if u is not None else ""),
            nearest_named_type=(u.nearest_named_type if u is not None else ""),
            named_type_call=(u.named_type_call if u is not None else ""),
            module10_family_loci_r1=";".join(f"{x.split(':')[1]}({lcls[x]})" for x in loci),
            locus_status=("" if mw is None else ("has_locus" if str(mw.has_locus) == "True" else
                          f"supplementary_locus {mw.supplementary_locus}" if isinstance(mw.supplementary_locus, str)
                          else f"no_locus: {mw.reason}")),
            called_module08_homology_label=g in lab08, module08_class_onco=g in cls08,
            called_module09_profile=g in mem09,
            module08_onco_best_control=(m08.onco_best_control.get(g, "") if g in m08.index else ""),
            tsol_gb_partner=";".join(gb.tsol_gb_gene), tsol_gb_class=";".join(gb.class_gb),
            gb_wbps_concordant=";".join(gb.concordant)))
    Rr = pd.DataFrame(rows)
    Rr["called_round0_module10"] = Rr.round0_class.isin(["OAF_member", "oncA_like"])
    Rr["called_round1_module10"] = Rr.count_class != "not_member"
    Rr["n_calls"] = Rr[["called_module08_homology_label", "called_module09_profile", "called_round0_module10",
                        "called_round1_module10"]].sum(axis=1)
    order = {"OAF_only": 0, "OAF_oncA_mixed": 1, "oncA_like_only": 2, "family_associated_noFnIII": 3, "not_member": 4}
    Rr = Rr.assign(_o=Rr.count_class.map(order)).sort_values(["_o", "gene_id"]).drop(columns="_o")
    write_tsv(Rr, OUT / "antigen_family_reconciliation.tsv")

    # ---------------------------------------------------------------- per gene set / genome counts
    fc = family_class_counts(U).set_index("tag")
    ref = read_input("family_counts_r1").set_index("tag")
    cn = read_input("family_copy_number")
    absn = read_input("absence_statement").set_index("tag")
    rows = []
    for t in TAGS:
        c = fc.loc[t].to_dict() if t in fc.index else {k: 0 for k in fc.columns}
        r = ref.loc[t]
        # cross-check against the family team's own table (the rule is theirs; this is a transcription check)
        for mine, theirs in (("OAF_unit_bearing", "OAF_genes_total"), ("oncA_like_unit_bearing", "oncA_like_genes_total"),
                             ("union_members", "final_union_OAF_oncA"), ("OAF_oncA_mixed", "final_OAF_oncA_mixed"),
                             ("OAF_only", "final_OAF_member"), ("oncA_like_only", "final_oncA_like"),
                             ("OAF_canonical_small_antigen", "OAF_canonical_small_antigen")):
            if int(c[mine]) != int(r[theirs]):
                raise SystemExit(f"{t}: {mine} = {c[mine]} but family_counts_by_species_r1.{theirs} = {r[theirs]}")
        ng = int(r.genes_in_proteome)
        row = dict(row_kind="gene_set", tag=t, species=r.species, level="proteome", genes_or_loci_searched=ng,
                   **{k: int(c[k]) for k in ("OAF_only", "OAF_oncA_mixed", "oncA_like_only", "OAF_unit_bearing",
                                             "oncA_like_unit_bearing", "union_members", "OAF_canonical_small_antigen",
                                             "family_associated_noFnIII")},
                   round0_OAF_members=int(r.round0_OAF_members), round0_oncA_like=int(r.round0_oncA_like))
        for k in ("OAF_only", "OAF_oncA_mixed", "oncA_like_only", "OAF_unit_bearing", "oncA_like_unit_bearing",
                  "union_members", "OAF_canonical_small_antigen"):
            row[f"{k}_per_10k_genes"] = round(1e4 * row[k] / ng, 2)
        for grp, k in (("OAF_all", "OAF"), ("oncA_like", "oncA_like")):
            x = cn[(cn.assembly_tag == t) & (cn.group == grp)]
            row[f"{k}_genome_loci_miniprot"] = int(x.genome_loci_total.iloc[0]) if len(x) else np.nan
            row[f"{k}_genome_loci_complete"] = int(x.genome_loci_complete.iloc[0]) if len(x) else np.nan
            row[f"{k}_genome_orf_only_fragments"] = int(x.genome_orf_only_fragments.iloc[0]) if len(x) else np.nan
        rows.append(row)
    # the three other T. solium assemblies: loci only (no annotation)
    for t in ("tsol_mex", "tsol_hua", "tsol_pun"):
        row = dict(row_kind="genome_only", tag=t, species="Taenia solium", level="genome (loci only)")
        for grp, k in (("OAF_all", "OAF"), ("oncA_like", "oncA_like")):
            x = cn[(cn.assembly_tag == t) & (cn.group == grp)]
            row[f"{k}_genome_loci_miniprot"] = int(x.genome_loci_total.iloc[0])
            row[f"{k}_genome_loci_complete"] = int(x.genome_loci_complete.iloc[0])
            row[f"{k}_genome_orf_only_fragments"] = int(x.genome_orf_only_fragments.iloc[0])
        rows.append(row)
    ex = read_input("extra_species_counts")
    for r in ex.itertuples():
        if r.level == "genome_positive_control":
            continue
        mx = 0 if pd.isna(r.OAF_oncA_mixed) else int(r.OAF_oncA_mixed)
        row = dict(row_kind="extra_species_r1", tag=r.tag, species=r.species,
                   level=f"{r.level} ({r.assembly_or_annotation})", genes_or_loci_searched=int(r.genes_or_loci_searched),
                   OAF_unit_bearing=int(r.OAF_total), OAF_oncA_mixed=mx, OAF_only=int(r.OAF_total) - mx,
                   oncA_like_unit_bearing=int(r.oncA_like_total), oncA_like_only=int(r.oncA_like_total) - mx,
                   union_members=int(r.OAF_total) + int(r.oncA_like_total) - mx,
                   OAF_canonical_small_antigen=(np.nan if pd.isna(r.OAF_canonical_small_antigen) else int(r.OAF_canonical_small_antigen)),
                   family_associated_noFnIII=(np.nan if pd.isna(r.family_associated_noFnIII) else int(r.family_associated_noFnIII)))
        if r.level == "proteome":
            for k in ("OAF_unit_bearing", "oncA_like_unit_bearing", "union_members"):
                row[f"{k}_per_10k_genes"] = round(1e4 * row[k] / row["genes_or_loci_searched"], 2)
        rows.append(row)
    C = pd.DataFrame(rows)
    for col in C.columns:
        if col not in ("row_kind", "tag", "species", "level") and not col.endswith("per_10k_genes"):
            C[col] = pd.to_numeric(C[col], errors="coerce").astype("Int64")
    taeniid = C.species.str.split(" ").str[0].isin(["Taenia", "Echinococcus", "Hydatigera"])

    def status(r, k):
        if pd.isna(r[k]):
            return ""
        if r[k] > 0:
            return "detected"
        a = absn.loc[r.tag] if r.tag in absn.index else None
        ref_ = ("results/antigen_family/absence_statement_by_species.tsv"
                + (f" (predicted recall of an orthologue {a.predicted_recall_frozen_rule.split(';')[0]})" if a is not None
                   and isinstance(a.predicted_recall_frozen_rule, str) else "")
                + "; results/antigen_family/detection_limit.tsv (frozen_rule_r1_family_rule)")
        return "not_detected (detection limit: " + ref_ + ")"
    C["OAF_detection_status"] = [status(r, "OAF_unit_bearing") for _, r in C.iterrows()]
    C["oncA_like_detection_status"] = [status(r, "oncA_like_unit_bearing") for _, r in C.iterrows()]
    C["taeniid"] = taeniid
    C["counting_rule"] = "see results/integrated/antigen_family_counts_by_species.tsv header note: " + \
        "unit-bearing columns overlap by OAF_oncA_mixed and must not be added; union_members = OAF_only + OAF_oncA_mixed + oncA_like_only"
    write_tsv(C, OUT / "antigen_family_counts_by_species.tsv")

    # ---------------------------------------------------------------- WBPS vs GenBank (module-10 concordance table)
    G = gbc.copy()
    G["concordant"] = G.concordant.astype(str) == "True"
    G = G.sort_values(["concordant", "tsol_wbps_gene", "tsol_gb_gene"])
    G["note"] = np.where(G.concordant, "", "classes differ (module-10 note: GenBank model lacks the OAF exon)")
    write_tsv(G, OUT / "antigen_family_gb_wbps_consistency.tsv")
    print(COUNTING_RULE, file=sys.stderr)
    print(Rr.groupby(["count_class", "round0_class"]).size().to_string(), file=sys.stderr)
    print(C[C.row_kind != "extra_species_r1"][["tag", "OAF_only", "OAF_oncA_mixed", "oncA_like_only", "OAF_unit_bearing",
                                               "oncA_like_unit_bearing", "union_members"]].to_string(), file=sys.stderr)
    print(f"GenBank/WBPS pairs concordant: {int(G.concordant.sum())}/{len(G)}", file=sys.stderr)


if __name__ == "__main__":
    main()
