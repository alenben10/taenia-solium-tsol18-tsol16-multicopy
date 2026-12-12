#!/usr/bin/env python3
"""Wave 2, task 3: critical characterisation of the secretory units found by the family-agnostic screen.

Units: every unit of class (i) Taeniidae-restricted multi-copy with a secretory majority at root_OG and SF_strict
level (incl. the OAF ones, for comparison), every class-(iii) unit (expanded in Taenia / Taeniidae, raw or
normalised) with a secretory majority, plus the oncA-like unit OG0000011 (not secretory-majority).
One row per unit: counts per species, conservation, T. solium genes, length / SP / GPI / TM fractions, composition
(Cys, Ser+Thr, low-complexity), tandem arrangement, RepeatMasker / TE evidence, model quality, DIAMOND-robust
restriction, Pfam sub-GA and InterProScan evidence for the T. solium members, egg and cyst expression of the
T. solium members (salmon TPM / NumReads per egg library, egg tier, spliced support from the HISAT2 BAMs, cyst
max / median), and a rule-based assessment.

ASSESSMENT RULE (stated before reading the result, applied in this order):
  E1 conserved      >= 3 taeniid gene sets carry >= 1 copy
  E2 transcribed    >= 1 T. solium member in an egg tier (interim rule of 30_egg_specific_table.py) OR with
                    median TPM >= 1 over the 31 cyst libraries
  E2s spliced       >= 1 T. solium member with egg_spliced_support = yes (multi-exon models only)
  E3 complete       >= 50 % of the T. solium members start with Met AND carry a DeepSig SP
  R1 repeat / TE    the unit is TE-derived by the Pfam rule, OR >= 50 % of T. solium members have >= 50 % of exonic
                    bp under WBPS19 RepeatMasker features of a CLASSIFIED TE class (LTR/LINE/SINE/DNA/RC/Retroposon)
  R1any (reported, not used for the call): the same with ANY RepeatMasker feature. The first version of this
                    rule used R1any; it flagged the TSO45/Tso31 OAF core OG0000177 (8/8 T. solium members >= 81 %
                    masked) because 49,923 / 54,959 WBPS19 RepeatMasker features carry no repeat_class (de novo library
                    that masks multi-copy gene families). R1any is therefore not TE evidence; both assessments are
                    reported (assessment, assessment_if_any_repeatmasker).
  R2 artefact       artefact_flag of the screen (module-09 split/fragment verdict, >= 50 % < 100 aa or no Met)
  -> 'probable repeat / TE-derived'   if R1
  -> 'credible secreted family'       if E1 and E2 and E3 and not R2
  -> 'probable annotation artefact'   if R2 and not E2
  -> 'cannot tell'                     otherwise (the missing evidence is listed)
  T. solium-free units are 'cannot tell (no T. solium member)' unless R1.
Caveat: E2 uses 2 poor stool-derived egg libraries + 31 cyst libraries; absence of expression is not evidence of
absence. The RepeatMasker track is the WBPS19 GFF3 'repeatmasker' repeat_region features (T. solium only).
Output: results/orthology/taeniid_restricted_secretory_families.tsv (+ .run.json)
"""
import gzip
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import screenlib as sl  # noqa: E402

OUT = sl.RES / "taeniid_restricted_secretory_families.tsv"
EGG = sl.REPO / "results/host_interface/egg_specific_genes.tsv"
EVID = sl.REPO / "data/orthology/egg_evidence"
IPS = sl.REPO / "data/interpro/tsol_wbps.ips.tsv.gz"
IPS_INPUT = sl.REPO / "data/interpro/candidates/candidates.tsv"
LEVELS = ["root_OG", "SF_strict"]
EXTRA_UNITS = {("root_OG", "OG0000011"), ("SF_strict", "SF:OG0000011")}


def assess(e1, e2, e3, r1, r2, has_tsol):
    if r1:
        return "probable repeat / TE-derived"
    if not has_tsol:
        return "cannot tell (no T. solium member)"
    if e1 and e2 and e3 and not r2:
        return "credible secreted family"
    if r2 and not e2:
        return "probable annotation artefact"
    miss = [n for n, v in (("conservation", e1), ("transcription", e2), ("complete SP models", e3)) if not v]
    return "cannot tell (" + ("missing: " + ", ".join(miss) if miss else "artefact-flagged but transcribed") + ")"


def main():
    t0 = time.time()
    U = pd.read_csv(sl.RES / "taeniid_expansion_screen_units.tsv", sep="\t", low_memory=False)
    U = U[U.level.isin(LEVELS)]
    cls_iii = U[["expanded_taeniid_raw", "expanded_Taenia_raw", "expanded_taeniid_norm", "expanded_Taenia_norm"]].any(axis=1)
    sel = ((U.taeniid_restricted_multicopy & U.secretory_majority) | (cls_iii & U.secretory_majority) |
           pd.Series([(l, u) in EXTRA_UNITS for l, u in zip(U.level, U.unit)], index=U.index))
    S = U[sel].copy()
    S["selection"] = np.where(S.taeniid_restricted_multicopy, "class_i_restricted_secretory",
                              np.where(cls_iii[sel], "class_iii_expanded" + np.where(S.secretory_majority, "_secretory", ""),
                                       "named"))
    # unit membership (members of all species) from the root OGs / superfamily map
    sf = pd.read_csv(sl.RES / "superfamily_components.tsv", sep="\t", dtype=str)
    og2sf = dict(zip(sf.root_og, sf.SF_strict))
    members = defaultdict(list)
    for f in ("Orthogroups.tsv", "Orthogroups_UnassignedGenes.tsv"):
        d = pd.read_csv(sl.OF_DIR / "Orthogroups" / f, sep="\t", dtype=str)
        d = d.rename(columns={c: c.replace(".fa", "") for c in d.columns})
        for r in d.itertuples(index=False):
            rr = r._asdict()
            for s in sl.TAENIIDAE:
                for x in sl.split_ids(rr.get(s)):
                    m = (s, x.split("|", 1)[1])
                    members[("root_OG", rr["Orthogroup"])].append(m)
                    if rr["Orthogroup"] in og2sf:
                        members[("SF_strict", og2sf[rr["Orthogroup"]])].append(m)
    seqs = {}
    for s in sl.TAENIIDAE:
        for g, (_, q) in sl.proteome(s).items():
            seqs[(s, g)] = q
    ann = pd.read_csv(sl.RES / "tsol_gene_annotation_genomewide.tsv", sep="\t", low_memory=False).set_index("gene_id")
    egg = pd.read_csv(EGG, sep="\t", low_memory=False, usecols=["gene_id", "egg_tier", "egg_spliced_support"])
    tier = dict(zip(egg.gene_id, egg.egg_tier))
    bam = {}
    for lib in sl.EGG_LIBS:
        b = pd.read_csv(EVID / f"{lib}.gene_bam_evidence.tsv", sep="\t").set_index("gene_id")
        bam[lib] = b
    # spliced support for every gene (same rule as 30_egg_specific_table.py)
    annot_tot = sum(bam[lib].annot_junction_reads for lib in sl.EGG_LIBS)
    n_intr = bam[sl.EGG_LIBS[0]].n_annotated_introns
    spliced = {g: ("NA" if n_intr[g] == 0 else ("yes" if annot_tot[g] >= 2 else "no")) for g in n_intr.index}
    # Pfam sub-GA hits (raw hmmscan table rows not in the GA table, domain i-Evalue <= 1e-3)
    raw = pd.read_csv(sl.REPO / "results/domains/tsol_wbps.pfam.raw.tsv", sep="\t",
                      usecols=["gene_id", "pfam_acc", "pfam_name", "i_evalue", "env_from"])
    ga = pd.read_csv(sl.REPO / "results/domains/tsol_wbps.pfam.tsv", sep="\t", usecols=["gene_id", "pfam_acc", "env_from"])
    raw = raw.merge(ga.assign(_ga=1), on=["gene_id", "pfam_acc", "env_from"], how="left")
    sub = raw[raw._ga.isna() & (raw.i_evalue <= 1e-3)]
    subga = sub.groupby("gene_id").apply(lambda x: ";".join(sorted({f"{n}({e:.0e})" for n, e in zip(x.pfam_name, x.i_evalue)})),
                                         include_groups=False).to_dict()
    ips_in = pd.read_csv(IPS_INPUT, sep="\t", dtype=str)
    ips_in = {x.split("|")[1] for x in ips_in.seq_id[ips_in.species_tag == "tsol_wbps"]}
    ips = defaultdict(set)
    with gzip.open(IPS, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[3] in ("MobiDBLite", "Coils"):
                continue
            desc = f[5] if f[5] not in ("-", "") else (f[12] if len(f) > 12 and f[12] not in ("-", "") else f[4])
            ips[f[0].split("|")[1]].add(f"{f[3]}:{desc[:40]}")

    rows = []
    for r in S.itertuples(index=False):
        ms = members[(r.level, r.unit)]
        ts = sorted(g for t, g in ms if t == "tsol_wbps")
        sq = [seqs[m] for m in ms if m in seqs]
        ncys = [q.count("C") for q in sq]
        cnt = {s: int(getattr(r, f"n_{s}")) for s in sl.SPECIES}
        e1 = sum(1 for s in sl.TAENIIDAE if cnt[s] > 0) >= 3
        tt = ann.loc[ts] if ts else ann.iloc[:0]
        trans = [g for g in ts if tier.get(g, "none") != "none" or (ann.loc[g, "cyst_median_TPM"] >= 1)]
        e2 = len(trans) > 0
        e2s = any(spliced.get(g) == "yes" for g in ts)
        e3 = bool(ts) and float(((tt.starts_with_met == 1) & (tt.sp_deepsig == "yes")).mean()) >= 0.5
        rm = float((tt.repeatmasker_exon_overlap_frac >= 0.5).mean()) if ts else np.nan
        rmte = float((tt.repeatmasker_te_class_exon_overlap_frac >= 0.5).mean()) if ts else np.nan
        r1 = bool(r.te_derived) or bool(ts and rmte >= 0.5)
        r1any = bool(r.te_derived) or bool(ts and rm >= 0.5)
        r2 = bool(r.artefact_flag)
        gene_lines = []
        for g in ts:
            x = ann.loc[g]
            gene_lines.append(
                f"{g}:{int(x.protein_length)}aa,{x.secreted_or_surface_pred},met={int(x.starts_with_met)},"
                f"egg={x[f'egg_TPM_{sl.EGG_LIBS[0]}']:.0f}/{x[f'egg_TPM_{sl.EGG_LIBS[1]}']:.0f}TPM"
                f"({x[f'egg_NumReads_{sl.EGG_LIBS[0]}']:.0f}/{x[f'egg_NumReads_{sl.EGG_LIBS[1]}']:.0f}rd),"
                f"tier={tier.get(g, 'none')},spliced={spliced.get(g, 'NA')},cystmax={x.cyst_max_TPM:.1f},"
                f"cystmed={x.cyst_median_TPM:.1f},robust={x.phyletic_class_robust},host={x.host_similarity_class}")
        rows.append(dict(
            level=r.level, unit=r.unit, selection=r.selection, screen_class=r.screen_class,
            **{f"n_{s}": cnt[s] for s in sl.SPECIES}, total_taeniid=r.total_taeniid,
            n_taeniid_sets_present=sum(1 for s in sl.TAENIIDAE if cnt[s] > 0),
            n_taeniid_sets_ge2=sum(1 for s in sl.TAENIIDAE if cnt[s] >= 2),
            n_root_ogs=r.n_root_ogs, root_ogs=r.root_ogs,
            median_len_taeniid=r.median_len_taeniid, median_len_tsol=r.median_len_tsol,
            frac_taeniid_lt100aa=r.frac_taeniid_lt100aa, frac_taeniid_no_met=r.frac_taeniid_no_met,
            frac_taeniid_secretory_sp=r.frac_taeniid_secretory_sp, frac_taeniid_secreted=r.frac_taeniid_secreted,
            frac_taeniid_gpi=r.frac_taeniid_gpi, frac_taeniid_sp_tm=r.frac_taeniid_sp_tm,
            frac_taeniid_tm_no_sp=r.frac_taeniid_tm_no_sp, frac_tsol_secretory_sp=r.frac_tsol_secretory_sp,
            median_cys_per_protein_taeniid=float(np.median(ncys)) if ncys else np.nan,
            median_frac_cys_tsol=float(tt.frac_cys.median()) if ts else np.nan,
            median_frac_ser_thr_tsol=float(tt.frac_ser_thr.median()) if ts else np.nan,
            tsol_composition_ge15pct=";".join(sorted({c for c in tt.composition_ge15pct.dropna() if c})) if ts else "",
            median_dust_lowcomplexity_frac_tsol=float(tt.dust_lowcomplexity_exon_overlap_frac.median()) if ts else np.nan,
            n_tsol_in_tandem=r.n_tsol_in_tandem, largest_tsol_tandem_cluster=r.largest_tsol_tandem_cluster,
            frac_tsol_repeatmasker_ge50pct=rm, frac_tsol_repeatmasker_te_class_ge50pct=rmte, te_derived=r.te_derived, te_suspect_no_domain=r.te_suspect_no_domain,
            artefact_flag=r.artefact_flag, module09_artefact_verdicts=r.module09_artefact_verdicts,
            frac_taeniid_no_pfam=r.frac_taeniid_no_pfam, pfam_domains_taeniid_top=r.pfam_domains_taeniid_top,
            robust_support_taeniid=r.robust_support_taeniid,
            tsol_pfam_subGA_hits=";".join(f"{g}:{subga[g]}" for g in ts if g in subga),
            tsol_interproscan=";".join(f"{g}:" + (",".join(sorted(ips[g])) if ips[g] else "no signature")
                                       for g in ts if g in ips_in) or ("not in IPS input" if ts else ""),
            n_tsol=len(ts), n_tsol_transcribed=len(trans), n_tsol_egg_tier=sum(tier.get(g, "none") != "none" for g in ts),
            n_tsol_spliced_support_yes=sum(spliced.get(g) == "yes" for g in ts),
            n_tsol_cyst_median_ge1=int((tt.cyst_median_TPM >= 1).sum()) if ts else 0,
            n_oaf_members=r.n_oaf_members, n_oncA_like_members=r.n_oncA_like_members, panel_families=r.panel_families,
            E1_conserved_ge3_sets=e1, E2_transcribed_tsol=e2, E2s_spliced_tsol=e2s, E3_complete_sp_models=e3,
            R1_TE=bool(r1), R1any_repeatmasked=r1any, R2_artefact=r2,
            assessment=assess(e1, e2, e3, bool(r1), r2, bool(ts)),
            assessment_if_any_repeatmasker=assess(e1, e2, e3, r1any, r2, bool(ts)),
            tsol_genes_detail=" | ".join(gene_lines)))
    d = pd.DataFrame(rows).sort_values(["level", "selection", "total_taeniid", "unit"],
                                       ascending=[True, True, False, True])
    sl.write_tsv(d, OUT, float_format="%.4g")
    run = dict(script="workflow/09_orthology/24_restricted_secretory_families.py", n_units=len(d),
               assessment_counts={f"{l}|{s}": d[(d.level == l) & (d.selection == s)].assessment.value_counts().to_dict()
                                  for l, s in d[["level", "selection"]].drop_duplicates().itertuples(index=False)},
               versions=sl.tool_versions(),
               inputs=sl.membership_inputs_record(units=sl.RES / "taeniid_expansion_screen_units.tsv",
                                                  annotation=sl.RES / "tsol_gene_annotation_genomewide.tsv",
                                                  egg_genes=EGG, ips=IPS, ips_input=IPS_INPUT,
                                                  pfam_raw=sl.REPO / "results/domains/tsol_wbps.pfam.raw.tsv"))
    sl.write_json(run, OUT.with_suffix(".run.json"))
    print(f"{len(d)} units; {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
