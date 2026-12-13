#!/usr/bin/env python
"""93: ONE canonical value per read count of the published-variant sites; every other table's value labelled and explained
(final integration of round 2, 2026-12-13).

Why: the same quantity ("Y69 fragments in library X") was stated with different values in different tables (e.g. Peru
mate-pair 19/77 vs 20/82 vs 21/83 vs 23/87). Each table follows its own counting rule; this script writes the canonical
rule down, recounts the diagnostic sites from the BAMs under every rule in use, and says for every library x site x
source table how far the value is from the canonical one and why.

Canonical count (the rule of 50_variant_counts_all_material.py, used by the joint likelihood (52), the key numbers (90),
the read team's report and SUMMARY.md): FRAGMENTS (one read pair counts once), primary records only (secondary,
supplementary, QC-fail, unmapped ignored), base quality >= 20 per record (deletions pass), MAPQ >= 0, duplicates
excluded (DNA: samtools markdup flag on any record of the fragment; egg RNA-seq: position-based), a fragment whose two
mates disagree is dropped; fraction alt / (ref + alt) with an exact Clopper-Pearson interval.

Outputs (results/read_based/):
  r2_variant_count_definition.tsv      one row per counting rule in use (canonical, labelled alternatives, sensitivity
                                       filters), with the tables / columns that use it
  r2_variant_count_reconciliation.tsv  one row per library x site x source table: counts, rule of that table,
                                       difference from canonical, whether a recount from the BAMs reproduces the
                                       table's value under its own rule, and the explanation (decomposed by rule step)
Inputs (read-only): the result tables named in SOURCES below; BAMs data/reads/bam/<RUN>.bam and
  data/reads/bam_family/<RUN>.family.bam (seven DNA runs; the egg RNA-seq BAMs are not recounted here: their
  canonical counts come from 50 and their round-1-rule columns from 50 `supersede`).
Command (repo root): nice -n 10 python -I -B workflow/12_reads/93_variant_count_reconciliation.py   (1 thread; ~1 min)
Deterministic; idempotent (run twice: identical bytes).
"""
from __future__ import annotations

import importlib.util
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import pysam

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results/read_based"
_s = importlib.util.spec_from_file_location("fc", HERE / "39_family_common.py")
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)

DNA = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708", "SRR644531", "SRR14668031"]
EGG = ["SRR14668032", "SRR14668033"]
LIBS = DNA + EGG
# diagnostic sites of the four audited quantities (H69Y; TSOL16 A/B-type pair + the synonymous third difference;
# TSO45-1A pair; TSO45-3A/5A-type: two substitutions + the 11-bp deletion)
SITES = [("contig_01408:2240:T", "H69Y"), ("contig_02541:4602:T", "TSOL16B T37M"), ("contig_02541:4604:C", "TSOL16B Y38H"),
         ("contig_02541:4615:T", "TSOL16B 3rd (synonymous)"), ("contig_04413:652:T", "TSO45-1A E91K"),
         ("contig_04413:1046:T", "TSO45-1A E20K"), ("contig_04413:660:A", "TSO45-3A/5A-type A88V"),
         ("contig_04413:664:T", "TSO45-3A/5A-type R87S"), ("contig_04413:676:-", "TSO45-3A/5A-type 11-bp deletion")]

DEFS = [
    dict(definition_id="C", status="CANONICAL",
         unit_counted="fragment (all primary records of one read name; a pair counts once)",
         bams="data/reads/bam/<RUN>.bam (bwa-mem2, full); egg RNA-seq: data/antigen_family/rnaseq/<RUN>.tsol_wbps.bam (HISAT2)",
         records_used="primary only (secondary, supplementary, QC-fail, unmapped ignored)",
         base_quality=">= 20 on every record used (deletions pass)", mapq=">= 0",
         duplicates="excluded: DNA = samtools markdup flag 0x400 on ANY record of the fragment; RNA = position-based (50)",
         mates="both mates observed and disagreeing -> fragment dropped (n_discordant_pairs)",
         used_by=("r2_variant_counts_summary.tsv (row_type library / pooled: n_ref, n_alt, total_ref_alt, alt_fraction*); "
                  "r2_variant_counts_all_material.tsv (min_base_quality 20, min_mapq 0, duplicates excluded); "
                  "r2_fig_variant_fractions.tsv; r2_copy_number_inputs.tsv (allele rows: n_minor, n_total) -> joint "
                  "likelihood 52; r2_variant_haplotypes_all_material.tsv (min_base_quality 20, min_mapq 0, excluded); "
                  "r2_key_numbers.tsv r2read_var_*; SUMMARY.md section 4; team_reads_locus.md"),
         generating_script="workflow/12_reads/50_variant_counts_all_material.py (counts, summary)",
         note=("the count the paper quotes. H69Y Y69 / total: GA IIx 53/238, 454 Ti 8/30, 454 GS20 5/18, Peru PE 22/78, "
               "Peru MP 19/77 (five interpretable libraries); Peru genotype 2 0/13; Zambia genomic 0/12; Zambia eggs 0/122 "
               "and 0/12 (together 0/134; spliced 0/25 + 0/6 = 0/31)")),
    dict(definition_id="C_noBQ", status="labelled sensitivity (same table, own columns)",
         unit_counted="fragment", bams="as C", records_used="as C", base_quality="none", mapq=">= 0", duplicates="as C",
         mates="as C", used_by="r2_variant_counts_summary.tsv alt_noBQ / total_noBQ; r2_variant_counts_all_material.tsv min_base_quality 0; r2_key_numbers.tsv r2read_var_*__noBQ",
         generating_script="50", note="e.g. H69Y Peru genotype 2 0/16 ('0/16 without the base-quality filter')"),
    dict(definition_id="C_mapq20", status="labelled sensitivity (same table, own columns)",
         unit_counted="fragment", bams="as C", records_used="as C", base_quality=">= 20", mapq=">= 20 per record", duplicates="as C",
         mates="as C", used_by="r2_variant_counts_summary.tsv alt_mapq20 / total_mapq20; r2_variant_counts_all_material.tsv min_mapq 20",
         generating_script="50", note=""),
    dict(definition_id="C_dupincl", status="labelled sensitivity (same table, own columns)",
         unit_counted="fragment", bams="as C", records_used="as C", base_quality=">= 20", mapq=">= 0", duplicates="included",
         mates="as C", used_by="r2_variant_counts_summary.tsv alt_dupincl / total_dupincl; r2_variant_counts_all_material.tsv duplicates included",
         generating_script="50", note=""),
    dict(definition_id="R1", status="labelled alternative (column count_definition in each table)",
         unit_counted="fragment (read name)", bams="data/reads/bam_family/<RUN>.family.bam (records of the full BAM, flags unchanged)",
         records_used="primary AND supplementary (secondary, QC-fail, unmapped ignored)",
         base_quality=">= 20 on the best-quality record of the fragment only", mapq="_q0_ = >= 0; _q20_ = >= 20 (q = MAPQ)",
         duplicates="duplicate-flagged RECORDS dropped one by one (a fragment survives through an unflagged record)",
         mates="best-quality record decides; mates disagreeing at equal quality -> dropped",
         used_by=("published_variant_read_support.tsv (<RUN>_q0_* / _q20_* of the seven DNA runs); named_antigen_site_matrix.tsv "
                  "(AF_*, AFq20_*, DP_*); variants_family_loci.tsv (ref_q0, alt_q0, ...); tsol16AB_distinguishing_positions.tsv "
                  "(<RUN>_q0 / _q20); fig_variant_map_data.tsv (AF_*)"),
         generating_script="workflow/12_reads/32_classify_sites.py, 33_summaries.py (round 1; rebuilt from the round-1 copies by 56_remove_pvalues.py apply)",
         note=("at the diagnostic sites it equals C except where a fragment is seen only through a supplementary alignment "
               "(chimeric mate-pair and 454 reads) or where a fragment has one duplicate-flagged and one unflagged record; "
               "H69Y Peru MP 20/82 vs canonical 19/77; indel sites: fragments with any indel within +-5 bp (another quantity)")),
    dict(definition_id="R1_egg", status="labelled alternative (column count_definition)",
         unit_counted="fragment (HISAT2 /1 /2 suffixes stripped)", bams="egg RNA-seq HISAT2 BAMs",
         records_used="as R1 (supplementary included; CIGAR N = not covering)", base_quality="as R1", mapq="as R1",
         duplicates="position-based (as C for RNA)", mates="as R1",
         used_by="published_variant_read_support.tsv SRR14668032_* / SRR14668033_*",
         generating_script="workflow/12_reads/50_variant_counts_all_material.py supersede (base_counts_33)", note=""),
    dict(definition_id="P16", status="labelled alternative (column count_definition); table superseded for copy number",
         unit_counted="read (pysam pileup; overlapping mates of one pair masked to one)", bams="data/reads/bam/<RUN>.bam",
         records_used="primary AND supplementary", base_quality=">= 13", mapq=">= 0",
         duplicates="duplicate-flagged records dropped one by one", mates="pileup overlap masking",
         used_by="af_depth_compatibility.tsv (ref_reads, alt_reads, other_reads, alt_fraction)",
         generating_script="workflow/12_reads/16_cross_library.py (round 1)",
         note="H69Y Peru PE 22/79, Peru MP 23/87, Peru genotype 2 0/15; module 11 key read_h69y_noninterpretable_library ('0 of 15') reads it"),
    dict(definition_id="R44", status="labelled alternative (column count_definition)",
         unit_counted="read (each mate counted; overlapping mates twice)", bams="data/reads/bam/<RUN>.bam",
         records_used="primary only (supplementary excluded)", base_quality=">= 13", mapq=">= 0",
         duplicates="duplicate-flagged records dropped one by one", mates="none (each record counted)",
         used_by="r2_fig_tsol18_locus_variants.tsv (depth, ref_count, alt_count, other_alt_count, alt_fraction; every variable position of contig_01408)",
         generating_script="workflow/12_reads/44_fig_tsol18_locus_data.py",
         note="a locus profile, not a site count: H69Y Peru PE 24/81, Peru MP 21/83, Zambia genomic 0/17; quote C instead"),
]


# ----------------------------------------------------------------------------------------------------- BAM recount
def observations(bam: pysam.AlignmentFile, contig: str, pos: int):
    """(record, state, base quality) for every non-secondary record covering pos (1-based); deletions -> 'del'."""
    out = []
    for rd in bam.fetch(contig, pos - 1, pos):
        if rd.is_unmapped or rd.is_secondary or rd.cigartuples is None:
            continue
        rp, qp, st = rd.reference_start, 0, None
        for op, ln in rd.cigartuples:
            if op in (0, 7, 8):
                if rp <= pos - 1 < rp + ln:
                    q = qp + (pos - 1 - rp)
                    st = (rd.query_sequence[q].upper(), rd.query_qualities[q])
                    break
                rp += ln
                qp += ln
            elif op == 2:
                if rp <= pos - 1 < rp + ln:
                    st = ("del", 40)
                    break
                rp += ln
            elif op == 3:
                if rp <= pos - 1 < rp + ln:
                    break
                rp += ln
            elif op in (1, 4):
                qp += ln
        if st is not None:
            out.append((rd, st[0], st[1]))
    return out


def rule_fragments(obs, bq, supp, dup_any_record=True):
    """canonical-type fragment count; supp = include supplementary records"""
    frag, dup = defaultdict(list), set()
    for rd, s, q in obs:
        if rd.is_qcfail or (rd.is_supplementary and not supp):
            continue
        if rd.is_duplicate:
            dup.add(rd.query_name)
            if not dup_any_record:
                continue
        if s != "del" and q < bq:
            continue
        frag[rd.query_name].append(s)
    c = Counter()
    for n, st in frag.items():
        if dup_any_record and n in dup:
            continue
        c["discordant" if len(set(st)) > 1 else st[0]] += 1
    return c


def rule_33(obs):
    """round-1 rule (33_summaries.base_counts / 32): supplementary kept, duplicate records dropped one by one,
    best-quality record decides, BQ >= 20 on it"""
    frag = defaultdict(list)
    for rd, s, q in obs:
        if rd.is_qcfail or rd.is_duplicate:
            continue
        frag[rd.query_name].append((s, q))
    c = Counter()
    for o in frag.values():
        o = sorted(o, key=lambda x: -x[1])
        if len(o) > 1 and len({x[0] for x in o}) > 1 and o[0][1] == o[1][1]:
            continue
        if o[0][1] < 20:
            continue
        c[o[0][0]] += 1
    return c


def rule_reads44(obs):
    c = Counter()
    for rd, s, q in obs:
        if rd.is_qcfail or rd.is_duplicate or rd.is_supplementary or s == "del" or q < 13:
            continue
        c[s] += 1
    return c


def rule_pileup16(bam, contig, pos):
    c = Counter()
    for col in bam.pileup(contig, pos - 1, pos, truncate=True, min_base_quality=13, stepper="nofilter",
                          ignore_orphans=False, max_depth=100000):
        for pr in col.pileups:
            r = pr.alignment
            if r.is_secondary or r.is_qcfail or r.is_duplicate or r.is_unmapped or pr.is_del or pr.is_refskip:
                continue
            if r.query_qualities is not None and r.query_qualities[pr.query_position] < 13:
                continue
            c[r.query_sequence[pr.query_position]] += 1
    return c


def recount():
    """{(site_id, library): {rule: (ref, alt)}} for the SNV sites in the seven DNA runs"""
    out = {}
    full = {r: pysam.AlignmentFile(str(REPO / f"data/reads/bam/{r}.bam")) for r in DNA}
    fam = {r: pysam.AlignmentFile(str(REPO / f"data/reads/bam_family/{r}.family.bam")) for r in DNA}
    for sid, _ in SITES:
        ctg, pos, alt = sid.split(":")
        if not re.fullmatch("[ACGT]", alt):
            continue
        contig, pos = f"pathogen_TSM_{ctg}", int(pos)
        for r in DNA:
            if contig not in full[r].references:
                continue
            o = observations(full[r], contig, pos)
            of = observations(fam[r], contig, pos)
            ref = None
            rules = {"C": rule_fragments(o, 20, False), "C_bq13": rule_fragments(o, 13, False),
                     "C_plus_supp": rule_fragments(o, 20, True), "R1_full": rule_33(o), "R1": rule_33(of),
                     "R44": rule_reads44(o), "P16": rule_pileup16(full[r], contig, pos)}
            out[(sid, r)] = {k: v for k, v in rules.items()}
            out[(sid, r)]["_n_supp_only"] = sum(1 for n in {x[0].query_name for x in o}
                                                if all(y[0].is_supplementary for y in o if y[0].query_name == n))
    return out


# ------------------------------------------------------------------------------------------------- table readers
def site_parts(sid):
    ctg, pos, alt = sid.split(":")
    return f"pathogen_TSM_{ctg}", int(pos), alt


def sources(S):
    """rows: (site_id, library, source_table, source_columns, definition_id, ref, alt)"""
    rows = []
    canon = S[S.row_type == "library"].set_index(["site_id", "library"])
    ref_of = {sid: str(canon.loc[sid].ref.iloc[0]) for sid, _ in SITES}
    for sid, _ in SITES:
        for lib in LIBS:
            if (sid, lib) in canon.index:
                r = canon.loc[(sid, lib)]
                rows.append((sid, lib, "r2_variant_counts_summary.tsv", "n_ref, n_alt (row_type library)", "C",
                             int(r.n_ref), int(r.n_alt)))
    A = pd.read_csv(RES / "r2_variant_counts_all_material.tsv", sep="\t", low_memory=False)
    A = A[(A.min_base_quality == 20) & (A.min_mapq == 0) & (A.duplicates == "excluded") & (A.fragment_class == "all")]
    for r in A[A.site_id.isin([s for s, _ in SITES])].itertuples():
        rows.append((r.site_id, r.library, "r2_variant_counts_all_material.tsv",
                     "n_ref, n_alt (min_base_quality 20, min_mapq 0, duplicates excluded, fragment_class all)", "C",
                     int(r.n_ref), int(r.n_alt)))
    F = pd.read_csv(RES / "r2_fig_variant_fractions.tsv", sep="\t")
    for r in F[F.site.isin([s for s, _ in SITES]) & (F.fragment_class == "all")].itertuples():
        rows.append((r.site, r.library, "r2_fig_variant_fractions.tsv", "alt, total (fragment_class all)", "C",
                     int(r.total) - int(r.alt), int(r.alt)))
    I = pd.read_csv(RES / "r2_copy_number_inputs.tsv", sep="\t")
    I = I[I.method.astype(str).str.startswith("allele counts")]
    for (member, lib), g in I.groupby(["member", "library"], sort=True):
        m = re.search(r"at (contig_\d+:\d+)", member)
        sid = next((s for s, _ in SITES if s.startswith(m.group(1) + ":")), None) if m else None
        if sid is None:
            continue
        x = g[["n_minor", "n_total"]].drop_duplicates()
        if len(x) != 1:
            raise SystemExit(f"r2_copy_number_inputs: targets disagree for {member} {lib}")
        rows.append((sid, lib, "r2_copy_number_inputs.tsv", f"n_minor, n_total (allele rows; targets {', '.join(sorted(g.target))})",
                     "C", int(x.n_total.iloc[0]) - int(x.n_minor.iloc[0]), int(x.n_minor.iloc[0])))
    K = pd.read_csv(RES / "r2_key_numbers.tsv", sep="\t", dtype=str, keep_default_na=False)
    for r in K[K.name.str.startswith("r2read_var_") & K.name.str.endswith("__alt_over_total")].itertuples():
        m = re.search(r"site_id == (\S+), library == (\S+):", r.selector)
        if not m or m.group(1).rstrip(",") not in {s for s, _ in SITES}:
            continue
        a, t = (int(x) for x in r.value.split("/"))
        rows.append((m.group(1).rstrip(","), m.group(2), "r2_key_numbers.tsv", r.name, "C", t - a, a))
    P = pd.read_csv(RES / "published_variant_read_support.tsv", sep="\t", low_memory=False)
    for sid, _ in SITES:
        contig, pos, alt = site_parts(sid)
        if alt == "-":
            x = P[(P.contig == contig) & (P.pos == pos) & (P.diff_type.astype(str).str.contains("del"))]
        else:
            x = P[(P.contig == contig) & (P.pos == pos) & (P.published_base == alt) & (P.diff_type == "SNV")]
        if x.empty:
            continue
        for lib in LIBS:
            c = [f"{lib}_q0_ref", f"{lib}_q0_pub"]
            v = x[c].drop_duplicates()
            if len(v) != 1 or v.isna().any(axis=None):
                continue
            rows.append((sid, lib, "published_variant_read_support.tsv",
                         f"{lib}_q0_ref, {lib}_q0_pub ({len(x)} published record rows, identical counts)",
                         "R1_egg" if lib in EGG else "R1", int(v.iloc[0, 0]), int(v.iloc[0, 1])))
    M = pd.read_csv(RES / "named_antigen_site_matrix.tsv", sep="\t", low_memory=False)
    V = pd.read_csv(RES / "variants_family_loci.tsv", sep="\t", low_memory=False,
                    usecols=["contig", "pos", "ref", "alt", "run", "ref_q0", "alt_q0", "other_q0"])
    for sid, _ in SITES:
        contig, pos, alt = site_parts(sid)
        if alt == "-":
            continue
        v = V[(V.contig == contig) & (V.pos == pos) & (V.alt == alt)]
        oth = dict(zip(v.run, v.other_q0.fillna(0).astype(int)))
        m = M[(M.contig == contig) & (M.pos == pos) & (M.alt == alt)]
        if len(m) == 1:
            for lib in DNA:
                af, dp = m.iloc[0].get(f"AF_{lib}"), m.iloc[0].get(f"DP_{lib}")
                if pd.notna(af) and pd.notna(dp):
                    # DP = ref + alt + other bases (32's dp_q0); other_q0 of the same rule from variants_family_loci
                    a = int(round(float(af) * float(dp)))
                    rows.append((sid, lib, "named_antigen_site_matrix.tsv",
                                 f"AF_{lib} x DP_{lib} (DP includes other bases: other_q0 of variants_family_loci.tsv)",
                                 "R1", int(dp) - a - oth.get(lib, 0), a))
        for r in v.itertuples():
            rows.append((sid, r.run, "variants_family_loci.tsv", "ref_q0, alt_q0", "R1", int(r.ref_q0), int(r.alt_q0)))
    T = pd.read_csv(RES / "tsol16AB_distinguishing_positions.tsv", sep="\t", dtype=str, keep_default_na=False)
    for sid, _ in SITES:
        contig, pos, alt = site_parts(sid)
        t = T[(T.contig == contig) & (T.pos == str(pos))]
        if len(t) != 1:
            continue
        for lib in DNA:
            cnt = dict((k, int(v)) for k, v in re.findall(r"(\w+):(\d+)", t.iloc[0][f"{lib}_q0"]))
            rows.append((sid, lib, "tsol16AB_distinguishing_positions.tsv", f"{lib}_q0", "R1",
                         cnt.get(ref_of[sid], 0), cnt.get(alt, 0)))
    L = pd.read_csv(RES / "r2_fig_tsol18_locus_variants.tsv", sep="\t")
    for sid, _ in SITES:
        contig, pos, alt = site_parts(sid)
        for r in L[(L.contig == contig) & (L.pos == pos)].itertuples():
            if r.alt != alt:
                raise SystemExit(f"r2_fig_tsol18_locus_variants: alt {r.alt} at {pos} {r.library}")
            rows.append((sid, r.library, "r2_fig_tsol18_locus_variants.tsv", "ref_count, alt_count", "R44",
                         int(r.ref_count), int(r.alt_count)))
    D = pd.read_csv(RES / "af_depth_compatibility.tsv", sep="\t")
    D = D[D.ref_reads.notna()]
    for sid, _ in SITES:
        contig, pos, alt = site_parts(sid)
        d = D[D.site == f"{contig}:{pos}"]
        for lib, g in d.groupby("sample_id", sort=True):
            x = g[["ref_reads", "alt_reads"]].drop_duplicates()
            if len(x) != 1:
                raise SystemExit(f"af_depth_compatibility: targets disagree at {pos} {lib}")
            rows.append((sid, lib, "af_depth_compatibility.tsv", f"ref_reads, alt_reads ({len(g)} depth-target rows)", "P16",
                         int(x.ref_reads.iloc[0]), int(x.alt_reads.iloc[0])))
    return rows, canon


def explain(defn, src_ref, src_alt, c_ref, c_alt, rc):
    """explanation of a difference from canonical; rc = recount dict for the site x library (DNA SNVs) or None"""
    if (src_ref, src_alt) == (c_ref, c_alt):
        return "same value as canonical", ("n/a" if defn == "C" else "same")
    if rc is None:
        if defn in ("R1", "R1_egg"):
            return ("different quantity: round-1 rule at an indel site = fragments with any indel within +-5 bp of the "
                    "site (33_summaries.indel_near_counts) vs fragments carrying the published deletion"), "not recounted (indel)"
        return "differs; site/library not recounted from BAMs", "not recounted"
    C, C13, Cs = rc["C"], rc["C_bq13"], rc["C_plus_supp"]
    g = lambda c, b: c.get(b, 0)  # noqa: E731
    def d(a, b, ref, alt):
        return f"ref {g(a, ref) - g(b, ref):+d} / alt {g(a, alt) - g(b, alt):+d}"
    ref, alt = rc["_ref"], rc["_alt"]
    if defn == "R1":
        own = rc["R1"]
        rep = "yes" if (g(own, ref), g(own, alt)) == (src_ref, src_alt) else f"no (recount {g(own, alt)}/{g(own, ref) + g(own, alt)})"
        txt = (f"round-1 fragment rule (family BAM): supplementary-only fragments ({rc['_n_supp_only']} at this site) "
               f"counted: {d(Cs, C, ref, alt)}; per-record duplicate rule, best-quality-mate base-quality rule and "
               f"mate disagreement: {d(own, Cs, ref, alt)}")
        return txt, rep
    if defn == "R44":
        own = rc["R44"]
        rep = "yes" if (g(own, ref), g(own, alt)) == (src_ref, src_alt) else f"no (recount {g(own, alt)}/{g(own, ref) + g(own, alt)})"
        return (f"reads, not fragments: base quality 13-19 admitted ({d(C13, C, ref, alt)}); each mate of an overlapping "
                f"pair counted and duplicate records dropped one by one ({d(own, C13, ref, alt)})"), rep
    if defn == "P16":
        own = rc["P16"]
        rep = "yes" if (g(own, ref), g(own, alt)) == (src_ref, src_alt) else f"no (recount {g(own, alt)}/{g(own, ref) + g(own, alt)})"
        return (f"pileup reads: base quality 13-19 admitted ({d(C13, C, ref, alt)}); supplementary records, "
                f"overlap masking and per-record duplicate rule ({d(own, C13, ref, alt)})"), rep
    return "differs from canonical under the same stated rule: ERROR", "no"


def main():
    S = pd.read_csv(RES / "r2_variant_counts_summary.tsv", sep="\t")
    rows, canon = sources(S)
    rcs = recount()
    out = []
    lab = dict(SITES)
    for sid, lib, tab, cols, defn, ref, alt in rows:
        if (sid, lib) not in canon.index:
            continue
        cr = canon.loc[(sid, lib)]
        c_ref, c_alt = int(cr.n_ref), int(cr.n_alt)
        rc = rcs.get((sid, lib))
        if rc is not None:
            rc = dict(rc, _ref=str(cr.ref), _alt=str(cr.alt))
            if (rc["C"].get(rc["_ref"], 0), rc["C"].get(rc["_alt"], 0)) != (c_ref, c_alt):
                raise SystemExit(f"independent recount does not reproduce the canonical count at {sid} {lib}")
        why, rep = explain(defn, ref, alt, c_ref, c_alt, rc)
        if defn == "C" and (ref, alt) != (c_ref, c_alt):
            raise SystemExit(f"{tab}: canonical-rule table disagrees with canonical at {sid} {lib}")
        out.append(dict(site_id=sid, site_label=lab[sid], library=lib, library_label=str(cr.library_label),
                        source_table=f"results/read_based/{tab}", source_columns=cols, count_definition_id=defn,
                        n_alt=alt, n_total=ref + alt, fraction=(round(alt / (ref + alt), 4) if ref + alt else ""),
                        canonical_n_alt=c_alt, canonical_n_total=c_ref + c_alt,
                        diff_alt=alt - c_alt, diff_total=(ref + alt) - (c_ref + c_alt),
                        same_as_canonical=(ref, alt) == (c_ref, c_alt), recount_reproduces_table=rep, explanation=why))
    O = pd.DataFrame(out)
    site_order = {s: i for i, (s, _) in enumerate(SITES)}
    O["_s"], O["_l"] = O.site_id.map(site_order), O.library.map({l: i for i, l in enumerate(LIBS)})
    O = O.sort_values(["_s", "_l", "source_table"]).drop(columns=["_s", "_l"])
    bad = O[~O.recount_reproduces_table.isin(["yes", "same", "n/a", "not recounted (indel)"])]
    O.to_csv(RES / "r2_variant_count_reconciliation.tsv", sep="\t", index=False)
    pd.DataFrame(DEFS).to_csv(RES / "r2_variant_count_definition.tsv", sep="\t", index=False)
    h = O[(O.site_id == SITES[0][0])]
    print(f"[93] {len(O)} rows; differ from canonical: {int((~O.same_as_canonical).sum())}; "
          f"not reproduced by the recount: {len(bad)}")
    for r in h[~h.same_as_canonical].itertuples():
        print(f"   H69Y {r.library} {r.source_table.split('/')[-1]}: {r.n_alt}/{r.n_total} vs canonical "
              f"{r.canonical_n_alt}/{r.canonical_n_total} ({r.count_definition_id})")
    if len(bad):
        print(bad[["site_id", "library", "source_table", "recount_reproduces_table"]].to_string())
        sys.exit(1)


if __name__ == "__main__":
    main()
