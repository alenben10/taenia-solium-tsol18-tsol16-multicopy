#!/usr/bin/env python
"""33: per-locus genotype summary, named-antigen site matrix, published-sequence read support
(TSOL16A/B, TSOL18 and TSO45/Tso31 published variants), comparison with the assembly-based
isolate_variation, PSV-vs-depth table and variant-map plot data (agent C2).

Outputs (results/read_based/):
  isolate_genotypes.tsv, named_antigen_site_matrix.tsv, published_variant_read_support.tsv,
  tsol16AB_distinguishing_positions.tsv, assembly_snv_read_check.tsv, psv_vs_depth.tsv,
  fig_variant_map_data.tsv
"""
from __future__ import annotations

import importlib.util
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from pyfaidx import Fasta
from scipy.stats import spearmanr

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
OUT = fc.VARDIR
RES = fc.RES
REF = Fasta(str(fc.REF))
SKIP = 0x4 | 0x100 | 0x200 | 0x400
INTERMEDIATE = {"PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous"}
VARIANT_CLASSES = INTERMEDIATE | {"fixed_alt", "sample_specific_in_collapsed", "library_discordant_in_collapsed", "multimap_only"}
BAMS = {r: pysam.AlignmentFile(str(fc.FAMBAMDIR / f"{r}.family.bam")) for r in fc.RUNS}


def qpos_at(read, ref0):
    rpos, qpos = read.reference_start, 0
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            if rpos <= ref0 < rpos + ln:
                return qpos + (ref0 - rpos)
            rpos += ln
            qpos += ln
        elif op in (2, 3):
            if rpos <= ref0 < rpos + ln:
                return -1
            rpos += ln
        elif op in (1, 4):
            qpos += ln
    return None


def base_counts(run, contig, pos, minmq):
    """fragment-level base counts (A,C,G,T,del) at a 1-based position; BQ >= 20 for bases; same
    flag filter and mate-overlap rule as 32."""
    frag = defaultdict(list)
    for rd in BAMS[run].fetch(contig, pos - 1, pos):
        if rd.flag & SKIP or rd.mapping_quality < minmq or rd.cigartuples is None:
            continue
        qp = qpos_at(rd, pos - 1)
        if qp is None:
            continue
        if qp == -1:
            frag[rd.query_name].append(("del", 40))
        else:
            frag[rd.query_name].append((rd.query_sequence[qp].upper(), rd.query_qualities[qp]))
    c = Counter()
    for obs in frag.values():
        obs = sorted(obs, key=lambda o: -o[1])
        if len(obs) > 1 and len({o[0] for o in obs}) > 1 and obs[0][1] == obs[1][1]:
            continue
        b, q = obs[0]
        if q < 20:
            continue
        c[b] += 1
    return c


def indel_near_counts(run, contig, pos, minmq, w=5):
    """fragments with any indel within pos+-w vs fragments spanning pos+-w without indel."""
    ind, noind = set(), set()
    for rd in BAMS[run].fetch(contig, pos - 1 - w, pos + w):
        if rd.flag & SKIP or rd.mapping_quality < minmq or rd.cigartuples is None:
            continue
        if rd.reference_start > pos - 1 - w or rd.reference_end < pos + w:
            continue
        rpos, has = rd.reference_start, False
        for op, ln in rd.cigartuples:
            if op in (0, 7, 8, 3):
                rpos += ln
            elif op == 1:
                has |= pos - w <= rpos <= pos + w
            elif op == 2:
                has |= (rpos < pos + w) and (rpos + ln > pos - 1 - w)
                rpos += ln
        (ind if has else noind).add(rd.query_name)
    noind -= ind
    return len(ind), len(noind)


def cds_positions(exons, strand):
    pos = [p for a, b in exons for p in range(a, b + 1)]
    return pos if strand == "+" else pos[::-1]


# ---------------------------------------------------------------------------------------------
def published_support(V):
    loci = fc.all_loci()
    named = loci[loci.locus.isin(fc.NAMED)]
    contigs = sorted(set(named.contig))
    pubs = fc.published_alignments(contigs, OUT / "published")
    rows = []
    for p in pubs:
        # locus overlapped by the alignment
        ol = named[(named.contig == p["contig"]) & (named.start <= p["tend"]) & (named.end > p["tstart0"])]
        if not len(ol):
            continue
        lname = ";".join(f"{r.locus}({fc.NAMED[r.locus]})" for r in ol.itertuples())
        diffs = []
        for pos, b in p["subs"].items():
            rb = str(REF[p["contig"]][pos - 1]).upper()
            if b != rb:
                diffs.append((pos, rb, b))
        for pos, s in p["ins"].items():
            diffs.append((pos, str(REF[p["contig"]][pos - 1]).upper(), "+" + s))
        for pos, rb, b in sorted(diffs):
            row = dict(pub_id=p["pub_id"], accession=p.get("accession"), product=p.get("product"),
                       mol_type=p.get("mol_type"), preset=p["preset"], aln_identity=p["ident"],
                       aln_primary=p["primary"], contig=p["contig"], pos=pos, overlapping_named_loci=lname,
                       ref_base=rb, published_base=b,
                       diff_type="SNV" if len(b) == 1 and b != "-" else ("deletion_in_published" if b == "-" else "insertion_in_published"))
            for run in fc.RUNS:
                for q in (0, 20):
                    if row["diff_type"] == "SNV":
                        c = base_counts(run, p["contig"], pos, q)
                        n = sum(c.values())
                        row[f"{run}_q{q}_ref"] = c[rb]
                        row[f"{run}_q{q}_pub"] = c[b]
                        row[f"{run}_q{q}_depth"] = n
                        if q == 0:
                            row[f"{run}_af_pub"] = round(c[b] / n, 3) if n else np.nan
                    else:
                        a, nn = indel_near_counts(run, p["contig"], pos, q)
                        row[f"{run}_q{q}_ref"] = nn
                        row[f"{run}_q{q}_pub"] = a
                        row[f"{run}_q{q}_depth"] = a + nn
                        if q == 0:
                            row[f"{run}_af_pub"] = round(a / (a + nn), 3) if a + nn else np.nan
            ill = [row.get(f"{r}_af_pub", np.nan) for r in fc.ILLUMINA]
            row["called_site_in_variants_table"] = bool(((V.contig == p["contig"]) & (V.pos == pos)).any())
            if all(pd.notna(x) for x in ill):
                if all(x >= 0.9 for x in ill):
                    row["read_verdict"] = "published base fixed in all Illumina runs (WBPS consensus error)"
                elif all(x <= 0.02 for x in ill):
                    row["read_verdict"] = "published base absent from reads (published-sequence error, unsampled allele/copy, or paralogue of another locus)"
                elif all(x >= 0.05 for x in ill):
                    row["read_verdict"] = "published base present at intermediate AF in all Illumina runs (collapsed copy / PSV)"
                else:
                    row["read_verdict"] = "published base present in some runs only"
            rows.append(row)
    P = pd.DataFrame(rows)
    P.to_csv(RES / "published_variant_read_support.tsv", sep="\t", index=False)
    return P, pubs


def tsol16_ab(pubs):
    """positions where TSOL16A (AY147841 mRNA, AY147843 gene) and TSOL16B (AY147842 mRNA) differ,
    both aligned to contig_02541 (spliced alignment of the mRNAs)."""
    ctg = "pathogen_TSM_contig_02541"
    best = {}
    for p in pubs:
        if p["contig"] != ctg or not p["primary"]:
            continue
        if p["pub_id"] in ("AY147841.1", "AY147842.1", "AY147843.1", "AY147841.1_cds1", "AY147842.1_cds1",
                           "AY147843.1_cds1"):
            if p["pub_id"] not in best or p["alen"] > best[p["pub_id"]]["alen"]:
                best[p["pub_id"]] = p
    A, B = best.get("AY147841.1"), best.get("AY147842.1")
    G = best.get("AY147843.1")
    rows = []
    if A is None or B is None:
        return pd.DataFrame()
    allpos = sorted(set(A["subs"]) & set(B["subs"]) | (set(A["ins"]) | set(B["ins"])))
    for pos in allpos:
        a, b = A["subs"].get(pos, "?"), B["subs"].get(pos, "?")
        ai, bi = A["ins"].get(pos, ""), B["ins"].get(pos, "")
        if a == b and ai == bi:
            continue
        if "?" in (a, b):
            continue
        rb = str(REF[ctg][pos - 1]).upper()
        row = dict(contig=ctg, pos=pos, wbps_ref=rb, TSOL16A_AY147841=a + (("+" + ai) if ai else ""),
                   TSOL16B_AY147842=b + (("+" + bi) if bi else ""),
                   TSOL16A_gene_AY147843=(G["subs"].get(pos, "not_aligned") + (("+" + G["ins"][pos]) if G and pos in G["ins"] else "")) if G else "",
                   in_cds_L079=any(s <= pos <= e for s, e in [(3245, 3314), (4563, 4868), (5724, 5749)]))
        for run in fc.RUNS:
            for q in (0, 20):
                c = base_counts(run, ctg, pos, q)
                row[f"{run}_q{q}"] = " ".join(f"{k}:{c[k]}" for k in "ACGT" if c[k]) + (f" del:{c['del']}" if c["del"] else "")
                if q == 0:
                    n = sum(c.values())
                    row[f"{run}_frac_B_base"] = round(c[b] / n, 3) if n and b in "ACGT" else np.nan
        rows.append(row)
    T = pd.DataFrame(rows)
    T["count_definition"] = fc.R1_COUNT_DEFINITION   # labelled counts (final integration, 2026-12-13)
    T.to_csv(RES / "tsol16AB_distinguishing_positions.tsv", sep="\t", index=False)
    return T


# ---------------------------------------------------------------------------------------------
def assembly_check(V):
    D = pd.read_csv(fc.ROOT / "results/antigen_family/isolate_variants_detail.tsv", sep="\t")
    fl = fc.load_family_loci().set_index("locus")
    rows = []
    for r in D.itertuples():
        row = r._asdict()
        row.pop("Index")
        if not str(r.reference).startswith("tsol_wbps:"):
            row["read_check"] = "not_assessable: reference locus is not on the WBPS assembly (no WBPS member in orthogroup)"
            rows.append(row)
            continue
        L = fl.loc[r.reference]
        cp = cds_positions(fc.parse_exons(L.exons), L.strand)
        i = int(r.cds_pos) - 1
        if i >= len(cp):
            row["read_check"] = "cds_pos_outside_model"
            rows.append(row)
            continue
        gpos = cp[i]
        row.update(contig=L.contig, genome_pos=gpos, strand=L.strand)
        if r.type == "SNV":
            rb = r.ref_nt if L.strand == "+" else fc.revcomp(r.ref_nt)
            ab = r.alt_nt if L.strand == "+" else fc.revcomp(r.alt_nt)
            gref = str(REF[L.contig][gpos - 1]).upper()
            row["ref_matches_genome"] = gref == rb
            afs = {}
            for run in fc.RUNS:
                c = base_counts(run, L.contig, gpos, 0)
                n = sum(c.values())
                row[f"{run}_ref_alt_depth"] = f"{c[rb]}/{c[ab]}/{n}"
                afs[run] = c[ab] / n if n else np.nan
                row[f"{run}_af_alt"] = round(afs[run], 3) if n else np.nan
            mex, p1, p2 = afs["SRR524725"], afs["SRR646564"], afs["SRR650708"]
            comp = r.compared_assembly
            if any(pd.isna(x) for x in (mex, p1, p2)):
                verdict = "no_read_depth"
            elif comp == "tsol_mex":
                if mex >= 0.9:
                    verdict = "WBPS consensus error (Mexican reads carry the GCA-Mexico base)"
                elif mex <= 0.05 and p1 <= 0.05 and p2 <= 0.05:
                    verdict = "GCA-Mexico assembly error (no read carries it)"
                elif mex > 0.05:
                    verdict = "intermediate in Mexican reads: PSV/collapsed copy or polymorphism in the Mexican material"
                else:
                    verdict = "absent in Mexican reads, present in Peruvian reads (assembly of a paralogue?)"
            else:
                if p1 >= 0.9 and p2 >= 0.9 and mex >= 0.9:
                    verdict = "WBPS consensus error: all Illumina reads (Mexico and Peru) carry the compared-assembly base; not an isolate difference"
                elif p1 >= 0.9 and p2 >= 0.9 and mex <= 0.1:
                    verdict = "CONFIRMED fixed Mexico-vs-Peru difference"
                elif p1 <= 0.05 and p2 <= 0.05 and mex <= 0.05:
                    verdict = "Peruvian-assembly error (no Peruvian read carries it)"
                elif min(p1, p2, mex) >= 0.05:
                    verdict = "intermediate/present in Mexican and Peruvian reads: PSV (collapsed paralogue) or shared polymorphism"
                elif min(p1, p2) >= 0.05 and mex <= 0.05:
                    verdict = "present in Peruvian reads only, not fixed: isolate-specific copy/allele (not a fixed difference)"
                else:
                    verdict = "mixed"
            row["read_check"] = verdict
        else:
            for run in fc.ILLUMINA:
                a, n = indel_near_counts(run, L.contig, gpos, 0)
                row[f"{run}_indel_frag/no_indel_frag"] = f"{a}/{n}"
                row[f"{run}_frac_indel"] = round(a / (a + n), 3) if a + n else np.nan
            fr = [row[f"{x}_frac_indel"] for x in fc.ILLUMINA]
            if any(pd.isna(x) for x in fr):
                row["read_check"] = "indel: no read spans site+-5 bp in some run (reference junction or zero coverage; see structural_family_loci.tsv)"
            elif max(fr) <= 0.05:
                row["read_check"] = "indel absent from all Illumina reads: assembly error in the compared assembly"
            elif min(fr) >= 0.9:
                row["read_check"] = "indel fixed in all Illumina reads: WBPS consensus error"
            else:
                row["read_check"] = "indel/indel-like reads near site in some runs (inspect)"
        rows.append(row)
    A = pd.DataFrame(rows)
    A.to_csv(RES / "assembly_snv_read_check.tsv", sep="\t", index=False)
    return A


# ---------------------------------------------------------------------------------------------
def locus_summary(V):
    loci = fc.all_loci()
    Dt = pd.read_csv(fc.DEPTH_TABLE, sep="\t", usecols=["sample_id", "target_id", "norm_all_gc", "ci_all_low",
                                                        "ci_all_high", "cn_call_all", "flags"])
    Dt = Dt[Dt.target_id.str.endswith("|CDS_union")]
    Dt["locus"] = Dt.target_id.str.split("|").str[1]
    dmap = {(r.sample_id, r.locus): r for r in Dt.itertuples()}
    # raw CDS ratio for the 454 runs (bedcov / BUSCO bedcov baseline; not GC corrected)
    base = pd.read_csv(OUT / "baselines_all_runs_bedcov.tsv", sep="\t").set_index("run").baseline_bedcov.to_dict()
    rows = []
    Vl = V.copy()
    Vl["locus_list"] = Vl.locus_ids.fillna("").str.split(";")
    for l in loci.itertuples():
        exons = fc.parse_exons(l.exons)
        sub = V[V.primary_locus == l.locus]
        span_kb = (l.end - l.start + 1 + 4000) / 1000
        cds_len = sum(b - a + 1 for a, b in exons)
        for run in fc.RUNS:
            s = sub[sub.run == run]
            d = dmap.get((run, l.locus))
            row = dict(locus=l.locus, kind=l.kind, named_antigen=l.named_antigen, subfamily=l.subfamily,
                       contig=l.contig, start=l.start, end=l.end, strand=l.strand, in_final_OAF_set=l.in_final_OAF_set,
                       in_current_oncA_list=l.in_current_oncA_list, run=run, origin=fc.RUN_ORIGIN[run],
                       region_assessed="locus span +- 2 kb (sites assigned to their nearest/primary locus)",
                       region_kb=round(span_kb, 2), cds_bp=cds_len)
            if d is not None:
                # depth-table value carried unrounded (4 decimals as written by 12_copy_number.py); rounded once
                # for display (verdict text, 37_headline_tables.py)
                row.update(cds_depth_ratio=d.norm_all_gc, cds_ratio_ci=f"{d.ci_all_low:.2f}-{d.ci_all_high:.2f}",
                           copy_call=d.cn_call_all, depth_flags=d.flags, depth_source="agent B (GC-corrected)")
            else:
                import subprocess
                bed = "\n".join(f"{l.contig}\t{a - 1}\t{b}" for a, b in exons) + "\n"
                out = subprocess.run([f"{fc.ENVBIN}/samtools", "bedcov", "-j", "/dev/stdin",
                                      str(fc.FAMBAMDIR / f"{run}.family.bam")], input=bed, capture_output=True,
                                     text=True).stdout
                tot = sum(int(x.split("\t")[3]) for x in out.strip().splitlines())
                row.update(cds_depth_ratio=round(tot / cds_len / base[run], 3), cds_ratio_ci="", copy_call="",
                           depth_flags="", depth_source="own bedcov / BUSCO bedcov baseline (raw, not GC-corrected)")
            cls = Counter(s["class"])
            for c in ["fixed_alt", "PSV_candidate", "polymorphic_single_copy", "intermediate_AF_depth_ambiguous",
                      "sample_specific_in_collapsed", "library_discordant_in_collapsed", "multimap_only", "low_frequency",
                      "low_depth", "ref", "reference_N_artifact"]:
                row[f"n_{c}"] = cls.get(c, 0)
            row["n_sites_called_any_run"] = s[["contig", "pos", "ref", "alt"]].drop_duplicates().shape[0]
            v = s[s["class"].isin(VARIANT_CLASSES)]
            for c in ["fixed_alt", "PSV_candidate", "polymorphic_single_copy", "sample_specific_in_collapsed",
                      "library_discordant_in_collapsed"]:
                vv = v[v["class"] == c]
                row[f"{c}_syn"] = int(vv.consequence.fillna("").str.startswith("synonymous").sum())
                row[f"{c}_nonsyn"] = int(vv.consequence.fillna("").str.contains("nonsynonymous|stop|start").sum())
                row[f"{c}_frameshift_or_inframe"] = int(vv.consequence.fillna("").str.contains("frameshift|inframe").sum())
            aa = v[v.aa_change.notna() & (v.aa_change != "")]
            byreg = defaultdict(list)
            for aa_, reg, cl in zip(aa.aa_change, aa.protein_region, aa["class"]):
                byreg[str(reg)].append(f"{aa_}({cl})")
            row["aa_changes_by_region"] = "; ".join(f"{k}: {','.join(v_)}" for k, v_ in sorted(byreg.items()))
            fx = s[s.site_fixed_mex_vs_peru.fillna("").astype(str).str.len() > 0][["pos", "ref", "alt", "site_fixed_mex_vs_peru"]].drop_duplicates()
            row["candidate_fixed_mex_vs_peru"] = "; ".join(f"{r.pos}{r.ref}>{r.alt}:{r.site_fixed_mex_vs_peru}" for r in fx.itertuples())
            sh = s[s.site_af_shift_mex_vs_peru.fillna(False).astype(bool)][["pos", "ref", "alt", "af_diff_SRR646564_minus_mex"]].drop_duplicates()
            row["af_shift_mex_vs_peru_sites"] = "; ".join(f"{r.pos}{r.ref}>{r.alt}({r.af_diff_SRR646564_minus_mex:+.2f})" for r in sh.itertuples())
            pa = s.site_peru_runs_agree.dropna()
            row["peru_runs_agree_all_sites"] = bool(pa.all()) if len(pa) else ""
            row["verdict"] = verdict(row, run)
            rows.append(row)
    G = pd.DataFrame(rows)
    G.to_csv(RES / "isolate_genotypes.tsv", sep="\t", index=False)
    return G


def verdict(row, run):
    nfix, npsv = row["n_fixed_alt"], row["n_PSV_candidate"]
    npoly, nss = row["n_polymorphic_single_copy"], row["n_sample_specific_in_collapsed"]
    namb, nmm = row["n_intermediate_AF_depth_ambiguous"], row["n_multimap_only"]
    nld = row["n_low_depth"]
    nlib = row["n_library_discordant_in_collapsed"]
    r = row["cds_depth_ratio"]
    nvar = nfix + npsv + npoly + nss + namb + nmm + nlib
    parts = []
    if run in fc.ZAMBIA:
        return f"Zambia 0.43x: {row['n_sites_called_any_run'] - nld} of {row['n_sites_called_any_run']} sites with >= 5 reads; presence only"
    if nvar == 0:
        if row["n_sites_called_any_run"] == 0:
            return "identical to reference in all runs (no variant called within locus +- 2 kb)"
        return f"no variant in this run ({row['n_sites_called_any_run']} sites variable in other runs/low frequency/low depth)"
    if pd.notna(r) and r >= 1.5:
        parts.append(f"collapsed (CDS ratio {r:.2f}): {npsv} PSV-candidate sites")
    elif npsv:
        parts.append(f"{npsv} PSV-candidate sites (window-level collapse)")
    if npoly:
        parts.append(f"{npoly} intermediate-AF sites at single-copy depth")
    if namb:
        parts.append(f"{namb} intermediate-AF sites at ambiguous depth")
    if nss:
        parts.append(f"{nss} isolate-specific sites within collapsed sequence")
    if nlib:
        parts.append(f"{nlib} Peru-Illumina sites also in Mexican 454 (library discordance, not isolate-specific)")
    if nfix:
        parts.append(f"{nfix} fixed-alt sites")
    if nmm:
        parts.append(f"{nmm} MAPQ0-only")
    if row["candidate_fixed_mex_vs_peru"]:
        parts.append(f"candidate fixed Mexico-vs-Peru: {row['candidate_fixed_mex_vs_peru']}")
    else:
        parts.append("no candidate fixed Mexico-vs-Peru difference")
    return "; ".join(parts)


# ---------------------------------------------------------------------------------------------
def named_matrix(V):
    N = V[V.primary_locus.isin(fc.NAMED)].copy()
    key = ["primary_locus", "named_antigen", "contig", "pos", "ref", "alt", "type", "feature", "cds_pos", "aa_change",
           "consequence", "protein_region", "site_fixed_mex_vs_peru", "psv_shared_all_illumina",
           "site_af_shift_mex_vs_peru", "published_carry_alt", "published_carry_ref"]
    for k in key:
        N[k] = N[k].fillna("")
    af = N.pivot_table(index=key, columns="run", values="af_q0", aggfunc="first")
    af.columns = [f"AF_{c}" for c in af.columns]
    af20 = N.pivot_table(index=key, columns="run", values="af_q20", aggfunc="first")
    af20.columns = [f"AFq20_{c}" for c in af20.columns]
    dp = N.pivot_table(index=key, columns="run", values="dp_q0", aggfunc="first")
    dp.columns = [f"DP_{c}" for c in dp.columns]
    cl = N.pivot_table(index=key, columns="run", values="class", aggfunc="first")
    cl.columns = [f"class_{c}" for c in cl.columns]
    # round-1 columns k_over_n_Mexico / copies_per_diploid_Mexico (integers from the GA IIx depth only, e.g. TSOL18 =
    # 16 per diploid) are no longer written (final integration 2026-12-13; registered in r2_superseded_files.tsv)
    M = pd.concat([af, af20, dp, cl], axis=1).reset_index()
    order = [f"AF_{r}" for r in fc.RUNS] + [f"AFq20_{r}" for r in fc.RUNS] + [f"DP_{r}" for r in fc.RUNS] + \
            [f"class_{r}" for r in fc.RUNS]
    M = M[key + order]
    M["count_definition"] = fc.R1_COUNT_DEFINITION   # labelled counts (final integration, 2026-12-13)
    M.to_csv(RES / "named_antigen_site_matrix.tsv", sep="\t", index=False)
    # plot data: named antigens, all sites within the locus span (CDS sites carry protein positions)
    F = N[N.feature.isin(["CDS", "intron", "UTR_or_flank"])].copy()
    # residue number: "H69Y" -> 69; indels "del2bp@aa157" -> 157 (the number after "@aa", not the indel length)
    F["aa_pos"] = F.aa_change.str.extract(r"(?:.*@aa)?(\d+)")[0]
    for k_ in ["cds_pos", "aa_pos", "aa_change", "protein_region"]:
        F[k_] = F[k_].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    P = F.pivot_table(index=["primary_locus", "named_antigen", "contig", "pos", "ref", "alt", "feature", "cds_pos",
                             "aa_pos", "aa_change", "protein_region"], columns="run", values="af_q0",
                      aggfunc="first").reset_index()
    P.columns = [c if c not in fc.RUNS else f"AF_{c}" for c in P.columns]
    cls = N[N.run == "SRR524725"].set_index(["contig", "pos", "ref", "alt"])["class"]
    cls2 = N[N.run == "SRR646564"].set_index(["contig", "pos", "ref", "alt"])["class"]
    P["class_Mexico"] = [cls.get((r.contig, r.pos, r.ref, r.alt), "") for r in P.itertuples()]
    P["class_Peru_SRR646564"] = [cls2.get((r.contig, r.pos, r.ref, r.alt), "") for r in P.itertuples()]
    P["count_definition"] = fc.R1_COUNT_DEFINITION   # AF_* = alt / depth under this rule (final integration, 2026-12-13)
    P.to_csv(RES / "fig_variant_map_data.tsv", sep="\t", index=False)
    return M


def psv_vs_depth(V, G):
    rows = []
    for run in fc.ILLUMINA:
        g = G[(G.run == run)].copy()
        g["n_intermediate"] = g.n_PSV_candidate + g.n_polymorphic_single_copy + g.n_intermediate_AF_depth_ambiguous + \
            g.n_sample_specific_in_collapsed + g.n_library_discordant_in_collapsed
        g["intermediate_per_kb"] = g.n_intermediate / g.region_kb
        g = g[g.cds_depth_ratio.notna()]
        rho = spearmanr(g.cds_depth_ratio, g.intermediate_per_kb)[0]  # effect size only; no p (round 2, S3-14)
        for lo, hi, lab in [(0, 0.5, "<0.5"), (0.5, 1.5, "0.5-1.5"), (1.5, 2.5, "1.5-2.5"), (2.5, 5, "2.5-5"),
                            (5, 1e9, ">=5")]:
            gg = g[(g.cds_depth_ratio >= lo) & (g.cds_depth_ratio < hi)]
            rows.append(dict(run=run, cds_ratio_bin=lab, n_loci=len(gg),
                             loci_with_any_intermediate_site=int((gg.n_intermediate > 0).sum()),
                             median_intermediate_per_kb=round(gg.intermediate_per_kb.median(), 3) if len(gg) else np.nan,
                             mean_intermediate_per_kb=round(gg.intermediate_per_kb.mean(), 3) if len(gg) else np.nan,
                             total_intermediate_sites=int(gg.n_intermediate.sum()),
                             spearman_rho_all_loci=round(rho, 3), n_loci_total=len(g)))  # round 2: no p
    T = pd.DataFrame(rows)
    T.to_csv(RES / "psv_vs_depth.tsv", sep="\t", index=False)
    return T


def main():
    V = pd.read_csv(RES / "variants_family_loci.tsv", sep="\t", low_memory=False)
    G = locus_summary(V)
    print("isolate_genotypes", G.shape, flush=True)
    M = named_matrix(V)
    print("named matrix", M.shape, flush=True)
    T = psv_vs_depth(V, G)
    print(T.to_string(), flush=True)
    P, pubs = published_support(V)
    print("published diffs", P.shape, flush=True)
    AB = tsol16_ab(pubs)
    print(AB.to_string() if len(AB) else "no TSOL16A/B alignment", flush=True)
    A = assembly_check(V)
    print(A.read_check.value_counts().to_string(), flush=True)


if __name__ == "__main__":
    main()
