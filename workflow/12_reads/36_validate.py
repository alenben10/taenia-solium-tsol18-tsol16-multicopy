#!/usr/bin/env python
"""36: validation of the site table (agent C2).
1. own pysam allele counts vs bcftools mpileup AD (same filters: BQ>=20, no BAQ, dups excluded) - all
   Illumina SNVs, both MAPQ modes, and all 7 runs (allruns_q*.mpileup_at_sites.vcf.gz).
2. own counts vs `samtools mpileup -B -Q 20 -q 0|20` (default --ff UNMAP,SECONDARY,QCFAIL,DUP,
   overlap removal on) parsed from the base column, at 40 random SNVs x 7 runs (seeded).
3. hand-derived codon annotations at named sites (expected values derived by hand from the curated
   exon coordinates in tsol_curated.gff3; see README) vs the annotator.
4. freebayes (pooled-continuous) vs bcftools on the named-antigen contigs.
Writes data/reads/variants/family/validation_*.tsv and prints a summary.
"""
import importlib.util
import random
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

_s = importlib.util.spec_from_file_location("fc", Path(__file__).with_name("39_family_common.py"))
fc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(fc)
OUT = fc.VARDIR
SAM = f"{fc.ENVBIN}/samtools"


def bcf_ad(path, samples=None):
    vf = pysam.VariantFile(str(path))
    res = {}
    for r in vf:
        for i, a in enumerate(r.alts or []):
            if a == "<*>":
                continue
            for s in vf.header.samples:
                ad = r.samples[s]["AD"]
                res[(r.chrom, r.pos, r.ref, a, s)] = (ad[0], ad[i + 1])
    return res


def mpileup_counts(run, contig, pos, ref, alt, q):
    out = subprocess.run([SAM, "mpileup", "-A", "-B", "-Q", "20", "-q", str(q), "-d", "0", "-f", str(fc.REF),
                          "-r", f"{contig}:{pos}-{pos}", str(fc.FAMBAMDIR / f"{run}.family.bam")],
                         capture_output=True, text=True).stdout.strip()
    if not out:
        return 0, 0
    bases = out.split("\t")[4]
    bases = re.sub(r"\^.", "", bases).replace("$", "")
    # remove indel strings
    clean, i = [], 0
    while i < len(bases):
        c = bases[i]
        if c in "+-":
            m = re.match(r"[+-](\d+)", bases[i:])
            i += len(m.group(0)) + int(m.group(1))
            continue
        clean.append(c)
        i += 1
    nref = sum(1 for c in clean if c in ".,")
    nalt = sum(1 for c in clean if c.upper() == alt.upper())
    return nref, nalt


def main():
    V = pd.read_csv(fc.RES / "variants_family_loci.tsv", sep="\t", low_memory=False)
    rows = []
    # 1. bcftools AD
    for q in (0, 20):
        ad = bcf_ad(OUT / f"allruns_q{q}.mpileup_at_sites.vcf.gz")
        for r in V[V.type == "SNV"].itertuples():
            k = (r.contig, r.pos, r.ref, r.alt, r.run)
            if k in ad:
                br, ba = ad[k]
                rows.append(dict(check="pysam_vs_bcftools_AD", mapq=q, run=r.run, contig=r.contig, pos=r.pos,
                                 own_ref=getattr(r, f"ref_q{q}"), own_alt=getattr(r, f"alt_q{q}"), other_ref=br,
                                 other_alt=ba))
    A = pd.DataFrame(rows)
    A["diff_ref"] = A.own_ref - A.other_ref
    A["diff_alt"] = A.own_alt - A.other_alt
    A.to_csv(OUT / "validation_counts_vs_bcftools.tsv", sep="\t", index=False)
    s1 = A.groupby(["mapq", "run"]).apply(lambda d: pd.Series(dict(
        n=len(d), exact_both=(d.diff_ref.eq(0) & d.diff_alt.eq(0)).mean(),
        within2=((d.diff_ref.abs() <= 2) & (d.diff_alt.abs() <= 2)).mean(),
        af_corr=np.corrcoef(d.own_alt / (d.own_ref + d.own_alt).clip(lower=1),
                            d.other_alt / (d.other_ref + d.other_alt).clip(lower=1))[0, 1])), include_groups=False)
    print(s1.round(4).to_string())
    s1.to_csv(OUT / "validation_counts_vs_bcftools_summary.tsv", sep="\t")
    # 2. samtools mpileup at 40 random SNVs
    random.seed(7)
    snv = V[(V.type == "SNV") & (V.run == "SRR524725")][["contig", "pos", "ref", "alt"]].drop_duplicates()
    pick = snv.sample(40, random_state=7)
    rows = []
    for r in pick.itertuples():
        for run in fc.RUNS:
            v = V[(V.contig == r.contig) & (V.pos == r.pos) & (V.alt == r.alt) & (V.run == run)].iloc[0]
            for q in (0, 20):
                nr, na = mpileup_counts(run, r.contig, r.pos, r.ref, r.alt, q)
                rows.append(dict(run=run, contig=r.contig, pos=r.pos, ref=r.ref, alt=r.alt, mapq=q,
                                 own_ref=v[f"ref_q{q}"], own_alt=v[f"alt_q{q}"], mpileup_ref=nr, mpileup_alt=na))
    M = pd.DataFrame(rows)
    M["exact"] = (M.own_ref == M.mpileup_ref) & (M.own_alt == M.mpileup_alt)
    M["max_absdiff"] = np.maximum((M.own_ref - M.mpileup_ref).abs(), (M.own_alt - M.mpileup_alt).abs())
    M.to_csv(OUT / "validation_counts_vs_samtools_mpileup.tsv", sep="\t", index=False)
    print("samtools mpileup: exact", M.exact.mean().round(3), "max abs diff", M.max_absdiff.max(),
          "median abs diff", M.max_absdiff.median())
    # 3. hand-checked codons (expected derived by hand from tsol_curated.gff3 exon coordinates)
    hand = [
        # contig, pos, alt, expected cds_pos, codon_ref, codon_alt, aa_change, derivation
        ("pathogen_TSM_contig_01408", 2240, "T", 205, "CAC", "TAC", "H69Y",
         "L050 (+): exon1 1843-1894 = 52 nt; 2240-2088+1 = 153 -> cds 205 -> codon 69, 1st base"),
        ("pathogen_TSM_contig_02541", 4602, "T", 110, "ACG", "ATG", "T37M",
         "L079 (+): exon1 3245-3314 = 70 nt; 4602-4563+1 = 40 -> cds 110 -> codon 37, 2nd base"),
        ("pathogen_TSM_contig_02541", 4604, "C", 112, "TAT", "CAT", "Y38H",
         "L079 (+): cds 112 -> codon 38, 1st base"),
        ("pathogen_TSM_contig_04413", 1046, "T", 58, "GAG", "AAG", "E20K",
         "L119 (-): exon1 = 1034-1103; 1103-1046+1 = 58 -> codon 20, 1st base; plus-strand 1044-1046 CTC -> minus GAG; C>T plus = G>A minus"),
        ("pathogen_TSM_contig_00794", 36317, "T", 551, "ACT", "ATT", "T184I",
         "L014 (+): exon1 35248-35548 = 301 nt; 36317-36068+1 = 250 -> cds 551 -> codon 184, 2nd base; 36316-36318 = ACT"),
    ]
    rows = []
    cds = fc.read_fasta(fc.ROOT / "results/antigen_family/tsol_curated.cds.fna")
    for c, p, a, ecp, ecr, eca, eaa, how in hand:
        v = V[(V.contig == c) & (V.pos == p) & (V.alt == a) & (V.run == "SRR524725")]
        if not len(v):
            rows.append(dict(contig=c, pos=p, status="site_not_in_table"))
            continue
        v = v.iloc[0]
        loc = v.primary_locus
        cs = cds.get(loc, "")
        cp = int(v.cds_pos) if pd.notna(v.cds_pos) else None
        codon_from_cds = cs[(cp - 1) // 3 * 3:(cp - 1) // 3 * 3 + 3] if cp else ""
        rows.append(dict(contig=c, pos=p, alt=a, locus=loc, annot_cds_pos=cp, expected_cds_pos=ecp,
                         annot_codon=f"{v.codon_ref}>{v.codon_alt}", expected_codon=f"{ecr}>{eca}",
                         codon_in_curated_cds_fna=codon_from_cds, annot_aa=v.aa_change, expected_aa=eaa,
                         consequence=v.consequence, region=v.protein_region, derivation=how,
                         status="OK" if (v.aa_change == eaa and (ecp is None or cp == ecp) and
                                         (ecr is None or v.codon_ref == ecr) and codon_from_cds == v.codon_ref) else "MISMATCH"))
    H = pd.DataFrame(rows)
    H.to_csv(OUT / "validation_codon_handcheck.tsv", sep="\t", index=False)
    print(H[["contig", "pos", "annot_cds_pos", "expected_cds_pos", "annot_codon", "codon_in_curated_cds_fna",
             "annot_aa", "expected_aa", "status"]].to_string())
    # 4. freebayes vs bcftools on named contigs (sites with AF >= 0.1 and >= 3 alt reads in >= 1 Illumina run)
    named = sorted(set(l.strip().split("\t")[0] for l in open(OUT / "named_regions.bed")))
    rows = []
    for scope in ("named_contigs", "all_calling_regions"):
      for q in (0, 20):
        fb = pysam.VariantFile(str(OUT / f"illumina_q{q}.freebayes.vcf.gz"))
        fbs = {}
        for r in fb:
            if scope == "named_contigs" and r.chrom not in named:
                continue
            for i, a in enumerate(r.alts or []):
                if a in ("*", "<*>") or "N" in r.ref.upper() or "N" in a.upper():
                    continue
                fbs[(r.chrom, r.pos, r.ref, a)] = 1
        bc = V[V.run.isin(fc.ILLUMINA) & V[f"called_q{q}"].astype(bool) & ~V["class"].eq("reference_N_artifact")]
        if scope == "named_contigs":
            bc = bc[bc.contig.isin(named)]
        good = bc.groupby(["contig", "pos", "ref", "alt"]).apply(
            lambda d: ((d[f"af_q{q}"] >= 0.1) & (d[f"alt_q{q}"] >= 3)).any(), include_groups=False)
        bset = set(good[good].index)
        fset = set(fbs)
        # freebayes-only sites: how many reach AF >= 0.1 with >= 3 alt reads in our own counts?
        Vi = V[V.run.isin(fc.ILLUMINA)].set_index(["contig", "pos", "ref", "alt"])
        fo = fset - bset
        fo_ok = sum(1 for k in fo if k in Vi.index and ((Vi.loc[[k]][f"af_q{q}"] >= 0.1) & (Vi.loc[[k]][f"alt_q{q}"] >= 3)).any())
        rows.append(dict(scope=scope, mapq=q, bcftools_sites_AFge0p1=len(bset), freebayes_sites=len(fset),
                         both=len(bset & fset), bcftools_only=len(bset - fset), freebayes_only=len(fo),
                         freebayes_only_with_own_AFge0p1_alt3=fo_ok,
                         bcftools_only_list=";".join(f"{c}:{p}{r}>{a}" for c, p, r, a in sorted(bset - fset)),
                         freebayes_only_list=";".join(f"{c}:{p}{r}>{a}" for c, p, r, a in sorted(fo))))
    F = pd.DataFrame(rows)
    F.to_csv(OUT / "validation_freebayes_vs_bcftools.tsv", sep="\t", index=False)
    print(F[["scope", "mapq", "bcftools_sites_AFge0p1", "freebayes_sites", "both", "bcftools_only", "freebayes_only",
             "freebayes_only_with_own_AFge0p1_alt3"]].to_string())


if __name__ == "__main__":
    main()
