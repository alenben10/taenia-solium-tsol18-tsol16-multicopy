#!/usr/bin/env python
"""75: do the two published T. saginata TSA18 "genotypes" co-occur within one read set?  (round 2, S1-04 / S2-06)
plus within-sample variant fractions at the 18K loci of T. saginata, T. asiatica and the T. multiceps units.

INTERPRETATION RULE - written into this header on 2026-12-12 BEFORE any read count at TSA18 was looked at
(copied from the brief of sub-team B2-copy-number; not changed afterwards):
  * Both forms present at copy-like fractions (each >= ~10 % of fragments at most diagnostic sites, consistent between
    the two libraries, linked on fragments)  ->  "both published TSA18 forms occur in the reads of the sequenced
    isolate; they are copies (or the sample is a pool - the record does not say how many worms)".
  * Only one form present  ->  "one form only in this isolate: consistent with allelic or isolate-specific forms; the
    question stays open".
  * Anything else  ->  describe.
  Caveats stated with the result: a BioSample may be several worms; heterozygosity would give a form at ~50 % of
  fragments at every site (and the genome-wide heterozygous-site signal of 74 / 72 says whether such sites are common),
  whereas a 1-in-N copy gives a fraction near 1/N; fractions are also biased by mapping (reads of a diverged
  unassembled copy may not map to the assembled locus).

stage 'records' (no reads):
  Reads the GenBank records of the 18K (TSA18 / HP6) genes on disk: X95983.2, AJ319900.1, HQ318711.1, HQ318712.1,
  HQ318713.1 from data/antigen_family/refseqs/published_nuccore.gb and X98577.1 (fetched once with plain curl, see
  README; data/reads_xspecies/tsag/genbank/X98577.1.gb).  Records what each record says (organism, mol_type, isolate,
  clone, country, note, definition, reference, CDS location) and assigns a form FROM THE SEQUENCES: pairwise protein
  differences (global alignment, BLOSUM62); records with identical proteins form one group.
  -> results/read_based/r2_tsa18_genbank_records.tsv; data/reads_xspecies/tsag/genbank/tsa18_records.fa (whole
     records; used by 70 as k-mer targets for tsag and tasi)
stage 'analyse' (needs 72 and the baited BAMs of 73):
  1. diagnostic sites: the form-A genomic record AJ319900.1 and the form-B genomic record HQ318711.1 are each aligned
     (Biopython PairwiseAligner, local, match 2 / mismatch -3 / gap -5 / extend -2) to the assembly's 18K locus region
     (tsag:L115 +- 2 kb); every column where the two records differ and both align is a diagnostic site (SNV or indel);
     the assembly base and the coding consequence (codon / amino acid in each form, from each record's CDS feature)
     are listed.  -> r2_tsag_tsa18_diagnostic_sites.tsv
  2. read support in EACH T. saginata library (baited BAM, duplicates / secondary / supplementary / QC-fail excluded,
     base quality >= 20, MAPQ >= 0 and >= 20 reported separately): fragments (query name, counted once; if the two mates
     disagree the fragment is 'conflict') carrying the form-A base, the form-B base, another base; per site and pooled;
     exact (Clopper-Pearson) 95 % interval of the form-B fraction.  Fragment haplotypes over >= 2 diagnostic SNVs:
     counts of all-A, all-B and mixed fragments.  -> r2_tsag_tsa18_read_support.tsv
  3. mapping-free: form-specific canonical 25-mers (present in every record of one form, absent from every record of the
     other form) counted in the reads by 71 (they are targets 'TSA18REC|...' of 70); copies per haploid genome = median
     read count / the run's BUSCO baseline (72), with the per-gene null interval.  Rows in r2_tsag_tsa18_read_support.tsv
     (evidence = kmer).
  4. within-sample variants at the 18K loci: every position of the T. saginata and T. asiatica 18K unit hits, and of
     the T. multiceps arm-1 units A1-2..A1-5 pooled at homologous positions (period 5,366 bp; arm 2 is identical and
     its reads are placed at random between the arms), with >= 20 fragments (MAPQ >= 0, base quality >= 20) and a minor
     base in >= 3 fragments and >= 5 % -> r2_xsp_18K_within_sample_variants.tsv.  T. multiceps arm-difference sites
     (data/reads_xspecies/unit_align/arm_differences_sites.tsv, J segments) are counted in the Illumina reads ->
     r2_tmul_illumina_arm_differences.tsv.
Command (repo root): nice -n 10 python workflow/12_reads/75_tsag_tsa18_forms.py records
                     nice -n 10 python workflow/12_reads/75_tsag_tsa18_forms.py analyse
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from scipy.stats import beta

_s = importlib.util.spec_from_file_location("cn", Path(__file__).with_name("79_xsp_cn_common.py"))
cn = importlib.util.module_from_spec(_s)
_s.loader.exec_module(cn)

GB_LOCAL = cn.REPO / "data/antigen_family/refseqs/published_nuccore.gb"
GBDIR = cn.XDIR / "tsag" / "genbank"
X98577 = GBDIR / "X98577.1.gb"
REC_FA = GBDIR / "tsa18_records.fa"
RECS = ["X98577.1", "X95983.2", "AJ319900.1", "HQ318711.1", "HQ318712.1", "HQ318713.1"]
OUT_REC = cn.RES / "r2_tsa18_genbank_records.tsv"
OUT_SITES = cn.RES / "r2_tsag_tsa18_diagnostic_sites.tsv"
OUT_SUP = cn.RES / "r2_tsag_tsa18_read_support.tsv"
OUT_VAR = cn.RES / "r2_xsp_18K_within_sample_variants.tsv"
OUT_ARM = cn.RES / "r2_tmul_illumina_arm_differences.tsv"
TSAG_LOCUS = ("Scaffold00136", 184845, 186252, "-")   # tsag:L115 (18K), locus_membership_r1
PAD = 2000


def log(*a):
    print("[75]", *a, file=sys.stderr, flush=True)


def load_records():
    recs = {r.id: r for r in SeqIO.parse(str(GB_LOCAL), "genbank") if r.id in RECS}
    if X98577.exists():
        recs.update({r.id: r for r in SeqIO.parse(str(X98577), "genbank")})
    return {k: recs[k] for k in RECS if k in recs}


def cds_of(r):
    for f in r.features:
        if f.type == "CDS":
            return f
    return None


def q1(f, k):
    return ";".join(f.qualifiers.get(k, [])) if f is not None else ""


def records():
    R = load_records()
    missing = [k for k in RECS if k not in R]
    if missing:
        log("missing records:", missing)
    prot = {k: q1(cds_of(r), "translation") for k, r in R.items()}
    al = Align.PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")

    def pdiff(a, b):
        x = al.align(a, b)[0]
        cols = [(u, v) for u, v in zip(x[0], x[1]) if u != "-" and v != "-"]
        return sum(u != v for u, v in cols), len(cols)

    # groups of identical proteins (over the aligned part; X98577 is 5'-partial)
    groups = []
    for k in R:
        for g in groups:
            if pdiff(prot[k], prot[g[0]])[0] == 0:
                g.append(k)
                break
        else:
            groups.append([k])
    rows = []
    for k, r in R.items():
        src = [f for f in r.features if f.type == "source"][0]
        c = cds_of(r)
        d = {}
        for g in groups:
            dd, nc = pdiff(prot[k], prot[g[0]])
            d["/".join(g)] = f"{dd}/{nc}"
        refs = "; ".join(f"{x.authors.split(',')[0]} {x.journal}" for x in r.annotations.get("references", []))
        rows.append(dict(accession=k, organism=q1(src, "organism"), mol_type=q1(src, "mol_type"),
                         isolate=q1(src, "isolate"), clone=q1(src, "clone"), country=q1(src, "country"),
                         host=q1(src, "host"), note=q1(src, "note") + ("|" + q1(c, "note") if q1(c, "note") else ""),
                         definition=r.description, references=refs, record_length=len(r.seq),
                         cds_location=str(c.location) if c else "", protein_length=len(prot[k]),
                         protein=prot[k], protein_differences_to_groups=";".join(f"{g}:{v}" for g, v in d.items())))
    df = pd.DataFrame(rows)
    sag = df[df.organism == "Taenia saginata"]
    gA = [g for g in groups if "X98577.1" in g or "X95983.2" in g][0]
    gB = [g for g in groups if "HQ318711.1" in g][0]
    nAB = pdiff(prot[gA[0]], prot["HQ318711.1"])
    df["form_assignment"] = df.accession.map(
        lambda a: ("form A (TSA18 / HP6 records; identical protein)" if a in gA else
                   "form B (Gonzalez et al. 2011 isolate 8)" if a in gB else
                   "not a T. saginata form: " + df.set_index("accession").loc[a, "organism"]))
    df["how_assigned"] = (f"pairwise protein alignment: T. saginata records fall into two groups with identical proteins "
                          f"within each group; the groups differ at {nAB[0]} of {nAB[1]} aligned residues = the 21 "
                          f"amino-acid differences reported by Gonzalez et al. 2011; which record that paper called "
                          f"genotype 1 or 2 is not stated in the records")
    cn.RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_REC, sep="\t", index=False)
    GBDIR.mkdir(parents=True, exist_ok=True)
    with open(REC_FA, "w") as fh:
        for k, r in R.items():
            fh.write(f">{k}\n{str(r.seq).upper()}\n")
    log(f"groups: {groups}; form A vs B protein differences {nAB}")


# ================================================================================================= analyse
def local_map(rec_seq, ref_seq):
    """Map record positions (0-based) -> ref positions (0-based) via a local alignment; returns dict and the alignment."""
    al = Align.PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    best = None
    for strand, s in (("+", rec_seq), ("-", str(Seq(rec_seq).reverse_complement()))):
        a = al.align(s, ref_seq)[0]
        if best is None or a.score > best[0].score:
            best = (a, strand, s)
    a, strand, s = best
    m = {}
    for (qs, qe), (ts, te) in zip(*a.aligned):
        for i in range(qe - qs):
            qpos = qs + i
            rpos = len(rec_seq) - 1 - qpos if strand == "-" else qpos
            m[rpos] = ts + i
    return m, strand, a


def fragment_bases(bam, contig, pos0, minmq, minbq=20):
    """query_name -> base (fragments counted once; mates disagreeing -> 'conflict')."""
    out = {}
    for col in bam.pileup(contig, pos0, pos0 + 1, truncate=True, min_base_quality=minbq, min_mapping_quality=minmq,
                          stepper="nofilter", max_depth=1000000, ignore_orphans=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or a.is_unmapped:
                continue
            if a.mapping_quality < minmq:
                continue
            if pr.is_del or pr.is_refskip:
                b = "-"
            else:
                if a.query_qualities[pr.query_position] < minbq:
                    continue
                b = a.query_sequence[pr.query_position]
            if a.query_name in out and out[a.query_name] != b:
                out[a.query_name] = "conflict"
            else:
                out[a.query_name] = b
    return out


def cp(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return float(lo), float(hi)


def diagnostic_sites():
    R = load_records()
    fa = pysam.FastaFile(str(cn.SPECIES["tsag"]["fa"]))
    c, s, e, st = TSAG_LOCUS
    rs, re_ = s - PAD, e + PAD
    ref = fa.fetch(c, rs - 1, re_).upper()
    maps = {}
    for k in ("AJ319900.1", "HQ318711.1", "X95983.2", "X98577.1"):
        m, strand, a = local_map(str(R[k].seq).upper(), ref)
        maps[k] = (m, strand)
        log(f"{k}: aligned to the assembly 18K region on {strand}, {len(m)} record bases mapped, score {a.score}")
    # inverse maps: genome pos -> record pos
    inv = {k: {g: r for r, g in m.items()} for k, (m, _) in maps.items()}
    seqA, seqB = str(R["AJ319900.1"].seq).upper(), str(R["HQ318711.1"].seq).upper()
    cdsA, cdsB = cds_of(R["AJ319900.1"]), cds_of(R["HQ318711.1"])

    def rec_cds_info(rec, f, rpos):
        """codon index and codon (record orientation) of record position rpos if in the CDS."""
        if f is None:
            return None
        offs = 0
        parts = f.location.parts
        cstart = int(f.qualifiers.get("codon_start", ["1"])[0]) - 1
        for p in parts:
            if p.start <= rpos < p.end:
                ci = offs + (rpos - p.start) - cstart
                if ci < 0:
                    return None
                cds = "".join(str(rec.seq[q.start:q.end]).upper() for q in parts)[cstart:]
                k = ci // 3
                cod = cds[3 * k:3 * k + 3]
                return k + 1, ci % 3 + 1, cod
            offs += p.end - p.start
        return None

    rows = []
    common = sorted(set(inv["AJ319900.1"]) & set(inv["HQ318711.1"]))
    # SNVs at shared genome columns
    for gpos in common:
        ra, rb = inv["AJ319900.1"][gpos], inv["HQ318711.1"][gpos]
        ba, bb = seqA[ra], seqB[rb]
        if ba == bb:
            continue
        rows.append(dict(site_type="SNV", genome_pos=rs + gpos, ra=ra, rb=rb, ba=ba, bb=bb))
    # indels: genome columns covered by one record only, inside the span covered by both
    lo_, hi_ = max(min(inv["AJ319900.1"]), min(inv["HQ318711.1"])), min(max(inv["AJ319900.1"]), max(inv["HQ318711.1"]))
    for gpos in range(lo_, hi_ + 1):
        ina, inb = gpos in inv["AJ319900.1"], gpos in inv["HQ318711.1"]
        if ina != inb:
            rows.append(dict(site_type="indel (column in one record only)", genome_pos=rs + gpos,
                             ra=inv["AJ319900.1"].get(gpos), rb=inv["HQ318711.1"].get(gpos),
                             ba=seqA[inv["AJ319900.1"][gpos]] if ina else "-",
                             bb=seqB[inv["HQ318711.1"][gpos]] if inb else "-"))
    out = []
    for i, r in enumerate(sorted(rows, key=lambda x: x["genome_pos"])):
        g0 = r["genome_pos"] - 1
        asm_b = fa.fetch(c, g0, g0 + 1).upper()
        # bases in genome (+) orientation
        flip = maps["AJ319900.1"][1] == "-"
        gA = cn.rc(r["ba"]) if (flip and r["ba"] != "-") else r["ba"]
        gB = cn.rc(r["bb"]) if ((maps["HQ318711.1"][1] == "-") and r["bb"] != "-") else r["bb"]
        ia = rec_cds_info(R["AJ319900.1"], cdsA, r["ra"]) if r["ra"] is not None else None
        ib = rec_cds_info(R["HQ318711.1"], cdsB, r["rb"]) if r["rb"] is not None else None
        region = "CDS" if (ia or ib) else "non-coding (intron / UTR / flank)"
        cons = ""
        if ia and ib and r["site_type"] == "SNV":
            aa_a, aa_b = str(Seq(ia[2]).translate()), str(Seq(ib[2]).translate())
            cons = (f"codon {ia[0]} (form A) / {ib[0]} (form B): {ia[2]}>{ib[2]} {aa_a}{ia[0]}{aa_b}"
                    + (" (synonymous)" if aa_a == aa_b else " (non-synonymous)"))
        # other records at this column
        oth = {}
        for k in ("X95983.2", "X98577.1"):
            rp = inv[k].get(g0 - (rs - 1))
            b = str(R[k].seq).upper()[rp] if rp is not None else "NA"
            oth[k] = (cn.rc(b) if maps[k][1] == "-" and b not in ("NA",) else b)
        out.append(dict(site_id=f"D{i + 1:03d}", site_type=r["site_type"], contig=c, pos=r["genome_pos"],
                        assembly_base=asm_b, formA_base_genome=gA, formB_base_genome=gB,
                        assembly_matches=("form A" if asm_b == gA else "form B" if asm_b == gB else "neither"),
                        AJ319900_pos=(r["ra"] + 1 if r["ra"] is not None else "NA"),
                        HQ318711_pos=(r["rb"] + 1 if r["rb"] is not None else "NA"),
                        X95983_base_genome=oth["X95983.2"], X98577_base_genome=oth["X98577.1"],
                        region=region, coding_consequence=cons))
    D = pd.DataFrame(out)
    D.to_csv(OUT_SITES, sep="\t", index=False)
    log(f"diagnostic sites: {len(D)} ({(D.site_type == 'SNV').sum()} SNV; "
        f"{(D.region == 'CDS').sum()} in CDS); assembly matches: {D.assembly_matches.value_counts().to_dict()}")
    return D


def read_support(D):
    rows = []
    snv = D[D.site_type == "SNV"]
    for run in cn.SPECIES["tsag"]["runs"]:
        bp = cn.wdir("tsag") / "bam" / f"{run}.bam"
        if not bp.exists():
            continue
        bam = pysam.AlignmentFile(str(bp))
        for mq in (0, 20):
            frag = defaultdict(dict)
            totA = totB = totO = 0
            for _, r in snv.iterrows():
                fb = fragment_bases(bam, r.contig, r.pos - 1, mq)
                a = sum(1 for b in fb.values() if b == r.formA_base_genome)
                b_ = sum(1 for b in fb.values() if b == r.formB_base_genome)
                o = sum(1 for b in fb.values() if b not in (r.formA_base_genome, r.formB_base_genome))
                for qn, b in fb.items():
                    frag[qn][r.site_id] = "A" if b == r.formA_base_genome else "B" if b == r.formB_base_genome else "o"
                totA += a; totB += b_; totO += o
                lo, hi = cp(b_, a + b_)
                rows.append(dict(run=run, evidence="fragments at site", mapq_min=mq, site_id=r.site_id, pos=r.pos,
                                 region=r.region, coding_consequence=r.coding_consequence, n_formA=a, n_formB=b_,
                                 n_other_or_conflict=o, formB_fraction=b_ / (a + b_) if a + b_ else np.nan,
                                 formB_ci95_lo=lo, formB_ci95_hi=hi))
            lo, hi = cp(totB, totA + totB)
            rows.append(dict(run=run, evidence="fragment-sites pooled over SNV sites", mapq_min=mq, site_id="ALL",
                             n_formA=totA, n_formB=totB, n_other_or_conflict=totO,
                             formB_fraction=totB / (totA + totB) if totA + totB else np.nan,
                             formB_ci95_lo=lo, formB_ci95_hi=hi))
            hap = Counter()
            for qn, d in frag.items():
                v = [x for x in d.values() if x in "AB"]
                if len(v) >= 2:
                    hap["all form A" if set(v) == {"A"} else "all form B" if set(v) == {"B"} else "mixed"] += 1
            nmix = hap["mixed"]
            rows.append(dict(run=run, evidence="fragment haplotypes over >= 2 diagnostic SNVs", mapq_min=mq,
                             site_id="HAP", n_formA=hap["all form A"], n_formB=hap["all form B"],
                             n_other_or_conflict=nmix,
                             formB_fraction=(hap["all form B"] / (hap["all form A"] + hap["all form B"])
                                             if hap["all form A"] + hap["all form B"] else np.nan),
                             note=f"fragments covering >= 2 SNVs: all A {hap['all form A']}, all B {hap['all form B']}, "
                                  f"mixed {nmix}"))
        log(f"{run}: support rows done")
    return rows


def kmer_support():
    """Form-specific 25-mers counted by 71 (targets TSA18REC|<acc> of 70)."""
    R = load_records()
    ks = {k: {km for _, km in cn.kmers(str(R[k].seq))} for k in R}
    formA = ["X98577.1", "X95983.2", "AJ319900.1"]
    formB = ["HQ318711.1"]
    specA = set.intersection(*[ks[k] for k in formA]) - set.union(*[ks[k] for k in formB])
    specB = set.intersection(*[ks[k] for k in formB]) - set.union(*[ks[k] for k in formA])
    shared = set.intersection(*[ks[k] for k in formA + formB])
    rows = []
    qc = pd.read_csv(cn.RES / "r2_xsp_kmer_qc.tsv", sep="\t")
    for sp in ("tsag", "tasi"):
        K = cn.kdir(sp)
        asm = pd.read_csv(K / "asm.counts", sep=" ", header=None, names=["k", "n"]).set_index("k").n
        for run in cn.SPECIES[sp]["runs"]:
            p = K / f"{run}.counts.gz"
            if not p.exists():
                continue
            cnt = pd.read_csv(p, sep=" ", header=None, names=["k", "n"]).set_index("k").n
            qq = qc[(qc.species == sp) & (qc.run == run)].iloc[0]
            base, lo, hi = qq.baseline_kmer_count, qq.gene_null_q2_5, qq.gene_null_q97_5
            for lab, S in (("form A specific", specA), ("form B specific", specB), ("shared by both forms", shared)):
                v = np.array([cnt.get(k, 0) for k in S])
                a = np.array([asm.get(k, 0) for k in S])
                med = float(np.median(v)) if len(v) else np.nan
                e = med / base
                rows.append(dict(species=sp, run=run, evidence="kmer", mapq_min="NA", site_id=lab, n_kmers=len(v),
                                 n_kmers_in_assembly=int((a > 0).sum()), n_kmers_with_reads=int((v > 0).sum()),
                                 median_read_count=med, baseline=base, copies_per_haploid_genome=e,
                                 copies_interval_lo=e / hi, copies_interval_hi=e / lo,
                                 note=f"k-mer counts (sorted): {','.join(map(str, sorted(v)))[:400]}"))
    return rows


def within_sample_variants():
    rows = []
    H = pd.read_csv(cn.UNIT_HITS, sep="\t", comment="#")
    regs = []
    for sp in ("tsag", "tasi"):
        x = H[(H.genome == sp) & (H.probe == "tmul_refunit") & H.method.str.startswith("minimap2")]
        for _, r in x.iterrows():
            regs.append((sp, f"{r.contig}:{int(r.t_start)}-{int(r.t_end)}", [(r.contig, int(r.t_start), int(r.t_end))],
                         None))
    a1 = [("LG5", 18184033 + i * 5366, 18184033 + i * 5366 + 5365) for i in range(4)]   # A1-2..A1-5
    regs.append(("tmul", "arm-1 units A1-2..A1-5 pooled (unit positions 1-5366)", a1, 5366))
    for sp, label, blocks, period in regs:
        for run in cn.SPECIES[sp]["runs"]:
            bp = cn.wdir(sp) / "bam" / f"{run}.bam"
            if not bp.exists():
                continue
            bam = pysam.AlignmentFile(str(bp))
            fa = pysam.FastaFile(str(cn.SPECIES[sp]["fa"]))
            acc = defaultdict(Counter)
            refb = {}
            for c, s, e in blocks:
                ref = fa.fetch(c, s - 1, e).upper()
                for col in bam.pileup(c, s - 1, e, truncate=True, min_base_quality=20, min_mapping_quality=0,
                                      stepper="all", max_depth=1000000):
                    key = col.reference_pos - (s - 1) if period else col.reference_pos
                    seen = set()
                    for pr in col.pileups:
                        if pr.is_del or pr.is_refskip:
                            continue
                        qn = pr.alignment.query_name
                        if qn in seen:
                            continue
                        seen.add(qn)
                        acc[key][pr.alignment.query_sequence[pr.query_position]] += 1
                    refb.setdefault(key, ref[col.reference_pos - (s - 1)])
            for key in sorted(acc):
                cnt = acc[key]
                n = sum(cnt.values())
                if n < 20:
                    continue
                mc = cnt.most_common(2)
                if len(mc) < 2 or mc[1][1] < 3 or mc[1][1] / n < 0.05:
                    continue
                lo, hi = cp(mc[1][1], n)
                rows.append(dict(species=sp, run=run, locus=label, contig=blocks[0][0],
                                 pos=(key + 1 if period else key + 1), pos_type=("unit position" if period else "genome"),
                                 ref_base=refb.get(key, "N"), depth_fragments=n, major=mc[0][0], major_n=mc[0][1],
                                 minor=mc[1][0], minor_n=mc[1][1], minor_fraction=mc[1][1] / n, minor_ci95_lo=lo,
                                 minor_ci95_hi=hi, n_positions_tested=None))
            ntested = sum(1 for k in acc if sum(acc[k].values()) >= 20)
            for r in rows:
                if r["species"] == sp and r["run"] == run and r["locus"] == label:
                    r["n_positions_tested"] = ntested
            rows.append(dict(species=sp, run=run, locus=label, contig=blocks[0][0], pos="SUMMARY",
                             depth_fragments=float(np.median([sum(v.values()) for v in acc.values()])) if acc else 0,
                             n_positions_tested=ntested,
                             minor_n=sum(1 for r in rows if r["species"] == sp and r["run"] == run and r["locus"] == label
                                         and r["pos"] != "SUMMARY"),
                             pos_type="summary: depth_fragments = median fragments per position; minor_n = number of "
                                      "variant positions listed"))
            log(f"{sp} {run} {label}: done")
    return rows


def tmul_arm_sites():
    p = cn.XDIR / "unit_align" / "arm_differences_sites.tsv"
    if not p.exists():
        return []
    S = pd.read_csv(p, sep="\t")
    rows = []
    bam = pysam.AlignmentFile(str(cn.wdir("tmul") / "bam" / "SRR3103080.bam"))
    cols = list(S.columns)
    for _, r in S.iterrows():
        if str(r.get("type", "")).upper() not in ("SNV", "SNP", "MISMATCH", "X"):
            continue
        out = dict(site_id=r.site_id, type=r.type, segment=r.get("segment", ""))
        for side, pc in (("arm1", "arm1_pos"), ("arm2", "arm2_pos")):
            pos = int(r[pc])
            for mq in (0, 20):
                fb = fragment_bases(bam, "LG5", pos - 1, mq)
                c = Counter(fb.values())
                out[f"{side}_pos"] = pos
                out[f"{side}_mq{mq}_depth"] = sum(c.values())
                out[f"{side}_mq{mq}_counts"] = ",".join(f"{b}:{n}" for b, n in c.most_common())
        out["arm1_allele"] = r.get("arm1_allele", "")
        out["arm2_allele_genome"] = r.get("arm2_allele_in_genome_orientation", "")
        rows.append(out)
    return rows


def analyse():
    D = diagnostic_sites()
    sup = read_support(D)
    sup += kmer_support()
    pd.DataFrame(sup).to_csv(OUT_SUP, sep="\t", index=False, float_format="%.4g", na_rep="NA")
    V = within_sample_variants()
    pd.DataFrame(V).to_csv(OUT_VAR, sep="\t", index=False, float_format="%.4g", na_rep="NA")
    A = tmul_arm_sites()
    if A:
        pd.DataFrame(A).to_csv(OUT_ARM, sep="\t", index=False)
    log("written", OUT_SITES.name, OUT_SUP.name, OUT_VAR.name, OUT_ARM.name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["records", "analyse"])
    a = ap.parse_args()
    records() if a.stage == "records" else analyse()


if __name__ == "__main__":
    main()
