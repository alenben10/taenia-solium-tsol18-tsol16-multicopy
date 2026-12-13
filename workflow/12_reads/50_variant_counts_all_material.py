#!/usr/bin/env python
"""50: fragment counts at the diagnostic published-variant sites of TSOL18, TSOL16 and the TSO45-type loci in ALL
material (nine libraries: seven genomic-DNA runs + the two Zambian egg RNA-seq libraries), Zambian library
characterisation, summary statements and the corrected `published_variant_read_support.tsv` (round 2, sub-team
B1-copy-number; referee points S2-01, S1-04).

Stages (run from the repo root; each stage reads the previous stage's outputs):
  counts      site x library x filter fragment counts + single-fragment haplotypes of linked sites
  zambia      characterisation of SRR14668031 (and, for comparison, the egg libraries and Peru genotype 1 PE)
  summary     one row per site x library (default filter) with a plain-language statement; figure data
  supersede   corrected published_variant_read_support.tsv (original kept in superseded_round1/), egg columns added
  all         the four stages in order

Command:  nice -n 10 $PY workflow/12_reads/50_variant_counts_all_material.py all      (~15 min, one thread)

Inputs (read-only):
  data/reads/bam/<RUN>.bam                              bwa-mem2 2.2.1 -> tsol_wbps_mt.fa; samtools markdup flags
  data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam   HISAT2 2.2.1 egg RNA-seq (not duplicate-marked)
  data/rnaseq/egg_calibration/gdna/SRR14668031.tsol_wbps.bam HISAT2 alignment of SRR14668031 (first 100 nt), the
                                                        gDNA control of workflow/06_expression/11 (spliced reads)
  results/read_based/published_variant_read_support.tsv (site list: published-record differences, round 1)
  results/read_based/tsol16AB_distinguishing_positions.tsv, named_antigen_site_matrix.tsv (labels, cross-check)
  results/antigen_family/family_loci.tsv (CDS exons), results/read_based/sample_baselines.tsv, rdna_units.tsv
  results/expression/egg_replicated_spliced_genes.tsv (highly expressed egg genes)
  data/assembly_qc/tsol_wbps.metazoa_odb10/.../full_table.tsv (single-copy BUSCO genes)

Outputs (results/read_based/):
  r2_variant_counts_all_material.tsv   tidy: site x library x filter (bq 0/20 x mapq 0/20 x duplicates excl/incl)
                                       x fragment class (all; RNA libraries also spliced / unspliced)
  r2_variant_haplotypes_all_material.tsv   single-fragment haplotypes of linked sites (TSOL16 4602+4604(+4615);
                                       TSO45-1A E91K 652 + E20K 1046 on contig_04413)
  r2_variant_counts_summary.tsv        one row per site x library (default filter) + pooled Peru genotype 1 and a
                                       referee-comparison pool; `statement` column
  r2_fig_variant_fractions.tsv         figure data (site, library, genotype, origin, alt, total, fraction, lo, hi)
  r2_zambia_library_characterisation.tsv   per library x region metrics (depth, duplicates, start diversity,
                                       strand, insert, clipping, mismatches, spliced fragments)
  r2_zambia_depth_bins_100bp.tsv       100-bp depth bins along contig_01408 and contig_02541
  published_variant_read_support.tsv   rewritten with egg-library columns and corrected verdict wording; the
                                       round-1 file is copied first to superseded_round1/...round1.tsv
  r2_superseded_files.tsv              row appended (file, what changed, why)

Counting rules (all stages): a fragment = all primary alignments of one read name (HISAT2 '/1' '/2' suffixes
stripped); secondary, supplementary, QC-fail and unmapped records ignored. Per record and site the observed state is
the aligned base with its base quality, 'del' (CIGAR D over the site) or nothing (CIGAR N / not covering). Filters:
base quality >= 0 or >= 20 (deletions pass), MAPQ >= 0 or >= 20 (per record). A fragment whose two mates both pass and
show different states is dropped and counted as `n_discordant`. Duplicates: DNA BAMs - samtools markdup flag (0x400)
on any record of the fragment; RNA BAMs (not marked) - position-based, computed here: fragments with the same
(contig, leftmost alignment start, |TLEN|, strand of the leftmost mate) [single records: start/end + strand] are one
duplicate set, the alphabetically first read name is kept. RNA fragments are 'spliced' when any of their primary
records within +-1.5 kb of the sites has a CIGAR N. Insertion sites (published sequence has extra bases after pos):
state 'ins' = a CIGAR I between pos and pos+1, 'noins' = pos and pos+1 aligned consecutively.
Fractions: alt / (ref + alt) with an exact Clopper-Pearson 95 % interval. For 0 alt fragments the binomial
probability of 0 of n if one copy in four (in five) carried the variant is reported, labelled as a probability under
that stated copy model (not a test). No p-values.
"""
from __future__ import annotations

import importlib.util
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("lc", HERE / "49_r2_locus_common.py")
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
REPO = L.REPO
RES = L.RES
WORK = REPO / "data/reads/r2_copy_number"
WORK.mkdir(parents=True, exist_ok=True)

SEED = 20261212
DNA9 = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708", "SRR644531", "SRR14668031"]
RNA = ["SRR14668032", "SRR14668033"]
LIBS = DNA9 + RNA
BAMPATH = {r: REPO / f"data/reads/bam/{r}.bam" for r in DNA9}
BAMPATH.update({r: REPO / f"data/antigen_family/rnaseq/{r}.tsol_wbps.bam" for r in RNA})
ZAMBIA_HISAT = REPO / "data/rnaseq/egg_calibration/gdna/SRR14668031.tsol_wbps.bam"

META = {
    "SRR524725": dict(label="Mexico GA IIx PE (SRR524725)", platform="Illumina GA IIx", kind="PE",
                      genotype="Mexico genotype A (GA IIx)", origin="DNA", usable_depth="yes"),
    "SRR522869": dict(label="Mexico 454 Titanium (SRR522869)", platform="454 GS FLX Titanium", kind="SE",
                      genotype="Mexico reference genotype (454 Ti)", origin="DNA", usable_depth="yes"),
    "SRR522868": dict(label="Mexico 454 GS20 pool (SRR522868)", platform="454 GS20", kind="SE",
                      genotype="Mexico pool of >= 2 genotypes (454 GS20)", origin="DNA", usable_depth="yes"),
    "SRR646564": dict(label="Peru genotype 1 HiSeq PE (SRR646564)", platform="Illumina HiSeq 2000", kind="PE",
                      genotype="Peru genotype 1", origin="DNA", usable_depth="yes"),
    "SRR650708": dict(label="Peru genotype 1 HiSeq mate-pair (SRR650708)", platform="Illumina HiSeq 2000",
                      kind="MP", genotype="Peru genotype 1", origin="DNA", usable_depth="yes"),
    "SRR644531": dict(label="Peru genotype 2 454 (SRR644531)", platform="454 GS FLX", kind="SE",
                      genotype="Peru genotype 2", origin="DNA",
                      usable_depth="no (4x, uneven): presence/absence only"),
    "SRR14668031": dict(label="Zambia genomic MiSeq (SRR14668031)", platform="Illumina MiSeq", kind="PE",
                        genotype="Zambia (proglottid of the egg carrier)",
                        origin="DNA (genomic: no spliced fragments, exon = intron depth; unexplained excess of complete TSOL18 units, see r2_zambia_library_characterisation.tsv)",
                        usable_depth="no (0.43x)"),
    "SRR14668032": dict(label="Zambia egg RNA-seq 1 (SRR14668032)", platform="BGISEQ-500 PE100", kind="PE",
                        genotype="Zambia eggs (2 eggs per library; same carrier)",
                        origin="RNA-seq library that is mostly genomic DNA", usable_depth="no"),
    "SRR14668033": dict(label="Zambia egg RNA-seq 2 (SRR14668033)", platform="BGISEQ-500 PE100", kind="PE",
                        genotype="Zambia eggs (2 eggs per library; same carrier)",
                        origin="RNA-seq library that is mostly genomic DNA", usable_depth="no"),
}
THREE_GENOTYPES = ["SRR524725", "SRR522869", "SRR646564", "SRR650708"]   # + pool SRR522868 (Mexican)
FIVE = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708"]

FILTERS = [(bq, mq, dup) for bq in (20, 0) for mq in (0, 20) for dup in ("excluded", "included")]
DEFAULT = (20, 0, "excluded")

PVRS = RES / "published_variant_read_support.tsv"
SUPERSEDED_DIR = RES / "superseded_round1"
SUPERSEDED_COPY = SUPERSEDED_DIR / "published_variant_read_support.round1.tsv"
SUPERSEDED_LIST = RES / "r2_superseded_files.tsv"

OUT_COUNTS = RES / "r2_variant_counts_all_material.tsv"
OUT_HAPS = RES / "r2_variant_haplotypes_all_material.tsv"
OUT_SUMMARY = RES / "r2_variant_counts_summary.tsv"
OUT_FIG = RES / "r2_fig_variant_fractions.tsv"
OUT_ZAMBIA = RES / "r2_zambia_library_characterisation.tsv"
OUT_ZBINS = RES / "r2_zambia_depth_bins_100bp.tsv"

C18, C16, C45, C31 = L.C18, L.C16, "pathogen_TSM_contig_04413", L.C31
TSO45_LOCI = ("L011", "L014", "L047", "L119", "O185")
TSO45_PRODUCT = re.compile(r"TSO45W?-(1A|2A|3A|5A|4B)$")
LINKED = [("TSOL16 T37M + Y38H", C16, [4602, 4604]),
          ("TSOL16 T37M + Y38H + synonymous 4615", C16, [4602, 4604, 4615]),
          ("TSO45-1A E91K (652) + E20K (1046)", C45, [652, 1046])]


def lib_meta(r):
    return META[r]


def cp_interval(k, n, level=0.95):
    if n == 0:
        return np.nan, np.nan
    a = (1 - level) / 2
    lo = 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a, k + 1, n - k)
    return float(lo), float(hi)


def qname(r):
    q = r.query_name
    return q[:-2] if q.endswith(("/1", "/2")) else q


# ------------------------------------------------------------------------------------------------- sites
def cds_model(locus):
    fl = pd.read_csv(REPO / "results/antigen_family/family_loci.tsv", sep="\t")
    r = fl[(fl.assembly_tag == "tsol_wbps") & (fl.locus == f"tsol_wbps:{locus}")].iloc[0]
    ex = sorted((int(a), int(b)) for a, b in (p.split("-") for p in str(r.exons).split(",")))
    return r.contig, r.strand, ex


_COD = {}
for i, a in enumerate("TCAG"):
    for j, b in enumerate("TCAG"):
        for k, c in enumerate("TCAG"):
            _COD[a + b + c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * i + 4 * j + k]


def aa_change(locus, pos, ref, alt):
    """Codon consequence of a SNV on the curated CDS model (numbering from the model's first CDS base)."""
    contig, strand, ex = cds_model(locus)
    cpos = [p for a, b in ex for p in range(a, b + 1)]
    if strand == "-":
        cpos = cpos[::-1]
    if pos not in cpos:
        return ""
    i = cpos.index(pos)
    s = L.seq(contig)
    cod_i = i // 3
    cod = [cpos[cod_i * 3 + k] for k in range(3) if cod_i * 3 + k < len(cpos)]
    if len(cod) < 3:
        return ""
    comp = str.maketrans("ACGT", "TGCA")
    bases = [s[p - 1] for p in cod]
    if strand == "-":
        bases = [b.translate(comp) for b in bases]
    alt_b = alt if strand == "+" else alt.translate(comp)
    ref_cod = "".join(bases)
    alt_cod = list(ref_cod)
    alt_cod[i % 3] = alt_b
    alt_cod = "".join(alt_cod)
    a1, a2 = _COD.get(ref_cod, "X"), _COD.get(alt_cod, "X")
    return f"{a1}{cod_i + 1}{a2}" + (" (synonymous)" if a1 == a2 else "")


def build_sites() -> pd.DataFrame:
    """Diagnostic sites from the round-1 published-record differences (primary alignments only):
    (a) TSOL18 H69Y, (b) TSOL16A/B differences, (c) every difference of a published TSO45-1A/2A/3A/5A/4B record at
    a TSO45-type locus, (d) every other difference of a published T. solium record at TSOL18 / TSOL16."""
    P = pd.read_csv(PVRS, sep="\t")
    P = P[P.aln_primary.astype(str) == "True"].copy()
    P["product_s"] = P["product"].astype(str).str.replace(r"^(activated oncosphere|glucoprotein|oncosphere protein) ",
                                                           "", regex=True)
    is18 = (P.contig == C18) & P.overlapping_named_loci.str.contains("L050")
    is16 = (P.contig == C16) & P.overlapping_named_loci.str.contains("L079")
    is45 = P.product_s.str.match(TSO45_PRODUCT) & P.overlapping_named_loci.str.contains("|".join(TSO45_LOCI))
    S = P[is18 | is16 | is45].copy()
    S["acc"] = S.pub_id.str.replace("_cds1", "", regex=False)
    rows = []
    M = pd.read_csv(RES / "named_antigen_site_matrix.tsv", sep="\t")
    for (contig, pos, pb, dt), g in S.groupby(["contig", "pos", "published_base", "diff_type"]):
        loci = sorted(set(";".join(g.overlapping_named_loci).split(";")))
        locus = re.search(r"tsol_wbps:(\w+)\(", loci[0]).group(1)
        antigen = "TSOL18" if contig == C18 else ("TSOL16" if contig == C16 else "TSO45-type")
        recs = sorted(set(f"{a}({p})" for a, p in zip(g.acc, g.product_s)))
        ref = g.ref_base.iloc[0]
        kind = "SNV" if dt == "SNV" else ("deletion" if dt.startswith("deletion") else "insertion")
        lab = ""
        if kind == "SNV":
            m = M[(M.contig == contig) & (M.pos == pos) & (M.ref == ref) & (M.alt == pb)]
            lab_m = m.aa_change.iloc[0] if len(m) and isinstance(m.aa_change.iloc[0], str) else ""
            lab_c = aa_change(locus, int(pos), ref, pb)
            lab = lab_m or lab_c
            if lab_m and lab_c and lab_m != lab_c.split(" ")[0]:
                print(f"  note: aa label mismatch at {contig}:{pos}: matrix {lab_m} vs model {lab_c}", file=sys.stderr)
        contig_, strand, ex = cds_model(locus)
        in_cds = any(a <= pos <= b for a, b in ex) if contig_ == contig else False
        if contig == C18 and pos == L.H69Y_POS:
            cls, short = "a_H69Y", "TSOL18 H69Y (Y69 = T)"
        elif contig == C16 and pos in (4602, 4604, 4615):
            cls = "b_TSOL16B"
            short = {4602: "TSOL16B T37M", 4604: "TSOL16B Y38H", 4615: "TSOL16B 3rd difference (synonymous)"}[pos]
        elif antigen == "TSO45-type":
            cls, short = "c_TSO45", f"TSO45-type {locus} {lab or kind}"
        else:
            cls, short = "d_other_published", f"{antigen} {lab or kind} ({'CDS' if in_cds else 'non-coding'})"
        rows.append(dict(site_id=f"{contig.replace('pathogen_TSM_', '')}:{int(pos)}:{pb}", site_class=cls,
                         site_label=short, antigen=antigen, locus=f"tsol_wbps:{locus}", contig=contig, pos=int(pos),
                         ref=ref, alt=pb, diff_type=kind, aa_change=lab, in_cds=in_cds,
                         published_records_with_alt=";".join(recs), n_records=len(recs)))
    T = pd.DataFrame(rows).sort_values(["site_class", "contig", "pos"]).reset_index(drop=True)
    # TSOL16 A/B sites must be in (from tsol16AB_distinguishing_positions.tsv)
    ab = pd.read_csv(RES / "tsol16AB_distinguishing_positions.tsv", sep="\t")
    missing = set(ab.pos) - set(T[T.contig == C16].pos)
    assert not missing, f"TSOL16 A/B positions missing from the site list: {missing}"
    return T


# ------------------------------------------------------------------------------------------------- observe
INDEL_W = 5   # indel sites: a published deletion / insertion is looked for within +-5 bp (as 33_summaries.py)


def observe(read, sites):
    """sites: list of (pos, kind) on the read's contig (1-based). Returns {pos: (state, bq)}.
    SNV sites: state = aligned base (with its base quality) or 'del' (CIGAR D over the site).
    Deletion sites: 'del' if the read has a deletion within pos+-5, 'nodel' if it is aligned across pos+-5 without
    one. Insertion sites: 'ins:SEQ' (first insertion within pos+-5) or 'noins'. Indel states pass any base-quality
    filter (bq reported as 99)."""
    out = {}
    if read.cigartuples is None:
        return out
    q = read.query_sequence
    qual = read.query_qualities
    rs, re_ = read.reference_start, read.reference_end
    want = [(p, k) for p, k in sites if rs < p + INDEL_W + 1 and p - INDEL_W - 1 < re_]
    if not want:
        return out
    aligned, deleted, ins_after = {}, set(), {}
    r, qi = rs, 0
    lo = min(p for p, _ in want) - INDEL_W - 3
    hi = max(p for p, _ in want) + INDEL_W + 3
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):
            for k in range(ln):
                if lo <= r + k <= hi:
                    aligned[r + k] = qi + k
            r += ln
            qi += ln
        elif op == 1:
            if lo <= r - 1 <= hi:
                ins_after[r - 1] = q[qi:qi + ln] if q else ""
            qi += ln
        elif op == 4:
            qi += ln
        elif op == 2:
            for k in range(ln):
                if lo <= r + k <= hi:
                    deleted.add(r + k)
            r += ln
        elif op == 3:
            r += ln
    for p, kind in want:
        p0 = p - 1
        if kind in ("insertion", "deletion"):
            win = range(p0 - INDEL_W, p0 + INDEL_W + 1)
            if not all((x in aligned) or (x in deleted) for x in win):
                continue           # read does not span the window (or is spliced inside it)
            if kind == "deletion":
                out[p] = ("del" if any(x in deleted for x in win) else "nodel", 99)
            else:
                ins = [ins_after[x] for x in range(p0 - INDEL_W - 1, p0 + INDEL_W + 1) if x in ins_after]
                out[p] = (("ins:" + ins[0].upper()) if ins else "noins", 99)
        else:
            if p0 in aligned and q:
                out[p] = (q[aligned[p0]].upper(), qual[aligned[p0]] if qual is not None else 40)
            elif p0 in deleted:
                out[p] = ("del", 99)
    return out


def fragment_key(r):
    if r.is_paired and not r.mate_is_unmapped and r.next_reference_id == r.reference_id and r.template_length != 0:
        left_is_self = r.reference_start <= r.next_reference_start
        return (r.reference_id, min(r.reference_start, r.next_reference_start), abs(r.template_length),
                r.is_reverse if left_is_self else r.mate_is_reverse)
    return (r.reference_id, r.reference_end if r.is_reverse else r.reference_start, r.is_reverse, "single")


def collect_fragments(run, contig, sites, pad=1500):
    """All fragments with a primary record overlapping any site; per fragment the list of per-record
    observations plus flags (dup, spliced)."""
    bam = pysam.AlignmentFile(str(BAMPATH[run]))
    lo = max(0, min(p for p, _ in sites) - 1 - pad)
    hi = max(p for p, _ in sites) + pad
    frags = defaultdict(lambda: dict(obs=[], dupflag=False, spliced=False, key=None))
    site_lo, site_hi = min(p for p, _ in sites) - 1, max(p for p, _ in sites) + 1
    for r in bam.fetch(contig, lo, hi):
        if r.flag & (0x4 | 0x100 | 0x200 | 0x800) or r.cigartuples is None:
            continue
        name = qname(r)
        spliced = any(op == 3 for op, _ in r.cigartuples)
        f = frags[name]
        if spliced:
            f["spliced"] = True
        if r.is_duplicate:
            f["dupflag"] = True
        if f["key"] is None:
            f["key"] = fragment_key(r)
        if r.reference_end is None or r.reference_end < site_lo or r.reference_start > site_hi:
            continue
        o = observe(r, sites)
        if o:
            f["obs"].append((r.mapping_quality, o))
    frags = {k: v for k, v in frags.items() if v["obs"]}
    if run in RNA:  # position-based duplicates (BAM not duplicate-marked)
        groups = defaultdict(list)
        for n, f in frags.items():
            groups[f["key"]].append(n)
        for ks, names in groups.items():
            for n in sorted(names)[1:]:
                frags[n]["dupflag"] = True
    return frags


def frag_state(f, pos, bq_min, mq_min):
    states = set()
    for mq, o in f["obs"]:
        if mq < mq_min or pos not in o:
            continue
        st, bq = o[pos]
        if bq < bq_min:
            continue
        states.add(st)
    if not states:
        return None
    if len(states) > 1:
        return "discordant"
    return states.pop()


def classify(state, ref, alt, kind):
    if state is None:
        return None
    if state == "discordant":
        return "discordant"
    if kind == "SNV":
        if state == ref:
            return "ref"
        if state == alt:
            return "alt"
        return "del" if state == "del" else "other"
    if kind == "deletion":
        return "alt" if state == "del" else ("ref" if state == "nodel" else "other")
    # insertion: published '+SEQ'
    if state == "noins":
        return "ref"
    if state.startswith("ins:"):
        return "alt" if state[4:] == alt.lstrip("+") else "other"
    return "other"


def stage_counts():
    S = build_sites()
    S.to_csv(WORK / "sites.tsv", sep="\t", index=False)
    print(f"[counts] {len(S)} sites: " + ", ".join(f"{k} {v}" for k, v in S.site_class.value_counts().sort_index().items()))
    rows, hrows = [], []
    for run in LIBS:
        m = lib_meta(run)
        for contig, Sc in S.groupby("contig"):
            sites = sorted(set(zip(Sc.pos, Sc.diff_type)))
            frags = collect_fragments(run, contig, sites)
            classes = ["all"] + (["spliced", "unspliced"] if run in RNA else [])
            for s in Sc.itertuples():
                for bq, mq, dup in FILTERS:
                    for fc in classes:
                        c = Counter()
                        for f in frags.values():
                            if dup == "excluded" and f["dupflag"]:
                                continue
                            if fc == "spliced" and not f["spliced"]:
                                continue
                            if fc == "unspliced" and f["spliced"]:
                                continue
                            k = classify(frag_state(f, s.pos, bq, mq), s.ref, s.alt, s.diff_type)
                            if k is not None:
                                c[k] += 1
                        n = c["ref"] + c["alt"]
                        lo, hi = cp_interval(c["alt"], n)
                        rows.append(dict(
                            site_id=s.site_id, site_class=s.site_class, site_label=s.site_label, antigen=s.antigen,
                            locus=s.locus, contig=contig, pos=s.pos, ref=s.ref, alt=s.alt, diff_type=s.diff_type,
                            aa_change=s.aa_change, in_cds=s.in_cds, library=run, library_label=m["label"],
                            platform=m["platform"], origin=m["origin"], genotype_group=m["genotype"],
                            min_base_quality=bq, min_mapq=mq, duplicates=dup, fragment_class=fc,
                            n_ref=c["ref"], n_alt=c["alt"], n_other_base=c["other"], n_deletion=c["del"],
                            n_discordant_pairs=c["discordant"], total_ref_alt=n,
                            alt_fraction=c["alt"] / n if n else np.nan, alt_fraction_lo95=lo, alt_fraction_hi95=hi,
                            prob_0alt_if_1_copy_in_4_binomial=(0.75 ** n if c["alt"] == 0 and n else np.nan),
                            prob_0alt_if_1_copy_in_5_binomial=(0.8 ** n if c["alt"] == 0 and n else np.nan),
                            duplicate_rule=("position-based, computed here" if run in RNA else "samtools markdup flag"),
                            published_records_with_alt=s.published_records_with_alt))
            # haplotypes of linked sites on single fragments
            for lab, lc, plist in LINKED:
                if lc != contig:
                    continue
                sub = Sc[Sc.pos.isin(plist)].drop_duplicates("pos").set_index("pos")
                if len(sub) < len(plist):
                    continue
                for bq, mq, dup in [(20, 0, "excluded"), (0, 0, "excluded"), (20, 0, "included")]:
                    hc = Counter()
                    for f in frags.values():
                        if dup == "excluded" and f["dupflag"]:
                            continue
                        st = []
                        for p in plist:
                            st.append(classify(frag_state(f, p, bq, mq), sub.loc[p, "ref"], sub.loc[p, "alt"],
                                               sub.loc[p, "diff_type"]))
                        if any(x is None for x in st):
                            continue
                        hc["-".join(st)] += 1
                    tot = sum(hc.values())
                    for h, n in sorted(hc.items(), key=lambda x: -x[1]):
                        hrows.append(dict(linked_sites=lab, contig=contig, positions=",".join(map(str, plist)),
                                          alt_bases=",".join(sub.loc[p, "alt"] for p in plist),
                                          library=run, library_label=m["label"], genotype_group=m["genotype"],
                                          origin=m["origin"], min_base_quality=bq, min_mapq=mq, duplicates=dup,
                                          haplotype=h, n_fragments=n, n_fragments_informative_all_sites=tot))
                    if tot == 0:
                        hrows.append(dict(linked_sites=lab, contig=contig, positions=",".join(map(str, plist)),
                                          alt_bases=",".join(sub.loc[p, "alt"] for p in plist), library=run,
                                          library_label=m["label"], genotype_group=m["genotype"], origin=m["origin"],
                                          min_base_quality=bq, min_mapq=mq, duplicates=dup,
                                          haplotype="(no fragment covers all sites)", n_fragments=0,
                                          n_fragments_informative_all_sites=0))
        print(f"[counts] {run} done", flush=True)
    D = pd.DataFrame(rows)
    L.write_tsv(D, OUT_COUNTS)
    L.write_tsv(pd.DataFrame(hrows), OUT_HAPS)
    print(f"[counts] wrote {OUT_COUNTS.name} ({len(D)} rows), {OUT_HAPS.name}")


# ------------------------------------------------------------------------------------------------- zambia
def busco_regions():
    b = L.busco_genes()
    rows = []
    for _, g in b.iterrows():
        cds = []
        for blk in str(g.Codons).split("|"):
            p = blk.split("_")
            if len(p) >= 2:
                a, e = int(p[0]), int(p[1])
                cds.append((min(a, e), max(a, e)))
        rows.append(dict(busco=g.Gene, contig=g.Sequence, start=int(g.start), end=int(g.end), cds=sorted(cds)))
    return rows


def subtract(blocks, remove):
    out = []
    for a, b in blocks:
        cur = a
        for ra, rb in sorted(remove):
            if rb < cur or ra > b:
                continue
            if ra > cur:
                out.append((cur, ra - 1))
            cur = max(cur, rb + 1)
        if cur <= b:
            out.append((cur, b))
    return out


def zambia_regions():
    """(region_id, category, contig, [(start,end) 1-based inclusive], note)."""
    R = []
    ex18 = L.TSOL18_CDS
    R.append(("TSOL18_unit_CDS_exons", "TSOL18 unit", C18, ex18, "CDS exons 1843-1894, 2088-2393, 2952-2986"))
    R.append(("TSOL18_unit_introns", "TSOL18 unit", C18, [(1895, 2087), (2394, 2951)], "introns of the TSOL18 gene"))
    R.append(("TSOL18_unit_non_genic", "TSOL18 unit", C18, [(1, 1842), (2987, 4609)],
              "unit body outside the gene (intergenic unit sequence)"))
    R.append(("TSOL18_unit_end_4611_5363", "TSOL18 unit", C18, [(4611, 5363)], "unit end (partial-end segments)"))
    R.append(("TSOL18_flank", "TSOL18 flank", C18, [(5365, 18098)], "flank, ~2 copies in Peru genotype 1"))
    ex16 = L.TSOL16_CDS
    L16 = len(L.seq(C16))
    R.append(("TSOL16_CDS_exons", "TSOL16", C16, ex16, "CDS exons"))
    R.append(("TSOL16_introns", "TSOL16", C16, [(3315, 4562), (4869, 5723)], "introns"))
    R.append(("TSOL16_contig_rest", "TSOL16", C16, subtract([(1, L16)], [(3245, 5749)]), "contig outside the gene"))
    R.append(("Tso31_L012_gene", "single-copy control", C31, [(L.L012[1], L.L012[2])], "Tso31 L012 gene span"))
    bus = busco_regions()
    R.append(("BUSCO_all_CDS", "single-copy BUSCO (all 678)", None, [(b["contig"], a, e) for b in bus for a, e in b["cds"]],
              "CDS of the 678 single-copy BUSCO odb10 genes"))
    R.append(("BUSCO_all_introns", "single-copy BUSCO (all 678)", None,
              [(b["contig"], a, e) for b in bus for a, e in subtract([(b["start"], b["end"])], b["cds"])],
              "gene span minus CDS of the 678 single-copy BUSCO genes"))
    rng = np.random.default_rng(SEED)
    cand = [b for b in bus if 3000 <= b["end"] - b["start"] + 1 <= 15000]
    for i in sorted(rng.choice(len(cand), 6, replace=False)):
        b = cand[i]
        R.append((f"BUSCO_{b['busco']}", "single-copy BUSCO gene (random, seed 20261212)", b["contig"],
                  [(b["start"], b["end"])], f"gene span {b['contig']}:{b['start']}-{b['end']}"))
    E = pd.read_csv(REPO / "results/expression/egg_replicated_spliced_genes.tsv", sep="\t")
    E = E[~E.contig.isin([C18, C16])].copy()
    E["spl"] = E.spliced_frag_unique_rep1 + E.spliced_frag_unique_rep2
    for g in E.sort_values("spl", ascending=False).head(2).itertuples():
        R.append((f"egg_expressed_{g.gene_id}", "highly expressed in eggs (spliced)", g.contig, [(int(g.start), int(g.end))],
                  f"gene span; {int(g.spl)} unique spliced egg fragments (rep1+rep2)"))
    rd = pd.read_csv(RES / "rdna_units.tsv", sep="\t")
    rd = rd[rd.control_class == "rDNA"].sort_values("rdna_bp", ascending=False).iloc[0]
    R.append(("rDNA_unit", "rDNA", rd.contig, [(1, int(rd.contig_len))], f"{rd.contig} (18S+5.8S+28S)"))
    R.append(("mitochondrion", "mitochondrion", "MITO", [(1, 0)], "NC_004022.1 (bwa BAMs) or mtDNA-like contig_02247 "
                                                                  "(HISAT2 BAMs; NC_004022.1 not in that index)"))
    return R


ZLIBS = [("SRR14668031", "bwa"), ("SRR14668031", "hisat2_gdna"), ("SRR646564", "bwa"),
         ("SRR14668032", "hisat2"), ("SRR14668033", "hisat2")]


def zbam(run, aligner):
    if aligner == "hisat2_gdna":
        return pysam.AlignmentFile(str(ZAMBIA_HISAT))
    return pysam.AlignmentFile(str(BAMPATH[run]))


def region_metrics(bam, run, aligner, blocks3, posdup):
    """blocks3: list of (contig, start, end). Metrics over all primary records overlapping any block."""
    n_rec = n_dupflag = n_posdup = 0
    names, names_nodup = set(), set()
    starts = Counter()
    keys = Counter()
    bases = 0          # aligned bases inside the blocks, duplicates excluded (flag for bwa, position for hisat2)
    bases_all = 0
    fwd = 0
    tl = []
    clip15 = 0
    nm = 0
    alnb = 0
    spliced = set()
    rlen = 0
    seen_keys = set()
    rec_seen = {}
    for contig, a, e in blocks3:
        if contig not in bam.references:
            continue
        for r in bam.fetch(contig, a - 1, e):
            if r.flag & (0x4 | 0x100 | 0x200 | 0x800) or r.cigartuples is None:
                continue
            ov = 0
            for bs, be in r.get_blocks():
                ov += max(0, min(be, e) - max(bs, a - 1))
            bases_all += ov
            key = fragment_key(r)
            dup = r.is_duplicate if aligner == "bwa" else False
            rid = (qname(r), r.is_read1, r.reference_name, r.reference_start)
            if rid in rec_seen:          # same record met again in another block of this region: bases only
                if not rec_seen[rid]:
                    bases += ov
                continue
            pdup = False
            if posdup:
                k2 = (key, r.is_read1)
                if k2 in seen_keys and qname(r) not in names:
                    pdup = True
                seen_keys.add(k2)
            rec_seen[rid] = bool(dup or pdup)
            n_rec += 1
            n_dupflag += dup
            n_posdup += pdup
            names.add(qname(r))
            if dup or (aligner != "bwa" and pdup):
                continue
            names_nodup.add(qname(r))
            bases += ov
            starts[(r.reference_name, r.reference_end if r.is_reverse else r.reference_start, r.is_reverse)] += 1
            keys[key] += 1
            fwd += (not r.is_reverse) == r.is_read1 if r.is_paired else (not r.is_reverse)
            if r.is_proper_pair and r.template_length > 0:
                tl.append(r.template_length)
            ct = r.cigartuples
            if (ct[0][0] in (4, 5) and ct[0][1] >= 15) or (ct[-1][0] in (4, 5) and ct[-1][1] >= 15):
                clip15 += 1
            if r.has_tag("NM"):
                nm += r.get_tag("NM")
                alnb += r.query_alignment_length
            if any(op == 3 for op, _ in ct):
                spliced.add(qname(r))
            rlen += r.query_alignment_length
    L_tot = sum(e - a + 1 for _, a, e in blocks3)
    n_nd = n_rec - (n_dupflag if aligner == "bwa" else n_posdup)
    return dict(region_bp=L_tot, n_records=n_rec, n_records_nodup=n_nd,
                n_fragments_nodup=len(names_nodup),
                dup_rate_markdup_flag=(n_dupflag / n_rec if n_rec and aligner == "bwa" else np.nan),
                dup_rate_position_based=(n_posdup / n_rec if n_rec and posdup else np.nan),
                mean_depth_nodup=bases / L_tot if L_tot else np.nan,
                mean_depth_incl_dup=bases_all / L_tot if L_tot else np.nan,
                distinct_starts_per_record=(len(starts) / max(1, n_nd)),
                max_records_one_start=max(starts.values()) if starts else 0,
                frac_read1_forward=(fwd / n_nd if n_nd else np.nan),
                median_insert=float(np.median(tl)) if tl else np.nan,
                frac_softclip15=(clip15 / n_nd if n_nd else np.nan),
                mismatch_per_100_aligned=(100 * nm / alnb if alnb else np.nan),
                n_fragments_spliced=(len(spliced) if aligner != "bwa" else np.nan),
                frac_fragments_spliced=(len(spliced) / len(names_nodup) if names_nodup and aligner != "bwa" else np.nan))


def stage_zambia():
    R = zambia_regions()
    base = pd.read_csv(RES / "sample_baselines.tsv", sep="\t").set_index("sample_id")
    rows = []
    for run, aligner in ZLIBS:
        bam = zbam(run, aligner)
        posdup = aligner != "bwa"
        mito = "NC_004022.1" if "NC_004022.1" in bam.references else "pathogen_TSM_contig_02247"
        res = {}
        for rid, cat, contig, blocks, note in R:
            if rid == "mitochondrion":
                b3 = [(mito, 1, bam.get_reference_length(mito))]
                note = f"{mito}"
            elif contig is None:
                b3 = blocks
            else:
                b3 = [(contig, a, e) for a, e in blocks]
            mt = region_metrics(bam, run, aligner, b3, posdup)
            res[rid] = mt
            rows.append(dict(library=run, aligner=("bwa-mem2 (module BAM)" if aligner == "bwa" else
                                                   "HISAT2 (gDNA control, first 100 nt of each read)" if aligner == "hisat2_gdna"
                                                   else "HISAT2 (egg RNA-seq BAM)"),
                             library_label=META[run]["label"], region_id=rid, region_category=cat, region_note=note,
                             **mt))
            print(f"[zambia] {run} {aligner} {rid}: depth {mt['mean_depth_nodup']:.3g}", flush=True)
    Z = pd.DataFrame(rows)
    # ratios to the library's own single-copy BUSCO CDS / intron depth
    for (run, al), g in Z.groupby(["library", "aligner"]):
        bc = g.loc[g.region_id == "BUSCO_all_CDS", "mean_depth_nodup"].iloc[0]
        bi = g.loc[g.region_id == "BUSCO_all_introns", "mean_depth_nodup"].iloc[0]
        idx = g.index
        Z.loc[idx, "ratio_to_busco_cds_depth"] = g.mean_depth_nodup / bc if bc else np.nan
        Z.loc[idx, "ratio_to_busco_intron_depth"] = g.mean_depth_nodup / bi if bi else np.nan
        if run in base.index and al.startswith("bwa"):
            Z.loc[idx, "ratio_to_module_busco_baseline"] = g.mean_depth_nodup / base.loc[run, "baseline_all"]
    # 100-bp bins along the two contigs
    brows = []
    for run, aligner in ZLIBS:
        if aligner == "hisat2_gdna":
            continue
        bam = zbam(run, aligner)
        bc = Z[(Z.library == run) & (Z.aligner.str.startswith("bwa" if aligner == "bwa" else "HISAT2 (egg"))
               & (Z.region_id == "BUSCO_all_CDS")].mean_depth_nodup.iloc[0]
        for contig in (C18, C16):
            Lc = bam.get_reference_length(contig)
            nb = (Lc + 99) // 100
            dep = np.zeros(nb)
            depd = np.zeros(nb)
            seen = set()
            for r in bam.fetch(contig):
                if r.flag & (0x4 | 0x100 | 0x200 | 0x800) or r.cigartuples is None:
                    continue
                isdup = r.is_duplicate
                if aligner != "bwa":
                    k2 = (fragment_key(r), r.is_read1)
                    isdup = k2 in seen
                    seen.add(k2)
                for bs, be in r.get_blocks():
                    for b in range(bs // 100, (be - 1) // 100 + 1):
                        ov = min(be, (b + 1) * 100) - max(bs, b * 100)
                        if ov > 0:
                            depd[b] += ov
                            if not isdup:
                                dep[b] += ov
            for b in range(nb):
                s1, e1 = b * 100 + 1, min(Lc, (b + 1) * 100)
                if contig == C18:
                    reg = ("unit_CDS" if any(a <= s1 <= e or a <= e1 <= e for a, e in L.TSOL18_CDS) else
                           "unit_body" if e1 <= 4609 else "unit_end" if e1 <= 5363 else
                           "boundary" if s1 <= 5364 else "flank")
                else:
                    reg = "CDS" if any(a <= s1 <= e or a <= e1 <= e for a, e in L.TSOL16_CDS) else (
                        "gene" if 3245 <= s1 <= 5749 else "outside_gene")
                w = e1 - s1 + 1
                brows.append(dict(library=run, library_label=META[run]["label"], contig=contig, bin_start1=s1,
                                  bin_end=e1, region=reg, mean_depth_nodup=dep[b] / w, mean_depth_incl_dup=depd[b] / w,
                                  busco_cds_depth=bc, ratio_to_busco_cds=(dep[b] / w) / bc if bc else np.nan))
    B = pd.DataFrame(brows)
    L.write_tsv(B, OUT_ZBINS)
    Z = pd.concat([Z, zambia_summary_rows(Z, B)], ignore_index=True)
    L.write_tsv(Z, OUT_ZAMBIA)
    print(f"[zambia] wrote {OUT_ZAMBIA.name}, {OUT_ZBINS.name}")


def zambia_summary_rows(Z, B):
    """Derived observables (row_type = summary): one row per library x observable, value + plain-language reading."""
    out = []

    def g(lib, al, rid, col="ratio_to_busco_cds_depth"):
        x = Z[(Z.library == lib) & Z.aligner.str.startswith(al) & (Z.region_id == rid)]
        return float(x[col].iloc[0]) if len(x) else np.nan

    for lib, al in (("SRR14668031", "bwa"), ("SRR646564", "bwa"), ("SRR14668032", "HISAT2 (egg"),
                    ("SRR14668033", "HISAT2 (egg")):
        ex, it = g(lib, al, "TSOL18_unit_CDS_exons"), g(lib, al, "TSOL18_unit_introns")
        body, end, fl = g(lib, al, "TSOL18_unit_non_genic"), g(lib, al, "TSOL18_unit_end_4611_5363"), g(lib, al, "TSOL18_flank")
        b = B[(B.library == lib) & (B.contig == C18)]
        ub = b[b.region.isin(["unit_body", "unit_CDS"])].ratio_to_busco_cds.median()
        fb = b[b.region == "flank"].ratio_to_busco_cds.median()
        vals = [
            ("TSOL18 exon / intron depth ratio", ex / it if it else np.nan,
             "~1 for genomic DNA; >> 1 when spliced RNA dominates"),
            ("TSOL18 unit body (non-genic) depth / BUSCO CDS depth", body, "copies x library bias"),
            ("TSOL18 unit end 4611-5363 / unit body (non-genic)", end / body if body else np.nan,
             "Peru genotype 1: ~1.35 (two partial unit ends on ~4 units)"),
            ("TSOL18 flank / BUSCO CDS depth", fl, "Peru genotype 1: ~2.2"),
            ("median 100-bp bin ratio, unit body / flank", ub / fb if fb else np.nan,
             "step at the unit-flank boundary (5,364) = excess confined to unit copies"),
            ("rDNA unit / BUSCO CDS depth", g(lib, al, "rDNA_unit"), "multi-copy sequence (library-wide comparison)"),
            ("mitochondrion / BUSCO CDS depth", g(lib, al, "mitochondrion"), "multi-copy sequence"),
            ("TSOL16 contig (outside gene) / BUSCO CDS depth", g(lib, al, "TSOL16_contig_rest"), "Peru genotype 1: ~4.1"),
            ("Tso31 L012 / BUSCO CDS depth", g(lib, al, "Tso31_L012_gene"), "single-copy control"),
        ]
        if lib == "SRR14668031":
            vals.append(("TSOL18 spliced fragments (HISAT2 re-alignment of the first 100 nt)",
                         g(lib, "HISAT2 (gDNA", "TSOL18_unit_CDS_exons", "n_fragments_spliced"),
                         "of " + str(int(g(lib, "HISAT2 (gDNA", "TSOL18_unit_CDS_exons", "n_fragments_nodup")))
                         + " exon fragments; genome-wide BUSCO CDS spliced fraction "
                         + f"{g(lib, 'HISAT2 (gDNA', 'BUSCO_all_CDS', 'frac_fragments_spliced'):.4f}"))
            vals.append(("TSOL18 unit reads: distinct (5' position, strand) per read",
                         g(lib, al, "TSOL18_unit_non_genic", "distinct_starts_per_record"),
                         "~1 = shotgun fragments; << 1 = amplicon / PCR jackpots (rDNA 0.17 for comparison)"))
            vals.append(("TSOL18 unit reads: mismatches per 100 aligned bases",
                         g(lib, al, "TSOL18_unit_non_genic", "mismatch_per_100_aligned"),
                         f"BUSCO CDS {g(lib, al, 'BUSCO_all_CDS', 'mismatch_per_100_aligned'):.2f}: same divergence "
                         f"as single-copy genes of this library"))
        for name, v, note in vals:
            out.append(dict(library=lib, library_label=META[lib]["label"], row_type="summary", region_id=name,
                            summary_value=v, summary_note=note))
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------------------------- summary
def pct(x):
    return f"{100 * x:.1f} %"


LIB_NOTE = {
    "SRR14668031": (" Caveat: in this library the TSOL18 unit is ~29x the single-copy depth (flank ~2.7x; excess "
                    "unexplained, r2_zambia_library_characterisation.tsv); if the unit reads come from many more copies, a "
                    "single Y69 copy would be expected on only a few % of them, so 0/n says that Y69 is not at the 22-28 % "
                    "seen in the three genotypes, not that the Y69 copy is absent."),
    "SRR14668032": " Library of two eggs that consists mostly of genomic DNA (workflow/06_expression).",
    "SRR14668033": " Library of two eggs that consists mostly of genomic DNA (workflow/06_expression).",
    "SRR644531": " Peru genotype 2, 454 at ~4x with uneven coverage.",
}


def statement(r):
    a, n = int(r.n_alt), int(r.total_ref_alt)
    lab = {"a_H69Y": "Y69 (T at contig_01408:2240)"}.get(r.site_class, f"the published base {r.alt} ({r.site_label})")
    if r.site_class == "b_TSOL16B":
        lab = {4602: "the T37M base of TSOL16B", 4604: "the Y38H base of TSOL16B",
               4615: "the third, synonymous TSOL16B difference"}.get(int(r.pos), lab)
    pooled = getattr(r, "row_type", "library") == "pooled"
    mixed = pooled and "five libraries" in str(r.library)
    rna = r.library in RNA
    sp = ""
    if rna:
        sp = (f" Spliced fragments (certainly RNA): {int(r.spliced_alt)}/{int(r.spliced_total)};"
              f" unspliced (RNA or genomic DNA, cannot be assigned): {int(r.unspliced_alt)}/{int(r.unspliced_total)}.")
    note = LIB_NOTE.get(r.library, "") if r.site_class == "a_H69Y" or r.library in RNA else ""
    if r.library == "SRR644531" and r.site_class != "a_H69Y":
        note = ""
    if n == 0:
        return f"No fragment covers the site with the default filter.{sp}"
    if a == 0:
        if n < 5:
            return f"{lab}: 0/{n} fragments - too few to be informative.{sp}"
        txt = (f"{lab} not seen: 0/{n} fragments. Probability of 0/{n} if one copy in four carried it "
               f"{0.75 ** n:.3g}, if one copy in five {0.8 ** n:.3g} (binomial, stated copy model).")
        if r.site_class == "b_TSOL16B" and int(r.pos) == 4615:
            txt += (" The published TSOL16B is not recovered exactly: no read carries its third (synonymous) "
                    "difference.")
        elif r.site_class == "a_H69Y":
            txt += " The Y69 copy may be absent from, or not represented in, this material."
        else:
            txt += " The published base is not in these reads (absent copy, published-sequence error or other locus)."
        return txt + note + sp
    lo, hi = r.alt_fraction_lo95, r.alt_fraction_hi95
    frac = a / n
    txt = f"{lab} on {a}/{n} fragments ({pct(frac)}; 95 % CI {pct(lo)}-{pct(hi)})"
    exp = [lab_ for v, lab_ in ((0.25, "four"), (0.2, "five")) if lo <= v <= hi]
    if mixed:
        txt += " - pooled over libraries of different genotypes, shown only for comparison with the referees' pooled values"
    elif frac < 0.9 and n >= 10:
        if exp:
            txt += f": a minority of reads, the fraction expected of one copy in {' or '.join(exp)}"
        else:
            txt += ": a minority of reads" if frac < 0.5 else ": a majority of reads"
        if r.site_class in ("a_H69Y", "b_TSOL16B") and str(r.origin).startswith("DNA"):
            txt += ("; a paralogous sequence variant within this "
                    + ("pool of genotypes" if r.library == "SRR522868" else "genotype")
                    + " (a difference between copies of the locus)")
    elif n < 10:
        txt += " (few fragments)"
    if r.site_class == "b_TSOL16B" and int(r.pos) in (4602, 4604):
        txt += " - i.e. a copy carrying the coding difference of TSOL16B"
    return txt + "." + note + sp


def stage_summary():
    D = pd.read_csv(OUT_COUNTS, sep="\t")
    bq, mq, dup = DEFAULT
    d = D[(D.min_base_quality == bq) & (D.min_mapq == mq) & (D.duplicates == dup)]
    A = d[d.fragment_class == "all"].copy()
    for fc in ("spliced", "unspliced"):
        x = d[d.fragment_class == fc].set_index(["site_id", "library"])
        A[f"{fc}_alt"] = [x.n_alt.get((s, l), np.nan) for s, l in zip(A.site_id, A.library)]
        A[f"{fc}_total"] = [x.total_ref_alt.get((s, l), np.nan) for s, l in zip(A.site_id, A.library)]
    # no-BQ-filter and MAPQ>=20 counts beside the default
    for (b2, m2, d2), tag in (((0, 0, "excluded"), "noBQ"), ((20, 20, "excluded"), "mapq20"),
                              ((20, 0, "included"), "dupincl")):
        x = D[(D.min_base_quality == b2) & (D.min_mapq == m2) & (D.duplicates == d2) & (D.fragment_class == "all")]
        x = x.set_index(["site_id", "library"])
        A[f"alt_{tag}"] = [x.n_alt.get((s, l)) for s, l in zip(A.site_id, A.library)]
        A[f"total_{tag}"] = [x.total_ref_alt.get((s, l)) for s, l in zip(A.site_id, A.library)]
    A["row_type"] = "library"
    # pooled rows: Peru genotype 1 (two libraries of the same DNA) and the referees' five-library pool
    pools = []
    for name, libs, note in (("pooled: Peru genotype 1 (SRR646564 + SRR650708)", ["SRR646564", "SRR650708"],
                              "two libraries of the same DNA; fragments of different libraries are different molecules"),
                             ("pooled: five libraries of three genotypes + pool (referee comparison only)", FIVE,
                              "for comparison with the referees' pooled fractions; mixes genotypes")):
        for sid, g in A[A.library.isin(libs)].groupby("site_id"):
            r0 = g.iloc[0].to_dict()
            a, n = int(g.n_alt.sum()), int(g.total_ref_alt.sum())
            lo, hi = cp_interval(a, n)
            r0.update(library=name, library_label=name, row_type="pooled", n_ref=int(g.n_ref.sum()), n_alt=a,
                      n_other_base=int(g.n_other_base.sum()), n_deletion=int(g.n_deletion.sum()),
                      n_discordant_pairs=int(g.n_discordant_pairs.sum()), total_ref_alt=n,
                      alt_fraction=a / n if n else np.nan, alt_fraction_lo95=lo, alt_fraction_hi95=hi,
                      prob_0alt_if_1_copy_in_4_binomial=(0.75 ** n if a == 0 and n else np.nan),
                      prob_0alt_if_1_copy_in_5_binomial=(0.8 ** n if a == 0 and n else np.nan),
                      genotype_group=("Peru genotype 1" if len(libs) == 2 else "mixed"), origin="DNA",
                      platform="pooled", pool_note=note)
            for k in ("alt_noBQ", "total_noBQ", "alt_mapq20", "total_mapq20", "alt_dupincl", "total_dupincl"):
                r0[k] = int(g[k].sum())
            pools.append(r0)
    A = pd.concat([A, pd.DataFrame(pools)], ignore_index=True)
    A["statement"] = [statement(r) for r in A.itertuples()]
    order = {l: i for i, l in enumerate(LIBS)}
    A["_o"] = A.library.map(order).fillna(99)
    A = A.sort_values(["site_class", "contig", "pos", "_o"]).drop(columns=["_o", "fragment_class", "min_base_quality",
                                                                            "min_mapq", "duplicates"])
    A.insert(A.columns.get_loc("library") + 1, "filter", "base quality >= 20, MAPQ >= 0, duplicates excluded")
    L.write_tsv(A, OUT_SUMMARY)
    F = A[A.row_type == "library"][["site_id", "site_label", "site_class", "library", "library_label", "genotype_group",
                                    "origin", "n_alt", "total_ref_alt", "alt_fraction", "alt_fraction_lo95",
                                    "alt_fraction_hi95"]].rename(columns=dict(
        site_id="site", library_label="library_name", genotype_group="genotype", n_alt="alt", total_ref_alt="total",
        alt_fraction="fraction", alt_fraction_lo95="lo", alt_fraction_hi95="hi"))
    F["fragment_class"] = "all"
    # spliced rows of the egg libraries for the coding sites
    sp = d[(d.fragment_class == "spliced") & d.library.isin(RNA)]
    Fs = pd.DataFrame(dict(site=sp.site_id, site_label=sp.site_label, site_class=sp.site_class, library=sp.library,
                           library_name=sp.library_label, genotype=sp.genotype_group, origin=sp.origin, alt=sp.n_alt,
                           total=sp.total_ref_alt, fraction=sp.alt_fraction, lo=sp.alt_fraction_lo95,
                           hi=sp.alt_fraction_hi95, fragment_class="spliced (certainly RNA)"))
    F = pd.concat([F, Fs], ignore_index=True)
    F["filter"] = "base quality >= 20, MAPQ >= 0, duplicates excluded"
    L.write_tsv(F, OUT_FIG)
    print(f"[summary] wrote {OUT_SUMMARY.name} ({len(A)} rows), {OUT_FIG.name}")
    h = A[(A.site_class == "a_H69Y")]
    for r in h.itertuples():
        print(f"   H69Y {r.library}: {r.n_alt}/{r.total_ref_alt}")


# ------------------------------------------------------------------------------------------------- supersede
# Label of every count column of published_variant_read_support.tsv (final integration, 2026-12-13). The table keeps the
# round-1 rule of 33_summaries.py for all ~1,300 published-record sites; at the diagnostic sites it differs from the
# canonical counts of r2_variant_counts_summary.tsv where a fragment is seen only through a supplementary alignment or
# where only one record of a fragment carries the duplicate flag (r2_variant_count_reconciliation.tsv).
PVRS_COUNT_DEFINITION = (
    "fragments by the round-1 rule of 33_summaries.py (family BAMs data/reads/bam_family/ for the seven DNA runs; HISAT2 "
    "BAMs with position-based duplicates for SRR14668032/33): <run>_q0_* = MAPQ >= 0, <run>_q20_* = MAPQ >= 20 (q = MAPQ, "
    "NOT base quality); base quality >= 20 on the best-quality record of the fragment; duplicate-flagged records dropped "
    "record by record; supplementary alignments INCLUDED. NOT the canonical count: the canonical fragment counts of the "
    "diagnostic sites are in r2_variant_counts_summary.tsv (definition r2_variant_count_definition.tsv; differences "
    "r2_variant_count_reconciliation.tsv)")


def base_counts_33(bam, contig, pos, minmq):
    """Fragment-level base counts exactly as 33_summaries.base_counts (BQ >= 20 on the best-quality observation,
    duplicates / secondary / QC-fail excluded, supplementary kept) - here with CIGAR N treated as not covering
    (needed for HISAT2 BAMs) and HISAT2 '/1' '/2' read-name suffixes stripped; position-based duplicates for the
    RNA BAMs (not duplicate-marked)."""
    frag = defaultdict(list)
    keys = {}
    for rd in bam.fetch(contig, pos - 1, pos):
        if rd.flag & (0x4 | 0x100 | 0x200 | 0x400) or rd.mapping_quality < minmq or rd.cigartuples is None:
            continue
        o = observe(rd, [(pos, "SNV")])
        if pos not in o:
            continue
        st, q = o[pos]
        frag[qname(rd)].append((st, q if st != "del" else 40))
        keys.setdefault(qname(rd), fragment_key(rd))
    seen = set()
    c = Counter()
    for n in sorted(frag):
        k = keys[n]
        if k in seen:
            continue
        seen.add(k)
        obs = sorted(frag[n], key=lambda o: -o[1])
        if len(obs) > 1 and len({o[0] for o in obs}) > 1 and obs[0][1] == obs[1][1]:
            continue
        b, q = obs[0]
        if q < 20:
            continue
        c[b] += 1
    return c


def indel_near_counts_33(bam, contig, pos, minmq, w=5):
    ind, noind = set(), set()
    seen = {}
    for rd in bam.fetch(contig, pos - 1 - w, pos + w):
        if rd.flag & (0x4 | 0x100 | 0x200 | 0x400) or rd.mapping_quality < minmq or rd.cigartuples is None:
            continue
        if rd.reference_start > pos - 1 - w or rd.reference_end < pos + w:
            continue
        k = fragment_key(rd)
        if k in seen and seen[k] != qname(rd):
            continue
        seen[k] = qname(rd)
        rpos, has, spl = rd.reference_start, False, False
        for op, ln in rd.cigartuples:
            if op in (0, 7, 8):
                rpos += ln
            elif op == 3:
                spl |= (rpos < pos + w) and (rpos + ln > pos - 1 - w)
                rpos += ln
            elif op == 1:
                has |= pos - w <= rpos <= pos + w
            elif op == 2:
                has |= (rpos < pos + w) and (rpos + ln > pos - 1 - w)
                rpos += ln
        if spl:
            continue
        (ind if has else noind).add(qname(rd))
    noind -= ind
    return len(ind), len(noind)


def r2_verdict(row):
    """Corrected verdict over all material. The round-1 rule used only the three Illumina libraries (two
    genotypes: Mexico GA IIx, Peru genotype 1); here the wording names them and adds the other material."""
    ill = {r: row.get(f"{r}_af_pub", np.nan) for r in ("SRR524725", "SRR646564", "SRR650708")}
    if any(pd.isna(v) for v in ill.values()):
        base = "not assessable in the three Illumina libraries"
    elif all(v >= 0.9 for v in ill.values()):
        base = ("published base fixed in the three Illumina libraries (Mexico GA IIx genotype, Peru genotype 1): "
                "WBPS consensus error")
    elif all(v <= 0.02 for v in ill.values()):
        base = ("published base absent from the three Illumina libraries (published-sequence error, copy/allele "
                "not sampled, or paralogue of another locus)")
    elif all(v >= 0.05 for v in ill.values()):
        base = ("published base at intermediate fraction in the three Illumina libraries (two genotypes: Mexico "
                "GA IIx, Peru genotype 1): collapsed copy / paralogous sequence variant in those genotypes")
    else:
        base = "published base present in some of the three Illumina libraries only"
    seen, notseen, few = [], [], []
    for r in ("SRR522869", "SRR522868", "SRR644531", "SRR14668031", "SRR14668032", "SRR14668033"):
        n = row.get(f"{r}_q0_depth", np.nan)
        k = row.get(f"{r}_q0_pub", np.nan)
        if pd.isna(n) or n < 8:
            few.append(r)
        elif k > 0:
            seen.append(f"{r} {int(k)}/{int(n)}")
        else:
            notseen.append(f"{r} 0/{int(n)}")
    return (base + "; other material: seen in " + (", ".join(seen) or "none") + "; not seen in "
            + (", ".join(notseen) or "none") + "; < 8 informative fragments in " + (", ".join(few) or "none")
            + " (presence in some material says nothing about isolates that were not sequenced)")


def stage_supersede():
    P = pd.read_csv(PVRS, sep="\t", dtype={"read_verdict": str})
    if "read_verdict_round1" in P.columns:   # already rewritten: rebuild from the saved round-1 copy
        P = pd.read_csv(SUPERSEDED_COPY, sep="\t", dtype={"read_verdict": str})
    else:
        SUPERSEDED_DIR.mkdir(parents=True, exist_ok=True)
        if not SUPERSEDED_COPY.exists():
            shutil.copy2(PVRS, SUPERSEDED_COPY)
    bams = {r: pysam.AlignmentFile(str(BAMPATH[r])) for r in RNA}
    new = {f"{r}_{c}": [] for r in RNA for c in ("q0_ref", "q0_pub", "q0_depth", "af_pub", "q20_ref", "q20_pub",
                                                    "q20_depth")}
    cache = {}
    for row in P.itertuples():
        for r in RNA:
            for q in (0, 20):
                key = (r, row.contig, row.pos, row.diff_type, row.ref_base, row.published_base, q)
                if key not in cache:
                    if row.contig not in bams[r].references:
                        cache[key] = (np.nan, np.nan, np.nan)
                    elif row.diff_type == "SNV":
                        c = base_counts_33(bams[r], row.contig, int(row.pos), q)
                        cache[key] = (c[row.ref_base], c[row.published_base], sum(c.values()))
                    else:
                        a, nn = indel_near_counts_33(bams[r], row.contig, int(row.pos), q)
                        cache[key] = (nn, a, a + nn)
                ref, pub, dep = cache[key]
                new[f"{r}_q{q}_ref"].append(ref)
                new[f"{r}_q{q}_pub"].append(pub)
                new[f"{r}_q{q}_depth"].append(dep)
                if q == 0:
                    new[f"{r}_af_pub"].append(round(pub / dep, 3) if dep and dep == dep else np.nan)
    Q = P.copy()
    pos = Q.columns.get_loc("called_site_in_variants_table")
    for i, (k, v) in enumerate(new.items()):
        Q.insert(pos + i, k, v)
    Q.insert(Q.columns.get_loc("read_verdict") + 1, "read_verdict_round1", P.read_verdict)
    Q["read_verdict"] = [r2_verdict(r) for r in Q.to_dict("records")]
    Q["r2_note"] = ("round 2 (50_variant_counts_all_material.py stage supersede): egg RNA-seq columns added "
                    "(SRR14668032/33; HISAT2 BAMs; position-based duplicates; CIGAR N = not covering); "
                    "read_verdict reworded (round-1 text in read_verdict_round1); per-library counts unchanged")
    Q["count_definition"] = PVRS_COUNT_DEFINITION
    Q.to_csv(PVRS, sep="\t", index=False)
    # superseded-files register
    entry = dict(old_file="results/read_based/published_variant_read_support.tsv",
                 old_rows_or_columns="column read_verdict (all rows); no columns for the Zambian egg libraries",
                 superseded_by=("results/read_based/published_variant_read_support.tsv (rewritten in place; round-1 copy: "
                                "results/read_based/superseded_round1/published_variant_read_support.round1.tsv); "
                                "r2_variant_counts_all_material.tsv; r2_variant_counts_summary.tsv"),
                 note=("read_verdict said 'in all Illumina runs' for a rule that used three Illumina libraries of two "
                       "genotypes (Mexico GA IIx, Peru genotype 1); reworded to name them and to list the other material "
                       "(seen / not seen / < 8 fragments); round-1 text kept in read_verdict_round1; 14 columns added for "
                       "SRR14668032/33 (same counting rule as 33_summaries.py; S2-01). Per-library counts of the seven "
                       "DNA runs are unchanged (family BAMs, round 1); the round-2 fragment counts on full BAMs with both "
                       "filters are in r2_variant_counts_all_material.tsv"))
    # the register is hand-maintained plain TSV (no quoting): replace this file's row as text, in place, so that a
    # re-run is a byte-level fixed point (final integration, 2026-12-13); append it if absent
    line = "\t".join(entry[c] for c in ("old_file", "old_rows_or_columns", "superseded_by", "note"))
    lines = SUPERSEDED_LIST.read_text().rstrip("\n").split("\n")
    hits = [i for i, ln in enumerate(lines) if i > 0 and ln.split("\t", 1)[0] == entry["old_file"]]
    if hits:
        lines[hits[0]] = line
        lines = [ln for i, ln in enumerate(lines) if i not in hits[1:]]
    else:
        lines.append(line)
    SUPERSEDED_LIST.write_text("\n".join(lines) + "\n")
    print(f"[supersede] rewrote {PVRS.name} ({len(Q)} rows, {Q.shape[1]} columns); copy in {SUPERSEDED_COPY}")


if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    if st in ("counts", "all"):
        stage_counts()
    if st in ("zambia", "all"):
        stage_zambia()
    if st in ("summary", "all"):
        stage_summary()
    if st in ("supersede", "all"):
        stage_supersede()
