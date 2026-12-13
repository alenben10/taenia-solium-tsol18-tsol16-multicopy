#!/usr/bin/env python3
"""Round 2, evidence layer, step 6 (triage S1-14): read evidence at the 24 gene models that combine an OAF unit with
oncA-like units (results/antigen_family/oaf_oncA_mixed_architecture.tsv; read-only).

Question: is each model one transcript, or adjacent array genes fused by the annotation? This step only COLLECTS
evidence and freezes it into the bundle (inputs_round2/mixed_*.tsv); the rule and the classes are applied by
e15_r2_mixed_architecture.py (pure Python, no BAM).

1. Models. CDS segments of the selected transcript of each gene from the GFF3 of its gene set (WBPS19 GFF3 for tsol_wbps,
   tsag, tasi, tmul, emul; NCBI GFF of GCA_001870725.1 for tsol_gb, on assembly tsol_mex). The spliced CDS is translated
   and compared with the proteome sequence (data/proteomes/<tag>.longest_isoform.faa). Unit protein coordinates are
   mapped onto exons phase-aware: residue r occupies CDS nucleotides p0 + 3(r-1) + 1 .. p0 + 3r, p0 = phase of the
   5'-most CDS segment. An exon CARRIES a unit if >= 3 nt of the unit lie in it (one codon). tsol_gb models (tsol_mex
   coordinates) are lifted to tsol_wbps through the frozen whole-contig alignment (bundle contig_colinearity.tsv,
   other_vs_wbps, minimap2 cs tag); every exon boundary must lift without an indel inside the exon.
2. BAMs (one thread, pysam): T. solium (tsol_wbps and lifted tsol_gb): the 33 HISAT2 pass-1 BAMs (first 10 M pairs,
   data/rnaseq/hisat2/pass1/*.bam) + the two full-depth egg BAMs (data/antigen_family/rnaseq/SRR1466803{2,3}.tsol_wbps.bam,
   library <run>_full); T. multiceps / E. multilocularis: the module-13 genome-wide HISAT2 BAMs
   (data/xspecies_expression/hisat2/<run>.genome.bam, first 10 M pairs, --max-intronlen 20000, no annotation).
   T. saginata / T. asiatica: no transcript data on disk (their models are recorded, nothing is counted).
3. Counting convention = workflow/06_expression/22_junctions.py (expression team): primary alignments only (0x4, 0x100,
   0x800 unset); every CIGAR N is an intron (1-based first / last intronic base); both anchors >= 8 aligned bases; a
   fragment (read name without /1 /2) counts once per intron; UNIQUE = every supporting mate has NH:i:1. The MAPQ >= 10
   count (all supporting mates MAPQ >= 10) is reported alongside. For T. solium the recount is compared with
   results/expression/splice_evidence/junctions_genomewide.tsv.gz (column jgw_fragments_unique).
   Per model and library:
   * every model intron: fragments, unique, MAPQ>=10, XS strand;
   * competing junctions: any observed junction sharing exactly one end with a model intron (row_type competitor);
   * exon coverage: unique (NH:i:1) primary reads, mean depth and fraction of bases with depth >= 1 per CDS exon;
   * bridge links: fragments (all primary alignments of the name, every one NH:i:1) whose aligned blocks touch an
     OAF-side exon (exon index <= last exon carrying OAF residues) AND an oncA-side exon (>= first exon carrying oncA
     residues), in four exclusive kinds: spliced_tie_model_introns (>= 1 N equal to a bridge intron, every N a model
     intron), spliced_tie_with_nonmodel_junction (>= 1 bridge intron, >= 1 non-model N), spliced_tie_other_path (>= 1 N,
     none of them a bridge intron: the two sides joined by another splice path, e.g. through an unannotated exon or
     skipping the generic exon), unspliced_both_sides (no N: genomic DNA / pre-mRNA possible);
   * soft-clip groups: primary NH:i:1 reads with a soft clip >= 10 nt, grouped by (contig, clip position, side) over all
     libraries of the species; kept if >= 3 reads; consensus of the clipped bases (majority per position from the clip
     point outward); class: splice_overhang (consensus matches, at >= 90 %, the sequence across a model intron or an
     observed junction starting / ending at the clip point), genomic_mismatch (matches the genomic continuation at
     >= 80 %), polyA (transcript 3' side, >= 80 % A in transcript orientation), other_5p / other_3p (transcript
     orientation); an other_5p group whose first aligned base is preceded (transcript orientation) by AG and whose 12
     clipped nt next to the clip point recur at >= 2 distinct such clip sites of the same species is flagged
     leader_candidate (spliced-leader test without a reference leader sequence; acceptor_AG reported for every group).
4. T. solium ESTs / cDNA: est_alignments.tsv.gz (expression team, primary minimap2 splice alignments, exact introns)
   and the GenBank-record blocks of the bundle (alignment_blocks.tsv, tsol_wbps primary; introns = gaps >= 30 bp
   between consecutive blocks): introns spliced exactly, and alignments that touch both an OAF-side and an oncA-side exon.
5. Other inputs frozen for the grading layer: UniProt A0ACN2YQD6 JSON (data/gene_models_r2/uniprot/, fetched once with a
   plain HTTPS GET, generic user agent) and the one ENA portal query for public T. saginata / T. asiatica RNA-seq
   (data/gene_models_r2/mixed/ena/). No network in this step.
Bundle files: mixed_models_exons.tsv, mixed_intron_counts.tsv, mixed_exon_coverage.tsv, mixed_bridge_links.tsv,
mixed_softclips.tsv, mixed_libraries.tsv, mixed_uniprot_A0ACN2YQD6.json, mixed_ena_tsag_tasi_rnaseq.tsv; MANIFEST.tsv rows
are replaced in place (stamp '(mixed_frozen_utc)'). Working files: data/gene_models_r2/mixed/. One CPU thread, nice -n 10.
"""
import datetime
import gzip
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gmlib as G  # noqa: E402
import r2lib as L  # noqa: E402

D = G.ROOT / "data/gene_models_r2/mixed"
MIXED = G.AF / "oaf_oncA_mixed_architecture.tsv"
MIN_ANCHOR = 8
MIN_CLIP = 10
MIN_CLIP_READS = 3
CARRY_MIN_NT = 3
INTRON_GAP_MIN = 30
SPECIES = {"tsol_wbps": "Taenia solium", "tsol_gb": "Taenia solium", "tsag": "Taenia saginata",
           "tasi": "Taenia asiatica", "tmul": "Taenia multiceps", "emul": "Echinococcus multilocularis"}
WBPS_GFF = {"tsag": "taenia_saginata.PRJNA71493", "tasi": "taenia_asiatica.PRJNA299871",
            "tmul": "taenia_multiceps.PRJNA307624", "emul": "echinococcus_multilocularis.PRJEB122"}
BAMSET = {"tsol_wbps": "tsol", "tsol_gb": "tsol", "tmul": "tmul", "emul": "emul"}
NEW_FILES = ("mixed_models_exons.tsv", "mixed_intron_counts.tsv", "mixed_exon_coverage.tsv", "mixed_bridge_links.tsv",
             "mixed_softclips.tsv", "mixed_libraries.tsv", "mixed_uniprot_A0ACN2YQD6.json",
             "mixed_ena_tsag_tasi_rnaseq.tsv")


# ------------------------------------------------------------------------------------------------ inputs
def gff_path(tag):
    if tag == "tsol_wbps":
        return G.gff_tsol_wbps()
    if tag == "tsol_gb":
        v = G.cfg("gff_tsol_mex")
        p = Path(v) if v else Path("data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz")
        return p if p.is_absolute() else G.ROOT / p
    sp = WBPS_GFF[tag]
    return G.ROOT / f"data/annotation/raw/wbps/{sp}/{sp}.WBPS19.annotations.gff3.gz"


def genome_path(tag):
    if tag in ("tsol_wbps", "tsol_gb"):
        return G.ROOT / f"data/antigen_family/genomes_tsol/{'tsol_wbps' if tag == 'tsol_wbps' else 'tsol_mex'}.fa"
    return G.ROOT / f"data/antigen_family/genomes/{tag}.fa"


def cds_models(tag, genes):
    """{gene: dict(contig, strand, cds=[(a,b)...] genomic order, phases={(a,b): phase}, transcript_id, protein_id)}"""
    gm = G.read_tsv(G.ROOT / f"data/proteomes/{tag}.gene_map.tsv", dtype=str)
    gm = gm[(gm.selected == "1") & gm.gene_id.isin(genes)]
    if tag == "tsol_gb":
        key = {r.protein_id: r.gene_id for r in gm.itertuples()}
    else:
        key = {r.transcript_id: r.gene_id for r in gm.itertuples()}
    meta = {r.gene_id: (r.transcript_id, r.protein_id) for r in gm.itertuples()}
    out = {}
    with gzip.open(gff_path(tag), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            at = G.parse_gff_attrs(f[8])
            if tag == "tsol_gb":
                k = at.get("protein_id", "")
            else:
                k = at.get("Parent", "").replace("transcript:", "")
            if k not in key:
                continue
            g = key[k]
            d = out.setdefault(g, dict(contig=f[0], strand=f[6], cds=[], phases={}, transcript_id=meta[g][0],
                                       protein_id=meta[g][1]))
            a, b = int(f[3]), int(f[4])
            d["cds"].append((a, b))
            d["phases"][(a, b)] = int(f[7]) if f[7] in "012" else 0
    for d in out.values():
        d["cds"] = sorted(d["cds"])
    return out


def parse_units(s):
    out = []
    for i, x in enumerate(str(s).split(";"), 1):
        rng, cls, bits = x.split(":")
        a, b = rng.split("-")
        out.append(dict(unit_index=i, aa_from=int(a), aa_to=int(b), unit_class=cls, bits=float(bits)))
    return out


# ------------------------------------------------------------------------------------------------ lift tsol_mex -> tsol_wbps
class Lift:
    def __init__(self):
        C = G.read_tsv(L.BUNDLE / "contig_colinearity.tsv")
        self.C = C[(C.direction == "other_vs_wbps") & (C.query_assembly == "tsol_mex") & (C.target_assembly == "tsol_wbps")]

    def pos(self, contig, x):
        """(wbps contig, position, alignment strand) of tsol_mex contig position x, or None."""
        for r in self.C[self.C["query"] == contig].itertuples():
            if not (int(r.q1) <= x <= int(r.q2)):
                continue
            for kind, ql, qh, t1, t2 in L.cs_walk(r.cs, r.strand, int(r.q1) - 1, int(r.q2), int(r.t1) - 1):
                if kind in "=*" and ql <= x <= qh:
                    return r.target, (t1 + (x - ql) if r.strand == "+" else t1 + (qh - x)), r.strand
        return None

    def model(self, m):
        new, notes = [], []
        tgt, strand_aln = None, None
        for a, b in m["cds"]:
            pa, pb = self.pos(m["contig"], a), self.pos(m["contig"], b)
            if pa is None or pb is None:
                return None, f"exon {a}-{b} not lifted"
            if tgt is None:
                tgt, strand_aln = pa[0], pa[2]
            if pa[0] != tgt or pb[0] != tgt:
                return None, f"exon {a}-{b} lifts to two tsol_wbps contigs"
            lo, hi = min(pa[1], pb[1]), max(pa[1], pb[1])
            if hi - lo != b - a:
                notes.append(f"exon {a}-{b}: length changes on lift ({b - a + 1} -> {hi - lo + 1})")
            new.append((lo, hi))
        strand = m["strand"] if strand_aln == "+" else ("-" if m["strand"] == "+" else "+")
        d = dict(m, contig=tgt, strand=strand, cds=sorted(new), lift_note=";".join(notes) or "exact",
                 orig_contig=m["contig"], orig_strand=m["strand"], orig_cds=m["cds"])
        return d, d["lift_note"]


# ------------------------------------------------------------------------------------------------ model layout
def layout(m, units, genome, protein_seq):
    """exon table rows in transcript order with units carried; translation check."""
    ex_tx = sorted(m["cds"], reverse=(m["strand"] == "-"))
    phase_src = m.get("orig_cds", m["cds"])
    first_orig = sorted(phase_src, reverse=(m.get("orig_strand", m["strand"]) == "-"))[0]
    p0 = m["phases"].get(first_orig, 0)
    nt = G.spliced_seq(genome, m["contig"], m["strand"], m["cds"])
    prot = G.translate(nt[p0:]).rstrip("*")
    ref = protein_seq.rstrip("*")
    match = prot == ref or prot.replace("X", "") == ref.replace("X", "")
    rows, cum = [], 0
    for i, (a, b) in enumerate(ex_tx, 1):
        n = b - a + 1
        lo, hi = cum + 1, cum + n
        cum += n
        carried = []
        for u in units:
            u_lo, u_hi = p0 + 3 * (u["aa_from"] - 1) + 1, p0 + 3 * u["aa_to"]
            ov = min(hi, u_hi) - max(lo, u_lo) + 1
            if ov >= CARRY_MIN_NT:
                carried.append((u, ov))
        rows.append(dict(exon_index=i, exon_start=a, exon_end=b, exon_len=n, cds_nt_from=lo, cds_nt_to=hi,
                         aa_from=max(1, (lo - p0 + 2) // 3), aa_to=max(0, (hi - p0) // 3),
                         units_on_exon=";".join(f"{u['unit_class']}#{u['unit_index']}:{u['aa_from']}-{u['aa_to']}({ov}nt)"
                                                for u, ov in carried) or "none",
                         carries_OAF=any(u["unit_class"] == "OAF" for u, _ in carried),
                         carries_oncA=any(u["unit_class"] == "oncA_like" for u, _ in carried),
                         carries_generic=any(u["unit_class"] == "generic_FnIII" for u, _ in carried)))
    oaf = [r["exon_index"] for r in rows if r["carries_OAF"]]
    onc = [r["exon_index"] for r in rows if r["carries_oncA"]]
    iO, iA = max(oaf), min(onc)
    for r in rows:
        k = r["exon_index"]
        r["side"] = ("OAF_side" if k <= iO else "oncA_side" if k >= iA else "bridge_internal") if iO < iA else \
            ("OAF_and_oncA_same_exon" if k == iO == iA else ("OAF_side" if k < iA else "oncA_side"))
    return rows, dict(phase0=p0, translation_matches_proteome=bool(match), translated_len=len(prot),
                      proteome_len=len(ref), last_OAF_exon=iO, first_oncA_exon=iA)


# ------------------------------------------------------------------------------------------------ BAMs
def library_table():
    rows = []
    LB = G.read_tsv(L.BUNDLE / "rnaseq_libraries.tsv")
    for r in LB.itertuples():
        p = (G.ROOT / f"data/antigen_family/rnaseq/{r.run}.tsol_wbps.bam" if r.depth == "full_depth_existing_bam"
             else G.ROOT / f"data/rnaseq/hisat2/pass1/{r.run}.bam")
        rows.append(dict(bam_set="tsol", library=r.library, run=r.run, stage=r.stage_group, stage_group=r.stage_group,
                         depth=r.depth, gDNA_dominated=(r.stage_group == "egg"),
                         in_pool=not (r.depth == "first_10M_pairs" and r.run in set(LB[LB.depth == "full_depth_existing_bam"].run)),
                         bam=G.rel(p)))
    Q = G.read_tsv(G.XS / "qc_summary.tsv", dtype=str)
    for r in Q[Q.species_tag.isin(["tmul", "emul"])].itertuples():
        p = G.ROOT / f"data/xspecies_expression/hisat2/{r.run}.genome.bam"
        rows.append(dict(bam_set=r.species_tag, library=r.run, run=r.run, stage=r.stage, stage_group=r.stage_group,
                         depth="first_10M_pairs", gDNA_dominated=False, in_pool=True, bam=G.rel(p),
                         low_mapping=r.low_mapping, exclude_from_calls=r.exclude_from_calls))
    T = pd.DataFrame(rows)
    T["bam_exists"] = [(G.ROOT / b).exists() for b in T.bam]
    return T


def fname(read):
    q = read.query_name
    return q[:-2] if q.endswith(("/1", "/2")) else q


def junctions_of(read):
    pos = read.reference_start
    blocks, js, cur = [], [], 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):
            cur += n; pos += n
        elif op == 2:
            pos += n
        elif op == 3:
            blocks.append(cur); cur = 0
            js.append((pos + 1, pos + n)); pos += n
    blocks.append(cur)
    for i, (s, e) in enumerate(js):
        yield s, e, blocks[i], blocks[i + 1]


def scan(model, exrows, lib, bam_path):
    """one model x one library."""
    contig = model["contig"]
    ex = {r["exon_index"]: (r["exon_start"], r["exon_end"]) for r in exrows}
    span_lo, span_hi = min(a for a, _ in ex.values()), max(b for _, b in ex.values())
    n0 = span_hi - span_lo + 1
    cov = np.zeros(n0 + 2, dtype=np.int64)
    J = defaultdict(dict)       # (s, e) -> name -> [unique, mapq10, xs, minanchor]
    frag = defaultdict(lambda: dict(blocks=[], ns=set(), uniq=True))
    clips = []
    nreads_ex = Counter()
    with pysam.AlignmentFile(str(G.ROOT / bam_path)) as bam:
        if contig not in bam.references:
            return None
        for r in bam.fetch(contig, max(0, span_lo - 1), span_hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            nh = r.get_tag("NH") if r.has_tag("NH") else 1
            q = fname(r)
            if "N" in r.cigarstring:
                xs = r.get_tag("XS") if r.has_tag("XS") else "."
                for s, e, la, ra in junctions_of(r):
                    if la < MIN_ANCHOR or ra < MIN_ANCHOR:
                        continue
                    d = J[(s, e)]
                    if q in d:
                        o = d[q]; o[0] = o[0] and nh == 1; o[1] = o[1] and r.mapping_quality >= 10
                        o[3] = max(o[3], min(la, ra))
                        if o[2] == ".":
                            o[2] = xs
                    else:
                        d[q] = [nh == 1, r.mapping_quality >= 10, xs, min(la, ra)]
                    frag[q]["ns"].add((s, e))
            f = frag[q]
            f["uniq"] = f["uniq"] and nh == 1
            bl = r.get_blocks()
            f["blocks"].extend(bl)
            if nh != 1:
                continue
            for a0, b0 in bl:
                lo, hi = max(a0 + 1, span_lo), min(b0, span_hi)
                if hi >= lo:
                    cov[lo - span_lo] += 1
                    cov[hi - span_lo + 1] -= 1
            for k, (a, b) in ex.items():
                if any(b0 >= a and a0 + 1 <= b for a0, b0 in bl):
                    nreads_ex[k] += 1
            cig = r.cigartuples
            seq = r.query_sequence or ""
            if cig and seq:
                if cig[0][0] == 4 and cig[0][1] >= MIN_CLIP:
                    clips.append((r.reference_start + 1, "left", seq[:cig[0][1]]))
                if cig[-1][0] == 4 and cig[-1][1] >= MIN_CLIP:
                    clips.append((r.reference_end, "right", seq[-cig[-1][1]:]))
    depth = np.cumsum(cov)[:n0]
    covrows = []
    for k, (a, b) in ex.items():
        seg = depth[a - span_lo:b - span_lo + 1]
        covrows.append(dict(exon_index=k, mean_depth_unique=round(float(seg.mean()), 3),
                            frac_bases_depth_ge1=round(float((seg >= 1).mean()), 4), reads_unique=nreads_ex[k]))
    jrows = []
    for (s, e), d in J.items():
        xp = sum(v[2] == "+" for v in d.values()); xm = sum(v[2] == "-" for v in d.values())
        jrows.append(dict(intron_start=s, intron_end=e, fragments_all=len(d),
                          fragments_unique=sum(v[0] for v in d.values()),
                          fragments_mapq10=sum(v[1] for v in d.values()),
                          xs=("+" if xp > xm else "-" if xm > xp else "."), max_anchor=max(v[3] for v in d.values())))
    return dict(cov=covrows, junctions=jrows, frags=frag, clips=clips)


def links(frags, exrows, bridge_introns, model_introns, iO, iA, strand):
    """fragments touching OAF-side and oncA-side exons."""
    order = {r["exon_index"]: (r["exon_start"], r["exon_end"]) for r in exrows}
    out = Counter()
    ex_names = defaultdict(list)
    for q, f in frags.items():
        if not f["uniq"]:
            continue
        touched = {k for k, (a, b) in order.items() if any(b0 >= a and a0 + 1 <= b for a0, b0 in f["blocks"])}
        if not touched or min(touched) > iO or max(touched) < iA:
            continue
        bridge_n = f["ns"] & bridge_introns
        all_model = f["ns"] <= model_introns
        if bridge_n and all_model:
            kind = "spliced_tie_model_introns"
        elif bridge_n:
            kind = "spliced_tie_with_nonmodel_junction"
        elif f["ns"]:
            kind = "spliced_tie_other_path"
        else:
            kind = "unspliced_both_sides"
        out[kind] += 1
        if len(ex_names[kind]) < 3:
            ex_names[kind].append(q)
    return out, ex_names


# ------------------------------------------------------------------------------------------------ soft clips
def consensus(seqs, side):
    """majority base per position counted from the clip point outward (left clips are reversed first)."""
    ss = [s[::-1] if side == "left" else s for s in seqs]
    n = max(len(s) for s in ss)
    cons = []
    for i in range(n):
        c = Counter(s[i] for s in ss if len(s) > i)
        if sum(c.values()) < max(2, len(ss) // 2):
            break
        cons.append(c.most_common(1)[0][0])
    s = "".join(cons)
    return s[::-1] if side == "left" else s


def ident(a, b):
    n = min(len(a), len(b))
    if n == 0:
        return 0.0
    return sum(x == y for x, y in zip(a[:n], b[:n])) / n


def classify_clip(genome, contig, pos, side, cons, strand, junction_set):
    """genomic orientation consensus; left clip: sequence that would lie before `pos`; right: after `pos`."""
    n = len(cons)
    if side == "left":
        cont = genome.fetch(contig, pos - n, pos - 1)
        cand = [genome.fetch(contig, s - n, s - 1) for (s, e) in junction_set if e + 1 == pos]
        near = lambda x: ident(cons[::-1], x[::-1])  # noqa: E731  compare from the clip point outward
    else:
        cont = genome.fetch(contig, pos + 1, pos + n)
        cand = [genome.fetch(contig, e + 1, e + n) for (s, e) in junction_set if s - 1 == pos]
        near = lambda x: ident(cons, x)  # noqa: E731
    if any(near(c) >= 0.9 for c in cand if c):
        return "splice_overhang"
    if near(cont) >= 0.8:
        return "genomic_mismatch"
    tx_side = ("5p" if side == "left" else "3p") if strand == "+" else ("3p" if side == "left" else "5p")
    tx = cons if strand == "+" else G.revcomp(cons)
    if tx_side == "3p" and len(tx) >= MIN_CLIP and tx.count("A") / len(tx) >= 0.8:
        return "polyA"
    return f"other_{tx_side}"


def acceptor_ag(genome, contig, pos, side, strand):
    """transcript-5' clip: is the genomic dinucleotide just upstream of the first aligned base (transcript orientation) AG
    (a possible trans-splice acceptor)? False for transcript-3' clips."""
    if strand == "+" and side == "left":
        return genome.fetch(contig, pos - 2, pos - 1) == "AG"
    if strand == "-" and side == "right":
        return G.revcomp(genome.fetch(contig, pos + 1, pos + 2)) == "AG"
    return False


# ------------------------------------------------------------------------------------------------ ESTs / cDNA (T. solium)
def est_evidence(mods):
    rows = []
    EA = pd.read_csv(G.SE / "est_alignments.tsv.gz", sep="\t")
    EA = EA[EA.primary.astype(str) == "True"]
    B = G.read_tsv(L.BUNDLE / "alignment_blocks.tsv")
    B = B[(B.assembly == "tsol_wbps") & (B.tp == "P")]
    alns = []
    for r in EA.itertuples():
        ints = [tuple(int(v) for v in x.split("-")) for x in str(r.introns).split(",") if "-" in x]
        bl, cur = [], int(r.start)
        for s, e in sorted(ints):
            bl.append((cur, s - 1)); cur = e + 1
        bl.append((cur, int(r.end)))
        alns.append(("EST_expression_team", r.accession, r.contig, bl, set(ints)))
    for (q, a), g in B.groupby(["query", "aln_id"]):
        g = g.sort_values("t1")
        bl = list(zip(g.t1.astype(int), g.t2.astype(int)))
        ints = {(bl[i][1] + 1, bl[i + 1][0] - 1) for i in range(len(bl) - 1) if bl[i + 1][0] - bl[i][1] - 1 >= INTRON_GAP_MIN}
        alns.append(("record_bundle_blocks", q, g.contig.iloc[0], bl, ints))
    for key, (m, exrows, info) in mods.items():
        if m["bam_set"] != "tsol":
            continue
        ex = {r["exon_index"]: (r["exon_start"], r["exon_end"]) for r in exrows}
        mi = set(G.introns_of(m["cds"]))
        bri = set(m["bridge_introns"])
        lo, hi = min(a for a, _ in ex.values()), max(b for _, b in ex.values())
        for src, acc, contig, bl, ints in alns:
            if contig != m["contig"] or max(b for _, b in bl) < lo or min(a for a, _ in bl) > hi:
                continue
            touched = sorted({k for k, (a, b) in ex.items() if any(b0 >= a and a0 <= b for a0, b0 in bl)})
            if not touched:
                continue
            exact = sorted(i for i in ints if i in mi)
            nonmodel = sorted(i for i in ints if i not in mi and lo <= i[0] <= hi)
            covers_unspliced = sorted(i for i in mi if any(a0 < i[0] and b0 > i[1] for a0, b0 in bl))
            rows.append(dict(model_key=key, source=src, accession=acc, contig=contig,
                             aln_blocks=";".join(f"{a}-{b}" for a, b in bl), exons_touched=",".join(map(str, touched)),
                             model_introns_exact=";".join(f"{s}-{e}" for s, e in exact) or "none",
                             bridge_introns_exact=";".join(f"{s}-{e}" for s, e in exact if (s, e) in bri) or "none",
                             nonmodel_introns=";".join(f"{s}-{e}" for s, e in nonmodel) or "none",
                             model_introns_retained=";".join(f"{s}-{e}" for s, e in covers_unspliced) or "none",
                             touches_OAF_side=min(touched) <= info["last_OAF_exon"],
                             touches_oncA_side=max(touched) >= info["first_oncA_exon"]))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ main
def main():
    D.mkdir(parents=True, exist_ok=True)
    M = G.read_tsv(MIXED, dtype=str)
    lift = Lift()
    LB = library_table()
    mods, exon_rows = {}, []
    for tag, g in M.groupby("tag", sort=False):
        cm = cds_models(tag, set(g.gene_id))
        genome = G.Genome(genome_path(tag))
        prot = G.read_fasta(G.ROOT / f"data/proteomes/{tag}.longest_isoform.faa", key=lambda h: h.split()[0])
        for r in g.itertuples():
            m = cm[r.gene_id]
            m["bam_set"] = BAMSET.get(tag, "none")
            units = parse_units(r.units)
            rows, info = layout(m, units, genome, prot[r.protein])
            if tag == "tsol_gb":
                ml, note = lift.model(m)
                if ml is None:
                    raise SystemExit(f"{r.gene_id}: {note}")
                ml["bam_set"] = "tsol"
                gw = G.Genome(G.GENOME)
                rows_l, info_l = layout(ml, units, gw, prot[r.protein])
                assert [x["units_on_exon"] for x in rows_l] == [x["units_on_exon"] for x in rows]
                for x, y in zip(rows_l, rows):
                    x["orig_contig"], x["orig_exon_start"], x["orig_exon_end"] = m["contig"], y["exon_start"], y["exon_end"]
                info_l["translation_matches_proteome_orig_assembly"] = info["translation_matches_proteome"]
                m, rows, info = ml, rows_l, info_l
                info["lift"] = note
            else:
                for x in rows:
                    x["orig_contig"], x["orig_exon_start"], x["orig_exon_end"] = m["contig"], x["exon_start"], x["exon_end"]
                info["lift"] = "not_lifted"
            ex_tx = [(x["exon_start"], x["exon_end"]) for x in rows]
            iO, iA = info["last_OAF_exon"], info["first_oncA_exon"]
            # introns in transcript order: intron k lies between exon k and k+1
            ints = []
            for k in range(len(ex_tx) - 1):
                a, b = ex_tx[k], ex_tx[k + 1]
                ints.append((min(a[1], b[1]) + 1, max(a[0], b[0]) - 1) if m["strand"] == "+" else (b[1] + 1, a[0] - 1))
            m["introns_tx"] = ints
            m["bridge_introns"] = [ints[k - 1] for k in range(iO, iA)] if iO < iA else []
            key = f"{tag}|{r.gene_id}"
            mods[key] = (m, rows, info)
            for x in rows:
                exon_rows.append(dict(model_key=key, tag=tag, species=SPECIES[tag], gene_id=r.gene_id,
                                      protein_id=r.protein, transcript_id=m["transcript_id"],
                                      assembly=("tsol_wbps" if m["bam_set"] == "tsol" else tag), contig=m["contig"],
                                      strand=m["strand"], feature="exon", index=x["exon_index"], start=x["exon_start"],
                                      end=x["exon_end"], length=x["exon_len"], cds_nt_from=x["cds_nt_from"],
                                      cds_nt_to=x["cds_nt_to"], aa_from=x["aa_from"], aa_to=x["aa_to"],
                                      units_on_feature=x["units_on_exon"], side=x["side"], is_bridge_intron=False,
                                      splice_dinucleotides="NA",
                                      orig_contig=x["orig_contig"], orig_start=x["orig_exon_start"],
                                      orig_end=x["orig_exon_end"], unit_order=r.unit_order, units=r.units,
                                      phase0=info["phase0"], translation_matches_proteome=info["translation_matches_proteome"],
                                      last_OAF_exon=iO, first_oncA_exon=iA, lift=info["lift"], bam_set=m["bam_set"]))
            gref = G.Genome(G.GENOME) if m["bam_set"] == "tsol" else G.Genome(genome_path(tag))
            for k, (s, e) in enumerate(ints, 1):
                exon_rows.append(dict(model_key=key, tag=tag, species=SPECIES[tag], gene_id=r.gene_id,
                                      protein_id=r.protein, transcript_id=m["transcript_id"],
                                      assembly=("tsol_wbps" if m["bam_set"] == "tsol" else tag), contig=m["contig"],
                                      strand=m["strand"], feature="intron", index=k, start=s, end=e, length=e - s + 1,
                                      cds_nt_from=pd.NA, cds_nt_to=pd.NA, aa_from=pd.NA, aa_to=pd.NA,
                                      units_on_feature=f"between_exon_{k}_and_{k + 1}",
                                      side=("bridge" if (s, e) in m["bridge_introns"] else
                                            ("OAF_side" if k < iO else "oncA_side")),
                                      is_bridge_intron=(s, e) in m["bridge_introns"],
                                      splice_dinucleotides=G.intron_dinuc(gref, m["contig"], m["strand"], s, e),
                                      orig_contig=pd.NA, orig_start=pd.NA, orig_end=pd.NA, unit_order=r.unit_order,
                                      units=r.units, phase0=info["phase0"],
                                      translation_matches_proteome=info["translation_matches_proteome"],
                                      last_OAF_exon=iO, first_oncA_exon=iA, lift=info["lift"], bam_set=m["bam_set"]))
    EX = pd.DataFrame(exon_rows)
    print(f"{len(mods)} models; translation matches proteome: "
          f"{sum(v[2]['translation_matches_proteome'] for v in mods.values())}", file=sys.stderr)

    # ---- BAM scan
    irows, crows, lrows, clip_raw = [], [], [], defaultdict(list)
    for key, (m, rows, info) in mods.items():
        if m["bam_set"] == "none":
            continue
        mi = set(m["introns_tx"])
        bri = set(m["bridge_introns"])
        sites_s = {s: (s, e) for s, e in mi}
        sites_e = {e: (s, e) for s, e in mi}
        for lb in LB[LB.bam_set == m["bam_set"]].itertuples():
            res = scan(m, rows, lb.library, lb.bam)
            if res is None:
                continue
            jd = {(j["intron_start"], j["intron_end"]): j for j in res["junctions"]}
            for k, (s, e) in enumerate(m["introns_tx"], 1):
                j = jd.get((s, e), dict(fragments_all=0, fragments_unique=0, fragments_mapq10=0, xs=".", max_anchor=0))
                irows.append(dict(model_key=key, row_type="model_intron", intron_index=k, contig=m["contig"],
                                  intron_start=s, intron_end=e, is_bridge_intron=(s, e) in bri, shares="both",
                                  competes_with=pd.NA, library=lb.library, bam_set=m["bam_set"],
                                  fragments_all=j["fragments_all"], fragments_unique=j["fragments_unique"],
                                  fragments_mapq10=j["fragments_mapq10"], xs=j["xs"], max_anchor=j["max_anchor"]))
            for (s, e), j in jd.items():
                if (s, e) in mi:
                    continue
                for site, kind, own in ((s, "start", sites_s.get(s)), (e, "end", sites_e.get(e))):
                    if own is None:
                        continue
                    k = m["introns_tx"].index(own) + 1
                    irows.append(dict(model_key=key, row_type="competitor", intron_index=k, contig=m["contig"],
                                      intron_start=s, intron_end=e, is_bridge_intron=own in bri, shares=kind,
                                      competes_with=f"{own[0]}-{own[1]}", library=lb.library, bam_set=m["bam_set"],
                                      fragments_all=j["fragments_all"], fragments_unique=j["fragments_unique"],
                                      fragments_mapq10=j["fragments_mapq10"], xs=j["xs"], max_anchor=j["max_anchor"]))
            for c in res["cov"]:
                crows.append(dict(model_key=key, library=lb.library, bam_set=m["bam_set"], **c))
            cnt, names = links(res["frags"], rows, bri, mi, info["last_OAF_exon"], info["first_oncA_exon"], m["strand"])
            lrows.append(dict(model_key=key, source="RNAseq", library=lb.library, accession=pd.NA,
                              spliced_tie_model_introns=cnt["spliced_tie_model_introns"],
                              spliced_tie_with_nonmodel_junction=cnt["spliced_tie_with_nonmodel_junction"],
                              spliced_tie_other_path=cnt["spliced_tie_other_path"],
                              unspliced_both_sides=cnt["unspliced_both_sides"],
                              example_fragments=";".join(f"{k}:{','.join(v)}" for k, v in sorted(names.items())) or "none"))
            allj = set(jd)
            for pos, side, s in res["clips"]:
                clip_raw[(key, m["bam_set"], m["contig"], pos, side)].append((lb.library, s, frozenset(allj)))
        print(f"  {key}: scanned", file=sys.stderr)
    IC = pd.DataFrame(irows)
    # cross-check with the expression team's genome-wide table (T. solium)
    tsc = sorted(set(IC[IC.bam_set == "tsol"].contig))
    JG = pd.DataFrame()
    if tsc:   # read directly (gmlib.load_junctions would write its cache into the production work/ directory)
        parts = [ch[ch.contig.isin(tsc)] for ch in pd.read_csv(
            G.SE / "junctions_genomewide.tsv.gz", sep="\t", chunksize=500000,
            usecols=["library", "contig", "intron_start", "intron_end", "fragments_unique"])]
        JG = pd.concat(parts)
    if len(JG):
        jg = {(r.library, r.contig, r.intron_start, r.intron_end): int(r.fragments_unique) for r in JG.itertuples()}
        IC["jgw_fragments_unique"] = [jg.get((r.library, r.contig, r.intron_start, r.intron_end), 0) if r.bam_set == "tsol"
                                      else pd.NA for r in IC.itertuples()]
    # EST / cDNA rows
    E = est_evidence(mods)
    for key, (m, rows, info) in mods.items():
        if m["bam_set"] != "tsol":
            continue
        sub = E[(E.model_key == key)] if len(E) else E
        for k, (s, e) in enumerate(m["introns_tx"], 1):
            accs = sorted({r.accession for r in sub.itertuples() if f"{s}-{e}" in str(r.model_introns_exact).split(";")}) if len(sub) else []
            ret = sorted({r.accession for r in sub.itertuples() if f"{s}-{e}" in str(r.model_introns_retained).split(";")}) if len(sub) else []
            IC = pd.concat([IC, pd.DataFrame([dict(model_key=key, row_type="model_intron", intron_index=k, contig=m["contig"],
                                                    intron_start=s, intron_end=e, is_bridge_intron=(s, e) in set(m["bridge_introns"]),
                                                    shares="both", competes_with=pd.NA, library="EST_or_cDNA", bam_set="tsol",
                                                    fragments_all=len(accs), fragments_unique=len(accs), fragments_mapq10=pd.NA,
                                                    xs=".", max_anchor=pd.NA, jgw_fragments_unique=pd.NA,
                                                    est_accessions_exact=";".join(accs) or "none",
                                                    est_accessions_retained=";".join(ret) or "none")])], ignore_index=True)
    for r in (E.itertuples() if len(E) else []):
        lrows.append(dict(model_key=r.model_key, source=r.source, library="EST_or_cDNA", accession=r.accession,
                          spliced_tie_model_introns=int(r.touches_OAF_side and r.touches_oncA_side
                                                        and r.bridge_introns_exact != "none" and r.nonmodel_introns == "none"),
                          spliced_tie_with_nonmodel_junction=int(r.touches_OAF_side and r.touches_oncA_side
                                                                 and r.bridge_introns_exact != "none" and r.nonmodel_introns != "none"),
                          spliced_tie_other_path=0,
                          unspliced_both_sides=int(r.touches_OAF_side and r.touches_oncA_side and r.model_introns_exact == "none"),
                          example_fragments=(f"blocks={r.aln_blocks};exons={r.exons_touched};exact={r.model_introns_exact};"
                                             f"nonmodel={r.nonmodel_introns};retained={r.model_introns_retained}")))
    # soft-clip groups (pooled over the libraries of the species)
    genomes = {"tsol": G.Genome(G.GENOME), "tmul": G.Genome(genome_path("tmul")), "emul": G.Genome(genome_path("emul"))}
    srows = []
    for (key, bs, contig, pos, side), lst in clip_raw.items():
        if len(lst) < MIN_CLIP_READS:
            continue
        m, rows, info = mods[key]
        cons = consensus([s for _, s, _ in lst], side)
        js = set().union(*[j for _, _, j in lst]) | set(m["introns_tx"])
        cls = classify_clip(genomes[bs], contig, pos, side, cons, m["strand"], js)
        where = []
        for x in rows:
            if x["exon_start"] <= pos <= x["exon_end"]:
                bnd = (pos == x["exon_start"] and side == "left") or (pos == x["exon_end"] and side == "right")
                where.append(f"exon{x['exon_index']}{'_boundary' if bnd else ''}:{x['side']}")
        for k, (s, e) in enumerate(m["introns_tx"], 1):
            if s <= pos <= e:
                where.append(f"intron{k}{'_bridge' if (s, e) in set(m['bridge_introns']) else ''}")
        lo = min(x["exon_start"] for x in rows); hi = max(x["exon_end"] for x in rows)
        bri_ex = [x for x in rows if info["last_OAF_exon"] <= x["exon_index"] <= info["first_oncA_exon"]]
        b_lo, b_hi = min(x["exon_start"] for x in bri_ex), max(x["exon_end"] for x in bri_ex)
        srows.append(dict(model_key=key, bam_set=bs, contig=contig, clip_pos=pos, clip_side=side, n_reads=len(lst),
                          n_libraries=len({lb for lb, _, _ in lst}),
                          reads_by_library=";".join(f"{a}:{b}" for a, b in sorted(Counter(lb for lb, _, _ in lst).items())),
                          consensus=cons, consensus_len=len(cons), clip_class=cls,
                          location=";".join(where) or ("upstream_or_downstream_of_model" if not lo <= pos <= hi else "NA"),
                          in_bridge_region=bool(b_lo <= pos <= b_hi), acceptor_AG=acceptor_ag(genomes[bs], contig, pos,
                                                                                             side, m["strand"])))
    SC = pd.DataFrame(srows)
    if len(SC):
        tail = {}
        for r in SC.itertuples():
            if r.clip_class == "other_5p" and r.acceptor_AG:
                c = r.consensus
                t12 = (c[-12:] if r.clip_side == "left" else G.revcomp(c[:12])) if len(c) >= 12 else None
                if t12:
                    tail.setdefault((r.bam_set, t12), set()).add((r.contig, r.clip_pos))
        def lead(r):
            if r.clip_class != "other_5p" or r.consensus_len < 12 or not r.acceptor_AG:
                return False
            t12 = r.consensus[-12:] if r.clip_side == "left" else G.revcomp(r.consensus[:12])
            return len(tail.get((r.bam_set, t12), ())) >= 2
        SC["leader_candidate"] = [lead(r) for r in SC.itertuples()]
    # ---- write bundle
    B = L.BUNDLE
    G.write_tsv(EX, B / "mixed_models_exons.tsv", sort=["model_key", "feature", "index"])
    G.write_tsv(IC, B / "mixed_intron_counts.tsv", sort=["model_key", "row_type", "intron_index", "intron_start", "intron_end", "library"])
    G.write_tsv(pd.DataFrame(crows), B / "mixed_exon_coverage.tsv", sort=["model_key", "exon_index", "library"])
    G.write_tsv(pd.DataFrame(lrows), B / "mixed_bridge_links.tsv", sort=["model_key", "source", "library", "accession"])
    cols = ["model_key", "bam_set", "contig", "clip_pos", "clip_side", "n_reads", "n_libraries", "reads_by_library",
            "consensus", "consensus_len", "clip_class", "location", "in_bridge_region", "acceptor_AG", "leader_candidate"]
    G.write_tsv(SC if len(SC) else pd.DataFrame(columns=cols), B / "mixed_softclips.tsv",
                sort=["model_key", "clip_pos", "clip_side"] if len(SC) else None)
    G.write_tsv(LB, B / "mixed_libraries.tsv", sort=["bam_set", "library"])
    shutil.copyfile(G.ROOT / "data/gene_models_r2/uniprot/A0ACN2YQD6.json", B / "mixed_uniprot_A0ACN2YQD6.json")
    ena = G.read_tsv(D / "ena/ena_tsag_tasi_transcriptomic.tsv")
    ena["query"] = '(tax_tree(6206) OR tax_tree(60517)) AND library_source="TRANSCRIPTOMIC" (ENA portal API, read_run)'
    ena["retrieved_utc"] = (D / "ena/retrieved_utc.txt").read_text().strip()
    ena["uniprot_retrieved_utc"] = (G.ROOT / "data/gene_models_r2/uniprot/A0ACN2YQD6.retrieved_utc.txt").read_text().strip()
    G.write_tsv(ena, B / "mixed_ena_tsag_tasi_rnaseq.tsv", sort=["run_accession"])
    # manifest: replace own rows in place
    man = G.read_tsv(B / "MANIFEST.tsv", dtype=str)
    man = man[~man.file.isin(list(NEW_FILES) + ["(mixed_frozen_utc)"])]
    body = man[~man.file.str.startswith("(")]
    tail_rows = man[man.file.str.startswith("(")]
    new = pd.DataFrame([dict(file=n, bytes=str((B / n).stat().st_size), md5=G.md5(B / n)) for n in NEW_FILES])
    stamp = pd.DataFrame([dict(file="(mixed_frozen_utc)", bytes="0",
                               md5=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))])
    man = pd.concat([body, new], ignore_index=True).sort_values("file", kind="mergesort")
    G.write_tsv(pd.concat([man, tail_rows, stamp], ignore_index=True), B / "MANIFEST.tsv")
    print(f"bundle: {len(EX)} exon/intron rows, {len(IC)} intron-count rows, {len(SC)} clip groups", file=sys.stderr)


if __name__ == "__main__":
    main()
