#!/usr/bin/env python3
"""Shared helpers for the round-1 synteny / tip-loci / phylogeny scripts (40-48, fig_synteny.py,
fig_tree_r1.py).  Imported with importlib (file name starts with a digit):

    import importlib.util as _u
    _s = _u.spec_from_file_location("r1lib", Path(__file__).with_name("49_r1_lib.py"))
    L = _u.module_from_spec(_s); _s.loader.exec_module(L)

No computation happens at import time.  All paths are relative to the repository root.
"""
import gzip, re, subprocess
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/antigen_family"
AF = ROOT / "data/antigen_family"
SYN = AF / "synteny"

# assembly tag -> (species, genome FASTA, annotation GFF, annotation kind)
W = ROOT / "data/annotation/raw/wbps"
ASM = {
    "tsol_wbps": ("Taenia solium", AF / "genomes_tsol/tsol_wbps.fa",
                  W / "taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz", "wbps"),
    "tsol_mex": ("Taenia solium", AF / "genomes_tsol/tsol_mex.fa",
                 ROOT / "data/annotation/raw/ncbi/GCA_001870725.1/GCA_001870725.1_MEX_genome_complete.1-6-13_genomic.gff.gz", "ncbi"),
    "tsol_hua": ("Taenia solium", AF / "genomes_tsol/tsol_hua.fa", None, None),
    "tsol_pun": ("Taenia solium", AF / "genomes_tsol/tsol_pun.fa", None, None),
    "tsag": ("Taenia saginata", AF / "genomes/tsag.fa",
             W / "taenia_saginata.PRJNA71493/taenia_saginata.PRJNA71493.WBPS19.annotations.gff3.gz", "wbps"),
    "tasi": ("Taenia asiatica", AF / "genomes/tasi.fa",
             W / "taenia_asiatica.PRJNA299871/taenia_asiatica.PRJNA299871.WBPS19.annotations.gff3.gz", "wbps"),
    "tmul": ("Taenia multiceps", AF / "genomes/tmul.fa",
             W / "taenia_multiceps.PRJNA307624/taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz", "wbps"),
    "htae": ("Hydatigera taeniaeformis", AF / "genomes/htae.fa",
             W / "hydatigera_taeniaeformis.PRJEB534/hydatigera_taeniaeformis.PRJEB534.WBPS19.annotations.gff3.gz", "wbps"),
    "egra": ("Echinococcus granulosus", AF / "genomes/egra.fa",
             W / "echinococcus_granulosus.PRJNA754835/echinococcus_granulosus.PRJNA754835.WBPS19.annotations.gff3.gz", "wbps"),
    "emul": ("Echinococcus multilocularis", AF / "genomes/emul.fa",
             W / "echinococcus_multilocularis.PRJEB122/echinococcus_multilocularis.PRJEB122.WBPS19.annotations.gff3.gz", "wbps"),
    "hmic": ("Hymenolepis microstoma", AF / "genomes/hmic.fa",
             W / "hymenolepis_microstoma.PRJEB124/hymenolepis_microstoma.PRJEB124.WBPS19.annotations.gff3.gz", "wbps"),
    "mcor": ("Mesocestoides corti", AF / "genomes/mcor.fa",
             W / "mesocestoides_corti.PRJEB510/mesocestoides_corti.PRJEB510.WBPS19.annotations.gff3.gz", "wbps"),
}
TSOL = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
TAENIID = TSOL + ["tsag", "tasi", "tmul", "htae", "egra", "emul"]
OUTGROUP = ["hmic", "mcor"]
# OrthoFinder species columns used to define single-copy anchors
OF_SPECIES = ["tsol_wbps", "tsag", "tasi", "tmul", "htae", "egra", "emul", "hmic", "mcor"]
OF_DIR = ROOT / "data/orthology/orthofinder/run/Results_ultrasens"

# family_loci.subfamily (>= 100 bits to a labelled prototype seed) -> named type
TYPE_OF_SUBFAM = {"OAF18": "18K", "OAF16": "16K", "OAF45W": "45W", "OAF31": "Tso31", "OAF95": "EG95",
                  "OAFhtB": "oncB", "divergent": "OAF_divergent"}
TYPE_ORDER = ["18K", "16K", "45W", "Tso31", "EG95", "oncB", "OAF_divergent", "oncA_like", "noFnIII"]
# final (round-1, frozen) locus classes of results/antigen_family/locus_membership_r1.tsv -> short class
FINAL_CLASS = {"OAF_member": "OAF", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like",
               "family_associated_noFnIII": "noFnIII", "generic_FnIII": "generic_FnIII",
               "FnIII_ambiguous": "FnIII_ambiguous", "none": "none"}


def sh(c, check=True):
    return subprocess.run(c, shell=True, check=check, executable="/bin/bash")


def fasta(p):
    d, n = {}, None
    op = gzip.open if str(p).endswith(".gz") else open
    with op(p, "rt") as fh:
        for l in fh:
            l = l.rstrip()
            if l.startswith(">"):
                n = l[1:].split()[0]; d[n] = []
            elif n is not None:
                d[n].append(l)
    return {k: "".join(v) for k, v in d.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")


def fai(tag):
    g = ASM[tag][1]
    return {l.split()[0]: int(l.split()[1]) for l in open(str(g) + ".fai")}


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def faidx(tag, region_list, out):
    """samtools faidx is not in env adhesome; use seqkit subseq via a BED-like region file."""
    g = ASM[tag][1]
    tmp = Path(str(out) + ".regions")
    with open(tmp, "w") as f:
        for c, s, e in region_list:
            f.write(f"{c}\t{max(0, s - 1)}\t{e}\n")
    sh(f"seqkit subseq --quiet --bed {tmp} {g} > {out}")
    tmp.unlink()


def genes(tag, cache=True):
    """Annotated genes (protein-coding) of an assembly: gene_id, contig, start, end, strand."""
    SYN.mkdir(parents=True, exist_ok=True)
    cp = SYN / "annotation_genes" / f"{tag}.genes.tsv"
    if cache and cp.exists():
        return pd.read_csv(cp, sep="\t", dtype={"contig": str})
    _, _, gff, kind = ASM[tag]
    rows = []
    if gff is None:
        return pd.DataFrame(columns=["gene_id", "contig", "start", "end", "strand"])
    with gzip.open(gff, "rt") as fh:
        for l in fh:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if len(x) < 9 or x[2] != "gene":
                continue
            a = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
            if kind == "ncbi":
                if a.get("gene_biotype", "protein_coding") != "protein_coding":
                    continue
                gid = a.get("locus_tag", a.get("Name"))
            else:
                if a.get("biotype", "protein_coding") != "protein_coding":
                    continue
                gid = a["ID"].replace("gene:", "")
            rows.append((gid, x[0], int(x[3]), int(x[4]), x[6]))
    df = pd.DataFrame(rows, columns=["gene_id", "contig", "start", "end", "strand"]).sort_values(["contig", "start"])
    cp.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(cp, sep="\t", index=False)
    return df


def named_type_of_call(c):
    """A1's named_type_call (18K, 16K, 45W_d1/d2, Tso31_d1/d2, EG95, oncB, divergent_unnamed, NA) -> named type."""
    c = str(c)
    if c in ("NA", "nan", "", "divergent_unnamed"):
        return "OAF_divergent"
    return c.split("_d")[0]


def loci_table(final=True):
    """All genome loci of all_loci.tsv with class and named type.
    final=True (default, round 1): class = frozen family_class of locus_membership_r1.tsv mapped by FINAL_CLASS
      (OAF, OAF_oncA_mixed, oncA_like, noFnIII, generic_FnIII, FnIII_ambiguous, none); named_type = A1's
      `named_type_call` (phmmer >= 82 bits to a cDNA prototype unit with a 10-bit margin; d1/d2 merged; divergent_unnamed
      -> OAF_divergent) for OAF / mixed loci, else oncA_like / noFnIII / the class.  The round-0 06_call_loci class is
      kept as class_r0 and the round-0 >= 100-bit prototype label as subfamily_fl.
    final=False: round-0 classes (core / core_fragment / oncA_like / ...) and named_type from family_loci.subfamily."""
    a = pd.read_csv(AF / "loci/all_loci.tsv", sep="\t", dtype={"contig": str})
    f = pd.read_csv(RES / "family_loci.tsv", sep="\t", usecols=["locus", "subfamily", "completeness", "model_tier",
                                                                 "existing_model", "protein_length"])
    a = a.merge(f.rename(columns={"subfamily": "subfamily_fl"}), on="locus", how="left")

    def nt(r):
        if r["class"] == "oncA_like":
            return "oncA_like"
        if r["class"] in ("core", "core_fragment"):
            return TYPE_OF_SUBFAM.get(r.subfamily_fl, "OAF_divergent")
        return r["class"]
    a["named_type_r0"] = a.apply(nt, axis=1)
    a["class_r0"] = a["class"]
    if not final:
        a["named_type"] = a.named_type_r0
        return a
    m = pd.read_csv(RES / "locus_membership_r1.tsv", sep="\t", keep_default_na=False,
                    usecols=["locus", "family_class", "architecture", "canonical_small_antigen", "unit_order",
                             "integrity_flags", "nearest_named_type", "nearest_named_type_bits", "named_type_call"])
    a = a.merge(m, on="locus", how="left")
    a["class"] = a.family_class.map(FINAL_CLASS).fillna("none")
    a["named_type"] = [named_type_of_call(n) if c in ("OAF", "OAF_oncA_mixed") else c
                       for n, c in zip(a.named_type_call.fillna("NA"), a["class"])]
    return a


def overlap_map(genes_df, loci_df, min_ov=1):
    """gene_id -> list of locus ids overlapping it (same contig, any strand)."""
    out = {}
    for c, gg in genes_df.groupby("contig"):
        ll = loci_df[loci_df.contig == c]
        if ll.empty:
            continue
        for g in gg.itertuples():
            hit = ll[(ll.start <= g.end - min_ov + 1) & (ll.end >= g.start + min_ov - 1)]
            if len(hit):
                out[g.gene_id] = list(hit.locus)
    return out


def cluster_positions(df, gap):
    """Single-linkage clustering of intervals on the same contig with gap <= `gap` bp.
    df needs contig,start,end; returns a list of index lists (sorted by contig/start)."""
    groups = []
    for c, d in df.sort_values(["contig", "start"]).groupby("contig", sort=False):
        cur, cur_end = [], None
        for i, r in d.iterrows():
            if cur and r.start - cur_end > gap:
                groups.append(cur); cur = []; cur_end = None
            cur.append(i); cur_end = r.end if cur_end is None else max(cur_end, r.end)
        if cur:
            groups.append(cur)
    return groups


def prot_identity(a, b):
    """Global protein identity (identical aligned positions / length of the shorter sequence),
    Biopython PairwiseAligner, BLOSUM62, gap open -10, extend -0.5."""
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "global"
    aln = al.align(a.replace("*", ""), b.replace("*", ""))[0]
    ident = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        ident += sum(1 for x, y in zip(a[s1:e1], b[s2:e2]) if x == y)
    return ident / max(1, min(len(a), len(b)))
