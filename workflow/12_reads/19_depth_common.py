"""Shared helpers for the depth-based copy-number scripts (workflow/12_reads/1x_*; agent B).

Coordinates: everything internal is 0-based half-open on the WBPS19 PRJNA170813 contigs
(`pathogen_TSM_contig_NNNNN`, unchanged), plus the mitochondrial contig added by agent A.
Genome-wide per-base arrays (mappability, repeat mask, depth) are stored in one concatenated
coordinate system ("gpos"): contigs in .fai order, each followed by a single 'N' separator,
offsets in data/reads/targets/genome_offsets.tsv.
"""
from __future__ import annotations

import gzip
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
ENVBIN = Path(_env.ENVBIN)  # ADHESOME_READS_BIN, or READS_ENVBIN (older name), else conda
REF = REPO / "data/reads/ref/tsol_wbps_mt.fa"
TGT = REPO / "data/reads/targets"
DEPTH = REPO / "data/reads/depth"
RES = REPO / "results/read_based"
BAMDIR = REPO / "data/reads/bam"

FAMILY_LOCI = REPO / "results/antigen_family/family_loci.tsv"
CURATED_GFF = REPO / "results/antigen_family/tsol_curated.gff3"
# family membership: ONLY through the frozen-membership loader (workflow/lib/family_membership.py, S3-04)
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(REPO / "workflow" / "lib"))
import family_membership as fm  # noqa: E402


def onca_frame() -> pd.DataFrame:
    """oncA-like unit-bearing genes (oncA_like_only + OAF_oncA_mixed), legacy proteome_oncA_like.tsv layout"""
    return fm.onca_like_frame()


def round1_loci(tag: str = "tsol_wbps") -> pd.DataFrame:
    """round-1 locus list of the freeze (in_OAF / in_oncA_like / r1_status; 88 OAF loci for tsol_wbps)"""
    return fm.loci(tag)
WBPS_GFF = REPO / "data/annotation/raw/wbps/taenia_solium.PRJNA170813/taenia_solium.PRJNA170813.WBPS19.annotations.gff3.gz"
BUSCO10 = REPO / "data/assembly_qc/tsol_wbps.metazoa_odb10/metazoa_odb10/full_table.tsv"
BUSCO12 = REPO / "data/assembly_qc/tsol_wbps.metazoa_odb12/metazoa_odb12/full_table.tsv"
RRNA_REF = REPO / "data/rnaseq/ref/host/Taenia_rRNA.fa"
HUMAN_RDNA = REPO / "data/rnaseq/ref/host/Hsapiens_45S_rDNA_U13369.fa"

NAMED = {
    "tsol_wbps:L050": "TSOL18",
    "tsol_wbps:L079": "TSOL16",
    "tsol_wbps:L012": "Tso31",
    "tsol_wbps:L013": "Tso31-like",
    "tsol_wbps:L111": "Tso31-like",
    "tsol_wbps:L011": "TSO45-type",
    "tsol_wbps:L014": "TSO45-type",
    "tsol_wbps:L047": "TSO45-type",
    "tsol_wbps:L119": "TSO45-type",
    "tsol_wbps:O185": "TSO45-type",
}

# Library metadata (agent B2). genotype_group follows the variant agents (sample_identity_notes.md):
# SRR646564 / SRR650708 = one genotype (0 opposite homozygotes in 81 Mb; identical mitogenomes);
# the reference consensus follows the SRR522869 genotype; SRR524725 is a second homozygous TsM
# genotype; SRR522868 is a pool of >= 2 TsM genotypes; SRR644531 is a second Peruvian genotype.
LIBRARIES = {
    "SRR524725": dict(platform="Illumina GA IIx", library_type="PE 2x74, insert ~506 bp",
                      genotype_group="TsM genotype A (Illumina)", country="Mexico", usable_for_depth=True),
    "SRR522869": dict(platform="454 GS FLX Titanium", library_type="SE ~442 bp (after trimming)",
                      genotype_group="TsM reference genotype (454 Titanium)", country="Mexico", usable_for_depth=True),
    "SRR522868": dict(platform="454 GS20", library_type="SE ~104 bp",
                      genotype_group="TsM pool (454 GS20)", country="Mexico", usable_for_depth=True),
    "SRR646564": dict(platform="Illumina HiSeq 2000", library_type="PE 2x104, insert ~307 bp",
                      genotype_group="Peru genotype 1 (HiSeq; same genotype, two libraries)", country="Peru",
                      usable_for_depth=True),
    "SRR650708": dict(platform="Illumina HiSeq 2000", library_type="mate-pair ~3.5 kb (mixed FR/RF)",
                      genotype_group="Peru genotype 1 (HiSeq; same genotype, two libraries)", country="Peru",
                      usable_for_depth=True),
    "SRR644531": dict(platform="454 GS FLX (Titanium chemistry)", library_type="SE ~434 bp (after trimming)",
                      genotype_group="Peru genotype 2 (454)", country="Peru", usable_for_depth="ratios reported; too uneven for locus copy number"),
    "SRR14668031": dict(platform="Illumina MiSeq", library_type="PE 2x251",
                        genotype_group="Zambia (unusable for depth)", country="Zambia", usable_for_depth=False),
}
USABLE = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708", "SRR644531"]
# SRR644531: single-copy BUSCO null robust SD 1.0 (2.5-97.5 % 0.04-3.99; 30 % of single-copy genes < 0.5x),
# genome-window mode 0.12x of the BUSCO baseline: coverage far too uneven (GC-dependent, patchy) for
# locus copy number. Its ratios are reported, but across-library statistics, flags and calls use the
# five interpretable libraries (agent B2).
INTERPRETABLE = ["SRR524725", "SRR522869", "SRR522868", "SRR646564", "SRR650708"]
ILLUMINA = ["SRR524725", "SRR646564", "SRR650708"]
# short labels for figures/tables
SHORT = {"SRR524725": "Mex GA IIx (SRR524725)", "SRR522869": "Mex 454 Ti (SRR522869)",
         "SRR522868": "Mex 454 GS20 pool (SRR522868)", "SRR646564": "Peru1 HiSeq PE (SRR646564)",
         "SRR650708": "Peru1 HiSeq MP (SRR650708)", "SRR644531": "Peru2 454 Ti (SRR644531)"}

ENC = np.full(256, 0, dtype=np.uint8)  # N/other -> 0
for _c, _v in zip(b"ACGTacgt", [1, 2, 3, 4, 1, 2, 3, 4]):
    ENC[_c] = _v


def read_fai(ref: Path = REF) -> pd.DataFrame:
    fai = pd.read_csv(str(ref) + ".fai", sep="\t", header=None, usecols=[0, 1], names=["contig", "length"])
    fai["offset"] = np.concatenate([[0], np.cumsum(fai["length"].values + 1)[:-1]])
    return fai


def load_concat(ref: Path = REF):
    """Return (codes uint8 concat array with 0 separators, fai dataframe with offsets)."""
    fai = read_fai(ref)
    total = int(fai["length"].sum() + len(fai))
    codes = np.zeros(total, dtype=np.uint8)
    off = dict(zip(fai.contig, fai.offset))
    name, chunks = None, []

    def flush():
        if name is None:
            return
        s = np.frombuffer(b"".join(chunks), dtype=np.uint8)
        o = off[name]
        codes[o:o + len(s)] = ENC[s]

    opener = gzip.open if str(ref).endswith(".gz") else open
    with opener(ref, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                flush()
                name = line[1:].split()[0].decode()
                chunks = []
            else:
                chunks.append(line.strip())
        flush()
    return codes, fai


def contig_seq(codes, fai_row) -> str:
    o, L = int(fai_row.offset), int(fai_row.length)
    return codes[o:o + L].tobytes().translate(bytes.maketrans(b"\x00\x01\x02\x03\x04", b"NACGT")).decode()


def blocks_to_str(blocks) -> str:
    return ";".join(f"{a}-{b}" for a, b in blocks)


def str_to_blocks(s: str):
    if not isinstance(s, str) or not s:
        return []
    return [tuple(int(x) for x in p.split("-")) for p in s.split(";")]


def merge_blocks(blocks):
    out = []
    for a, b in sorted(blocks):
        if b <= a:
            continue
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def subtract_blocks(blocks, remove):
    """blocks minus remove (both lists of (a,b))."""
    res = []
    remove = merge_blocks(remove)
    for a, b in merge_blocks(blocks):
        cur = a
        for ra, rb in remove:
            if rb <= cur or ra >= b:
                continue
            if ra > cur:
                res.append((cur, ra))
            cur = max(cur, rb)
        if cur < b:
            res.append((cur, b))
    return res


def explode_blocks(targets: pd.DataFrame, fai: pd.DataFrame) -> pd.DataFrame:
    """One row per block with global coordinates: columns tidx, gs, ge."""
    off = dict(zip(fai.contig, fai.offset))
    tid, gs, ge = [], [], []
    for i, (c, bl) in enumerate(zip(targets["contig"].values, targets["blocks"].values)):
        o = off[c]
        for a, b in str_to_blocks(bl):
            tid.append(i)
            gs.append(o + a)
            ge.append(o + b)
    return pd.DataFrame({"tidx": np.array(tid, dtype=np.int64), "gs": np.array(gs, dtype=np.int64),
                         "ge": np.array(ge, dtype=np.int64)})


def block_sums(cs: np.ndarray, blk: pd.DataFrame, n: int) -> np.ndarray:
    """Sum of a per-base quantity over each target's blocks, from its prefix-sum array cs (len N+1)."""
    v = cs[blk["ge"].values] - cs[blk["gs"].values]
    return np.bincount(blk.tidx.values, weights=v.astype(np.float64), minlength=n)


def prefix(a: np.ndarray) -> np.ndarray:
    cs = np.zeros(len(a) + 1, dtype=np.int64)
    np.cumsum(a, out=cs[1:])
    return cs
