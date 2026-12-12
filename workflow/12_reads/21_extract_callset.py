"""21_extract_callset.py (agent C1) -- turn the all-sites BCFs of 20_call_genomewide.sh into numpy/TSV tables.

usage: python -I workflow/12_reads/21_extract_callset.py chunk_00 [chunk_01 ...]
       python -I workflow/12_reads/21_extract_callset.py --init      # create the empty depth memmap first

Per chunk (data/reads/variants/genomewide/cs1/<chunk>.*):
  * per-sample FORMAT/DP (high-quality bases: MAPQ>=20, BQ>=20 after BAQ, dup/secondary/QC-fail excluded) at every
    reference position of every non-indel record -> written into the memmap
    data/reads/variants/genomewide/tables/dp_cs1.npy  (uint16, shape (3, G), concatenated coordinates of
    data/reads/targets/genome_offsets.tsv; positions without a record = 0 reads). Chunks are disjoint contig sets.
  * every record with an ALT allele (SNVs, MNP-like, indels; QUAL not yet filtered) ->
    tables/<chunk>.variants.tsv.gz
  * the raw mpileup records with >= 2 non-reference reads (rawalt) that are not indel records ->
    tables/<chunk>.rawalt.tsv.gz  (per-sample DP, AD, ADF, ADR; site bias z-scores)
Each step uses one bcftools query process + this python process (<= 2 CPU per chunk); nice 10 is applied by the
caller.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
_es = importlib.util.spec_from_file_location("_env", Path(__file__).with_name("_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
E = Path(_env.ENVBIN)
GW = REPO / "data/reads/variants/genomewide"
CS1 = GW / "cs1"
TAB = GW / "tables"
SAMPLES = ["SRR524725", "SRR646564", "SRR650708"]
DPFILE = TAB / "dp_cs1.npy"


def offsets():
    fai = pd.read_csv(str(REPO / "data/reads/ref/tsol_wbps_mt.fa.fai"), sep="\t", header=None, usecols=[0, 1],
                      names=["contig", "length"])
    fai["offset"] = np.concatenate([[0], np.cumsum(fai["length"].values + 1)[:-1]])
    G = int(fai["length"].sum() + len(fai))
    return dict(zip(fai.contig, fai.offset)), G


def init():
    TAB.mkdir(parents=True, exist_ok=True)
    _, G = offsets()
    np.lib.format.open_memmap(DPFILE, mode="w+", dtype=np.uint16, shape=(len(SAMPLES), G))
    print("created", DPFILE, G)


def query(args, names, out=None, chunksize=5_000_000):
    p = subprocess.Popen([str(E / "bcftools"), "query"] + args, stdout=subprocess.PIPE)
    reader = pd.read_csv(p.stdout, sep="\t", header=None, names=names, chunksize=chunksize, dtype=str,
                         na_filter=False)
    for df in reader:
        yield df
    p.wait()
    if p.returncode != 0:
        raise RuntimeError(f"bcftools query failed: {args}")


def do_chunk(ch: str):
    off, G = offsets()
    bcf = CS1 / f"{ch}.allsites.bcf"
    raw = CS1 / f"{ch}.rawalt.bcf"
    assert (CS1 / f"{ch}.done").exists(), ch
    dp = np.load(DPFILE, mmap_mode="r+")
    n = 0
    # 1. depth at every non-indel record
    for df in query(["-e", 'TYPE="indel"', "-f", "%CHROM\t%POS[\t%DP]\n", str(bcf)],
                    ["chrom", "pos"] + SAMPLES):
        g = df.chrom.map(off).values.astype(np.int64) + df.pos.astype(np.int64).values - 1
        for i, s in enumerate(SAMPLES):
            v = pd.to_numeric(df[s].replace(".", "0")).values
            dp[i, g] = np.minimum(v, 65535).astype(np.uint16)
        n += len(df)
    dp.flush()
    # 2. variant records (ALT present)
    fmt = ("%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%TYPE\t%INFO/RPBZ\t%INFO/MQBZ\t%INFO/SCBZ\t%INFO/BQBZ\t%INFO/MQ0F"
           "\t%INFO/IDV\t%INFO/IMF[\t%GT|%DP|%AD|%ADF|%ADR|%SP|%GQ]\n")
    cols = ["chrom", "pos", "ref", "alt", "qual", "type", "RPBZ", "MQBZ", "SCBZ", "BQBZ", "MQ0F", "IDV", "IMF"] + SAMPLES
    parts = [df for df in query(["-i", 'ALT!="."', "-f", fmt, str(bcf)], cols)]
    V = pd.concat(parts) if parts else pd.DataFrame(columns=cols)
    V.to_csv(TAB / f"{ch}.variants.tsv.gz", sep="\t", index=False)
    # 3. raw allele counts (non-indel raw mpileup records with >= 2 non-ref reads summed over samples)
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%INFO/RPBZ\t%INFO/MQBZ\t%INFO/SCBZ\t%INFO/BQBZ[\t%DP|%AD|%ADF|%ADR]\n"
    cols = ["chrom", "pos", "ref", "alt", "RPBZ", "MQBZ", "SCBZ", "BQBZ"] + SAMPLES
    parts = [df for df in query(["-e", "INFO/INDEL=1", "-f", fmt, str(raw)], cols)]
    R = pd.concat(parts) if parts else pd.DataFrame(columns=cols)
    R.to_csv(TAB / f"{ch}.rawalt.tsv.gz", sep="\t", index=False)
    (TAB / f"{ch}.extract.done").write_text(f"records_nonindel={n}\tvariants={len(V)}\trawalt={len(R)}\n")
    print(ch, n, len(V), len(R), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "--init":
        init()
    else:
        for ch in sys.argv[1:]:
            if (TAB / f"{ch}.extract.done").exists():
                print(ch, "done")
                continue
            do_chunk(ch)
