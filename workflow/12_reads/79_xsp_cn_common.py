"""79: shared helpers for the round-2 cross-species copy-number scripts 70-75 of workflow/12_reads (sub-team
B2-copy-number).  Not a stand-alone script; loaded with importlib (the file name starts with a digit):

    spec = importlib.util.spec_from_file_location("cn", Path(__file__).with_name("79_xsp_cn_common.py"))

Defines repository paths (derived from this file's location), the species / run configuration, the tool directory
(ENVBIN from _env.py, override ADHESOME_READS_BIN), canonical 25-mer helpers, GFF3 CDS parsing, and the run
manifest reader.  Coordinates are 1-based inclusive unless a name ends in 0 (0-based, half-open).
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import os
import re
import subprocess
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
_s = importlib.util.spec_from_file_location("_env", HERE / "_env.py")
_env = importlib.util.module_from_spec(_s)
_s.loader.exec_module(_env)
ENVBIN = Path(_env.ENVBIN)

K = 25
SEED = 20261212
XDIR = REPO / "data" / "reads_xspecies"
SRA = XDIR / "sra"
RES = REPO / "results" / "read_based"
GEN = REPO / "data" / "antigen_family" / "genomes"
LOCI = REPO / "results" / "antigen_family" / "locus_membership_r1.tsv"
FAMLOCI = REPO / "results" / "antigen_family" / "family_loci.tsv"
UNIT_HITS = RES / "r2_xsp_18K_unit_hits.tsv"
TMUL_UNITS = RES / "r2_xsp_18K_tmul_units.tsv"
MANIFEST = REPO / "manifests" / "reads_xspecies_runs.tsv"
TSOL_MT = REPO / "data" / "reads" / "ref" / "tsol_wbps_mt.fa"
RDNA_TSOL = RES / "rdna_units.tsv"
DELLOG = XDIR / "logs" / "deleted_files.tsv"

SPECIES = {
    "tmul": dict(name="Taenia multiceps", fa=GEN / "tmul.fa",
                 gff=REPO / "data/annotation/raw/wbps/taenia_multiceps.PRJNA307624/"
                            "taenia_multiceps.PRJNA307624.WBPS19.annotations.gff3.gz",
                 compleasm=REPO / "data/interpro/compleasm/tmul/full_table.tsv",
                 runs=["SRR3103080"], mito="TMC_372_mitochondrion"),
    "tsag": dict(name="Taenia saginata", fa=GEN / "tsag.fa",
                 gff=REPO / "data/annotation/raw/wbps/taenia_saginata.PRJNA71493/"
                            "taenia_saginata.PRJNA71493.WBPS19.annotations.gff3.gz",
                 compleasm=REPO / "data/interpro/compleasm/tsag/full_table.tsv",
                 runs=["SRR2890401", "SRR2890402"], mito=None),
    "tasi": dict(name="Taenia asiatica", fa=GEN / "tasi.fa",
                 gff=REPO / "data/annotation/raw/wbps/taenia_asiatica.PRJNA299871/"
                            "taenia_asiatica.PRJNA299871.WBPS19.annotations.gff3.gz",
                 compleasm=REPO / "data/interpro/compleasm/tasi/full_table.tsv",
                 runs=["SRR2890209", "SRR2890205"], mito=None),
}
NAMED = ["18K", "16K", "45W_d1", "45W_d2", "Tso31_d1", "Tso31_d2"]


def wdir(sp: str) -> Path:
    p = XDIR / sp
    p.mkdir(parents=True, exist_ok=True)
    return p


def kdir(sp: str) -> Path:
    p = wdir(sp) / "kmer"
    p.mkdir(parents=True, exist_ok=True)
    return p


def tool(name: str) -> str:
    p = ENVBIN / name
    return str(p) if p.exists() else name


def run(cmd, **kw) -> str:
    cmd = ["nice", "-n", "10"] + [str(c) for c in cmd]
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr[-3000:]}")
    return r.stdout


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def canon(k: str) -> str:
    r = rc(k)
    return k if k <= r else r


def kmers(seq: str):
    """Yield (offset0, canonical k-mer) for every ACGT-only 25-mer of seq (upper case expected)."""
    s = seq.upper()
    bad = [i for i, c in enumerate(s) if c not in "ACGT"]
    nextbad = len(s)
    bi = 0
    for i in range(len(s) - K + 1):
        while bi < len(bad) and bad[bi] < i:
            bi += 1
        if bi < len(bad) and bad[bi] < i + K:
            continue
        yield i, canon(s[i:i + K])


def gc_frac(s: str) -> float:
    s = s.upper()
    a = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / a if a else float("nan")


def manifest():
    with open(MANIFEST) as fh:
        return {r["run"]: r for r in csv.DictReader(fh, delimiter="\t")}


def gff_cds(gff_path):
    """transcript id -> (contig, strand, [(start1, end1), ...] sorted) from a WBPS GFF3 (CDS features)."""
    out = {}
    with gzip.open(gff_path, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"Parent=transcript:([^;]+)", f[8])
            if not m:
                continue
            tx = m.group(1)
            c, s = out.setdefault(tx, (f[0], f[6], []))[:2]
            out[tx][2].append((int(f[3]), int(f[4])))
    return {k: (c, s, sorted(b)) for k, (c, s, b) in out.items()}


def merge_blocks(blocks):
    out = []
    for a, e in sorted(blocks):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((a, e))
    return out


def blocks_str(blocks):
    return ";".join(f"{a}-{e}" for a, e in blocks)


def parse_blocks(s):
    return [tuple(map(int, b.split("-"))) for b in str(s).split(";") if b]


def log_deletion(path: Path, reason: str, note: str = ""):
    import datetime
    path = Path(path)
    if not path.exists():
        return
    size = path.stat().st_size
    rel = path.relative_to(REPO) if str(path).startswith(str(REPO)) else path
    new = not DELLOG.exists()
    with open(DELLOG, "a") as fh:
        if new:
            fh.write("path\tbytes\tmd5_or_n_reads\tdate\treason\n")
        fh.write(f"{rel}\t{size}\t{note or 'not recorded'}\t"
                 f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}\t{reason}\n")
    path.unlink()
