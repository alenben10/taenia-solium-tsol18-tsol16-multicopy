"""Shared helpers for the round-2 cross-species 18K-unit scripts 61-68 of workflow/12_reads (sub-team B2).

Loaded with importlib (the file name starts with a digit):
    spec = importlib.util.spec_from_file_location("xsp", Path(__file__).with_name("69_xsp_common.py"))

Defines repository paths, the tool directory (ENVBIN, from _env.py), FASTA I/O, PAF parsing with CIGAR-based
coordinate projection, and the fixed coordinates used by all scripts.

Identity definition used everywhere (stated in every output): identity = matching columns / alignment columns,
where alignment columns = matches + mismatches + inserted + deleted bases (= PAF column 10 / column 11 of a
minimap2 alignment computed with -c; = BLAST pident). N in either sequence counts as a mismatch column.
"""
from __future__ import annotations

import gzip
import importlib.util
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
_spec = importlib.util.spec_from_file_location("_env", HERE / "_env.py")
_env = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_env)
ENVBIN = _env.ENVBIN

XDIR = REPO / "data" / "reads_xspecies"
RES = REPO / "results" / "read_based"
TSOL_REF = REPO / "data" / "reads" / "ref" / "tsol_wbps_mt.fa"
TSOL_CONTIG = "pathogen_TSM_contig_01408"
TSOL_CONTIG_LEN = 18098
TSOL_UNIT = (1, 5363)            # 1-based inclusive, contig_01408
TSOL_FLANK = (5364, 18098)
TSOL_CDS = [(1843, 1894), (2088, 2393), (2952, 2986)]
TMUL = REPO / "data" / "antigen_family" / "genomes" / "tmul.fa"
TMUL_REGION = ("LG5", 18170001, 18270000)          # the referee's region
TMUL_WIDE = ("LG5", 18090001, 18280000)            # wider window used here (contains every unit/flank hit near the array)
TMUL_GAPS = [(18229560, 18229659), (18260104, 18260203)]
# reference unit of T. multiceps: arm-1 unit 2; its start is the base homologous to T. solium unit position 1
TMUL_REF_UNIT = ("LG5", 18184033, 18189398)


def run(cmd, **kw):
    """Run a command list (strings); tools are taken from ENVBIN when given by bare name. Returns stdout (str)."""
    cmd = [str(c) for c in cmd]
    if "/" not in cmd[0] and (Path(ENVBIN) / cmd[0]).exists():
        cmd[0] = str(Path(ENVBIN) / cmd[0])
    cmd = ["nice", "-n", "10"] + cmd
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{r.stderr[-3000:]}")
    return r.stdout


def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(path, recs, width=60):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def faidx(fa, region):
    """Sequence of region 'ctg:start-end' (1-based inclusive) or 'ctg', upper case."""
    out = run(["samtools", "faidx", fa, region])
    return "".join(out.split("\n")[1:]).upper()


PAF_COLS = ["qname", "qlen", "qstart", "qend", "strand", "tname", "tlen", "tstart", "tend", "nmatch", "alen", "mapq"]


def parse_paf(text_or_path):
    """List of dicts; numeric columns as int; tags kept (tp, cg, cs, NM, de, AS...)."""
    if isinstance(text_or_path, str) and not text_or_path.strip():
        return []
    if isinstance(text_or_path, Path) or (isinstance(text_or_path, str) and "\t" not in text_or_path
                                          and Path(text_or_path).exists()):
        op = gzip.open if str(text_or_path).endswith(".gz") else open
        with op(text_or_path, "rt") as fh:
            lines = fh.read().splitlines()
    else:
        lines = text_or_path.splitlines()
    recs = []
    for ln in lines:
        if not ln.strip():
            continue
        f = ln.split("\t")
        d = dict(zip(PAF_COLS, f[:12]))
        for k in ("qlen", "qstart", "qend", "tlen", "tstart", "tend", "nmatch", "alen", "mapq"):
            d[k] = int(d[k])
        for t in f[12:]:
            k, typ, v = t.split(":", 2)
            d[k] = int(v) if typ == "i" else (float(v) if typ == "f" else v)
        d["identity"] = d["nmatch"] / d["alen"] if d["alen"] else 0.0
        recs.append(d)
    return recs


_CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def cigar_ops(cg):
    return [(int(n), op) for n, op in _CIG.findall(cg)]


def project(rec, qpos):
    """Project a 1-based query position onto the target (1-based) through the CIGAR of a PAF record (cg tag).
    Returns (tpos, exact) where exact=False if qpos falls in an insertion (nearest following target base
    is returned) or None if qpos is outside the aligned query interval."""
    if not (rec["qstart"] < qpos <= rec["qend"]):
        return None
    ops = cigar_ops(rec["cg"])
    t = rec["tstart"]            # 0-based target cursor
    if rec["strand"] == "+":
        q = rec["qstart"]        # 0-based query cursor, increasing
        for n, op in ops:
            if op in "M=X":
                if q < qpos <= q + n:
                    return (t + (qpos - q), True)
                q += n; t += n
            elif op == "I":
                if q < qpos <= q + n:
                    return (t + 1, False)
                q += n
            elif op in "DN":
                t += n
    else:
        q = rec["qend"]          # walking target forward = query backward; q is exclusive upper bound (0-based)
        for n, op in ops:
            if op in "M=X":
                # query bases q-1 ... q-n (0-based) align to target t ... t+n-1
                if q - n < qpos <= q:
                    return (t + (q - qpos) + 1, True)
                q -= n; t += n
            elif op == "I":
                if q - n < qpos <= q:
                    return (t + 1, False)
                q -= n
            elif op in "DN":
                t += n
    return None


def aligned_pairs(rec, qseq, tseq):
    """Yield (qpos1, tpos1, qbase, tbase) for every alignment column of a PAF record with cg tag.
    qseq: full query sequence (forward); tseq: full target sequence. qpos1/tpos1 are 1-based; None for gaps.
    For '-' strand records the query base is complemented (target orientation)."""
    ops = cigar_ops(rec["cg"])
    t = rec["tstart"]
    if rec["strand"] == "+":
        q = rec["qstart"]
        for n, op in ops:
            if op in "M=X":
                for i in range(n):
                    yield (q + i + 1, t + i + 1, qseq[q + i], tseq[t + i])
                q += n; t += n
            elif op == "I":
                for i in range(n):
                    yield (q + i + 1, None, qseq[q + i], "-")
                q += n
            elif op in "DN":
                for i in range(n):
                    yield (None, t + i + 1, "-", tseq[t + i])
                t += n
    else:
        q = rec["qend"]
        for n, op in ops:
            if op in "M=X":
                for i in range(n):
                    qp = q - i            # 1-based query position
                    yield (qp, t + i + 1, revcomp(qseq[qp - 1]), tseq[t + i])
                q -= n; t += n
            elif op == "I":
                for i in range(n):
                    qp = q - i
                    yield (qp, None, revcomp(qseq[qp - 1]), "-")
                q -= n
            elif op in "DN":
                for i in range(n):
                    yield (None, t + i + 1, "-", tseq[t + i])
                t += n


def write_tsv(path, rows, cols, header_comment=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        if header_comment:
            for ln in header_comment.strip().splitlines():
                fh.write(f"# {ln}\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("NA" if r.get(c) is None else (f"{r[c]:.5f}" if isinstance(r.get(c), float) else str(r[c]))
                               for c in cols) + "\n")
