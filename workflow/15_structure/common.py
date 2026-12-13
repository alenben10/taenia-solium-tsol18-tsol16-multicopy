"""Shared helpers for module 15 (structure comparison). Imported by the numbered scripts."""
from __future__ import annotations

import os
from pathlib import Path

R = Path(__file__).resolve().parents[2]
W = R / "workflow/15_structure"
RES = R / "results/structure"
DAT = R / "data/structure"
MODELS = DAT / "models"
SEED = 20261212

TAENIID = ["tsol_wbps", "tsol_gb", "tsag", "tasi", "tmul", "htae", "emul", "egra"]
NONTAENIID_CESTODE = ["hmic", "mcor"]
OTHER_FLATWORM = ["sman", "smed", "mlig"]
HOST = ["hsap", "sscr"]
GEN_STRATUM = {**{t: "taeniid" for t in TAENIID}, **{t: "nontaeniid_cestode" for t in NONTAENIID_CESTODE},
               **{t: "other_flatworm" for t in OTHER_FLATWORM}, **{t: "host" for t in HOST}}
PRIMARY_GENES = ["MCU_013283", "MCU_000941", "MCU_014664", "MCU_005639", "MCU_013220", "MCU_005641"]

# Executables of the adhesome-structure env: the active env if it has foldseek, else <conda base>/envs/<env name>
# from config/paths.yml via workflow/lib/adhesome_paths.py (no hard-coded prefix; S3-23)
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(R / "workflow" / "lib"))
import adhesome_paths as _ap  # noqa: E402
_ENV = Path(os.environ.get("CONDA_PREFIX", ""))
if not (_ENV / "bin/foldseek").exists():
    _ENV = Path(_ap.env_prefix("adhesome-structure", required=False) or "")
TMALIGN = str(_ENV / "bin/TMalign")
FOLDSEEK = str(_ENV / "bin/foldseek")
MMSEQS = str(_ENV / "bin/mmseqs")


def read_fasta(path, keep=None):
    """Return {id: seq}; id = header up to first whitespace. keep: optional set of ids to retain."""
    out, sid, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if sid is not None and (keep is None or sid in keep):
                    out[sid] = "".join(buf)
                sid, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if sid is not None and (keep is None or sid in keep):
        out[sid] = "".join(buf)
    return out


def write_fasta(path, items):
    with open(path, "w") as fo:
        for k, s in items:
            fo.write(f">{k}\n")
            for i in range(0, len(s), 80):
                fo.write(s[i:i + 80] + "\n")


_ALIGNER = None


def _aligner():
    global _ALIGNER
    if _ALIGNER is None:
        from Bio.Align import PairwiseAligner, substitution_matrices
        a = PairwiseAligner()
        a.mode = "global"
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_gap_score = -10.0
        a.extend_gap_score = -0.5
        # free end gaps (EMBOSS needle -endopen 0 style): overhangs are not penalised
        a.target_end_gap_score = 0.0
        a.query_end_gap_score = 0.0
        _ALIGNER = a
    return _ALIGNER


def seq_identity(a: str, b: str) -> float:
    """Identical aligned positions / length of the shorter sequence (global, BLOSUM62, 10/0.5, free end gaps)."""
    if not a or not b:
        return 0.0
    aln = _aligner().align(a, b)[0]
    ident = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        ident += sum(1 for x, y in zip(a[s1:e1], b[s2:e2]) if x == y)
    return ident / min(len(a), len(b))


def safe_id(s: str) -> str:
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in s)
