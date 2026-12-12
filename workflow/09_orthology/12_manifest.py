#!/usr/bin/env python3
"""Manifest of the orthology layer: results files (bytes, md5, rows) and tool versions."""
import hashlib
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    rows = []
    for p in sorted((REPO / "results/orthology").rglob("*")):
        if p.is_file():
            n = sum(1 for _ in open(p, errors="replace")) - 1 if p.suffix in (".tsv", ".nwk", ".md") else ""
            rows.append((str(p.relative_to(REPO)), str(p.stat().st_size), md5(p), str(n)))
    with open(REPO / "manifests/orthology_outputs.tsv", "w") as fh:
        fh.write("path\tbytes\tmd5\tn_rows_minus_header\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    def v(cmd):
        try:
            out = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=60)
            return (out.stdout + out.stderr).strip().splitlines()[0] if (out.stdout + out.stderr).strip() else ""
        except Exception as e:  # noqa
            return f"n/a ({e})"
    tools = {
        "orthofinder": "orthofinder -v 2>&1 | sed 's/\\x1b\\[[0-9;]*m//g' | grep -o 'v[0-9.]*'",
        "diamond": "diamond version",
        "famsa": "famsa -h 2>&1 | grep -m1 version",
        "fasttree": "FastTree -expert < /dev/null 2>&1 | head -1",
        "mcl": "mcl --version | head -1",
        "hmmer": "hmmsearch -h | sed -n 2p",
        "mafft": "mafft --version",
        "cafe5": "ls ${ADHESOME_CONDA_BASE:-$(conda info --base)}/envs/adhesome-ortho/conda-meta | grep -m1 '^cafe-'",
        "python": "python --version",
        "python_libs": "python -c \"import ete4,pandas,numpy,scipy,matplotlib;print('ete4',ete4.__version__,'pandas',pandas.__version__,'numpy',numpy.__version__,'scipy',scipy.__version__,'matplotlib',matplotlib.__version__)\"",
    }
    with open(REPO / "manifests/orthology_versions.tsv", "w") as fh:
        fh.write("tool\tversion\n")
        for k, c in tools.items():
            fh.write(f"{k}\t{v(c)}\n")


if __name__ == "__main__":
    main()
