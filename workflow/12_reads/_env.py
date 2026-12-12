"""Location of the conda env `adhesome-reads` for the Python scripts of workflow/12_reads.

Loaded with importlib (spec_from_file_location) by 19_depth_common.py, 39_family_common.py and the stand-alone
scripts 05, 06, 21, 23, 24_identity and 25_mito_analysis, so it also works under `python -I`.
The shell scripts use the equivalent `_env.sh`.

ENVBIN (str) = the env's bin directory, resolved in this order:
  1. $ADHESOME_READS_BIN      explicit override (also exported by _env.sh to child processes);
  2. $READS_ENVBIN            older name of the override (honoured by 19_depth_common.py before 2026-12-12);
  3. `conda info --base`/envs/adhesome-reads/bin   (conda on PATH, else $CONDA_EXE);
  4. the directory of the running interpreter (the env's python, as in the README commands).
Nothing else is configured here.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

ENV_NAME = "adhesome-reads"


def _resolve() -> str:
    for var in ("ADHESOME_READS_BIN", "READS_ENVBIN"):
        v = os.environ.get(var, "")
        if v:
            return v.rstrip("/")
    conda = shutil.which("conda") or os.environ.get("CONDA_EXE", "")
    if conda:
        try:
            base = subprocess.run([conda, "info", "--base"], capture_output=True, text=True,
                                  timeout=120).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            base = ""
        if base and (Path(base) / "envs" / ENV_NAME / "bin").is_dir():
            return str(Path(base) / "envs" / ENV_NAME / "bin")
    return str(Path(sys.executable).parent)


ENVBIN = _resolve()
