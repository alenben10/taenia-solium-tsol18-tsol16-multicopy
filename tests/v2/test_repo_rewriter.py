"""workflow/repo_tools/rewrite_abs_paths.py on synthetic snippets and temporary trees (R3-02).

Never touches the repository's module files: --apply is only used with --root pointing to tmp_path.
"""
from __future__ import annotations

import os
import signal
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TOOL = REPO / "workflow" / "repo_tools" / "rewrite_abs_paths.py"
sys.path.insert(0, str(REPO / "workflow" / "repo_tools"))
import rewrite_abs_paths as rw  # noqa: E402

PY_SRC = '''"""Doc.

    source /home/berg/anaconda3/etc/profile.d/conda.sh && conda activate adhesome
"""
import sys
from pathlib import Path

SAMTOOLS = "/home/berg/anaconda3/envs/adhesome-antigen/bin/samtools"  # comment /home/berg/bin/mmseqs
LG = Path("/home/berg/anaconda3/envs/adhesome-antigen/dat/lg.dat")
CMD = f"source /home/berg/anaconda3/etc/profile.d/conda.sh && samtools faidx {sys.argv}"
X = 1
'''

SH_SRC = '''#!/usr/bin/env bash
set -euo pipefail
source /home/berg/anaconda3/etc/profile.d/conda.sh; conda activate adhesome
ENVBIN="${ENVBIN:-/home/berg/anaconda3/envs/adhesome-quant/bin}"; export PATH="$ENVBIN:$PATH"
M="${MMSEQS_BIN:-/home/berg/bin/mmseqs}"
/home/berg/anaconda3/envs/adhesome-quant/bin/aria2c -x 8 url
echo done
'''


def test_python_rewrite_compiles_is_idempotent_and_only_touches_path_lines():
    new, changed, needs_os = rw.rewrite_py(PY_SRC, "workflow/10_x/a.py")
    compile(new, "a.py", "exec")
    assert "/home/berg" not in new and needs_os
    assert "import os  # added by rewrite_abs_paths.py" in new
    assert 'os.environ.get("ADHESOME_TOOL_SAMTOOLS")' in new
    assert "${{ADHESOME_CONDA_BASE:-$(conda info --base)}}" in new  # f-string braces doubled
    assert "X = 1" in new and "import sys" in new
    again, ch2, _ = rw.rewrite_py(new, "workflow/10_x/a.py")
    assert again == new and not ch2
    # unchanged lines stay byte-identical
    old_lines = [ln for ln in PY_SRC.splitlines() if "/home/berg" not in ln]
    for ln in old_lines:
        assert ln in new.splitlines()


def test_python_rewrite_behaviour_is_preserved(monkeypatch):
    new, _, _ = rw.rewrite_py(PY_SRC, "workflow/10_x/a.py")
    ns = {"__file__": "/tmp/a.py"}
    monkeypatch.setenv("ADHESOME_CONDA_BASE", "/home/berg/anaconda3")
    monkeypatch.delenv("ADHESOME_TOOL_SAMTOOLS", raising=False)
    exec(compile(new, "a.py", "exec"), ns)
    assert ns["SAMTOOLS"] == "/home/berg/anaconda3/envs/adhesome-antigen/bin/samtools"
    assert str(ns["LG"]) == "/home/berg/anaconda3/envs/adhesome-antigen/dat/lg.dat"
    monkeypatch.setenv("ADHESOME_TOOL_SAMTOOLS", "/opt/samtools")
    exec(compile(new, "a.py", "exec"), ns)
    assert ns["SAMTOOLS"] == "/opt/samtools"


def test_shell_rewrite_syntax_and_behaviour(tmp_path):
    new, changed = rw.rewrite_text(SH_SRC, "workflow/06_x/a.sh")
    assert "/home/berg" not in new and len(changed) == 4
    f = tmp_path / "a.sh"
    f.write_text(new)
    assert subprocess.run(["bash", "-n", str(f)]).returncode == 0
    # with ADHESOME_CONDA_BASE set, ENVBIN resolves to the same directory as before
    probe = new.split("\n")[3] + '\necho "$ENVBIN"'
    out = subprocess.run(["bash", "-c", probe], capture_output=True, text=True,
                         env=dict(os.environ, ADHESOME_CONDA_BASE="/home/berg/anaconda3"))
    assert out.stdout.strip() == "/home/berg/anaconda3/envs/adhesome-quant/bin"
    assert rw.rewrite_text(new, "workflow/06_x/a.sh")[0] == new


def test_records_are_kept():
    lock = "name: x\nprefix: /home/berg/anaconda3/envs/adhesome-quant\n"
    assert rw.rewrite_text(lock, "workflow/06_expression/environment.lock.yml")[0] == lock
    v = "# Tool versions in conda env 'adhesome' (/home/berg/anaconda3/envs/adhesome)\n"
    assert rw.rewrite_text(v, "workflow/00_env/VERSIONS.txt")[0] == v


def _tree(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    for d in ("workflow/03_search", "workflow/06_expression", "config", "manifests"):
        (root / d).mkdir(parents=True)
    (root / "workflow/03_search/x.sh").write_text(SH_SRC)
    (root / "workflow/06_expression/y.sh").write_text(SH_SRC)
    return root


def _run(*args):
    return subprocess.run([sys.executable, "-B", str(TOOL), *args], capture_output=True, text=True)


def test_dry_run_default_changes_nothing(tmp_path):
    root = _tree(tmp_path)
    p = _run("--root", str(root))
    assert p.returncode == 0 and "+++ b/workflow/06_expression/y.sh" in p.stdout
    assert (root / "workflow/06_expression/y.sh").read_text() == SH_SRC
    assert "workflow/03_search/x.sh" in (root / "manifests/repo_abs_paths_dryrun_files.txt").read_text()


def test_apply_refuses_driver_dirs_and_held_lock(tmp_path):
    root = _tree(tmp_path)
    p = _run("--apply", "--root", str(root), "--quiet")
    assert p.returncode == 4 and "driver-protected" in p.stderr
    assert (root / "workflow/06_expression/y.sh").read_text() == SH_SRC  # nothing applied
    # --only outside the driver dirs is allowed
    p = _run("--apply", "--root", str(root), "--quiet", "--only", "workflow/06_expression/*")
    assert p.returncode == 0 and "/home/berg" not in (root / "workflow/06_expression/y.sh").read_text()
    # --allow-driver-dirs is refused while a (temporary) driver lock is held
    (root / "data/search").mkdir(parents=True)
    lock = root / "data/search/driver.lock"
    lock.touch()
    holder = subprocess.Popen(["flock", "-x", str(lock), "sleep", "60"], start_new_session=True)
    try:
        import time
        for _ in range(50):
            if subprocess.run(["flock", "-n", "-s", str(lock), "true"]).returncode != 0:
                break
            time.sleep(0.1)
        p = _run("--apply", "--root", str(root), "--quiet", "--allow-driver-dirs")
        assert p.returncode == 4 and "lock is held" in p.stderr
        assert (root / "workflow/03_search/x.sh").read_text() == SH_SRC
    finally:
        os.killpg(holder.pid, signal.SIGKILL)  # flock and its `sleep` child (which inherits the lock fd)
        holder.wait()
    p = _run("--apply", "--root", str(root), "--quiet", "--allow-driver-dirs")
    assert p.returncode == 0 and "/home/berg" not in (root / "workflow/03_search/x.sh").read_text()
