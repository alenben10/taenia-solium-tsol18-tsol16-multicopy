"""config/paths.yml + workflow/lib/adhesome_paths.py: resolution order, errors, repo-root detection (R3-02).

Pure-Python tests on temporary trees; nothing in the repository is written.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "workflow" / "lib"))
import adhesome_paths as ap  # noqa: E402


def make_tree(tmp_path: Path, base: str, local: str | None = None) -> Path:
    (tmp_path / "config").mkdir()
    (tmp_path / "workflow" / "05_x" / "sub").mkdir(parents=True)
    (tmp_path / "config" / "paths.yml").write_text(base)
    if local is not None:
        (tmp_path / "config" / "paths.local.yml").write_text(local)
    return tmp_path


BASE = """# comment
results_root: results
scratch_dir: null
quoted: "a b"   # trailing comment
tool_samtools: null
env_adhesome: adhesome
"""


def test_resolution_order_env_over_local_over_config(tmp_path):
    root = make_tree(tmp_path, BASE, local="results_root: /abs/local_results\nscratch_dir: scratch_local\n")
    P = ap.Paths(root, environ={"PATH": ""})
    assert P.lookup("results_root") == ("/abs/local_results", "local")
    assert P.lookup("scratch_dir") == (str(root / "scratch_local"), "local")  # relative -> repo root
    P = ap.Paths(root, environ={"PATH": "", "ADHESOME_RESULTS_ROOT": "/abs/env_results"})
    assert P.lookup("results_root") == ("/abs/env_results", "env")
    os.remove(root / "config" / "paths.local.yml")
    P = ap.Paths(root, environ={"PATH": ""})
    assert P.lookup("results_root") == (str(root / "results"), "config")
    assert P.get("quoted") == str(root / "a b")
    assert P.env_name("adhesome") == "adhesome"


def test_tool_path_lookup_and_override(tmp_path):
    root = make_tree(tmp_path, BASE)
    bindir = tmp_path / "bin"
    bindir.mkdir()
    exe = bindir / "samtools"
    exe.write_text("#!/bin/sh\necho samtools 9.9\n")
    exe.chmod(0o755)
    P = ap.Paths(root, environ={"PATH": str(bindir)})
    assert P.lookup("tool_samtools") == (str(exe), "PATH")
    assert P.tool("samtools") == str(exe)
    P = ap.Paths(root, environ={"PATH": str(bindir), "ADHESOME_TOOL_SAMTOOLS": "/opt/x/samtools"})
    assert P.tool("samtools") == "/opt/x/samtools"
    # a bare name in the config is looked up on PATH
    (root / "config" / "paths.local.yml").write_text("tool_samtools: samtools\n")
    assert ap.Paths(root, environ={"PATH": str(bindir)}).tool("samtools") == str(exe)


def test_missing_key_error_names_key_and_env_var(tmp_path):
    root = make_tree(tmp_path, BASE)
    P = ap.Paths(root, environ={"PATH": ""})
    with pytest.raises(ap.PathKeyError) as ei:
        P.require("scratch_dir")
    msg = str(ei.value)
    assert "scratch_dir" in msg and "ADHESOME_SCRATCH_DIR" in msg and "paths.local.yml" in msg
    with pytest.raises(ap.PathKeyError) as ei:
        P.tool("samtools")
    assert "ADHESOME_TOOL_SAMTOOLS" in str(ei.value) and "PATH" in str(ei.value)
    with pytest.raises(ap.PathKeyError):
        P.get("no_such_key")


def test_repo_root_from_subdirectory(tmp_path):
    root = make_tree(tmp_path, BASE)
    assert ap.repo_root(root / "workflow" / "05_x" / "sub") == root.resolve()
    f = root / "workflow" / "05_x" / "sub" / "s.py"
    f.write_text("")
    assert ap.repo_root(f) == root.resolve()
    # the real repository, from this test's directory and from workflow/lib
    assert ap.repo_root(Path(__file__)) == REPO
    assert ap.repo_root() == REPO


def test_flat_parser_rejects_nesting():
    with pytest.raises(ValueError):
        ap.parse_flat_yaml("a:\n  b: 1\n")
    assert ap.parse_flat_yaml("a: ~\nb: 'x # y'\nc: d  # e\n") == {"a": None, "b": "x # y", "c": "d"}


def test_real_paths_yml_has_no_absolute_path_or_machine_default():
    text = (REPO / "config" / "paths.yml").read_text()
    data = ap.parse_flat_yaml(text)
    assert data, "config/paths.yml is empty"
    for k, v in data.items():
        if v is None:
            continue
        assert not str(v).startswith(("/", "~")), f"{k}: absolute path {v!r} in config/paths.yml"
    body = "\n".join(ln for ln in text.splitlines() if not ln.lstrip().startswith("#"))
    assert not re.search(r"/home/|/media/|/opt/|/usr/", body)
    # every tool key defaults to a PATH lookup
    for k in ap.TOOL_EXE:
        assert k in data and data[k] is None, k


def test_pyyaml_and_fallback_agree():
    yaml = pytest.importorskip("yaml")
    text = (REPO / "config" / "paths.yml").read_text()
    y = {k: (None if v is None else str(v)) for k, v in (yaml.safe_load(text) or {}).items()}
    assert y == ap.parse_flat_yaml(text)


def test_cli_print_and_check_run():
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="")
    p = subprocess.run([sys.executable, "-B", str(REPO / "workflow/lib/adhesome_paths.py"), "--print", "results_root"],
                       capture_output=True, text=True, env=env)
    assert p.returncode == 0 and p.stdout.strip() == str(REPO / "results")
    p = subprocess.run([sys.executable, "-B", str(REPO / "workflow/lib/adhesome_paths.py"), "--print", "nope"],
                       capture_output=True, text=True, env=env)
    assert p.returncode != 0 and "nope" in p.stderr
    p = subprocess.run([sys.executable, "-B", str(REPO / "workflow/lib/adhesome_paths.py"), "--export-sh"],
                       capture_output=True, text=True, env=env)
    assert p.returncode == 0 and "export ADHESOME_RESULTS_ROOT=" in p.stdout


def test_paths_sh_sets_repo_independent_of_cwd(tmp_path):
    out = subprocess.run(["bash", "-c", f"cd {tmp_path} && source {REPO}/workflow/lib/paths.sh && echo $REPO && "
                          "echo $ADHESOME_RESULTS_ROOT && (adhesome_require definitely_unset_key; echo rc=$?)"],
                         capture_output=True, text=True)
    lines = out.stdout.split()
    assert lines[0] == str(REPO) and lines[1] == str(REPO / "results") and lines[-1] == "rc=2", out
    assert "ADHESOME_DEFINITELY_UNSET_KEY" in out.stderr
