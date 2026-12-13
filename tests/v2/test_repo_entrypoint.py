"""workflow/run_all.sh: --list / --dry-run on the real stage table, --execute ONLY on toy tables (R3-02).

Nothing of the real pipeline is executed: --execute is only called with a two/three-stage toy table whose
commands `echo` into a temporary directory. The driver-lock guard is tested with a temporary lock file held by a
`flock` process started (and stopped) by this test, never with data/search/driver.lock.
"""
from __future__ import annotations

import os
import signal
import subprocess
import time
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RUN = REPO / "workflow" / "run_all.sh"
COLS = ["stage_id", "directory", "purpose", "command", "conda_env", "path_keys", "needs_gpu", "needs_network",
        "inputs", "outputs", "depends_on", "wall_time", "hardware", "status", "notes",
        "pass", "feedback_inputs"]   # two-pass columns added by WP2-D (S3-03; tests/v2/test_stage_graph.py)


def run(*args, env=None, cwd=None):
    e = dict(os.environ, CUDA_VISIBLE_DEVICES="")
    e.update(env or {})
    return subprocess.run(["bash", str(RUN), *args], capture_output=True, text=True, env=e, cwd=cwd, timeout=300)


def toy_table(tmp_path: Path, stages: list[dict]) -> Path:
    p = tmp_path / "toy_stages.tsv"
    lines = ["\t".join(COLS)]
    for s in stages:
        row = {c: "" for c in COLS}
        row.update(dict(directory="-", purpose="toy", conda_env="-", needs_gpu="n", needs_network="n", status="ok"))
        row.update(s)
        lines.append("\t".join(row[c] for c in COLS))
    p.write_text("\n".join(lines) + "\n")
    return p


def real_ids():
    return [ln.split("\t")[0] for ln in (REPO / "workflow/stages.tsv").read_text().splitlines()[1:] if ln.strip()]


def test_real_stage_table_is_well_formed():
    lines = (REPO / "workflow/stages.tsv").read_text().splitlines()
    assert lines[0].split("\t") == COLS
    ids = real_ids()
    assert len(ids) == len(set(ids)) >= 15
    for ln in lines[1:]:
        f = ln.split("\t")
        assert len(f) == len(COLS), f[0]
        for dep in [d for d in f[COLS.index("depends_on")].split(";") if d and d != "-"]:
            assert dep in ids and ids.index(dep) != ids.index(f[0]), (f[0], dep)
        assert f[COLS.index("needs_gpu")] in ("y", "n")
        assert f[COLS.index("status")] in ("ok", "provisional", "no single command",
                                           "declared by WP2-D from the module README; owner to confirm")


def test_list_on_real_table():
    p = run("--list")
    assert p.returncode == 0, p.stderr
    for sid in real_ids():
        assert sid in p.stdout


def test_dry_run_is_default_and_executes_nothing(tmp_path):
    # a toy table whose commands WOULD create files: the default mode must not run them
    marker = tmp_path / "ran"
    t = toy_table(tmp_path, [dict(stage_id="a", command=f"touch {marker}")])
    p = run("--stages", str(t), "--root", str(tmp_path))
    assert p.returncode == 0 and "Nothing was executed" in p.stdout and not marker.exists()


def test_dry_run_on_real_table_stage_subset():
    p = run("--dry-run", "--stage", "11_integration", "--stage", "07_run")
    assert p.returncode == 0, p.stderr
    assert "== 07_run" in p.stdout and "== 11_integration" in p.stdout and "Nothing was executed" in p.stdout
    assert "driver lock:" in p.stdout


def test_execute_runs_in_order_and_stops_on_failure(tmp_path):
    log = tmp_path / "log.txt"
    t = toy_table(tmp_path, [
        dict(stage_id="s1", command=f"echo one >> {log}"),
        dict(stage_id="s2", command=f"echo two >> {log}"),
    ])
    p = run("--execute", "--stages", str(t), "--root", str(tmp_path))
    assert p.returncode == 0, p.stderr
    assert log.read_text().split() == ["one", "two"]
    log.unlink()
    t = toy_table(tmp_path, [
        dict(stage_id="s1", command=f"echo one >> {log}"),
        dict(stage_id="s2", command=f"echo two >> {log}; false"),
        dict(stage_id="s3", command=f"echo three >> {log}"),
    ])
    p = run("--execute", "--stages", str(t), "--root", str(tmp_path))
    assert p.returncode != 0 and "s2 failed" in p.stderr
    assert log.read_text().split() == ["one", "two"]  # s3 never ran
    # --from/--to selection
    log.unlink()
    p = run("--execute", "--stages", str(t), "--root", str(tmp_path), "--from", "s3", "--to", "s3")
    assert p.returncode == 0 and log.read_text().split() == ["three"]


def test_execute_refusals(tmp_path):
    marker = tmp_path / "ran"
    cases = [
        (dict(stage_id="g", command=f"touch {marker}", needs_gpu="y"), "--gpu"),
        (dict(stage_id="n", command="(see README)", status="no single command"), "no single command"),
        (dict(stage_id="k", command=f"touch {marker}", path_keys="nonexistent_key_for_test"),
         "ADHESOME_NONEXISTENT_KEY_FOR_TEST"),
    ]
    for stage, msg in cases:
        t = toy_table(tmp_path, [stage])
        p = run("--execute", "--stages", str(t), "--root", str(tmp_path))
        assert p.returncode == 5 and msg in p.stderr, (stage, p.stderr)
        assert not marker.exists()


def test_driver_lock_guard_with_temporary_lock(tmp_path):
    lock = tmp_path / "driver.lock"
    lock.touch()
    marker = tmp_path / "ran"
    t = toy_table(tmp_path, [dict(stage_id="07_run", command=f"touch {marker}")])
    env = {"ADHESOME_DRIVER_LOCK": str(lock), "ADHESOME_DRIVER_PID": str(tmp_path / "no.pid")}
    holder = subprocess.Popen(["flock", "-x", str(lock), "sleep", "60"], start_new_session=True)
    try:
        for _ in range(50):  # wait until the lock is visible
            if subprocess.run(["flock", "-n", "-s", str(lock), "true"]).returncode != 0:
                break
            time.sleep(0.1)
        p = run("--execute", "--stages", str(t), "--root", str(tmp_path), env=env)
        assert p.returncode == 5 and "driver lock is held" in p.stderr, p.stderr
        assert not marker.exists()
        d = run("--dry-run", "--stages", str(t), "--root", str(tmp_path), env=env)
        assert "driver lock: HELD" in d.stdout
    finally:
        os.killpg(holder.pid, signal.SIGKILL)  # flock and its `sleep` child (which inherits the lock fd)
        holder.wait()
    p = run("--execute", "--stages", str(t), "--root", str(tmp_path), env=env)
    assert p.returncode == 0 and marker.exists(), p.stderr


@pytest.mark.parametrize("flag", ["--check-tools"])
def test_check_tools_runs(flag):
    p = run(flag)
    assert p.returncode == 0 and "tool_mmseqs" in p.stdout
