"""Gate logic of workflow/03_search_next/run_post_driver.sh against FAKE search roots (tmp_path; nothing in the
repository is written): the passing case and every refusal case with its distinct exit code, the script's own lock,
and that DRY_RUN writes only under <PD_OUT>/dryrun/. No GPU, no mmseqs, no driver interaction: process checks are
pointed at names that cannot exist, nvidia-smi is a fake script."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
import uuid
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "workflow" / "03_search_next" / "run_post_driver.sh"
DATASETS = ["tsol_wbps", "tsol_mex", "tsol_hua", "tsol_pun"]
pytestmark = pytest.mark.skipif(shutil.which("bash") is None or shutil.which("flock") is None
                                or shutil.which("sha256sum") is None, reason="needs bash, flock, sha256sum")

PARAMS = """dataset={ds}_{lib}
genome_sha256={gsha}
target_db_index_sha256={tdb}
target_db_fasta_sha256=fasta{lib}
target_db_n_sequences={n}
mmseqs_version=ae60ef6964f3de689139bcfe290d9fad18f70b06
gpu=1
evalue={evalue}
pass1_max_seqs=4000
sat_acc_frac=0.5
sat_rank_frac=0.5
pass2=1
min_length_codons=30
translation_table=1
alt_ali=0
comp_bias_corr=1
pref_budget=400000000
columns=query,target,evalue,bits
alnseq_columns=query,target,qaln,taln
orf_params=--max-length 32734
prefilter_params=--prefilter-mode 1
align_params=-a 1
"""
FAKE_SMI = """#!/usr/bin/env bash
case "$*" in
  *query-compute-apps*) printf '%b' "${FAKE_GPU_APPS:-}" ;;
  *query-gpu=memory.free*) echo "${FAKE_GPU_FREE:-30000}" ;;
  *) echo "fake nvidia-smi" ;;
esac
"""


def dead_pid() -> int:
    p = subprocess.Popen(["true"])
    p.wait()
    return p.pid


def build(root: Path, evalue_mex="1e-3") -> dict:
    s = root / "search"
    s.mkdir(parents=True)
    (s / "driver.pid").write_text(f"{dead_pid()}\n")
    (s / "driver.lock").write_text("")
    (s / "driver.status").write_text("2026-12-13T08:00:00-0500\t12345\tall\texited rc=0\n")
    (s / "driver.log").write_text("[x] tsol_pun: DONE\n[x] all datasets finished\n[x] driver exiting (rc=0)\n")
    for ds in DATASETS:
        (s / f"{ds}.done").write_text("")
        for lib in ("c50", "self"):
            d = s / f"{ds}_{lib}"
            d.mkdir()
            (d / ".done").write_text("")
            h = d / f"{ds}_{lib}.hits.tsv.gz"
            h.write_bytes(f"fake hits {ds} {lib}\n".encode())
            sha = subprocess.run(["sha256sum", h.name], cwd=d, capture_output=True, text=True, check=True).stdout
            (d / f"{h.name}.sha256").write_text(sha)
            (d / "run.params").write_text(PARAMS.format(ds=ds, lib=lib, gsha=f"g{ds}", tdb=f"tdb{lib}",
                                                         n=444769 if lib == "c50" else 318,
                                                         evalue=evalue_mex if ds == "tsol_mex" else "1e-3"))
    smi = root / "nvidia-smi"
    smi.write_text(FAKE_SMI)
    smi.chmod(0o755)
    tag = uuid.uuid4().hex[:10]
    env = dict(os.environ, SEARCH_ROOT=str(s), PD_OUT=str(root / "pd"), RESULTS_ROOT=str(root / "res"),
               NEGCTRL_ROOT=str(root / "nr2"), PD_PYTHON=sys.executable, STEPS="gate", NVIDIA_SMI=str(smi),
               PD_MMSEQS_PROC_NAME=f"no_such_proc_{tag}"[:15], PD_DRIVER_PROC_PATTERN=f"fake_driver_{tag}\\.sh",
               MMSEQS_BIN="true", CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1",
               FAKE_GPU_APPS="1813, /opt/ont/dorado/bin/dorado_basecall_server, 498 MiB\\n45263, gmx, 558 MiB\\n",
               FAKE_GPU_FREE="30000")
    for k in ("DRY_RUN", "DRY_RUN_ASSUME_GATE", "FORCE", "WAIT_FOR_GPU_MIN", "REPO_ROOT"):
        env.pop(k, None)
    return dict(search=s, env=env, root=root)


def gate(t, **extra) -> subprocess.CompletedProcess:
    env = dict(t["env"], **extra)
    return subprocess.run(["bash", str(SCRIPT)], env=env, capture_output=True, text=True, timeout=300)


def test_gate_passes_on_a_finished_fake_run(tmp_path):
    t = build(tmp_path)
    r = gate(t)
    assert r.returncode == 0, r.stderr[-3000:]
    assert (tmp_path / "pd" / "markers" / "gate.done").exists()
    chk = (tmp_path / "res" / "search_params_check.tsv").read_text()
    assert "\tverdict\t" in chk and "four assemblies under one search" in chk
    assert "DIFFERS" not in chk
    assert "status" in r.stderr and "gate" in r.stderr  # status table printed
    # resume: a second launch skips the finished gate
    r2 = gate(t)
    assert r2.returncode == 0 and "done earlier" in r2.stderr


def test_alive_driver_pid_refuses_10(tmp_path):
    t = build(tmp_path)
    p = subprocess.Popen(["sleep", "60"])
    try:
        (t["search"] / "driver.pid").write_text(f"{p.pid}\n")
        r = gate(t)
    finally:
        p.kill()
        p.wait()
    assert r.returncode == 10, r.stderr[-2000:]
    assert "is alive" in r.stderr
    assert not (tmp_path / "pd" / "markers" / "gate.done").exists()


def test_held_driver_lock_refuses_10(tmp_path):
    t = build(tmp_path)
    p = subprocess.Popen(["flock", str(t["search"] / "driver.lock"), "sleep", "60"])
    try:
        time.sleep(0.5)
        r = gate(t)
    finally:
        p.kill()
        p.wait()
    assert r.returncode == 10 and "driver.lock" in r.stderr and "is held" in r.stderr


def test_nonzero_driver_rc_refuses_11(tmp_path):
    t = build(tmp_path)
    (t["search"] / "driver.status").write_text("2026-12-13T08:00:00-0500\t12345\ttsol_pun\texited rc=1\n")
    (t["search"] / "driver.log").write_text("[x] driver exiting (rc=1)\n")
    r = gate(t)
    assert r.returncode == 11, r.stderr[-2000:]


def test_missing_marker_refuses_12(tmp_path):
    t = build(tmp_path)
    (t["search"] / "tsol_pun.done").unlink()
    (t["search"] / "tsol_hua_self" / ".done").unlink()
    r = gate(t)
    assert r.returncode == 12 and "tsol_pun.done" in r.stderr and "not opened further" in r.stderr


def test_sha_mismatch_refuses_13(tmp_path):
    t = build(tmp_path)
    (t["search"] / "tsol_mex_c50" / "tsol_mex_c50.hits.tsv.gz").write_bytes(b"truncated")
    r = gate(t)
    assert r.returncode == 13 and "sha256 mismatch tsol_mex_c50.hits.tsv.gz" in r.stderr


def test_differing_run_params_refuse_14(tmp_path):
    t = build(tmp_path, evalue_mex="1e-5")
    r = gate(t)
    assert r.returncode == 14, r.stderr[-2000:]
    chk = (tmp_path / "res" / "search_params_check.tsv").read_text()
    assert "DIFFERS" in chk and "evalue" in chk


@pytest.mark.parametrize("apps,free,code,text", [
    ("777, /home/x/bin/mmseqs, 806 MiB\\n", "30000", 15, "mmseqs process is on the GPU"),
    ("1813, /opt/ont/dorado/bin/dorado_basecall_server, 498 MiB\\n833260, /x/envs/adhesome-tmbed/bin/python3.11, 21144 MiB\\n",
     "9000", 16, "structure prediction"),
    ("", "2000", 18, "free GPU memory"),
])
def test_gpu_refusals(tmp_path, apps, free, code, text):
    t = build(tmp_path)
    r = gate(t, FAKE_GPU_APPS=apps, FAKE_GPU_FREE=free)
    assert r.returncode == code, r.stderr[-2000:]
    assert text in r.stderr


def test_own_lock_refuses_17(tmp_path):
    t = build(tmp_path)
    pd = tmp_path / "pd"
    pd.mkdir()
    p = subprocess.Popen(["flock", str(pd / "post_driver.lock"), "sleep", "60"])
    try:
        time.sleep(0.5)
        r = gate(t)
    finally:
        p.kill()
        p.wait()
    assert r.returncode == 17


def test_later_step_without_gate_refuses_19(tmp_path):
    t = build(tmp_path)
    r = gate(t, STEPS="crossasm")
    assert r.returncode == 19 and "gate has not passed" in r.stderr


def test_dry_run_writes_only_under_dryrun(tmp_path):
    t = build(tmp_path)
    p = subprocess.Popen(["sleep", "60"])
    try:
        (t["search"] / "driver.pid").write_text(f"{p.pid}\n")
        r = gate(t, DRY_RUN="1", DRY_RUN_ASSUME_GATE="1", STEPS="gate negctrl rederive crossasm migrate final")
    finally:
        p.kill()
        p.wait()
    assert r.returncode == 10, r.stderr[-2000:]
    out = r.stdout + r.stderr
    for s in ("run_translated_search.sh negctrl_rev_c50", "run_translated_search.sh negctrl_dsh_self",
              "negctrl_fixed_rule.sh", "rederive_fixed_rule.sh tsol_hua", "rederive_fixed_rule.sh tsol_pun",
              "run_cross_assembly_r2.sh tsol_wbps tsol_mex tsol_hua tsol_pun", "post_driver_migrate.py --mode preflight",
              "make_table_s_locus_layer.py", "make_summary_r2.py", "plan printed"):
        assert s in out, s
    written = [p for p in (tmp_path / "pd").rglob("*") if p.is_file()]
    assert written and all("dryrun" in p.relative_to(tmp_path / "pd").parts[0] for p in written), written
    assert not (tmp_path / "res").exists() and not (tmp_path / "nr2").exists()
