"""Tests for workflow/03_search (search_tools.py helpers; scripts on CPU and GPU)."""
from __future__ import annotations

import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import SEARCH_DIR, mmseqs_bin, sha256
import search_tools as ST

BUILD = SEARCH_DIR / "build_target_db.sh"
RUN = SEARCH_DIR / "run_translated_search.sh"
REEXTRACT = SEARCH_DIR / "reextract.sh"


# ------------------------------------------------------------------------------------------ fast
def write_db(prefix: Path, entries: dict[int, str], split=False):
    data, index, off = b"", [], 0
    for k, txt in entries.items():
        b = txt.encode() + b"\0"
        index.append(f"{k}\t{off}\t{len(b)}\n")
        data += b
        off += len(b)
    if split:  # two data files, offsets continue across files
        cut = len(data) // 2
        cut = data.index(b"\0", cut) + 1
        (prefix.parent / (prefix.name + ".0")).write_bytes(data[:cut])
        (prefix.parent / (prefix.name + ".1")).write_bytes(data[cut:])
    else:
        prefix.write_bytes(data)
    (prefix.parent / (prefix.name + ".index")).write_text("".join(index))


@pytest.mark.parametrize("split", [False, True])
def test_mmseqs_db_reader(tmp_path, split):
    ent = {0: "5\t10\t0\n7\t9\t0\n", 1: "", 2: "3\t8\t1\n"}
    write_db(tmp_path / "db", ent, split=split)
    db = ST.MMseqsDB(str(tmp_path / "db"))
    got = dict(db.entries())
    assert got[1] == b"" and ST.first_col_keys(got[0]) == [b"5", b"7"] and ST.first_col_keys(got[2]) == [b"3"]


def test_chunk_stats_ranks(tmp_path):
    # prefilter lists (ranked) and accepted alignments for 3 ORFs, cap K=4
    write_db(tmp_path / "pref", {0: "11\t9\t0\n12\t8\t0\n13\t7\t0\n14\t6\t0\n", 1: "21\t5\t0\n22\t4\t0\n",
                                 2: "31\t9\t0\n32\t8\t0\n33\t7\t0\n34\t6\t0\n"})
    write_db(tmp_path / "aln", {0: "11\t50\t0.9\t1e-20\n", 1: "", 2: "31\t50\t0.9\t1e-20\n34\t40\t0.5\t1e-5\n"})
    out = tmp_path / "s.tsv"
    sys.argv = ["x", "chunk-stats", "--aln", str(tmp_path / "aln"), "--pref", str(tmp_path / "pref"),
                "--max-seqs", "4", "--out", str(out)]
    ST.main()
    meta, rows = ST.read_chunk_stats([out])
    assert meta["chunk_orfs"] == 3 and meta["chunk_orfs_with_hit"] == 2 and meta["chunk_orfs_pref_full"] == 2
    r = {x[0]: x for x in rows}
    assert r[0][1:5] == (4, 1, 1, 1) and r[2][1:5] == (4, 2, 4, 1)


def test_saturation_rule():
    K = 1000
    assert not ST.is_saturated(999, 999, 999, K, 0.5, 0.5)          # prefilter not full: cap cannot bind
    assert ST.is_saturated(1000, 500, 500, K, 0.5, 0.5)             # many hits
    assert ST.is_saturated(1000, 10, 501, K, 0.5, 0.5)              # few hits but one deep in the list
    assert not ST.is_saturated(1000, 10, 500, K, 0.5, 0.5)
    assert not ST.is_saturated(1000, 1000, 1000, K, 0.5, 0.5, n_targets=1000)  # cap >= DB size


def test_scripts_parse():
    for s in (BUILD, RUN, REEXTRACT, SEARCH_DIR / "bench" / "saturation_reference.sh"):
        subprocess.run(["bash", "-n", str(s)], check=True)


# ------------------------------------------------------------------------------- mmseqs on CPU
def run(cmd, env=None, check=True):
    e = dict(os.environ, MMSEQS_BIN=mmseqs_bin(), PYTHON_BIN=sys.executable, THREADS="4")
    e.update(env or {})
    return subprocess.run(cmd, env=e, capture_output=True, text=True, check=check)


@pytest.fixture(scope="module")
def cpu_setup(synth_dir, tmp_path_factory):
    d = tmp_path_factory.mktemp("cpu")
    # small genome: three synthetic contigs (multi-exon genes, redundant family with 601 homologues)
    seqs, keep, name = [], {"contig4"}, None
    for line in open(synth_dir / "genome.fna"):
        if line.startswith(">"):
            name = line[1:].split()[0]
        if name in keep:
            seqs.append(line)
    (d / "g.fna").write_text("".join(seqs))
    # small library: base proteins, the 601-member family and 100 decoys (CPU prefilter is slow)
    out, keep_rec = [], False
    for line in open(synth_dir / "db.faa"):
        if line.startswith(">"):
            acc = line.split("|")[1]
            keep_rec = acc[0] in "TR" or (acc[0] == "D" and int(acc[1:]) < 100)
        if keep_rec:
            out.append(line)
    (d / "lib.faa").write_text("".join(out))
    run(["bash", str(BUILD), str(d / "lib.faa"), str(d / "db" / "lib")])
    return d


@pytest.mark.mmseqs
def test_build_target_db_counts_and_idempotent(cpu_setup):
    m = dict(l.rstrip("\n").split("\t") for l in open(cpu_setup / "db" / "lib.manifest.tsv"))
    assert int(m["n_sequences"]) == sum(1 for l in open(cpu_setup / "lib.faa") if l.startswith(">"))
    assert m["makepaddedseqdb_mask"] == "0" and (cpu_setup / "db" / "lib.done").exists()
    r = run(["bash", str(BUILD), str(cpu_setup / "lib.faa"), str(cpu_setup / "db" / "lib")])
    assert "nothing to do" in r.stderr


@pytest.mark.mmseqs
def test_cpu_search_two_pass_equals_uncapped_resume_refuse_reextract(cpu_setup):
    d = cpu_setup
    lib = str(d / "db" / "lib")
    n = sum(1 for _ in open(lib + ".index"))
    # two-pass with a tiny cap (the 601-homologue family saturates it) vs a single uncapped pass
    run(["bash", str(RUN), "k20", str(d / "g.fna"), lib, str(d / "out")], env={"GPU": "0", "MAX_SEQS": "20"})
    run(["bash", str(RUN), "kall", str(d / "g.fna"), lib, str(d / "out")], env={"GPU": "0", "MAX_SEQS": str(n)})
    sat = dict(l.rstrip("\n").split("\t") for l in open(d / "out" / "k20" / "k20.saturation.tsv"))
    assert int(sat["pass1_n_orfs_saturated"]) >= 1 and sat["pass2_uncapped"] == "yes"
    assert int(sat["max_hits_per_orf_final"]) > 20
    r = run([sys.executable, str(SEARCH_DIR / "lib" / "search_tools.py"), "compare",
             str(d / "out" / "k20" / "k20.hits.tsv.gz"), str(d / "out" / "kall" / "kall.hits.tsv.gz")], check=False)
    assert r.returncode == 0, r.stdout
    # idempotent
    r = run(["bash", str(RUN), "k20", str(d / "g.fna"), lib, str(d / "out")], env={"GPU": "0", "MAX_SEQS": "20"})
    assert "already complete" in r.stderr
    # refuses to mix results when parameters change
    r = run(["bash", str(RUN), "k20", str(d / "g.fna"), lib, str(d / "out")], env={"GPU": "0", "MAX_SEQS": "30"},
            check=False)
    assert r.returncode == 3 and "Refusing to mix" in r.stderr
    # resume after a simulated kill during the offset step: same final table
    h0 = sha256(d / "out" / "k20" / "k20.hits.tsv.gz")
    for f in ["offset.ok", "export_hits.ok", "export_alnseq.ok", "report.ok"]:
        (d / "out" / "k20" / "steps" / f).unlink()
    (d / "out" / "k20" / ".done").unlink()
    (d / "out" / "k20" / "result" / "aln.index").write_text("garbage\n")   # partial output
    r = run(["bash", str(RUN), "k20", str(d / "g.fna"), lib, str(d / "out")], env={"GPU": "0", "MAX_SEQS": "20"})
    assert "RESUMING" in r.stderr and "STEP pass1_chunk" not in r.stderr.replace("pass1_chunk_0000 begin", "")
    assert sha256(d / "out" / "k20" / "k20.hits.tsv.gz") == h0
    # re-extraction from the kept resultDB reproduces the table byte-for-byte; new columns work
    cols = [l.split("=", 1)[1].strip() for l in open(d / "out" / "k20" / "run.params") if l.startswith("columns=")][0]
    run(["bash", str(REEXTRACT), str(d / "out" / "k20"), cols, str(d / "re.tsv.gz")])
    assert sha256(d / "re.tsv.gz") == h0
    run(["bash", str(REEXTRACT), str(d / "out" / "k20"), "query,target,ppos,qaln", str(d / "re2.tsv.gz")])
    with gzip.open(d / "re2.tsv.gz", "rt") as fh:
        assert fh.readline().rstrip("\n").split("\t") == ["query", "target", "ppos", "qaln"]


# ------------------------------------------------------------------------------------------ GPU
@pytest.mark.gpu
def test_gpu_synthetic_two_pass_equals_uncapped_and_fixture(synth_fixture_ok, tmp_path):
    s = synth_fixture_ok
    run(["bash", str(BUILD), str(s / "db.faa"), str(tmp_path / "db" / "synth")])
    lib = str(tmp_path / "db" / "synth")
    n = sum(1 for _ in open(lib + ".index"))
    run(["bash", str(RUN), "k100", str(s / "genome.fna"), lib, str(tmp_path)], env={"MAX_SEQS": "100", "THREADS": "16"})
    run(["bash", str(RUN), "kall", str(s / "genome.fna"), lib, str(tmp_path)], env={"MAX_SEQS": str(n), "THREADS": "16"})
    sat = dict(l.rstrip("\n").split("\t") for l in open(tmp_path / "k100" / "k100.saturation.tsv"))
    assert int(sat["pass1_n_orfs_saturated"]) >= 2 and int(sat["max_hits_per_orf_final"]) > 2000
    for other in (tmp_path / "kall" / "kall.hits.tsv.gz", Path(__file__).parent / "data" / "synth_main.hits.tsv.gz"):
        r = run([sys.executable, str(SEARCH_DIR / "lib" / "search_tools.py"), "compare",
                 str(tmp_path / "k100" / "k100.hits.tsv.gz"), str(other)], check=False)
        assert r.returncode == 0, r.stdout
