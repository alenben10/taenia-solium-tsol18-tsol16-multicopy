"""Clean-state machinery of module 11 (review points S3-01 / S3-02; fast, always collected).

* output-root override: outroot.path / logical / check_dir, and intlib under ADHESOME_INTEGRATED_OUT (subprocess);
* step order: no step of run_all.sh reads a file of the output tree before a step that writes it (static AST scan of
  every step script; plus the evidence paths checked by step 12 and the files checked by 09 --plan);
* frozen round-0 baseline: sha256 verified on load (intlib.frozen), materialisation and cache seeding (step 00);
* run_all.sh option parsing.
Nothing is written into the repository (tmp_path only). The full clean run is tests/test_clean_state.py (opt-in, slow).
"""
import ast
import fnmatch
import hashlib
import importlib.util
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
D = Path(__file__).resolve().parents[1]
REPO = D.parents[1]
sys.path.insert(0, str(D))
import outroot  # noqa: E402
import intlib  # noqa: E402


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, D / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------------------------------------------- override
def test_default_is_identity():
    env = {}
    assert outroot.out_dir(env) is None and not outroot.active(env)
    for rel in ("results/integrated/key_numbers.tsv", "manifests/integration_outputs.tsv",
                "reviews/round1/response_summary.md", "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv",
                "results/integrated/gene_models/model_selection.tsv", "results/antigen_family/SUMMARY.md"):
        assert outroot.path(rel, env) == REPO / rel
        assert outroot.logical(REPO / rel, env) == rel
    assert outroot.integrated_dir(env) == REPO / "results/integrated"


def test_override_layout(tmp_path):
    env = {outroot.ENV_OUT: str(tmp_path / "o")}
    o = (tmp_path / "o").resolve()
    cases = {"results/integrated/key_numbers.tsv": o / "key_numbers.tsv",
             "results/integrated/work/m08_51_canonical/x.tsv": o / "work/m08_51_canonical/x.tsv",
             "manifests/integration_outputs.tsv": o / "_outside/manifests/integration_outputs.tsv",
             "manifests/integration_versions.tsv": o / "_outside/manifests/integration_versions.tsv",
             "reviews/round1/response_to_reviewers.tsv": o / "_outside/reviews/round1/response_to_reviewers.tsv",
             "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv":
                 o / "_outside/data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv",
             # inputs are never redirected
             "manifests/integration_summary_fixes.tsv": REPO / "manifests/integration_summary_fixes.tsv",
             "reviews/round1/triage/triage_final.tsv": REPO / "reviews/round1/triage/triage_final.tsv",
             "results/antigen_family/SUMMARY.md": REPO / "results/antigen_family/SUMMARY.md",
             # gene models: an input, read in place unless ADHESOME_GENE_MODELS_DIR is set
             "results/integrated/gene_models/model_selection.tsv": REPO / "results/integrated/gene_models/model_selection.tsv"}
    for rel, want in cases.items():
        assert outroot.path(rel, env) == want, rel
        assert outroot.logical(want, env) == rel, rel
    env[outroot.ENV_GENE_MODELS] = str(tmp_path / "gm")
    assert outroot.path("results/integrated/gene_models/a/b.tsv", env) == (tmp_path / "gm").resolve() / "a/b.tsv"
    assert outroot.logical((tmp_path / "gm" / "a" / "b.tsv"), env) == "results/integrated/gene_models/a/b.tsv"


@pytest.mark.parametrize("bad", ["results/integrated", "results/x", "manifests", "reviews/round1/tmp", "data/out",
                                 "workflow/11_integration/out", "config/o", "."])
def test_override_dir_inside_inputs_refused(bad):
    with pytest.raises(outroot.OverrideError):
        outroot.check_dir(REPO / bad)


def test_intlib_follows_override(tmp_path):
    o = tmp_path / "o"
    code = ("import sys; sys.path.insert(0, %r); import intlib as I; "
            "print(I.OUT); print(I.WORK); print(I.MAN_OUT); print(I.CROSSWALK_VALID); print(I.GENEMODELS); print(I.MAN)"
            % str(D))
    env = dict(os.environ, ADHESOME_INTEGRATED_OUT=str(o), PYTHONDONTWRITEBYTECODE="1")
    env.pop(outroot.ENV_GENE_MODELS, None)
    out = subprocess.run([sys.executable, "-B", "-c", code], env=env, capture_output=True, text=True, check=True)
    got = out.stdout.split("\n")
    r = o.resolve()
    assert got[:6] == [str(r), str(r / "work"), str(r / "_outside/manifests"),
                       str(r / "_outside/data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv"),
                       str(REPO / "results/integrated/gene_models"), str(REPO / "manifests")]
    for d in ("_outside/manifests", "_outside/reviews/round1", "_outside/data/proteomes", "work"):
        assert (r / d).is_dir(), d


def test_run_all_rejects_unknown_option():
    p = subprocess.run(["bash", str(D / "run_all.sh"), "--no-such-option"], capture_output=True, text=True)
    assert p.returncode == 2 and "usage" in p.stderr


def test_run_all_documents_override_and_strict():
    txt = (D / "run_all.sh").read_text()
    assert "--outdir DIR" in txt and "ADHESOME_INTEGRATED_OUT" in txt and "--strict" in txt
    assert "no step reads an output of a later" not in txt                       # the old (false) claim
    # the override directory is validated before it is created (never mkdir inside the repository's input trees)
    assert txt.index("outroot.check_dir") < txt.index('mkdir -p "${OUTDIR}"')


# ---------------------------------------------------------------------------------------------------- step order
ROOT_NAMES = {"OUT": "", "WORK": "work/", "DEST": "work/m08_51_canonical/"}
READ_CALLS = {"tsv", "read_csv", "read_tsv", "open", "read_input", "load", "_hash_tsv"}


def _path_of(node):
    """OUT / "a" / "b" -> 'a/b' (relative to results/integrated/); a non-constant part becomes a glob '*'."""
    parts = []
    while isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        r = node.right
        parts.append(r.value if isinstance(r, ast.Constant) and isinstance(r.value, str) else "*")
        node = node.left
    if isinstance(node, ast.Name) and node.id in ROOT_NAMES and parts:
        return ROOT_NAMES[node.id] + "/".join(reversed(parts))
    return None


def scan_output_refs(src):
    """[(line, 'read'|'write', path)] for every OUT/WORK/DEST path expression of a step script; an expression that is
    only assigned or passed on (no recognisable read or write around it) counts as a read (conservative)."""
    tree = ast.parse(src)
    parent = {c: n for n in ast.walk(tree) for c in ast.iter_child_nodes(n)}
    out = []
    for n in ast.walk(tree):
        if not (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div)) or isinstance(parent.get(n), ast.BinOp):
            continue
        p = _path_of(n)
        if p is None or not set(p.rsplit("/", 1)[-1]) & set(".*"):   # no file name (or pattern): a directory
            continue
        kind, cur, child = "read", parent.get(n), n
        while cur is not None and not isinstance(cur, ast.stmt):
            if isinstance(cur, ast.Call):
                f = cur.func
                name = f.attr if isinstance(f, ast.Attribute) else (f.id if isinstance(f, ast.Name) else "")
                if isinstance(f, ast.Attribute) and f.value is child:
                    kind = "write" if name in ("write_text", "write_bytes") else "read"
                    break
                a = cur.args
                if name == "write_tsv" and len(a) > 1 and a[1] is child:
                    kind = "write"
                    break
                if name in ("move", "copyfile", "copy", "copy2") and len(a) > 1:
                    kind = "write" if a[1] is child else "read"
                    break
                if name == "to_csv":
                    kind = "write"
                    break
                if name == "open":
                    mode = a[1].value if len(a) > 1 and isinstance(a[1], ast.Constant) else "r"
                    kind = "write" if set(mode) & set("wa") else "read"
                    break
                if name in READ_CALLS:
                    break
            child, cur = cur, parent.get(cur)
        out.append((n.lineno, kind, p))
    return out


def run_all_steps():
    """step scripts of run_all.sh in run order (first occurrence; '09_inventory_manifest.py --plan' etc. kept apart)."""
    steps = []
    for ln in (D / "run_all.sh").read_text().splitlines():
        m = re.match(r"\s*run \$D/(\S+\.py)(?:\s+(--plan|--manifest))?", ln)
        if m:
            s = m.group(1) + (f" {m.group(2)}" if m.group(2) else "")
            if s not in steps:
                steps.append(s)
    return steps


# files written by a step through a path the AST scan cannot see (CLI default / module constant / other module)
EXTRA_WRITES = {
    "00_static_inputs.py": None,                        # filled from its MATERIALISE table below
    "11_lint_summaries.py": {"numbers_lint_report.tsv", "numbers_lint_summary.tsv"},
    "09_inventory_manifest.py --plan": {"figure_table_plan.tsv"},
}
# a step may read back what it wrote itself only where it moves files into its own work directory first
INTRA_STEP_OK = {("03b_comparative_effects.py", "work/m08_51_canonical/*"),
                 ("05_orthology_recompute.py", "work/m09_13_canonical/*")}


def _covered(path, written):
    return any(fnmatch.fnmatch(path, w) or fnmatch.fnmatch(w, path) for w in written)


def order_violations(steps, sources, extra_writes):
    """[(step, line, path, why)] for every read of an output-tree file not written by an EARLIER step."""
    written, bad = set(), []
    for s in steps:
        refs = scan_output_refs(sources[s.split()[0]]) if s.split()[0] in sources else []
        if s.startswith("09_inventory_manifest.py"):
            refs = [r for r in refs if r[2] == "figure_table_plan.tsv"] if s.endswith("--plan") else []
        own = {p for _, k, p in refs if k == "write"} | set(extra_writes.get(s) or ())
        for line, kind, p in refs:
            if kind != "read" or p.startswith("gene_models/") or _covered(p, written):
                continue
            if any(s == st and fnmatch.fnmatch(p, pat) for st, pat in INTRA_STEP_OK) and _covered(p, own):
                continue
            bad.append((s, line, p, "self-dependency (read before its own write)" if _covered(p, own)
                        else "read before any step writes it"))
        written |= own
    return bad


def _sources():
    return {p.name: p.read_text() for p in D.glob("*.py")}


def _extra_writes():
    ex = dict(EXTRA_WRITES)
    ex["00_static_inputs.py"] = set(load("static00_t", "00_static_inputs.py").MATERIALISE.values())
    return ex


def test_no_step_reads_an_output_before_it_is_written():
    steps = run_all_steps()
    assert steps[0] == "00_static_inputs.py" and steps[-1] == "09_inventory_manifest.py --manifest"
    assert order_violations(steps, _sources(), _extra_writes()) == []


def test_order_check_catches_the_round1_self_dependency():
    """negative control: the round-1 08_key_numbers.py read key_numbers_removed.tsv before writing it (S3-01)."""
    src = ('def a():\n    rm = tsv(OUT / "key_numbers_removed.tsv")\n'
           'def b(D):\n    write_tsv(D, OUT / "key_numbers.tsv")\n    write_tsv(D, OUT / "key_numbers_removed.tsv")\n')
    bad = order_violations(["08_key_numbers.py"], {"08_key_numbers.py": src}, {})
    assert [(b[2], b[3]) for b in bad] == [("key_numbers_removed.tsv", "self-dependency (read before its own write)")]
    bad = order_violations(["07_x.py"], {"07_x.py": 'x = tsv(OUT / "key_numbers.tsv")\n'}, {})
    assert bad and bad[0][3] == "read before any step writes it"


def _producers_before(step):
    """output-tree files (relative to results/integrated/) written by steps that run before `step`."""
    steps, src, ex, written = run_all_steps(), _sources(), _extra_writes(), set()
    for s in steps[:steps.index(step)]:
        if s.startswith("09_inventory_manifest.py"):
            written |= set(ex.get(s) or ())
            continue
        written |= {p for _, k, p in scan_output_refs(src[s.split()[0]]) if k == "write"} | set(ex.get(s) or ())
    return written


def test_step12_evidence_paths_exist_before_step12_or_are_declared_later():
    rr = load("render12_t", "12_render_response.py")
    before = _producers_before("12_render_response.py")
    rows = rr.load_src(REPO / rr.SRC)
    bad = []
    for r in rows:
        for e in (x.strip() for x in r["evidence"].split(";") if x.strip()):
            if e in rr.LATER_STEP_OUTPUTS:
                continue
            if e.startswith("results/integrated/") and not e.startswith("results/integrated/gene_models/"):
                rel = e[len("results/integrated/"):]
                if not (_covered(rel, before) or rel.startswith("superseded_round0/")):
                    bad.append((r["id"], e))
            elif e in outroot.OUTSIDE_OUTPUTS:
                bad.append((r["id"], e))          # an outside output that is not produced before step 12
    assert bad == []
    for p, producer in rr.LATER_STEP_OUTPUTS.items():
        assert p in outroot.OUTSIDE_OUTPUTS and producer in run_all_steps()
        assert run_all_steps().index(producer) > run_all_steps().index("12_render_response.py")
    for c in (rr.KEYS, rr.KEYS_CHANGED, rr.KEYS_REMOVED, rr.LINT_SUMMARY):
        assert _covered(c[len("results/integrated/"):], before), c


def test_plan_files_are_produced_before_the_plan():
    m = load("inv09_t", "09_inventory_manifest.py")
    before = _producers_before("09_inventory_manifest.py --plan")
    bad = []
    for _slot, spec, _c, _s in m.PLAN:
        for part in spec.split(" + "):
            part = part.split(" (")[0].split(",")[0].strip()
            if part.startswith(m.SELF) or part.startswith("("):
                continue
            if part.startswith("results/integrated/") and not part.startswith("results/integrated/gene_models/"):
                if not _covered(part[len("results/integrated/"):], before):
                    bad.append(part)
    assert bad == []


def test_key_numbers_has_no_file_read_of_its_own_outputs():
    src = (D / "08_key_numbers.py").read_text()
    own = {"key_numbers.tsv", "key_numbers_removed.tsv", "key_numbers_changes.tsv", "key_numbers_removed_round0.tsv",
           "key_numbers_changes_round0.tsv", "key_numbers_imports.tsv", "key_duplicate_quantity_audit.tsv"}
    assert [r for r in scan_output_refs(src) if r[1] == "read" and r[2] in own] == []
    assert "reviews/round1/reviewer3/scratch" not in src.replace("was reviews/round1/reviewer3/scratch", "")


# ---------------------------------------------------------------------------------------------------- frozen inputs
def _toy_frozen(tmp_path):
    f = tmp_path / "frozen"
    (f / "sub").mkdir(parents=True)
    (f / "a.tsv").write_text("name\tvalue\nx\t1\n")
    (f / "sub" / "b.tsv").write_text("tier\tn\n")
    sums = "".join(f"{hashlib.sha256((f / n).read_bytes()).hexdigest()}  {n}\n" for n in ("a.tsv", "sub/b.tsv"))
    (f / "SHA256SUMS").write_text(sums)
    return f


def test_frozen_checksum_verified(tmp_path):
    f = _toy_frozen(tmp_path)
    assert intlib.frozen("a.tsv", f) == f / "a.tsv"
    (f / "sub" / "b.tsv").write_text("tier\tn\nTier1\t3\n")            # modified after freezing
    with pytest.raises(intlib.FrozenInputError, match="sha256"):
        intlib.frozen("sub/b.tsv", f)
    with pytest.raises(intlib.FrozenInputError, match="not listed"):
        intlib.frozen("c.tsv", f)
    (f / "a.tsv").unlink()
    with pytest.raises(intlib.FrozenInputError):
        intlib.frozen("a.tsv", tmp_path / "frozen_copy_missing")


def test_real_frozen_baseline_verifies_and_is_tracked_location():
    sums = intlib.frozen_sums()
    assert {"key_numbers.tsv", "consistency_issues.tsv", "superseded_round0/candidate_tier_counts.tsv"} <= set(sums)
    for name in sums:
        assert intlib.frozen(name).is_file()
    assert (intlib.FROZEN / "README.md").is_file()
    assert intlib.FROZEN.relative_to(REPO).parts[0] == "config"
    if shutil.which("git") and (REPO / ".git").exists():
        p = subprocess.run(["git", "-C", str(REPO), "check-ignore", "-q", str(intlib.FROZEN / "key_numbers.tsv")])
        assert p.returncode == 1, "config/frozen/round0_baseline/ must not be git-ignored"


def test_materialise_and_seed(tmp_path):
    s00 = load("static00_t2", "00_static_inputs.py")
    out = tmp_path / "out"
    done = s00.materialise(out)
    assert sorted(done) == sorted(s00.MATERIALISE.values())
    for src, dst in s00.MATERIALISE.items():
        assert (out / dst).read_bytes() == intlib.frozen(src).read_bytes()
    t = (out / "superseded_round0/README.md").stat().st_mtime_ns
    assert s00.materialise(out) == [] and (out / "superseded_round0/README.md").stat().st_mtime_ns == t
    (out / "superseded_round0/candidate_tier_counts.tsv").write_text("edited\n")
    with pytest.raises(SystemExit, match="differs from its frozen source"):
        s00.materialise(out)
    # cache seeding: declared sha256 checked
    src = tmp_path / "cache"
    (src / "crosswalk").mkdir(parents=True)
    for n in ("gb2wb.tsv", "wb2gb.tsv"):
        (src / "crosswalk" / n).write_text(n)
    sums = tmp_path / "sums"
    sums.write_text("".join(f"{hashlib.sha256((src / 'crosswalk' / n).read_bytes()).hexdigest()}  "
                            f"results/integrated/work/crosswalk/{n}\n" for n in ("gb2wb.tsv", "wb2gb.tsv")))
    log = s00.seed(["diamond"], src=src, dst=tmp_path / "work", sums_path=sums)
    assert len(log) == 2 and (tmp_path / "work/crosswalk/gb2wb.tsv").read_text() == "gb2wb.tsv"
    (src / "crosswalk" / "wb2gb.tsv").write_text("changed")
    with pytest.raises(SystemExit, match="sha256"):
        s00.seed(["diamond"], src=src, dst=tmp_path / "work2", sums_path=sums)


def test_declared_cache_classes_cover_the_tool_caches():
    s00 = load("static00_t3", "00_static_inputs.py")
    declared = s00.read_cache_sums()
    for c, rels in s00.CACHE_CLASSES.items():
        for rel in rels:
            assert f"results/integrated/work/{rel}" in declared, rel
