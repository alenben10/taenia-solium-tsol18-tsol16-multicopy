#!/usr/bin/env bash
# Move the superseded 2024 BLASTX pipeline to legacy/2024/ (review point S3-12 / R3-34; docs/LEGACY.md).
#
# FOR THE REPOSITORY OWNER, after approval of the restructuring commit and AFTER the v2 tree has been committed
# (docs/COMMIT_PLAN.md). Dry run by default: prints every `git mv`, every generated file and a diff of every text
# edit, and changes nothing. Idempotent: a second run (or a run on a partly relocated tree) only does what is left.
#
#   bash workflow/repo_tools/relocate_legacy_2024.sh                    # dry run (default)
#   bash workflow/repo_tools/relocate_legacy_2024.sh --execute          # do it (git mv + edits; NO commit)
#   bash workflow/repo_tools/relocate_legacy_2024.sh --execute --verify # ... then run both pytest collections
#   options: --repo DIR (default: this script's repository), --allow-dirty (skip the clean-tree check),
#            --old-docs-rev REV (git revision whose README.md / CITATION.cff are the 2024 versions; default db8a989,
#            falling back to d812e27)
#
# What it does (one commit's worth of changes; commit them yourself, with nothing else in the commit):
#   1. git mv  src analysis scripts notebooks                 -> legacy/2024/<same>
#              tests/conftest.py tests/test_*.py              -> legacy/2024/tests/
#              data/demo data/datasets.json data/README.md    -> legacy/2024/data/<same>
#              data/raw/.gitkeep data/analysis/.gitkeep       -> legacy/2024/data/<same>
#              config/parameters.json                         -> legacy/2024/config/parameters.json
#              environment.yml requirements.txt pyproject.toml -> legacy/2024/
#      The relative layout is kept, so src/config.py (REPO_ROOT = parent of src/), the scripts' REPO_ROOT, the
#      notebook and the legacy tests resolve config/parameters.json, data/demo, data/raw|analysis inside legacy/2024.
#   2. writes legacy/2024/pytest.ini and legacy/2024/conftest.py: legacy/2024 becomes a self-contained pytest
#      project (`pytest legacy/2024` or `cd legacy/2024 && pytest`; `make test-legacy`); `tests.conftest` is bound
#      to legacy/2024/tests/conftest.py; the legacy GPU test keeps its two-switch gate.
#   3. writes legacy/2024/README.md and legacy/2024/CITATION.cff = the 2024 versions from git (--old-docs-rev).
#   4. swaps every `<!-- LEGACY-LOCATION:BEGIN ... END -->` block of README.md, docs/LEGACY.md, tests/README.md,
#      ENVIRONMENTS.md to the "after the move" text kept inside the block (no other line of those files changes).
#   5. .gitignore: the four 2024 output rules data/raw/*, !data/raw/.gitkeep, data/analysis/*,
#      !data/analysis/.gitkeep become legacy/2024/data/... (the other rules are untouched).
#   Nothing else needs editing: the root conftest.py, pytest.ini and the Makefile already handle both layouts, and
#   no v2 code imports or calls legacy code (tests/v2/test_legacy_independence.py checks it on every test run).
#
# Safe while the production search runs: it touches no file under workflow/ (except reading this script), data/search,
# data/loci or results/. It never commits, pushes, stashes, resets or checks out.
set -euo pipefail

EXECUTE=0; VERIFY=0; ALLOW_DIRTY=0; OLD_REV=""
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --execute) EXECUTE=1 ;;
        --verify) VERIFY=1 ;;
        --allow-dirty) ALLOW_DIRTY=1 ;;
        --repo) REPO="$(cd "$2" && pwd)"; shift ;;
        --old-docs-rev) OLD_REV="$2"; shift ;;
        -h|--help) sed -n '2,35p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
    shift
done
cd "$REPO"
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=""
PY="${PYTHON:-python3}"
DEST=legacy/2024
MODE=$([[ $EXECUTE == 1 ]] && echo "EXECUTE" || echo "DRY RUN (nothing is changed; add --execute)")
echo "== relocate_legacy_2024: $MODE"
echo "   repository: $REPO"

[[ "$(git rev-parse --show-toplevel 2>/dev/null)" == "$REPO" ]] || { echo "ERROR: $REPO is not the top of a git work tree" >&2; exit 2; }

tracked() { git ls-files --error-unmatch -- "$1" >/dev/null 2>&1; }

# ---- 1. plan of moves ------------------------------------------------------------------------------------------
declare -a SRC=() DST=()
plan() { SRC+=("$1"); DST+=("$2"); }
for d in src analysis scripts; do plan "$d" "$DEST/$d"; done
plan notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb "$DEST/notebooks/01_taenia_solium_adhesome_pipeline_demo.ipynb"
plan notebooks/LEGACY.md "$DEST/notebooks/LEGACY.md"
plan tests/conftest.py "$DEST/tests/conftest.py"
for f in $(git ls-files -- 'tests/test_*.py' 2>/dev/null) $(cd "$DEST/tests" 2>/dev/null && ls test_*.py 2>/dev/null | sed 's|^|tests/|'); do
    plan "$f" "$DEST/$f"
done
plan data/demo "$DEST/data/demo"
plan data/datasets.json "$DEST/data/datasets.json"
plan data/README.md "$DEST/data/README.md"
plan data/raw/.gitkeep "$DEST/data/raw/.gitkeep"
plan data/analysis/.gitkeep "$DEST/data/analysis/.gitkeep"
plan config/parameters.json "$DEST/config/parameters.json"
for f in environment.yml requirements.txt pyproject.toml; do plan "$f" "$DEST/$f"; done

declare -a TODO_SRC=() TODO_DST=()
declare -A SEEN=()
n_done=0
for i in "${!SRC[@]}"; do
    s="${SRC[$i]}"; d="${DST[$i]}"
    [[ -n "${SEEN[$s]:-}" ]] && continue; SEEN[$s]=1
    if [[ -e "$s" && -e "$d" ]]; then
        echo "ERROR: both $s and $d exist; resolve by hand" >&2; exit 3
    elif [[ -e "$s" ]]; then
        tracked "$s" || { echo "ERROR: $s exists but is not tracked by git (commit the tree first)" >&2; exit 3; }
        TODO_SRC+=("$s"); TODO_DST+=("$d")
    elif [[ -e "$d" ]]; then
        n_done=$((n_done + 1))
    else
        echo "   note: neither $s nor $d exists (skipped)"
    fi
done
echo "-- moves: ${#TODO_SRC[@]} to do, $n_done already done"

EDITED=(README.md docs/LEGACY.md tests/README.md ENVIRONMENTS.md .gitignore)
if [[ ${#TODO_SRC[@]} -gt 0 && $ALLOW_DIRTY == 0 ]]; then
    dirty=$(git status --porcelain -- "${TODO_SRC[@]}" "${EDITED[@]}" | head -5 || true)
    if [[ -n "$dirty" && $EXECUTE == 1 ]]; then
        echo "ERROR: uncommitted changes in files to be moved or edited (commit first, or --allow-dirty):" >&2
        echo "$dirty" >&2; exit 4
    elif [[ -n "$dirty" ]]; then
        echo "   WARNING: uncommitted changes in files to be moved or edited; --execute will refuse until they are committed:"
        echo "$dirty" | sed 's/^/      /'
    fi
fi

for i in "${!TODO_SRC[@]}"; do
    s="${TODO_SRC[$i]}"; d="${TODO_DST[$i]}"
    echo "   git mv $s $d"
    if [[ $EXECUTE == 1 ]]; then
        mkdir -p "$(dirname "$d")"
        git mv "$s" "$d"
    fi
done
if [[ $EXECUTE == 1 ]]; then
    for d in data/raw data/analysis; do [[ -d "$d" ]] && rmdir --ignore-fail-on-non-empty "$d" 2>/dev/null || true; done
fi

# ---- 2.-5. generated files and text edits (python, stdlib only) ------------------------------------------------
if [[ -z "$OLD_REV" ]]; then
    for r in db8a989 d812e27; do git cat-file -e "$r:README.md" 2>/dev/null && { OLD_REV=$r; break; }; done
fi
[[ -n "$OLD_REV" ]] && git cat-file -e "$OLD_REV:README.md" 2>/dev/null || { echo "ERROR: no revision with the 2024 README.md (--old-docs-rev)" >&2; exit 5; }
echo "-- 2024 README.md / CITATION.cff taken from git revision $OLD_REV"
TMPD=$(mktemp -d); trap 'rm -rf "$TMPD"' EXIT
git show "$OLD_REV:README.md" > "$TMPD/README.2024.md"
git show "$OLD_REV:CITATION.cff" > "$TMPD/CITATION.2024.cff" 2>/dev/null || : > "$TMPD/CITATION.2024.cff"

"$PY" -B -I - "$REPO" "$EXECUTE" "$TMPD" <<'PYEOF'
import difflib, re, sys
from pathlib import Path

repo, execute, tmpd = Path(sys.argv[1]), sys.argv[2] == "1", Path(sys.argv[3])
DEST = repo / "legacy" / "2024"
changes = []

PYTEST_INI = """\
# pytest configuration of the relocated 2024 BLASTX pipeline (S3-12; written by
# workflow/repo_tools/relocate_legacy_2024.sh). Self-contained: run `pytest legacy/2024` from the repository root
# or `pytest` inside legacy/2024. The v2 tests are not collected here (they run from the repository root).
[pytest]
minversion = 8.0
testpaths = tests
pythonpath = .
addopts = -p no:cacheprovider -ra
norecursedirs = .* __pycache__ *.egg-info build dist data notebooks
markers =
    legacy: 2024 BLASTX pipeline (superseded; see docs/LEGACY.md)
    gpu: needs mmseqs and a CUDA GPU; the end-to-end test needs ADHESOME_RUN_GPU=1 and ADHESOME_RUN_LEGACY_GPU=1
"""

CONFTEST = '''\
"""pytest hooks of the relocated 2024 BLASTX pipeline (S3-12; written by workflow/repo_tools/relocate_legacy_2024.sh).

* no bytecode (as in the repository-root conftest.py);
* `from tests.conftest import ...` in the legacy tests is bound to legacy/2024/tests/conftest.py, whatever other
  `tests` directory is on sys.path;
* GPU gate: tests marked `gpu` are skipped unless ADHESOME_RUN_GPU=1 and ADHESOME_RUN_LEGACY_GPU=1 (the legacy
  end-to-end test launches a real MMseqs2-GPU search: never next to a production search).
"""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import pytest

sys.dont_write_bytecode = True
LEGACY_ROOT = Path(__file__).resolve().parent
if str(LEGACY_ROOT) not in sys.path:
    sys.path.insert(0, str(LEGACY_ROOT))


def _bind_tests_conftest():
    target = LEGACY_ROOT / "tests" / "conftest.py"
    mod = sys.modules.get("tests.conftest")
    if mod is not None and Path(getattr(mod, "__file__", "")).resolve() == target:
        return
    spec = importlib.util.spec_from_file_location("tests.conftest", target)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["tests.conftest"] = mod
    spec.loader.exec_module(mod)


_bind_tests_conftest()


def pytest_collection_modifyitems(config, items):
    ok = os.environ.get("ADHESOME_RUN_GPU") == "1" and os.environ.get("ADHESOME_RUN_LEGACY_GPU") == "1"
    for it in items:
        if "gpu" in it.keywords and not ok:
            it.add_marker(pytest.mark.skip(reason="legacy GPU test: needs ADHESOME_RUN_GPU=1 and ADHESOME_RUN_LEGACY_GPU=1"))
'''


def want(path: Path, text: str, label: str):
    old = path.read_text(encoding="utf-8") if path.exists() else None
    if old == text:
        print(f"   ok (unchanged) {path.relative_to(repo)}")
        return
    rel = str(path.relative_to(repo))
    if old is None:
        print(f"   write {rel} ({label}; {len(text.splitlines())} lines)")
    else:
        print(f"   edit  {rel} ({label})")
        for ln in difflib.unified_diff(old.splitlines(), text.splitlines(), f"a/{rel}", f"b/{rel}", n=1, lineterm=""):
            print("      " + ln)
    changes.append(rel)
    if execute:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")


print("-- generated files")
want(DEST / "pytest.ini", PYTEST_INI, "legacy pytest project")
want(DEST / "conftest.py", CONFTEST, "legacy pytest hooks")
old_readme = (tmpd / "README.2024.md").read_text(encoding="utf-8")
if not (DEST / "README.md").exists():
    want(DEST / "README.md", old_readme, "2024 README from git")
else:
    print("   ok (exists) legacy/2024/README.md")
old_cff = (tmpd / "CITATION.2024.cff").read_text(encoding="utf-8")
if old_cff and not (DEST / "CITATION.cff").exists():
    want(DEST / "CITATION.cff", old_cff, "2024 CITATION.cff from git")

print("-- LEGACY-LOCATION blocks")
BLOCK = re.compile(r"<!-- LEGACY-LOCATION:BEGIN[^\n]*-->\n(.*?)<!-- LEGACY-LOCATION:END -->", re.S)
AFTER = re.compile(r"<!-- LEGACY-LOCATION:AFTER\n(.*?)LEGACY-LOCATION:AFTER-END -->\n?", re.S)
for name in ("README.md", "docs/LEGACY.md", "tests/README.md", "ENVIRONMENTS.md"):
    p = repo / name
    if not p.exists():
        continue
    text = p.read_text(encoding="utf-8")
    n_blocks = 0

    def swap(m):
        global n_blocks
        a = AFTER.search(m.group(1))
        if not a:  # already swapped
            return m.group(0)
        n_blocks += 1
        return ("<!-- LEGACY-LOCATION:BEGIN (relocated by workflow/repo_tools/relocate_legacy_2024.sh) -->\n"
                + a.group(1) + "<!-- LEGACY-LOCATION:END -->")

    new = BLOCK.sub(swap, text)
    if new != text:
        want(p, new, f"{n_blocks} block(s) swapped to the after-the-move text")
    else:
        print(f"   ok (no pending block) {name}")

print("-- .gitignore")
gi = repo / ".gitignore"
RULES = {"data/raw/*": "legacy/2024/data/raw/*", "!data/raw/.gitkeep": "!legacy/2024/data/raw/.gitkeep",
         "data/analysis/*": "legacy/2024/data/analysis/*", "!data/analysis/.gitkeep": "!legacy/2024/data/analysis/.gitkeep"}
if gi.exists():
    lines = gi.read_text(encoding="utf-8").splitlines(True)
    if any(ln.rstrip("\n") in RULES.values() for ln in lines):
        print("   ok (already relocated) .gitignore")
    else:
        # only the first occurrence of each rule (the 2024 output block); the data/** whitelist further down repeats
        # '!data/raw/.gitkeep' and '!data/analysis/.gitkeep' and is left alone (it then matches nothing).
        out, done = [], set()
        for ln in lines:
            s = ln.rstrip("\n")
            if s in RULES and s not in done:
                out.append(RULES[s] + "\n")
                done.add(s)
            else:
                out.append(ln)
        want(gi, "".join(out), "2024 output rules -> legacy/2024/data")

print(f"-- {len(changes)} file(s) {'written' if execute else 'would be written'}")
PYEOF

if [[ $EXECUTE == 1 ]]; then   # stage the generated and edited files with the moves (no commit)
    for f in "$DEST/pytest.ini" "$DEST/conftest.py" "$DEST/README.md" "$DEST/CITATION.cff" "${EDITED[@]}"; do
        if [[ -e "$f" ]]; then git add -- "$f"; fi
    done
fi

# ---- verification ----------------------------------------------------------------------------------------------
if [[ $EXECUTE == 1 && $VERIFY == 1 ]]; then
    echo "-- verify 1: default v2 collection (repository root; must not import src/)"
    "$PY" -B -m pytest -q -p no:cacheprovider --collect-only 2>&1 | tail -3
    echo "-- verify 2: legacy tests in legacy/2024"
    ADHESOME_RUN_LEGACY=1 "$PY" -B -m pytest -q -p no:cacheprovider "$DEST" 2>&1 | tail -3
fi
if [[ $EXECUTE == 1 ]]; then
    echo "-- done. Review with: git status --short; git diff --cached --stat"
    echo "   then commit (owner): git commit -m 'Move the 2024 BLASTX pipeline to legacy/2024 (S3-12)'"
fi
