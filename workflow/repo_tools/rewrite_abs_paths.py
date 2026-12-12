#!/usr/bin/env python3
"""Inventory and mechanical rewrite of machine-specific absolute paths (review point R3-02).

    # inventory of every /home/berg|/media/berg occurrence (workflow/, config/, tests/, envs/, top-level files)
    python workflow/repo_tools/rewrite_abs_paths.py --inventory manifests/repo_abs_paths_inventory.tsv \
        --plan manifests/repo_abs_paths_rewrite_plan.tsv
    # DRY RUN (default): unified diffs on stdout + list of files that would change
    python workflow/repo_tools/rewrite_abs_paths.py [--only 'workflow/06_expression/*'] [--root DIR]
    # APPLY in place under --root (refuses workflow/03_search|04_loci|07_run unless --allow-driver-dirs
    # AND the driver lock <root>/data/search/driver.lock is not held)
    python workflow/repo_tools/rewrite_abs_paths.py --apply --root DIR [--only GLOB] [--allow-driver-dirs]

Rules (only lines/tokens containing /home/berg or /media/berg are touched; nothing else changes except that an
`import os` line is added to a .py file that needs it and has none, marked with a comment):
  .py string literal that IS a path
      /home/berg/bin/mmseqs                    -> os.environ.get("ADHESOME_TOOL_MMSEQS", "mmseqs")
      <conda>/envs/E/bin/T  (T a known tool)   -> (os.environ.get("ADHESOME_TOOL_T") or os.path.join(CB, "envs/E/bin/T"))
      <conda>/REST                             -> os.path.join(CB, "REST")
      <repo>/REST                              -> os.path.join(<REPO expr>, "REST")
    with CB = os.environ.get("ADHESOME_CONDA_BASE") or os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"]))
    (behaviour on this machine is unchanged: the same binaries of the same environments are used)
  .py string that EMBEDS a path (shell command)    <conda> -> ${ADHESOME_CONDA_BASE:-$(conda info --base)}
                                                   (braces doubled inside f-strings)
  .py comments and triple-quoted strings, .md      documentation rule: `source "$(conda info --base)/etc/profile.d/
                                                   conda.sh"`, <conda> -> $(conda info --base), mmseqs ->
                                                   $ADHESOME_TOOL_MMSEQS, `cd <repo>` -> `cd <REPO>`
  .sh                                              <conda>/bin/conda -> ${ADHESOME_CONDA_BASE:+$ADHESOME_CONDA_BASE/bin/}conda
                                                   <conda>/envs/E/bin/T -> ${ADHESOME_TOOL_T:-<conda'>/envs/E/bin/T}
                                                   <conda> -> ${ADHESOME_CONDA_BASE:-$(conda info --base)} (quoted
                                                   when outside double quotes); /home/berg/bin/mmseqs ->
                                                   ${ADHESOME_TOOL_MMSEQS:-mmseqs}; <repo> -> $REPO or
                                                   $(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
  keep-as-record (never rewritten): `prefix:` lines of conda lock exports, VERSIONS.txt, *.log, the machine
  example config/paths.local.yml.example and the provenance documents in envs/ and docs/ written for the record.
Idempotent: a second run finds nothing to change.
"""
from __future__ import annotations

import argparse
import difflib
import fnmatch
import io
import os
import re
import sys
import tokenize
from pathlib import Path

HERE = Path(__file__).resolve()
REPO_DEFAULT = HERE.parents[2]
sys.path.insert(0, str(REPO_DEFAULT / "workflow" / "lib"))
from driver_guard import lock_status  # noqa: E402

CONDA = "/home/berg/anaconda3"
MMSEQS_GPU = "/home/berg/bin/mmseqs"
REPO_ABS = "/media/berg/ba5636bc-c880-4dcb-99bf-7ff8711e8633/taenia-solium-adhesome-v2"
ABS_RE = re.compile(r"/home/berg|/media/berg")
KNOWN_TOOLS = {"mmseqs", "minimap2", "samtools", "cafe5", "aria2c", "blastp", "makeblastdb"}
DRIVER_DIRS = ("workflow/03_search/", "workflow/04_loci/", "workflow/07_run/")
NEXT_DIRS = ("workflow/03_search_next/", "workflow/04_loci_next/")
OTHER_TEAM = ("06_expression", "08_adhesome", "09_orthology", "10_antigen_family", "11_integration", "12_reads",
              "13_xspecies_expression", "14_host_interface")
NO_TEAM_MODULES = ("00_env", "01_data", "02_library", "05_domains")
MINE = ("config/paths", "workflow/lib/", "workflow/run_all.sh", "workflow/stages.tsv", "workflow/README.md", "Makefile",
        "envs/", "docs/DEPOSIT_PLAN.md", "docs/REPRODUCE.md", "workflow/repo_tools/rewrite_abs_paths.py",
        "workflow/repo_tools/deposit_manifest.py", "workflow/repo_tools/sync_envs.py", "tests/v2/test_repo_")
SCAN_DIRS = ("workflow", "config", "tests", "envs")
SKIP_DIR_NAMES = {"__pycache__", ".git", "data", "results", "reviews", ".pytest_cache"}
TEXT_SUFFIXES = {".py", ".sh", ".md", ".R", ".r", ".txt", ".yml", ".yaml", ".tsv", ".json", ".example", ".cfg",
                 ".toml", ".ini", ""}
CB_PY = 'os.environ.get("ADHESOME_CONDA_BASE") or os.path.dirname(os.path.dirname(os.environ["CONDA_EXE"]))'
CB_SH = "${ADHESOME_CONDA_BASE:-$(conda info --base)}"


# ----------------------------------------------------------------------------------------------- scope
def iter_files(root: Path):
    for top in sorted(p for p in root.iterdir() if p.is_file()):
        yield top
    for d in SCAN_DIRS:
        base = root / d
        if not base.is_dir():
            continue
        for dirpath, dirnames, filenames in os.walk(base):
            dirnames[:] = sorted(x for x in dirnames if x not in SKIP_DIR_NAMES)
            for fn in sorted(filenames):
                yield Path(dirpath) / fn


def is_text_candidate(p: Path) -> bool:
    if p.suffix == ".log" or p.name.endswith((".pyc", ".gz")):
        return False
    if p.suffix not in TEXT_SUFFIXES:
        return False
    try:
        if p.stat().st_size > 5_000_000:
            return False
        head = p.read_bytes()[:4096]
    except OSError:
        return False
    return b"\0" not in head


def owner_of(rel: str) -> str:
    if rel.startswith(MINE):
        return "mine"
    if rel.startswith(DRIVER_DIRS):
        return "driver-protected (03/04/07)"
    if rel.startswith(NEXT_DIRS):
        return "_next copy"
    m = re.match(r"workflow/(\d\d_[^/]+)/", rel)
    if m:
        if m.group(1) in OTHER_TEAM:
            return "other team"
        return "module, read by other teams (00/01/02/05)"
    if rel.startswith("workflow/repo_tools/") or rel.startswith("tests/v2/") or rel in ("pytest.ini", "conftest.py"):
        return "teammate (repo tools/tests)"
    if re.match(r"tests/(test_[^/]+\.py|conftest\.py)$", rel):
        return "legacy 2024 (tests/, teammate)"
    return "other"


def module_of(rel: str) -> str:
    m = re.match(r"workflow/([^/]+)/", rel)
    if m:
        return m.group(1)
    return rel.split("/")[0] if "/" in rel else "(top level)"


def is_record_file(rel: str) -> bool:
    """Whole files that are records or pattern definitions (never rewritten)."""
    # config/paths.local.yml: the git-ignored machine configuration itself (added 2026-12-12)
    return (rel in ("config/paths.local.yml.example", "config/paths.local.yml", "workflow/repo_tools/rewrite_abs_paths.py")
            or rel.startswith(("envs/", "docs/DEPOSIT_PLAN.md", "tests/v2/test_repo_"))
            or rel.rsplit("/", 1)[-1] == "VERSIONS.txt" or rel.endswith(".log"))


def is_record_line(rel: str, line: str) -> bool:
    name = rel.rsplit("/", 1)[-1]
    if name == "VERSIONS.txt" or rel.endswith(".log"):
        return True
    if name.endswith(".lock.yml") and line.lstrip().startswith("prefix:"):
        return True
    if rel in ("config/paths.local.yml.example", "config/paths.local.yml") or rel.startswith(("envs/", "docs/DEPOSIT_PLAN.md")):
        return True  # machine example / machine configuration (git-ignored) / provenance records written on purpose
    if rel == "workflow/repo_tools/rewrite_abs_paths.py" or rel.startswith("tests/v2/test_repo_"):
        return True  # the patterns themselves (this tool and its tests)
    return False


def kind_of(rel: str, line: str, in_doc: bool) -> str:
    if is_record_line(rel, line):
        return "log or recorded provenance (keep)"
    if in_doc:
        return "documentation example"
    if "/etc/profile.d/conda.sh" in line or re.search(r"anaconda3/bin/conda\b", line) \
            or re.search(r"anaconda3/envs/[^/\"' ]+/bin\b(?!/)", line) or re.search(r"anaconda3/envs/[^/\"' ]+[\"']", line) \
            or re.search(r"anaconda3/envs[\"'\s]*$", line) or re.search(r"anaconda3/envs/[^/]+/conda-meta", line):
        return "conda activation"
    if re.search(r"/bin/[A-Za-z0-9_.+-]+", line) or MMSEQS_GPU in line:
        return "tool binary"
    if REPO_ABS in line:
        return "repo-root path"
    return "external data or software dir"


def action_of(owner: str, kind: str) -> str:
    if kind.startswith("log or recorded"):
        return "keep-as-record"
    if owner.startswith("driver-protected"):
        return "rewrite-after-driver"
    if owner in ("_next copy", "mine"):
        return "rewrite-now"
    return "rewrite-after-teams-finish"


def plan_group(owner: str) -> str:
    if owner.startswith("driver-protected"):
        return "apply-after-driver"
    if owner == "_next copy":
        return "_next copies (owner applies)"
    if owner == "mine":
        return "applied-now"
    return "apply-after-teams-finish"


# ------------------------------------------------------------------------------------------- rewrites
def doc_rule(text: str, rel: str) -> str:
    text = re.sub(r"source\s+" + re.escape(CONDA) + r"/etc/profile\.d/conda\.sh",
                  'source "$(conda info --base)/etc/profile.d/conda.sh"', text)
    text = text.replace(CONDA + "/bin/conda", "conda")
    text = text.replace(CONDA, "$(conda info --base)")
    text = text.replace(MMSEQS_GPU, "$ADHESOME_TOOL_MMSEQS")
    text = text.replace(REPO_ABS, "<REPO>")
    return text


def _repo_expr_py(rel: str, src: str) -> str:
    for var in ("REPO", "REPO_ROOT", "ROOT"):
        if re.search(rf"^{var}\s*=", src, re.M):
            return f"str({var})"
    depth = len(Path(rel).parts) - 1
    return f'os.path.dirname(os.path.abspath(__file__)) + "/.." * {depth}' if depth else \
        "os.path.dirname(os.path.abspath(__file__))"


def py_literal_rule(body: str, rel: str, src: str) -> str | None:
    """Expression replacing a string literal whose whole content is an absolute path (None = no rule)."""
    if body == MMSEQS_GPU:
        return 'os.environ.get("ADHESOME_TOOL_MMSEQS", "mmseqs")'
    if body.startswith(CONDA + "/"):
        rest = body[len(CONDA) + 1:]
        m = re.fullmatch(r"envs/[^/]+/bin/([A-Za-z0-9_.+-]+)", rest)
        if m and m.group(1) in KNOWN_TOOLS:
            t = m.group(1).upper()
            return f'(os.environ.get("ADHESOME_TOOL_{t}") or os.path.join({CB_PY}, "{rest}"))'
        return f'os.path.join({CB_PY}, "{rest}")'
    if body == REPO_ABS:
        return _repo_expr_py(rel, src)
    if body.startswith(REPO_ABS + "/"):
        return f'os.path.join({_repo_expr_py(rel, src)}, "{body[len(REPO_ABS) + 1:]}")'
    return None


def py_embedded_rule(body: str, is_f: bool) -> str:
    cb = CB_SH.replace("{", "{{").replace("}", "}}") if is_f else CB_SH
    mm = "${ADHESOME_TOOL_MMSEQS:-mmseqs}"
    mm = mm.replace("{", "{{").replace("}", "}}") if is_f else mm
    body = body.replace(CONDA, cb).replace(MMSEQS_GPU, mm)
    return body.replace(REPO_ABS, "$REPO")


_STR_RE = re.compile(r"^([A-Za-z]*)('''|\"\"\"|'|\")(.*)\2$", re.S)


def rewrite_py(src: str, rel: str):
    """Return (new_src, set of changed original line numbers, needs_os)."""
    edits = []  # (start(row,col), end(row,col), new_text, line)
    needs_os = False
    try:
        toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    except (tokenize.TokenError, IndentationError, SyntaxError):
        return src, set(), False
    lines0 = src.splitlines(keepends=True)
    offs0 = [0]
    for ln in lines0:
        offs0.append(offs0[-1] + len(ln))
    pos = lambda rc: offs0[rc[0] - 1] + rc[1]  # noqa: E731
    fstart = getattr(tokenize, "FSTRING_START", None)  # Python >= 3.12 tokenizes f-strings into parts
    fend = getattr(tokenize, "FSTRING_END", None)
    fstack = []
    for tok in toks:
        if fstart is not None and tok.type == fstart:
            fstack.append(tok.start)
            continue
        if fend is not None and tok.type == fend:
            st = fstack.pop()
            if not fstack:  # outermost f-string: rewrite its raw source text as one unit
                raw = src[pos(st):pos(tok.end)]
                m = _STR_RE.match(raw)
                if m and ABS_RE.search(raw):
                    prefix, q, body = m.groups()
                    new = prefix + q + py_embedded_rule(body, True) + q
                    if new != raw:
                        edits.append((st, tok.end, new))
            continue
        if fstack:
            continue
        if not ABS_RE.search(tok.string):
            continue
        if tok.type == tokenize.COMMENT:
            new = doc_rule(tok.string, rel)
        elif tok.type == tokenize.STRING:
            m = _STR_RE.match(tok.string)
            if not m:
                continue
            prefix, q, body = m.groups()
            if len(q) == 3:
                new = prefix + q + doc_rule(body, rel) + q
            else:
                expr = None if "f" in prefix.lower() else py_literal_rule(body, rel, src)
                if expr is not None:
                    new = expr
                    needs_os = needs_os or "os." in expr
                else:
                    new = prefix + q + py_embedded_rule(body, "f" in prefix.lower()) + q
        else:
            continue
        if new != tok.string:
            edits.append((tok.start, tok.end, new))
    if not edits:
        return src, set(), False
    lines = src.splitlines(keepends=True)
    offs = [0]
    for ln in lines:
        offs.append(offs[-1] + len(ln))
    out = src
    changed = set()
    for (sr, sc), (er, ec), new in sorted(edits, key=lambda e: e[0], reverse=True):
        a, b = offs[sr - 1] + sc, offs[er - 1] + ec
        out = out[:a] + new + out[b:]
        changed.update(range(sr, er + 1))
    if needs_os and not re.search(r"^import\s+(?:[\w.]+\s*,\s*)*os\b", out, re.M):
        out_lines = out.splitlines(keepends=True)
        idx = next((i for i, ln in enumerate(out_lines)
                    if re.match(r"(import\s|from\s+(?!__future__)\S+\s+import\s)", ln)), None)
        if idx is None:
            idx = next((i + 1 for i, ln in enumerate(out_lines) if ln.startswith("from __future__")), 0)
        out_lines.insert(idx, "import os  # added by rewrite_abs_paths.py (path resolution, R3-02)\n")
        out = "".join(out_lines)
    return out, changed, needs_os


def _inside_dq(line: str, pos: int) -> bool:
    n, i, in_sq = 0, 0, False
    while i < pos:
        c = line[i]
        if c == "\\":
            i += 2
            continue
        if c == "'" and n % 2 == 0:
            in_sq = not in_sq
        elif c == '"' and not in_sq:
            n += 1
        i += 1
    return n % 2 == 1


def rewrite_sh_line(line: str, rel: str, src: str) -> str:
    if line.lstrip().startswith("#"):
        return doc_rule(line, rel)
    has_repo_var = re.search(r"^\s*(export\s+)?REPO=", src, re.M) is not None

    def sub(pattern, repl_fn, s):
        out, last = [], 0
        for m in re.finditer(pattern, s):
            out.append(s[last:m.start()])
            out.append(repl_fn(m, _inside_dq(s, m.start())))
            last = m.end()
        out.append(s[last:])
        return "".join(out)

    q = lambda txt, inside: txt if inside else f'"{txt}"'  # noqa: E731
    line = sub(re.escape(CONDA) + r"/bin/conda\b", lambda m, ins: "${ADHESOME_CONDA_BASE:+$ADHESOME_CONDA_BASE/bin/}conda", line)
    line = sub(re.escape(CONDA) + r"/(envs/[^/\s\"';:]+/bin/([A-Za-z0-9_.+-]+))",
               lambda m, ins: (q("${ADHESOME_TOOL_%s:-%s/%s}" % (m.group(2).upper(), CB_SH, m.group(1)), ins)
                               if m.group(2) in KNOWN_TOOLS else q(CB_SH, ins) + "/" + m.group(1)), line)
    line = sub(re.escape(CONDA) + r"(?![\w-])", lambda m, ins: q(CB_SH, ins), line)
    line = sub(re.escape(MMSEQS_GPU) + r"(?![\w-])", lambda m, ins: "${ADHESOME_TOOL_MMSEQS:-mmseqs}", line)
    depth = len(Path(rel).parts) - 1
    rel_up = "/".join([".."] * depth) or "."
    line = sub(re.escape(REPO_ABS), lambda m, ins: ("${REPO}" if has_repo_var else
               '$(cd "$(dirname "${BASH_SOURCE[0]}")/%s" && pwd)' % rel_up) if ins else
               ('"${REPO}"' if has_repo_var else '"$(cd "$(dirname "${BASH_SOURCE[0]}")/%s" && pwd)"' % rel_up), line)
    return line


def rewrite_text(src: str, rel: str):
    """(new_src, changed line numbers). Lines classified keep-as-record are never touched."""
    suffix = Path(rel).suffix
    if is_record_file(rel):
        return src, set()
    if suffix == ".py":
        new, changed, _ = rewrite_py(src, rel)
        return new, changed
    lines = src.splitlines(keepends=True)
    changed = set()
    for i, ln in enumerate(lines):
        if not ABS_RE.search(ln) or is_record_line(rel, ln):
            continue
        if suffix == ".sh" or (suffix == "" and src.startswith("#!") and "sh" in src.split("\n", 1)[0]):
            new = rewrite_sh_line(ln, rel, src)
        elif suffix in (".md", ".txt", ".yml", ".yaml", ".R", ".r", ".tsv"):
            new = doc_rule(ln, rel) if suffix in (".md", ".txt") or ln.lstrip().startswith("#") else ln
        else:
            new = ln
        if new != ln:
            lines[i] = new
            changed.add(i + 1)
    return "".join(lines), changed


# ------------------------------------------------------------------------------------------- inventory
def py_doc_lines(src: str) -> set[int]:
    """Line numbers covered by comments or triple-quoted strings (documentation inside .py)."""
    out = set()
    try:
        for tok in tokenize.generate_tokens(io.StringIO(src).readline):
            if tok.type == tokenize.COMMENT or (tok.type == tokenize.STRING and re.match(r"^[A-Za-z]*('''|\"\"\")", tok.string)):
                if ABS_RE.search(tok.string):
                    out.update(range(tok.start[0], tok.end[0] + 1))
    except (tokenize.TokenError, IndentationError, SyntaxError):
        pass
    return out


def scan(root: Path, only: list[str] | None):
    rows, files = [], []
    for p in iter_files(root):
        rel = p.relative_to(root).as_posix()
        if only and not any(fnmatch.fnmatch(rel, g) for g in only):
            continue
        if not is_text_candidate(p):
            continue
        try:
            src = p.read_text()
        except (UnicodeDecodeError, OSError):
            continue
        if not ABS_RE.search(src):
            continue
        new, changed = rewrite_text(src, rel)
        files.append((rel, src, new, changed))
        doc = py_doc_lines(src) if p.suffix == ".py" else set()
        new_lines = new.splitlines()
        offset = len(new_lines) - len(src.splitlines())  # an inserted import shifts later lines by 1
        for i, ln in enumerate(src.splitlines(), 1):
            for m in re.finditer(r"(?:/home/berg|/media/berg)[^\s\"'`);,|\]}]*", ln):
                in_doc = p.suffix == ".md" or i in doc or (p.suffix == ".sh" and ln.lstrip().startswith("#"))
                kind = kind_of(rel, ln, in_doc)
                owner = owner_of(rel)
                action = action_of(owner, kind)
                if action == "keep-as-record" or i not in changed:
                    repl = "(unchanged)"
                else:
                    j = i - 1 + offset if offset and i > _first_import_line(new) else i - 1
                    repl = new_lines[j].strip() if 0 <= j < len(new_lines) else "?"
                rows.append(dict(file=rel, line=i, path=m.group(0), kind=kind, module=module_of(rel), owner=owner,
                                 proposed_replacement=repl, action=action, text=ln.strip()[:200]))
    return rows, files


def _first_import_line(new_src: str) -> int:
    for i, ln in enumerate(new_src.splitlines(), 1):
        if ln.startswith("import os  # added by rewrite_abs_paths.py"):
            return i
    return 10 ** 9


def n_changed(src: str, new: str) -> int:
    """Number of original lines replaced (from the unified diff; inserted `import os` lines not counted)."""
    return sum(1 for ln in difflib.unified_diff(src.splitlines(), new.splitlines(), lineterm="", n=0)
               if ln.startswith("-") and not ln.startswith("---"))


def write_tsv(path: Path, rows: list[dict], cols: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")).replace("\t", " ") for c in cols) + "\n")


# ------------------------------------------------------------------------------------------------ main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=REPO_DEFAULT, help="tree to scan/rewrite (default: this repository)")
    ap.add_argument("--only", action="append", default=None, metavar="GLOB",
                    help="restrict to repo-relative paths matching GLOB (repeatable; fnmatch, * matches /)")
    ap.add_argument("--apply", action="store_true", help="rewrite files in place under --root (default: dry run)")
    ap.add_argument("--allow-driver-dirs", action="store_true",
                    help="also rewrite workflow/03_search|04_loci|07_run (refused while the driver lock is held)")
    ap.add_argument("--list-out", type=Path, default=None,
                    help="file list of files that would change / changed (default: <root>/manifests/repo_abs_paths_dryrun_files.txt)")
    ap.add_argument("--inventory", type=Path, default=None, help="write the inventory TSV (all occurrences)")
    ap.add_argument("--plan", type=Path, default=None, help="write the per-file rewrite plan TSV")
    ap.add_argument("--quiet", action="store_true", help="no diffs on stdout")
    a = ap.parse_args(argv)
    root = a.root.resolve()
    rows, files = scan(root, a.only)

    if a.inventory:
        write_tsv(a.inventory, rows, ["file", "line", "path", "kind", "module", "owner", "proposed_replacement",
                                      "action", "text"])
    if a.plan:
        prow = []
        for rel, src, new, changed in files:
            owner = owner_of(rel)
            n_occ = sum(1 for r in rows if r["file"] == rel)
            n_keep = sum(1 for r in rows if r["file"] == rel and r["action"] == "keep-as-record")
            prow.append(dict(file=rel, n_lines_changed=n_changed(src, new), n_occurrences=n_occ, n_keep_as_record=n_keep,
                             import_os_added="yes" if "import os  # added by rewrite_abs_paths.py" in new else "no",
                             owner=owner, group=plan_group(owner) if changed else "nothing to rewrite (records only)"))
        write_tsv(a.plan, prow, ["file", "n_lines_changed", "n_occurrences", "n_keep_as_record", "import_os_added",
                                 "owner", "group"])

    to_change = [(rel, src, new, ch) for rel, src, new, ch in files if new != src]
    if a.apply:
        drv = [rel for rel, *_ in to_change if rel.startswith(DRIVER_DIRS)]
        if drv:
            if not a.allow_driver_dirs:
                print(f"refusing: {len(drv)} file(s) in workflow/03_search|04_loci|07_run (driver-protected); "
                      f"restrict with --only or pass --allow-driver-dirs after the driver has finished", file=sys.stderr)
                return 4
            held, why = lock_status(str(root / "data/search/driver.lock"), str(root / "data/search/driver.pid"))
            if held:
                print(f"refusing: production driver lock is held ({why})", file=sys.stderr)
                return 4
    list_out = a.list_out or (root / "manifests" / "repo_abs_paths_dryrun_files.txt")
    if not a.inventory or a.apply or a.list_out:
        list_out.parent.mkdir(parents=True, exist_ok=True)
        list_out.write_text("".join(f"{rel}\t{n_changed(src, new)}\n" for rel, src, new, _ in to_change))
    for rel, src, new, ch in to_change:
        if not a.quiet:
            sys.stdout.writelines(difflib.unified_diff(src.splitlines(keepends=True), new.splitlines(keepends=True),
                                                       fromfile=f"a/{rel}", tofile=f"b/{rel}"))
        if a.apply:
            p = root / rel
            st = p.stat()
            tmp = p.with_name(p.name + ".rewrite_tmp")
            tmp.write_text(new)
            os.chmod(tmp, st.st_mode & 0o7777)
            os.replace(tmp, p)
    n_lines = sum(n_changed(src, new) for _, src, new, _ in to_change)
    print(f"# {'applied' if a.apply else 'dry run'}: {len(to_change)} file(s), {n_lines} line(s) "
          f"{'changed' if a.apply else 'would change'}; {len(rows)} occurrence(s) in {len(files)} file(s) scanned; "
          f"file list: {list_out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
