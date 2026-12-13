#!/usr/bin/env python3
"""Scripted scan of the REAL cross-module read graph of the v2 workflow (review points S3-03, S3-27; WP2-D).

For every script under workflow/<stage directory>/ (*.py, *.sh, *.R; module tests, __pycache__, workflow/lib and
workflow/repo_tools are not stages and are skipped - workflow/lib/freeze_membership.py is the one exception, it IS the
membership-freeze stage) the scan finds every repository path the script names under results/, data/, manifests/,
config/frozen/, figures/ and tables/, maps each path to the stage that WRITES it (ownership table below + the exact
`outputs` of workflow/stages.tsv), and classifies each cross-stage
reference against workflow/stages.tsv:

  declared            the writing stage is an ancestor of the reading stage (transitive `depends_on`)
  feedback            the writing stage is NOT an ancestor, and the path is declared in the reader's `feedback_inputs`
                      (a pass-2 input from stage 11, or a documented step-level back edge such as 06 <-> 10)
  feedback_undeclared the reader is an ancestor of the writer (a cycle) and the path is not in `feedback_inputs`
  undeclared          neither ancestor nor descendant, not in `feedback_inputs` (a missing `depends_on` entry)
  shared_write        the script WRITES into a path owned by another stage (e.g. 08's step 57 writes section 8 of
                      results/host_interface/SUMMARY.md); reported, not part of the order check

What is seen: Python string literals and f-strings (placeholders -> `{}`), `/`-joins of path constants
(`R / "results" / "x"`), `os.path.join(...)` / `file.path(...)` with literal parts, module-level constants and the
names they are used under (`OUT = REPO / "results/host_interface"; OUT / "x.tsv"`), argparse defaults; shell and R:
path-like tokens on non-comment lines, with simple `VAR=...` substitution in shell. Docstrings and prose strings
(containing whitespace) are ignored. Access is `write` when the line of the use has a write call (to_csv, write_text,
open(..., "w"), savefig, json.dump, write.table, shell `>`), otherwise `read`.
What is NOT seen (limits; say so when quoting the graph): paths built from variables at run time (`ROOT / sub / name`
with `sub` not a literal is recorded only up to the literal prefix), paths passed in by a caller on the command line
(the caller's literal is seen instead), paths read through another module's library (`hilib`, `intlib`, `screenlib`:
attributed to the library's own directory), code imports across modules (recorded separately as kind `code` from
`sys.path` / `spec_from_file_location` / `workflow/<dir>` literals; not an order constraint), tools' own reads.

    python -B workflow/repo_tools/scan_stage_graph.py                  # write manifests/stage_graph_edges.tsv + summary
    python -B workflow/repo_tools/scan_stage_graph.py --check          # exit 1 if the committed table differs from a scan
    python -B workflow/repo_tools/scan_stage_graph.py --summary        # counts only (writes nothing)
    python -B workflow/repo_tools/scan_stage_graph.py --out FILE       # write elsewhere (tests)
The module API (`scan(repo)`, `classify(...)`, `read_stage_table(...)`) is used by tests/v2/test_stage_graph.py.
"""
from __future__ import annotations

import argparse
import ast
import csv
import fnmatch
import io
import re
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT_DEFAULT = "manifests/stage_graph_edges.tsv"
HEADER = ["from_stage", "to_stage", "via_path", "script_line", "kind", "access", "note"]

TOP = ("results", "data", "manifests", "config", "figures", "tables", "workflow")
SKIP_DIRS = {"tests", "__pycache__", "superseded_round0", "inventory"}

# scripts whose stage is not the stage of their directory (first match wins; repository-relative globs)
SCRIPT_STAGE = [
    ("workflow/lib/freeze_membership.py", "10f_membership_freeze"),
    ("workflow/09_orthology/run_round1_screens.sh", "09b_round1_screens"),
    ("workflow/09_orthology/2[0-6]_*", "09b_round1_screens"),
    ("workflow/14_host_interface/3[01]_*", "09b_round1_screens"),   # egg table: run by run_round1_screens.sh
    ("workflow/09_orthology/screenlib.py", "09b_round1_screens"),   # library of the round-1 screens (also used by 13)
]

# who writes what (longest prefix wins; `*` globs allowed); "static" = tracked frozen input, "-" = not a stage
OWNERS = [
    ("results/domains", "05_domains"), ("results/domains/*.clansubset*", "08b_outgroups"),
    ("results/antigen_family", "10_antigen_family"), ("results/expression", "06_expression"),
    ("results/adhesome", "08_adhesome"), ("results/adhesome/outgroups", "08b_outgroups"),
    ("results/orthology", "09_orthology"), ("results/host_interface", "14_host_interface"),
    # round-1 screens (stage 09b) write into results/orthology (run_round1_screens.sh; explicit list)
    ("results/orthology/large_family_share*", "09b_round1_screens"), ("results/orthology/r2_*", "09b_round1_screens"),
    ("results/orthology/superfamily_components*", "09b_round1_screens"),
    ("results/orthology/taeniid_expansion_screen*", "09b_round1_screens"),
    ("results/orthology/taeniid_restricted_secretory*", "09b_round1_screens"),
    ("results/orthology/tsol_gene_annotation_genomewide*", "09b_round1_screens"),
    ("results/orthology/figures/fig_large_family_share*", "09b_round1_screens"),
    ("results/orthology/figures/fig_expansion_screen*", "09b_round1_screens"),
    ("results/host_interface/egg_*", "09b_round1_screens"),
    ("results/integrated", "11_integration"), ("results/integrated/gene_models", "11a_gene_models"),
    ("results/read_based", "12_reads"), ("results/xspecies_expression", "13_xspecies_expression"),
    ("results/structure", "15_structure"), ("results/conservation", "17_conservation"),
    ("results/loci", "07_run"), ("results/assembly_qc", "07_run"),
    ("results/loci_validation", "04_loci_next"),     # canonical again since 2026-12-13 (was moved to results/loci/ for a day)
    ("results/loci_next", "04_loci_next"),
    ("figures", "18_figures"), ("tables", "18_figures"),
    ("config/frozen", "10f_membership_freeze"), ("config/frozen/round0_baseline", "static"),
    ("config", "static"),
    ("data/genomes", "01_data"), ("data/annotation", "01_data"), ("data/proteomes", "01_data"),
    ("data/proteomes/*.validated.tsv", "11_integration"), ("data/pfam", "01_data"), ("data/raw", "01_data"),
    ("data/library", "02_library"), ("data/search", "07_run"), ("data/search/targetdb", "03_search"),
    ("data/search_validation", "03_search_next"), ("data/loci", "07_run"), ("data/loci_next", "04_loci_next"),
    ("data/assembly_qc", "07_run"),
    ("data/interpro", "08_adhesome"), ("data/topology", "08_adhesome"), ("data/outgroups", "08b_outgroups"),
    ("data/orthology", "09_orthology"), ("data/orthology/egg_evidence", "09b_round1_screens"),
    ("data/orthology/mlig_clusters", "08_adhesome"),
    ("data/orthology/membership_inputs", "10_antigen_family"),
    ("data/antigen_family", "10_antigen_family"), ("data/rnaseq", "06_expression"),
    ("data/reads", "12_reads"), ("data/reads_xspecies", "12_reads"),
    ("data/xspecies_expression", "13_xspecies_expression"), ("data/structure", "15_structure"),
    ("data/conservation", "17_conservation"), ("data/gene_models_r2", "11a_gene_models"),
    ("manifests/adhesome_*", "08_adhesome"), ("manifests/orthology_*", "09_orthology"),
    ("manifests/integration_*", "11_integration"), ("manifests/data_*", "01_data"),
    ("manifests/library_*", "02_library"), ("manifests/rnaseq_*", "06_expression"),
    ("manifests/xspecies_*", "13_xspecies_expression"), ("manifests/reads_*", "12_reads"),
    ("manifests/antigen_*", "10_antigen_family"), ("manifests/outgroup_*", "08b_outgroups"),
    ("manifests/search_*", "07_run"),
    ("manifests/stage_graph_edges.tsv", "-"), ("manifests/regeneration_*", "-"),
]
DATA_IGNORE = ("data/demo", "data/analysis", "data/datasets.json", "data/README.md")

WRITE_PY = re.compile(r"\.to_csv\(|write_text\(|write_bytes\(|savefig\(|json\.dump\(|\.to_parquet\(|np\.save|"
                      r"open\([^)]*[\"'][wa]b?[\"']|\.mkdir\(|\.write\(|copyfile|copy2?\(|replace\(|rename\(")
WRITE_SH = re.compile(r"(^|[^<0-9&])>{1,2}\s*\S|\btee\b|\bcp\b|\bmv\b|--out|-o\s|mkdir")
WRITE_R = re.compile(r"write\.table|write\.csv|writeLines|saveRDS|ggsave|\bwr\(|pdf\(|png\(|svg\(|write_tsv")
PATH_TOKEN = re.compile(r"(?<![A-Za-z0-9_.\-/])((?:results|data|manifests|config/frozen|figures|tables)/[A-Za-z0-9_.\-/{}*$]*)")
LOADER = re.compile(r"import family_membership|from family_membership import|family_membership as |lib/family_membership\.py")
LOADER_PATH = "config/frozen/family_membership.tsv"   # what the loader reads (workflow/lib/family_membership.py)
# path registries that are data, not code, but name the inputs of a stage (read as text)
REGISTRY_TABLES = ("workflow/18_figures/inputs.tsv", "workflow/18_figures/numbers_tables.tsv")
CODE_TOKEN = re.compile(r"workflow/(\d\d[a-z]?_[A-Za-z_]+|lib)\b")


# ----------------------------------------------------------------------------------------------- stage table
def read_stage_table(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def split_list(s: str | None) -> list[str]:
    return [x.strip() for x in (s or "").split(";") if x.strip() and x.strip() != "-"]


def parse_feedback(s: str | None) -> list[tuple[str, str, str]]:
    """`path <- writer [steps]; ...` -> [(path, writer, steps)]"""
    out = []
    for item in split_list(s):
        m = re.match(r"^(\S+)\s*<-\s*(\S+)\s*(?:\[(.*)\])?", item)
        if m:
            out.append((m.group(1).rstrip("/"), m.group(2), (m.group(3) or "").strip()))
    return out


def ancestors(rows: list[dict]) -> dict[str, set[str]]:
    deps = {r["stage_id"]: set(split_list(r.get("depends_on"))) for r in rows}
    memo: dict[str, set[str]] = {}

    def anc(s, seen=()):
        if s in memo:
            return memo[s]
        out = set()
        for d in deps.get(s, ()):
            if d in seen:
                continue
            out |= {d} | anc(d, seen + (s,))
        memo[s] = out
        return out
    return {s: anc(s) for s in deps}


# ----------------------------------------------------------------------------------------------- ownership
def _norm(p: str) -> str:
    p = re.sub(r"/+", "/", p.strip().strip("\"'`,;:()"))
    p = re.sub(r"\$\{?[A-Za-z_][A-Za-z0-9_]*\}?", "{}", p)
    while p.endswith("/") or p.endswith("."):
        p = p[:-1]
    return p


def owner_of(path: str, exact: dict[str, str]) -> str | None:
    if path in exact:
        return exact[path]
    if path.startswith(DATA_IGNORE):
        return None
    best, blen = None, -1
    for pat, st in OWNERS:
        if "*" in pat:
            if fnmatch.fnmatch(path, pat) or fnmatch.fnmatch(path, pat + "/*"):
                if len(pat) > blen:
                    best, blen = st, len(pat)
        elif path == pat or path.startswith(pat + "/"):
            if len(pat) > blen:
                best, blen = st, len(pat)
    return best


def stage_of_script(rel: str, dir_stage: list[tuple[str, str]]) -> str | None:
    for pat, st in SCRIPT_STAGE:
        if fnmatch.fnmatch(rel, pat):
            return st
    best, blen = None, -1
    for d, st in dir_stage:
        if rel.startswith(d + "/") and len(d) > blen:
            best, blen = st, len(d)
    return best


# ----------------------------------------------------------------------------------------------- python
class _PyScan(ast.NodeVisitor):
    def __init__(self, src: str):
        self.lines = src.splitlines()
        self.consts: dict[str, str] = {}
        self.refs: list[tuple[str, int, str]] = []   # (path, line, access)
        self.code: list[tuple[str, int]] = []
        self.doc_nodes: set[int] = set()

    # path expression -> string with {} for unknown parts, or None
    def expr_path(self, n) -> str | None:
        if isinstance(n, ast.Constant) and isinstance(n.value, str):
            return n.value
        if isinstance(n, ast.JoinedStr):
            return "".join(v.value if isinstance(v, ast.Constant) else "{}" for v in n.values)
        if isinstance(n, ast.Name):
            return self.consts.get(n.id, "{}")
        if isinstance(n, ast.Attribute):
            return self.consts.get(n.attr, "{}") if n.attr.isupper() else "{}"
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div):
            a, b = self.expr_path(n.left), self.expr_path(n.right)
            return f"{a or '{}'}/{b or '{}'}"
        if isinstance(n, ast.Call):
            fn = n.func.attr if isinstance(n.func, ast.Attribute) else (n.func.id if isinstance(n.func, ast.Name) else "")
            if fn in ("Path", "PurePath", "str") and n.args:
                return self.expr_path(n.args[0])
            if fn == "join" and n.args:
                return "/".join(self.expr_path(a) or "{}" for a in n.args)
        return None

    @staticmethod
    def rooted(p: str | None) -> str | None:
        """`{}/results/x/{}.tsv` -> `results/x/{}.tsv`; None unless the first literal part is a top directory"""
        if not p:
            return None
        parts = [x for x in p.split("/") if x not in ("", ".")]
        i = 0
        while i < len(parts) and parts[i] == "{}":
            i += 1
        if len(parts) - i < 2 or parts[i] not in TOP or parts[i] == "workflow":
            return None
        q = "/".join(parts[i:])
        return None if any(c.isspace() for c in q) else q

    def access(self, line: int) -> str:
        txt = self.lines[line - 1] if 0 < line <= len(self.lines) else ""
        return "write" if WRITE_PY.search(txt) else "read"

    def visit_Module(self, node):
        self._docs(node)
        self.generic_visit(node)

    def _docs(self, node):
        body = getattr(node, "body", [])
        if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant) \
                and isinstance(body[0].value.value, str):
            self.doc_nodes.add(id(body[0].value))

    def visit_FunctionDef(self, node):
        self._docs(node)
        self.generic_visit(node)

    visit_AsyncFunctionDef = visit_FunctionDef
    visit_ClassDef = visit_FunctionDef

    def visit_Assign(self, node):
        p = self.expr_path(node.value)
        rp = self.rooted(p)
        if rp is not None:
            for t in node.targets:
                if isinstance(t, ast.Name):
                    self.consts[t.id] = rp
            self.refs.append((rp, node.lineno, "def"))
        self.generic_visit_children(node, skip_value=rp is not None)

    def generic_visit_children(self, node, skip_value=False):
        for field, value in ast.iter_fields(node):
            if skip_value and field == "value":
                continue
            if isinstance(value, list):
                for v in value:
                    if isinstance(v, ast.AST):
                        self.visit(v)
            elif isinstance(value, ast.AST):
                self.visit(value)

    def _maybe(self, node):
        rp = self.rooted(self.expr_path(node))
        if rp is not None:
            self.refs.append((rp, node.lineno, self.access(node.lineno)))
            return True
        return False

    def visit_BinOp(self, node):
        if isinstance(node.op, ast.Div) and self._maybe(node):
            return
        self.generic_visit(node)

    def visit_Call(self, node):
        fn = node.func.attr if isinstance(node.func, ast.Attribute) else (node.func.id if isinstance(node.func, ast.Name) else "")
        if fn == "join" and node.args and self._maybe(node):
            return
        if fn == "spec_from_file_location" or fn == "insert":
            for a in node.args:
                p = self.expr_path(a) or ""
                for m in CODE_TOKEN.finditer(p.replace("{}/", "workflow/") if p.startswith("{}") else p):
                    self.code.append((f"workflow/{m.group(1)}", node.lineno))
        self.generic_visit(node)

    def visit_Name(self, node):
        if isinstance(node.ctx, ast.Load) and node.id in self.consts:
            self.refs.append((self.consts[node.id], node.lineno, self.access(node.lineno)))

    def visit_Constant(self, node):
        if id(node) in self.doc_nodes or not isinstance(node.value, str):
            return
        s = node.value
        if any(c.isspace() for c in s.strip()):
            return
        rp = self.rooted(s)
        if rp is not None:
            self.refs.append((rp, node.lineno, self.access(node.lineno)))
        for m in CODE_TOKEN.finditer(s):
            self.code.append((f"workflow/{m.group(1)}", node.lineno))

    def visit_JoinedStr(self, node):
        s = self.expr_path(node) or ""
        if not any(c.isspace() for c in s):
            rp = self.rooted(s)
            if rp is not None:
                self.refs.append((rp, node.lineno, self.access(node.lineno)))


def scan_python(text: str):
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return scan_text(text, "py")
    v = _PyScan(text)
    v.visit(tree)
    return v.refs, v.code


# ----------------------------------------------------------------------------------------------- shell / R
def scan_text(text: str, kind: str):
    refs, code, env = [], [], {}
    wre = WRITE_R if kind == "R" else (WRITE_PY if kind == "py" else WRITE_SH)
    for i, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if kind == "sh":
            m = re.match(r"^(?:export\s+|local\s+|readonly\s+)?([A-Za-z_][A-Za-z0-9_]*)=\"?([^\"\s;]*)\"?\s*(?:#.*)?$", s)
            if m:
                env[m.group(1)] = m.group(2)
            for _ in range(3):
                s2 = re.sub(r"\$\{?([A-Za-z_][A-Za-z0-9_]*)\}?", lambda mm: env.get(mm.group(1), mm.group(0)), s)
                if s2 == s:
                    break
                s = s2
            s = re.sub(r"\$\{?(R|ROOT|REPO|HERE|PWD)\}?/", "", s)
            s = s.split(" #", 1)[0]
        elif kind == "R":
            s = s.split(" #", 1)[0]
            s = re.sub(r'file\.path\(\s*root\s*,\s*"', '"', s)
        for m in PATH_TOKEN.finditer(s):
            p = _norm(m.group(1))
            if p.count("/") >= 1:
                if kind == "sh":   # a shell write = the token is the target of >, >>, -o, --out*, -O
                    before = s[:m.start()].rstrip().rstrip("\"'")
                    acc = "write" if re.search(r"(>>?|\s-o|\s-O|--out[A-Za-z_-]*[= ]?)$", before) else "read"
                else:
                    acc = "read" if kind == "tsv" else ("write" if wre.search(line) else "read")
                refs.append((p, i, acc))
        for m in CODE_TOKEN.finditer(s):
            code.append((f"workflow/{m.group(1)}", i))
    return refs, code


# ----------------------------------------------------------------------------------------------- scan
def iter_scripts(repo: Path, rows: list[dict]):
    dirs = sorted({r["directory"] for r in rows if r.get("directory", "").startswith("workflow/")})
    extra = [p.relative_to(repo).as_posix() for p in (repo / "workflow").iterdir()
             if p.is_dir() and re.match(r"\d\d", p.name)]
    for d in sorted(set(dirs) | set(extra)):
        base = repo / d
        if not base.is_dir():
            continue
        for p in sorted(base.rglob("*")):
            if not p.is_file() or p.suffix not in (".py", ".sh", ".R", ".r"):
                continue
            rel = p.relative_to(repo).as_posix()
            if any(part in SKIP_DIRS for part in p.relative_to(repo).parts[:-1]):
                continue
            yield rel, p
    yield "workflow/lib/freeze_membership.py", repo / "workflow/lib/freeze_membership.py"
    for rel in REGISTRY_TABLES:
        if (repo / rel).is_file():
            yield rel, repo / rel


def scan(repo: Path = REPO, stages: Path | None = None) -> tuple[list[dict], dict]:
    stages = stages or repo / "workflow" / "stages.tsv"
    rows = read_stage_table(stages)
    ids = [r["stage_id"] for r in rows]
    dir_stage = [(r["directory"], r["stage_id"]) for r in rows if r.get("directory")]
    # directories without a row get their own name (reported by the test)
    for p in (repo / "workflow").iterdir():
        if p.is_dir() and re.match(r"\d\d", p.name) and not any(d == f"workflow/{p.name}" for d, _ in dir_stage):
            dir_stage.append((f"workflow/{p.name}", p.name))
    exact = {}
    for r in rows:
        for o in split_list(r.get("outputs")):
            exact.setdefault(_norm(o), r["stage_id"])
    anc = ancestors(rows)
    fb = {r["stage_id"]: parse_feedback(r.get("feedback_inputs")) for r in rows}

    raw = []          # (stage, script, line, path, access)
    code_refs = []
    seen = set()
    stats = defaultdict(int)
    for rel, p in iter_scripts(repo, rows):
        if rel in seen:
            continue
        seen.add(rel)
        st = stage_of_script(rel, dir_stage)
        if st is None:
            continue
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        kind = {".py": "py", ".R": "R", ".r": "R", ".tsv": "tsv"}.get(p.suffix, "sh")
        refs, code = scan_python(text) if kind == "py" else scan_text(text, kind)
        if rel != "workflow/lib/freeze_membership.py":
            for i, ln in enumerate(text.splitlines(), 1):
                if LOADER.search(ln) and not ln.lstrip().startswith("#"):
                    refs.append((LOADER_PATH, i, "read"))
                    break
        stats["scripts"] += 1
        per = {}
        for path, line, acc in refs:
            path = _norm(path)
            if not path or path.split("/")[0] not in TOP or path.startswith("workflow"):
                continue
            k = path
            if k not in per:
                per[k] = [line, acc]
            else:
                if acc == "write":
                    per[k][1] = "write"
                if per[k][1] == "def" and acc != "def":
                    per[k][0] = line
                    per[k][1] = acc
        for path, (line, acc) in per.items():
            raw.append((st, rel, line, path, "read" if acc == "def" else acc))
        for target, line in code:
            tst = stage_of_script(target + "/x.py", dir_stage) if not target.endswith("/lib") else None
            if tst and tst != st:
                code_refs.append((st, rel, line, target, tst))
    edges = []
    for st, rel, line, path, acc in raw:
        own = owner_of(path, exact)
        if own is None:
            stats["unmapped_refs"] += 1
            continue
        if own in ("static", "-") or own == st:
            continue
        if "{}" in path.split("/")[1:2]:
            stats["unresolved_refs"] += 1
        if acc == "write":
            kind = "shared_write"
        else:
            kind = classify(st, own, path, anc, fb)
        edges.append(dict(from_stage=own, to_stage=st, via_path=path, script_line=f"{rel}:{line}", kind=kind,
                          access=acc, note="" if own in ids else "writer stage has no row in stages.tsv"))
    for st, rel, line, target, tst in code_refs:
        edges.append(dict(from_stage=tst, to_stage=st, via_path=target, script_line=f"{rel}:{line}", kind="code",
                          access="import", note="code dependency (not an order constraint)"))
    edges.sort(key=lambda e: (e["to_stage"], e["from_stage"], e["via_path"], e["script_line"]))
    # de-duplicate identical (from,to,path,script) rows
    out, k0 = [], set()
    for e in edges:
        k = (e["from_stage"], e["to_stage"], e["via_path"], e["script_line"].rsplit(":", 1)[0], e["kind"])
        if k in k0:
            continue
        k0.add(k)
        out.append(e)
    stats["edges"] = len(out)
    return out, dict(stats)


def classify(reader: str, writer: str, path: str, anc: dict, fb: dict) -> str:
    if writer in anc.get(reader, set()):
        return "declared"
    for fpath, fw, _ in fb.get(reader, []):
        if fw == writer and (path == fpath or path.startswith(fpath + "/") or fnmatch.fnmatch(path, fpath)):
            return "feedback"
    if reader in anc.get(writer, set()):
        return "feedback_undeclared"
    return "undeclared"


def to_tsv(edges: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, HEADER, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(edges)
    return buf.getvalue()


def summary(edges: list[dict], stats: dict) -> str:
    c = defaultdict(int)
    pairs = defaultdict(set)
    for e in edges:
        c[e["kind"]] += 1
        if e["kind"] in ("undeclared", "feedback_undeclared", "feedback"):
            pairs[e["kind"]].add(f"{e['from_stage']}->{e['to_stage']}")
    lines = [f"scripts scanned: {stats.get('scripts', 0)}; cross-stage rows: {len(edges)}; "
             f"refs without a known writer: {stats.get('unmapped_refs', 0)}"]
    lines += [f"  {k}: {v}" for k, v in sorted(c.items())]
    for k in ("feedback", "feedback_undeclared", "undeclared"):
        if pairs[k]:
            lines.append(f"  {k} stage pairs: {', '.join(sorted(pairs[k]))}")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo", type=Path, default=REPO)
    ap.add_argument("--stages", type=Path, default=None)
    ap.add_argument("--out", default=None, help=f"output table (default {OUT_DEFAULT} under --repo)")
    ap.add_argument("--check", action="store_true", help="exit 1 if the table on disk differs from a fresh scan")
    ap.add_argument("--summary", action="store_true", help="print counts only; write nothing")
    a = ap.parse_args(argv)
    edges, stats = scan(a.repo, a.stages)
    txt = to_tsv(edges)
    out = Path(a.out) if a.out else a.repo / OUT_DEFAULT
    print(summary(edges, stats))
    if a.summary:
        return 0
    if a.check:
        cur = out.read_text() if out.exists() else ""
        if cur != txt:
            print(f"{out}: differs from a fresh scan (re-run without --check)", file=sys.stderr)
            return 1
        print(f"{out}: up to date")
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    tmp.write_text(txt)
    tmp.replace(out)
    print(f"wrote {out} ({len(edges)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
