#!/usr/bin/env python
"""Which registry inputs each figure / table / derive script loads (static reading of the scripts), and the gates
that follow from it.

A script "loads" a registry row when a string constant of the script (docstrings excluded) equals the row's name;
calls into the local helper modules (tables/_tablesA.py, tables/_suppB.py, gene_model_draw.py) add the names the
called helper function holds. Derived tables (producer derive/<x>.py) add their `from=` sources transitively, so a
product that loads a derived table also "reads" what the table was computed from.

    python inventory/script_inputs.py                 # product -> inputs, and the read-based set
    python inventory/script_inputs.py --used-by       # registry name -> products (what `used_by` must say)
    python inventory/script_inputs.py --read-based    # products that read results/read_based/ (report gate)

Used by tests/test_infrastructure.py (every read-based product calls figio.require_report("reads_locus")) and by the
registry curation (generated `used_by`).
"""
from __future__ import annotations

import argparse
import ast
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]           # workflow/18_figures
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import figio  # noqa: E402

READ_BASED_PREFIX = "results/read_based/"
HELPERS = ("tables/_tablesA.py", "tables/_suppB.py", "gene_model_draw.py")


def _manifest(name: str, id_col: str) -> dict[str, str]:
    p = figio.figdir() / name
    out: dict[str, str] = {}
    if not p.exists():
        return out
    header = None
    for ln in p.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        f = [x.strip() for x in ln.split("\t")]
        if header is None:
            header = f
            continue
        r = dict(zip(header, f + [""] * (len(header) - len(f))))
        if r.get(id_col) and r.get("script"):
            out[r[id_col]] = r["script"]
    return out


def products() -> dict[str, str]:
    """product id -> script path relative to workflow/18_figures (figures.tsv, tables.tsv)"""
    return {**_manifest("figures.tsv", "figure_id"), **_manifest("tables.tsv", "table_id")}


def _docstring_ids(tree) -> set[int]:
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant):
                out.add(id(first.value))
    return out


def _literals(node, names: set[str], doc: set[int]) -> set[str]:
    return {n.value for n in ast.walk(node) if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and id(n) not in doc and n.value in names}


def helper_functions(names: set[str]) -> dict[str, set[str]]:
    """function name of a helper module -> registry names it holds"""
    out: dict[str, set[str]] = {}
    for h in HELPERS:
        p = figio.figdir() / h
        if not p.exists():
            continue
        tree = ast.parse(p.read_text(encoding="utf-8"))
        doc = _docstring_ids(tree)
        for fn in tree.body:
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                hits = _literals(fn, names, doc)
                if hits:
                    out.setdefault(fn.name, set()).update(hits)
    return out


def script_names(script: Path, names: set[str], helpers: dict[str, set[str]] | None = None) -> set[str]:
    """registry names a script loads (static)"""
    tree = ast.parse(script.read_text(encoding="utf-8"))
    doc = _docstring_ids(tree)
    found = _literals(tree, names, doc)
    for node in ast.walk(tree):
        ident = node.attr if isinstance(node, ast.Attribute) else node.id if isinstance(node, ast.Name) else None
        if ident and helpers and ident in helpers:
            found |= helpers[ident]
    return found


def closure(found: set[str], reg: dict) -> set[str]:
    """add the from= sources of derived tables, transitively"""
    out, stack = set(found), list(found)
    while stack:
        n = stack.pop()
        r = reg.get(n)
        if r and figio.is_derived(r):
            for s in figio.derived_sources(r):
                if s not in out:
                    out.add(s)
                    stack.append(s)
    return out


def scan() -> dict:
    """dict(direct={pid: names}, all={pid: names incl. derived sources}, derive={script: names}, missing=[pid])"""
    reg = figio.registry()
    names = set(reg)
    helpers = helper_functions(names)
    direct, allin, missing = {}, {}, []
    for pid, scr in products().items():
        p = figio.figdir() / scr
        if not p.exists():
            missing.append(pid)
            continue
        direct[pid] = script_names(p, names, helpers)
        allin[pid] = closure(direct[pid], reg)
    derive = {}
    for p in sorted((figio.figdir() / "derive").glob("*.py")):
        derive[f"derive/{p.name}"] = script_names(p, names, helpers)
    return dict(direct=direct, all=allin, derive=derive, missing=missing)


def read_based_rows() -> set[str]:
    return {n for n, r in figio.registry().items() if r["path"].startswith(READ_BASED_PREFIX)}


def read_based_products(sc: dict | None = None) -> dict[str, list[str]]:
    """product id -> the read-based registry rows it reads (directly or through a derived table)"""
    sc = sc or scan()
    rb = read_based_rows()
    return {pid: sorted(ns & rb) for pid, ns in sc["all"].items() if ns & rb}


def used_by(sc: dict | None = None) -> dict[str, list[str]]:
    """registry name -> products that load it directly (sorted like the manifests)"""
    sc = sc or scan()
    out: dict[str, set[str]] = {}
    for pid, ns in sc["direct"].items():
        for n in ns:
            out.setdefault(n, set()).add(pid)
    return {n: sorted(v, key=figio._product_sort_key) for n, v in out.items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--used-by", action="store_true")
    g.add_argument("--read-based", action="store_true")
    a = ap.parse_args(argv)
    sc = scan()
    if a.used_by:
        for n, v in sorted(used_by(sc).items()):
            print(f"{n}\t{','.join(v)}")
    elif a.read_based:
        for pid, rows in sorted(read_based_products(sc).items(), key=lambda kv: figio._product_sort_key(kv[0])):
            print(f"{pid}\t{','.join(rows)}")
    else:
        for pid in sorted(sc["direct"], key=figio._product_sort_key):
            print(f"{pid}\t{','.join(sorted(sc['direct'][pid]))}")
    for pid in sc["missing"]:
        print(f"# {pid}: script not found", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
