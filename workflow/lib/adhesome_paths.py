#!/usr/bin/env python3
"""Path and tool resolution for the v2 workflow (review point R3-02; config/paths.README.md).

Resolution order for a key KEY (flat keys of config/paths.yml):
    1. environment variable ADHESOME_<KEY.upper()>
    2. config/paths.local.yml (git-ignored, optional)
    3. config/paths.yml
    4. tool_* keys only: PATH lookup of the executable (shutil.which)
Relative values are resolved against the repository root. There is no machine default anywhere.

Library use (stdlib only; PyYAML is used when importable, else a minimal flat `key: value` parser):
    import sys; sys.path.insert(0, str(REPO / "workflow" / "lib")); import adhesome_paths as ap
    ap.repo_root(); ap.get("results_root"); ap.tool("samtools"); ap.require("interproscan_dir")
CLI:
    python workflow/lib/adhesome_paths.py --print [KEY]   # resolved value(s)
    python workflow/lib/adhesome_paths.py --check         # every key: source, value, exists, tool version
    python workflow/lib/adhesome_paths.py --export-sh     # `export ADHESOME_...=...` lines (workflow/lib/paths.sh)
"""
from __future__ import annotations

import argparse
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

ENV_PREFIX = "ADHESOME_"
# keys whose null value means "look up this executable on PATH"
TOOL_EXE = {
    "tool_mmseqs": "mmseqs",
    "tool_minimap2": "minimap2",
    "tool_samtools": "samtools",
    "tool_cafe5": "cafe5",
    "tool_aria2c": "aria2c",
    "tool_blastp": "blastp",
    "tool_makeblastdb": "makeblastdb",
}
# version command per tool (argv after the executable); output: first non-empty line
TOOL_VERSION_ARGS = {
    "mmseqs": ["version"],
    "minimap2": ["--version"],
    "samtools": ["--version"],
    "cafe5": ["--version"],
    "aria2c": ["--version"],
    "blastp": ["-version"],
    "makeblastdb": ["-version"],
}
# keys that are names, not paths (never resolved against the repository root)
NAME_KEY_PREFIXES = ("env_",)


class PathKeyError(KeyError):
    """A required key is unset (null everywhere and, for tools, not on PATH)."""

    def __str__(self) -> str:  # KeyError quotes its argument; keep the message readable
        return str(self.args[0]) if self.args else ""


def repo_root(start: Path | None = None) -> Path:
    """Repository root: the first ancestor of `start` (default: this file) holding config/paths.yml and workflow/."""
    here = Path(start).resolve() if start else Path(__file__).resolve()
    if here.is_file():
        here = here.parent
    for cand in (here, *here.parents):
        if (cand / "config" / "paths.yml").is_file() and (cand / "workflow").is_dir():
            return cand
    raise FileNotFoundError(f"no repository root (config/paths.yml + workflow/) above {here}")


def env_var(key: str) -> str:
    return ENV_PREFIX + re.sub(r"[^A-Za-z0-9]", "_", key).upper()


def _scalar(text: str):
    t = text.strip()
    if t == "" or t in ("null", "~", "Null", "NULL"):
        return None
    if len(t) >= 2 and t[0] == t[-1] and t[0] in "\"'":
        return t[1:-1]
    if t in ("true", "True"):
        return True
    if t in ("false", "False"):
        return False
    return t


def parse_flat_yaml(text: str) -> dict:
    """Minimal parser for flat `key: value` YAML (comments, blank lines, quoted strings, null)."""
    out: dict = {}
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.rstrip()
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if line[0].isspace():
            raise ValueError(f"line {n}: nested YAML is not supported in paths files: {raw!r}")
        m = re.match(r"^([A-Za-z0-9_.-]+)\s*:\s*(.*)$", line)
        if not m:
            raise ValueError(f"line {n}: expected `key: value`: {raw!r}")
        val = m.group(2)
        if val[:1] in ("'", '"'):
            end = val.find(val[0], 1)
            if end < 0:
                raise ValueError(f"line {n}: unterminated quoted value: {raw!r}")
            rest = val[end + 1:].strip()
            if rest and not rest.startswith("#"):
                raise ValueError(f"line {n}: text after quoted value: {raw!r}")
            out[m.group(1)] = val[1:end]
            continue
        val = re.sub(r"\s+#.*$", "", val)
        out[m.group(1)] = _scalar(val)
    return out


def load_yaml(path: Path) -> dict:
    text = Path(path).read_text()
    try:
        import yaml  # type: ignore

        data = yaml.safe_load(text) or {}
        if not isinstance(data, dict) or any(isinstance(v, (dict, list)) for v in data.values()):
            raise ValueError(f"{path}: paths files must be flat `key: value` mappings")
        return {str(k): (None if v is None else (v if isinstance(v, bool) else str(v))) for k, v in data.items()}
    except ImportError:
        return parse_flat_yaml(text)


class Paths:
    def __init__(self, root: Path | None = None, environ: dict | None = None):
        self.root = Path(root).resolve() if root else repo_root()
        self.environ = os.environ if environ is None else environ
        self.base = load_yaml(self.root / "config" / "paths.yml")
        local = self.root / "config" / "paths.local.yml"
        self.local = load_yaml(local) if local.is_file() else {}

    def keys(self) -> list[str]:
        ks = list(self.base)
        ks += [k for k in self.local if k not in ks]
        return ks

    def lookup(self, key: str):
        """(value, source) with relative paths resolved; source in env|local|config|PATH|missing."""
        ev = env_var(key)
        if self.environ.get(ev):
            val, src = self.environ[ev], "env"
        elif self.local.get(key) is not None:
            val, src = self.local[key], "local"
        elif self.base.get(key) is not None:
            val, src = self.base[key], "config"
        else:
            val, src = None, "missing"
        if val is not None and not isinstance(val, bool) and not key.startswith(NAME_KEY_PREFIXES):
            val = str(val)
            if key in TOOL_EXE and "/" not in val:
                found = shutil.which(val, path=self.environ.get("PATH"))
                val = found or val
            elif not os.path.isabs(os.path.expanduser(val)):
                val = str(self.root / val)
            else:
                val = os.path.expanduser(val)
        if val is None and key in TOOL_EXE:
            found = shutil.which(TOOL_EXE[key], path=self.environ.get("PATH"))
            if found:
                val, src = found, "PATH"
        return val, src

    def get(self, key: str, default=None):
        if key not in self.base and key not in self.local and not self.environ.get(env_var(key)):
            if key in TOOL_EXE:
                return self.lookup(key)[0] or default
            raise PathKeyError(f"unknown path key {key!r} (not in config/paths.yml)")
        val, _ = self.lookup(key)
        return default if val is None else val

    def require(self, *keys: str) -> list:
        vals, missing = [], []
        for k in keys:
            v = self.get(k)
            if v is None:
                missing.append(k)
            vals.append(v)
        if missing:
            msg = "; ".join(
                f"path key {k!r} is not set: export {env_var(k)}=... or set `{k}:` in config/paths.local.yml"
                + (f" (or put `{TOOL_EXE[k]}` on PATH)" if k in TOOL_EXE else "")
                for k in missing)
            raise PathKeyError(msg)
        return vals

    def tool(self, name: str, required: bool = True):
        key = name if name.startswith("tool_") else "tool_" + name
        if key not in TOOL_EXE and key not in self.base:
            raise PathKeyError(f"unknown tool {name!r}; known: {', '.join(sorted(TOOL_EXE))}")
        if required:
            return self.require(key)[0]
        return self.get(key)

    def env_name(self, logical: str) -> str:
        """Conda env name for a logical env (e.g. 'adhesome-quant' -> value of env_adhesome_quant)."""
        key = "env_" + re.sub(r"[^A-Za-z0-9]", "_", logical)
        val, _ = self.lookup(key)
        return str(val) if val else logical


_DEFAULT: Paths | None = None


def _paths() -> Paths:
    global _DEFAULT
    if _DEFAULT is None:
        _DEFAULT = Paths()
    return _DEFAULT


def get(key: str, default=None):
    return _paths().get(key, default)


def require(*keys: str):
    vals = _paths().require(*keys)
    return vals[0] if len(vals) == 1 else vals


def tool(name: str, required: bool = True):
    return _paths().tool(name, required=required)


def conda_base(required: bool = True):
    """conda installation prefix (S3-23): key conda_base (ADHESOME_CONDA_BASE > config/paths.local.yml > paths.yml),
    else the prefix of $CONDA_EXE (set by `conda activate`), else `conda info --base` of the conda on PATH.
    Unresolved: PathKeyError (required=True) or None. Never reads a hard-coded prefix."""
    val, _ = _paths().lookup("conda_base")
    if not val:
        exe = os.environ.get("CONDA_EXE")
        if exe:
            val = os.path.dirname(os.path.dirname(exe))
    if not val:
        c = shutil.which("conda")
        if c:
            try:
                val = subprocess.run([c, "info", "--base"], capture_output=True, text=True, timeout=60).stdout.strip()
            except Exception:  # noqa: BLE001
                val = None
    if not val and required:
        raise PathKeyError("conda prefix unknown: export ADHESOME_CONDA_BASE=<conda prefix>, set `conda_base:` in "
                           "config/paths.local.yml, or activate conda (CONDA_EXE)")
    return val or None


def env_prefix(logical: str, required: bool = True):
    """<conda base>/envs/<name of env_<logical> in config/paths.yml>, e.g. env_prefix('adhesome-quant')."""
    base = conda_base(required=required)
    return os.path.join(base, "envs", _paths().env_name(logical)) if base else None


def env_bin(logical: str, required: bool = True):
    """bin/ directory of a logical conda environment (see env_prefix)."""
    pre = env_prefix(logical, required=required)
    return os.path.join(pre, "bin") if pre else None


def env_tool(name: str, logical: str) -> str:
    """Executable `name` of a logical environment, resolved WITHOUT raising (safe at import time, S3-23):
    ADHESOME_TOOL_<NAME> > tool_<name> of config/paths.local.yml / paths.yml (explicit values only) >
    <conda base>/envs/<env>/bin/<name> > the bare name (looked up on PATH when it is run)."""
    key = "tool_" + name
    val, src = _paths().lookup(key)
    if val and src in ("env", "local", "config"):
        return str(val)
    b = env_bin(logical, required=False)
    return os.path.join(b, name) if b else name


def tool_version(exe: str, timeout: float = 10.0) -> str:
    name = os.path.basename(exe)
    args = TOOL_VERSION_ARGS.get(name, ["--version"])
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="")  # never touch a GPU from a version query
    try:
        p = subprocess.run([exe, *args], capture_output=True, text=True, timeout=timeout, env=env)
        for line in (p.stdout + "\n" + p.stderr).splitlines():
            if line.strip():
                return line.strip()[:120]
        return f"(no output, rc={p.returncode})"
    except Exception as exc:  # noqa: BLE001
        return f"(version query failed: {type(exc).__name__})"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--print", nargs="?", const="", metavar="KEY", dest="print_key",
                   help="print the resolved value of KEY (or KEY<TAB>value for all keys)")
    g.add_argument("--check", action="store_true", help="table of every key: source, value, exists, tool version")
    g.add_argument("--export-sh", action="store_true", help="bash `export ADHESOME_...` lines for paths.sh")
    ap.add_argument("--root", type=Path, default=None, help="repository root (default: found from this file)")
    a = ap.parse_args(argv)
    P = Paths(a.root)
    if a.print_key is not None:
        if a.print_key:
            try:
                v = P.get(a.print_key)
            except PathKeyError as e:
                print(f"error: {e}", file=sys.stderr)
                return 2
            if v is None:
                print(f"error: path key {a.print_key!r} is not set (export {env_var(a.print_key)}=...)",
                      file=sys.stderr)
                return 1
            print(v)
            return 0
        for k in P.keys() + [k for k in TOOL_EXE if k not in P.keys()]:
            v, _ = P.lookup(k)
            print(f"{k}\t{'' if v is None else v}")
        return 0
    if a.export_sh:
        for k in P.keys() + [k for k in TOOL_EXE if k not in P.keys()]:
            v, _ = P.lookup(k)
            if v is not None:
                print(f"export {env_var(k)}={shlex.quote(str(v))}")
        print(f"export ADHESOME_REPO={shlex.quote(str(P.root))}")
        return 0
    # --check
    print(f"# repository root: {P.root}")
    print(f"# config/paths.local.yml: {'present' if P.local else 'absent'}")
    print("key\tsource\tstatus\tvalue\tversion")
    n_missing = 0
    for k in P.keys() + [k for k in TOOL_EXE if k not in P.keys()]:
        v, src = P.lookup(k)
        ver = ""
        if v is None:
            status = "missing"
            n_missing += 1
        elif k.startswith(NAME_KEY_PREFIXES):
            status = "name"
        else:
            status = "exists" if os.path.exists(str(v)) else "absent"
            if k in TOOL_EXE and status == "exists":
                ver = tool_version(str(v))
        print(f"{k}\t{src}\t{status}\t{'' if v is None else v}\t{ver}")
    print(f"# {n_missing} key(s) unset; set them with ADHESOME_<KEY> or config/paths.local.yml "
          f"(see config/paths.README.md)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
