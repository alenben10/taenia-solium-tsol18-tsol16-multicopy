"""Shared utilities for the figure-replication Jupyter notebooks.

Each figure notebook reproduces publication figures directly from the repository's
data tables by executing the unmodified production scripts in ``workflow/18_figures/``
inside an isolated shadow repository (via ``FIG_REPO``) whose writable output directories
live under ``notebooks/_output/`` (git-ignored). Running any notebook therefore:

* never overwrites or dirties ``figures/final/``, ``figures/status/``, or
  ``figures/graphical_abstract/``;
* runs the exact same code and inputs used for the manuscript;
* compares the freshly generated ``<FigID>_data.tsv`` against the committed reference
  table in ``figures/final/`` (or ``figures/graphical_abstract/``);
* falls back cleanly with a clear explanation if a deposit-only raw input (such as a
  large GFF3 or genome-wide splice-junction file) is absent on a bare git clone.
"""
from __future__ import annotations

import csv
import io
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from PIL import Image as PILImage

try:
    from IPython.display import Image as IPyImage, display
except ImportError:  # pragma: no cover
    IPyImage = None
    display = None


def find_repo_root(start: Path | None = None) -> Path:
    """Locate the repository root containing ``workflow/18_figures/figures.tsv``."""
    cur = (start or Path.cwd()).resolve()
    for candidate in (cur, *cur.parents):
        if (candidate / "workflow" / "18_figures" / "figures.tsv").is_file():
            return candidate
    raise FileNotFoundError(
        "Could not locate repository root (expected workflow/18_figures/figures.tsv)."
    )


REPO = find_repo_root()
FIG_SCRIPTS_DIR = REPO / "workflow" / "18_figures"
NB_OUTPUT_ROOT = REPO / "notebooks" / "_output"


def _read_tsv_records(path: Path) -> list[dict[str, str]]:
    lines = [
        ln for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    return list(csv.DictReader(lines, delimiter="\t"))


def load_manifests() -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    """Return ``(figures_by_id, inputs_by_name)`` from ``workflow/18_figures/``."""
    figs: dict[str, dict[str, str]] = {}
    for name in ("figures.tsv", "extras.tsv"):
        p = FIG_SCRIPTS_DIR / name
        if p.exists():
            for row in _read_tsv_records(p):
                fid = (row.get("figure_id") or "").strip()
                if fid:
                    row["_manifest"] = name
                    figs[fid] = row
    inputs = {
        row["name"].strip(): row
        for row in _read_tsv_records(FIG_SCRIPTS_DIR / "inputs.tsv")
        if (row.get("name") or "").strip()
    }
    return figs, inputs


def load_key_numbers(keys: Iterable[str] | None = None) -> pd.DataFrame:
    """Load key manuscript numbers from ``results/integrated/key_numbers.tsv``."""
    df = pd.read_csv(REPO / "results" / "integrated" / "key_numbers.tsv", sep="\t")
    if keys is not None:
        key_list = list(keys)
        sub = df[df["name"].isin(key_list)].copy()
        sub["_ord"] = sub["name"].map({k: i for i, k in enumerate(key_list)})
        sub = sub.sort_values("_ord").drop(columns="_ord").reset_index(drop=True)
        return sub
    return df


def inspect_figure_inputs(fig_id: str) -> pd.DataFrame:
    """Return a summary DataFrame of all registered inputs for ``fig_id``."""
    figs, inputs = load_manifests()
    if fig_id not in figs:
        raise KeyError(f"Unknown figure_id: {fig_id!r}")
    rows = []
    for inp_name in [x.strip() for x in figs[fig_id]["inputs"].split(",") if x.strip()]:
        meta = inputs.get(inp_name, {})
        rel_path = meta.get("path", "")
        full_path = REPO / rel_path if rel_path else None
        exists = bool(full_path and full_path.exists())
        size_kb = round(full_path.stat().st_size / 1024.0, 1) if exists and full_path.is_file() else None
        rows.append(
            {
                "input_name": inp_name,
                "path": rel_path,
                "kind": meta.get("kind", ""),
                "present": exists,
                "size_kb": size_kb,
            }
        )
    return pd.DataFrame(rows)


def _prepare_shadow_repo(output_root: Path | None = None) -> tuple[Path, Path]:
    """Create a lightweight shadow repository pointing read-only inputs to ``REPO``
    and writable figure output directories to ``notebooks/_output/``.
    """
    out_root = (output_root or NB_OUTPUT_ROOT).resolve()
    shadow = out_root / "_shadow_repo"
    shadow.mkdir(parents=True, exist_ok=True)

    # Top-level read-only symlinks
    for name in ("config", "data", "manifests", "results", "tables", "workflow", "reviews"):
        src = REPO / name
        dst = shadow / name
        if src.exists() and not dst.exists() and not dst.is_symlink():
            dst.symlink_to(src)

    # Figures directory: read-only metadata/derived symlinks + writable output dirs
    fig_dir = shadow / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    for name in ("FIGURE_SET_FINAL.tsv", "data", "derived", "legends", "plan", "style", "review", "QA_LOG.md"):
        src = REPO / "figures" / name
        dst = fig_dir / name
        if src.exists() and not dst.exists() and not dst.is_symlink():
            dst.symlink_to(src)

    for sub in ("final", "draft", "status", "superseded", "graphical_abstract"):
        target = out_root / sub
        target.mkdir(parents=True, exist_ok=True)
        link = fig_dir / sub
        if not link.exists() and not link.is_symlink():
            link.symlink_to(target)

    return shadow, out_root


def _reference_dir(fig_id: str) -> Path:
    if fig_id == "GraphicalAbstract":
        return REPO / "figures" / "graphical_abstract"
    return REPO / "figures" / "final"


def _compare_data_tables(new_tsv: Path, ref_tsv: Path) -> dict[str, object]:
    """Compare freshly generated ``<FigID>_data.tsv`` against the committed reference."""
    if not new_tsv.exists() or not ref_tsv.exists():
        return {"compared": False, "exact_match": False, "detail": "data table missing"}
    new_bytes = new_tsv.read_bytes()
    ref_bytes = ref_tsv.read_bytes()
    if new_bytes == ref_bytes:
        df = pd.read_csv(new_tsv, sep="\t", low_memory=False)
        return {
            "compared": True,
            "exact_match": True,
            "byte_identical": True,
            "rows": len(df),
            "cols": len(df.columns),
            "detail": f"byte-identical ({len(df)} rows x {len(df.columns)} cols)",
        }

    df_new = pd.read_csv(new_tsv, sep="\t", low_memory=False)
    df_ref = pd.read_csv(ref_tsv, sep="\t", low_memory=False)
    same_shape = df_new.shape == df_ref.shape and list(df_new.columns) == list(df_ref.columns)
    max_num_diff = 0.0
    mismatched_cols: list[str] = []
    if same_shape:
        for col in df_new.columns:
            a, b = df_new[col], df_ref[col]
            if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
                av = a.to_numpy(dtype=float)
                bv = b.to_numpy(dtype=float)
                both_nan = np.isnan(av) & np.isnan(bv)
                close = both_nan | np.isclose(av, bv, rtol=1e-9, atol=1e-12, equal_nan=True)
                if not np.all(close):
                    mismatched_cols.append(col)
                valid = ~both_nan & np.isfinite(av) & np.isfinite(bv)
                if np.any(valid):
                    max_num_diff = max(max_num_diff, float(np.max(np.abs(av[valid] - bv[valid]))))
            else:
                if not a.fillna("").astype(str).equals(b.fillna("").astype(str)):
                    mismatched_cols.append(col)
    exact = same_shape and not mismatched_cols
    detail = (
        f"numerically identical ({len(df_new)} rows x {len(df_new.columns)} cols; max abs diff {max_num_diff:.2e})"
        if exact
        else f"shape new={df_new.shape} vs ref={df_ref.shape}; differing cols={mismatched_cols[:5]}"
    )
    return {
        "compared": True,
        "exact_match": exact,
        "byte_identical": False,
        "rows": len(df_new),
        "cols": len(df_new.columns),
        "detail": detail,
    }


def resolve_figure_python() -> str:
    """Select the Python interpreter used to execute ``workflow/18_figures/`` scripts.

    The production scripts require Matplotlib >= 3.11 (as pinned in ``envs/adhesome.yml``).
    When a notebook runs in a different Jupyter kernel (e.g. conda ``base``), this helper
    automatically locates the ``adhesome`` conda environment if available.
    """
    override = os.environ.get("ADHESOME_FIGURE_PYTHON", "").strip()
    if override and Path(override).is_file():
        return override

    try:
        import matplotlib
        parts = tuple(int(p) for p in matplotlib.__version__.split(".")[:2])
        if parts >= (3, 11):
            return sys.executable
    except Exception:
        pass

    candidates: list[Path] = []
    conda_base = os.environ.get("ADHESOME_CONDA_BASE", "").strip()
    if conda_base:
        candidates.append(Path(conda_base) / "envs" / "adhesome" / "bin" / "python")
    exe_path = Path(sys.executable).resolve()
    candidates.append(exe_path.parents[1] / "envs" / "adhesome" / "bin" / "python")
    if len(exe_path.parents) > 3:
        candidates.append(exe_path.parents[3] / "envs" / "adhesome" / "bin" / "python")
    conda_exe = shutil.which("conda")
    if conda_exe:
        try:
            base = subprocess.check_output(
                [conda_exe, "info", "--base"], text=True, stderr=subprocess.DEVNULL
            ).strip()
            if base:
                candidates.append(Path(base) / "envs" / "adhesome" / "bin" / "python")
        except Exception:
            pass

    for cand in candidates:
        if cand.is_file():
            return str(cand)
    return sys.executable


def describe_figure_python() -> str:
    """Return a portable, machine-path-free description of the figure Python runtime."""
    exe = Path(resolve_figure_python())
    try:
        out = subprocess.check_output(
            [str(exe), "-c", "import sys, matplotlib; print(f'Python {sys.version.split()[0]}, matplotlib {matplotlib.__version__}')"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except Exception:
        out = "Python"
    parts = exe.parts
    if "envs" in parts:
        idx = parts.index("envs")
        if idx + 1 < len(parts):
            return f"{out} (conda env: {parts[idx + 1]})"
    return out


def _display_png(png_path: Path, max_width_px: int = 1350) -> None:
    """Display a crisp, notebook-sized PNG inline (keeps saved notebooks compact)."""
    if display is None or IPyImage is None:
        return
    with PILImage.open(png_path) as im:
        if im.width > max_width_px:
            new_h = max(1, round(im.height * (max_width_px / im.width)))
            im = im.resize((max_width_px, new_h), PILImage.Resampling.LANCZOS)
        buf = io.BytesIO()
        im.save(buf, format="PNG", optimize=True)
        display(IPyImage(data=buf.getvalue()))


def replicate_figure(
    fig_id: str,
    *,
    show: bool = True,
    max_width_px: int = 1350,
    allow_draft_fallback: bool = True,
) -> dict[str, object]:
    """Replicate ``fig_id`` by executing its exact script in ``workflow/18_figures/``.

    Outputs are written into ``notebooks/_output/`` via an isolated ``FIG_REPO`` shadow
    directory so committed files under ``figures/`` are never modified.
    """
    figs, _inputs = load_manifests()
    if fig_id not in figs:
        raise KeyError(f"Unknown figure_id: {fig_id!r}")

    script_name = figs[fig_id]["script"]
    script_path = FIG_SCRIPTS_DIR / script_name
    inputs_df = inspect_figure_inputs(fig_id)
    missing = inputs_df[~inputs_df["present"]]

    ref_dir = _reference_dir(fig_id)
    ref_png = ref_dir / f"{fig_id}.png"
    ref_tsv = ref_dir / f"{fig_id}_data.tsv"

    if len(missing) > 0:
        missing_paths = missing["path"].tolist()
        print(
            f"[fallback] {fig_id}: {len(missing)} deposit-only raw input(s) absent in this checkout:\n  - "
            + "\n  - ".join(missing_paths)
        )
        print(
            f"Showing committed reference figure ({ref_png.relative_to(REPO)}) and "
            f"plotted data ({ref_tsv.relative_to(REPO)}). Download the deposit files "
            f"(see docs/DEPOSIT_PLAN.md) to re-render from raw inputs."
        )
        if show and ref_png.exists():
            _display_png(ref_png, max_width_px=max_width_px)
        data_df = pd.read_csv(ref_tsv, sep="\t", low_memory=False) if ref_tsv.exists() else pd.DataFrame()
        return {
            "fig_id": fig_id,
            "script": str(script_path.relative_to(REPO)),
            "replicated_live": False,
            "png_path": ref_png,
            "data_tsv": ref_tsv,
            "data": data_df,
            "comparison": {"compared": False, "exact_match": None, "detail": "deposit inputs absent"},
        }

    shadow, out_root = _prepare_shadow_repo()
    env = os.environ.copy()
    env.update(
        {
            "FIG_REPO": str(shadow),
            "PYTHONPATH": str(FIG_SCRIPTS_DIR),
            "PYTHONDONTWRITEBYTECODE": "1",
            "MPLBACKEND": "Agg",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "CUDA_VISIBLE_DEVICES": "",
            "FIG_DRAFT": "0",
        }
    )

    fig_python = resolve_figure_python()
    t0 = time.perf_counter()
    proc = subprocess.run(
        [fig_python, "-B", str(script_path)],
        cwd=str(shadow),
        env=env,
        capture_output=True,
        text=True,
    )
    used_draft = False
    if proc.returncode == 4 and allow_draft_fallback:
        # Exit 4 = STALE mtime (can occur on a fresh git clone whose checkout mtimes differ)
        env["FIG_DRAFT"] = "1"
        used_draft = True
        proc = subprocess.run(
            [fig_python, "-B", str(script_path)],
            cwd=str(shadow),
            env=env,
            capture_output=True,
            text=True,
        )
    elapsed = time.perf_counter() - t0

    if proc.returncode != 0:
        raise RuntimeError(
            f"Figure script {script_name} failed (exit {proc.returncode}).\n"
            f"STDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )

    if fig_id == "GraphicalAbstract":
        out_dir = out_root / "graphical_abstract"
    else:
        out_dir = out_root / ("draft" if used_draft else "final")

    new_png = out_dir / f"{fig_id}.png"
    new_tsv = out_dir / f"{fig_id}_data.tsv"
    if not new_png.exists():
        # Fall back to the other directory if the script marked itself draft
        alt_dir = out_root / ("final" if used_draft else "draft")
        if (alt_dir / f"{fig_id}.png").exists():
            out_dir = alt_dir
            new_png = out_dir / f"{fig_id}.png"
            new_tsv = out_dir / f"{fig_id}_data.tsv"
        else:
            raise FileNotFoundError(f"Expected rendered PNG at {new_png}, not found.")

    cmp = _compare_data_tables(new_tsv, ref_tsv)
    mode_tag = "draft-mtime" if used_draft else "strict"
    print(
        f"Replicated {fig_id} via workflow/18_figures/{script_name} "
        f"in {elapsed:.1f} s ({mode_tag}) -> {new_png.relative_to(REPO)}"
    )
    print(f"Data verification vs {ref_tsv.relative_to(REPO)}: {cmp['detail']}")

    if show:
        _display_png(new_png, max_width_px=max_width_px)

    data_df = pd.read_csv(new_tsv, sep="\t", low_memory=False) if new_tsv.exists() else pd.DataFrame()
    return {
        "fig_id": fig_id,
        "script": str(script_path.relative_to(REPO)),
        "replicated_live": True,
        "elapsed_s": round(elapsed, 2),
        "png_path": new_png,
        "data_tsv": new_tsv,
        "data": data_df,
        "comparison": cmp,
    }


def clean_output_dir() -> None:
    """Remove temporary rendered outputs under ``notebooks/_output/``."""
    if NB_OUTPUT_ROOT.exists():
        shutil.rmtree(NB_OUTPUT_ROOT)
