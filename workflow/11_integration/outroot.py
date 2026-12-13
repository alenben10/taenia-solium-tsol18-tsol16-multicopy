"""Output-root override of workflow/11_integration (review points S3-01 / S3-02; stdlib only).

Every file the module writes has a LOGICAL path relative to the repository root (the path it has in a normal run,
e.g. `results/integrated/key_numbers.tsv`). Without an override the logical path is the actual path, and nothing
changes. With the environment variable ADHESOME_INTEGRATED_OUT=DIR (set by `run_all.sh --outdir DIR`) every write of
the module goes into DIR, with this fixed layout:

    DIR/                                       <- results/integrated/   (everything except gene_models/)
    DIR/_outside/manifests/integration_outputs.tsv, integration_versions.tsv
    DIR/_outside/reviews/round1/response_to_reviewers.tsv, response_status_counts.tsv, response_summary.md
    DIR/_outside/data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv

The gene models (stage 11a, results/integrated/gene_models/, owned by the gene-model sub-module) are an INPUT of the
module in every mode: read from ADHESOME_GENE_MODELS_DIR if set, else from results/integrated/gene_models/ of the
repository (in override mode the sub-module is not run and DIR holds no gene_models/ directory).

DIR must not lie inside the repository's results/, manifests/, reviews/, data/, workflow/ or config/ trees (the
module scans those trees as inputs). Files that the module only READS (manifests/integration_summary_fixes.tsv,
reviews/round1/triage/..., results/<other module>/...) are never redirected.
"""
from __future__ import annotations

import os
from pathlib import Path, PurePosixPath

ENV_OUT = "ADHESOME_INTEGRATED_OUT"
ENV_GENE_MODELS = "ADHESOME_GENE_MODELS_DIR"
REPO = Path(__file__).resolve().parents[2]

INTEGRATED = "results/integrated"
GENE_MODELS = "results/integrated/gene_models"
OUTSIDE = "_outside"
# logical paths of the files the module writes OUTSIDE results/integrated/ (redirected to DIR/_outside/<same path>)
OUTSIDE_OUTPUTS = ("manifests/integration_outputs.tsv", "manifests/integration_versions.tsv",
                   "reviews/round1/response_to_reviewers.tsv", "reviews/round1/response_status_counts.tsv",
                   "reviews/round1/response_summary.md",
                   "data/proteomes/tsol_gb__tsol_wbps.crosswalk.validated.tsv")
FORBIDDEN_PARENTS = ("results", "manifests", "reviews", "data", "workflow", "config")


class OverrideError(ValueError):
    pass


def check_dir(d: Path, repo: Path = REPO) -> Path:
    """resolved override directory; refuses a location the module reads as input (or the default output tree)."""
    d = Path(d).expanduser().resolve()
    repo = Path(repo).resolve()
    for sub in FORBIDDEN_PARENTS:
        top = repo / sub
        if d == top or top in d.parents:
            raise OverrideError(f"{ENV_OUT}={d}: must not lie inside {top} (the module reads that tree as input)")
    if d == repo:
        raise OverrideError(f"{ENV_OUT}={d}: must not be the repository root")
    return d


def out_dir(env=None) -> Path | None:
    """the override directory, or None (normal run)."""
    v = (os.environ if env is None else env).get(ENV_OUT, "").strip()
    return check_dir(Path(v)) if v else None


def active(env=None) -> bool:
    return out_dir(env) is not None


def gene_models_dir(env=None) -> Path:
    v = (os.environ if env is None else env).get(ENV_GENE_MODELS, "").strip()
    return Path(v).expanduser().resolve() if v else REPO / GENE_MODELS


def integrated_dir(env=None) -> Path:
    d = out_dir(env)
    return d if d is not None else REPO / INTEGRATED


def _under(rel: str, prefix: str) -> bool:
    return rel == prefix or rel.startswith(prefix + "/")


def path(rel: str, env=None) -> Path:
    """actual location of a LOGICAL repository-relative path (identity without an override; glob patterns allowed)."""
    rel = PurePosixPath(rel).as_posix()
    if _under(rel, GENE_MODELS):
        return gene_models_dir(env).joinpath(*PurePosixPath(rel).parts[3:])
    d = out_dir(env)
    if d is None:
        return REPO / rel
    if _under(rel, INTEGRATED):
        return d.joinpath(*PurePosixPath(rel).parts[2:])
    if rel in OUTSIDE_OUTPUTS:
        return d / OUTSIDE / rel
    return REPO / rel


def logical(p, env=None) -> str:
    """inverse of path(): the logical repository-relative path of an actual file (str(p) if it maps nowhere).
    The path is matched as given first (no symlink resolution: a repository path stays what it was), then resolved."""
    gm, d = gene_models_dir(env), out_dir(env)
    for q in (Path(p), Path(p).resolve()):
        if q == gm or gm in q.parents:
            return PurePosixPath(GENE_MODELS, *q.relative_to(gm).parts).as_posix()
        if d is not None and (q == d or d in q.parents):
            r = q.relative_to(d)
            if r.parts and r.parts[0] == OUTSIDE:
                return PurePosixPath(*r.parts[1:]).as_posix()
            return PurePosixPath(INTEGRATED, *r.parts).as_posix()
        try:
            return q.relative_to(REPO).as_posix()
        except ValueError:
            continue
    return str(p)
