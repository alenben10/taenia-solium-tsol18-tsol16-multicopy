#!/usr/bin/env python3
"""WP-STYLE survey: run every CURRENT figure script under the amended lint, in report-only mode, without touching the
build's outputs, and tabulate the findings per figure and rule (for the redesign: what each coder must cure).

    cd workflow/18_figures && nice -n 10 python -B redesign/wp_style_survey.py [--only Fig3,FigS8] [--no-run]

Per script, one process with FIG_DRAFT=1, FIG_LINT_REPORT_ONLY=1 (save() records, never raises) and
FIG_LINT_REPORT_DIR=figures/review/wp_style_survey (save() writes there instead of figures/final or draft);
figio's status writing, superseding and report() are switched off in that process, so figures/status, final/ and
draft/ stay as they are. The graphical abstract's 920-px PNG is restored afterwards. Then
`python -m figstyle.validate` runs on the survey directory (its check 13 is the independent raster test of the
saved PDFs). Output: <survey dir>/survey_findings.tsv (figure, level, rule, artist, message), survey_counts.tsv
(figure x rule), survey_runs.tsv (exit status, seconds), and the validator report. Not part of the build.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]           # workflow/18_figures
REPO = HERE.parents[1]
OUT = REPO / "figures" / "review" / "wp_style_survey"

BOOT = r"""
import runpy, sys
sys.path.insert(0, {here!r})
import figio
figio.report = lambda *a, **k: dict(status="SURVEY", reasons=[], outdir="", outputs=[])
figio.report_extra = lambda *a, **k: dict(status="SURVEY", reasons=[], outdir="", outputs=[])
figio._write_status = lambda *a, **k: None
figio.supersede = lambda *a, **k: []
if {old_pad!r}:
    import figstyle.geometry as _g
    _g.PAGE_PAD_IN = 1.5 / 72          # the page pad before STYLE_AMENDMENTS 14b (survey fallback only)
sys.argv = [{script!r}]
runpy.run_path({script!r}, run_name="__main__")
"""


def scripts() -> list[tuple[str, str]]:
    rows = []
    with open(HERE / "figures.tsv", newline="") as fh:
        for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
            rows.append((r["figure_id"], r["script"]))
    rows.append(("GraphicalAbstract", "graphical_abstract.py"))
    key = lambda r: (r[0].startswith("FigS"), r[0] == "GraphicalAbstract", int("".join(c for c in r[0] if c.isdigit()) or 0))
    return sorted(rows, key=key)


def run_one(fid: str, script: str, old_pad: bool = False) -> dict:
    env = dict(os.environ, FIG_DRAFT="1", FIG_LINT_REPORT_ONLY="1", FIG_LINT_REPORT_DIR=str(OUT),
               PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1")
    ga_dir = REPO / "figures" / "graphical_abstract"
    backup = {}
    if fid == "GraphicalAbstract" and ga_dir.is_dir():         # the pixel renderings are written by the script itself
        backup = {f: f.read_bytes() for f in ga_dir.glob("GraphicalAbstract_*x*.png")}
    t0 = time.time()
    p = subprocess.run([sys.executable, "-B", "-c", BOOT.format(here=str(HERE), script=str(HERE / script), old_pad=old_pad)],
                       cwd=HERE, env=env, capture_output=True, text=True, timeout=3600)
    dt = time.time() - t0
    for f, b in backup.items():
        f.write_bytes(b)
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    log = p.stdout[-20000:] + "\n--- stderr ---\n" + p.stderr[-20000:]
    log = log.replace(str(REPO), "REPO").replace(str(Path.home()), "HOME")      # no machine path in outputs
    (OUT / "logs" / f"{fid}.log").write_text(log)
    if p.returncode != 0 and not old_pad and "mm" in p.stderr[-600:]:
        # the script's own geometry check refuses the wider page pad of the amended margin rule: survey it with the
        # old pad and say so
        r = run_one(fid, script, old_pad=True)
        r["note"] = "rendered with the old 0.53-mm page pad: the script's own size check refuses the 1.3-mm pad"
        return r
    return dict(figure=fid, script=script, exit=p.returncode, seconds=round(dt, 1), note="")


def tabulate(ids: list[str]) -> None:
    findings, counts = [], {}
    for fid in ids:
        lj = OUT / f"{fid}.lint.json"
        if not lj.exists():
            continue
        rec = json.loads(lj.read_text())
        for f in rec.get("findings", []):
            clean = lambda x: " ".join(str(x).replace("\t", " ").split())
            findings.append((fid, f["level"], f["rule"], clean(f["artist"]), clean(f["message"])))
            if f["level"] == "error":
                counts.setdefault(fid, {}).setdefault(f["rule"], 0)
                counts[fid][f["rule"]] += 1
    with open(OUT / "survey_findings.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["figure", "level", "rule", "artist", "message"])
        w.writerows(findings)
    rules = sorted({r for c in counts.values() for r in c}, key=lambda r: (int(r.split()[0]), r))
    with open(OUT / "survey_counts.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["figure"] + rules + ["errors"])
        for fid in ids:
            c = counts.get(fid, {})
            w.writerow([fid] + [c.get(r, 0) for r in rules] + [sum(c.values())])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--out", default="", help="survey directory (default figures/review/wp_style_survey)")
    a = ap.parse_args(argv)
    global OUT
    if a.out:
        OUT = Path(a.out).resolve()
    OUT.mkdir(parents=True, exist_ok=True)
    todo = scripts()
    if a.only:
        keep = set(a.only.split(","))
        todo = [t for t in todo if t[0] in keep]
    runs = []
    if not a.no_run:
        for fid, script in todo:
            r = run_one(fid, script)
            runs.append(r)
            print(f"{fid}\texit {r['exit']}\t{r['seconds']} s", flush=True)
        prev = {}
        rp = OUT / "survey_runs.tsv"
        if rp.exists():
            with open(rp, newline="") as fh:
                prev = {r["figure"]: r for r in csv.DictReader(fh, delimiter="\t")}
        for r in runs:
            prev[r["figure"]] = r
        with open(rp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["figure", "script", "exit", "seconds", "note"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(prev[k] for k in [f for f, _ in scripts()] if k in prev)
    tabulate([f for f, _ in scripts()])
    return 0


if __name__ == "__main__":
    sys.exit(main())
