"""File-level checks of the exported figures (STYLE_GUIDE 9.3 "on the files", plus checks 9-12 of the lead's brief).

    PYTHONPATH=<REPO>/workflow/18_figures python -m figstyle.validate DIR [--manifest figures.tsv] [--profile plos]

Figures: every row of the manifest, or (without --manifest) every figure id that has a <id>.lint.json or <id>.pdf in
DIR. A manifest row without any export file is reported as not rendered (status SKIP, not a failure).

Output: one line per figure and check, tab-separated:

    <FigID>\t<check>\t<PASS|FAIL|SKIP>\t<detail>

then one summary line "validate: <n> figure(s), <k> failing check(s), <m> not rendered" (it names no figure id).
build.py attributes a line to a figure by its id and counts it as failing when it contains FAIL or ERROR; a PASS or
SKIP detail never contains those words in capitals. The same rows go to DIR/validate_report.tsv (columns figure_id,
check_no, check, status, detail). Exit status 1 if any check fails, else 0 (also when DIR holds no figure).

Checks (in this order):
  lint         0  the lint findings recorded in <id>.lint.json: no error (save(strict=False) records them)
  page-size    1  PDF page size = figure size (manifest width class / height, else lint.json), one page
  fonts        2  pdffonts: all embedded, (CID) TrueType, no Type 3, LiberationSans or Arial
  font-sizes   3  /Fn size Tf operands of all content streams only 8 and 12
  raster       4  pdfimages -list empty unless allow_raster
  alpha        5  no /ca or /CA below 1
  tiff         6  RGB, 8 bit, LZW, 300-600 dpi, width = width x dpi +- 1 px
  file-size    7  every export file <= 10 MB
  names        8  only Fig(S)?<n>.(pdf|tif|svg|png), <id>_data.tsv and <id>.lint.json in DIR for this id (previews
                  belong in DIR/previews/); data table and lint report exist and are newer than the script
  wording      9  forbidden wording (figstyle.wording) in the pdftotext text and in the SVG text elements
  numbers     10  every key number recorded in lint.json still has the recorded value (else STALE NUMBER)
  data-table  11  <id>_data.tsv exists; recorded inputs exist, are not newer than it, checksums unchanged
  min-font    12  smallest font size in the content streams >= 8 pt
  collisions  13  raster collision test of the saved PDF, independent of save()'s lint (figstyle.raster.check_pdf:
                  Ghostscript renders the PDF with and without its text): no word touches or crosses non-text ink, no
                  text within 1 mm and no other ink within 0.5 mm of the page edge. Cached per PDF checksum in
                  DIR/previews/<id>.raster.json. A figure cannot pass by skipping save()'s lint.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

from . import _state

MAX_BYTES = 10 * 1024 * 1024


def _run(cmd) -> str:
    return subprocess.run(cmd, capture_output=True, text=True, timeout=120).stdout


def pdf_streams(pdf: Path) -> list[bytes]:
    raw = pdf.read_bytes()
    out = []
    for m in re.finditer(rb"(?<!end)stream\r?\n", raw):
        start = m.end()
        end = raw.find(b"endstream", start)
        if end < 0:
            continue
        chunk = raw[start:end].rstrip(b"\r\n")
        try:
            out.append(zlib.decompress(chunk))
        except zlib.error:
            out.append(chunk)
    return out


def pdf_font_sizes(pdf: Path) -> list[float]:
    sizes = []
    for s in pdf_streams(pdf):
        sizes += [float(x) for x in re.findall(rb"/F\d+\s+([0-9.]+)\s+Tf", s)]
    return sizes


def pdf_alpha_below_one(pdf: Path) -> list[float]:
    vals = []
    for s in [pdf.read_bytes()] + pdf_streams(pdf):
        vals += [float(x) for x in re.findall(rb"/(?:ca|CA)\s+([0-9.]+)", s)]
    return [v for v in vals if v < 1]


def pdf_fonts(pdf: Path) -> list[dict]:
    txt = _run(["pdffonts", str(pdf)]).splitlines()
    if len(txt) < 2:
        return []
    head = txt[0]
    cols = ["name", "type", "encoding", "emb", "sub", "uni", "object"]
    starts = [head.index(c) for c in ("name", "type", "encoding", "emb", "sub", "uni", "object")]
    rows = []
    for ln in txt[2:]:
        r = {}
        for k, (c, s) in enumerate(zip(cols, starts)):
            e = starts[k + 1] if k + 1 < len(starts) else len(ln)
            r[c] = ln[s:e].strip()
        rows.append(r)
    return rows


def pdf_page_mm(pdf: Path) -> tuple[float, float, int]:
    info = _run(["pdfinfo", str(pdf)])
    m = re.search(r"Page size:\s+([0-9.]+) x ([0-9.]+) pts", info)
    n = re.search(r"Pages:\s+(\d+)", info)
    if not m:
        return (0.0, 0.0, 0)
    return float(m.group(1)) * 25.4 / 72, float(m.group(2)) * 25.4 / 72, int(n.group(1)) if n else 0


def svg_text(svg: Path) -> list[str]:
    try:
        root = ET.parse(svg).getroot()
    except ET.ParseError:
        return []
    out = []
    for el in root.iter():
        if el.tag.endswith("}text") or el.tag == "text":
            s = "".join(el.itertext()).strip()
            if s:
                out.append(s)
    return out


def _manifest(path):
    with open(path, newline="") as fh:
        return [r for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
                if r.get("figure_id")]


def check_figure(d: Path, fid: str, man: dict | None, profile: str) -> list[tuple[int, str, str, str]]:
    from . import numbers as NUM
    from . import wording as W
    res = []

    def r(no, name, ok, detail=""):
        res.append((no, name, "PASS" if ok is True else ("SKIP" if ok is None else "FAIL"), detail))
    pdf, tif, svg, png = (d / f"{fid}.{e}" for e in ("pdf", "tif", "svg", "png"))
    lj, dtsv = d / f"{fid}.lint.json", d / f"{fid}_data.tsv"
    rec = json.loads(lj.read_text()) if lj.exists() else {}
    width = float(rec.get("width_mm") or 0)
    height = float(rec.get("height_mm") or 0)
    allow_raster = bool(rec.get("allow_raster"))
    if man:
        wc = {"W1": 85.0, "W15": 132.0, "W2": 170.0}.get((man.get("width_class") or "").strip())
        if wc:
            width = wc
        if (man.get("height_mm") or "").strip():
            height = float(man["height_mm"])
        if (man.get("allow_raster") or "").strip():
            allow_raster = man["allow_raster"].strip() in ("1", "true", "True")
    main = not fid.startswith("FigS")
    # 0
    if rec:
        errs = [f for f in rec.get("findings") or [] if f.get("level") == "error"]
        r(0, "lint", not errs, (f"{len(errs)} lint error(s) recorded: " + "; ".join(
            f"[{f.get('rule')}] {f.get('message')}" for f in errs[:3])) if errs else
          f"{len(rec.get('findings') or [])} finding(s), none an error")
    else:
        r(0, "lint", False, f"{lj.name} missing")
    # 1
    if pdf.exists():
        w, h, n = pdf_page_mm(pdf)
        ok = abs(w - width) <= 0.1 and abs(h - height) <= 0.1 and n == 1
        r(1, "page-size", ok, f"{w:.1f} x {h:.1f} mm, {n} page(s); expected {width:.1f} x {height:.1f} mm")
    else:
        r(1, "page-size", False, "PDF missing")
    # 2
    if pdf.exists():
        fonts = pdf_fonts(pdf)
        bad = [f for f in fonts if f["emb"] != "yes" or f["type"] not in ("CID TrueType", "TrueType")
               or not re.search(r"(LiberationSans|Arial)", f["name"]) or "Narrow" in f["name"]]
        r(2, "fonts", bool(fonts) and not bad,
          "; ".join(f"{f['name']} {f['type']} emb={f['emb']}" for f in (bad or fonts))[:300])
    else:
        r(2, "fonts", False, "PDF missing")
    sizes = pdf_font_sizes(pdf) if pdf.exists() else []
    # 3
    ss = sorted(set(round(s, 2) for s in sizes))
    r(3, "font-sizes", bool(ss) and set(ss) <= {8.0, 12.0}, f"sizes {ss}")
    # 4
    if pdf.exists():
        lines = [ln for ln in _run(["pdfimages", "-list", str(pdf)]).splitlines()[2:] if ln.strip()]
        r(4, "raster", allow_raster or not lines, f"{len(lines)} image(s)" + (" (declared)" if allow_raster else ""))
    else:
        r(4, "raster", False, "PDF missing")
    # 5
    if pdf.exists():
        al = pdf_alpha_below_one(pdf)
        r(5, "alpha", not al, f"alpha values below 1: {sorted(set(al))[:5]}" if al else "none below 1")
    else:
        r(5, "alpha", False, "PDF missing")
    # 6
    if tif.exists():
        from PIL import Image
        im = Image.open(tif)
        dpi = float(im.info.get("dpi", (0, 0))[0])
        comp = im.info.get("compression")
        exp_w = width / 25.4 * dpi
        ok = (im.mode == "RGB" and comp == "tiff_lzw" and 299.5 <= dpi <= 600.5 and abs(im.width - exp_w) <= 1.0
              and getattr(im, "bits", 8) == 8)
        r(6, "tiff", ok, f"{im.mode} {comp} {dpi:g} dpi {im.width} x {im.height} px (expected width {exp_w:.0f})")
    else:
        r(6, "tiff", False, "TIFF missing")
    # 7
    big = [p.name for p in (pdf, tif, svg, png) if p.exists() and p.stat().st_size > MAX_BYTES]
    r(7, "file-size", not big, ", ".join(big) if big else "all <= 10 MB")
    # 8
    probs = []
    pat = re.compile(r"^Fig(S)?[0-9]+\.(pdf|tif|svg|png)$")
    for p in (pdf, tif, svg, png):
        if not p.exists():
            probs.append(f"{p.name} missing")
        elif not pat.match(p.name):
            probs.append(f"bad name {p.name}")
    for p in (dtsv, lj):
        if not p.exists():
            probs.append(f"{p.name} missing")
    allowed = {f"{fid}.{e}" for e in ("pdf", "tif", "svg", "png")} | {dtsv.name, lj.name}
    for f in sorted(d.iterdir()) if d.is_dir() else []:
        if f.is_file() and (f.name.startswith(fid + ".") or f.name.startswith(fid + "_")) and f.name not in allowed:
            probs.append(f"stray file {f.name} (file names must match Fig(S)<n>.<ext>; previews go to previews/)")
    script = (man or {}).get("script") or rec.get("script")
    if script:
        sp = Path(script)
        if not sp.is_absolute():
            sp = (_state.FIGDIR / sp) if (_state.FIGDIR / sp).exists() else (_state.REPO / sp)
        if sp.exists():
            for p in (dtsv, lj):
                if p.exists() and p.stat().st_mtime < sp.stat().st_mtime:
                    probs.append(f"{p.name} older than {sp.name}")
        else:
            probs.append(f"script {script} not found")
    r(8, "names", not probs, "; ".join(probs) if probs else "ok")
    # 9
    texts = []
    if pdf.exists():
        texts += [ln for ln in _run(["pdftotext", "-raw", str(pdf), "-"]).splitlines() if ln.strip()]
    if svg.exists():
        texts += svg_text(svg)
    hits = []
    ids = W.id_allowlist(fid) if not main else None
    for t in texts:
        for v in W.check_text(t, context="figure", main_figure=main, allowed_ids=ids):
            hits.append(v)
    r(9, "wording", not hits, "; ".join(sorted(set(hits)))[:400] if hits else f"{len(texts)} text lines checked")
    # 10
    recorded = rec.get("numbers") or {}
    if recorded:
        st = NUM.stale(recorded)
        r(10, "numbers", not st, ("STALE NUMBER " + "; ".join(st))[:400] if st else f"{len(recorded)} key(s) current")
    else:
        r(10, "numbers", True, "no key numbers used")
    # 11
    probs = []
    if not dtsv.exists():
        probs.append("data table missing")
    else:
        dm = dtsv.stat().st_mtime
        for inp in rec.get("inputs") or []:
            p = Path(inp["path"])
            p = p if p.is_absolute() else _state.REPO / p
            if not p.exists():
                probs.append(f"input {inp['path']} missing")
                continue
            if p.stat().st_mtime > dm + 1e-6:
                probs.append(f"input {inp['path']} newer than the data table")
            if inp.get("sha256"):
                from .export import _sha
                if _sha(p) != inp["sha256"]:
                    probs.append(f"STALE INPUT {inp['path']} (checksum changed)")
    r(11, "data-table", not probs, "; ".join(probs) if probs else f"{len(rec.get('inputs') or [])} input(s) recorded")
    # 12
    r(12, "min-font", bool(sizes) and min(sizes) >= 8.0 - 1e-6, f"minimum {min(sizes):g} pt" if sizes else "no text")
    # 13
    if pdf.exists():
        from . import raster as R
        try:
            msgs = R.check_pdf(pdf, cache_dir=d / "previews")
            r(13, "collisions", not msgs, ("; ".join(msgs[:4]) + (f" (+{len(msgs) - 4} more)" if len(msgs) > 4
                                                                 else "")) if msgs else "raster test clean")
        except (RuntimeError, OSError, subprocess.SubprocessError) as e:
            r(13, "collisions", False, f"raster test could not run: {e}")
    else:
        r(13, "collisions", False, "PDF missing")
    return res


def _clean(detail: str, status: str) -> str:
    d = re.sub(r"[\t\r\n]+", " ", str(detail)).strip()
    if status != "FAIL":            # build.py counts any line with FAIL / ERROR as failing
        d = re.sub(r"\b(FAIL(?:ED)?|ERROR)\b", lambda m: m.group(1).lower(), d)
    return d


def figure_ids(d: Path) -> list[str]:
    """figure ids with export files in d (lint report or PDF)"""
    pat = re.compile(r"^(Fig(?:S)?[0-9]+)(?:\.lint\.json|\.pdf)$")
    ids = {m.group(1) for f in (d.iterdir() if d.is_dir() else []) if (m := pat.match(f.name))}
    return sorted(ids, key=lambda x: (x.startswith("FigS"), int(re.sub(r"\D", "", x) or 0)))


def _shown(d: Path) -> str:
    """the directory as written into the report: relative to the repository (no machine path in outputs)"""
    try:
        return str(Path(d).resolve().relative_to(_state.REPO))
    except ValueError:
        return str(d)


def rendered(d: Path, fid: str) -> bool:
    return any((d / f"{fid}{ext}").exists() for ext in (".pdf", ".lint.json", ".tif", ".svg", ".png", "_data.tsv"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m figstyle.validate", description=__doc__.split("\n")[0])
    ap.add_argument("dir")
    ap.add_argument("--manifest")
    ap.add_argument("--profile", default="plos")
    a = ap.parse_args(argv)
    d = Path(a.dir)
    if a.manifest:
        rows = {r["figure_id"].strip(): r for r in _manifest(a.manifest)}
        ids = list(rows)
    else:
        rows = {}
        ids = figure_ids(d)
    report = []
    n_fail = n_unrendered = 0
    for fid in ids:
        if not rendered(d, fid):
            n_unrendered += 1
            res = [(-1, "rendered", "SKIP", f"not rendered: listed in the manifest, no export files in {_shown(d)}")]
        else:
            try:
                res = check_figure(d, fid, rows.get(fid), a.profile)
            except Exception as e:  # noqa: BLE001  (a broken file is a failing figure, not a crashed validator)
                res = [(-1, "validator", "FAIL", f"could not check: {type(e).__name__}: {e}")]
        for no, name, status, detail in res:
            detail = _clean(detail, status)
            print(f"{fid}\t{name}\t{status}\t{detail}")
            report.append((fid, no, name, status, detail))
            n_fail += status == "FAIL"
    if d.is_dir():
        with open(d / "validate_report.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["figure_id", "check_no", "check", "status", "detail"])
            w.writerows(report)
    print(f"validate: {len(ids)} figure(s), {n_fail} failing check(s), {n_unrendered} not rendered"
          + ("" if ids else f" (no figures in {_shown(d)})"))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
