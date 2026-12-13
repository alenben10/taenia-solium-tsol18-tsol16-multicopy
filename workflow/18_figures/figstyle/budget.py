"""RELAXED 2026-12-13 (owner): all budget findings are WARNINGS (panels <= 6, annotations <= 8 words, words reported
only) except `15 budget-gutter` (>= 8 mm between panels), which stays an ERROR. The strict version is kept in
retired/declutter_withdrawn/budget.strict.py.

Budget rules of the declutter round (workflow/18_figures/redesign/DECLUTTER.md; STYLE_AMENDMENTS section F).

Lint ids `15 budget-*` (errors in strict mode); the counts go into `<id>.lint.json` under "budget":

 15 budget-panels    lettered panels (a figure without letters counts 1): main (Fig1-Fig9, extras) <= 3, or 4 when one
                     is declared fs.small_panel(ax, shares_axis_with=...); supplementary <= 4
 15 budget-gutter    tight boxes of neighbouring lettered panels >= 8 mm apart
 15 budget-area      main figures: every data axes >= 60 x 45 mm unless fs.compact(ax, reason) with reason in
                     {schematic, strip, track, inset, key}; another reason is accepted and reported (warning)
 15 budget-words     words of the COUNTED texts (everything except axis titles, tick labels, category / row / column
                     names, panel letters, colour-bar titles and pure numbers / units): main <= 40, supplementary <= 60,
                     extras <= 25; the counted texts are listed in the json
 15 budget-annotation a counted text > 4 words; key entries > 3 words; panel / block heads (bold) > 5 words
 15 budget-key       > 5 entries in one key (error); more than one key in a figure (warning)
 15 budget-sentence  a counted text with a finite verb of the list, ending with a full stop or holding a ';' clause
 15 budget-numbers   main figures: k/n or "(at most x%)" printed; > 6 numeric annotations in one axes; a matrix larger
                     than 12 rows x 6 columns (matrix numerals are allowed)

    python -m figstyle.budget figures/final/*.lint.json      one line per figure, PASS / FAIL
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

from . import names as NM

MAIN_RE = re.compile(r"^Fig[1-9]$")
PANELS_MAIN, PANELS_SUPP = 6, 6   # relaxed 2026-12-13 (owner: declutter rules withdrawn)
GUTTER_MM = 8.0
AREA_MM = (60.0, 45.0)
COMPACT_REASONS = {"schematic", "strip", "track", "inset", "key"}
WORDS = {"main": 40, "supplementary": 60, "extra": 25}
ANNOT_WORDS, KEY_WORDS, HEAD_WORDS = 8, 8, 8   # relaxed 2026-12-13
KEY_ENTRIES = 5
NUMERIC_PER_AXES = 6
MATRIX_MAX = (12, 6)
# finite verbs (state words such as "not detected", "not seen", "found only in ..." are registry wording, not verbs here)
VERBS = re.compile(r"(?i)\b(?:is|are|was|were|has|have|had|shows?|shown|shares?|shared|carr(?:y|ies)|contains?|lies|lie|"
                   r"gives?|exceeds?|agrees?|differs?|remains?|reach(?:es)?|supports?|explains?|confirms?|"
                   r"means?|indicates?|suggests?|occurs?|falls?|rises?|lacks?|covers?|spans?|joins?|"
                   r"matches|fits)\b")
_NUM_ONLY = re.compile(r"^[\s\d.,−\-–%×()+/]*(?:kb|Mb|bp|aa|nt|%|mm|pt)?[\s\d.,−\-–%()]*$")
_KN = re.compile(r"(?<![\w.])\d[\d,]*/\d[\d,]*(?![\w.])|\(at most [^)]*%\)")


def kind_of(figure_id: str | None, main_figure: bool) -> str:
    if figure_id and MAIN_RE.match(figure_id):
        return "main"
    if figure_id and figure_id.startswith("FigS"):
        return "supplementary"
    if figure_id:
        return "extra" if main_figure else "supplementary"
    return "main" if main_figure else "supplementary"


def words(text: str) -> int:
    """words a reader counts: tokens with a letter (numbers, symbols and units alone are not words)"""
    plain = NM._plain(text)
    return sum(1 for w in re.findall(r"\S+", plain) if re.search(r"[A-Za-zα-ωΑ-Ω]", w)
               and not re.fullmatch(r"(?:kb|Mb|bp|aa|nt|mm|pt|%)[.,;:)]*", w))


def _excluded(t, kind) -> bool:
    if kind in ("tick", "axislabel", "letter", "title", "suptitle"):
        return True
    for a in ("_fs_category", "_fs_column_head", "_fs_row_label", "_fs_cb_title", "_fs_panel_letter"):
        if getattr(t, a, False):
            return True
    return bool(_NUM_ONLY.match(NM._plain(t.get_text())))


from .geometry import category_label, small_panel  # noqa: E402,F401  (re-exported)


def _is_bold(t) -> bool:
    w = t.get_fontweight()
    return w in ("bold", "heavy", "black", "semibold", "demibold") or (isinstance(w, (int, float)) and w >= 600)


DEMO_RE = re.compile(r"^FigS9\d\d$")        # tests/demo_*.py: module galleries, not figures of the paper


def run(fig, texts, renderer, add, *, figure_id: str | None, main_figure: bool) -> dict:
    from .export import _legends_of, all_axes  # noqa: PLC0415
    kind = kind_of(figure_id, main_figure)
    if figure_id and DEMO_RE.match(figure_id):
        # the demos exercise every primitive at once (seven panels, every key): counted, never refused
        rec = run(fig, texts, renderer, lambda *a, **k: None, figure_id="FigS1", main_figure=False)
        rec["kind"] = "demo (module gallery; budget recorded, not enforced)"
        fig._fs_budget = rec
        return rec
    mm = 25.4 / fig.dpi
    rec: dict = {"kind": kind}
    # (a) panels
    groups = getattr(fig, "_fs_letter_axes", None) or []
    n_panels = max(1, len(groups))
    small = [g for g in groups if any(getattr(a, "_fs_small_panel", None) is not None for a in g)]
    cap = PANELS_SUPP if kind == "supplementary" else (PANELS_MAIN + (1 if small else 0))
    rec["panels"] = n_panels
    if n_panels > cap:
        add("warning", "15 budget-panels", "figure", f"{n_panels} panels ({kind} figures: at most "
            f"{PANELS_SUPP if kind == 'supplementary' else '3, or 4 with fs.small_panel'})")
    # (b) gutters
    boxes = []
    for g in groups:
        bbs = [a.get_tightbbox(renderer) for a in g if a.get_visible()]
        bbs = [b for b in bbs if b is not None]
        if bbs:
            boxes.append((g, min(b.x0 for b in bbs), min(b.y0 for b in bbs), max(b.x1 for b in bbs),
                          max(b.y1 for b in bbs)))
    gut = None
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            gi, ax0, ay0, ax1, ay1 = boxes[i]
            gj, bx0, by0, bx1, by1 = boxes[j]
            shared = any(getattr(a, "_fs_small_panel", None) in gj for a in gi) or \
                any(getattr(a, "_fs_small_panel", None) in gi for a in gj)
            ox = min(ax1, bx1) - max(ax0, bx0)
            oy = min(ay1, by1) - max(ay0, by0)
            if ox > 0 and oy > 0:
                gap = -min(ox, oy) * mm
            elif ox > 0:
                gap = -oy * mm
            elif oy > 0:
                gap = -ox * mm
            else:
                continue                      # diagonal neighbours
            gut = gap if gut is None else min(gut, gap)
            if gap < GUTTER_MM - 0.05 and not shared:
                add("error" if kind == "main" else "warning", "15 budget-gutter", "figure", f"panels {i + 1} and {j + 1} are {gap:.1f} mm apart "
                    f"(at least {GUTTER_MM:g} mm)")
    rec["gutter_mm"] = None if gut is None else round(float(gut), 1)
    # (c) data areas
    smallest = None
    for ax in all_axes(fig):
        if not ax.get_visible() or not ax.axison or getattr(ax, "_fs_colourbar", False):
            continue
        if not any(a.get_visible() for a in list(ax.lines) + list(ax.collections) + list(ax.patches) +
                   list(ax.images)):
            continue
        bb = ax.get_window_extent(renderer)
        w, h = bb.width * mm, bb.height * mm
        reason = getattr(ax, "_fs_compact", None)
        if reason is None and (smallest is None or w * h < smallest[0] * smallest[1]):
            smallest = (w, h)
        if kind != "main" or (w >= AREA_MM[0] - 0.05 and h >= AREA_MM[1] - 0.05):
            continue
        if reason is None:
            add("warning", "15 budget-area", f"Axes {ax.get_label() or ''}", f"data area {w:.0f} x {h:.0f} mm (main "
                f"figures: at least {AREA_MM[0]:g} x {AREA_MM[1]:g} mm, or fs.compact(ax, 'schematic' | 'strip' | "
                "'track' | 'inset' | 'key'))")
        elif reason not in COMPACT_REASONS:
            add("warning", "15 budget-area", f"Axes {ax.get_label() or ''}", f"data area {w:.0f} x {h:.0f} mm "
                f"declared compact with a free-text reason ({reason!r})")
    rec["smallest_area_mm"] = None if smallest is None else [round(float(smallest[0]), 1), round(float(smallest[1]), 1)]
    # (d, e, g, h) texts
    counted, total, longest = [], 0, 0
    key_texts = set()
    for lg, _o in _legends_of(fig):
        key_texts |= {id(t) for t in lg.get_texts()}
    numeric_by_axes: dict = {}
    for t, ax, k in texts:
        s = t.get_text()
        plain = " ".join(NM._plain(s).split())
        if kind == "main" and _KN.search(plain):
            add("warning", "15 budget-numbers", t, "printed counts (k/n, 'at most x%') leave the main figure: the point "
                "and its interval stay, the counts are in the table the legend cites")
        if ax is not None and k == "text" and not getattr(t, "_fs_in_cell", False) and \
                re.fullmatch(r"[\s\d.,−\-–%]+", plain or "x"):
            numeric_by_axes[id(ax)] = numeric_by_axes.get(id(ax), 0) + 1
        if _excluded(t, k):
            continue
        n = words(s)
        if n == 0:
            continue
        is_key = id(t) in key_texts and k == "legend"
        is_head = _is_bold(t)
        counted.append({"text": plain[:80], "words": n, "kind": "key" if is_key else ("head" if is_head else "text")})
        total += n
        longest = max(longest, n)
        lim = KEY_WORDS if is_key else (HEAD_WORDS if is_head else ANNOT_WORDS)
        if n > lim:
            what = "key entry" if is_key else ("head" if is_head else "annotation")
            add("warning", "15 budget-annotation", t, f"{n} words ({what}: at most {lim})")
        if VERBS.search(plain) or re.search(r"(?<!\bal)(?<!\b[A-Z])\.\s*$", plain) or ";" in plain:
            add("warning", "15 budget-sentence", t, "sentence in figure: results, definitions, caveats and method "
                "notes go to the legend")
    if kind == "main":
        for k_, n in numeric_by_axes.items():
            if n > NUMERIC_PER_AXES:
                add("warning", "15 budget-numbers", "axes", f"{n} numeric annotations in one axes (main figures: at "
                    f"most {NUMERIC_PER_AXES}; the axis conveys the values)")
        for ax in all_axes(fig):
            c = getattr(ax, "_fs_cells", None)
            if c and (c["nr"] > MATRIX_MAX[0] or c["nc"] > MATRIX_MAX[1]):
                add("warning", "15 budget-numbers", "matrix", f"matrix of {c['nr']} x {c['nc']} cells in a main figure "
                    f"(at most {MATRIX_MAX[0]} rows x {MATRIX_MAX[1]} columns; the full matrix is a supplementary "
                    "figure)")
    cap_w = WORDS[kind]
    rec.update(words=total, max_annotation_words=longest, counted_texts=counted)
    if total > cap_w:
        add("warning", "15 budget-words", "figure", f"{total} counted words ({kind} figures: at most {cap_w}); the "
            "counted texts are listed in the lint json under budget.counted_texts")
    # (f) keys
    legs = _legends_of(fig)
    entries = [len([t for t in lg.get_texts() if t.get_text().strip()]) for lg, _o in legs]
    rec["keys"] = entries
    for (lg, _o), n in zip(legs, entries):
        if n > KEY_ENTRIES:
            add("warning", "15 budget-key", "key", f"{n} entries in one key (at most {KEY_ENTRIES}; explain the rest in "
                "the legend)")
    if len(legs) > 1:
        add("warning", "15 budget-key", "figure", f"{len(legs)} keys in one figure (one key where possible): "
            + "; ".join(", ".join(t.get_text()[:20] for t in lg.get_texts()[:3]) for lg, _o in legs))
    fig._fs_budget = rec
    return rec


# ================================================================================================ the CLI
def summary(rec: dict) -> str:
    b = rec.get("budget") or {}
    errs = [f for f in rec.get("findings") or [] if f.get("rule", "").startswith("15 budget") and
            f.get("level") == "error"]
    area = b.get("smallest_area_mm")
    return "\t".join([str(rec.get("figure_id")), f"panels {b.get('panels')}", f"words {b.get('words')}",
                      f"max annotation {b.get('max_annotation_words')}", f"key entries {b.get('keys')}",
                      f"smallest data area {'x'.join(str(v) for v in area) if area else '-'} mm",
                      f"gutter {b.get('gutter_mm')} mm", "FAIL" if errs else "PASS"])


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    bad = 0
    for p in argv:
        rec = json.loads(Path(p).read_text())
        line = summary(rec)
        bad += line.endswith("FAIL")
        print(line)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
