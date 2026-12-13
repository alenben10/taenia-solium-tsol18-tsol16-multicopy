"""The amended lint rules (figures/STYLE_AMENDMENTS.md; art editor's review A-001...A-016), run by export.lint().

Each check adds Finding(level, rule, artist, message) through `add`. Rule ids (also in API.md):

 1 size              main figures (Fig1-Fig8) <= 180 mm high: ERROR (supplementary <= 215 mm, rule 1 of export)
 2 line-spacing      every multi-line text at line spacing 1.05
 4 marker-shape      a triangle / diamond / square at a nominal circle size (not scaled for equal ink)
 8 colour-scale      one norm and one colour bar per quantity per figure; colour bars vertical, title horizontal
 8 key-inside        a key with marker entries inside an axes; a figure key standing on an axes' data area
 8 key-handles       an entry of a module-built key whose mark is drawn nowhere in the figure
 8 key-missing       a 'divergent, nearest type' tint drawn by the module without its key entry or direct label
 9 rotated-heads     rotated labels: only +45 deg, and at a pitch of at least 5.1 mm
 9 raster-*, margin  raster collision test (figstyle.raster)
10 capitals          axis titles and bold heads start with a capital; key entries and row/column labels lower case
                     unless a proper noun or a registered name (data/proper_nouns.tsv)
10 head-statement    (warning) a bold head with a verb from the list or more than 8 words states a result
10 names             a non-registry spelling of a registered class (figstyle.names.check)
10 focal-species     T. solium is bold italic, short form, everywhere
10 copy-axis         copy-number axis titles: the two fixed wordings only
10 log-ticks         log axes: decades labelled (2 and 5 unlabelled minors), at most six labels
10 gene-protein      one class per row of labels: italic genes and roman proteins do not mix
11 letters           (warning) a plot with tick labels of its own and no panel letter, in a lettered figure
13 min-size          depth rows >= 12 mm, heat-map cells >= 2 mm wide, labelled rows >= 3.6 mm apart, x-y data area
                     >= 35 mm (unless fs.compact(ax, reason))
14 hexagon           one hexagon size (2.2 mm) for every 2-D density
"""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import numpy as np
from matplotlib.legend import Legend
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text

from . import _state
from . import names as NM
from . import palette as P

MAIN_HEIGHT_RE = re.compile(r"^Fig[1-9]$")       # DECLUTTER: main figures Fig1-Fig9
HEAD_PITCH_MM = 5.1
MIN_CELL_W_MM = 2.0
MIN_ROW_PITCH_MM = 3.6
MIN_DATA_MM = 35.0
HEAD_VERBS = re.compile(r"(?i)\b(?:is|are|was|were|has|have|had|shows?|shown|shared|shares|carr(?:y|ies|ying)|"
                        r"contains?|lies|lie|gives?|exceeds?|agrees?|differs?|remains?|reaches|reach|supports|"
                        r"explains?|confirms?|found|detected|seen|means?|indicates?|suggests?|occurs?)\b")
_LOWER_START_OK = re.compile(r"^(?:log2|log10|k-mers?|n\b|oncA|oncB|mRNA|cDNA|kb\b|bp\b|aa\b|e\.g\.|von\b|ln\b|"
                             r"tsol|egg\b)")


def _proper_nouns() -> set:
    p = _state.DATA / "proper_nouns.tsv"
    out = set()
    if p.exists():
        with open(p, newline="") as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                if r.get("word"):
                    out.add(r["word"].strip())
    # registry words that start with a capital: genus names, genotype adjectives, assemblies, library names
    for full in NM.SPECIES_FULL.values():
        out.add(full.split()[0])
    for k, lab in NM.GENOTYPES.items():
        out.add(lab.split()[0])
    for lab, _g, plat in NM.LIBRARIES.values():
        out.add(lab.split()[0].rstrip(","))
        out.add(plat.split()[0])
    for n in NM.FAMILY.values():
        for s in (n.label, n.short, n.key_label):
            out.add(s.split()[0].rstrip(","))
    # WP-9 (2026-12-13, additive): the registered adhesion-family display names (A-096), e.g. "C-type lectin-like
    # proteins", "Ig-superfamily proteins", open row labels with the registry's capital
    for lab in NM.ADHESION_FAMILIES.values():
        out.add(lab.split()[0].rstrip(","))
    return out


PROPER = _proper_nouns()


_SPECIES_WORDS = {w for full in NM.SPECIES_FULL.values() for w in full.split()} | {
    NM.species_short(f).split()[0] for f in NM.SPECIES_FULL.values()}


def _species_word(tok: str) -> bool:
    return tok.strip(",;:()") in _SPECIES_WORDS or tok.strip(",.;:()") in _SPECIES_WORDS


def _math_start_proper(s: str) -> bool:
    """a label that starts with mathtext (italic species, gene or locus names): proper if the italic words are a
    registered species / genus or a gene / protein / transcript of the nomenclature table ('$\\mathit{Tso31}$-like')"""
    m = re.match(r"^\s*(\$.*?\$)", s)
    if not m:
        return False
    words = NM._plain(m.group(1)).replace("-", " ").split()
    if not words:
        return False
    if _species_word(words[0]):
        return True
    try:
        from .text import _synonyms
        syn = _synonyms()
        return words[0] in syn["gene"] or words[0] in syn["protein"]
    except Exception:          # noqa: BLE001
        return False


def _first_word(s: str) -> str:
    s = re.sub(r"\$.*?\$", "x", s.strip())          # other mathtext: judged by the rest of the word
    m = re.match(r"[^\s,;:()]+", s)
    return m.group(0) if m else ""


def _is_proper(word: str) -> bool:
    if not word:
        return True
    if word in PROPER or word.rstrip(".,") in PROPER:
        return True
    if re.match(r"^[A-Z]\.?$|^[A-Z]:$", word):
        return True                                  # abbreviated genus ('T.'), a panel reference ('C:')
    if word == "X" or re.search(r"\d", word):
        return True                                  # mathtext, accessions, gene names with digits
    letters = re.sub(r"[^A-Za-z]", "", word)
    if len(letters) >= 2 and sum(c.isupper() for c in letters) >= 2:
        return True                                  # acronyms and mixed-case names (OAF, GA, HiSeq, BUSCO, FnIII)
    return False


def _mm(px, fig):
    return px / fig.dpi * 25.4


def _is_bold(t) -> bool:
    w = t.get_fontweight()
    return w in ("bold", "heavy", "black", "semibold", "demibold") or (isinstance(w, (int, float)) and w >= 600)


def _text_rule_checks(fig, texts, add, main_figure: bool):
    from .export import _name  # noqa: PLC0415
    for t, ax, kind in texts:
        s = t.get_text()
        if not s.strip() or kind == "letter":
            continue
        # 2 line-spacing
        ls = getattr(t, "_linespacing", None)
        if "\n" in s and (not isinstance(ls, (int, float)) or abs(float(ls) - 1.05) > 1e-6):
            add("error", "2 line-spacing", t, f"multi-line text at line spacing {ls} (1.05 only)")
        plain = NM._plain(s)
        # 10 focal species: bold italic short form
        if re.search(r"\bT\.\s?solium\b", plain):
            ok = (r"\mathbfit" in s) or ("$" not in s and _is_bold(t) and t.get_fontstyle() in ("italic", "oblique"))
            if not ok:
                add("error", "10 focal-species", t, "T. solium is bold italic wherever it stands (fs.species("
                    "'tsol', bold=True))")
        # 10 copy-axis
        if kind == "axislabel":
            one = " ".join(plain.split())
            if re.search(r"(?i)\bcop(?:y|ies)\b.*\b(?:per|relative)\b|relative to single-copy", one) and \
                    one not in NM.COPY_AXES.values():
                add("error", "10 copy-axis", t, f"copy-number axis title {one!r}: write "
                    f"{NM.COPY_AXES['copies']!r} or {NM.COPY_AXES['depth']!r}")
        # 10 capitals (A-006)
        first = "X" if _math_start_proper(s.split("\n")[0]) else _first_word(s.split("\n")[0])
        if kind == "axislabel" or (_is_bold(t) and kind in ("text", "legend") and not getattr(t, "_fs_panel_letter",
                                                                                              False)):
            if first and first[0].isalpha() and first[0].islower() and not _LOWER_START_OK.match(first) \
                    and not _is_proper(first):
                add("error", "10 capitals", t, "axis titles and bold heads are in sentence case with a capital")
        elif kind in ("legend", "tick") or getattr(t, "_fs_row_label", False):
            if first and first[0].isalpha() and first[0].isupper() and not _is_proper(first):
                add("error", "10 capitals", t, "key entries and row / column labels start in lower case unless "
                    "they begin with a proper noun or a registered name (data/proper_nouns.tsv)")
        # 10 head-statement (A-008): bold heads name, they never state
        if _is_bold(t) and kind == "text":
            nw = len(plain.split())
            if nw > 8 or HEAD_VERBS.search(plain):
                add("warning", "10 head-statement", t, "a bold head names the object; it never states a result "
                    f"({nw} words)")


def _rotated_heads(fig, texts, add):
    groups: dict = {}
    for t, ax, kind in texts:
        rot = t.get_rotation() % 360
        if rot in (0.0, 90.0, 270.0) or not t.get_text().strip():
            continue
        if abs(rot - 45) > 0.5:
            add("error", "9 rotated-heads", t, f"text turned {rot:g} deg: column heads are turned +45 deg, anchored at "
                "their start (or horizontal under bracket heads)")
            continue
        try:
            x, y = t.get_transform().transform(t.get_position())
        except Exception:          # noqa: BLE001
            continue
        key = (round(_mm(y, fig) / 0.5),)
        groups.setdefault(key, []).append((x, t))
    for items in groups.values():
        items.sort(key=lambda it: it[0])
        for (x0, t0), (x1, t1) in zip(items, items[1:]):
            d = _mm(x1 - x0, fig)
            if 0.05 < d < HEAD_PITCH_MM - 0.05:
                add("error", "9 rotated-heads", t1, f"45-degree heads {t0.get_text()[:20]!r} and {t1.get_text()[:20]!r} "
                    f"at a pitch of {d:.1f} mm (minimum {HEAD_PITCH_MM} mm: bracket heads or a turned matrix)")


def _drawn_mark_signatures(fig):
    """(marker, face, edge) of every drawn marker line and (face, hatch) of every drawn patch (outside legends)"""
    from .export import _drawn_artists  # noqa: PLC0415
    marks, patches, lines = set(), set(), set()
    in_keys = set()
    for lg, _o in _legends(fig):
        in_keys |= {id(a) for a in lg.findobj()}
    for a, ax in _drawn_artists(fig):
        if id(a) in in_keys:
            continue
        if isinstance(a, Line2D):
            m = a.get_marker()
            if m not in (None, "None", "none", "", " "):
                marks.add((str(m), P.to_hex(a.get_markerfacecolor()), P.to_hex(a.get_markeredgecolor())))
            if a.get_linestyle() not in ("None", "none", "", " "):
                lines.add(P.to_hex(a.get_color()))
        elif isinstance(a, Patch):
            fc = a.get_facecolor()
            patches.add((P.to_hex(fc) if fc[3] > 0 else "none", a.get_hatch() or ""))
        else:
            try:
                for c in np.atleast_2d(a.get_facecolor()):
                    if len(c) == 4 and c[3] > 0:
                        patches.add((P.to_hex(c), ""))
                for c in np.atleast_2d(a.get_edgecolor()):
                    if len(c) == 4 and c[3] > 0:
                        lines.add(P.to_hex(c))
            except Exception:          # noqa: BLE001
                pass
    return marks, patches, lines


def _legends(fig):
    from .export import _subfigs, all_axes  # noqa: PLC0415
    out = []
    for f in _subfigs(fig):
        out += [(lg, None) for lg in f.legends if lg.get_visible()]
    for ax in all_axes(fig):
        if ax.legend_ is not None and ax.legend_.get_visible():
            out.append((ax.legend_, ax))
    return out


def _key_checks(fig, renderer, add):
    from .export import all_axes  # noqa: PLC0415
    marks, patches, lines = _drawn_mark_signatures(fig)
    data_axes = [ax for ax in all_axes(fig) if ax.get_visible() and ax.axison and not getattr(ax, "_fs_colourbar",
                                                                                            False)
                 and (ax.lines or ax.collections or ax.patches)]
    labels_in_keys = set()
    for lg, owner in _legends(fig):
        hs = list(getattr(lg, "legend_handles", []) or [])
        texts = [t.get_text() for t in lg.get_texts()]
        labels_in_keys |= set(texts)
        has_marker = any(isinstance(h, Line2D) and h.get_marker() not in (None, "None", "none", "", " ")
                         for h in hs)
        owner_has_data = owner is not None and owner.axison and any(
            a.get_visible() for a in list(owner.lines) + list(owner.collections) + list(owner.patches))
        if owner_has_data:
            add("error" if has_marker else "warning", "8 key-inside", f"key in {owner.get_label() or 'an axes'}",
                "a key inside an axes" + (" with marker entries is taken for data" if has_marker else "")
                + ": attach it below or right of the panel (fs.key / fs.legend with the panel), or label directly")
        elif owner is None:
            bb = lg.get_window_extent(renderer)
            for ax in data_axes:
                ab = ax.get_window_extent(renderer)
                ox = min(bb.x1, ab.x1) - max(bb.x0, ab.x0)
                oy = min(bb.y1, ab.y1) - max(bb.y0, ab.y0)
                if ox > 2 and oy > 2:
                    add("error", "8 key-inside", "figure key", "the key stands on the data area of an axes")
                    break
        lvl = "error" if getattr(lg, "_fs_module", False) else "warning"   # keys built by the module: error
        for h, txt in zip(hs, texts):
            if getattr(h, "_fs_key_only", False):
                continue
            if isinstance(h, Line2D):
                m = h.get_marker()
                if m not in (None, "None", "none", "", " "):
                    sig = (str(m), P.to_hex(h.get_markerfacecolor()), P.to_hex(h.get_markeredgecolor()))
                    if sig not in marks:
                        add(lvl, "8 key-handles", f"key entry {txt!r}", f"the key shows a {m!r} marker (face "
                            f"{sig[1]}, edge {sig[2]}) that the figure does not draw")
                elif h.get_linestyle() not in ("None", "none", "", " ") and P.to_hex(h.get_color()) not in lines:
                    add(lvl, "8 key-handles", f"key entry {txt!r}", "the key shows a line colour the figure "
                        "does not draw")
            elif isinstance(h, Rectangle):
                fc = h.get_facecolor()
                sig = (P.to_hex(fc) if fc[3] > 0 else "none", h.get_hatch() or "")
                if sig not in patches and not any(p[0] == sig[0] for p in patches) and \
                        not any(m[1] == sig[0] for m in marks):       # a class swatch may key points of its colour
                    add(lvl, "8 key-handles", f"key entry {txt!r}", f"the key shows a swatch {sig[0]} that the "
                        "figure does not draw")
    for lab in getattr(fig, "_fs_needs_key", []):
        direct = any(lab in t.get_text() or "nearest type" in t.get_text()
                     for t in fig.findobj(lambda x: isinstance(x, Text)) if t.get_visible())
        if lab not in labels_in_keys and not direct:
            add("error", "8 key-missing", "figure", f"{lab!r} is drawn (lighter tint) but has no key entry or direct "
                "label (LocusFigure.gene_handles)")


def _colour_scale_checks(fig, add):
    from .export import all_axes  # noqa: PLC0415
    for q, items in (getattr(fig, "_fs_norms", {}) or {}).items():
        sigs = {it[0] for it in items}
        if len(sigs) > 1:
            add("error", "8 colour-scale", f"quantity {items[0][2]!r}", f"{len(sigs)} different colour scales for one "
                "quantity in one figure (" + "; ".join(sorted({it[1] for it in items})) + "): one fs.scale(...) "
                "per quantity")
    bars: dict = {}
    for ax in all_axes(fig):
        if getattr(ax, "_fs_colourbar", False):
            cb = getattr(ax, "_fs_cb", {})
            k = " ".join(str(cb.get("label", "")).split()).lower()
            bars[k] = bars.get(k, 0) + 1
            if ax.yaxis.label.get_text().strip() or ax.xaxis.label.get_text().strip():
                add("error", "8 colour-scale", f"colour bar {cb.get('label')!r}", "colour-bar title as an axis "
                    "label: it stands horizontally above the bar")
    for k, n in bars.items():
        if n > 1:
            add("error", "8 colour-scale", f"colour bar {k!r}", f"{n} colour bars for one quantity (one bar per "
                "quantity per figure)")


def _size_checks(fig, renderer, add):
    from .export import all_axes  # noqa: PLC0415
    lettered = set()
    for L in getattr(fig, "_fs_letter_axes", []):
        lettered |= {id(a) for a in L}
    for ax in all_axes(fig):
        if not ax.get_visible():
            continue
        bb = ax.get_window_extent(renderer)
        w, h = _mm(bb.width, fig), _mm(bb.height, fig)
        mh = getattr(ax, "_fs_min_height_mm", None)
        if mh and h < mh - 0.05:
            add("error", "13 min-size", f"Axes {ax.get_label() or ''}", f"depth row {h:.1f} mm high (minimum {mh:g} "
                "mm)")
        cells = getattr(ax, "_fs_cells", None)
        if cells:
            cw, rh = w / max(cells["nc"], 1), h / max(cells["nr"], 1)
            if cw < MIN_CELL_W_MM - 0.02:
                add("error", "13 min-size", "heat map", f"cells {cw:.2f} mm wide (minimum {MIN_CELL_W_MM} mm: "
                    "heatmap(wrap=k) or split the figure)")
            if cells.get("labelled_rows") and rh < MIN_ROW_PITCH_MM - 0.02:
                add("error", "13 min-size", "heat map", f"labelled rows {rh:.2f} mm apart (minimum "
                    f"{MIN_ROW_PITCH_MM} mm)")
        # labelled rows of any category axis (tick labels at a fixed pitch)
        labs = [t for t in ax.get_yticklabels() if t.get_visible() and t.get_text().strip()]
        if len(labs) >= 3 and ax.axison and not cells:
            # pitch from the label anchors (tick positions), not from the label boxes, whose bottoms move with
            # descenders
            ys = sorted(float(ax.transData.transform((0, t.get_position()[1]))[1]) for t in labs)
            d = np.diff(ys)
            d = d[d > 0.5]
            if len(d) and _mm(float(np.min(d)), fig) < MIN_ROW_PITCH_MM - 0.05 and \
                    ax.yaxis.get_scale() == "linear" and all(not re.match(r"^[\d.,−-]+%?$", t.get_text()) for t in labs):
                add("error", "13 min-size", f"Axes {ax.get_label() or ''}", f"labelled rows "
                    f"{_mm(float(np.min(d)), fig):.1f} mm apart (minimum {MIN_ROW_PITCH_MM} mm)")
        # x-y data area
        if _is_xy(ax) and min(w, h) < MIN_DATA_MM - 0.05 and not getattr(ax, "_fs_compact", None):
            add("error", "13 min-size", f"Axes {ax.get_label() or ''}", f"x-y data area {w:.0f} x {h:.0f} mm (minimum "
                f"{MIN_DATA_MM:g} mm; fs.compact(ax, reason) for small multiples or an inset)")
        # 14 hexagon
        for c in ax.collections:
            d = getattr(c, "_fs_density", None)
            if d:
                hx = w / max(d[0], 1)
                if abs(hx - d[1]) > 0.5:        # the grid is fixed before a colour bar takes its room
                    add("error", "14 hexagon", "density", f"hexagons {hx:.1f} mm wide (one size: {d[1]} mm)")


def _is_xy(ax) -> bool:
    if not ax.get_visible() or not ax.axison or getattr(ax, "_fs_colourbar", False) or getattr(ax, "_fs_cells", None):
        return False
    if getattr(ax, "_fs_part_of", None) is not None:
        return False
    xl = [t for t in ax.get_xticklabels() if t.get_visible() and t.get_text().strip()]
    yl = [t for t in ax.get_yticklabels() if t.get_visible() and t.get_text().strip()]
    num = re.compile(r"^[\d.,−\-]+(?: ?(?:kb|Mb|%))?$|^0$")
    return (len(xl) >= 2 and len(yl) >= 2 and all(num.match(t.get_text().strip()) for t in xl)
            and all(num.match(t.get_text().strip()) for t in yl))


def _letters_check(fig, renderer, add):
    from .export import all_axes  # noqa: PLC0415
    groups = getattr(fig, "_fs_letter_axes", None)
    if not groups:
        return
    lettered = {id(a) for g in groups for a in g}

    def covered(ax):
        if id(ax) in lettered:
            return True
        po = getattr(ax, "_fs_part_of", None)
        if po is not None and covered(po):
            return True
        for sib in list(ax.get_shared_x_axes().get_siblings(ax)) + list(ax.get_shared_y_axes().get_siblings(ax)):
            if id(sib) in lettered:
                return True
        return False
    for ax in all_axes(fig):
        if not ax.get_visible() or not ax.axison or getattr(ax, "_fs_colourbar", False) or covered(ax):
            continue
        tl = [t for t in ax.get_xticklabels() + ax.get_yticklabels() if t.get_visible() and t.get_text().strip()]
        if tl:
            add("warning", "11 letters", f"Axes {ax.get_label() or ''}", "a plot with its own tick labels has no "
                "panel letter (an inset or sub-plot is a panel: letter it, or fs.subpanel(ax, of=panel))")


def _log_checks(fig, add):
    from .export import all_axes  # noqa: PLC0415
    for ax in all_axes(fig):
        if not ax.get_visible() or not ax.axison:
            continue
        for axis, nm in ((ax.xaxis, "x"), (ax.yaxis, "y")):
            if axis.get_scale() != "log":
                continue
            lo, hi = sorted(axis.get_view_interval())
            labs = [(tk.get_loc(), tk.label1.get_text()) for tk in axis.get_major_ticks()
                    if tk.label1.get_visible() and tk.label1.get_text().strip() and lo * 0.999 <= tk.get_loc() <= hi * 1.001]
            if len(labs) > 6:
                add("error", "10 log-ticks", f"{nm} axis", f"{len(labs)} labelled ticks on a log axis (at most six)")
            decades = [v for v, _ in labs if v > 0 and abs(math.log10(v) - round(math.log10(v))) < 1e-6]
            if len(decades) >= 2:
                bad = [s for v, s in labs if v > 0 and s != "0" and abs(math.log10(v) - round(math.log10(v))) >= 1e-6]
                if bad:
                    add("error", "10 log-ticks", f"{nm} axis", f"log axis labels {bad[:4]} between decades: decades "
                        "are labelled, 2 and 5 are unlabelled minor ticks")


def _gene_protein_check(fig, add):
    from .export import all_axes  # noqa: PLC0415
    try:
        from .text import _synonyms
        syn = _synonyms()
    except Exception:          # noqa: BLE001
        return
    for ax in all_axes(fig):
        for axis in (ax.xaxis, ax.yaxis):
            kinds = set()
            for t in axis.get_ticklabels():
                s = t.get_text().strip()
                if not s:
                    continue
                m_ = re.match(r"^\$\\math(?:it|bfit)\{([^}]*)\}", s)
                tok = NM._plain(m_.group(0) + "$").split()[0] if m_ else s.split()[0]
                if _species_word(tok):
                    continue                     # an italic species or genus name is not a gene name
                it = t.get_fontstyle() in ("italic", "oblique") or bool(m_)
                if tok in syn["gene"] or tok in syn["protein"]:
                    kinds.add("italic" if it else "roman")
            if len(kinds) > 1:
                add("error", "10 gene-protein", "tick labels", "italic gene names and roman protein names in one row "
                    "of labels (one class per row of labels)")


def _marker_shape_check(fig, add):
    from .export import _drawn_artists, _is_tickline  # noqa: PLC0415
    seen = set()
    for a, ax in _drawn_artists(fig):
        if not isinstance(a, Line2D) or _is_tickline(a):
            continue
        m = a.get_marker()
        if not isinstance(m, str) or m not in ("^", "v", "<", ">", "D", "s"):
            continue
        ms = round(float(a.get_markersize()), 3)
        filled = P.to_hex(a.get_markerfacecolor()) != P.WHITE
        expected = {_state.shape_size(m, b, filled) for b in _state.NOMINAL_SIZES}
        if ms in _state.NOMINAL_SIZES and ms not in expected and (m, ms, filled) not in seen:
            seen.add((m, ms, filled))
            add("error", "4 marker-shape", a, f"{m!r} marker at the nominal size {ms:g} pt: draw markers through "
                "fs.dots / fs.library_style / class marker_kw (size factor per shape for equal ink, A-001)")


def run(fig, texts, renderer, add, *, figure_id: str | None, main_figure: bool, raster: bool = True):
    h_mm = fig.get_figheight() * 25.4
    if figure_id and MAIN_HEIGHT_RE.match(figure_id) and h_mm > _state.HMAIN_MM + 0.1:
        add("error", "1 size", "figure", f"main figure {figure_id} is {h_mm:.0f} mm high: main figures are at most "
            f"{_state.HMAIN_MM} mm (split the figure)")
    for level, rule, artist, msg in getattr(fig, "_fs_refusals", []):
        add(level, rule, artist, msg)
    _text_rule_checks(fig, texts, add, main_figure)
    _rotated_heads(fig, texts, add)
    _key_checks(fig, renderer, add)
    _colour_scale_checks(fig, add)
    _size_checks(fig, renderer, add)
    _letters_check(fig, renderer, add)
    _log_checks(fig, add)
    _gene_protein_check(fig, add)
    _marker_shape_check(fig, add)
    from . import budget as B
    B.run(fig, texts, renderer, add, figure_id=figure_id, main_figure=main_figure)
    if raster:
        from . import raster as R
        for t, ax, kind in texts:
            reason = getattr(t, "_fs_allow_on_ink", None)
            if reason:
                add("warning", "9 raster-ink", t, f"exempt from the raster test: {reason}")
        for level, rule, artist, msg in R.check_live(fig, texts):
            add(level, rule, artist, msg)
