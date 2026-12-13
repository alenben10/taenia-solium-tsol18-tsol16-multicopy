"""Shared helpers of the stage figures (WP-9: stage_tsol, stage_taeniids, s_egg_calibration, s_rnaseq_qc,
s_adhesion_expression, s_comparator_oaf_genes, s_comparator_onca_genes).

Data logic taken over from the retired fig6_stage.py / figS17_comparator_stage_all_classes.py (genus rule of the type
colours, type order, display names, published comparator names); layout helpers for figures laid out in millimetres
(layout engine off) with hand-set keys in bare key axes. No styling arguments other than registry colours.
Importing this module has no side effect.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import geometry as G
from figstyle import semantics as S

MM = 1 / 25.4
W_MM = 170.0
LINE_MM = 3.35                    # one 8-pt line (1.05 spacing) in mm
NAMED_ORDER = ["18k", "16k", "45w", "tso31", "eg95", "oncb"]
# lead's ruling (CONTRIBUTING 6.5): a type applies only to the genus it was defined in
GENUS_TYPES = {"Taenia": {"18k", "16k", "45w", "tso31"}, "Echinococcus": {"eg95"}, "Hydatigera": {"oncb"}}


# ======================================================================================== layout in mm
class Page:
    """a figure laid out in mm from the top-left corner (layout engine off)"""

    def __init__(self, fig, height_mm: float, width_mm: float = W_MM):
        self.fig, self.H, self.W = fig, float(height_mm), float(width_mm)
        fig.set_layout_engine("none")

    def rect(self, left, top, w, h):
        return [left / self.W, 1 - (top + h) / self.H, w / self.W, h / self.H]

    def axes(self, left, top, w, h, **kw):
        return self.fig.add_axes(self.rect(left, top, w, h), **kw)

    def place(self, ax, left, top, w, h):
        ax.set_position(self.rect(left, top, w, h))

    def key_axes(self, left, top, w, h, of=None):
        """a bare axes in mm coordinates (x right, y DOWN from its top) for a hand-set key"""
        ax = self.axes(left, top, w, h)
        ax.set_xlim(0, w)
        ax.set_ylim(h, 0)
        ax.set_axis_off()
        if of is not None:
            fs.subpanel(ax, of=of)
        return ax


class Key:
    """hand-set key rows in a bare key axes (mm coordinates): a mark at the left, its words beside it"""

    def __init__(self, ax, x=0.0, y=0.0, sw=3.2, gap=1.6, dy=LINE_MM):
        self.ax, self.x, self.y, self.sw, self.gap, self.dy = ax, x, y, sw, gap, dy

    def _text(self, text, lines=1, **kw):
        t = self.ax.text(self.x + self.sw + self.gap, self.y + self.dy * lines / 2, text, ha="left", va="center",
                         **kw)
        self.y += self.dy * lines
        return t

    def head(self, text):
        t = self.ax.text(self.x, self.y + self.dy / 2, text, ha="left", va="center", fontweight="bold")
        self.y += self.dy
        return t

    def note(self, text, lines=1):
        t = self.ax.text(self.x, self.y + self.dy * lines / 2, text, ha="left", va="center")
        self.y += self.dy * lines
        return t

    def patch(self, text, lines=1, **patch_kw):
        yc = self.y + self.dy * lines / 2
        self.ax.add_patch(Rectangle((self.x, yc - 1.1), self.sw, 2.2, **patch_kw))
        return self._text(text, lines)

    def family(self, cls, text=None, lines=1):
        c = S.family_of(cls) if isinstance(cls, str) else cls
        yc = self.y + self.dy * lines / 2
        fs.family_cell(self.ax, self.x, yc - 1.1, self.sw, 2.2, c)
        return self._text(text or c.key_label or c.label, lines)

    def families(self, classes, text, lines=1):
        """several swatches side by side for one entry (a pooled class)"""
        yc = self.y + self.dy * lines / 2
        w = self.sw / len(classes)
        for i, c in enumerate(classes):
            fs.family_cell(self.ax, self.x + i * w, yc - 1.1, w * 0.92, 2.2, c)
        return self._text(text, lines)

    def marker(self, text, lines=1, *, at=None, **dots_kw):
        yc = self.y + self.dy * lines / 2
        fs.dots(self.ax, self.x + self.sw / 2 if at is None else at, yc, clip_on=False, **dots_kw)
        return self._text(text, lines)

    def class_marker(self, cls, text, lines=1, size=None):
        yc = self.y + self.dy * lines / 2
        fs.class_dots(self.ax, self.x + self.sw / 2, yc, cls, size=size, clip_on=False)
        return self._text(text, lines)

    def line(self, text, lines=1, **plot_kw):
        yc = self.y + self.dy * lines / 2
        self.ax.plot([self.x, self.x + self.sw], [yc, yc], clip_on=False, **plot_kw)
        return self._text(text, lines)


# ===================================================================================== family classes
def genus_types(tag: str) -> set:
    return GENUS_TYPES.get(S.species_entry(tag).full.split()[0], set())


def strip_label(family_class: str, named, nearest, tag: str) -> str:
    """class drawn for a gene model: the rule-based named type; a divergent member as 'divergent_<nearest type>'
    (tint) when that type applies to the genus, else 'oaf' (OAF, unnamed); a mixed OAF + oncA-like model as 'mixed';
    an oncA-like-only model as 'onca'"""
    if family_class == "OAF_oncA_mixed":
        return "mixed"
    if family_class == "oncA_like":
        return "onca"
    ok = genus_types(tag)
    if isinstance(named, str) and not S.is_null_label(named) and named != "divergent_unnamed":
        k = S.family_of(named).key
        if k not in ok:
            raise ValueError(f"{tag}: rule-based named type {named!r} does not apply to the genus")
        return k
    if isinstance(nearest, str) and not S.is_null_label(nearest):
        k = S.family_of(nearest).key
        if k in ok:
            return "divergent_" + k
    return "oaf"


def strip_rank(lab: str) -> tuple:
    """type order: named types, divergent members (by nearest type), OAF unnamed, mixed, oncA-like"""
    if lab in NAMED_ORDER:
        return (0, NAMED_ORDER.index(lab))
    if lab.startswith("divergent_"):
        return (1, NAMED_ORDER.index(lab.split("_", 1)[1]))
    return {"oaf": (2, 0), "mixed": (3, 0), "onca": (4, 0)}[lab]


def strip_group(lab: str) -> str:
    """bracket head of a run of the type strip (A-051): the type, 'nearest type', 'unnamed', 'mixed'"""
    if lab in ("45w", "tso31"):
        return "45W/Tso31"
    if lab in NAMED_ORDER:
        return S.FAMILY[lab].short
    if lab.startswith("divergent_"):
        return "nearest type"
    return {"oaf": "unnamed", "mixed": "mixed", "onca": "oncA-like"}[lab]


def runs(values):
    """[(first index, last index, value)] of runs of equal consecutive values"""
    out = []
    for i, v in enumerate(values):
        if out and out[-1][2] == v:
            out[-1][1] = i
        else:
            out.append([i, i, v])
    return [tuple(r) for r in out]


def display_name(gene_id: str, corrected) -> tuple[str, bool]:
    """(text, italic): the gene name of the member table when the synonym table knows it, else the identifier"""
    if isinstance(corrected, str):
        try:
            return fs.text.gene_plain(corrected), True
        except KeyError:
            pass
    return gene_id, False


def study_display(paper: str) -> str:
    """the registry form of a study ('Castaneda-Carpio D et al. 2025 Sci Data 12:808' -> 'Castaneda-Carpio et al.
    2025'; fs.names.study, figstyle/data/studies.tsv): first author and year identify the one registry entry"""
    m = re.match(r"^(\S+)\s.*?(?:et al\.)?\s*(\d{4})", str(paper))
    if not m:
        raise ValueError(f"cannot read first author and year from {paper!r}")
    hits = [v for v in fs.names.studies().values() if v.split()[0] == m.group(1) and v.endswith(m.group(2))]
    if len(hits) != 1:
        raise KeyError(f"study {paper!r}: {len(hits)} registry entries (figstyle/data/studies.tsv)")
    return hits[0]


def study_lines(fig, name: str, width_mm: float) -> str:
    """the study name on one line where it fits width_mm, else broken before the year (never abbreviated)"""
    r = fig.canvas.get_renderer()

    def w(s):
        t = fig.text(0, 0, s)
        out = t.get_window_extent(r).width / fig.dpi * 25.4
        t.remove()
        return out
    head, year = name.rsplit(" ", 1)
    forms = [name, f"{head}\n{year}"]
    if head.endswith(" et al."):
        author = head[:-len(" et al.")]
        forms += [f"{author}\net al. {year}", f"{author}\net al.\n{year}"]
    for f in forms:
        if max(w(x) for x in f.split("\n")) <= width_mm:
            return f
    return forms[-1]


def comparator_names(tips, pairs) -> dict:
    """{(tag, gene_id): (label, kind)} for comparator gene models with a published name: (i) the OAF unit is
    identical to a published sequence (tip of the phylogeny holding a 'published|' record) -> the published protein
    name; (ii) the gene identifier carries a name of the synonym table (E. granulosus EG95_n) -> the protein name with
    its copy number (EG95-1; A-009 rule). Protein names are roman (S-048)."""
    syn = fs.text._synonyms()
    known = syn["gene"] | syn["protein"]
    drawn = set(pairs)
    out = {}
    for r in tips.itertuples():
        mem = str(r.member_genes_or_loci).split(";")
        if not any(m.startswith("published|") for m in mem):
            continue
        for m in mem:
            tag, _, g = m.partition("|")
            if (tag, g) in drawn and str(r.labels) in known:
                out[(tag, g)] = str(r.labels)
    for tag, g in drawn:
        parts = re.split(r"[_-]", g)
        if parts[0] in known and len(parts) == 2 and parts[1].isdigit():
            out[(tag, g)] = f"{parts[0]}-{parts[1]}"
    return out


def text_mm(ax, x, y, s, **kw):
    """text in the mm coordinates of a key axes"""
    return ax.text(x, y, s, **kw)


def log_ticks(vmax_log10: float, ticks=(0, 10, 100, 1000, 10000, 100000)):
    """ticks of a log10(x + 1) colour bar up to its maximum: positions and plain labels"""
    keep = [t for t in ticks if np.log10(t + 1) <= vmax_log10 + 1e-9]
    return [float(np.log10(t + 1)) for t in keep], [fs.text._plain(t) for t in keep]


def bracket_heads_fit(ax, groups, *, offset_pt: float = 2.0, gap_mm: float = 0.5) -> list:
    """fs.bracket_heads with heads that never touch: each head is centred over its bracket; where it would come
    closer than gap_mm to the previous head of its line it is set flush left at its bracket's start, and where that
    does not clear either it moves up one line (A-051: one horizontal head per run of the type strip).
    groups = [(first edge, last edge, label)] in data units of the column axis. The list returned carries the
    number of head lines used as attribute-free tuple (texts, n_lines)."""
    fig = ax.get_figure(root=True)
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    x0d, x1d = ax.get_xlim()
    w_mm = G.axes_size_mm(ax)[0]
    mm_per = w_mm / (x1d - x0d)
    tr = G.y_points_from_axes(ax, 1.0)
    line_pt = LINE_MM / 25.4 * 72
    out, ends = [], {}
    for a, b, lab in groups:
        xa, xb = float(a) + 0.08, float(b) - 0.08
        ax.plot([xa, xa, xb, xb], [offset_pt, offset_pt + 1.5, offset_pt + 1.5, offset_pt], transform=tr,
                color=fs.INK, linewidth=fs.LW_AXIS, solid_joinstyle="miter", clip_on=False, zorder=3)
        t = ax.text(0, 0, lab)
        tw = t.get_window_extent(r).width / fig.dpi * 25.4 / mm_per          # data units
        t.remove()
        c = (xa + xb) / 2
        tier = 0
        while True:
            prev = ends.get(tier, -1e9)
            if (c - tw / 2 - prev) * mm_per >= gap_mm:
                x, ha, end = c, "center", c + tw / 2
                break
            if (xa - prev) * mm_per >= gap_mm and tier == 0:
                x, ha, end = xa, "left", xa + tw
                break
            tier += 1
        ends[tier] = end
        if tier:                                        # a raised head: hairline from its bracket to the head
            ax.plot([c, c], [offset_pt + 1.5, offset_pt + 3.0 + tier * line_pt - 0.5], transform=tr, color=fs.N500,
                    linewidth=fs.LW_HAIR, clip_on=False)
        t = ax.text(x, offset_pt + 3.0 + tier * line_pt, lab, transform=tr, ha=ha, va="bottom", clip_on=False)
        out.append(t)
    return out, 1 + max(ends)


# ================================================================= per-gene comparator blocks (S24, S25)
COMP = ["tmul", "emul", "egra"]
SET_TO_CLASS = {"OAF": "OAF_member", "OAF_oncA_mixed": "OAF_oncA_mixed", "oncA_like": "oncA_like"}


def comparator_data(xs, mem, calls, member_sets):
    """per-gene stage table of the comparator species for the given member sets, with the strip class of the frozen
    membership (genus rule), asserted against the module-13 call table (genes in the TPM matrix, frozen members)"""
    m = mem[mem.tag.isin(COMP)].copy()
    m["strip_class"] = [strip_label(a, b, c, t) if a in SET_TO_CLASS.values() else None
                        for a, b, c, t in zip(m.family_class, m.named_type_call, m.nearest_named_type, m.tag)]
    x = xs[xs.species_tag.isin(COMP) & xs.member_set.isin(member_sets)].copy()
    x = x.merge(m[["tag", "gene_id", "family_class", "named_type_call", "nearest_named_type", "strip_class"]],
                left_on=["species_tag", "gene_id"], right_on=["tag", "gene_id"], how="left")
    if x.family_class.isna().any():
        raise AssertionError(f"stage-table genes outside the frozen membership: {x[x.family_class.isna()].gene_id.unique()[:5]}")
    if (x.member_set.map(SET_TO_CLASS) != x.family_class).any():
        raise AssertionError("stage-table class differs from the frozen membership")
    for (tag, cls), sub in x.drop_duplicates(["species_tag", "gene_id"]).groupby(["species_tag", "family_class"]):
        r = calls[(calls.species_tag == tag) & (calls.grouping == "family_class") & (calls.group == cls)]
        if len(r) != 1 or int(r.n_in_tpm_matrix.iloc[0]) != len(sub):
            raise AssertionError(f"{tag} {cls}: {len(sub)} genes drawn, call table {r.n_in_tpm_matrix.tolist()}")
        if int(r.n_members.iloc[0]) != int(((m.tag == tag) & (m.family_class == cls)).sum()):
            raise AssertionError(f"{tag} {cls}: call-table members differ from the frozen membership")
    x["excluded"] = (x.n == 0) | x.stage_flag.fillna("").str.contains("excluded_run")
    x["log10_tpm_plus_1"] = np.where(x.excluded, np.nan, np.log10(x.mean_tpm + 1))
    x["split_or_disrupted"] = x.model_unreliable == "yes"
    x["stage_label"] = [S.stage_label(s, t) for s, t in zip(x.stage, x.species_tag)]
    frozen = m.groupby(["tag", "family_class"]).gene_id.nunique()
    x["n_members_frozen_class"] = [int(frozen.get((t, c), 0)) for t, c in zip(x.species_tag, x.family_class)]
    x["n_drawn_class"] = x.groupby(["species_tag", "family_class"]).gene_id.transform("nunique")
    return x


def order_genes(d, stages):
    P = d.pivot_table(index="gene_id", columns="stage", values="log10_tpm_plus_1", dropna=False)[stages]
    g = d.drop_duplicates("gene_id").set_index("gene_id")
    arr = P.fillna(-1).to_numpy()
    o = pd.DataFrame({"gene_id": P.index, "rank": [strip_rank(g.strip_class[i]) for i in P.index],
                      "peak_stage": arr.argmax(axis=1), "peak": arr.max(axis=1)})
    o.loc[o.peak <= 0, "peak_stage"] = len(stages)
    o = o.sort_values(["rank", "peak_stage", "peak"], ascending=[True, True, False])
    return o.gene_id.tolist(), P


def comparator_block(pg, d, tag, genes, P, sc, names, left, top, cell_w, *, heading, brackets=True):
    """one block (rows = stage libraries, columns = gene models) laid out from `top` (mm); returns (axes, bottom mm,
    plotted rows). Named genes get horizontal roman labels 2 pt above their own strip, spread with hairline leaders;
    split or disrupted models a hatched mark in a row under the cells."""
    stages = [s.value for s in S.stages(tag) if s.value in set(d.stage)]
    g = d.drop_duplicates("gene_id").set_index("gene_id")
    named = [(i, names[(tag, x)]) for i, x in enumerate(genes) if (tag, x) in names]
    y = top
    head_h = LINE_MM + 0.8
    ax = pg.axes(left, y + 30.0, cell_w * len(genes), 3.6 * len(stages))
    V = P.loc[genes, stages].to_numpy().T
    fs.heatmap(ax, V, norm=sc, annotate=False)
    ax.set_yticks(np.arange(len(stages)) + 0.5)
    ax.set_yticklabels([S.stage_label(s, tag) for s in stages])
    n = d.drop_duplicates("stage").set_index("stage").n
    trn = G.x_points_from_axes(ax, 1.0)
    for i, s in enumerate(stages):
        ax.text(3.0, i + 0.5, fs.n_label(int(n[s])), transform=trn, ha="left", va="center")
    cls = [g.strip_class[x] for x in genes]
    fs.strip_cells(ax, np.arange(len(genes)) + 0.5, cls, orient="h", side="top")
    off = (1.5 + 2.5 + 0.8) / 25.4 * 72
    strip_top = (1.5 + 2.5) / 25.4 * 72
    line_pt = LINE_MM / 25.4 * 72
    tr = G.y_points_from_axes(ax, 1.0)
    br_off = off
    if named:
        # roman protein names 2 pt above their own strip (A-052). Consecutive columns whose names share a stem
        # ('EG95-1', 'EG95-6', ...) get ONE label 'EG95-1, -6, -5, -4' over a hairline bracket that spans exactly
        # those columns, read left to right (QA editor: no fan of diagonal leaders)
        fig = pg.fig
        r = fig.canvas.get_renderer()
        base_pt = strip_top + 2.0
        groups_n = []
        for i, text in named:
            stem, _, suf = text.rpartition("-")
            if groups_n and stem and suf.isdigit() and groups_n[-1][2] == stem and groups_n[-1][1] == i - 1:
                groups_n[-1][1] = i
                groups_n[-1][3].append(suf)
            else:
                groups_n.append([i, i, stem if (stem and suf.isdigit()) else None, [suf] if (stem and suf.isdigit())
                                 else [], text])
        x_prev, moved = -1e9, False
        for i0, i1, stem, sufs, text in groups_n:
            lab = text if len(sufs) < 2 else f"{stem}-{sufs[0]}, " + ", ".join(f"-{x}" for x in sufs[1:])
            t = ax.text(0, 0, lab)
            tw = t.get_window_extent(r).width / fig.dpi * 25.4
            t.remove()
            if i1 > i0:                                 # a run: flush left over its first column, bracket under it
                x0 = max(i0 * cell_w + 0.1, x_prev + 1.6)
                ax.plot([i0 + 0.08, i0 + 0.08, i1 + 1 - 0.08, i1 + 1 - 0.08],
                        [base_pt - 0.3, base_pt + 1.2, base_pt + 1.2, base_pt - 0.3], transform=tr, color=fs.INK,
                        linewidth=fs.LW_HAIR, clip_on=False)
                ax.text(x0 / cell_w, base_pt + 2.4, lab, transform=tr, ha="left", va="bottom", clip_on=False)
                moved = True
                x_prev = x0 + tw
                continue
            c_mm = (i0 + 0.5) * cell_w
            x0 = max(c_mm - tw / 2, x_prev + 1.6)
            x_prev = x0 + tw
            moved = moved or abs(x0 + tw / 2 - c_mm) > 0.3
            if abs(x0 + tw / 2 - c_mm) > 0.3:          # moved: the label stands one line higher, on a leader
                ax.text((x0 + tw / 2) / cell_w, base_pt + line_pt, lab, transform=tr, ha="center", va="bottom",
                        clip_on=False)
                ax.plot([i0 + 0.5, (x0 + tw / 2) / cell_w], [strip_top + 0.5, base_pt + line_pt - 0.3],
                        transform=tr, color=fs.N500, linewidth=fs.LW_HAIR, clip_on=False)
            else:
                ax.text((x0 + tw / 2) / cell_w, base_pt, lab, transform=tr, ha="center", va="bottom",
                        clip_on=False)
        br_off = base_pt + line_pt * (2 if moved else 1) + 1.0
    lines = 0
    if brackets:
        _t, lines = bracket_heads_fit(ax, [(a, b + 1, lab) for a, b, lab in runs([strip_group(c) for c in cls])],
                                      offset_pt=br_off, gap_mm=2.0)   # heads of narrow runs must not run together
    above_pt = br_off + (3.0 + lines * line_pt if brackets else 0.0)
    y_cells = y + head_h + above_pt / 72 * 25.4 + 0.5
    pg.place(ax, left, y_cells, cell_w * len(genes), 3.6 * len(stages))
    bottom = y_cells + 3.6 * len(stages)
    unrel = [bool(g.split_or_disrupted[x]) for x in genes]
    if any(unrel):
        tr = G.y_points_from_axes(ax, 0.0)
        hpt, gpt = 2.5 / 25.4 * 72, 1.2 / 25.4 * 72
        for i, u in enumerate(unrel):
            if u:                                       # an ink cross: not the hatch of 'not assessed' (QA editor)
                ax.plot([i + 0.5], [-(gpt + hpt / 2)], transform=tr, marker="x", markersize=fs.MS_DENSE,
                        markeredgewidth=fs.LW_AXIS, color=fs.INK, linestyle="none", clip_on=False)
        ax.text(-3.0, -(gpt + hpt / 2), "split or disrupted model", transform=G.pt_transform(pg.fig) +
                __import__("matplotlib.transforms", fromlist=["ScaledTranslation"]).ScaledTranslation(
                    0, 0, ax.transAxes), ha="right", va="center")
        bottom += 3.9
    ht = pg.fig.text(2.0 / pg.W, 1 - (y + head_h / 2) / pg.H, heading, ha="left", va="center")
    return ax, bottom, ht
