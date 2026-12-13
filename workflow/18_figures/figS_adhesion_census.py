#!/usr/bin/env python3
"""`s_adhesion_census`: adhesion-domain repertoire per gene set (permissive layer), with the OAF and the oncA-like
FnIII group and the host-interface comparator families.

One matrix, families as rows and the 15 census gene sets as columns (canonical species order; T. solium WBPS19 gene
set, then its GenBank annotation); species heads +45 degrees from their start (pitch 6.5 mm); the species-group strip
stands between the heads and the first row, the group names are a key under the figure (A-091, A-092). Three blocks,
each with its quantity in its bold head:
  1 adhesion-domain families of the census (configuration order, legacy families excluded, plus 'FnIII-domain
    proteins without OAF units'): cell colour AND numeral = gene models per 10,000 gene models of the gene set (one
    quantity, A-093; whole numbers, '<1' below 0.5); 0 = not detected (white cell, grey '0'); families that the
    census could not score in these gene sets are hatched 'not assessed' (S-033): no Pfam accession and no InterPro
    signature of a member database that was run (ips_ascertainment: no 'non_pfam_attainable' stratum) or a name
    route only (selectins: InterPro family defined by PRINTS; 'CAM proteins (by name)'; 'other lectins (by name)');
  2 OAF and oncA-like FnIII group: annotated gene models as uncoloured numerals, as in the family matrix
    ({ref:family.A}); asserted equal to the frozen membership and to the plotted data of that matrix;
  3 host-interface comparator families (panel definition 'signature'): coloured and printed as block 1, same scale.
Completeness of the gene set (complete BUSCO genes, %) as a row of numerals under the matrix. Colour scale: ONE scale
(log, seq_blue), its bar in the empty corner of the label column above the rows. Display names from figstyle.names
(ADHESION_FAMILIES; the same names as {ref:s_adhesion_expression} and {ref:ts_census}); host-interface names as
{ref:ts_host_panel}. Permissive layer only; strict cross-species values only in the table; no test, call or ranking.

Inputs (figio): census_counts, adhesion_families_config, host_panel_counts, geneset_completeness,
adhesome_counts_canonical (gene-set sizes), family_membership (frozen), ips_ascertainment (routes scored). The rendered
tables ts_census and ts_host_panel are read only to assert equal values.

Run: cd workflow/18_figures && FIG_DRAFT=1 nice -n 10 python -B figS_adhesion_census.py
"""
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE / "tables"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.legend_handler import HandlerBase  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import marks as FM  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import _suppB as B  # noqa: E402
import ts_host_panel  # noqa: E402

sys.path.insert(0, str(figio.REPO / "workflow" / "lib"))
import family_membership as FMEM  # noqa: E402

warnings.filterwarnings("ignore", message="There are no gridspecs with layoutgrids")
FIG_KEY = "s_adhesion_census"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
KEY = "s_adhesion_census"
DEFINITION, COUNT_MODE = "permissive", "multilabel"
PANEL_DEFINITION, PANEL_TIER = "signature", "host_interface"
STUDY_ROWS = {"taeniid_onco_antigen": "oaf", "oncA_like_FnIII_group": "onca"}
PANEL_REFERENCE = {"oncosphere_antigen_family_OAF": "taeniid_onco_antigen",
                   "oncA_like_FnIII_group": "oncA_like_FnIII_group"}
QUANTITY = "Per 10,000 gene models"
BLOCK_HEAD = {"adhesion": "Adhesion-domain families (per 10,000 gene models)",
              "family": "OAF and oncA-like FnIII group (annotated gene models)",
              "host": "Host-interface comparator families (per 10,000 gene models)"}
MM_PT = 72 / 25.4
WIDTH_MM = 170.0
# geometry (mm)
LEFT = 1.3
ROW = 3.6                   # row pitch (labelled rows >= 3.6 mm)
CELL_H = 3.2
PX = 6.5                    # column pitch = annotated cell width (>= 6.5 mm)
CELL_W = 6.1
STRIP_W = 2.0               # FAMILY cell left of the two family rows
LABEL_MAX = 50.0            # a longer row label is set on two lines (its row is two rows high)
GROUP_STRIP = 1.6           # species-group strip between the heads and the first row
BLOCK_GAP = 4.2             # room for a bold block head
COMP_GAP = 1.2
KEY_MM = 8.0


# ======================================================================================= key entry (as Fig 5A)
class TextHandle:
    """key entry whose mark is a printed character (the grey '0' of a not-detected cell)"""
    def __init__(self, char, colour, label):
        self.char, self.colour, self._label = char, colour, label

    def get_label(self):
        return self._label


class _HandlerText(HandlerBase):
    def create_artists(self, legend, orig, x0, y0, w, h, fs_, trans):
        return [Text(x0 + w / 2, y0 + h / 2, orig.char, ha="center", va="center", color=orig.colour,
                     transform=trans)]


FM.HANDLER_MAP.setdefault(TextHandle, _HandlerText())


# ================================================================================================ data
def unscored_families(cfg: pd.DataFrame, asc: pd.DataFrame) -> dict:
    """families the census could not score in the gene sets: no Pfam accession (no Pfam route) AND no InterPro
    signature of a member database that was run (no 'non_pfam_attainable' stratum in the ascertainment table), which
    also covers the name-only families (no accession at all)"""
    attainable = set(asc.loc[asc.stratum == "non_pfam_attainable", "family_id"])
    out = {}
    for r in cfg.itertuples():
        if r.tier == "legacy_not_adhesion" or r.family_id in STUDY_ROWS:
            continue
        has_pfam = isinstance(r.pfam_accessions, str) and r.pfam_accessions.strip() != ""
        has_ipr = isinstance(r.interpro_accessions, str) and r.interpro_accessions.strip() != ""
        if has_pfam or r.family_id in attainable:
            continue
        out[r.family_id] = ("InterPro entry without a signature of the member databases run" if has_ipr
                            else "protein-name route only (no domain accession)")
    return out


def rate_text(v: float) -> str:
    if v == 0:
        return "0"
    if v < 0.5:
        return "<1"
    return f"{int(np.floor(v + 0.5))}"


def data():
    cnt = figio.load("census_counts")
    cfg = figio.load("adhesion_families_config")
    host = figio.load("host_panel_counts")
    comp = figio.load("geneset_completeness").set_index("species_tag")
    tot = figio.load("adhesome_counts_canonical", usecols=["species_tag", "n_genes"]).set_index("species_tag")
    mem = figio.load("family_membership")
    asc = figio.load("ips_ascertainment")

    c = cnt[(cnt.definition == DEFINITION) & (cnt.count_mode == COUNT_MODE)]
    tags = sorted(c.species_tag.unique(), key=B.species_key)
    legacy = set(cfg.loc[cfg.tier == "legacy_not_adhesion", "family_id"])
    cfg_order = [f for f in cfg.family_id if f not in legacy]
    in_counts = [f for f in c.family_id.unique() if f != "ALL_ADHESOME"]
    extra = [f for f in in_counts if f not in cfg_order]
    if set(extra) - {"fn3_excl_onco_antigen", "oncA_like_FnIII_group"}:
        raise ValueError(f"census families outside the configuration: {extra}")
    missing = [f for f in cfg_order if f not in in_counts]
    if missing:
        raise ValueError(f"configured adhesion families without census rows: {missing}")
    adhesion_rows = [f for f in cfg_order + extra if f not in STUDY_ROWS]
    unscored = unscored_families(cfg, asc)

    recs = []
    for block, fams in (("adhesion", adhesion_rows), ("family", list(STUDY_ROWS))):
        for fam in fams:
            for t in tags:
                x = c[(c.family_id == fam) & (c.species_tag == t)]
                if len(x) != 1:
                    raise ValueError(f"census: {len(x)} rows for {fam} {t}")
                x = x.iloc[0]
                recs.append(dict(block=block, family_id=fam, family_label=fs.names.adhesion_family(fam),
                                 species_tag=t, n_genes=x.n_genes, gene_set_size=int(x.proteome_genes),
                                 per_10k_genes=float(x.per_10k_genes),
                                 not_assessed_reason=unscored.get(fam, ""),
                                 source="census_counts (definition permissive, multilabel)"))
    h = host[host.definition == PANEL_DEFINITION]
    for fam in dict.fromkeys(h.loc[h.tier == PANEL_TIER, "family_id"]):
        for t in tags:
            x = h[(h.family_id == fam) & (h.species_tag == t)]
            if len(x) != 1:
                raise ValueError(f"host panel: {len(x)} rows for {fam} {t}")
            x = x.iloc[0]
            recs.append(dict(block="host", family_id=fam, family_label=ts_host_panel.NAMES[fam], species_tag=t,
                             n_genes=x.n_genes, gene_set_size=int(x.proteome_genes),
                             per_10k_genes=float(x.per_10k_genes), not_assessed_reason="",
                             source="host_panel_counts (definition signature)"))
    d = pd.DataFrame(recs)
    if d.n_genes.isna().any():
        raise ValueError("a drawn cell has no count: not expected for the census gene sets")
    d["n_genes"] = d.n_genes.astype(int)
    calc = d.n_genes / d.gene_set_size * 1e4
    if (calc - d.per_10k_genes).abs().max() > 0.01:
        raise ValueError("per_10k_genes != n_genes / gene-set size x 10,000")
    for t in tags:
        sizes = {int(v) for v in d.loc[d.species_tag == t, "gene_set_size"]}
        ref = {int(tot.loc[t, "n_genes"]), int(comp.loc[t, "n_genes"])}
        if len(sizes | ref) != 1:
            raise ValueError(f"{t}: gene-set sizes differ between census, panel and completeness: {sizes | ref}")
    # unscored families: zero everywhere in the census (a count would contradict 'not scored')
    for fam in unscored:
        if d.loc[d.family_id == fam, "n_genes"].sum() != 0:
            raise ValueError(f"{fam}: classed as not scored, but the census counts gene models")
    check_membership(d, mem, tags)
    for pf, cf in PANEL_REFERENCE.items():            # Table S20 and Table S19 show the same OAF / oncA-like counts
        for t in tags:
            a = h[(h.family_id == pf) & (h.species_tag == t)].n_genes
            b = d.loc[(d.family_id == cf) & (d.species_tag == t), "n_genes"]
            if len(a) and not np.isnan(a.iloc[0]) and int(a.iloc[0]) != int(b.iloc[0]):
                raise ValueError(f"{pf} {t}: panel {int(a.iloc[0])}, census {int(b.iloc[0])}")
    d["state"] = np.where(d.not_assessed_reason != "", "not_assessed",
                          np.where(d.n_genes == 0, "not_detected", "value"))
    d["printed"] = [("" if s == "not_assessed" else ("0" if n == 0 else
                     (str(n) if b == "family" else rate_text(v))))
                    for s, n, v, b in zip(d.state, d.n_genes, d.per_10k_genes, d.block)]
    d["coloured_by"] = np.where((d.block != "family") & (d.state == "value"), "per_10k_genes", "")
    d["species"] = [S.species_entry(t).full for t in d.species_tag]
    d["gene_set"] = [B.gene_set_label(t) for t in d.species_tag]
    cp = pd.DataFrame(dict(block="completeness", family_id="", family_label="complete BUSCO genes (%)",
                           species_tag=tags, busco_C=[float(comp.loc[t, "busco_C"]) for t in tags],
                           species=[S.species_entry(t).full for t in tags],
                           gene_set=[B.gene_set_label(t) for t in tags], state="value",
                           source="geneset_completeness (busco_C)"))
    cp["printed"] = [f"{int(np.floor(v + 0.5))}" for v in cp.busco_C]
    return d, cp, tags, unscored


def check_membership(d, mem, tags):
    """OAF and oncA-like rows = frozen membership (loader and registry) = the family matrix of the family figure"""
    fmc = FMEM.counts().set_index("tag")
    reg = mem.assign(o=mem.in_OAF.astype(str) == "True", a=mem.in_oncA_like.astype(str) == "True") \
             .groupby("tag")[["o", "a"]].sum()
    for fam, col, rcol in (("taeniid_onco_antigen", "OAF", "o"), ("oncA_like_FnIII_group", "oncA_like", "a")):
        for t in tags:
            v = int(d.loc[(d.family_id == fam) & (d.species_tag == t), "n_genes"].iloc[0])
            want = int(fmc.loc[t, col]) if t in fmc.index else 0
            want_reg = int(reg.loc[t, rcol]) if t in reg.index else 0
            if not (v == want == want_reg):
                raise ValueError(f"{fam} {t}: census {v}, frozen loader {want}, registry {want_reg}")
    p = figio.REPO / "figures" / "final" / f"{product_id('family')}_data.tsv"
    if not p.exists():
        p = figio.REPO / "figures" / "draft" / p.name
    if not p.exists():
        figio.note("family figure not rendered: equality with its matrix not checked")
        return
    f5 = pd.read_csv(p, sep="\t", low_memory=False)
    f5 = f5[(f5.panel == "A") & f5.column.isin(["all OAF models", "of which mixed", "oncA-like only"])]
    n = 0
    for t in tags:
        if t == "tsol_gb":
            continue                                    # the family matrix shows the WBPS19 gene set of T. solium
        k = S.species_entry(t).key
        m = f5[f5.tag == k].set_index("column")
        if not len(m):
            continue
        val = {c: (0 if m.loc[c, "state"] == "not_detected" else int(m.loc[c, "value"])) for c in m.index}
        oaf = int(d.loc[(d.family_id == "taeniid_onco_antigen") & (d.species_tag == t), "n_genes"].iloc[0])
        onc = int(d.loc[(d.family_id == "oncA_like_FnIII_group") & (d.species_tag == t), "n_genes"].iloc[0])
        assert oaf == val["all OAF models"], (t, oaf, val)
        assert onc == val["oncA-like only"] + val["of which mixed"], (t, onc, val)
        n += 1
    figio.note(f"family matrix ({p.parent.name}/{p.name}): OAF and oncA-like counts of {n} gene sets equal")


def product_id(key: str) -> str:
    m = pd.read_csv(figio.REPO / "figures" / "FIGURE_SET_FINAL.tsv", sep="\t").set_index("key")
    return str(m.loc[key, "new_id"])


def table_file(key: str):
    stem = product_id(key)
    for dd in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = dd / f"{stem}.tsv"
        if p.exists():
            return p
    return None


def check_tables(d):
    """ts_census (family x gene set, permissive) and ts_host_panel (signature) print the same counts and rates;
    a family the figure draws as 'not assessed' is reported where the table prints a number"""
    out = []
    p = table_file("ts_census")
    if p is None:
        figio.note("ts_census not rendered: equality not checked")
    else:
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        t = t[t.part.str[:2].isin(["A.", "D."])]
        n = 0
        for r in d[d.block != "host"].itertuples():
            x = t[(t.family == r.family_label) & (t.species == B.species_name(r.species_tag))
                  & (t.gene_set == B.gene_set_label(r.species_tag))]
            assert len(x) == 1, (r.family_label, r.species_tag, len(x))
            x = x.iloc[0]
            if x.perm_n.startswith("not assessed"):
                # the table now prints "not assessed" for the unscored families (WP-7 report): it must be exactly
                # the cells the figure hatches (QA editor pass; the table was regenerated at 09:26)
                assert r.state == "not_assessed", (r.family_id, r.species_tag, x.perm_n, r.state)
                n += 1
                continue
            assert int(x.perm_n.split()[0].replace(",", "")) == r.n_genes, (r.family_id, r.species_tag, x.perm_n)
            assert abs(float(x.perm_10k.replace(",", "")) - r.per_10k_genes) < 0.0015, (r.family_id, x.perm_10k)
            if r.state == "not_assessed":
                out.append((r.family_id, r.species_tag, x.perm_n))
            n += 1
        figio.note(f"ts_census ({p.parent.name}/{p.name}): {n} cells equal (counts and rates)")
    p = table_file("ts_host_panel")
    if p is None:
        figio.note("ts_host_panel not rendered: equality not checked")
    else:
        t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        n = 0
        for r in d[d.block == "host"].itertuples():
            x = t[(t.family == r.family_label) & (t.species == B.species_name(r.species_tag))
                  & (t.gene_set == B.gene_set_label(r.species_tag))]
            assert len(x) == 1, (r.family_label, r.species_tag, len(x))
            x = x.iloc[0]
            assert int(x.n_sig.split()[0].replace(",", "")) == r.n_genes, (r.family_id, r.species_tag, x.n_sig)
            assert abs(float(x.k_sig.replace(",", "")) - r.per_10k_genes) < 0.0015, (r.family_id, x.k_sig)
            n += 1
        figio.note(f"ts_host_panel ({p.parent.name}/{p.name}): {n} cells equal (counts and rates)")
    return out


# ================================================================================================ drawing
def head_label(tag: str) -> str:
    sp = S.species_entry(tag)
    if tag in ("tsol_wbps", "tsol_gb"):
        return fs.species(tag, bold=True) + (", WBPS19" if tag == "tsol_wbps" else ", GenBank")
    return fs.species(tag, bold=sp.focal, short=True)


def group_handles(tags):
    """key of the species-group strip: one swatch per group present, registry order (fs.group_key_handles; seven
    distinct neutral steps, STYLE_AMENDMENTS 14); the genus name italic"""
    out = fs.group_key_handles(tags)
    for h in out:
        if h.get_label() == "Taenia":
            h.set_label(r"$\mathit{Taenia}$")
    return out


def text_mm(fig, s) -> float:
    r = fig.canvas.get_renderer()
    t = fig.text(0, 0, s)
    w = t.get_window_extent(r).width / fig.dpi * 25.4
    t.remove()
    return w


def main():
    fs.use()
    d, cp, tags, unscored = data()
    out = figio.outdir()
    disagreements = check_tables(d)
    for fam in dict.fromkeys(f for f, _t, _v in disagreements):
        vals = sorted({v for f, _t, v in disagreements if f == fam})
        figio.note(f"disagreement with ts_census: {fs.names.adhesion_family(fam)}: the table prints {'/'.join(vals)} "
                   f"in every gene set, the figure 'not assessed' ({unscored[fam]})")

    # ---- rows (y in mm from the top of the first row) and their labels
    blocks = [("adhesion", list(dict.fromkeys(d.loc[d.block == "adhesion", "family_id"]))),
              ("family", list(STUDY_ROWS)),
              ("host", list(dict.fromkeys(d.loc[d.block == "host", "family_id"])))]
    lab = d.drop_duplicates("family_id").set_index("family_id").family_label
    probe, _ = fs.figure(fs.W2, 100, rows=0)
    rows, y = [], 0.0
    block_top = {}
    for k, (b, fams) in enumerate(blocks):
        if k:
            y += BLOCK_GAP
        block_top[b] = y
        for f in fams:
            name = lab[f]
            lines = [name]
            if text_mm(probe, name) > LABEL_MAX:            # one long registry name: two lines, a two-row row
                cut = name.rfind(", ", 0, int(len(name) * 0.62))
                lines = [name[:cut + 1], name[cut + 2:]]
            h = ROW * len(lines)
            rows.append(dict(block=b, family_id=f, y0=y, h=h, lines=lines))
            y += h
    y += COMP_GAP
    comp_y = y
    y += ROW
    body_h = y
    label_w = max(text_mm(probe, ln) for r in rows for ln in r["lines"])
    head_h = max(text_mm(probe, head_label(t)) for t in tags) * 0.7071 + 3.0
    import matplotlib.pyplot as plt
    plt.close(probe)
    x_lab = LEFT + label_w                      # right edge of the row labels
    x_strip = x_lab + 1.2
    x0 = x_strip + STRIP_W + 1.4                # left edge of the cells
    xs = [x0 + PX * (i + 0.5) for i in range(len(tags))]
    right = xs[-1] + 0.7071 * text_mm(plt.figure(), head_label(tags[-1])) + 1.0
    plt.close("all")
    if right > WIDTH_MM - 1.0:
        raise RuntimeError(f"the last head ends at {right:.1f} mm")
    top = 1.3 + head_h + GROUP_STRIP + 1.2
    height = int(5 * np.ceil((top + body_h + KEY_MM) / 5))
    print(f"layout: heads {top:.1f} mm, rows {body_h:.1f} mm, key {KEY_MM} mm -> {height} mm", file=sys.stderr)
    fig, _ = fs.figure(fs.W2, height, rows=0)
    ax = fig.add_axes((0, 1 - (top + body_h) / height, 1, body_h / height))
    ax.set_in_layout(False)
    ax.set_xlim(0, WIDTH_MM)
    ax.set_ylim(body_h, 0)
    ax.axis("off")

    vmax = float(d.loc[d.coloured_by != "", "per_10k_genes"].max())
    sc = fs.scale(fig, QUANTITY, 1.0, vmax, log=True)
    na = S.CELL_STATES["not_assessed"]
    cells = d.set_index(["family_id", "species_tag"])
    for r in rows:
        yc = r["y0"] + r["h"] / 2
        for k, ln in enumerate(r["lines"]):
            ax.text(x_lab, yc + (k - (len(r["lines"]) - 1) / 2) * ROW, ln, ha="right", va="center")
        if r["block"] == "family":
            FM.family_cell(ax, x_strip, yc - CELL_H / 2, STRIP_W, CELL_H, STUDY_ROWS[r["family_id"]])
        for c, t in enumerate(tags):
            v = cells.loc[(r["family_id"], t)]
            xl, yt = xs[c] - CELL_W / 2, yc - CELL_H / 2
            if v.state == "not_assessed":
                p = Rectangle((xl, yt), CELL_W, CELL_H, **na.patch_kw())
                ax.add_patch(p)
            elif v.state == "not_detected":
                ax.text(xs[c], yc, "0", ha="center", va="center_baseline", color=fs.N700)
            elif r["block"] == "family":
                ax.text(xs[c], yc, v.printed, ha="center", va="center_baseline")
            else:
                fc = sc.colour(v.per_10k_genes)
                ax.add_patch(Rectangle((xl, yt), CELL_W, CELL_H, facecolor=fc, edgecolor="none", linewidth=0))
                tt = ax.text(xs[c], yc, v.printed, ha="center", va="center_baseline", color=fs.text_on(fc))
                tt._fs_in_cell = True
    # completeness row (numerals)
    ax.text(x_lab, comp_y + ROW / 2, "complete BUSCO genes (%)", ha="right", va="center")
    for c, t in enumerate(tags):
        ax.text(xs[c], comp_y + ROW / 2, cp.set_index("species_tag").printed[t], ha="center", va="center_baseline")
    # bold block heads at the left edge, just above each block
    for b, _f in blocks:
        # the first head stands in the label column's corner beside the strip: two lines where it would reach it
        hd = BLOCK_HEAD[b]
        if b == blocks[0][0] and text_mm(fig, hd) > x_lab - LEFT:
            hd = hd.replace(" (", "\n(", 1)
        ax.text(LEFT, block_top[b] - 1.0, hd, ha="left", va="bottom", fontweight="bold", linespacing=1.05)
    # species-group strip between the heads and the first row, one cell per column
    for c, t in enumerate(tags):
        g = S.GROUP[S.species_entry(t).group]
        ax.add_patch(Rectangle((xs[c] - CELL_W / 2, -1.2 - GROUP_STRIP), CELL_W, GROUP_STRIP, facecolor=g.colour,
                               edgecolor=g.edge, linewidth=g.edge_lw, clip_on=False))
    fig.draw_without_rendering()
    fs.column_heads(ax, xs, [head_label(t) for t in tags], top=True, gap_pt=(GROUP_STRIP + 2.2) * MM_PT,
                    rotate=True)
    # the one colour bar: vertical, in the empty corner of the label column above the rows (API: colourbar at_mm)
    # above the bar: its two-line title (7.8 mm) and the page pad; below it: the block head of the first block (6 mm)
    bar_len = min(18.0, top - 1.3 - 7.8 - 9.5)
    sc.colourbar(fig, ax, ticks=[1, 10, 100], tick_labels=["1", "10", "100"], length_mm=bar_len,
                 at_mm=(x_lab - 14.0, 9.5 + bar_len / 2), at_from=(0.0, 1.0))
    handles = [TextHandle("0", fs.N700, "not detected"),
               Rectangle((0, 0), 1, 1, **na.patch_kw(), label="not assessed")] + group_handles(tags)
    fs.legend(fig, handles, where="lower center", ncol=4)

    plotted = pd.concat([d.assign(panel="A"), cp.assign(panel="A")], ignore_index=True)
    order = [r["family_id"] for r in rows]
    plotted["row_order"] = plotted.family_id.map({f: i for i, f in enumerate(order)})
    plotted["column_order"] = plotted.species_tag.map({t: i for i, t in enumerate(tags)})
    dis = {(f, t): f"ts_census prints {v}; not scored by the census" for f, t, v in disagreements}
    plotted["table_disagreement"] = [dis.get((f, t), "") for f, t in zip(plotted.family_id, plotted.species_tag)]
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale="FAMILY")
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
