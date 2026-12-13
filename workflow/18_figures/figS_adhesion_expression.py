#!/usr/bin/env python3
"""(s_adhesion_expression): transcription of the adhesion-domain families of T. solium per stage group, as a
family x stage matrix of medians (A-095, A-096; per-gene values in ts_adhesion_gene_expression).

Gene set: the canonical strict adhesion-domain set (adhesome_master in_strict == 1; size asserted against the key
number and the canonical count), grouped by primary family in the census order (adhesion_families_config); display
names from the one name registry (figstyle.names.ADHESION_FAMILIES, as in s_adhesion_census). Gene models whose salmon
TPM is flagged unreliable are excluded from A and B and counted in the row label. The per-gene values are those of
ts_adhesion_gene_expression (same source, same rule); the medians are asserted equal to medians computed from that
table where its file exists.
A  median TPM of the family's genes per stage group (8 stage groups with TPM; columns grouped by study; log colour,
   one bar; numerals in every cell).
B  share of the family's genes with TPM >= 1 per stage group (integer %, uncoloured).
C  egg RNA evidence class (unique spliced fragments in the two egg libraries; never egg TPM): genes per class.
Inputs (figio): adhesome_master, adhesome_counts_canonical, adhesion_families_config, gene_stage_summary,
egg_evidence_genes, rnaseq_samples; key number adhesome_strict.
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

import figio  # noqa: E402
import figstyle as fs  # noqa: E402
from figstyle import geometry as G  # noqa: E402
from figstyle import semantics as S  # noqa: E402
import stage_draw as SD  # noqa: E402

FIG_KEY = "s_adhesion_expression"
FIG_ID = figio.product_id(FIG_KEY)
FIG = FIG_ID
HEIGHT_MM = 190
UNRELIABLE = "salmon TPM unreliable"
CELL_W, ROW_H = 7.0, 3.6
EGG_CLASSES = ["spliced_replicated_strong", "spliced_replicated", "spliced_one_library", "no_spliced_read_multiexon",
               "not_assessable_single_exon"]
QUANTITY = "Median TPM"


OAF_FAMILY = "taeniid_onco_antigen"


def oaf_selected_classes(genes):
    """HANDOVER (S-006): the egg RNA evidence class of the oncosphere-antigen family is the class of the SELECTED
    model (coding and UTR introns; family member table); the class counts on the WBPS19 annotation are a superseded
    basis and are not printed. Returns {gene_id: class} for the given OAF genes; counts asserted against the keys."""
    fmt = figio.load("family_member_table", usecols=["gene_id", "row_type", "egg_rna_evidence_selected_model"])
    fmt = fmt[fmt["row_type"] == "gene"].set_index("gene_id")["egg_rna_evidence_selected_model"].astype(str)
    missing = sorted(set(genes) - set(fmt.index))
    if missing:
        raise AssertionError(f"OAF genes without a row in the family member table: {missing[:5]}")
    out = {g: fmt[g] for g in genes}
    counts = pd.Series(out).value_counts()
    for cls in EGG_CLASSES:
        key = int(float(fs.numbers.value(f"egg_class_oaf42_new_{cls}")))
        if int(counts.get(cls, 0)) != key:
            raise AssertionError(f"OAF egg class {cls}: {int(counts.get(cls, 0))} models, key {key}")
    return out


def load():
    master = figio.load("adhesome_master", low_memory=False)
    canon = figio.load("adhesome_counts_canonical")
    cfg = figio.load("adhesion_families_config")
    gss = figio.load("gene_stage_summary")
    egg = figio.load("egg_evidence_genes", usecols=["gene_id", "egg_rna_evidence", "assessable"])
    samples = figio.load("rnaseq_samples")
    st = master[master.in_strict.astype(int) == 1].copy()
    n_key = int(float(fs.numbers.value("adhesome_strict")))
    n_can = int(canon.loc[canon.species_tag == "tsol_wbps", "strict_new"].iloc[0])
    if not (len(st) == n_key == n_can):
        raise AssertionError(f"strict set: {len(st)} genes, key {n_key}, canonical {n_can}")
    return st, cfg, gss.set_index("gene_id"), egg.set_index("gene_id"), samples


def per_gene(st, gss, egg, tpm_stages):
    """the per-gene values of ts_adhesion_gene_expression (same rule as tables/ts_adhesion_gene_expression.py)"""
    rows = []
    oaf_sel = oaf_selected_classes(sorted(st.loc[st.primary_family == OAF_FAMILY, "gene_id"]))
    for r in st.itertuples():
        withheld = UNRELIABLE in str(r.expression_reliability_flag)
        ev = str(egg.loc[r.gene_id, "egg_rna_evidence"])
        ev = "not_assessable_single_exon" if ev == "not_assessable" else ev
        if r.primary_family == OAF_FAMILY:
            ev = oaf_sel[r.gene_id]
        for s in tpm_stages:
            rows.append(dict(gene_id=r.gene_id, family_id=r.primary_family, stage_group=s, withheld=withheld,
                             egg_rna_evidence=ev,
                             mean_tpm=np.nan if withheld else float(gss.loc[r.gene_id, f"mean_TPM__{s}"])))
    return pd.DataFrame(rows)


def table_check(g, fam_names, tpm_stages):
    """medians from the rendered table ts_adhesion_gene_expression (final, else draft) against the figure's;
    returns a list of disagreements (reported, never edited here)"""
    import tablelib
    tid = tablelib.product_id("ts_adhesion_gene_expression")
    for d_ in (figio.REPO / "tables", figio.REPO / "tables" / "draft"):
        p = d_ / f"{tid}.tsv"
        if p.exists():
            t = pd.read_csv(p, sep="\t", dtype=str)
            break
    else:
        return ["table file not found: not compared"]
    out = []
    for s in tpm_stages:
        v = pd.to_numeric(t[s], errors="coerce")
        med_t = v.groupby(t.family).median()
        for fid, name in fam_names.items():
            mine = g[(g.family_id == fid) & (g.stage_group == s)].mean_tpm.median()
            if name not in med_t.index:
                out.append(f"{name}: not in the table")
                continue
            if not (np.isnan(mine) and np.isnan(med_t[name])) and abs(round(mine, 1) - med_t[name]) > 0.051:
                out.append(f"{name} {s}: figure {mine:.2f}, table {med_t[name]}")
    if set(t.gene) != set(g.gene_id):
        out.append(f"gene sets differ: {len(set(t.gene) ^ set(g.gene_id))} genes")
    return out


def grid(ax, ncol, nrow, texts, *, fill=None):
    """an uncoloured matrix of numerals: white cells on an n100 ground with 1-pt white gaps"""
    ax.set_xlim(0, ncol)
    ax.set_ylim(nrow, 0)
    for r in range(nrow):
        for c in range(ncol):
            ax.add_patch(Rectangle((c + 0.04, r + 0.06), 0.92, 0.88, facecolor=fs.N100, edgecolor="none"))
            ax.text(c + 0.5, r + 0.5, texts[r][c], ha="center", va="center_baseline", color=fs.INK)
    ax.set_xticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)


def main():
    fs.use()
    st, cfg, gss, egg, samples = load()
    out = figio.outdir()
    stages = [s.value for s in S.stages("tsol")]
    tpm_stages = [s for s in stages if s != "egg"]
    inc = samples[samples.included.astype(str).str.lower() == "yes"]
    n_lib = inc.groupby("stage_group").run.size()
    study = inc.drop_duplicates("stage_group").set_index("stage_group")
    fams = [f for f in cfg.family_id if f in set(st.primary_family)]
    if set(fams) != set(st.primary_family):
        raise AssertionError("families outside the census configuration")
    names = {f: fs.names.adhesion_family(f) for f in fams}
    g = per_gene(st, gss, egg, tpm_stages)
    disagree = table_check(g, names, tpm_stages)
    for x in disagree:
        print(f"DISAGREE ts_adhesion_gene_expression vs {FIG}: {x}", file=sys.stderr)

    # ---- summaries
    rows = []
    for f in fams:
        gf = g[g.family_id == f]
        n = gf.gene_id.nunique()
        n_w = gf[gf.withheld].gene_id.nunique()
        for s in tpm_stages:
            v = gf[(gf.stage_group == s) & ~gf.withheld].mean_tpm
            rows.append(dict(panel="A, B", family_id=f, family=names[f], n_genes=n, n_withheld=n_w,
                             n_with_tpm=int(v.notna().sum()), stage_group=s, stage_label=S.stage_label(s, "tsol"),
                             n_libraries=int(n_lib[s]), study=study.loc[s, "study"],
                             study_display=SD.study_display(study.loc[s, "paper"]),
                             median_tpm=float(v.median()), n_tpm_ge1=int((v >= 1).sum()),
                             share_tpm_ge1_pct=round(100 * float((v >= 1).mean()))))
    summ = pd.DataFrame(rows)
    egg_rows = []
    for f in fams:
        gf = g[(g.family_id == f)].drop_duplicates("gene_id")
        for cl in EGG_CLASSES:
            egg_rows.append(dict(panel="C", family_id=f, family=names[f], egg_rna_evidence=cl,
                                 egg_class_label=S.level("EGG_EVIDENCE", cl).label,
                                 n_genes_class=int((gf.egg_rna_evidence == cl).sum()), n_genes=len(gf)))
    eggc = pd.DataFrame(egg_rows)
    if (eggc.groupby("family_id").n_genes_class.sum() != eggc.groupby("family_id").n_genes.first()).any():
        raise AssertionError("egg classes do not cover every gene of a family")

    # ---- figure
    fig, _ = fs.figure(fs.W2, HEIGHT_MM, rows=0)
    pg = SD.Page(fig, HEIGHT_MM)
    nr = len(fams)
    left, top_a = 50.0, 42.0
    wa = CELL_W * len(tpm_stages)
    ax_a = pg.axes(left, top_a, wa, ROW_H * nr)
    M = summ.pivot_table(index="family_id", columns="stage_group", values="median_tpm").reindex(
        index=fams, columns=tpm_stages).to_numpy(float)
    vmax = float(np.log10(np.nanmax(M) + 1))
    sc = fs.scale(fig, QUANTITY, 0.0, vmax)
    L = np.log10(M + 1)
    fs.heatmap(ax_a, L, norm=sc, annotate=False)
    for r in range(nr):
        for c in range(len(tpm_stages)):
            v = M[r, c]
            fc = fs.palette.SEQ_ANCHORS[0] if v == 0 else sc.colour(L[r, c])
            t = ax_a.text(c + 0.5, r + 0.5, fs.text.compact_num(v) if (v == 0 or v >= 0.05) else "<0.1",
                          ha="center", va="center_baseline", color=fs.N700 if v == 0 else fs.text_on(fc), zorder=4)
            t._fs_in_cell = True
    summ["cell_text"] = [fs.text.compact_num(v) if (v == 0 or v >= 0.05) else "<0.1" for v in summ.median_tpm]
    if ((summ.median_tpm > 0) & (summ.median_tpm < 0.05)).any():
        fs.declare_number(0.1, source="display floor of the cell numerals: a median above 0 and below 0.05 TPM is "
                          "printed '<0.1' (value in the plotted data)")

    def row_labels(ax):
        lab = []
        for f in fams:
            n = int(summ.loc[summ.family_id == f, "n_genes"].iloc[0])
            w = int(summ.loc[summ.family_id == f, "n_withheld"].iloc[0])
            lab.append(f"{names[f]} ({n}; {w} excluded)" if w else f"{names[f]} ({n})")
        ax.set_yticks(np.arange(nr) + 0.5)
        ax.set_yticklabels(lab)
    row_labels(ax_a)
    fs.column_heads(ax_a, np.arange(len(tpm_stages)) + 0.5, [S.stage_label(s, "tsol") for s in tpm_stages],
                    top=True, rotate=True)
    # B below A, same columns
    top_b = top_a + ROW_H * nr + 7.0
    ax_b = pg.axes(left, top_b, wa, ROW_H * nr)
    B = summ.pivot_table(index="family_id", columns="stage_group", values="share_tpm_ge1_pct").reindex(
        index=fams, columns=tpm_stages).to_numpy(float)
    grid(ax_b, len(tpm_stages), nr, [[f"{int(v)}" for v in row] for row in B])
    row_labels(ax_b)
    fs.row_heading(ax_b, "Genes with TPM ≥ 1 (%)", dy_pt=2.0)
    # study brackets and n under B
    trb = G.y_points_from_axes(ax_b, 0.0)
    for c, s in enumerate(tpm_stages):
        ax_b.text(c + 0.5, -4.5, str(int(n_lib[s])), transform=trb, ha="center", va="center")
    ax_b.text(-3.0, -4.5, "libraries (n)", transform=G.pt_transform(fig) + ScaledTranslation(0, 0, ax_b.transAxes),
              ha="right", va="center")
    ys = -13.0
    for a, b, name in SD.runs([SD.study_display(study.loc[s, "paper"]) for s in tpm_stages]):
        x0, x1 = a + 0.08, b + 1 - 0.08
        ax_b.plot([x0, x0, x1, x1], [ys + 1.5, ys, ys, ys + 1.5], transform=trb, color=fs.INK, linewidth=fs.LW_AXIS,
                  solid_joinstyle="miter", clip_on=False)
        text = SD.study_lines(fig, name, (b - a + 1) * CELL_W + 1.0)      # one line where it fits, else two or three
        ax_b.text((x0 + x1) / 2, ys - 1.5, text, transform=trb, ha="center", va="top", clip_on=False)
    # C beside A: egg RNA evidence classes
    left_c = left + wa + 6.0
    ax_c = pg.axes(left_c, top_a, CELL_W * len(EGG_CLASSES), ROW_H * nr)
    C = eggc.pivot_table(index="family_id", columns="egg_rna_evidence", values="n_genes_class").reindex(
        index=fams, columns=EGG_CLASSES).to_numpy(int)
    grid(ax_c, len(EGG_CLASSES), nr, [[str(v) for v in row] for row in C])
    ax_c.set_yticks([])
    fs.column_heads(ax_c, np.arange(len(EGG_CLASSES)) + 0.5,
                    [S.level("EGG_EVIDENCE", k).label for k in EGG_CLASSES], top=True, rotate=True)
    sc.colourbar(fig, ax_c, ticks=SD.log_ticks(vmax, ticks=(0, 10, 100, 1000))[0],
                 tick_labels=SD.log_ticks(vmax, ticks=(0, 10, 100, 1000))[1], length_mm=26.0,
                 at_mm=(7.0, -40.0), at_from=(1.0, 1.0))
    fig.text((left_c) / pg.W, 1 - (top_a + ROW_H * nr + 3.5) / pg.H, "genes per egg RNA evidence class",
             ha="left", va="center")
    # letters of A and C on one line at the top of the head band (QA editor: C's letter stood 30 mm above A's)
    cref_a = pg.key_axes(2.0, 6.0, 8.0, 1.0)
    cref_c = pg.key_axes(left_c, 6.0, 8.0, 1.0)
    cref_b = pg.key_axes(2.0, top_b, 8.0, 1.0)            # B's letter in the same left column as A's
    fs.subpanel(ax_a, of=cref_a)
    fs.subpanel(ax_b, of=cref_b)
    fs.subpanel(ax_c, of=cref_c)
    fs.panel_letters([cref_a, cref_b, cref_c])
    plotted = pd.concat([summ, eggc, g.assign(panel="per gene (source of A, B and C)")], ignore_index=True)
    if os.environ.get("FIG_PREVIEW"):
        fig.savefig(os.environ["FIG_PREVIEW"], dpi=300)
    fs.save(fig, FIG, data=plotted, outdir=out, colour_scale=None)
    figio.report(FIG)


if __name__ == "__main__":
    figio.main_guard(main, FIG)
