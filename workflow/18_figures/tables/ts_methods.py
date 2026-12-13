"""ts_methods - Differential expression and the contrasts; annotation crosswalk; compute resources (Methods tables).

Three files in the submission:
  TableS26.tsv / .md / .docx    differential expression: the Markdown/DOCX list the contrasts (study, groups, design,
                                genes tested, shrinkage, note); the TSV holds one row per gene and contrast with
                                baseMean, log2 fold change (shrunken) and its standard error. p and adjusted p
                                columns of the source (pvalue, padj, pvalue_lfc1, padj_lfc1, svalue, stat) are not
                                printed.
  TableS26_crosswalk.tsv / .md  GenBank (GCA_001870725.1) gene -> WBPS19 gene crosswalk, validated
  part D                        time and memory per stage of the regeneration from cached intermediate files
                                (registry 'stage_timing' = manifests/regeneration_timings.tsv, data handover)
Inputs (registry names): de_results, tsol_gb_crosswalk, stage_timing.
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _suppB as B  # noqa: E402
from _suppB import NA, figio, fx, tablelib  # noqa: E402
import tablelib  # noqa: E402
import textlib  # noqa: E402

KEY = "ts_methods"
TID = tablelib.product_id(KEY)   # file / product id from figures/FIGURE_SET_FINAL.tsv
TIMING_IN = ["step_id", "stage", "start", "wall_s", "user_s", "sys_s", "max_rss_kb", "threads", "exit"]
TIMING_COLS = ["stage", "steps", "wall_min", "cpu_min", "max_memory_gb", "threads"]
# stage code of manifests/regeneration_timings.tsv -> words (an unknown code is an error)
TIMING_STAGE = {"06_expression": "Expression, Taenia solium RNA-seq", "08_adhesome": "Adhesion-domain repertoire",
                "08b_outgroups": "Outgroup gene sets", "09_orthology": "Orthology and synteny",
                "09b_round1_screens": "Family screens", "11_integration": "Integration of the modules",
                "11a_gene_models": "Gene models of the family", "12_reads": "Read-based analyses",
                "13_xspecies_expression": "Expression in other taeniids",
                "14_host_interface": "Host-interface comparator families", "15_structure": "Structure prediction",
                "17_conservation": "Conservation of the named antigens",
                "-": "Verification of the outputs; manifests"}
SUM_COLS = ["study", "contrast", "numerator", "denominator", "design", "n_genes", "shrinkage", "note"]
SUM_LABELS = {"study": "Study", "contrast": "Contrast", "numerator": "Numerator group", "denominator":
              "Denominator group", "design": "Design formula", "n_genes": "Genes in the comparison (n)",
              "shrinkage": "Fold-change shrinkage", "note": "Use"}
GENE_COLS = ["study", "contrast", "gene", "base_mean", "log2fc", "lfc_se"]
GENE_LABELS = {"study": "Study", "contrast": "Contrast", "gene": "WBPS19 gene", "base_mean": "Mean normalised count",
               "log2fc": "log2 fold change (shrunken)", "lfc_se": "Standard error of the log2 fold change"}
RELATION = {"identical": "identical protein", "confirmed_variant": "same gene; protein differs",
            "new_link": "linked by sequence only (no locus-tag link)",
            "ambiguous_paralog": "ambiguous between near-identical copies",
            "no_wbps_counterpart": "no WBPS19 counterpart", "relinked": "re-linked by sequence",
            "gb_spans_multiple_wbps_genes": "GenBank model spans several WBPS19 genes",
            "locus_tag_only": "locus tag only (no sequence support)"}
CW_COLS = ["gb_gene", "gb_protein", "len_gb", "wbps_gene", "partners", "relation"]
CW_LABELS = {"gb_gene": "GenBank gene", "gb_protein": "GenBank protein", "len_gb": "Protein length (aa)",
             "wbps_gene": "WBPS19 gene", "partners": "Further WBPS19 genes", "relation": "Relation"}


GROUP_WORDS = {"PRE": "before evagination", "EV": "evaginating", "POST": "after evagination",
               "TApos": "with TA", "TAneg": "without TA", "NC": "not cultured",
               "racemose": "racemose cyst, bladder wall", "racemose_cyst_bladderwall": "racemose cyst, bladder wall",
               "vesicular": "vesicular cyst, bladder wall", "vesicular_cyst_bladderwall": "vesicular cyst, bladder wall",
               "scolex": "scolex"}


def group_words(code: str) -> str:
    """a group code of the source study in words: 'PRE TAneg' -> 'before evagination, without TA'"""
    c = str(code).strip()
    if c in GROUP_WORDS:
        return GROUP_WORDS[c]
    parts = [GROUP_WORDS.get(x, x.replace("_", " ")) for x in c.replace("_", " ").split()]
    return ", ".join(parts)


def words(code: str) -> str:
    """a contrast code in words: 'EV_TAneg_vs_PRE_TAneg' -> 'evaginating, without TA against before evagination,
    without TA'; 'EV_vs_PRE_adjTA' -> '... (adjusted for TA)'; '..._paired' -> '... (paired)'"""
    c = str(code)
    tail = ""
    for suf, w in (("_adjTA", " (adjusted for TA)"), ("_adjPhase", " (adjusted for phase)"), ("_paired", " (paired)")):
        if c.endswith(suf):
            c, tail = c[:-len(suf)], w
    m = __import__("re").match(r"^(TApos)_vs_(TAneg)_at_(PRE|EV|POST)$", c)
    if m:
        return f"with TA against without TA, {GROUP_WORDS[m.group(3)]}" + tail
    if "_vs_" in c:
        num, den = c.split("_vs_", 1)
        return f"{group_words(num)} against {group_words(den)}" + tail
    return group_words(c) + tail


def study_words(code: str) -> str:
    """'CastanedaCarpio2025_activation' -> 'Castaneda-Carpio et al. 2025 (cysticercus activation)': the one study form
    of the name registry (figstyle/data/studies.tsv via textlib.study_name) and the comparison set"""
    rest = str(code).partition("_")[2]
    what = {"activation": "cysticercus activation", "cysttypes": "cyst types"}.get(rest, rest.replace("_", " "))
    return f"{textlib.study_name(code)} ({what})"


def use_note(s: str) -> str:
    s = str(s)
    if s.startswith("inferential (within-study"):
        return "within one study; at least 3 libraries per group"
    if s.startswith("inferential within study; NOTE host confounded"):
        return "within one study; host and cyst type confounded (racemose cysts from human surgery)"
    if s.startswith("sensitivity analysis; pairing inferred"):
        return "sensitivity analysis: pairing of libraries inferred from replicate numbering, not verifiable"
    raise ValueError(f"unknown inference note {s!r}")


def write_extra(name: str, df, labels: dict, title: str, foot: tuple, fmts: dict, outdir: Path, display=None):
    """further file of the product: TableS26_<name>.tsv (every row) and .md (display rows if given), written through
    tablelib (wording check, cell states) into temporary directories"""
    d, s = B.finalize(df)
    with tempfile.TemporaryDirectory() as td, tempfile.TemporaryDirectory() as td2:
        tablelib.write_table(TID, d, cell_states=s, outdir=td, title=title, footnotes=foot, column_labels=labels,
                             number_formats=fmts, docx=False)
        shutil.copyfile(Path(td) / f"{TID}.tsv", outdir / f"{TID}_{name}.tsv")
        md_dir = td
        if display is not None:
            dd, ds = B.finalize(display)
            tablelib.write_table(TID, dd, cell_states=ds, outdir=td2, title=title,
                                 footnotes=foot + ("Full table in the TSV file.",), column_labels=labels,
                                 number_formats=fmts, docx=False)
            md_dir = td2
        shutil.copyfile(Path(md_dir) / f"{TID}.md", outdir / f"{TID}_{name}.md")


def main():
    de = figio.load("de_results", usecols=["study", "contrast", "numerator", "denominator", "design", "gene",
                                           "baseMean", "log2FC", "lfcSE", "lfc_shrinkage", "inference"])
    cw = figio.load("tsol_gb_crosswalk")
    timing = None
    try:
        timing = figio.load("stage_timing")
    except figio.PendingInput as e:
        figio.mark_draft(f"third file (compute resources, stage timing) pending: {e.name}: {e.reason}")
        print(f"WARNING {TID}: {e.name} pending; TableS26_compute not written", file=sys.stderr)

    g = de.groupby(["study", "contrast"], sort=False)
    summ = []
    for (study, contrast), x in g:
        r = x.iloc[0]
        summ.append(dict(study=study_words(study), contrast=words(contrast), numerator=group_words(r.numerator),
                         denominator=group_words(r.denominator), n_genes=int(x["gene"].nunique()),
                         shrinkage=str(r.lfc_shrinkage), note=use_note(r.inference)))
    disp = B.frame(summ, ["study", "contrast", "numerator", "denominator", "n_genes", "shrinkage", "note"])
    genes = B.frame([dict(study=study_words(r.study), contrast=words(r.contrast), gene=r.gene,
                          base_mean=fx(r.baseMean, 1), log2fc=fx(r.log2FC, 3), lfc_se=fx(r.lfcSE, 3))
                     for r in de.itertuples()], GENE_COLS)
    unknown = sorted(set(cw["validated_relation"]) - set(RELATION))
    if unknown:
        raise ValueError(f"unknown crosswalk relations {unknown}")
    rows = []
    for r in cw.itertuples():
        partners = [p for p in str(r.validated_partners).split(";")
                    if p.strip() and p not in ("nan", "none", str(r.validated_wbps_gene))]
        rows.append(dict(gb_gene=r.tsol_gb_gene, gb_protein=r.tsol_gb_protein, len_gb=int(r.len_gb),
                         wbps_gene=r.validated_wbps_gene if isinstance(r.validated_wbps_gene, str) and
                         r.validated_wbps_gene not in ("", "none") else NA,
                         partners="; ".join(partners) if partners else NA,
                         relation=RELATION[r.validated_relation]))
    cwf = B.frame(rows, CW_COLS)
    counts = cw["validated_relation"].value_counts()
    keep = ~cw["validated_relation"].isin(["identical", "confirmed_variant"]).values
    parts = []
    d, st = B.finalize(disp)
    parts.append(tablelib.Part(df=d, cell_states=st, title="A. Differential expression: the contrasts", group_column="study",
                               column_labels={"study": "Study", "contrast": "Contrast", "numerator": "Numerator group",
                                              "denominator": "Denominator group", "n_genes": "Genes (n)",
                                              "shrinkage": "Fold-change shrinkage", "note": "Use"}))
    d, st = B.finalize(genes)
    parts.append(tablelib.Part(df=d, cell_states=st, title="B. Differential expression: per-gene results",
                               column_labels=GENE_LABELS, identifier_columns=("gene",),
                               number_formats={c: B.fx_format for c in ("base_mean", "log2fc", "lfc_se")},
                               column_notes={"study": "study and its comparison set", "contrast": "contrast in words",
                                             "gene": "WBPS19 gene", "base_mean": "mean normalised count",
                                             "log2fc": "shrunken log2 fold change, numerator against denominator",
                                             "lfc_se": "standard error of the log2 fold change"},
                               printed="dictionary"))
    d, st = B.finalize(cwf)
    dd, dst = B.finalize(cwf[keep].reset_index(drop=True))
    parts.append(tablelib.Part(df=d, cell_states=st, title="C. GenBank annotation (GCA_001870725.1) to WBPS19 gene "
                                                           "crosswalk", column_labels=CW_LABELS,
                               identifier_columns=("gb_gene", "gb_protein", "wbps_gene", "partners"),
                               printed=dd, printed_states=dst))
    if timing is not None:
        # HANDOVER: stage_timing = manifests/regeneration_timings.tsv (one row per step and run of the regeneration
        # from cached intermediate files). Per stage: the latest successful run of every step.
        miss = [c for c in TIMING_IN if c not in timing.columns]
        if miss:
            raise figio.PendingInput("stage_timing", f"columns missing {miss}; found {list(timing.columns)}")
        ok = timing[timing["exit"].astype(int) == 0].sort_values("start").groupby("step_id", sort=False).tail(1)
        unknown = sorted(set(ok["stage"].astype(str)) - set(TIMING_STAGE))
        if unknown:
            raise ValueError(f"stage_timing: stage codes without words {unknown}")
        if int(ok["threads"].max()) != 1 or int(ok["threads"].min()) != 1:
            raise ValueError("stage_timing: a step ran on more than one thread; the footnote says one thread")
        trows = []
        for code in TIMING_STAGE:
            x = ok[ok["stage"].astype(str) == code]
            if x.empty:
                continue
            trows.append(dict(stage=TIMING_STAGE[code], steps=int(x["step_id"].nunique()),
                              wall_min=fx(float(x["wall_s"].sum()) / 60.0, 1),
                              cpu_min=fx(float((x["user_s"] + x["sys_s"]).sum()) / 60.0, 1),
                              max_memory_gb=fx(float(x["max_rss_kb"].max()) / 1048576.0, 1),
                              threads=int(x["threads"].max())))
        n_steps = int(ok["step_id"].nunique())
        wall_total = float(ok["wall_s"].sum()) / 60.0
        tf = B.frame(trows, TIMING_COLS)
        d, st = B.finalize(tf)
        parts.append(tablelib.Part(df=d, cell_states=st,
                                   title="D. Regeneration of the results from cached intermediate files: time and "
                                         "memory per stage",
                                   column_labels={"stage": "Stage", "steps": "Steps (n)",
                                                  "wall_min": "Wall time (min)", "cpu_min": "CPU time (min)",
                                                  "max_memory_gb": "Peak memory of a step (GB)",
                                                  "threads": "Threads per step"},
                                   number_formats={c: B.fx_format for c in ("wall_min", "cpu_min", "max_memory_gb")}))
    foot = (
        f"Parts A and B: {len(summ)} contrasts of {de['study'].nunique()} studies; one row per gene and contrast in part "
        "B. Contrasts compare groups within one study only; no contrast crosses studies. Groups as defined by the "
        "source study: before, during and after evagination, with or without TA treatment, and cysticerci not "
        "cultured; cyst types as in {ref:t_material}.",
        f"Part C: {len(cwf):,} GenBank genes; relations: " + "; ".join(f"{RELATION[k]} {int(v):,}"
                                                                     for k, v in counts.items()) +
        ". The printed part lists the genes whose relation is neither an identical protein nor the same gene; a dash: "
        "no WBPS19 counterpart or no further partner.",
    )
    if timing is not None:
        foot = foot + (
            f"Part D: the regeneration of every result table from cached intermediate files ({n_steps} steps, "
            f"{wall_total:.1f} min wall time in all), each step on one "
            "CPU thread; per stage, the times of the latest successful run of every step are summed and the peak "
            "memory is that of the step using most. The steps that produce the cached files (genome searches, read "
            "mapping, quantification) are not included; their recorded run times are in the repository README.",)
    tablelib.write_table(TID, parts=parts, title="Differential expression and contrasts; annotation crosswalk; "
                                                 "compute resources", footnotes=foot,
                         abbreviations="TA, treatment of the cysticerci as defined by the source study")


if __name__ == "__main__":
    figio.main_guard(main, TID)
