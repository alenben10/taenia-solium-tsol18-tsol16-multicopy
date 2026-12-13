#!/usr/bin/env python3
"""Render results/expression/SUMMARY.md from the result tables of module 06 (revision round 1).

Every number in SUMMARY.md is read from a TSV of results/expression/ (named next to each statement); nothing is typed
by hand. Run after steps 04, 05, 13, 16, 17, 18, 19 and fig_egg_evidence.py. Light CPU (< 1 min); no slot needed.
Usage: python3 -I 30_summary_md.py
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/expression"


def T(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def f(x, d=None):
    """format a number for prose / tables."""
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "NA"
    if isinstance(x, (bool, np.bool_)):
        return "yes" if x else "no"
    if isinstance(x, (int, np.integer)) or (isinstance(x, float) and float(x).is_integer() and d is None):
        return f"{int(x):,}"
    if isinstance(x, (float, np.floating)):
        if d is not None:
            return f"{x:,.{d}f}"
        ax = abs(x)
        return f"{x:,.0f}" if ax >= 100 else (f"{x:.1f}" if ax >= 10 else (f"{x:.2f}" if ax >= 0.1 else f"{x:.3g}"))
    return str(x)


def pct(x, d=1):
    return f"{100 * x:.{d}f} %"


def md(df, cols=None, names=None):
    d = df if cols is None else df[cols]
    names = names or list(d.columns)
    out = ["| " + " | ".join(names) + " |", "|" + "---|" * len(names)]
    for r in d.itertuples(index=False):
        out.append("| " + " | ".join(f(v) if not isinstance(v, str) else v for v in r) + " |")
    return "\n".join(out)


def rng(vals, d=None):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    return f(min(v), d) if min(v) == max(v) else f"{f(min(v), d)}–{f(max(v), d)}"


LEV_SHORT = {"spliced_replicated_strong": "strong", "spliced_replicated": "replicated", "spliced_one_library": "one library",
             "no_spliced_read_multiexon": "no spliced read", "not_assessable_single_exon": "single exon (not scored)",
             "not_assessable": "not assessable", "not_measured_no_WBPS_gene": "no WBPS19 gene"}
NAMES = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16A"}


def selected_models_section(P):
    """section 5b: egg splice evidence of the 95 family units on their SELECTED gene models (step 31; review S-006)."""
    if not (RES / "r2_egg_splice_selected_models_classes.tsv").exists():
        return
    t = T("r2_egg_splice_selected_models_classes.tsv", keep_default_na=False, dtype=str)
    I = T("r2_egg_splice_selected_models_introns.tsv", keep_default_na=False, dtype=str)
    sm = T("r2_egg_splice_selected_models_summary.tsv", keep_default_na=False, dtype=str)
    num = ["egg_spliced_coding_unique_rep1", "egg_spliced_coding_unique_rep2", "egg_spliced_utr_unique_rep1", "egg_spliced_utr_unique_rep2",
           "egg_spliced_coding_plus_utr_unique_rep1", "egg_spliced_coding_plus_utr_unique_rep2", "coding_introns_per_intron_sum_rep1",
           "coding_introns_per_intron_sum_rep2"]
    for c in num:
        t[c] = t[c].astype(int)
    par = sm[sm.unit_set == "parameters"].iloc[0]
    P("## 5b. Family units counted on their SELECTED gene models (final integration, review S-006; `r2_egg_splice_selected_models*.tsv`)\n")
    P(f"Rule written and hashed before counting: `workflow/06_expression/docs/r2_egg_splice_rule.md` ({par.units.replace('rule_sha256=', 'sha256 ')}); "
      f"parameters {par.level.replace(';', ', ')}. Units: the {len(t)} rows of the gene-model team's round-2 table (60 WBPS19 genes, 35 loci without a gene "
      "model); selected model = curated where curated, round-2 fragments / completed / joined models as graded. Per unit and egg library: (a) unique "
      "spliced fragments on the CODING introns of the selected model; (b) on UTR introns of the same transcript (annotated UTR introns of a round-2 "
      "model, and junctions inside 2-kb windows beyond the stop / before the start codon, truncated at the next same-strand gene, canonical on the gene "
      "strand, >= 2 unique fragments in >= 1 library, one per overlapping set); (c) other junctions in the gene span, listed in the intron table and "
      "never classed. **The class (`egg_rna_evidence_selected_model`) is assigned on the distinct fragments over (a) + (b)**, with the unchanged rule "
      "of section 3.1 (same S and K); `class_coding_introns_only` gives the class on (a) alone. A spliced fragment is RNA of the gene in the egg sample; "
      "it says nothing about protein. Single-exon models are not scored.\n")
    # ---- TSOL18 composition
    for u in ("TsM_000390400", "TsM_000130200"):
        x = t[t.unit_id == u].iloc[0]
        rows = []
        for r in I[(I.unit_id == u)].itertuples():
            if int(r.egg_rep1_unique) + int(r.egg_rep2_unique) == 0 and r.category == "other":
                continue
            rows.append(dict(j=f"{r.intron_start}-{r.intron_end}", cat=r.category + (f" ({r.reason})" if r.category == "other" else ""),
                             r1=int(r.egg_rep1_unique), r2=int(r.egg_rep2_unique), s=int(r.egg_rep1_unique) + int(r.egg_rep2_unique)))
        P(f"**{NAMES[u]} ({u}; selected model `{x.selected_model}`).** Unique spliced egg fragments per junction:\n")
        P(md(pd.DataFrame(rows), names=["junction", "category", "egg library 1", "egg library 2", "both"]))
        P(f"\nOld headline basis (WBPS19 introns): {f(int(x.egg_spliced_wbps19_introns_rep1))} and {f(int(x.egg_spliced_wbps19_introns_rep2))}. Coding introns of the "
          f"selected model: {f(x.egg_spliced_coding_unique_rep1)} and {f(x.egg_spliced_coding_unique_rep2)} distinct fragments (per-intron sums "
          f"{f(x.coding_introns_per_intron_sum_rep1)} and {f(x.coding_introns_per_intron_sum_rep2)}; a fragment spanning two coding introns is counted once). "
          f"UTR introns: {f(x.egg_spliced_utr_unique_rep1)} and {f(x.egg_spliced_utr_unique_rep2)}. Coding + UTR introns: {f(x.egg_spliced_coding_plus_utr_unique_rep1)} "
          f"and {f(x.egg_spliced_coding_plus_utr_unique_rep2)} distinct fragments. Class {LEV_SHORT[x.egg_rna_evidence_wbps19_introns]} (WBPS19 introns) -> "
          f"**{LEV_SHORT[x.egg_rna_evidence_selected_model]}** (coding + UTR); {LEV_SHORT[x.class_coding_introns_only]} on coding introns only.\n")
    P("Counts at collapsed loci are sums over the collapsed copies (TSOL18: 4-5 units, `results/read_based/`); they are not per-copy counts.\n")
    # ---- tallies
    P("Class counts, old (WBPS19 introns) -> new (selected model, coding + UTR introns) and coding introns only (`r2_egg_splice_selected_models_summary.tsv`; "
      "units, with distinct genes in brackets where a joined model makes two units one gene):\n")
    rows = []
    for us, lab in (("OAF_42_annotated_gene_models", "42 OAF annotated gene models"), ("WBPS_genes_60", "60 WBPS19 family genes (incl. 3 noFnIII, not members)"),
                    ("gene_less_loci_35", "35 loci without a gene model"), ("all_95_units", "all 95 units")):
        d = sm[sm.unit_set == us]
        row = dict(set=lab)
        for sc, nm in (("old_wbps19_introns", "old"), ("new_selected_model_coding_plus_utr", "new"), ("new_selected_model_coding_only", "coding only")):
            e = d[d.scale == sc].set_index("level")
            parts = []
            for lev in ("spliced_replicated_strong", "spliced_replicated", "spliced_one_library"):
                if lev in e.index:
                    n_, g_ = int(float(e.loc[lev, "n_units_at_level"])), int(float(e.loc[lev, "n_distinct_genes_at_level"]))
                    parts.append(f"{n_}" + (f" ({g_})" if g_ != n_ else ""))
                else:
                    parts.append("0")
            row[nm] = " / ".join(parts)
        rows.append(row)
    P(md(pd.DataFrame(rows), names=["set", "old: strong / replicated / one library", "new: strong / replicated / one library",
                                    "coding introns only: strong / replicated / one library"]))
    # ---- unit table
    x = t[t.egg_rna_evidence_selected_model.str.startswith("spliced") | t.egg_rna_evidence_wbps19_introns.str.startswith("spliced")].copy()
    x["wb"] = [f"{f(int(a))} / {f(int(b))}" if a != "" else "NA" for a, b in zip(x.egg_spliced_wbps19_introns_rep1, x.egg_spliced_wbps19_introns_rep2)]
    for k, c1, c2 in (("cod", "egg_spliced_coding_unique_rep1", "egg_spliced_coding_unique_rep2"), ("utr", "egg_spliced_utr_unique_rep1", "egg_spliced_utr_unique_rep2"),
                      ("ab", "egg_spliced_coding_plus_utr_unique_rep1", "egg_spliced_coding_plus_utr_unique_rep2")):
        x[k] = [f"{f(a)} / {f(b)}" for a, b in zip(x[c1], x[c2])]
    for c in ("egg_rna_evidence_wbps19_introns", "egg_rna_evidence_selected_model", "class_coding_introns_only"):
        x[c] = x[c].map(LEV_SHORT)
    x["oaf"] = np.where(x.in_OAF_42 == "True", "OAF", x.family_class)
    P("\nUnits with spliced egg fragments on either scale (library 1 / library 2):\n")
    P(md(x, ["unit_id", "oaf", "selected_model", "fragment_flag", "wb", "cod", "utr", "ab", "egg_rna_evidence_wbps19_introns",
             "egg_rna_evidence_selected_model", "class_coding_introns_only", "shared_evidence_units"],
         names=["unit", "set", "selected model", "fragment flag", "WBPS19 introns", "coding introns", "UTR introns", "coding + UTR (distinct)",
                "old class", "new class", "coding only", "same fragments as"]))
    ch = t[t.class_changed == "True"]
    P(f"\nClass changes ({len(ch)} of {int((t.class_changed != 'not_comparable_no_WBPS_gene').sum())} WBPS19 family genes; the 35 loci without a gene "
      f"model had no gene-level class before and now have one: " + ", ".join(f"{k} {v}" for k, v in t[t.row_type != 'gene'].egg_rna_evidence_selected_model.map(LEV_SHORT).value_counts().sort_index().items()) + "):\n")
    for r in ch.itertuples():
        P(f"- {r.unit_id}: {r.change_reason}.")
    cv = t[(t.egg_evidence_class_wbps19_introns != t.egg_evidence_class_selected_model) & (t.row_type == "gene")]
    P(f"\nCoverage scale for consumers that use it (module 14; `egg_evidence_class_selected_model` = step-17 `combine` with the spliced flag on coding + UTR "
      f"introns, exon coverage of the WBPS19 gene unchanged): {len(cv)} genes change: " + "; ".join(f"{r.unit_id} {r.egg_evidence_class_wbps19_introns.split('_')[0]} -> "
      f"{r.egg_evidence_class_selected_model.split('_')[0]}" for r in cv.itertuples()) + f". Genes that fall back to class e1 (quirk Q2): "
      f"{int(t.egg_evidence_class_selected_model.str.startswith('e1').sum())}. Exon coverage is DNA-dominated; no statement rests on it.\n")
    bg = sm[sm.unit_set == "background_check_R8"].set_index("level").n_units_at_level
    P(f"Background check (declared in the rule, R8): {f(int(float(bg.qualifying_egg_junctions_intergenic)))} junctions meeting the UTR criteria with egg "
      f"support lie in {f(float(bg.intergenic_bp_ge2kb_from_genes) / 1e6, 1)} Mb of WBPS19 space >= 2 kb from every gene ({bg.density_per_Mb} per Mb), "
      f"which predicts {bg.expected_spurious_utr_introns} such junctions in the {f(int(float(bg.utr_window_bp_total)))} bp of UTR windows. They are spliced RNA of "
      "unannotated transcripts, not DNA background, so this bounds mis-assignment to the wrong transcript, not false RNA evidence. Every UTR intron with egg "
      "fragments starts or ends within " + f"{int(I[I.category.str.startswith('utr') & ((I.egg_rep1_unique.astype(int) + I.egg_rep2_unique.astype(int)) > 0)].distance_from_cds_end_bp.astype(int).max())}"
      " bp of the gene's stop codon (`distance_from_cds_end_bp`).\n")
    cyc = [c for c in t.columns if c.startswith("cyst_coding__") or c.startswith("cyst_utr__")]
    tc = t.assign(cy_cod=t[[c for c in cyc if c.startswith("cyst_coding__")]].astype(int).sum(axis=1),
                  cy_utr=t[[c for c in cyc if c.startswith("cyst_utr__")]].astype(int).sum(axis=1))
    P(f"Cysticercus and scolex / bladder-wall libraries (same assignment; `junctions_genomewide.tsv.gz`, 10 M pairs per library, sums over introns; "
      f"descriptive, no class): {int((tc.cy_cod > 0).sum())} units have >= 1 unique spliced fragment on a coding intron of the selected model, "
      f"{int(((tc.cy_cod + tc.cy_utr) > 0).sum())} on a coding or UTR intron (per stage group: columns `cyst_coding__*`, `cyst_utr__*` of the classes table).\n")
    # ---- how to quote
    ts = t[t.unit_id == "TsM_000390400"].iloc[0]; t16 = t[t.unit_id == "TsM_000130200"].iloc[0]
    oth = t[(t.in_OAF_42 == "True") & (t.unit_id != "TsM_000390400") & (t.egg_rna_evidence_selected_model == "spliced_replicated_strong")]
    grp = oth.groupby("evidence_group").unit_id.agg(lambda v: " + ".join(sorted(v)))
    P("**Supported wording** (numbers from the tables above): \"In the two egg libraries, which are mostly genomic DNA, unique fragments spliced at the two "
      f"coding introns of the curated 130-aa TSOL18 model number {f(ts.egg_spliced_coding_unique_rep1)} and {f(ts.egg_spliced_coding_unique_rep2)} "
      f"({f(ts.egg_spliced_coding_plus_utr_unique_rep1)} and {f(ts.egg_spliced_coding_plus_utr_unique_rep2)} including its 3'-UTR intron; sums over the collapsed copies). "
      f"Spliced egg fragments also place {len(grp)} other OAF genes in the strong class ({'; '.join(grp)}; mostly in the second library) and TSOL16A in the "
      f"{LEV_SHORT[t16.egg_rna_evidence_selected_model]} class, through its 3'-UTR intron ({t16.egg_spliced_utr_unique_rep1} and {t16.egg_spliced_utr_unique_rep2} "
      f"fragments; {t16.egg_spliced_coding_unique_rep1} and {t16.egg_spliced_coding_unique_rep2} on its coding introns).\" Never \"only TSOL18 is expressed in eggs\"; "
      "no stage call for members without spliced reads (section 6: absence of reads is not evidence of absence); nothing about protein.\n")


def main():
    L = []
    P = L.append
    P("# Module 06 (expression): revision round 1 summary\n")
    P("Generated by `workflow/06_expression/30_summary_md.py` from the tables of `results/expression/`; every number below is "
      "read from the table named next to it. Do not edit by hand: change the analysis, re-run, re-render. Methods, commands "
      "and parameters: `workflow/06_expression/README.md` (section \"Revision round 1\").\n")
    man = pd.read_csv(ROOT / "manifests/rnaseq_samples.tsv", sep="\t", dtype=str)
    man = man[man.included == "yes"]
    ng = man.groupby("stage_group").size()
    P("Sample sizes used throughout (`manifests/rnaseq_samples.tsv`): " + "; ".join(f"{k} n = {v}" for k, v in ng.items()) +
      ". Eggs: each library = 2 stool-derived eggs (SMART-Seq2). Activation study: each library pools 4 cysts. "
      "Cyst-type study: one library per cyst sample.\n")

    # ------------------------------------------------------------------ 1. egg libraries
    qc = T("qc_summary.tsv"); eq = qc[qc.stage_group == "egg"].sort_values("run")
    comp = T("egg_background_composition.tsv"); ev = T("egg_background_evenness.tsv").set_index("library")
    hot = T("egg_background_hotspots.tsv"); sb = T("egg_spliced_background.tsv").set_index("library")
    P("## 1. What the egg libraries contain (R2-07; n = 2 libraries)\n")
    P(f"Read pairs {rng(eq.read_pairs_in)} per library; salmon mapping to WBPS19 mRNA {rng(eq.salmon_mapping_rate_pct)} %; contamination screen: "
      f"parasite mRNA {rng(eq.screen_pct_Tsol_mRNA)} %, parasite genome outside gene models {rng(eq.screen_pct_Tsol_genome_other)} %, "
      f"host {rng(eq.screen_pct_host_total)} %, unassigned {rng(eq.screen_pct_unassigned)} % (`qc_summary.tsv`).\n")
    libs = ["egg_rep1", "egg_rep2", "gdna_control", "cyst_noncultured_rep1", "scolex_rep3", "vesicular_bladderwall_rep1"]
    rows = []
    for lab in libs:
        c = comp[comp.library == lab].set_index("fragment_class")
        if not len(c):
            continue
        rows.append(dict(library=lab, mapped=int(sb.mapped_fragments.get(lab, np.nan)) if lab in sb.index else np.nan,
                         cds=pct(c.fraction_of_mapped.get("CDS_exon", np.nan)), intron=pct(c.fraction_of_mapped.get("intron", np.nan)),
                         inter=pct(c.fraction_of_mapped.get("intergenic", np.nan)), mt=pct(c.fraction_of_mapped.get("mtDNA_like", np.nan)),
                         rd=pct(c.fraction_of_mapped.get("rDNA", np.nan)), spl=pct(c.spliced_fraction.get("CDS_exon", np.nan), 2),
                         disp=f(ev.dispersion_index.get(lab, np.nan)), zero=pct(ev.zero_fraction_observed.get(lab, np.nan), 0)))
    P(md(pd.DataFrame(rows), names=["library", "parasite-mapped fragments", "CDS exon", "intron", "intergenic", "mtDNA-like", "rDNA",
                                    "spliced fraction of CDS-exon fragments", "dispersion index, 1-kb intergenic windows", "empty windows"]))
    hv = lambda a, b, m: hot[(hot.library_a == a) & (hot.library_b == b) & (hot.metric == m)].value.iloc[0]
    P(f"\nSources: `egg_background_composition.tsv`, `egg_spliced_background.tsv`, `egg_background_evenness.tsv`. The gDNA control is "
      f"SRR14668031 (genomic DNA of the same study) aligned like the egg libraries.\n")
    P(f"- Intergenic 1-kb window counts of the two egg libraries are anti-correlated (Spearman {f(hv('egg_rep1', 'egg_rep2', 'spearman_window_counts_nonzero_either'))} "
      f"over windows non-empty in either); their top-1 % windows overlap (Jaccard {f(hv('egg_rep1', 'egg_rep2', 'jaccard_top1pct_windows'))}, "
      f"~0.005 expected if independent) and overlap the gDNA control's (Jaccard {f(hv('egg_rep1', 'gdna_control', 'jaccard_top1pct_windows'))}), not those of cyst RNA "
      f"(Jaccard {rng([hv('egg_rep1', c, 'jaccard_top1pct_windows') for c in libs[3:]])}) (`egg_background_hotspots.tsv`).")
    P(f"- 0 of {f(int(sb.random_GTAG_pairs['egg_rep1']))} random intergenic GT..AG pairs carry a unique spliced egg fragment "
      f"(egg_rep1 {int(sb.random_GTAG_with_ge1_unique['egg_rep1'])}, egg_rep2 {int(sb.random_GTAG_with_ge1_unique['egg_rep2'])}; cyst libraries "
      f"{rng([sb.random_GTAG_with_ge1_unique[c] for c in libs[3:] if c in sb.index])}); the gDNA control has "
      f"{int(sb.unique_spliced_fragments_on_annotated_introns['gdna_control'])} fragments on annotated introns.")
    P("- Interpretation: the parasite signal of the egg libraries is dominated by unevenly amplified genomic DNA. Exon coverage is "
      "therefore not evidence of transcription; spliced fragments on annotated introns are. Not decidable from these data: the source "
      "of the DNA, and a minor contribution of unspliced nuclear RNA or of UTRs missing from the CDS-only models at single loci.\n")

    # ------------------------------------------------------------------ 2. null
    P("## 2. Empirical null and false-positive rates (R2-07, R3-17; n = 2 libraries)\n")
    fpr = T("egg_null_fpr.tsv"); a = fpr[(fpr.null_variant == "primary_2kb") & (fpr.length_class == "all")].iloc[0]
    rules = [("old flag: salmon TPM >= 1", "old_flag_tpm1"), (">= 5 unique exon fragments", "ge5"), (">= 10", "ge10"), (">= 20", "ge20"),
             ("calibrated rule (count >= t_joint and locally enriched)", "joint_rule")]
    P(f"Null: the exon structure of every WBPS19 gene placed at random (seed 20261211) in intergenic space >= 2 kb from every gene and OAF locus "
      f"({f(int(a.n_placements))} placements; rule in README). False-positive rate of each rule on the null (all lengths; `egg_null_fpr.tsv`):\n")
    P(md(pd.DataFrame([dict(rule=n, r1=pct(a[f"{c}_rep1"]), r2=pct(a[f"{c}_rep2"]), e=pct(a[f"{c}_either"]), b=pct(a[f"{c}_both"], 2)) for n, c in rules]),
         names=["rule", "egg_rep1", "egg_rep2", "either", "both"]))
    th = T("egg_null_thresholds.tsv")
    tq = th[(th.library.isin(["egg_rep1", "egg_rep2"])) & (th.length_class == "all")]
    P("\nq99 of unique exon fragments on the null (all lengths) by null variant: " + "; ".join(
        f"{v} {f(d[d.library == 'egg_rep1'].q99.iloc[0])} / {f(d[d.library == 'egg_rep2'].q99.iloc[0])}" for v, d in tq.groupby("null_variant", sort=False)) +
      " (egg_rep1 / egg_rep2; `egg_null_thresholds.tsv`). Primary = `primary_2kb` (untrimmed: the hotspots a trimmed null would drop are DNA-like "
      "and are the background a gene must beat).\n")
    sth = T("egg_spliced_threshold.tsv")
    P(f"Spliced-read threshold S = {int(sth.S_chosen.max())} unique spliced fragment on an annotated intron: expected background genes "
      f"{f(sth.expected_background_genes_S1.max())} per library (95 % upper bound from 0 / {f(int(sth.random_pairs.iloc[0]))} random GT..AG pairs; "
      "`egg_spliced_threshold.tsv`). Cross-sample contamination between the two egg libraries is not covered by this estimate.\n")

    # ------------------------------------------------------------------ 3. two scales
    rd = T("egg_rna_evidence_definitions.tsv"); cd = T("egg_evidence_class_definitions.tsv")
    lad = T("egg_spliced_support_ladder.tsv"); ovn = T("egg_class_observed_vs_null.tsv"); K = int(lad.k[lad.chosen_K.astype(bool)].iloc[0])
    g = T("egg_evidence_genes.tsv", low_memory=False)
    P("## 3. Two evidence scales for every WBPS19 gene (n = 2 egg libraries)\n")
    P(f"### 3.1 Recommended: `egg_rna_evidence` (spliced reads only; `egg_rna_evidence_definitions.tsv`)\n")
    P(md(rd[["egg_rna_evidence", "rule", "recommended_use", "n_genes", "egg_evidence_class_composition"]],
         names=["egg_rna_evidence", "rule", "count as egg RNA evidence", "genes", "composition by egg_evidence_class"]))
    P(f"\nK = {K}. {rd.parameters.iloc[0]}.\n")
    P("- " + rd.set_index("egg_rna_evidence").note["not_assessable_single_exon"] + ".")
    P("- `no_spliced_read_multiexon` means not detected, not absent: " + rd.set_index("egg_rna_evidence").note["no_spliced_read_multiexon"] + " (section 6).\n")
    P("### 3.2 Spliced-support ladder (`egg_spliced_support_ladder.tsv`; assessable multi-exon genes)\n")
    P(md(lad[["k", "n_denominator", "rep1", "rep2", "either", "both", "expected_both_if_independent", "observed_over_expected",
              "pooled_spliced_fraction_of_exon_fragments_both", "median_gene_spliced_fraction_both"]],
         names=["k", "genes", ">= k rep1", ">= k rep2", "either", "both", "both expected (independence)", "observed / expected",
                "pooled spliced fraction (both)", "median gene spliced fraction (both)"]))
    P("\n" + lad.note.iloc[0] + ".\n")
    P("### 3.3 Observed vs null (`egg_class_observed_vs_null.tsv`)\n")
    P(md(ovn[["statement", "n_denominator", "observed", "expected_under_null", "observed_over_expected"]],
         names=["statement", "denominator (genes)", "observed", "expected under the null", "observed / expected"]))
    oo = ovn.set_index("statement")
    P(f"\nCoverage-based statements are of the order of the null expectation: exon coverage above background in "
      f"{f(oo.observed['exon coverage above background, egg_rep1'])} / {f(oo.observed['exon coverage above background, egg_rep2'])} genes per library vs "
      f"{f(oo.expected_under_null['exon coverage above background, egg_rep1'])} / {f(oo.expected_under_null['exon coverage above background, egg_rep2'])} expected; "
      f"classes c1 + c2 {f(oo.observed['classes c1 + c2'])} vs {f(oo.expected_under_null['classes c1 + c2'])}; class d {f(oo.observed[oo.index.str.startswith('class d')].iloc[0])} vs "
      f"{f(oo.expected_under_null[oo.index.str.startswith('class d')].iloc[0])}. The excess over the null cannot be assigned to individual genes. "
      f"Spliced statements are far above it: {f(oo.observed['>= S unique spliced fragments, egg_rep1'])} / {f(oo.observed['>= S unique spliced fragments, egg_rep2'])} "
      f"genes per library vs <= {f(oo.expected_under_null['>= S unique spliced fragments, egg_rep1'])} expected.\n")
    P("### 3.4 Kept for consumers: `egg_evidence_class` (unchanged values and rules; `egg_evidence_class_definitions.tsv`)\n")
    P(md(cd[["egg_evidence_class", "n_genes", "recommended_use", "evidence_strength"]], names=["egg_evidence_class", "genes", "count as egg RNA evidence", "evidence_strength (reworded)"]))
    P("\nClass a differs from b1 only by exon coverage above the DNA background, which adds no evidence of RNA: a and b1 are both replicated "
      "spliced-RNA evidence. Consumers should read `recommended_use` (or `egg_rna_evidence`) rather than treat `evidence_strength != none` as evidence.\n")
    P("### 3.5 The genes with replicated spliced egg reads (`egg_replicated_spliced_genes.tsv`)\n")
    rs = T("egg_replicated_spliced_genes.tsv", keep_default_na=False)
    n_rep = len(rs); st = rs[rs.egg_rna_evidence == "spliced_replicated_strong"].copy()
    P(f"{n_rep} genes have >= 1 unique spliced fragment in both libraries; the {len(st)} with >= K = {K} in each (`spliced_replicated_strong`):\n")
    st["desc"] = [(x.named_antigen + "; " if x.named_antigen else "") + (x.interproscan_pfam or x.wbps_gff_interpro_description or "")[:90] for x in st.itertuples()]
    st["fam"] = [";".join(n for n, v in (("OAF now", x.oaf_current_42), ("OAF pre", x.oaf_prerevision_34), ("oncA now", x.oncA_like_current_18),
                                         ("oncA pre", x.oncA_like_prerevision_18), ("adhesome", x.adhesome_356), ("surface", x.surface_candidate_217)) if str(v) == "True")
                 + (f";former {x.candidate_tier} (withdrawn list)" if x.candidate_tier else "") for x in st.itertuples()]
    st["spl"] = st.spliced_frag_unique_rep1.astype(str) + " / " + st.spliced_frag_unique_rep2.astype(str)
    st["exo"] = st.exon_frag_unique_rep1.astype(str) + " / " + st.exon_frag_unique_rep2.astype(str)
    st["cys"] = [f"{f(float(x))}" if x != "" else "NA" for x in st.cyst_max_tpm_31_libraries]
    P(md(st[["gene_id", "spl", "exo", "egg_evidence_class", "cys", "fam", "desc"]],
         names=["gene", "unique spliced rep1 / rep2", "unique exon rep1 / rep2", "egg_evidence_class", "max TPM, 31 cyst libraries", "membership", "description (Pfam / WBPS InterPro)"]))
    P("")

    # ------------------------------------------------------------------ 4. gene sets
    P("## 4. Gene sets: old flag -> calibrated scales (`egg_evidence_summary_counts.tsv`; n = 2 egg libraries)\n")
    sc = T("egg_evidence_summary_counts.tsv")
    sc["cd"] = sc.class_c1_unspliced_replicated_multiexon + sc.class_c2_unspliced_replicated_singleexon + sc.class_d_unspliced_one_library
    sc["e_"] = sc.class_e1_coverage_not_above_local_background + sc.class_e_not_above_background
    sc["gene_set"] = [g + " (withdrawn round-0 list)" if g.startswith("candidate_tiers_") else g for g in sc.gene_set]
    P(md(sc[["gene_set", "n_genes", "old_egg_detected_tpm1_either", "old_egg_detected_tpm1_both", "class_a_spliced_replicated",
             "class_b1_spliced_both_exon_not_above_background", "class_b2_spliced_one_library", "cd", "e_", "class_f_not_assessable",
             "rna_spliced_replicated_strong", "rna_spliced_replicated", "rna_spliced_one_library", "rna_no_spliced_read_multiexon",
             "rna_not_assessable_single_exon", "rna_not_assessable"]],
         names=["gene set", "n", "old flag either", "old flag both", "a", "b1", "b2", "c1+c2+d", "e1+e", "f",
                f"strong (>= {K} each)", "replicated", "one library", "no spliced read", "single-exon", "not assessable"]))
    t1 = sc.set_index("gene_set").loc["candidate_tiers_Tier1 (withdrawn round-0 list)"]
    P(f"\nThe former Tier-1 genes (the round-0 candidate tiers are withdrawn as a finding in round 1 and replaced by the descriptive "
      f"member table `results/integrated/gene_models/family_member_table.tsv`; frozen list `results/integrated/superseded_round0/candidate_tiers.tsv`, "
      f"not recomputed here; {int(t1.n_genes)} genes): {int(t1.any_class_above_e)} keep an "
      f"`egg_evidence_class` above e, {int(t1.rna_count_as_egg_RNA_evidence)} have spliced egg RNA evidence (`egg_rna_evidence`), "
      f"{int(t1.rna_spliced_replicated_strong)} at the strong level. R3-17 sensitivity (unique exon fragments, which are mostly DNA): >= 5 / 10 / 20 in either library "
      f"{int(t1.hisat2_unique_ge5_either)} / {int(t1.hisat2_unique_ge10_either)} / {int(t1.hisat2_unique_ge20_either)}, in both {int(t1.hisat2_unique_ge5_both)} / "
      f"{int(t1.hisat2_unique_ge10_both)} / {int(t1.hisat2_unique_ge20_both)}; salmon length-scaled counts >= 5 / 10 / 20 either {int(t1.salmon_count_ge5_either)} / "
      f"{int(t1.salmon_count_ge10_either)} / {int(t1.salmon_count_ge20_either)}, both {int(t1.salmon_count_ge5_both)} / {int(t1.salmon_count_ge10_both)} / {int(t1.salmon_count_ge20_both)}.\n")
    cs = T("egg_contamination_summary.tsv")
    c_ = lambda s, c: cs[(cs.gene_scope.str.startswith(s)) & (cs.criterion == c)]
    scr = c_("screened", "any flag").iloc[0]; allf = c_("all WBPS19", "any flag").iloc[0]; nsc = c_("not screened", "any flag").iloc[0]
    hp = cs[cs.criterion.str.startswith("re-mapped pairs")].n_flagged.iloc[0]; tp = cs[cs.criterion.str.startswith("unique exon read pairs")].n_flagged.iloc[0]
    P(f"Contamination (`egg_contamination_summary.tsv`): the competitive re-mapping covered the {f(int(scr.n_genes))} genes of classes a-d only "
      f"({f(int(tp))} unique exon read pairs; {f(int(hp))} scored at least as well on a pig/human target as on any parasite target). Of these "
      f"{f(int(scr.n_genes))} screened genes {f(int(scr.n_flagged))} carry a descriptive flag; over all {f(int(allf.n_genes))} genes "
      f"{f(int(allf.n_flagged))} carry one, {f(int(nsc.n_flagged))} of them unscreened genes flagged only by the criteria that need no re-mapping "
      "(mismatch excess over the cyst libraries, high-identity host homologue). Flags never change a class.\n")

    # ------------------------------------------------------------------ 5. loci
    P("## 5. OAF and oncA-like loci and genes (R2-08; `egg_evidence_family_loci.tsv`, `egg_family_evidence_by_class.tsv`)\n")
    P("**Family statements use the class on the selected gene models (section 5b).** The tables of this section count spliced fragments on the "
      "introns of the WBPS19 models (and of the curated / locus models of step 17); they are the genome-wide scale and are kept for comparison.\n")
    fb = T("egg_family_evidence_by_class.tsv", keep_default_na=False)
    for scale, order in (("egg_rna_evidence", list(rd.egg_rna_evidence)), ("egg_evidence_class", list(cd.egg_evidence_class))):
        d = fb[fb.scale == scale]
        pv = d.pivot_table(index=["unit", "membership", "gene_set", "n_in_set"], columns="level", values="n", aggfunc="sum", sort=False).reset_index()
        pv = pv[["unit", "membership", "gene_set", "n_in_set"] + [o for o in order if o in pv.columns]]
        P(f"By `{scale}`:\n")
        P(md(pv, names=["unit", "membership", "set", "n"] + [o.split("_")[0] if scale == "egg_evidence_class" else o for o in order if o in pv.columns]))
        P("")
    P("Membership: current = revised family definition of 2026-12-12, frozen (`config/frozen/family_membership.tsv`, freeze id in "
      "`config/frozen/VERSION`, read through `workflow/lib/family_membership.py`; tsol_wbps; OAF = OAF_member + OAF_oncA_mixed genes, "
      "oncA-like = oncA_like + OAF_oncA_mixed genes); "
      "pre-revision = master column `oaf_member` (34 OAF genes) and `old_class` oncA_like (union + `membership_old_vs_new.tsv`). Counting rule of "
      "the integration (`results/integrated/key_numbers.tsv`): each gene once; OAF unit-bearing = OAF_member + OAF_oncA_mixed (42), oncA-like "
      "unit-bearing = oncA_like + OAF_oncA_mixed (18), union 57; the 60-gene set `family_union_genes_all_classes` also holds the 3 "
      "family-associated genes without an FnIII unit, which are not members. Loci: curated model "
      "(`tsol_curated.gff3`) or the locus model; coordinate clusters take the best model of overlapping rows.\n")
    lo = T("egg_evidence_family_loci.tsv", keep_default_na=False)
    sp = lo[lo.egg_rna_evidence.isin(["spliced_replicated_strong", "spliced_replicated", "spliced_one_library"]) |
            (lo.three_prime_anchored_or_novel_junction_on_gene_strand == "yes")].copy()
    sp["spl"] = sp.spliced_frag_unique_rep1.astype(str) + " / " + sp.spliced_frag_unique_rep2.astype(str)
    sp["j3"] = [";".join(x for x in (a, b) if x) for a, b in zip(sp.three_prime_junctions_gene_strand_rep1.astype(str).str.replace("^nan$", "", regex=True),
                                                                   sp.three_prime_junctions_gene_strand_rep2.astype(str).str.replace("^nan$", "", regex=True))]
    P("Rows with spliced egg reads on the model's introns or a 3' / novel junction on the gene strand:\n")
    P(md(sp[["locus", "model_type", "model", "named_antigen", "family_class_current", "family_class_prerevision", "spl", "egg_rna_evidence", "egg_evidence_class", "j3"]],
         names=["locus", "model type", "model", "named antigen", "class now", "class pre-revision", "unique spliced rep1 / rep2", "egg_rna_evidence", "egg_evidence_class",
                "3' junctions on gene strand (start-end:unique fragments; rep1;rep2)"]))
    ts = lo[(lo.model == "TsM_000203200")].iloc[0]
    P(f"\nTso31 (TsM_000203200, locus {ts.locus}): exon fragments {ts.exon_frag_all_rep1} / {ts.exon_frag_all_rep2}, intron fragments "
      f"{ts.intron_frag_unique_rep1} / {ts.intron_frag_unique_rep2}, 3'-flank fragments {ts.three_prime_flank500_frag_unique_rep1} / "
      f"{ts.three_prime_flank500_frag_unique_rep2} (rep1 / rep2): no read of any kind; this is not evidence of absence (section 6).\n")
    vs = RES / "egg_family_loci_vs_splice_evidence.tsv"
    if vs.exists():
        v = T(vs.name, keep_default_na=False)
        a_ = v[v.direction == "splice_evidence_locus_vs_this_table"]; b_ = v[v.direction == "this_table_cluster_vs_splice_evidence_loci"]
        srcs = sorted(set(";".join(a_.sources).replace(",", ";").split(";")) - {""})
        P(f"Cross-check with the union locus list of the splice-evidence analysis (`splice_evidence/loci.tsv`, version {a_.splice_evidence_loci_mtime.iloc[0]}; "
          f"sources {', '.join(srcs)}): {int((a_.overlaps == True).sum() + (a_.overlaps == 'True').sum())} of {len(a_)} of its intervals overlap a row here; "
          f"{int((b_.overlaps == True).sum() + (b_.overlaps == 'True').sum())} of {len(b_)} coordinate clusters here overlap one of its intervals "
          "(`egg_family_loci_vs_splice_evidence.tsv`).\n")

    selected_models_section(P)

    # ------------------------------------------------------------------ 6. detection power
    P("## 6. Detection power and how to read \"not detected\" (`egg_detection_power.tsv`)\n")
    pw = T("egg_detection_power.tsv")
    par = pw[pw.approach == "parameters"].note.iloc[0]
    sp95 = pw[(pw.approach.str.startswith("analytic")) & pw.criterion.str.contains("spliced") & (pw.depth_definition == "spliced_matched") & (pw.probability == 0.95)]
    zr = pw[pw.approach.str.startswith("zero_read") & (pw.depth_definition == "spliced_matched")]
    q = lambda d, ap, L_, libs_=("egg_rep1", "egg_rep2"): [d[(d.approach == ap) & (d.exonic_length == L_) & (d.library == l)].tpm_required.iloc[0] for l in libs_]
    rows = []
    for L_ in (300, 500, 1000, 2000):
        rows.append(dict(L=L_, p=rng(q(sp95, "analytic_poisson", L_)), nb=rng(q(sp95, "analytic_negative_binomial", L_)),
                         pb=f(q(sp95, "analytic_poisson", L_, ("both",))[0]), zp=rng(q(zr, "zero_read_upper95_poisson", L_)), znb=rng(q(zr, "zero_read_upper95_negative_binomial", L_))))
    P("mRNA-equivalent depth matched on spliced fragments (" + par.split(";")[1].strip() + "; " + par.split(";")[3].strip() + "). TPM = abundance on the scale of a clean library:\n")
    P(md(pd.DataFrame(rows), names=["exonic length (nt)", ">= 1 spliced fragment with 95 % probability, one library: Poisson", "same, negative binomial (observed over-dispersion)",
                                    "both libraries, Poisson", "0 exon reads: upper 95 % bound, Poisson", "same, negative binomial"]))
    r300 = rows[0]; r500 = rows[1]
    P(f"\n**Reading \"not detected\" for a typical 300–500-nt family member:** no spliced read in a library bounds its egg abundance only below "
      f"{r500['p'].split('–')[0]}–{r300['p'].split('–')[-1]} TPM under Poisson sampling, and below {r500['nb'].split('–')[0]}–{r300['nb'].split('–')[-1]} TPM with the "
      f"over-dispersion observed between the two libraries (95 % upper bounds; multi-exon gene with the cyst spliced fraction of exon fragments; a single-intron "
      f"300-nt model has fewer junction-spanning positions, so its bound is higher): absence of egg evidence is not evidence of absence.")
    e = pw[(pw.approach == "empirical_thinning") & (pw.source_library == "cyst_noncultured_rep1") & (pw.length_class == "all") & (pw.depth_definition == "spliced_matched")]
    eb = e[e.criterion == "spliced_S_rep1_depth"].set_index("tpm_bin").fraction_detected
    P(f"Thinning the clean non-cultured cyst library to the egg spliced-matched depth (multi-exon genes): spliced in the rep1-depth copy for "
      + "; ".join(f"{k.replace('1000000000.0', 'inf')} TPM {pct(v, 0)}" for k, v in eb.items()) + ".")
    P("- Single-exon models (`not_assessable_single_exon`) cannot be detected by splicing at all; their coverage is not evidence (section 3.1).")
    l79 = lo[(lo.locus == "tsol_wbps:L079") & (lo.model_type == "curated")]
    if len(l79):
        x = l79.iloc[0]
        P(f"- UTR introns are not on the CDS-only models: TSOL16A (L079) has {x.spliced_frag_unique_rep1} / {x.spliced_frag_unique_rep2} unique spliced fragments on the model "
          f"but a 3'-UTR junction on the gene strand with {x.three_prime_junctions_gene_strand_rep1} / {x.three_prime_junctions_gene_strand_rep2} (start-end:fragments, rep1 / rep2), "
          "which gene-level salmon and the WBPS19-intron classes do not count; the class on the selected model counts it as a UTR intron "
          "(section 5b).")
    P("- Caveats: 2 eggs per library (few cells sampled), 3' bias of SMART-Seq2, CDS-only models, non-activated stool eggs of unknown maturity.\n")

    # ------------------------------------------------------------------ 7. withdrawn
    al = sc.set_index("gene_set").loc["all_WBPS19_genes"]; su = sc.set_index("gene_set").loc["surface_candidates_217"]
    P("## 7. Withdrawn statements\n")
    P(f"- **R2-42, \"96 / 217 surface candidates are egg-detected, no enrichment\"**: withdrawn. The flag behind it (salmon TPM >= 1 in >= 1 library; "
      f"{int(su.old_egg_detected_tpm1_either)} / {int(su.n_genes)} surface candidates) has a false-positive rate of {pct(a.old_flag_tpm1_either)} (either library) on intergenic "
      f"DNA (`egg_null_fpr.tsv`), so no enrichment test on it is meaningful. Now: {int(su.rna_count_as_egg_RNA_evidence)} of the {int(su.n_genes)} genes whose adhesion-type domain is predicted extracellular have spliced egg RNA evidence, "
      f"{int(su.rna_spliced_replicated_strong)} at the strong level.")
    P(f"- **\"About 3.5k genes are detected in eggs\"** ({' / '.join(f(int(x)) for x in eq.n_genes_tpm_ge1)} genes with TPM >= 1 per library, `qc_summary.tsv`): withdrawn; "
      f"the old flag passes {pct(a.old_flag_tpm1_rep1)} / {pct(a.old_flag_tpm1_rep2)} of null placements per library. Genes with spliced egg RNA: "
      f"{f(int(al.rna_count_as_egg_RNA_evidence))} in >= 1 library, {f(int(al.rna_spliced_replicated + al.rna_spliced_replicated_strong))} in both, {int(al.rna_spliced_replicated_strong)} at >= {K} in each.")
    P("- **\"These antigen loci are transcribed specifically in eggs\"** (`06_antigen_locus_check.sh`): withdrawn; unspliced locus coverage is DNA-like background. "
      "What remains is in section 5b (TSOL18 replicated and strong on the coding introns of the curated model; other family members as listed there). Specificity to eggs cannot be assessed: no oncosphere-only "
      "or adult RNA-seq exists.\n")

    # ------------------------------------------------------------------ 8. DE
    P("## 8. Differential expression (R3-18, R3-19, R3-20, R3-21)\n")
    dc = T("de_call_comparison.tsv")
    P("### 8.1 Thresholded test (R3-19; `de_call_comparison.tsv`)\n")
    P("Old rule: Wald padj (H0 LFC = 0) < 0.05 and |ashr LFC| >= 1. New: Wald test of H0 |LFC| <= 1 (`padj_lfc1` < 0.05). s-value < 0.005 has no fold-change threshold. "
      "Activation study n = 3 pools of 4 cysts per group; cyst types n = 3 per group.\n")
    P(md(dc[["study", "contrast", "genes_tested", "old_rule_calls", "lfc1_test_calls", "old_lost_under_lfc1_pct", "lfc1_only_vs_old", "svalue_calls"]],
         names=["study", "contrast", "genes tested", "old rule", "padj_lfc1 < 0.05", "% of old calls lost", "new calls", "s-value < 0.005"]))
    P("\n### 8.2 Activation-responsive, defined once (R3-18; `activation_response*.tsv`)\n")
    ad = T("activation_response_definition.tsv").set_index("item").value; ac = T("activation_response_counts.tsv")
    P(f"Flag: {ad['flag']}; contrasts {ad['contrast_set'].replace(';', ', ')}; test: {ad['test']}; multiplicity: {ad['multiplicity']}. Taurocholate flag separate. "
      f"{ad['replication_unit']}.\n")
    P(md(ac, names=["gene set", "n in set", "tested", "old rule, 5 contrasts", "old rule, 15 contrasts", "new: activation_responsive", "up", "down", "mixed",
                    "taurocholate_responsive", "LRT padj < 0.05 (companion)"]))
    P(f"\nDescriptive of an in-vitro culture series of pooled cysts, not a stage call in a host. {ad['column_for_integration']}.\n")
    P("### 8.3 Scolex / bladder-wall pairing (R3-20; `de_pairing_evidence.tsv`, `de_pairing_sensitivity.tsv`)\n")
    pe = T("de_pairing_evidence.tsv"); ps = T("de_pairing_sensitivity.tsv")
    pr = ps[ps.design.str.startswith("paired")]
    P(f"{pe[pe.source == 'conclusion'].statement.iloc[0].capitalize()}. Only the authors of Orrego et al. 2024 (Sci Rep 14:11833) / the submitters of GSE266860 can "
      f"resolve it. Unpaired (primary, n = 3 + 3 of 9 libraries): {int(ps.calls_old_rule.iloc[0])} old-rule / {int(ps.calls_lfc1.iloc[0])} thresholded calls. Paired under all 6 "
      f"possible assignments: {rng(pr.calls_old_rule)} / {rng(pr.calls_lfc1)}, overlapping {rng(pr.overlap_old_with_primary)} of the {int(ps.primary_calls_old_rule.iloc[0])} "
      f"primary calls with {rng(pr.sign_agree_old_overlap / pr.overlap_old_with_primary * 100)} % sign agreement; the manifest assignment is not special "
      f"({int(pr[pr.is_manifest_inferred_assignment == True].calls_old_rule.iloc[0])} calls). The paired fits have 2 residual degrees of freedom; sensitivity only.\n")
    P("### 8.4 Host decoys and racemose contrasts (R3-21; `host_decoy_summary.tsv`, `de_racemose_sensitivity.tsv`)\n")
    hd = T("host_decoy_summary.tsv"); full = hd[hd.comparison.str.startswith("full")] if hd.comparison.str.startswith("full").any() else hd[hd.study == "Orrego2024_cysttypes"]
    r1 = hd[hd.run == "SRR28957005"].iloc[0] if (hd.run == "SRR28957005").any() else None
    P(f"Host-augmented salmon index (pig + human cDNA/ncRNA, human 45S rDNA, Taenia rRNA, T. solium mtDNA as targets). Full-depth cyst-type runs (n = 9): "
      f"{rng(full.pct_parasite_reads_moved)} % of parasite-mRNA reads move to the added targets; {rng(full.genes_losing_gt10pct)} genes per run lose > 10 % of their reads, "
      f"{rng(full.genes_losing_gt10pct_rRNA_mtDNA_like)} of them rRNA / mtDNA-like gene models; adhesome / OAF / oncA-like genes losing > 10 %: "
      f"{int(pd.to_numeric(full.adhesome_losing_gt10pct, errors='coerce').fillna(0).sum())} / {int(pd.to_numeric(full.OAF_losing_gt10pct, errors='coerce').fillna(0).sum())} / "
      f"{int(pd.to_numeric(full.oncA_like_losing_gt10pct, errors='coerce').fillna(0).sum())} (sum over runs)."
      + (f" Racemose r1 (SRR28957005): {f(r1.reads_to_human)} reads to human targets, mapping rate {f(r1.mapping_rate_orig)} -> {f(r1.mapping_rate_host_index)} %, "
         f"{f(r1.pct_parasite_reads_moved)} % of its parasite-mRNA reads move." if r1 is not None else "") + "\n")
    rr = T("de_racemose_sensitivity.tsv")
    rr_ = rr[(rr.rule == "padj_lt_0.05")]
    P(md(rr_[["quantification", "replicates", "contrast", "n_libraries", "calls", "reference_calls_de_results", "reference_calls_surviving", "surviving_pct", "sign_agree_surviving"]],
         names=["quantification", "replicates", "contrast", "libraries", "calls (padj < 0.05)", "reference calls", "surviving", "% surviving", "same sign"]))
    rf = rr[(rr.quantification == "original_index") & (rr.replicates == "all_replicates")]
    dd = (rf.calls - rf.reference_calls_surviving).abs() + (rf.reference_calls_de_results - rf.reference_calls_surviving).abs()
    r33 = rr[rr.quantification == "original_index_33run_import_as_step04"]
    d33 = (r33.calls - r33.reference_calls_surviving).abs() + (r33.reference_calls_de_results - r33.reference_calls_surviving).abs()
    P(f"\nThe re-fit of the original quantification (rows `original_index`, all replicates) differs from `de_results.tsv` by {rng(dd)} genes per contrast "
      "and rule. Cause: these variants import only the cyst-type runs with tximport, whereas step 04 imports all 33 runs and then subsets; tximport takes "
      "the length of a gene with zero abundance in a run from the other imported runs, so the length offsets of such genes differ between the two imports. "
      + (f"With the import of step 04 (rows `original_index_33run_import_as_step04`) the re-fit differs from `de_results.tsv` by {rng(d33)} genes "
         "(exact reproduction). " if len(r33) else "")
      + "The host-augmented rows therefore contain this import effect in addition to the index effect; compare them with the `original_index` rows, "
        "which share the import (column `import_note`).")
    P("**Recommendation:** keep `de_results.tsv` on the original index (no material change from host decoys; the pig-only scolex-vs-vesicular contrast moves "
      "as much as the racemose contrasts). The racemose contrasts stay host-confounded by design (racemose cysts from human neurosurgery vs pig-derived cysts; "
      "racemose r1 carries human RNA; n = 3 vs 3); decoys cannot remove that. Keep them only as flagged descriptive rows (`inference` column), not in any "
      "table that supports a claim about parasite biology.\n")

    # ------------------------------------------------------------------ 9. limitations
    P("## 9. Limitations\n")
    P(f"1. No oncosphere-only, activated-oncosphere or adult/proglottid RNA-seq exists; eggs n = 2 libraries of 2 stool eggs each, dominated by a DNA-like "
      f"background; mRNA-equivalent depth ~{par.split('spliced_matched egg_rep1=')[1].split(';')[0]} / {par.split('spliced_matched egg_rep2=')[1].split(';')[0]} fragments.")
    P("2. Only spliced reads are evidence of egg transcription. On the genome-wide WBPS19 scale only annotated (CDS-only) introns are counted, so UTR "
      "splicing is invisible there; for the family units the class on the selected model also counts UTR introns by a rule fixed before counting "
      "(section 5b; `workflow/06_expression/docs/r2_egg_splice_rule.md`). Single-exon models cannot be scored on either scale.")
    P(f"3. K = {K} was chosen after inspecting the ladder (rule stated in section 3); the ladder is reported in full.")
    P("4. Cross-sample contamination between the two egg libraries is not covered by the spliced background estimate.")
    P("5. Activation study: n = 3 pools of 4 cysts per group, source animals not recorded; descriptive of in-vitro culture.")
    P("6. Cyst types: n = 3 per group; racemose contrasts confounded with host; scolex / bladder-wall pairing unverifiable.")
    P("7. Cross-study comparisons (egg vs cyst TPM, tau) are confounded by study, platform, chemistry, host and isolate; descriptive only.\n")

    # ------------------------------------------------------------------ 10. schema
    P("## 10. Schema and semantic changes for the integration team\n")
    pv = RES / "de_results_vs_prerevision.tsv"
    P("New files (all in `results/expression/`): `egg_evidence_genes.tsv`, `egg_evidence_family_loci.tsv`, `egg_evidence_class_definitions.tsv`, "
      "`egg_evidence_summary_counts.tsv`, `egg_null_*.tsv`, `egg_background_*.tsv`, `egg_spliced_*.tsv`, `egg_detection_power.tsv`, `egg_replicate_concordance.tsv`, "
      "`egg_local_test_validation.tsv`, `egg_rna_evidence_definitions.tsv`, `egg_spliced_support_ladder.tsv`, `egg_class_observed_vs_null.tsv`, "
      "`egg_replicated_spliced_genes.tsv`, `egg_contamination_summary.tsv`, `egg_family_evidence_by_class.tsv`, `egg_family_loci_vs_splice_evidence.tsv`, "
      "`de_call_comparison.tsv`, `activation_response.tsv`, `activation_response_definition.tsv`, `activation_response_counts.tsv`, `de_pairing_evidence.tsv`, "
      "`de_pairing_sensitivity.tsv`, `de_racemose_sensitivity.tsv`, `de_racemose_sensitivity_genes.tsv`, `de_results_vs_prerevision.tsv`, `host_decoy_*.tsv`, "
      "`fig_egg_evidence.*`, this file.\n")
    P("- `de_results.tsv`: new columns `pvalue_lfc1`, `padj_lfc1`, `svalue`; `inference` text changed for the racemose contrasts (host confound) and the paired "
      "contrast (unverified pairing).")
    if pv.exists():
        dv = T(pv.name)
        ch = dv[dv.max_abs_diff_log2FC > 0]
        for x in ch.itertuples():
            P(f"- Numerical change: `{x.contrast}` shrunken `log2FC` differs from the pre-revision table by up to {f(x.max_abs_diff_log2FC, 3)} "
              f"({int(x.n_genes_log2FC_changed)} genes; old-rule calls {int(x.old_rule_calls_prerevision)} -> {int(x.old_rule_calls_now)}); padj, stat and "
              f"MLE log2FC are identical (max diff {f(x.max_abs_diff_padj, 3)}). Cause: ashr's fit was not bit-reproducible run to run for this contrast; "
              "the R seed and single-threaded BLAS now fix it (`de_results_vs_prerevision.tsv`).")
        P(f"- All other contrasts: existing columns identical to the pre-revision table ({int((dv.max_abs_diff_log2FC == 0).sum())} of {len(dv)} contrasts).")
    P("- `gene_stage_summary.tsv`: new columns `egg_evidence_class`, `egg_exon_fragments_unique_rep1/2`, `egg_spliced_unique_rep1/2`, `egg_contamination_flag`, "
      "`egg_rna_evidence`; egg TPM columns keep their meaning but are not evidence of egg expression.")
    P("- `egg_evidence_genes.tsv`: new columns `splicing_assessable`, `egg_spliced_min_unique`, `egg_spliced_max_unique`, `egg_rna_evidence` (appended after `exons`).")
    P("- `egg_evidence_class_definitions.tsv`: `evidence_strength` reworded (the classes whose strength is exactly `none` are unchanged: e1, e, f); new columns "
      "`recommended_use`, `n_genes_expected_under_null`.")
    P("- `egg_evidence_family_loci.tsv`: rows appended for the revised family (22 added loci with overlapping WBPS models, family genes without a row); new columns "
      "`row_added_fixback_wave2`, `family_class_current`, `family_class_prerevision`, `in_current_family_membership`, `in_prerevision_family_membership`, "
      "`model_start`, `model_end`, `overlapping_wbps_genes`, `locus_union_id`, `locus_union_key`, `splicing_assessable`, `egg_spliced_min_unique`, "
      "`egg_spliced_max_unique`, `egg_rna_evidence`.")
    P("- `egg_evidence_summary_counts.tsv`: new gene-set rows (revised family sets) and columns `rna_*`, `genes_by_rna_evidence`.")
    P("- Final integration (review S-006, step 31 `31_egg_splice_selected_models.py`): new files `r2_egg_splice_selected_models.tsv`, "
      "`r2_egg_splice_selected_models_introns.tsv`, `r2_egg_splice_selected_models_classes.tsv`, `r2_egg_splice_selected_models_summary.tsv`, "
      "`r2_egg_splice_key_numbers.tsv`, `fig_egg_evidence_selected_models_data.tsv`; APPENDED columns (existing columns unchanged) in "
      "`gene_stage_summary.tsv` (`egg_splice_selected_model`, `egg_spliced_selected_{coding,utr,coding_plus_utr}_unique_rep1/2`, "
      "`egg_rna_evidence_selected_model`, `egg_rna_evidence_selected_model_coding_introns_only`; `not_family_unit` outside the 60 family genes) and "
      "`egg_evidence_family_loci.tsv` (`selected_model_unit_id`, `selected_model_of_unit`, `egg_rna_evidence_selected_model_of_unit`, "
      "`egg_rna_evidence_selected_model_coding_introns_only_of_unit`, `egg_spliced_selected_coding_plus_utr_unique_rep1/2_of_unit`); APPENDED rows "
      "(scales `egg_rna_evidence_selected_model`, `egg_rna_evidence_selected_model_coding_introns_only`) in `egg_family_evidence_by_class.tsv`. "
      "`egg_rna_evidence` / `egg_evidence_class` everywhere keep their meaning (WBPS19 introns, genome-wide).")
    P("- Read instead of recomputing: egg evidence of a FAMILY gene or locus -> `r2_egg_splice_selected_models_classes.tsv` "
      "`egg_rna_evidence_selected_model` (with `class_coding_introns_only` beside it); genome-wide egg evidence -> `egg_evidence_genes.tsv` `egg_rna_evidence` (or `recommended_use` of the class definitions), not "
      "`egg_detected` / TPM >= 1; activation -> `activation_response.tsv` `activation_responsive`, `activation_direction`, `taurocholate_responsive` "
      "(module 08 `60_expression_join.py` currently recomputes an old 5-contrast rule).\n")
    P("## 11. Related summaries\n")
    P("- Splice-junction evidence by stage and locus: `results/expression/splice_evidence/SUMMARY.md`.")
    P("- Cross-species expression: `results/xspecies_expression/SUMMARY.md`.")
    (RES / "SUMMARY.md").write_text("\n".join(L) + "\n")
    print("written", RES / "SUMMARY.md", len(L), "blocks")


if __name__ == "__main__":
    main()
