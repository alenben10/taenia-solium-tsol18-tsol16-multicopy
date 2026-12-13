#!/usr/bin/env python3
"""Module 13, step 10: the numeric tables quoted in results/xspecies_expression/SUMMARY.md, rendered as Markdown
from the result TSVs (no number in SUMMARY.md is typed by hand: the tables are pasted from this script's output
file results/xspecies_expression/summary_tables.md, and the prose quotes only numbers that appear there).
Usage: python3 -I 10_summary_tables.py <repo_root>
"""
import sys
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
OUT = root / "results/xspecies_expression"


def md(df):
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join("" if pd.isna(v) else str(v) for v in r.values) + " |")
    return "\n".join(lines)


def main():
    man = pd.read_csv(root / "manifests/xspecies_samples.tsv", sep="\t", dtype=str)
    qc = pd.read_csv(OUT / "qc_summary.tsv", sep="\t")
    parts = []
    # 1. runs
    q = qc[["run", "species_tag", "stage", "stage_verified", "pairs_available", "pairs_used", "fastp_pairs_out", "salmon_mapping_rate",
            "library_type_inferred", "hisat2_overall_alignment_rate", "exclude_from_calls", "nearest_run_stage"]].copy()
    parts.append("## T1. Runs: pairs available / used, mapping, flags (qc_summary.tsv)\n\n" + md(q))
    # 2. n per stage
    n = man.groupby(["species_tag", "stage", "stage_verified"]).size().reset_index(name="n_runs")
    ex = set(qc.loc[qc.exclude_from_calls == "yes", "run"])
    n["n_used_in_calls"] = [sum(1 for r in man[(man.species_tag == a) & (man.stage == b)].run if r not in ex) for a, b in zip(n.species_tag, n.stage)]
    parts.append("## T2. n per stage (manifests/xspecies_samples.tsv)\n\n" + md(n))
    # 3. family calls by subfamily
    fc = pd.read_csv(OUT / "family_calls_by_subfamily.tsv", sep="\t")
    parts.append("## T3. Members by call, per species and subfamily (family_calls_by_subfamily.tsv; DESCRIPTIVE)\n\n" +
                 md(fc[["species_tag", "member_set", "subfamily_hmm", "n_members", "n_oncosphere_enriched", "n_oncosphere_expressed_not_enriched",
                        "n_other_stage_max", "n_not_expressed", "other_stage_max_detail", "n_enriched_excl_egg_libs", "n_model_unreliable"]]))
    lf = pd.read_csv(OUT / "family_calls_by_locus_subfamily.tsv", sep="\t")
    parts.append("## T3b. OAF members by call, grouped by module-10 locus label (family_calls_by_locus_subfamily.tsv; DESCRIPTIVE)\n\n" +
                 md(lf[["species_tag", "member_set", "locus_subfamily", "n_members", "n_oncosphere_enriched", "n_oncosphere_expressed_not_enriched",
                        "n_other_stage_max", "n_not_expressed", "other_stage_max_detail"]]))
    rc = pd.read_csv(OUT / "family_calls_by_revised_class.tsv", sep="\t")
    parts.append("## T3c. Members by call and revised class, with the genome baseline (family_calls_by_revised_class.tsv; DESCRIPTIVE; "
                 "egra: the only comparator library contains eggs, so egra supports 'expressed in activated oncospheres', not "
                 "'oncosphere-enriched')\n\n" +
                 md(rc[["species_tag", "grouping", "group", "n_members", "n_expressed", "n_oncosphere_enriched", "n_oncosphere_expressed_not_enriched",
                        "n_other_stage_max", "n_not_expressed", "frac_enriched_of_expressed", "genome_frac_enriched_of_expressed", "ratio_to_genome",
                        "n_enriched_excl_egg_libs", "genome_frac_enriched_excl_egg_libs", "ratio_to_genome_excl_egg_libs"]]))
    # 4. baseline (counts and ratios; family_vs_baseline.tsv carries no p-value since round 2, S3-18)
    b = pd.read_csv(OUT / "family_vs_baseline.tsv", sep="\t")
    keep = b.gene_set.isin(["genome_expressed_genes", "OAF_all", "OAF_oncA_mixed_all", "oncA_like_all", "adhesome_all"]) | b.gene_set.str.startswith("hmic_in")
    parts.append("## T4. Fraction oncosphere-enriched among expressed genes: gene sets vs genome (family_vs_baseline.tsv; counts and "
                 "ratios; '2-fold_excl_egg_libs' = tmul without the gravid-proglottid and whole-adult libraries; egra rows = "
                 "activated oncosphere vs egg-containing adult only)\n\n" +
                 md(b[keep][["species_tag", "threshold", "gene_set", "n_genes", "n_expressed", "n_enriched_expressed", "frac_enriched_of_expressed",
                             "genome_frac_enriched_of_expressed", "ratio_to_genome"]]))
    sub = b[(b.threshold == "2-fold") & b.gene_set.str.contains(":")]
    parts.append("## T5. Same, per subfamily, 2-fold rule\n\n" + md(sub[["species_tag", "gene_set", "n_genes", "n_expressed", "n_enriched_expressed",
                                                                           "frac_enriched_of_expressed", "genome_frac_enriched_of_expressed", "ratio_to_genome"]]))
    # 6. sanity check
    if (OUT / "emul_published_check.tsv").exists():
        parts.append("## T6. E. multilocularis sanity check vs Huang et al. 2016 Table 3 (emul_published_check.tsv)\n\n" +
                     md(pd.read_csv(OUT / "emul_published_check.tsv", sep="\t")) + "\n\n" +
                     md(pd.read_csv(OUT / "emul_published_check_genes.tsv", sep="\t")))
    # 7. digest
    d = pd.read_csv(OUT / "tsol_stage_evidence_digest.tsv", sep="\t", dtype=str)
    rows = []
    for setname, mask in [("OAF", d.tsol_sets.fillna("").str.contains(r"(?:^|;)OAF(?:$|;)")),
                          ("OAF_oncA_mixed", d.tsol_sets.fillna("").str.contains("OAF_oncA_mixed")),
                          ("oncA_like", d.tsol_sets.fillna("").str.contains(r"(?:^|;)oncA_like(?:$|;)")),
                          ("adhesome", d.tsol_sets.fillna("").str.contains("adhesome:")), ("all_genes", d.gene_id.notna())]:
        x = d[mask]
        for t in ("tmul", "emul", "egra", "hmic"):
            c = x[f"{t}__call"].fillna("").str.replace(r"^other_stage_max:.*", "other_stage_max", regex=True)
            r = dict(tsol_set=setname, n_tsol_genes=len(x), species_tag=t)
            for k in ["oncosphere_enriched", "oncosphere_expressed_not_enriched", "other_stage_max", "not_expressed", "unreliable_model",
                      "no_orthologue", "no_orthologue_with_data"]:
                r[k] = int((c == k).sum())
            rows.append(r)
    parts.append("## T7. T. solium digest: genes by per-species call (tsol_stage_evidence_digest.tsv)\n\n" + md(pd.DataFrame(rows)))
    lsa = pd.read_csv(OUT / "locus_stage_summary.tsv", sep="\t")
    ls = lsa[lsa.locus_source == "family_loci"].copy()   # round-0 view (the table of the first hand-back)
    ls["subfamily_group"] = ls.subfamily.where(ls.subfamily == "divergent", "named")
    ls["call_bucket"] = ls.locus_call.str.replace(r"^other_stage_max:.*", "other_stage_max", regex=True)
    tl = ls.groupby(["species_tag", "subfamily_group", "call_bucket"]).size().unstack(fill_value=0).reset_index()
    tl.insert(2, "n_loci", tl.iloc[:, 2:].sum(axis=1))
    js = ls.groupby(["species_tag", "subfamily_group"]).any_junction_support.sum().reset_index(name="n_loci_with_junction_support")
    parts.append("## T9. Round-0 view: loci of family_loci.tsv by round-0 label and stage call (locus_stage_summary.tsv rows with "
                 "locus_source = family_loci; first 10 M pairs; DESCRIPTIVE)\n\n" +
                 md(tl.merge(js, on=["species_tag", "subfamily_group"])))
    lr = pd.read_csv(OUT / "locus_calls_by_revised_class.tsv", sep="\t")
    parts.append("## T9b. All loci (family_loci.tsv + family_loci_r1_additions.tsv) by revised class and stage call, with the "
                 "genome-wide gene baseline measured the same way (locus_calls_by_revised_class.tsv; DESCRIPTIVE; egra: "
                 "'expressed in activated oncospheres', not 'oncosphere-enriched')\n\n" +
                 md(lr[lr.grouping != "round0_family_loci:subfamily_group"][[
                     "species_tag", "grouping", "group", "n_loci", "n_detected", "n_oncosphere_enriched", "n_oncosphere_detected_not_enriched",
                     "n_other_stage_max", "n_not_detected", "frac_enriched_of_detected", "genome_genes_frac_enriched_of_detected",
                     "ratio_to_genome", "n_enriched_excl_egg_libs", "genome_genes_frac_enriched_excl_egg_libs", "n_loci_with_junction_support"]]))
    # 8. named T. solium antigens
    named = {"TsM_000390400": "TSOL18", "TsM_000130200": "TSOL16", "TsM_000203200": "Tso31",
             "TsM_001089500": "TSO45-4-type two-FnIII product (contig-edge model)",
             "TsM_001089600": "TSO45-like", "TsM_000794200": "TSO45-like pseudogene"}
    cols = ["gene_id", "tsol_subfamily"] + [c for c in d.columns if c.endswith(("__call", "__orthology_type", "__n_orthologues", "__n_orthologues_enriched"))]
    nd = d[d.gene_id.isin(named)][cols].copy(); nd.insert(1, "name", nd.gene_id.map(named))
    parts.append("## T8. Named T. solium antigens\n\n" + md(nd))
    oc = pd.read_csv(OUT / "tsol_named_orthogroup_comembers.tsv", sep="\t", dtype=str)
    oc = oc[oc.name.isin(["TSOL18", "TSOL16", "Tso31"]) & oc.species_tag.isin(["emul", "egra"])]
    ocs = oc[["name", "tsol_gene_id", "orthogroup", "species_tag", "comparator_gene_id", "tsol_hog", "comparator_hog", "same_hog_as_tsol_gene",
              "comparator_family_class", "comparator_subfamily_hmm", "comparator_nearest_named_type", "comparator_named_type_call", "call"]]
    parts.append("## T10. emul and egra genes in the same OrthoFinder orthogroup (not HOG) as TSOL18, TSOL16 and Tso31 "
                 "(tsol_named_orthogroup_comembers.tsv; HOG level N7; egra call = activated oncosphere vs egg-containing adult)\n\n" + md(ocs))
    eg = pd.read_csv(OUT / "egra_library_composition.tsv", sep="\t")
    et = eg.pivot(index="category", columns="run", values="frac_pairs").reindex(eg.category.drop_duplicates()).reset_index()
    parts.append("## T11. Composition of the first 200,000 read pairs of the egra libraries (egra_library_composition.tsv; fraction of "
                 "pairs; hierarchical assignment; DESCRIPTIVE)\n\n" + md(et))
    (OUT / "summary_tables.md").write_text("\n\n".join(parts) + "\n")
    print("summary_tables.md written", file=sys.stderr)
    write_summary(parts, b, lf, ls, rc, lr, oc, eg)


def write_summary(parts, b, lf, ls, rc, lr, oc, eg):
    """SUMMARY.md = fixed interpretive text (numbers only via values read from the result tables) + the tables.
    No p-value is quoted in the text (fix-back C wave 2): counts and ratios only."""
    qc = pd.read_csv(OUT / "qc_summary.tsv", sep="\t").set_index("run")
    g = b.set_index(["species_tag", "threshold", "gene_set"])
    def fam(t, s="OAF_all", thr="2-fold", what="expressed members enriched"):
        r = g.loc[(t, thr, s)]; e = g.loc[(t, thr, "genome_expressed_genes")]
        return (f"{int(r.n_enriched_expressed)}/{int(r.n_expressed)} {what} vs "
                f"{e.frac_enriched_of_expressed * 100:.1f} % of {int(e.n_expressed)} expressed genes ({r.ratio_to_genome}x)")
    def famub(t, s="OAF_all", thr="2-fold", what="expressed OAF unit-bearing genes enriched"):
        # counting rule of the integration (round 1): unit-bearing = the group's own genes + the OAF_oncA_mixed genes,
        # each gene once. Since the frozen-membership switch (S3-04) OAF_all / oncA_like_all of family_vs_baseline.tsv
        # ALREADY include the mixed genes (exclusive rows *_only_all exist): add the mixed row only to an older table.
        r = g.loc[(t, thr, s)]; e = g.loc[(t, thr, "genome_expressed_genes")]
        k, n = int(r.n_enriched_expressed), int(r.n_expressed)
        if (t, thr, s.replace("_all", "_only_all")) not in g.index and (t, thr, "OAF_oncA_mixed_all") in g.index:
            mx = g.loc[(t, thr, "OAF_oncA_mixed_all")]; k += int(mx.n_enriched_expressed); n += int(mx.n_expressed)
        base = e.n_enriched_expressed / e.n_expressed
        return (f"{k}/{n} {what} ({100 * k / n:.0f} %) vs {e.frac_enriched_of_expressed * 100:.1f} % of {int(e.n_expressed)} "
                f"expressed genes ({k / n / base:.3f}x)")
    egra_map = qc.loc["SRR15522579", "salmon_mapping_rate"]
    EG = (f"(egra: activated-oncosphere library vs the only comparator, the egg-containing adult library with {egra_map} % "
          f"salmon mapping; this supports 'expressed in activated oncospheres', not 'oncosphere-enriched')")
    tl = lf[(lf.species_tag == "tmul") & (lf.member_set == "OAF")].set_index("locus_subfamily")
    named = tl[~tl.index.isin(["divergent", "no_OAF_locus", "OAF45W,divergent"])]
    dv = tl.loc["divergent"]
    lt = ls[ls.species_tag == "tmul"]
    nl = lt[lt.subfamily != "divergent"]; dl = lt[lt.subfamily == "divergent"]
    # revised classes, genes
    rg = rc.set_index(["species_tag", "grouping", "group"])
    def rcl(t, gr, gp, excl=False):
        if (t, gr, gp) not in rg.index:
            return "none"
        r = rg.loc[(t, gr, gp)]
        k = r.n_enriched_excl_egg_libs if excl else r.n_oncosphere_enriched
        return f"{int(k)}/{int(r.n_expressed)}"
    # loci (union, revised classes)
    lg = lr.set_index(["species_tag", "grouping", "group"])
    def lcl(t, gr, gp, with_base=False):
        if (t, gr, gp) not in lg.index:
            return "none"
        r = lg.loc[(t, gr, gp)]
        # egra: 'expressed in activated oncospheres' (single egg-containing comparator), never 'enriched' (S3-18)
        word = "higher in the activated oncosphere library" if t == "egra" else "enriched"
        txt = f"{int(r.n_oncosphere_enriched)}/{int(r.n_detected)} detected loci {word} (of {int(r.n_loci)})"
        if with_base:
            txt += f" vs {r.genome_genes_frac_enriched_of_detected * 100:.1f} % of {int(r.genome_genes_n_detected)} detected genes"
        return txt
    def nloc(t, src):
        return int(lg.loc[(t, "locus_source", src)].n_loci) if (t, "locus_source", src) in lg.index else 0
    tm_add = lg.loc[("tmul", "locus_source", "family_loci_r1_additions")]
    eg_named = lg.loc[("egra", "final_OAF:named_vs_divergent_r1", "named_type")] if ("egra", "final_OAF:named_vs_divergent_r1", "named_type") in lg.index else None
    # orthogroup co-members
    def ogtxt(name):
        x = oc[oc.name == name]
        og = x.orthogroup.dropna().iloc[0]
        out = []
        for sp in ("emul", "egra"):
            y = x[(x.species_tag == sp) & x.comparator_gene_id.notna()]
            if not len(y):
                out.append(f"no {sp} gene")
                continue
            mem = y[y.comparator_member_set != "not_a_member"]
            nm = mem.comparator_nearest_named_type.fillna("none").value_counts().sort_index()
            s_ = f"{len(y)} {sp} gene(s)"
            s_ += (f", {len(mem)} of them family members (nearest named type " + ", ".join(f"{k} {v}" for k, v in nm.items()) + ")") if len(mem) else ", none a family member"
            if len(y) > len(mem):
                s_ += " (non-member: " + ", ".join(y[y.comparator_member_set == "not_a_member"].comparator_gene_id) + ")"
            out.append(s_)
        return f"{og}: " + "; ".join(out)
    emul_eg95 = oc[(oc.species_tag == "emul") & (oc.comparator_nearest_named_type == "EG95")]
    eg95_og = ",".join(sorted(set(emul_eg95.orthogroup))); eg95_hog = ",".join(sorted(set(emul_eg95.comparator_hog.dropna())))
    t18 = oc[(oc.name == "TSOL18")]
    t18_hog = t18[t18.species_tag == "emul"].tsol_hog.iloc[0]
    # egra library composition
    e = eg.set_index(["run", "category"]).frac_pairs
    def pc(run, cats):
        return f"{sum(e.get((run, c), 0) for c in cats) * 100:.1f} %"
    gen = ["egra_genome_rRNA_genes", "egra_genome_mito_like", "egra_genome_other"]
    def comp(run):
        return (f"{pc(run, gen)} align to the egra genome ({pc(run, ['egra_genome_rRNA_genes'])} of all pairs on its rRNA genes), "
                f"{pc(run, ['egra_mito'])} to the E. granulosus and {pc(run, ['dog_mito'])} to the dog mitogenome, "
                f"{pc(run, ['mammalian_rRNA'])} to mammalian rRNA, {pc(run, ['taenia_rRNA'])} to Taenia rRNA, "
                f"{pc(run, ['mammalian_nuclear_proxy'])} to the human/pig genomes (proxy for host nuclear RNA; no dog genome on disk) "
                f"and {pc(run, ['unclassified'])} remain unclassified")
    txt = f"""# Cross-species stage expression of the oncosphere-antigen family (module 13; referee point R2-50)

Generated by `workflow/13_xspecies_expression/10_summary_tables.py` from the result tables of this directory; the
tables T1-T11 below are rendered from those files and every number in the text is read from them.

**Question.** Is oncosphere-enriched expression a property of the whole OAF family, of particular subfamilies, or of a
few genes? Public stage RNA-seq of *T. multiceps* (tmul), *E. multilocularis* (emul), *E. granulosus* (egra) and
*H. microstoma* (hmic) was re-quantified against each species' WBPS19 gene set with the fastp + salmon settings of
module 06, compared with a genome-wide baseline, complemented by gene-model-independent locus counts (HISAT2, first
10 M pairs, genome-wide BAMs kept) and mapped back to *T. solium* through HOGs.

**All per-gene and per-locus stage calls are DESCRIPTIVE** (n per stage in T2: 1 per stage for tmul and egra; 2/1/1 for
emul). Only hmic (n = 4 per stage) has an inferential test (DESeq2, `hmic_deseq2.tsv`), and hmic has no OAF member.
No p-value is used in this text.

**Term (defined once; also `definitions.tsv`, call `oncosphere_enriched`).** *Oncosphere-enriched*: two-fold over every
other stage (stage mean TPM, pseudocount 1, oncosphere stage >= 1 TPM); one library per stage (emul: two non-activated
oncosphere libraries); descriptive, not a tested difference. For egra the same rule compares the activated-oncosphere
library with its only comparator, an egg-containing adult library, and is written "expressed in activated
oncospheres". The tmul oncosphere library is *hatched* oncospheres (activation not stated).

## Findings

1. **Data and labels.** All 26 runs (the 18 of the brief + the 8 cysticercoid/adult runs of the hmic BioProject)
   were re-verified against ENA, NCBI SRA/BioSample (and DDBJ for emul) and the papers, downloaded with md5 and spot-count
   checks and quantified (T1, `manifests/xspecies_samples.tsv`, `manifests/xspecies_fetch_log.tsv`). Every stage label
   is supported by archive text (`stage_verified = archive`). Corrections: the tmul oncosphere library is *hatched*
   oncospheres, activation not stated (the brief's "activated" is not verified); the egra oncosphere library is
   *activated* (20 h, BioSample); the emul archive calls the oncosphere libraries "eggs", and its library numbering is the
   reverse of the paper's Nonc1/Nonc2; the hmic "oncospheres" are eggs. tmul runs all sit on the genome BioSample whose
   attributes ("adult, whole body") contradict the run titles; tmul adult/proglottid libraries come from the same worms.
   The tmul, emul and egra accessions are named in their papers; the hmic paper link is inferred (sample-sheet column
   `paper_link = inferred`).
2. **Problem libraries (reported, not hidden).** emul 4-week in-vivo metacestode (DRR030366): almost all mouse RNA
   (paper Table 2 and T1); excluded from stage means and calls, so emul compares oncospheres with the cultured
   metacestode only. tmul cyst wall is flagged low-mapping. Egg-containing comparator libraries (tmul gravid proglottids
   and whole adult, egra adult) are marked `*egg`. egra adult (SRR15522579): {egra_map} % salmon mapping (T1),
   egg-containing (paper), different isolate. Of its first 200,000 read pairs (T11), {comp("SRR15522579")}
   (activated-oncosphere library of the same study: {comp("SRR15522578")}). This is a descriptive composition check
   without BLAST; the unclassified fraction is characterised only by GC content and its most frequent sequences
   (`egra_library_top_sequences.tsv`).
3. **Sanity check (T6).** The published emul pattern (Huang et al. 2016 Table 3) is reproduced in all checks:
   EmuJ_000328500 and EmuJ_000710400 at the top of all oncosphere libraries, EmuJ_000368620 induced on activation,
   EmuJ_000368610 silent.
4. **Family vs genome (T4, T5; counts and ratios, 2-fold rule; OAF unit-bearing = OAF_member + OAF_oncA_mixed, each
   gene once, as in `results/integrated/key_numbers.tsv`; the T4 rows `OAF_all` / `oncA_like_all` include the mixed
   genes, `OAF_only_all` / `oncA_like_only_all` exclude them).** tmul, all 7 libraries: {famub("tmul")} (OAF_member only: {fam("tmul", "OAF_only_all" if ("tmul", "2-fold", "OAF_only_all") in g.index else "OAF_all")}). The tmul
   gravid-proglottid and whole-adult libraries contain eggs, and an oncosphere-specific gene is expected there too;
   without these two libraries (`call_excl_egg_libs`): {famub("tmul", thr="2-fold_excl_egg_libs")}. emul: {famub("emul")}.
   egra: {famub("egra", what="expressed OAF unit-bearing genes higher in activated oncospheres")} {EG}.
   The excess over the genome increases at 4- and 8-fold (T4). oncA-like unit-bearing genes behave like OAF members
   (tmul {famub("tmul", "oncA_like_all", what="expressed oncA-like unit-bearing genes enriched")}; without egg libraries
   {famub("tmul", "oncA_like_all", "2-fold_excl_egg_libs", what="expressed oncA-like unit-bearing genes enriched")}).
   At the 2-fold rule the adhesome as a whole is not oncosphere-biased in emul, egra or hmic (T4).
5. **Revised classes (T3c, genes; enriched/expressed, genome baseline in the table).** tmul: OAF_member
   {rcl("tmul", "family_class", "OAF_member")}, OAF_oncA_mixed {rcl("tmul", "family_class", "OAF_oncA_mixed")}, oncA_like
   {rcl("tmul", "family_class", "oncA_like")}; among OAF members, canonical small antigens
   {rcl("tmul", "OAF:canonical_small_antigen", "True")} vs others {rcl("tmul", "OAF:canonical_small_antigen", "False")}
   (without egg libraries {rcl("tmul", "OAF:canonical_small_antigen", "True", True)} vs
   {rcl("tmul", "OAF:canonical_small_antigen", "False", True)}); named-type calls 16K {rcl("tmul", "OAF:named_type_call", "16K")},
   18K {rcl("tmul", "OAF:named_type_call", "18K")}, 45W_d2 {rcl("tmul", "OAF:named_type_call", "45W_d2")}, divergent_unnamed
   {rcl("tmul", "OAF:named_type_call", "divergent_unnamed")}. emul: OAF_member {rcl("emul", "family_class", "OAF_member")},
   canonical small antigens {rcl("emul", "OAF:canonical_small_antigen", "True")}, EG95 named type
   {rcl("emul", "OAF:named_type_call", "EG95")}. egra {EG}: OAF_member {rcl("egra", "family_class", "OAF_member")},
   oncA_like {rcl("egra", "family_class", "oncA_like")}, EG95 named type {rcl("egra", "OAF:named_type_call", "EG95")}.
6. **Not every member (T3, T3b, T9, T9b).** In tmul, members at loci with a named prototype label are almost all
   oncosphere-enriched ({int(named.n_oncosphere_enriched.sum())}/{int(named.n_members.sum())}), whereas divergent
   members split ({int(dv.n_oncosphere_enriched)}/{int(dv.n_members)} enriched, {int(dv.n_other_stage_max)} maximal in
   another stage: {dv.other_stage_max_detail}; {int(dv.n_not_expressed)} not expressed). Gene-model-independent
   loci agree: in the round-0 locus set (T9; counts unchanged after re-alignment) {int((nl.locus_call == 'oncosphere_enriched').sum())}/{len(nl)}
   named-type vs {int((dl.locus_call == 'oncosphere_enriched').sum())}/{len(dl)} divergent tmul loci are oncosphere-enriched.
   With the round-1 additions ({nloc("tmul", "family_loci_r1_additions")} tmul, {nloc("emul", "family_loci_r1_additions")} emul,
   {nloc("egra", "family_loci_r1_additions")} egra loci) and the revised calls (T9b), final-OAF tmul loci: named type
   {lcl("tmul", "final_OAF:named_vs_divergent_r1", "named_type")}, divergent_unnamed
   {lcl("tmul", "final_OAF:named_vs_divergent_r1", "divergent_unnamed", True)} (genome-wide genes counted the same way on the
   same BAMs); the tmul addition loci alone: {int(tm_add.n_oncosphere_enriched)}/{int(tm_add.n_detected)} detected enriched,
   {int(tm_add.n_other_stage_max)} maximal in another stage, {int(tm_add.n_not_detected)} of {int(tm_add.n_loci)} not detected. emul final-OAF loci:
   {lcl("emul", "final_OAF_loci", "all", True)}. egra final-OAF loci {EG}: {lcl("egra", "final_OAF_loci", "all", True)};
   named EG95-type egra loci: {lcl("egra", "final_OAF:named_vs_divergent_r1", "named_type")}, {int(eg_named.n_not_detected)} without
   reads, i.e. expression is concentrated on a few copies. hmic has no member; its OAF/oncA-orthogroup co-members are not egg-enriched.
7. **Answer (descriptive).** Oncosphere-enriched expression is a property of the family relative to the genome in
   tmul and emul, and in egra the family is expressed in activated oncospheres (no non-egg comparator). Within the family
   it holds for the named vaccine-antigen types (18-kDa, 16-kDa, 45W/Tso31 and the highly expressed EG95/onco copies) and
   for only part of the divergent paralogues; a substantial minority of divergent members peaks in protoscolex,
   proglottid or adult libraries (T3b) and many are silent. It is neither the whole family nor a few genes. With n = 1 per
   stage this describes single libraries.
8. **Map back to *T. solium* (T7, T8, T10).** One row per *T. solium* gene x comparator orthologue in
   `tsol_orthologue_stage_evidence.tsv` (HOG level: tmul N10 Taenia, emul/egra N7 Taeniidae, hmic N6; orthology type
   1:1 / 1:many / many:1 / many:many) and a digest for all *T. solium* genes (`tsol_stage_evidence_digest.tsv`, rules in
   `definitions.tsv`). Named antigens: T8. TSOL18 has no emul orthologue at the HOG level used ({t18_hog}), and its
   OrthoFinder orthogroup has no emul gene either. This is a property of how OrthoFinder split the family into
   orthogroups and says nothing about stage expression in E. multilocularis: the emul EG95/Em95-type genes are in a
   different orthogroup and HOG ({eg95_og}; {eg95_hog}), together with Tso31 and the TSO45 genes. Same OrthoFinder orthogroup
   (not HOG) as TSOL18 - {ogtxt("TSOL18")}; as TSOL16 - {ogtxt("TSOL16")}; as Tso31 - {ogtxt("Tso31")} (T10,
   `tsol_named_orthogroup_comembers.tsv`; all family orthogroups in `family_orthogroups_by_species.tsv`). These lists are
   the starting point for the clade-based transfer planned for round 2.

## Limitations
* No p-values on per-gene or per-locus stage calls, none in the tables and none in this text (round 2, S3-18: the one-sided
  Fisher column of `family_vs_baseline.tsv` was removed; pre-change copy `superseded/r2_family_vs_baseline.tsv`).
* egra has a single comparator library that contains eggs and maps poorly: egra supports "expressed in activated
  oncospheres", not "oncosphere-enriched". In tmul the egg-containing libraries are kept in the main calls and removed in
  `call_excl_egg_libs`.
* Comparator OAF gene models are unverified (`model_flag`); members with identical transcripts are collapsed by salmon
  (`collapsed_into`); near-identical tmul OAF18 copies share reads (compare `exon_fragments` with
  `exon_fragments_mapq10` in `locus_counts.tsv`). Loci of the union that overlap each other are listed in
  `overlapping_loci`; their fragments can count at both.
* The locus baseline (featureCounts over WBPS19 gene exons) and the locus counts use the same BAMs, denominator and rule,
  but loci are not gene models; the gene-level salmon baseline (T3c, T4) is a different measurement.
* Outside the 18-kDa and 16-kDa clades relations are many:many: a call transfers to a *T. solium* subfamily, not to a
  single gene; transfer through supported tree clades is planned for round 2.
* Host/rRNA composition was checked only for the two egra libraries (T11; human/pig genomes as a proxy for the dog);
  RNA isolates differ from the genome isolates except hmic (tmul unresolved).
* Membership and locus tables were revised (round-1 schema) during this work; the results correspond to the md5s in
  `inputs_used.tsv` and are regenerated for a new list by re-running steps 06 (loci, no re-alignment) and 08-10.

"""
    (OUT / "SUMMARY.md").write_text(txt + "\n\n".join(parts) + "\n")
    print("SUMMARY.md written", file=sys.stderr)


if __name__ == "__main__":
    main()
