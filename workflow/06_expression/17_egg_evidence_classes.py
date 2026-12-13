#!/usr/bin/env python3
"""Brief A, step 17 (R2-07 canonical; R3-17, R2-42, R2-08): calibrated egg-evidence classes for every WBPS19 gene
and for every OAF / oncA-like locus. Replaces the "egg-detected" flag (salmon TPM >= 1 in >= 1 of 2 libraries).

Per gene and egg library (egg_rep1 = SRR14668032, egg_rep2 = SRR14668033; HISAT2, full depth):
  exon fragments (all / unique NH:i:1 / MAPQ>=10) = distinct fragments with >= 1 aligned base on a CDS exon;
  spliced fragments = distinct fragments with an N operation exactly equal to an annotated intron (junction
  convention of step 10 / agent B: primary alignments, both anchors >= 8, one count per fragment per intron);
  null: exon-unique count vs the PRIMARY null of step 13 (same exon structure placed >= 2 kb from any gene/OAF
  locus), per exonic-length class: above_null = count > 99th percentile; empirical p = (1 + #null >= count) /
  (1 + n null placements of the class);
  local background: unique fragments on own introns + 2-kb flanks (minus every gene span and every exon) vs exons;
  one-sided binomial test with p0 = effective-length share (length + mean fragment length - 1 per interval);
  locally_enriched = p < 0.01 and exon density > background density.
Spliced-fragment threshold S (unique fragments over all annotated introns of the gene, per library): the
smallest S for which the expected number of genes reaching S by background alone, estimated from random
intergenic GT..AG pairs (step 13; zero hits are replaced by the 95 % upper bound 3/n), is < 1 per library.
Contamination: (1) unique exon fragments of every gene with any evidence (above null or spliced in >= 1 library)
are re-mapped competitively with salmon (selective alignment, --writeMappings) against the screen index
data/rnaseq/index/salmon_screen (T. solium mRNA + genome + mtDNA + Taenia rRNA + pig + human cDNA/ncRNA + human
45S rDNA); a fragment is host-compatible when a pig/human target scores >= its best parasite target;
(2) mismatch rate of egg exon fragments vs the same gene in the three cyst libraries; (3) host-similarity class
(results/orthology/tsol_host_similarity.tsv). contamination_flag is descriptive and does not change the class.
Not assessable: salmon-collapsed identical genes, genes on rDNA / mtDNA-like regions, and genes whose exons are
not uniquely mappable (>= 5 fragments in the genomic-DNA control + three cyst libraries and < 50 % of them unique).
Classes (mutually exclusive, precedence top-down; definitions table: egg_evidence_class_definitions.tsv).
Outputs: results/expression/egg_evidence_genes.tsv, egg_evidence_family_loci.tsv, egg_evidence_class_definitions.tsv,
egg_evidence_summary_counts.tsv, egg_replicate_concordance.tsv; new columns in gene_stage_summary.tsv.

Fix-back wave 2 (ADDED; egg_evidence_class, its nine values and rules and every pre-existing column are unchanged):
  egg_rna_evidence   second, recommended scale built on unique spliced fragments on annotated introns only (exon
                     coverage is dominated by unevenly amplified DNA and is not evidence of transcription):
                     spliced_replicated_strong (>= K in EACH library), spliced_replicated (>= S in each), spliced_one_library,
                     no_spliced_read_multiexon, not_assessable_single_exon, not_assessable. K = smallest k of the ladder
                     1, 2, 3, 5, 10, 20, 50 at which the genes reaching k in both libraries exceed the number expected for
                     two independent gene lists of the same sizes by >= 20-fold (chance coincidences <= 5 % of the overlap).
  new gene columns   splicing_assessable, egg_spliced_min_unique, egg_spliced_max_unique, egg_rna_evidence (appended after
                     `exons`); egg_rna_evidence also appended to gene_stage_summary.tsv.
  new tables         egg_rna_evidence_definitions.tsv, egg_spliced_support_ladder.tsv, egg_class_observed_vs_null.tsv,
                     egg_replicated_spliced_genes.tsv, egg_contamination_summary.tsv, egg_family_evidence_by_class.tsv,
                     egg_family_loci_vs_splice_evidence.tsv; new columns recommended_use / n_genes_expected_under_null in
                     egg_evidence_class_definitions.tsv (evidence_strength reworded; 'none' kept exactly where it was);
                     egg_rna_evidence columns and new gene-set rows in egg_evidence_summary_counts.tsv.
  family loci        egg_evidence_family_loci.tsv keeps every pre-existing row and column and APPENDS rows for the revised
                     family definition (22 tsol_wbps loci of family_loci_r1_additions.tsv with their overlapping WBPS models,
                     and every current / pre-revision WBPS family gene without a row yet) and columns (membership, coordinate
                     cluster, egg_rna_evidence).
Usage: python3 -I 17_egg_evidence_classes.py   (run through slots.py 2: the contamination screen runs salmon -p 2)
       python3 -I 17_egg_evidence_classes.py --loci-only   (from an existing egg_evidence_genes.tsv: loci, summaries,
       egg_rna_evidence columns and tables; pre-existing gene-table columns are rewritten byte-for-byte)
"""
import gzip, importlib.util, json, re, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("eggref", HERE / "12_egg_reference.py")
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
ROOT, CAL, RES = E.ROOT, E.CAL, E.ROOT / "results/expression"
import sys  # noqa: E402
sys.path.insert(0, str(HERE.parents[1] / "workflow" / "lib"))
import family_membership as fmem  # noqa: E402  (frozen family membership, S3-04; the only membership source)
# Masters: every CURRENT set is read from the round-1 master; every PRE-revision set (the 34 round-0 OAF members,
# column oaf_member) from the frozen round-0 master, because the round-1 master has no column oaf_member
# (round-1 integration, phase 4; origin and md5 in results/integrated/superseded_round0/README.md).
MASTER_CURRENT = ROOT / "results/integrated/tsol_adhesome_master.tsv"
MASTER_ROUND0 = ROOT / "results/integrated/superseded_round0/tsol_adhesome_master.round0.tsv"


def oaf34_prerevision():
    """the 34 pre-revision (round-0) WBPS OAF members: column oaf_member == 1 of the frozen round-0 master."""
    m0 = pd.read_csv(MASTER_ROUND0, sep="\t", usecols=["gene_id", "oaf_member"], dtype=str)
    return set(m0.gene_id[m0.oaf_member == "1"])
ENV = E.ENVBIN
EGG = {"egg_rep1": "SRR14668032", "egg_rep2": "SRR14668033"}
CYST = ["cyst_noncultured_rep1", "scolex_rep3", "vesicular_bladderwall_rep1"]
SUF = {"egg_rep1": "rep1", "egg_rep2": "rep2"}
FLANK = 2000
Q_PRIMARY, Q_STRICT = "q99", "q99.9"
LOCAL_P = 0.01

CLASS_DEF = [
    ("f_not_assessable", "not assessable", "salmon-collapsed identical gene, gene on an rDNA / mtDNA-like region, or exons not uniquely mappable (>= 5 fragments in gDNA control + 3 cyst libraries, < 50 % unique)", "none"),
    ("a_spliced_replicated", "spliced, replicated", ">= S unique spliced fragments on annotated introns in BOTH libraries AND exon coverage above background (calibrated joint rule) in BOTH libraries", "solid"),
    ("b1_spliced_both_exon_not_above_background", "spliced in both libraries, exon coverage not above background", ">= S unique spliced fragments on annotated introns in BOTH libraries, but exon coverage above background in at most one library", "moderate (RNA of this gene present in both libraries; abundance not separable from background)"),
    ("b2_spliced_one_library", "spliced in one library", ">= S unique spliced fragments on annotated introns in exactly one library", "moderate-weak (not replicated)"),
    ("c1_unspliced_replicated_multiexon", "unspliced coverage, replicated (multi-exon)", "exon coverage above background in BOTH libraries; no library reaches S spliced fragments although the model has annotated introns", "weak (unspliced coverage only)"),
    ("c2_unspliced_replicated_singleexon", "unspliced coverage, replicated (single-exon; splicing not assessable)", "as c1 but the gene model has a single exon", "weak (unspliced coverage only)"),
    ("d_unspliced_one_library", "unspliced coverage, one library", "exon coverage above background in exactly one library; no spliced support", "weak (unspliced coverage only)"),
    ("e1_coverage_not_above_local_background", "exon coverage, but not above local background", "exon count >= the joint threshold or > the global q99 in >= 1 library, but not locally enriched (exon density not significantly above own introns + 2-kb flanks): genomic-DNA-like or region-wide signal", "none"),
    ("e_not_above_background", "not above background", "exon count below the joint threshold and <= global q99 in both libraries, and < S spliced fragments in both", "none"),
]
ABOVE_BG_RULE = ("exon coverage above background in a library = unique exon fragments >= t_joint (smallest count with "
                 "P_null(count >= t AND locally enriched) <= 1 % in the gene's exonic-length class, primary null) AND locally enriched "
                 "(one-sided binomial p < 0.01, exon density > own introns + 2-kb flanks)")
EVIDENCE_ORDER = [c[0] for c in CLASS_DEF]
# fix-back wave 2: evidence_strength reworded (CLASS_DEF keeps the original wording for reference; 'none' unchanged),
# recommended_use = whether the class counts as egg RNA evidence. {obs}/{exp}/{n} are filled from egg_class_observed_vs_null.tsv.
STRENGTH_R1 = {
    "f_not_assessable": "none",
    "a_spliced_replicated": "replicated spliced-RNA evidence (as b1; the exon coverage is in addition above the DNA background, which adds no evidence of RNA)",
    "b1_spliced_both_exon_not_above_background": "replicated spliced-RNA evidence",
    "b2_spliced_one_library": "spliced-RNA evidence in one library (not replicated)",
    "c1_unspliced_replicated_multiexon": "weak (unspliced exon coverage only; not evidence of RNA): {obs} genes observed vs {exp} expected under the intergenic null among {n} assessable genes without spliced reads",
    "c2_unspliced_replicated_singleexon": "weak (unspliced exon coverage only; not evidence of RNA; single-exon model): {obs} genes observed vs {exp} expected under the intergenic null among {n} assessable single-exon genes",
    "d_unspliced_one_library": "weak (unspliced exon coverage only, one library; not evidence of RNA): {obs} genes observed vs {exp} expected under the intergenic null among {n} assessable genes without spliced reads",
    "e1_coverage_not_above_local_background": "none",
    "e_not_above_background": "none",
}
RECOMMENDED_USE = {c: ("yes" if c in ("a_spliced_replicated", "b1_spliced_both_exon_not_above_background", "b2_spliced_one_library") else "no")
                   for c in EVIDENCE_ORDER}
LADDER_K = [1, 2, 3, 5, 10, 20, 50]
K_MIN_ENRICHMENT = 20.0      # K = smallest k with observed both-library overlap >= 20 x the independence expectation
RNA_DEF = [
    ("spliced_replicated_strong", ">= K unique spliced fragments on annotated introns in EACH egg library",
     "replicated spliced-RNA evidence, robust (well above chance coincidence of the two libraries)", "yes"),
    ("spliced_replicated", ">= S and < K unique spliced fragments in the weaker library (>= S in each library)",
     "replicated spliced-RNA evidence", "yes"),
    ("spliced_one_library", ">= S unique spliced fragments in exactly one library",
     "spliced-RNA evidence in one library (not replicated; 2 eggs per library, few cells sampled)", "yes"),
    ("no_spliced_read_multiexon", "multi-exon model, 0 unique spliced fragments on its annotated introns in both libraries",
     "not detected; NOT evidence of absence (read with egg_detection_power.tsv: zero-read upper bounds on TPM)", "no"),
    ("not_assessable_single_exon", "single-exon model (no annotated intron): no spliced read can exist",
     "not assessable by splicing; exon coverage is the only possible signal and it is not evidence of RNA", "no"),
    ("not_assessable", "egg_evidence_class f_not_assessable (salmon-collapsed identical gene, rDNA / mtDNA-like region, or exons not uniquely mappable)",
     "not assessable", "no"),
]
RNA_ORDER = [r[0] for r in RNA_DEF]
NEW_GENE_COLS = ["splicing_assessable", "egg_spliced_min_unique", "egg_spliced_max_unique", "egg_rna_evidence"]
FAMILY_CLASSES_CURRENT = ("OAF_member", "OAF_oncA_mixed", "oncA_like", "family_associated_noFnIII")


def iv_subtract(s, e, ms, me):
    """subtract merged intervals (ms, me) from sorted, non-overlapping (s, e); returns lists."""
    out_s, out_e = [], []
    for a, b in zip(s, e):
        i = np.searchsorted(me, a, side="right"); cur = a
        while i < len(ms) and ms[i] < b:
            if ms[i] > cur:
                out_s.append(cur); out_e.append(ms[i])
            cur = max(cur, me[i]); i += 1
        if cur < b:
            out_s.append(cur); out_e.append(b)
    return out_s, out_e


def parse_exons(s, off):
    ex = [tuple(map(int, x.split("-"))) for x in s.split(",")]
    return [off + a - 1 for a, b in ex], [off + b for a, b in ex]


def gene_feature_counts(F, ref, feats):
    """feats: list of (exon_s list, exon_e list) per feature (global). Returns count dict per feature."""
    fs, fe, fid = [], [], []
    for i, (s, e) in enumerate(feats):
        fs.extend(s); fe.extend(e); fid.extend([i] * len(s))
    return E.count_fragments(F, fs, fe, fid, len(feats), return_pairs=True)


def eff_len(s, e, fl):
    return float(sum(max(0, b - a) + fl - 1 for a, b in zip(s, e) if b > a))


def load_junctions(lab):
    J = pd.read_csv(CAL / f"{lab}.junction_fragments.tsv.gz", sep="\t")
    return J


def salmon_gene(run):
    q = pd.read_csv(ROOT / f"data/rnaseq/salmon/{run}/quant.sf", sep="\t")
    t2g = pd.read_csv(ROOT / "data/rnaseq/ref/tx2gene.tsv", sep="\t").set_index("transcript_id").gene_id
    q["gene_id"] = q.Name.map(t2g)
    return q.groupby("gene_id").NumReads.sum()


def spliced_threshold(sbg, introns_per_gene):
    """smallest S with expected background genes < 1 (per library); returns S and the table rows."""
    rows, S_lib = [], {}
    for lab in EGG:
        r = sbg[sbg.library == lab].iloc[0]
        n = r.random_GTAG_pairs
        rate1 = max(r.random_GTAG_rate_ge1, 3.0 / n); rate2 = max(r.random_GTAG_rate_ge2, 3.0 / n)
        exp1 = float((1 - (1 - rate1) ** introns_per_gene).sum()); exp2 = float((1 - (1 - rate2) ** introns_per_gene).sum())
        S_lib[lab] = 1 if exp1 < 1 else 2
        rows.append(dict(library=lab, random_pairs=n, observed_rate_ge1=r.random_GTAG_rate_ge1, used_rate_ge1=rate1,
                         expected_background_genes_S1=round(exp1, 3), observed_rate_ge2=r.random_GTAG_rate_ge2, used_rate_ge2=rate2,
                         expected_background_genes_S2=round(exp2, 3), S_chosen=S_lib[lab]))
    return max(S_lib.values()), rows


def contamination_screen(genes_sel, ref, frag_pairs, out_dir):
    """Re-map unique exon fragments of selected genes against the screen index. Returns per gene table."""
    import pysam
    out_dir.mkdir(parents=True, exist_ok=True)
    res = out_dir / "screen_per_gene.tsv"
    if res.exists():
        return pd.read_csv(res, sep="\t")
    g = ref["genes"].set_index("gene_id")
    rows = []
    for lab, run in EGG.items():
        bam = ROOT / f"data/antigen_family/rnaseq/{run}.tsol_wbps.bam"
        fq1, fq2 = out_dir / f"{lab}_1.fq", out_dir / f"{lab}_2.fq"
        owner = {}   # normalized qname -> gene
        with pysam.AlignmentFile(str(bam)) as B, open(fq1, "w") as o1, open(fq2, "w") as o2:
            for gid in genes_sel:
                r = g.loc[gid]; ex = [tuple(map(int, x.split("-"))) for x in r.exons.split(",")]
                reads = {}
                for a, b in ex:
                    for x in B.fetch(r.contig, a - 1, b):
                        if x.flag & 0x904 or x.get_tag("NH") != 1:
                            continue
                        blocks = x.get_blocks()
                        if not any(s < b and e > a - 1 for s, e in blocks):
                            continue
                        q = x.query_name[:-2] if x.query_name[-2:] in ("/1", "/2") else x.query_name
                        reads.setdefault(q, set()).add(x.is_read1)
                # fetch the mates: one pass over the gene span +- 1 kb
                want = set(reads)
                recs = {}
                for x in B.fetch(r.contig, max(0, r.start - 1001), r.end + 1000):
                    if x.flag & 0x904:
                        continue
                    q = x.query_name[:-2] if x.query_name[-2:] in ("/1", "/2") else x.query_name
                    if q in want:
                        s = x.get_forward_sequence(); ql = "".join(chr(c + 33) for c in x.get_forward_qualities())
                        recs.setdefault(q, {})[1 if x.is_read1 else 2] = (s, ql)
                for q, d in recs.items():
                    if q in owner:
                        continue
                    if 1 in d and 2 in d:
                        owner[q] = gid
                        o1.write(f"@{q}\n{d[1][0]}\n+\n{d[1][1]}\n"); o2.write(f"@{q}\n{d[2][0]}\n+\n{d[2][1]}\n")
        pd.Series(owner).rename("gene_id").to_csv(out_dir / f"{lab}.owner.tsv", sep="\t", index_label="qname")
        sam = out_dir / f"{lab}.mappings.sam"
        subprocess.run([f"{ENV}/salmon", "quant", "-i", str(ROOT / "data/rnaseq/index/salmon_screen"), "-l", "A",
                        "-1", str(fq1), "-2", str(fq2), "--validateMappings", "-p", "2", "-o", str(out_dir / f"{lab}_quant"),
                        f"--writeMappings={sam}"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        best = {}
        for l in open(sam):
            if l.startswith("@"):
                continue
            p = l.split("\t", 12)
            if int(p[1]) & 4:
                continue
            m_ = re.search(r"AS:i:(-?\d+)", l)
            if not m_:
                continue
            asc = int(m_.group(1)); t = p[2].split("|", 1)[0]
            org = "host" if t in ("PIG", "HUMAN", "HUMANrDNA") else ("parasite_rRNA_mt" if t in ("TAENIArRNA", "TSOLMT") else "parasite")
            d = best.setdefault(p[0], {})
            d[org] = max(d.get(org, -10 ** 9), asc)
        for q, gid in owner.items():
            d = best.get(q)
            if d is None:
                st = "unmapped_in_screen"
            else:
                bp = max(d.get("parasite", -10 ** 9), d.get("parasite_rRNA_mt", -10 ** 9)); bh = d.get("host", -10 ** 9)
                st = "host_better" if bh > bp else ("host_tied" if bh == bp else ("parasite_rRNA_mt" if d.get("parasite_rRNA_mt", -10 ** 9) >= d.get("parasite", -10 ** 9) else "parasite"))
            rows.append((lab, gid, st))
        for f in (fq1, fq2, sam):
            f.unlink()
    d = pd.DataFrame(rows, columns=["library", "gene_id", "status"])
    t = d.pivot_table(index="gene_id", columns="status", aggfunc="size", fill_value=0)
    for c in ("parasite", "parasite_rRNA_mt", "host_tied", "host_better", "unmapped_in_screen"):
        if c not in t:
            t[c] = 0
    t = t.reset_index()
    t["screened_pairs"] = t[["parasite", "parasite_rRNA_mt", "host_tied", "host_better", "unmapped_in_screen"]].sum(axis=1)
    t.to_csv(res, sep="\t", index=False)
    return t


def evidence_for_models(models, ref, F, J, nullq, nullcounts, S, fl, lab):
    """nullq[(lab, length_class)] = {"q99", "q99.9", "t_joint"}."""
    """models: DataFrame with model_id, contig, strand, exons (1-based 'a-b,...'). Per-model stats for one library."""
    off = ref["offset"]; m = ref["masks"]
    gsp = (m["genespan_s"], m["genespan_e"]); exm = (m["exon_s"], m["exon_e"])
    feats, bgs, introns = [], [], []
    for r in models.itertuples():
        o = off[r.contig]; es, ee = parse_exons(r.exons, o)
        es, ee = list(map(int, es)), list(map(int, ee))
        feats.append((es, ee))
        ins = [(ee[i], es[i + 1]) for i in range(len(es) - 1)]
        introns.append([(r.contig, ee[i] - o + 1, es[i + 1] - o) for i in range(len(es) - 1)])
        a, b = min(es), max(ee)
        fl_s, fl_e = iv_subtract([a - FLANK, b], [a, b + FLANK], *gsp)
        in_s, in_e = iv_subtract([x for x, y in ins], [y for x, y in ins], *exm)
        bs, be = E.merge(list(fl_s) + list(in_s), list(fl_e) + list(in_e))
        bgs.append((list(bs), list(be)))
    ce, pf_e, pg_e = gene_feature_counts(F, ref, feats)
    cb, pf_b, pg_b = gene_feature_counts(F, ref, bgs)
    # background fragments that also touch the exons are exon fragments
    kE = set(zip(pf_e.tolist(), pg_e.tolist()))
    keep = np.array([(a, b) not in kE for a, b in zip(pf_b.tolist(), pg_b.tolist())], bool) if len(pf_b) else np.zeros(0, bool)
    bg_u = np.bincount(pf_b[keep], weights=F["f_unique"][pg_b[keep]], minlength=len(feats)).astype(int)
    # spliced fragments on the model's introns
    Jk = J.groupby(["contig", "intron_start", "intron_end"])
    jall = Jk.frag.nunique().to_dict(); juni = J[J.unique == 1].groupby(["contig", "intron_start", "intron_end"]).frag.nunique().to_dict()
    jfr = J.groupby(["contig", "intron_start", "intron_end"]).frag.apply(set).to_dict()
    jfru = J[J.unique == 1].groupby(["contig", "intron_start", "intron_end"]).frag.apply(set).to_dict()
    rows = []
    for i, r in enumerate(models.itertuples()):
        es, ee = feats[i]; L = int(sum(b - a for a, b in zip(es, ee)))
        lc = E.length_class([L])[0]
        nu = int(ce["unique"][i]); q99 = nullq[(lab, lc)][Q_PRIMARY]; q999 = nullq[(lab, lc)][Q_STRICT]
        nl = nullcounts[(lab, lc)]
        p_emp = (1 + int(np.sum(nl >= nu))) / (1 + len(nl))
        sall, suni = set(), set()
        per = []
        for k in introns[i]:
            sall |= jfr.get(k, set()); suni |= jfru.get(k, set()); per.append(f"{jall.get(k, 0)}/{juni.get(k, 0)}")
        le = eff_len(es, ee, fl); lb = eff_len(*bgs[i], fl)
        nb = int(bg_u[i])
        if lb < 200:
            pl, ratio, enr = np.nan, np.nan, "not_assessable"
        else:
            p0 = le / (le + lb); n = nu + nb
            pl = float(stats.binom.sf(nu - 1, n, p0)) if n > 0 and nu > 0 else 1.0
            ratio = (nu / le) / (nb / lb) if nb > 0 else (np.inf if nu > 0 else np.nan)
            enr = "yes" if (pl < LOCAL_P and (nu / le) > (nb / lb if lb else 0)) else "no"
        rows.append(dict(model_id=r.model_id, exonic_length=L, length_class=lc, n_exons=len(es),
                         exon_frag_all=int(ce["all"][i]), exon_frag_unique=nu, exon_frag_mapq10=int(ce["mapq10"][i]),
                         introns_total=len(introns[i]), introns_supported_unique=int(sum(1 for k in introns[i] if juni.get(k, 0) > 0)),
                         spliced_frag_all=len(sall), spliced_frag_unique=len(suni), spliced_per_intron_all_unique=";".join(per),
                         null_q99=q99, null_q999=q999, null_emp_p=round(p_emp, 6), above_null_q99=nu > q99, above_null_q999=nu > q999,
                         local_bg_frag_unique=nb, local_bg_eff_len=round(lb), exon_eff_len=round(le),
                         local_density_ratio=(round(ratio, 3) if np.isfinite(ratio) else ratio), local_p=pl, locally_enriched=enr,
                         t_joint=nullq[(lab, lc)]["t_joint"],
                         above_background=(nu >= nullq[(lab, lc)]["t_joint"]) and enr == "yes",
                         coverage_not_local=((nu >= nullq[(lab, lc)]["t_joint"]) or (nu > q99)) and enr != "yes",
                         spliced=len(suni) >= S))
    return pd.DataFrame(rows)


def combine(d, n_exons_col="n_exons", assess_col=None):
    """apply the class rules; d has *_rep1 / *_rep2 columns from evidence_for_models."""
    out = []
    for r in d.itertuples():
        g = r._asdict()
        if assess_col and g[assess_col] != "assessable":
            out.append("f_not_assessable"); continue
        sp = [g["spliced_rep1"], g["spliced_rep2"]]; ab = [g["above_background_rep1"], g["above_background_rep2"]]
        cn = [g["coverage_not_local_rep1"], g["coverage_not_local_rep2"]]
        if all(sp) and all(ab):
            out.append("a_spliced_replicated")
        elif all(sp):
            out.append("b1_spliced_both_exon_not_above_background")
        elif any(sp):
            out.append("b2_spliced_one_library")
        elif all(ab):
            out.append("c2_unspliced_replicated_singleexon" if g[n_exons_col] == 1 else "c1_unspliced_replicated_multiexon")
        elif any(ab):
            out.append("d_unspliced_one_library")
        elif any(cn):
            out.append("e1_coverage_not_above_local_background")
        else:
            out.append("e_not_above_background")
    return out


def library_class(d, s):
    return np.where(d[f"spliced_{s}"], "spliced", np.where(d[f"above_background_{s}"], "above_background_unspliced",
                    np.where(d[f"coverage_not_local_{s}"], "coverage_not_above_local_background", "not_above_background")))


# ==================================================================== fix-back wave 2: spliced-read scale and tables
def family_membership():
    """current (revised 2026-12-12) and pre-revision WBPS family membership (tag tsol_wbps)."""
    A = ROOT / "results/antigen_family"
    u = fmem.load("tsol_wbps")      # frozen membership: every class incl. family_associated_noFnIII (as family_union_genes)
    mo = pd.read_csv(A / "membership_old_vs_new.tsv", sep="\t"); mo = mo[mo.tag == "tsol_wbps"]
    cur_cls = dict(zip(u.gene_id, u.family_class)); old_cls = dict(zip(u.gene_id, u.old_class))
    for r in mo.itertuples():          # genes that left the family keep their new (non-family) class
        cur_cls.setdefault(r.gene_id, r.family_class); old_cls.setdefault(r.gene_id, r.old_class)
    oaf34 = oaf34_prerevision()                       # pre-revision set: frozen round-0 master
    onc_old = {k for k, v in old_cls.items() if v == "oncA_like"}
    _gs = fmem.gene_sets("tsol_wbps")
    oaf42, onc18 = _gs["OAF"], _gs["oncA_like"]     # OAF_only + mixed (42); oncA_like_only + mixed (18)
    return dict(cur_cls=cur_cls, old_cls=old_cls, union_current=set(u.gene_id), union_prerev=oaf34 | onc_old,
                oaf_current=oaf42, onc_current=onc18, oaf_prerev=oaf34, onc_prerev=onc_old,
                union_by_class={c: set(u.gene_id[u.family_class == c]) for c in u.family_class.unique()})


def rna_levels(assessable, multi, mn, mx, S, K):
    assessable, multi = np.asarray(assessable, bool), np.asarray(multi, bool)
    mn, mx = np.asarray(mn), np.asarray(mx)
    return np.select([~assessable, ~multi, mn >= K, mn >= S, mx >= S],
                     ["not_assessable", "not_assessable_single_exon", "spliced_replicated_strong", "spliced_replicated", "spliced_one_library"],
                     "no_spliced_read_multiexon")


def read_K():
    lad = pd.read_csv(RES / "egg_spliced_support_ladder.tsv", sep="\t")
    return int(lad.k[lad.chosen_K.astype(bool)].iloc[0])


def length_rates():
    f = pd.read_csv(RES / "egg_null_fpr.tsv", sep="\t")
    return f[(f.null_variant == "primary_2kb") & (f.length_class != "all")].set_index("length_class")


def observed_vs_null(g):
    """observed number of genes vs number expected under the primary intergenic null (sum over genes of the null
    rate of the gene's exonic-length class, egg_null_fpr.tsv), and the same for the spliced rule."""
    fr = length_rates(); sth = pd.read_csv(RES / "egg_spliced_threshold.tsv", sep="\t").set_index("library")
    ass = (g.assessable == "assessable").values; multi = (g.n_introns_annotated > 0).values
    lc = g.length_class.astype(str)
    sp1, sp2 = g.spliced_rep1.astype(bool).values, g.spliced_rep2.astype(bool).values
    nosp = ass & ~sp1 & ~sp2
    rows = []

    def add(stmt, scale, den_lab, den, obs, rate_col=None, exp=None, src=""):
        if exp is None:
            exp = float(lc[den].map(fr[rate_col]).sum()) if not isinstance(rate_col, tuple) else \
                float((lc[den].map(fr[rate_col[0]]) - lc[den].map(fr[rate_col[1]])).sum())
        n_obs = int(np.sum(obs & den))
        rows.append(dict(statement=stmt, scale=scale, denominator=den_lab, n_denominator=int(den.sum()), observed=n_obs,
                         expected_under_null=float(f"{exp:.4g}"), observed_over_expected=round(n_obs / exp, 2) if exp >= 0.01 else np.nan,
                         excess_over_expected=round(n_obs - exp, 1), null_source=src))
    ab1, ab2 = g.above_background_rep1.astype(bool).values, g.above_background_rep2.astype(bool).values
    src_cov = "egg_null_fpr.tsv (primary_2kb, per exonic-length class): calibrated joint rule, ~1 % per library by construction"
    den = "assessable genes"
    add("exon coverage above background, egg_rep1", "coverage", den, ass, ab1, "joint_rule_rep1", src=src_cov)
    add("exon coverage above background, egg_rep2", "coverage", den, ass, ab2, "joint_rule_rep2", src=src_cov)
    add("exon coverage above background, either library", "coverage", den, ass, ab1 | ab2, "joint_rule_either", src=src_cov)
    add("exon coverage above background, both libraries", "coverage", den, ass, ab1 & ab2, "joint_rule_both", src=src_cov + "; null hotspots are shared between the libraries, so 'both' is far above 1 % x 1 %")
    d2 = "assessable genes without >= S spliced fragments in either library"
    add("class c1 (unspliced coverage above background in both, multi-exon)", "coverage", d2 + ", multi-exon", nosp & multi, ab1 & ab2, "joint_rule_both", src=src_cov)
    add("class c2 (unspliced coverage above background in both, single-exon)", "coverage", d2 + ", single-exon", nosp & ~multi, ab1 & ab2, "joint_rule_both", src=src_cov)
    add("classes c1 + c2", "coverage", d2, nosp, ab1 & ab2, "joint_rule_both", src=src_cov)
    add("class d (unspliced coverage above background in exactly one library)", "coverage", d2, nosp, ab1 ^ ab2, ("joint_rule_either", "joint_rule_both"), src=src_cov + " (either minus both)")
    d3 = "assessable single-exon genes (egg_rna_evidence not_assessable_single_exon)"
    add("single-exon genes, exon coverage above background in >= 1 library", "coverage", d3, ass & ~multi, ab1 | ab2, "joint_rule_either", src=src_cov)
    add("single-exon genes, exon coverage above background in both libraries", "coverage", d3, ass & ~multi, ab1 & ab2, "joint_rule_both", src=src_cov)
    t1, t2 = g.salmon_tpm_rep1.fillna(0).values >= 1, g.salmon_tpm_rep2.fillna(0).values >= 1
    src_old = "egg_null_fpr.tsv (primary_2kb): old flag applied to the null placements"
    add("old flag salmon TPM >= 1, egg_rep1", "old_flag", den, ass, t1, "old_flag_tpm1_rep1", src=src_old)
    add("old flag salmon TPM >= 1, egg_rep2", "old_flag", den, ass, t2, "old_flag_tpm1_rep2", src=src_old)
    add("old flag salmon TPM >= 1, either library", "old_flag", den, ass, t1 | t2, "old_flag_tpm1_either", src=src_old)
    add("old flag salmon TPM >= 1, both libraries", "old_flag", den, ass, t1 & t2, "old_flag_tpm1_both", src=src_old)
    for t in (5, 10, 20):
        u1, u2 = g.exon_frag_unique_rep1.values >= t, g.exon_frag_unique_rep2.values >= t
        s_ = f"egg_null_fpr.tsv (primary_2kb): >= {t} unique exon fragments (R3-17)"
        add(f">= {t} unique exon fragments, either library", "fixed_count", den, ass, u1 | u2, f"ge{t}_either", src=s_)
        add(f">= {t} unique exon fragments, both libraries", "fixed_count", den, ass, u1 & u2, f"ge{t}_both", src=s_)
    # spliced rule: background rate of spliced fragments on random intergenic GT..AG pairs (0 observed; 95 % upper bound)
    nin = g.n_introns_annotated.values
    p = {lab: 1 - (1 - sth.used_rate_ge1[lab]) ** nin for lab in EGG}
    d4 = "assessable multi-exon genes (splicing assessable)"; den4 = ass & multi
    src_sp = "egg_spliced_threshold.tsv: 0 of 199,791 random intergenic GT..AG pairs spliced; per-pair rate = 95 % upper bound 3/n"
    add(">= S unique spliced fragments, egg_rep1", "spliced", d4, den4, sp1, exp=float(p["egg_rep1"][den4].sum()), src=src_sp)
    add(">= S unique spliced fragments, egg_rep2", "spliced", d4, den4, sp2, exp=float(p["egg_rep2"][den4].sum()), src=src_sp)
    add(">= S unique spliced fragments, both libraries", "spliced", d4, den4, sp1 & sp2, exp=float((p["egg_rep1"] * p["egg_rep2"])[den4].sum()), src=src_sp + "; product of the per-library rates")
    ovn = pd.DataFrame(rows)
    ovn.to_csv(RES / "egg_class_observed_vs_null.tsv", sep="\t", index=False)
    return ovn


def rna_scale(g, S, ovn):
    """adds NEW_GENE_COLS to g (in place, appended); writes egg_spliced_support_ladder.tsv and egg_rna_evidence_definitions.tsv."""
    ass = (g.assessable == "assessable").values; multi = (g.n_introns_annotated > 0).values
    s1, s2 = g.spliced_frag_unique_rep1.values.astype(int), g.spliced_frag_unique_rep2.values.astype(int)
    e1, e2 = g.exon_frag_unique_rep1.values.astype(float), g.exon_frag_unique_rep2.values.astype(float)
    sth = pd.read_csv(RES / "egg_spliced_threshold.tsv", sep="\t")
    comp = pd.read_csv(RES / "egg_background_composition.tsv", sep="\t").set_index(["library", "fragment_class"])
    cyst_sf = {c: comp.loc[(c, "CDS_exon")].spliced_fragments / comp.loc[(c, "CDS_exon")].fragments for c in CYST if (c, "CDS_exon") in comp.index}
    den = ass & multi; N = int(den.sum())
    rows = []
    for k in LADDER_K:
        a, b = (s1 >= k) & den, (s2 >= k) & den; both = a & b
        exp = a.sum() * b.sum() / N; nb = int(both.sum())
        gf = (s1 + s2)[both] / np.maximum(e1 + e2, 1)[both]
        rows.append(dict(k=k, denominator="assessable multi-exon genes (splicing assessable)", n_denominator=N,
                         rep1=int(a.sum()), rep2=int(b.sum()), either=int((a | b).sum()), both=nb,
                         expected_both_if_independent=round(exp, 2), observed_over_expected=round(nb / exp, 1) if exp > 0 else np.nan,
                         chance_share_of_both=round(exp / nb, 3) if nb else np.nan, jaccard=round(nb / max(1, (a | b).sum()), 3),
                         frac_rep1_ge_k_with_ge1_in_rep2=round(float(((s2 >= 1) & a).sum() / max(1, a.sum())), 3),
                         frac_rep2_ge_k_with_ge1_in_rep1=round(float(((s1 >= 1) & b).sum() / max(1, b.sum())), 3),
                         pooled_spliced_fraction_of_exon_fragments_both=round(float((s1 + s2)[both].sum() / max(1, (e1 + e2)[both].sum())), 3),
                         median_gene_spliced_fraction_both=round(float(np.median(gf)), 3) if nb else np.nan,
                         null_expected_genes_per_library_upper95=(float(sth.expected_background_genes_S1.max()) if k == 1 else
                                                                   float(sth.expected_background_genes_S2.max()) if k == 2 else np.nan)))
    lad = pd.DataFrame(rows)
    okk = lad[(lad.both > 0) & (lad.observed_over_expected >= K_MIN_ENRICHMENT)]
    K = int(okk.k.min()) if len(okk) else int(max(LADDER_K))
    lad["chosen_K"] = lad.k == K
    lad["note"] = ("expected_both_if_independent = rep1 x rep2 / n_denominator (two unrelated gene lists of the same sizes); "
                   f"K = smallest k with observed_over_expected >= {K_MIN_ENRICHMENT:g} (chance coincidences <= 5 % of the overlap); "
                   "spliced fractions: unique spliced / unique exon fragments, descriptive (clean cyst libraries, all CDS-exon fragments: "
                   + ", ".join(f"{c} {v:.3f}" for c, v in cyst_sf.items()) + "); null_expected = background genes per library from random "
                   "intergenic GT..AG pairs (95 % upper bound; k >= 3 is below the k = 2 bound)")
    lad.to_csv(RES / "egg_spliced_support_ladder.tsv", sep="\t", index=False)
    mn, mx = np.minimum(s1, s2), np.maximum(s1, s2)
    g["splicing_assessable"] = multi
    g["egg_spliced_min_unique"] = mn
    g["egg_spliced_max_unique"] = mx
    g["egg_rna_evidence"] = rna_levels(ass, multi, mn, mx, S, K)
    # definitions
    o = ovn.set_index("statement")
    se1 = o.loc["single-exon genes, exon coverage above background in >= 1 library"]; se2 = o.loc["single-exon genes, exon coverage above background in both libraries"]
    kr = lad.set_index("k").loc[K]
    rationale = (f"K = {K}: smallest k of the ladder {', '.join(map(str, LADDER_K))} at which the number of genes with >= k unique spliced fragments in "
                 f"both libraries ({int(kr.both)}) exceeds the number expected for two independent gene lists of the same sizes ({kr.expected_both_if_independent}) by "
                 f">= {K_MIN_ENRICHMENT:g}-fold (observed / expected {kr.observed_over_expected}); egg_spliced_support_ladder.tsv. Chosen after inspecting "
                 "the ladder; the full ladder is reported so that another K can be applied. S = " + str(S) +
                 " (egg_spliced_threshold.tsv: < 1 expected background gene per library). Not covered by the background estimate: "
                 "cross-sample contamination / index hopping between the two egg libraries")
    defs = pd.DataFrame(RNA_DEF, columns=["egg_rna_evidence", "rule", "interpretation", "recommended_use"])
    cnt = pd.Series(g.egg_rna_evidence).value_counts()
    defs["n_genes"] = defs.egg_rna_evidence.map(cnt).fillna(0).astype(int)
    ct = pd.crosstab(g.egg_rna_evidence, g.egg_evidence_class)
    defs["egg_evidence_class_composition"] = ["; ".join(f"{c.split('_')[0]}:{int(ct.loc[l, c])}" for c in EVIDENCE_ORDER if l in ct.index and c in ct.columns and ct.loc[l, c] > 0)
                                              for l in defs.egg_rna_evidence]
    defs["parameters"] = rationale
    defs["note"] = ""
    defs.loc[defs.egg_rna_evidence == "not_assessable_single_exon", "note"] = (
        f"{int(se1.observed)} of {int(se1.n_denominator)} have exon coverage above background in >= 1 library ({int(se2.observed)} in both); the intergenic null "
        f"predicts {se1.expected_under_null:.1f} ({se2.expected_under_null:.1f}) (egg_class_observed_vs_null.tsv): coverage of single-exon genes is not evidence of RNA")
    defs.loc[defs.egg_rna_evidence == "no_spliced_read_multiexon", "note"] = (
        "zero spliced reads is compatible with substantial expression: see egg_detection_power.tsv (>= 1 spliced fragment with 95 % probability needs "
        "tens to > 100 TPM under Poisson and > 1,000 TPM with the observed over-dispersion)")
    defs.to_csv(RES / "egg_rna_evidence_definitions.tsv", sep="\t", index=False)
    print(f"egg_rna_evidence: K = {K}; " + "; ".join(f"{l} {int(cnt.get(l, 0))}" for l in RNA_ORDER))
    return K


def write_class_definitions(g, S, ovn):
    defs = pd.DataFrame(CLASS_DEF, columns=["egg_evidence_class", "label", "rule", "evidence_strength"])
    o = ovn.set_index("statement")
    rowmap = {"c1_unspliced_replicated_multiexon": "class c1 (unspliced coverage above background in both, multi-exon)",
              "c2_unspliced_replicated_singleexon": "class c2 (unspliced coverage above background in both, single-exon)",
              "d_unspliced_one_library": "class d (unspliced coverage above background in exactly one library)"}
    st, ex = [], []
    for c in defs.egg_evidence_class:
        if c in rowmap:
            r = o.loc[rowmap[c]]
            st.append(STRENGTH_R1[c].format(obs=int(r.observed), exp=f"{r.expected_under_null:.1f}", n=int(r.n_denominator))); ex.append(r.expected_under_null)
        else:
            st.append(STRENGTH_R1[c]); ex.append(np.nan)
    defs["evidence_strength"] = st
    defs["parameters"] = (f"S = {S} unique spliced fragment(s) per library (rule: smallest S with < 1 expected background gene; egg_spliced_threshold.tsv); "
                          + ABOVE_BG_RULE + "; t_joint and q99 per library and class in egg_null_thresholds.tsv (null_variant primary_2kb)")
    defs["n_genes"] = defs.egg_evidence_class.map(g.egg_evidence_class.value_counts()).fillna(0).astype(int)
    defs["recommended_use"] = defs.egg_evidence_class.map(RECOMMENDED_USE)
    defs["n_genes_expected_under_null"] = ex
    defs.to_csv(RES / "egg_evidence_class_definitions.tsv", sep="\t", index=False)


def gff_descriptions():
    import urllib.parse
    d = {}
    with gzip.open(E.GFF, "rt") as fh:
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("mRNA", "transcript"):
                continue
            a = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            par = a.get("Parent", "").split(":", 1)[-1]
            info = urllib.parse.unquote(a.get("info", ""))
            ds = re.findall(r"accession:(\S+) description:([^\n]+)", info)
            if ds and par not in d:
                d[par] = "; ".join(f"{x} {y.strip()}" for x, y in ds)
    return d


def interpro_pfam():
    f = ROOT / "data/interpro/tsol_wbps.ips.tsv.gz"
    if not f.exists():
        return {}
    ips = pd.read_csv(f, sep="\t", header=None, usecols=[0, 3, 4, 5, 6], names=["prot", "db", "acc", "desc", "start"], dtype=str)
    ips = ips[ips.db == "Pfam"].copy()
    ips["gene_id"] = ips.prot.str.split("|").str[1]; ips["start"] = ips.start.astype(int)
    ips = ips.sort_values(["gene_id", "start"], kind="stable")
    ips["x"] = ips.acc + " " + ips.desc
    return ips.groupby("gene_id").x.agg(lambda v: "; ".join(dict.fromkeys(v))).to_dict()


def wave2_tables(g, loci):
    FM = family_membership(); K = read_K()
    man = pd.read_csv(ROOT / "manifests/rnaseq_samples.tsv", sep="\t", dtype=str)
    man = man[(man.included == "yes") & (man.stage_group != "egg")]
    tpm = pd.read_csv(RES / "salmon_gene_tpm.tsv", sep="\t").set_index("gene_id")[man.run.tolist()]
    master = pd.read_csv(MASTER_CURRENT, sep="\t", dtype=str)      # current sets (round-1 master)
    ad = master[master.row_type == "adhesome_gene"].drop_duplicates("gene_id").set_index("gene_id")
    tiers = pd.read_csv(ROOT / "results/integrated/superseded_round0/candidate_tiers.tsv", sep="\t", dtype=str).drop_duplicates("gene_id").set_index("gene_id").tier
    # ---------------------------------------------------------------- egg_replicated_spliced_genes.tsv
    r = g[g.egg_spliced_min_unique >= 1].copy()
    cols = ["gene_id", "contig", "start", "end", "strand", "n_exons", "exonic_length", "n_introns_annotated", "assessable", "egg_rna_evidence",
            "egg_evidence_class", "egg_spliced_min_unique", "egg_spliced_max_unique", "spliced_frag_unique_rep1", "spliced_frag_unique_rep2",
            "spliced_frag_all_rep1", "spliced_frag_all_rep2", "introns_supported_unique_rep1", "introns_supported_unique_rep2",
            "exon_frag_unique_rep1", "exon_frag_unique_rep2", "spliced_fraction_of_exon_fragments_rep1", "spliced_fraction_of_exon_fragments_rep2",
            "salmon_tpm_rep1", "salmon_tpm_rep2", "contamination_flag", "host_similarity_class"]
    r = r[cols]
    t = tpm.reindex(r.gene_id)
    r["cyst_max_tpm_31_libraries"] = t.max(axis=1).round(2).values
    lab = [f"{s}:{x}" for s, x in zip(man.stage_group, man.run)]
    tv = t.fillna(-1).values; im = tv.argmax(axis=1)
    r["cyst_max_tpm_library"] = [lab[i] if tv[j, i] >= 0 else "" for j, i in enumerate(im)]
    r["cyst_n_libraries_tpm_ge1"] = (t >= 1).sum(axis=1).values
    gid = r.gene_id
    r["oaf_current_42"] = gid.isin(FM["oaf_current"]).values; r["oaf_prerevision_34"] = gid.isin(FM["oaf_prerev"]).values
    r["oncA_like_current_18"] = gid.isin(FM["onc_current"]).values; r["oncA_like_prerevision_18"] = gid.isin(FM["onc_prerev"]).values
    r["family_class_current"] = gid.map(FM["cur_cls"]).fillna("").values; r["family_class_prerevision"] = gid.map(FM["old_cls"]).fillna("").values
    r["adhesome_356"] = gid.isin(set(ad.index)).values
    r["surface_candidate_217"] = gid.map(ad.surface_candidate).eq("yes").values
    r["candidate_tier"] = gid.map(tiers).fillna("").values
    r["named_antigen"] = gid.map(ad.named_antigen).fillna("").values
    r["adhesome_primary_family"] = gid.map(ad.primary_family).fillna("").values
    r["adhesome_architecture"] = gid.map(ad.architecture).fillna("").values
    r["host_best_hit_symbol"] = gid.map(ad.host_best_symbol).fillna("").values
    r["wbps_gff_interpro_description"] = gid.map(gff_descriptions()).fillna("").values
    r["interproscan_pfam"] = gid.map(interpro_pfam()).fillna("").values
    r = r.sort_values(["egg_spliced_min_unique", "egg_spliced_max_unique", "gene_id"], ascending=[False, False, True])
    r.to_csv(RES / "egg_replicated_spliced_genes.tsv", sep="\t", index=False)
    # ---------------------------------------------------------------- egg_contamination_summary.tsv
    fl = g.contamination_flag.fillna("not_screened")
    scr = g.egg_evidence_class.isin(EVIDENCE_ORDER[1:7])
    flagged = ~fl.isin(["none", "not_screened"])
    rows = []
    for scope, m in (("all WBPS19 genes", np.ones(len(g), bool)), ("screened: classes a-d (re-mapped against the screen index)", scr.values),
                     ("not screened: classes e1, e, f", ~scr.values), ("egg_rna_evidence spliced (strong, replicated, one library)", g.egg_rna_evidence.isin(RNA_ORDER[:3]).values)):
        m = np.asarray(m, bool)
        rows.append(dict(gene_scope=scope, n_genes=int(m.sum()), criterion="any flag", n_flagged=int((flagged.values & m).sum())))
        for crit in ("host_compatible_reads>=20%", "host_better_reads>=50%", "egg_mismatch_rate_>=2_per_100nt_above_cyst", "high_identity_host_homologue"):
            rows.append(dict(gene_scope=scope, n_genes=int(m.sum()), criterion=crit, n_flagged=int((fl.str.contains(crit, regex=False).values & m).sum())))
    tot = g[scr]
    rows.append(dict(gene_scope="screened: classes a-d", n_genes=int(scr.sum()), criterion="unique exon read pairs re-mapped (sum)", n_flagged=int(tot.screen_screened_pairs.fillna(0).sum())))
    rows.append(dict(gene_scope="screened: classes a-d", n_genes=int(scr.sum()), criterion="re-mapped pairs with a pig/human target scoring >= the best parasite target (host_tied + host_better)",
                     n_flagged=int((tot.screen_host_tied.fillna(0) + tot.screen_host_better.fillna(0)).sum())))
    pd.DataFrame(rows).to_csv(RES / "egg_contamination_summary.tsv", sep="\t", index=False)
    # ---------------------------------------------------------------- egg_family_evidence_by_class.tsv
    rows = []

    def tally(unit, membership, gset, ids, cls_e, cls_r):
        for scale, cl, order in (("egg_evidence_class", cls_e, EVIDENCE_ORDER), ("egg_rna_evidence", cls_r, RNA_ORDER)):
            for lev in order:
                m = [i for i, c in zip(ids, cl) if c == lev]
                rows.append(dict(unit=unit, membership=membership, gene_set=gset, n_in_set=len(ids), scale=scale, level=lev, n=len(m), ids=",".join(m)))
    gi = g.set_index("gene_id")
    gsets = [("current", "family_union_genes_all_classes", FM["union_current"])]
    gsets += [("current", f"family_union_genes_{c}", s) for c, s in sorted(FM["union_by_class"].items())]
    gsets += [("current", "OAF_list_current_proteome_family_members", FM["oaf_current"]), ("current", "oncA_like_list_current_proteome_oncA_like", FM["onc_current"]),
              ("prerevision", "family_genes_prerevision_OAF_plus_oncA_like", FM["union_prerev"]), ("prerevision", "OAF_prerevision_34", FM["oaf_prerev"]),
              ("prerevision", "oncA_like_prerevision_18", FM["onc_prerev"])]
    for mem, nm, s in gsets:
        ids = sorted(x for x in s if x in gi.index)
        tally("WBPS_gene", mem, nm, ids, gi.egg_evidence_class.reindex(ids).tolist(), gi.egg_rna_evidence.reindex(ids).tolist())
    lm = loci[loci.model_type != "wbps"]          # locus models: curated (tsol_curated.gff3) or the locus model
    for mem, nm, m in (("prerevision", "OAF_loci_71_prerevision", lm.locus_set == "OAF_locus"),
                       ("current", "OAF_loci_current_71_plus_22_additions", lm.in_current_family_membership.astype(bool)),
                       ("current", "OAF_loci_current_family_class_OAF_member", lm.in_current_family_membership.astype(bool) & (lm.family_class_current == "OAF_member")),
                       ("current", "OAF_loci_r1_additions_22", lm.locus_set == "OAF_locus_r1_addition")):
        d = lm[m.values]
        tally("locus_model", mem, nm, d.locus.tolist(), d.egg_evidence_class.tolist(), d.egg_rna_evidence.tolist())
    # coordinate clusters (all rows overlapping on the same contig): best evidence over the models of the cluster
    re_ = {c: i for i, c in enumerate(EVIDENCE_ORDER[1:] + ["f_not_assessable"])}; rr = {c: i for i, c in enumerate(RNA_ORDER)}
    for mem, col in (("current", "in_current_family_membership"), ("prerevision", "in_prerevision_family_membership")):
        cl = loci.groupby("locus_union_id").filter(lambda d: d[col].astype(bool).any())
        b = cl.groupby("locus_union_id").agg(e=("egg_evidence_class", lambda v: min(v, key=re_.get)), r=("egg_rna_evidence", lambda v: min(v, key=rr.get)))
        tally("coordinate_cluster_best_model", mem, f"family_coordinate_clusters_{mem}", b.index.tolist(), b.e.tolist(), b.r.tolist())
    pd.DataFrame(rows).to_csv(RES / "egg_family_evidence_by_class.tsv", sep="\t", index=False)
    # ---------------------------------------------------------------- comparison with agent B's union locus list
    se = RES / "splice_evidence/loci.tsv"
    if se.exists():
        b = pd.read_csv(se, sep="\t", dtype=str)
        import hashlib   # content id instead of the file time: a re-run with identical inputs gives identical outputs
        mt = "sha256:" + hashlib.sha256(se.read_bytes()).hexdigest()[:12]
        rows = []
        for x in b.itertuples():
            s_, e_ = int(x.start), int(x.end)
            o = loci[(loci.contig == x.contig) & (loci.model_start <= e_) & (loci.model_end >= s_)]
            rows.append(dict(direction="splice_evidence_locus_vs_this_table", splice_evidence_loci_mtime=mt, id=x.locus_id, key=x.locus_key, sources=x.sources,
                             overlaps=len(o) > 0, overlapping_ids=",".join(sorted(set(o.locus_union_id)))))
        bc = b.assign(s=b.start.astype(int), e=b.end.astype(int))
        for cid, d in loci.groupby("locus_union_id"):
            c, s_, e_ = d.contig.iloc[0], d.model_start.min(), d.model_end.max()
            o = bc[(bc.contig == c) & (bc.s <= e_) & (bc.e >= s_)]
            rows.append(dict(direction="this_table_cluster_vs_splice_evidence_loci", splice_evidence_loci_mtime=mt, id=cid, key=d.locus_union_key.iloc[0],
                             sources=";".join(sorted(set(d.locus_set))), overlaps=len(o) > 0, overlapping_ids=",".join(sorted(o.locus_id))))
        pd.DataFrame(rows).to_csv(RES / "egg_family_loci_vs_splice_evidence.tsv", sep="\t", index=False)


def main():
    import sys
    ref = E.load_reference(); g = ref["genes"].copy(); m = ref["masks"]
    if "--loci-only" in sys.argv:   # re-run only item 6 + summaries from an existing egg_evidence_genes.tsv
        thr = pd.read_csv(RES / "egg_null_thresholds.tsv", sep="\t"); thr = thr[thr.null_variant == "primary_2kb"]
        nullq = {(r.library, r.length_class): {"q99": r.q99, "q99.9": r["q99.9"], "t_joint": int(r.t_joint_fpr01)} for _, r in thr[thr.library.isin(list(EGG))].iterrows()}
        nc = pd.read_csv(CAL / "null_counts_primary_2kb.tsv.gz", sep="\t")
        nullcounts = {(lab, lc): d.unique.values for (lab, lc), d in nc.groupby(["library", "length_class"])}
        S = int(pd.read_csv(RES / "egg_spliced_threshold.tsv", sep="\t").S_chosen.max())
        fl = {lab: float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"]) for lab, run in EGG.items()}
        g = pd.read_csv(RES / "egg_evidence_genes.tsv", sep="\t")
        g = g.drop(columns=[c for c in NEW_GENE_COLS if c in g.columns])
        ovn = observed_vs_null(g)
        rna_scale(g, S, ovn)
        # rewrite the gene table: pre-existing columns byte-for-byte (read as text), new columns appended
        raw = pd.read_csv(RES / "egg_evidence_genes.tsv", sep="\t", dtype=str, keep_default_na=False)
        raw = raw.drop(columns=[c for c in NEW_GENE_COLS if c in raw.columns])
        for c in NEW_GENE_COLS:
            raw[c] = g[c].values
        raw.to_csv(RES / "egg_evidence_genes.tsv", sep="\t", index=False)
        write_class_definitions(g, S, ovn)
        loci = loci_table(ref, g, None, nullq, nullcounts, S, fl); summary_counts(g); update_stage_summary(g)
        wave2_tables(g, loci)
        return
    thr = pd.read_csv(RES / "egg_null_thresholds.tsv", sep="\t")
    thr = thr[thr.null_variant == "primary_2kb"]
    nullq = {(r.library, r.length_class): {"q99": r.q99, "q99.9": r["q99.9"], "t_joint": int(r.t_joint_fpr01)} for _, r in thr[thr.library.isin(list(EGG))].iterrows()}
    nc = pd.read_csv(CAL / "null_counts_primary_2kb.tsv.gz", sep="\t")
    nullcounts = {(lab, lc): d.unique.values for (lab, lc), d in nc.groupby(["library", "length_class"])}
    sbg = pd.read_csv(RES / "egg_spliced_background.tsv", sep="\t")
    S, srows = spliced_threshold(sbg, g.n_introns_annotated.values)
    print("spliced-fragment threshold S =", S)
    g["model_id"] = g.gene_id
    # mappability (gDNA control + cysts)
    pooled_all = np.zeros(len(g)); pooled_u = np.zeros(len(g))
    feats = [parse_exons(r.exons, ref["offset"][r.contig]) for r in g.itertuples()]
    mm_cyst_nm = np.zeros(len(g)); mm_cyst_al = np.zeros(len(g))
    for lab in ["gdna_control"] + CYST:
        if not (CAL / f"{lab}.fragments.npz").exists():
            continue
        F = E.load_fragments(lab, ref)
        c, pf, pg = gene_feature_counts(F, ref, feats)
        pooled_all += c["all"]; pooled_u += c["unique"]
        if lab in CYST:
            u = F["f_unique"][pg]
            mm_cyst_nm += np.bincount(pf[u], weights=F["f_nm"][pg[u]], minlength=len(g))
            mm_cyst_al += np.bincount(pf[u], weights=F["f_alen"][pg[u]], minlength=len(g))
        del F
    g["mappability_fragments_gdna_cyst"] = pooled_all.astype(int)
    g["mappability_unique_frac"] = np.round(np.where(pooled_all > 0, pooled_u / np.maximum(pooled_all, 1), np.nan), 3)
    g["cyst_mismatch_per_100nt"] = np.round(np.where(mm_cyst_al > 0, 100 * mm_cyst_nm / np.maximum(mm_cyst_al, 1), np.nan), 3)
    g["assessable"] = np.where(g.salmon_collapsed, "no_salmon_collapsed_identical",
                       np.where((g.contig_class != "nuclear") | g.overlaps_rDNA_or_mt_region, "no_rDNA_or_mt_region",
                       np.where((pooled_all >= 5) & (pooled_u < 0.5 * pooled_all), "no_not_uniquely_mappable", "assessable")))
    # per egg library evidence
    per = {}
    fl = {}
    for lab, run in EGG.items():
        F = E.load_fragments(lab, ref); J = load_junctions(lab)
        fl[lab] = float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"])
        ev = evidence_for_models(g[["model_id", "contig", "strand", "exons"]], ref, F, J, nullq, nullcounts, S, fl[lab], lab)
        c, pf, pg = gene_feature_counts(F, ref, feats)
        u = F["f_unique"][pg]
        nm = np.bincount(pf[u], weights=F["f_nm"][pg[u]], minlength=len(g)); al = np.bincount(pf[u], weights=F["f_alen"][pg[u]], minlength=len(g))
        ev["mismatch_per_100nt"] = np.round(np.where(al > 0, 100 * nm / np.maximum(al, 1), np.nan), 3)
        per[lab] = ev
        s = SUF[lab]
        for col in ev.columns:
            if col in ("model_id", "exonic_length", "length_class", "n_exons", "introns_total"):
                continue
            g[f"{col}_{s}"] = ev[col].values
        del F, J
    g["length_class"] = E.length_class(g.exonic_length.values)
    # salmon
    tpm = pd.read_csv(RES / "salmon_gene_tpm.tsv", sep="\t").set_index("gene_id")
    cnt = pd.read_csv(RES / "salmon_gene_counts.tsv", sep="\t").set_index("gene_id")
    for lab, run in EGG.items():
        s = SUF[lab]
        g[f"salmon_numreads_{s}"] = g.gene_id.map(salmon_gene(run)).round(2)
        g[f"salmon_count_lengthscaled_{s}"] = g.gene_id.map(cnt[run])
        g[f"salmon_tpm_{s}"] = g.gene_id.map(tpm[run])
    g["egg_detected_old_tpm1_any"] = np.where(g.salmon_tpm_rep1.isna(), "not_quantified_collapsed",
                                    np.where((g.salmon_tpm_rep1 >= 1) | (g.salmon_tpm_rep2 >= 1), "yes", "no"))
    g["egg_class_rep1"] = library_class(g, "rep1"); g["egg_class_rep2"] = library_class(g, "rep2")
    g["egg_evidence_class"] = combine(g, assess_col="assessable")
    # contamination
    sel = g.gene_id[g.egg_evidence_class.isin(EVIDENCE_ORDER[1:7])].tolist()
    scr = contamination_screen(sel, ref, None, CAL / "contamination_screen")
    g = g.merge(scr.rename(columns={c: f"screen_{c}" for c in scr.columns if c != "gene_id"}), on="gene_id", how="left")
    hs = pd.read_csv(ROOT / "results/orthology/tsol_host_similarity.tsv", sep="\t", usecols=["gene_id", "host_similarity_class", "hsap_pident", "sscr_pident"])
    g = g.merge(hs, on="gene_id", how="left")
    hostfrac = (g.screen_host_tied.fillna(0) + g.screen_host_better.fillna(0)) / g.screen_screened_pairs.where(g.screen_screened_pairs > 0)
    g["screen_host_compatible_frac"] = hostfrac.round(3)
    egg_mm = np.nanmean(np.vstack([g.mismatch_per_100nt_rep1, g.mismatch_per_100nt_rep2]), axis=0)
    flags = []
    for i, r in g.iterrows():
        f = []
        if r.screen_screened_pairs > 0 and hostfrac[i] >= 0.2:
            f.append("host_compatible_reads>=20%")
        if r.screen_screened_pairs > 0 and r.screen_host_better / r.screen_screened_pairs >= 0.5:
            f.append("host_better_reads>=50%")
        if np.isfinite(egg_mm[i]) and np.isfinite(r.cyst_mismatch_per_100nt) and egg_mm[i] - r.cyst_mismatch_per_100nt >= 2:
            f.append("egg_mismatch_rate_>=2_per_100nt_above_cyst")
        if r.host_similarity_class == "high_identity_full_length":
            f.append("high_identity_host_homologue")
        flags.append(";".join(f) if f else ("none" if r.screen_screened_pairs > 0 else "not_screened"))
    g["contamination_flag"] = flags
    g["egg_evidence_solid"] = g.egg_evidence_class == "a_spliced_replicated"
    for s_ in ("rep1", "rep2"):   # descriptive: mRNA-like genes in clean cyst libraries have 0.33-0.51 (step 13)
        g[f"spliced_fraction_of_exon_fragments_{s_}"] = (g[f"spliced_frag_unique_{s_}"] / g[f"exon_frag_unique_{s_}"].where(g[f"exon_frag_unique_{s_}"] > 0)).round(4)
    # order / write
    first = ["gene_id", "contig", "start", "end", "strand", "n_exons", "exonic_length", "length_class", "n_introns_annotated",
             "gc_exonic", "repeat_frac_exonic", "salmon_collapsed", "contig_class", "assessable", "mappability_fragments_gdna_cyst",
             "mappability_unique_frac"]
    tail = ["cyst_mismatch_per_100nt", "host_similarity_class", "hsap_pident", "sscr_pident", "screen_screened_pairs",
            "screen_parasite", "screen_parasite_rRNA_mt", "screen_host_tied", "screen_host_better", "screen_unmapped_in_screen",
            "screen_host_compatible_frac", "contamination_flag", "egg_class_rep1", "egg_class_rep2", "egg_evidence_class",
            "egg_evidence_solid", "egg_detected_old_tpm1_any"]
    mid = [c for c in g.columns if c not in first + tail + ["model_id", "exons"]]
    g = g[first + mid + tail + ["exons"]]
    pd.DataFrame(srows).to_csv(RES / "egg_spliced_threshold.tsv", sep="\t", index=False)
    ovn = observed_vs_null(g)
    rna_scale(g, S, ovn)            # appends NEW_GENE_COLS after `exons`
    g.to_csv(RES / "egg_evidence_genes.tsv", sep="\t", index=False)
    write_class_definitions(g, S, ovn)
    # ---------------------------------------------------------------- concordance
    conc = []
    a, b = g.above_null_q99_rep1.astype(bool), g.above_null_q99_rep2.astype(bool)
    oa, ob = g.salmon_tpm_rep1 >= 1, g.salmon_tpm_rep2 >= 1
    for nm_, x, y in (("old_flag_tpm1", oa, ob), ("above_null_q99", a, b),
                      ("above_background_joint_rule", g.above_background_rep1.astype(bool), g.above_background_rep2.astype(bool)),
                      ("spliced_S", g.spliced_rep1.astype(bool), g.spliced_rep2.astype(bool))):
        conc.append(dict(metric="set_overlap", definition=nm_, rep1=int(x.sum()), rep2=int(y.sum()), either=int((x | y).sum()),
                         both=int((x & y).sum()), jaccard=round((x & y).sum() / max(1, (x | y).sum()), 3),
                         expected_both_if_independent=round(x.sum() * y.sum() / len(g), 1)))
    u1, u2 = g.exon_frag_unique_rep1, g.exon_frag_unique_rep2
    rho_all = stats.spearmanr(u1, u2).statistic; k = (u1 + u2) > 0; rho_pos = stats.spearmanr(u1[k], u2[k]).statistic
    rho_tpm = stats.spearmanr(g.salmon_tpm_rep1.fillna(0), g.salmon_tpm_rep2.fillna(0)).statistic
    conc.append(dict(metric="spearman_rho", definition="exon_frag_unique, all genes", value=round(rho_all, 3)))
    conc.append(dict(metric="spearman_rho", definition="exon_frag_unique, genes with >= 1 fragment in either", value=round(rho_pos, 3), n=int(k.sum())))
    conc.append(dict(metric="spearman_rho", definition="salmon TPM, all genes", value=round(rho_tpm, 3)))
    bins = [0, 1, 2, 5, 10, 20, 50, 100, 1000, 10 ** 9]
    for src, dst in (("rep1", "rep2"), ("rep2", "rep1")):
        x = g[f"exon_frag_unique_{src}"]; y = g[f"exon_frag_unique_{dst}"]
        cb = pd.cut(x, bins, right=False)
        for iv, d in g.groupby(cb, observed=True):
            yy = y[d.index]; an = g.loc[d.index, f"above_background_{dst}"].astype(bool)
            conc.append(dict(metric="concordance_by_count", definition=f"genes with {iv} unique exon fragments in {src}: fraction with >= 1 fragment / above background in {dst}",
                             n=len(d), frac_ge1_other=round(float((yy >= 1).mean()), 3), frac_above_background_other=round(float(an.mean()), 3),
                             median_other=float(yy.median())))
    pd.DataFrame(conc).to_csv(RES / "egg_replicate_concordance.tsv", sep="\t", index=False)
    # ---------------------------------------------------------------- validation of the local test on real genes:
    # clean cyst libraries (expressed genes should pass) and the genomic-DNA control (genes should not pass)
    val = []
    tpm_all = pd.read_csv(RES / "salmon_gene_tpm.tsv", sep="\t").set_index("gene_id")
    runs = {"cyst_noncultured_rep1": "SRR32203151", "scolex_rep3": "SRR28956998", "vesicular_bladderwall_rep1": "SRR28957002", "gdna_control": None}
    for lab, run in runs.items():
        if not (CAL / f"{lab}.fragments.npz").exists():
            continue
        F = E.load_fragments(lab, ref); J = load_junctions(lab)
        nq = {(lab, k[1]): v for k, v in nullq.items() if k[0] == "egg_rep1"}
        nc_ = {(lab, k[1]): v for k, v in nullcounts.items() if k[0] == "egg_rep1"}
        flv = float(json.load(open(ROOT / f"data/rnaseq/salmon/{run}/aux_info/meta_info.json"))["frag_length_mean"]) if run else fl["egg_rep1"]
        ev = evidence_for_models(g.assign(model_id=g.gene_id)[["model_id", "contig", "strand", "exons"]], ref, F, J, nq, nc_, S, flv, lab)
        ev["assessable"] = g.assessable.values
        ev = ev[ev.assessable == "assessable"]
        t = g.set_index("gene_id").loc[ev.model_id]
        tp = tpm_all[run].reindex(ev.model_id).values if run else np.full(len(ev), np.nan)
        bins = pd.cut(tp, [0, 1, 10, 100, 1e9], right=False) if run else pd.Series(["all genes"] * len(ev))
        for bn, d in ev.groupby(np.asarray(bins.astype(str))):
            val.append(dict(library=lab, salmon_tpm_bin=bn, n_genes=len(d), frac_locally_enriched=round(float((d.locally_enriched == "yes").mean()), 4),
                            frac_spliced_S=round(float(d.spliced.mean()), 4), frac_ge1_unique_fragment=round(float((d.exon_frag_unique >= 1).mean()), 4),
                            median_exon_frag_unique=float(d.exon_frag_unique.median())))
        del F, J
    pd.DataFrame(val).to_csv(RES / "egg_local_test_validation.tsv", sep="\t", index=False)
    # ---------------------------------------------------------------- family loci (item 6)
    loci = loci_table(ref, g, per, nullq, nullcounts, S, fl)
    summary_counts(g)
    update_stage_summary(g)
    wave2_tables(g, loci)
    print(g.egg_evidence_class.value_counts().to_string())


def update_stage_summary(g):
    # gene_stage_summary: NEW columns only
    gs = pd.read_csv(RES / "gene_stage_summary.tsv", sep="\t")
    new = {"egg_evidence_class": "egg_evidence_class", "egg_exon_fragments_unique_rep1": "exon_frag_unique_rep1",
           "egg_exon_fragments_unique_rep2": "exon_frag_unique_rep2", "egg_spliced_unique_rep1": "spliced_frag_unique_rep1",
           "egg_spliced_unique_rep2": "spliced_frag_unique_rep2", "egg_contamination_flag": "contamination_flag",
           "egg_rna_evidence": "egg_rna_evidence"}   # fix-back wave 2: appended last
    gs = gs[[c for c in gs.columns if c not in new]]
    gm = g.set_index("gene_id")
    for k_, v in new.items():
        gs[k_] = gs.gene_id.map(gm[v])
    gs.to_csv(RES / "gene_stage_summary.tsv", sep="\t", index=False)


def curated_models():
    rows = {}
    for l in open(ROOT / "results/antigen_family/tsol_curated.gff3"):
        if l.startswith("#"):
            continue
        p = l.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "CDS":
            continue
        par = re.search(r"Parent=([^;]+)", p[8]).group(1)
        if not par.startswith("tsol_wbps_"):
            continue
        loc = "tsol_wbps:" + par.split(".")[0].replace("tsol_wbps_", "")
        rows.setdefault(loc, [p[0], p[6], []])[2].append((int(p[3]), int(p[4])))
    return {k: (c, s, ",".join(f"{a}-{b}" for a, b in sorted(x))) for k, (c, s, x) in rows.items()}


def loci_table(ref, g, per, nullq, nullcounts, S, fl):
    fl_ = pd.read_csv(ROOT / "results/antigen_family/family_loci.tsv", sep="\t")
    fl_ = fl_[fl_.assembly_tag == "tsol_wbps"]
    cur = curated_models()
    gi = g.set_index("gene_id")
    onca = fmem.onca_like_frame("tsol_wbps").gene_id.tolist()      # legacy row order (sorted by protein)
    oafg = fmem.oaf_members_frame("tsol_wbps").gene_id.tolist()
    named = {}
    mt = pd.read_csv(MASTER_CURRENT, sep="\t", usecols=["gene_id", "locus_id_module10", "named_antigen"], dtype=str)
    for r in mt.itertuples():
        if isinstance(r.named_antigen, str):
            if isinstance(r.locus_id_module10, str):
                for x in r.locus_id_module10.split(";"):
                    x = x.strip(); named[x if x.startswith("tsol_wbps:") else "tsol_wbps:" + x] = r.named_antigen
            if isinstance(r.gene_id, str):
                named[r.gene_id] = r.named_antigen
    models = []
    for r in fl_.itertuples():
        key = f"{r.contig}:{r.start}-{r.end}"
        wb = [x for x in str(r.existing_model).split(",") if x.startswith("TsM_")] if isinstance(r.existing_model, str) else []
        for w in wb:
            if w in gi.index:
                x = gi.loc[w]; models.append(dict(locus=r.locus, locus_key=key, locus_set="OAF_locus", model_type="wbps", model=w, model_id=f"{r.locus}|wbps|{w}",
                                                  contig=x.contig, strand=x.strand, exons=x.exons, locus_strand=r.strand))
        if r.locus in cur:
            c, s, ex = cur[r.locus]; mtype, mname = "curated", "tsol_curated.gff3"
        else:
            c, s, ex = r.contig, r.strand, r.exons; mtype, mname = "locus_model", "family_loci.tsv exons (no curated model; overlapping HSP intervals merged)"
            iv = sorted(tuple(map(int, y.split("-"))) for y in ex.split(","))
            mg = [list(iv[0])]
            for x0, x1 in iv[1:]:
                if x0 <= mg[-1][1] + 1:
                    mg[-1][1] = max(mg[-1][1], x1)
                else:
                    mg.append([x0, x1])
            ex = ",".join(f"{x0}-{x1}" for x0, x1 in mg)
        models.append(dict(locus=r.locus, locus_key=key, locus_set="OAF_locus", model_type=mtype, model=mname, model_id=f"{r.locus}|{mtype}",
                           contig=c, strand=s, exons=ex, locus_strand=r.strand))
    for gid in onca:
        x = gi.loc[gid]
        models.append(dict(locus=gid, locus_key=f"{x.contig}:{x.start}-{x.end}", locus_set="oncA_like_gene", model_type="wbps", model=gid,
                           model_id=f"{gid}|wbps", contig=x.contig, strand=x.strand, exons=x.exons, locus_strand=x.strand))
    # ---- fix-back wave 2: revised family definition (rows APPENDED after the pre-existing rows, which are unchanged)
    n_prev_rows = len(models)
    FM = family_membership()
    add = pd.read_csv(ROOT / "results/antigen_family/family_loci_r1_additions.tsv", sep="\t")
    add = add[add.tag == "tsol_wbps"]
    for r in add.itertuples():       # (ii) the 22 tsol_wbps loci added by the revision; `exons` is the locus model
        key = f"{r.contig}:{r.start}-{r.end}"
        ov = g[(g.contig == r.contig) & (g.start <= r.end) & (g.end >= r.start)].sort_values("start")
        for w in ov.gene_id:         # overlapping WBPS19 models (span overlap, any strand), as existing_model for the 71 loci
            x = gi.loc[w]; models.append(dict(locus=r.locus, locus_key=key, locus_set="OAF_locus_r1_addition", model_type="wbps", model=w,
                                              model_id=f"{r.locus}|wbps|{w}", contig=x.contig, strand=x.strand, exons=x.exons, locus_strand=r.strand))
        if r.locus in cur:
            c, s, ex = cur[r.locus]; mtype, mname = "curated", "tsol_curated.gff3"
        else:
            c, s, ex = r.contig, r.strand, merge_exon_string(r.exons); mtype, mname = "locus_model", "family_loci_r1_additions.tsv exons (no curated model; overlapping intervals merged)"
        models.append(dict(locus=r.locus, locus_key=key, locus_set="OAF_locus_r1_addition", model_type=mtype, model=mname, model_id=f"{r.locus}|{mtype}",
                           contig=c, strand=s, exons=ex, locus_strand=r.strand))
    have = {m["model"] for m in models if m["model_type"] == "wbps"}
    for gid in sorted(FM["union_current"] | FM["union_prerev"]):   # (iii) current and (iv) pre-revision WBPS family genes without a row
        if gid in have or gid not in gi.index:
            continue
        x = gi.loc[gid]
        models.append(dict(locus=gid, locus_key=f"{x.contig}:{x.start}-{x.end}", locus_set="WBPS_family_gene", model_type="wbps", model=gid,
                           model_id=f"{gid}|wbps", contig=x.contig, strand=x.strand, exons=x.exons, locus_strand=x.strand))
    M = pd.DataFrame(models)
    out = M.copy()
    wbps_introns, cur_introns = {}, {}
    for r in M.itertuples():
        ex = [tuple(map(int, y.split("-"))) for y in r.exons.split(",")]
        ints = {(r.contig, ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)}
        (wbps_introns if r.model_type == "wbps" else cur_introns).setdefault(r.locus, set()).update(ints)
    for lab in EGG:
        s = SUF[lab]
        F = E.load_fragments(lab, ref); J = load_junctions(lab)
        ev = evidence_for_models(M[["model_id", "contig", "strand", "exons"]], ref, F, J, nullq, nullcounts, S, fl[lab], lab)
        for col in ev.columns:
            if col == "model_id":
                continue
            if col in ("exonic_length", "length_class", "n_exons", "introns_total"):
                out[col] = ev[col].values
            else:
                out[f"{col}_{s}"] = ev[col].values
        # novel junctions within the locus +- 2 kb (>= 2 unique fragments), intron coverage, 3' flank
        Ju = J[J.unique == 1].groupby(["contig", "intron_start", "intron_end"]).agg(n=("frag", "nunique"),
                                                                                       xs_strand=("xs", lambda v: "+" if (v == "+").sum() > (v == "-").sum() else ("-" if (v == "-").sum() > (v == "+").sum() else ".")))
        Ju = Ju.reset_index()
        off = ref["offset"]
        nov, thr3, cov_int, cov_fl = [], [], [], []
        for r in M.itertuples():
            ex = [tuple(map(int, y.split("-"))) for y in r.exons.split(",")]
            a, b = ex[0][0], ex[-1][1]
            known = wbps_introns.get(r.locus, set()) | cur_introns.get(r.locus, set())
            jj = Ju[(Ju.contig == r.contig) & (Ju.intron_start >= a - 2000) & (Ju.intron_end <= b + 2000) & (Ju["n"] >= 2)]
            jj = jj[np.array([(r.contig, x, y) not in known for x, y in zip(jj.intron_start, jj.intron_end)], dtype=bool)]
            nov.append(";".join(f"{x}-{y}:{n}:{xs}" for x, y, n, xs in zip(jj.intron_start, jj.intron_end, jj["n"], jj.xs_strand)))
            three = jj[(jj.intron_start > b) if r.strand == "+" else (jj.intron_end < a)]
            three = three[three.xs_strand == r.strand]
            thr3.append(";".join(f"{x}-{y}:{n}" for x, y, n in zip(three.intron_start, three.intron_end, three["n"])))
            o = off[r.contig]
            ins_s = [o + ex[i][1] for i in range(len(ex) - 1)]; ins_e = [o + ex[i + 1][0] - 1 for i in range(len(ex) - 1)]
            fl3 = (o + b, o + b + 500) if r.strand == "+" else (o + a - 501, o + a - 1)
            f3s, f3e = iv_subtract([fl3[0]], [fl3[1]], ref["masks"]["exon_s"], ref["masks"]["exon_e"])
            cov_int.append((ins_s, ins_e)); cov_fl.append((f3s, f3e))
        ci = gene_feature_counts(F, ref, cov_int)[0]; cf = gene_feature_counts(F, ref, cov_fl)[0]
        out[f"novel_junctions_ge2_unique_{s}"] = nov
        out[f"three_prime_junctions_gene_strand_{s}"] = thr3
        out[f"intron_frag_unique_{s}"] = ci["unique"]; out[f"three_prime_flank500_frag_unique_{s}"] = cf["unique"]
        del F, J
    out["named_antigen"] = [named.get(r.locus, named.get(r.model, "")) for r in out.itertuples()]
    nm_locus = out[out.named_antigen.fillna("") != ""].groupby("locus").named_antigen.first()
    out["named_antigen"] = out.locus.map(nm_locus).fillna("")
    out["wbps_gene_in_OAF_34_prerevision"] = out.model.isin(oaf34_prerevision())   # frozen round-0 master
    out["wbps_gene_in_OAF_current_proteome_file"] = out.model.isin(set(oafg))
    out["egg_evidence_class"] = combine(out.assign(assessable="assessable"), assess_col=None)
    out["three_prime_anchored_or_novel_junction_on_gene_strand"] = np.where(
        (out.three_prime_junctions_gene_strand_rep1 != "") | (out.three_prime_junctions_gene_strand_rep2 != ""), "yes", "no")
    # WBPS model rows inherit assessability from the gene table
    ga = g.set_index("gene_id").assessable
    m_ = out.model_type == "wbps"
    out.loc[m_ & out.model.map(ga).ne("assessable"), "egg_evidence_class"] = "f_not_assessable"
    out = out.drop(columns=["exons"]).assign(exons=out.exons)
    # ---- fix-back wave 2: new columns (appended after `exons`)
    out["row_added_fixback_wave2"] = np.arange(len(out)) >= n_prev_rows
    fl71 = fl_.set_index("locus").family_class_r1.to_dict(); a22 = add.set_index("locus")
    cc, cp, ic, ip = [], [], [], []
    for r in out.itertuples():
        if r.model_type == "wbps":
            cc.append(FM["cur_cls"].get(r.model, "not_member")); cp.append(FM["old_cls"].get(r.model, "not_member"))
            ic.append(r.model in FM["union_current"]); ip.append(r.model in FM["union_prerev"])
        elif r.locus in fl71:
            cc.append(fl71[r.locus]); cp.append("OAF_locus"); ic.append(fl71[r.locus] in FAMILY_CLASSES_CURRENT); ip.append(True)
        else:
            cc.append(a22.family_class[r.locus]); cp.append(f"not_member ({a22.round0_class[r.locus]})")
            ic.append(a22.family_class[r.locus] in FAMILY_CLASSES_CURRENT); ip.append(False)
    out["family_class_current"] = cc; out["family_class_prerevision"] = cp
    out["in_current_family_membership"] = ic; out["in_prerevision_family_membership"] = ip
    span = [(min(int(y.split("-")[0]) for y in e.split(",")), max(int(y.split("-")[1]) for y in e.split(","))) for e in out.exons]
    out["model_start"] = [a for a, b in span]; out["model_end"] = [b for a, b in span]
    ovl = []
    for r in out.itertuples():
        o = g[(g.contig == r.contig) & (g.start <= r.model_end) & (g.end >= r.model_start)]
        ovl.append(",".join(o.sort_values("start").gene_id))
    out["overlapping_wbps_genes"] = ovl
    # coordinate clusters: rows whose model spans overlap on the same contig share a locus_union_id
    o = out.sort_values(["contig", "model_start", "model_end"], kind="stable")
    cid, cur_c, cur_e, n = {}, None, -1, 0
    for i, r in zip(o.index, o.itertuples()):
        if r.contig != cur_c or r.model_start > cur_e:
            n += 1; cur_c, cur_e = r.contig, r.model_end
        else:
            cur_e = max(cur_e, r.model_end)
        cid[i] = f"FU{n:03d}"
    out["locus_union_id"] = pd.Series(cid)
    ext = out.groupby("locus_union_id").agg(c=("contig", "first"), s=("model_start", "min"), e=("model_end", "max"))
    out["locus_union_key"] = out.locus_union_id.map(ext.c + ":" + ext.s.astype(str) + "-" + ext.e.astype(str))
    mn = np.minimum(out.spliced_frag_unique_rep1, out.spliced_frag_unique_rep2); mx = np.maximum(out.spliced_frag_unique_rep1, out.spliced_frag_unique_rep2)
    out["splicing_assessable"] = out.introns_total > 0
    out["egg_spliced_min_unique"] = mn; out["egg_spliced_max_unique"] = mx
    out["egg_rna_evidence"] = rna_levels(out.egg_evidence_class != "f_not_assessable", out.introns_total > 0, mn, mx, S, read_K())
    out.to_csv(RES / "egg_evidence_family_loci.tsv", sep="\t", index=False)
    return out


def merge_exon_string(ex):
    iv = sorted(tuple(map(int, y.split("-"))) for y in ex.split(","))
    mg = [list(iv[0])]
    for x0, x1 in iv[1:]:
        if x0 <= mg[-1][1] + 1:
            mg[-1][1] = max(mg[-1][1], x1)
        else:
            mg.append([x0, x1])
    return ",".join(f"{x0}-{x1}" for x0, x1 in mg)


def summary_counts(g):
    master = pd.read_csv(MASTER_CURRENT, sep="\t", dtype=str)      # current sets (round-1 master)
    adh = set(master.gene_id[master.row_type == "adhesome_gene"])
    surf = set(master.gene_id[(master.row_type == "adhesome_gene") & (master.surface_candidate == "yes")])
    tiers = pd.read_csv(ROOT / "results/integrated/superseded_round0/candidate_tiers.tsv", sep="\t", dtype=str)   # withdrawn round-0 tiers (frozen)
    # NOTE: results/antigen_family/proteome_*.tsv were rewritten by another work package during this round
    # (2026-12-12 00:26; 42 tsol_wbps OAF members). The pre-revision set of 34 is column oaf_member == 1 of the frozen
    # round-0 master (the round-1 master has no such column).
    oaf34 = oaf34_prerevision()
    _gs = fmem.gene_sets("tsol_wbps")
    oaf, onc = _gs["OAF"], _gs["oncA_like"]
    join = pd.read_csv(ROOT / "data/interpro/adhesome_work/tsol_expression_join.tsv", sep="\t", dtype=str)
    sets = {"all_WBPS19_genes": set(g.gene_id), "OAF_WBPS_genes_34_prerevision_master": oaf34,
            "OAF_WBPS_genes_current_proteome_file": oaf, "oncA_like_WBPS_genes_current_proteome_file": onc,
            "adhesome_genes_356": adh, "surface_candidates_217": surf}
    for t in ("Tier1", "Tier2", "Tier3"):
        sets[f"candidate_tiers_{t}"] = set(tiers.gene_id[tiers.tier == t])
    # fix-back wave 2: revised family definition (rows appended after the pre-existing ones)
    FM = family_membership()
    sets["oncA_like_WBPS_genes_18_prerevision"] = FM["onc_prerev"]
    sets["family_union_WBPS_genes_current"] = FM["union_current"]
    for c, s_ in sorted(FM["union_by_class"].items()):
        sets[f"family_union_WBPS_genes_current_{c}"] = s_
    sets["family_WBPS_genes_prerevision_OAF34_plus_oncA18"] = FM["union_prerev"]
    rows = []
    new_rows = []
    for name, S_ in sets.items():
        d = g[g.gene_id.isin(S_)]
        r = dict(gene_set=name, n_genes=len(S_), n_in_table=len(d))
        r["old_egg_detected_tpm1_rep1"] = int((d.salmon_tpm_rep1 >= 1).sum()); r["old_egg_detected_tpm1_rep2"] = int((d.salmon_tpm_rep2 >= 1).sum())
        r["old_egg_detected_tpm1_either"] = int((d.egg_detected_old_tpm1_any == "yes").sum())
        r["old_egg_detected_tpm1_both"] = int(((d.salmon_tpm_rep1 >= 1) & (d.salmon_tpm_rep2 >= 1)).sum())
        if name == "adhesome_genes_356":
            # module 08 dropped the withdrawn egg_detected column from its expression join (round 1): record "" then
            r["old_egg_detected_module08_join"] = int((join.egg_detected == "yes").sum()) if "egg_detected" in join.columns else ""
        for c in EVIDENCE_ORDER:
            r[f"class_{c}"] = int((d.egg_evidence_class == c).sum())
        r["any_class_above_e"] = int(d.egg_evidence_class.isin(EVIDENCE_ORDER[1:7]).sum())
        r["solid_class_a"] = int((d.egg_evidence_class == "a_spliced_replicated").sum())
        r["spliced_a_or_b"] = int(d.egg_evidence_class.isin(EVIDENCE_ORDER[1:4]).sum())
        r["above_null_q99_rep1"] = int(d.above_null_q99_rep1.sum()); r["above_null_q99_rep2"] = int(d.above_null_q99_rep2.sum())
        r["above_null_q99_both"] = int((d.above_null_q99_rep1 & d.above_null_q99_rep2).sum())
        r["above_background_rep1"] = int(d.above_background_rep1.sum()); r["above_background_rep2"] = int(d.above_background_rep2.sum())
        r["above_background_either"] = int((d.above_background_rep1 | d.above_background_rep2).sum())
        r["above_background_both"] = int((d.above_background_rep1 & d.above_background_rep2).sum())
        r["spliced_rep1"] = int(d.spliced_rep1.sum()); r["spliced_rep2"] = int(d.spliced_rep2.sum())
        r["above_null_q999_both"] = int((d.above_null_q999_rep1 & d.above_null_q999_rep2).sum())
        for t in (5, 10, 20):   # R3-17 sensitivity on salmon length-scaled counts (the referee's statistic) and HISAT2 unique fragments
            a, b = d.salmon_count_lengthscaled_rep1 >= t, d.salmon_count_lengthscaled_rep2 >= t
            r[f"salmon_count_ge{t}_either"] = int((a | b).sum()); r[f"salmon_count_ge{t}_both"] = int((a & b).sum())
            a, b = d.exon_frag_unique_rep1 >= t, d.exon_frag_unique_rep2 >= t
            r[f"hisat2_unique_ge{t}_either"] = int((a | b).sum()); r[f"hisat2_unique_ge{t}_both"] = int((a & b).sum())
        r["contamination_flagged_among_classes_a_to_d"] = int((d.egg_evidence_class.isin(EVIDENCE_ORDER[1:7]) & ~d.contamination_flag.isin(["none", "not_screened"])).sum())
        listed = name.startswith("candidate_tiers") or name.startswith("OAF") or name.startswith("oncA") or name.startswith("adhesome") or name.startswith("family_")
        if listed:
            r["genes_by_class"] = "; ".join(f"{x}:{c}" for x, c in zip(d.gene_id, d.egg_evidence_class))
        rows.append(r)
        n_ = {f"rna_{l}": int((d.egg_rna_evidence == l).sum()) for l in RNA_ORDER}
        n_["rna_count_as_egg_RNA_evidence"] = int(d.egg_rna_evidence.isin(RNA_ORDER[:3]).sum())
        n_["genes_by_rna_evidence"] = "; ".join(f"{x}:{c}" for x, c in zip(d.gene_id, d.egg_rna_evidence)) if listed else ""
        new_rows.append(n_)
    old = pd.DataFrame(rows)
    pd.concat([old, pd.DataFrame(new_rows, index=old.index)], axis=1).to_csv(RES / "egg_evidence_summary_counts.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
