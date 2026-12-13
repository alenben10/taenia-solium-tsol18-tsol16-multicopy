#!/usr/bin/env python3
"""Module 13, step 6: locus-level (gene-model-independent) RNA-seq evidence at the comparator OAF loci (tmul, egra,
emul), counted on the GENOME-WIDE HISAT2 BAMs of step 4 (<run>.genome.bam; first 10 M pairs per run).

Loci = union of results/antigen_family/family_loci.tsv (round-0 rows, with the round-1 class columns family_class_r1,
in_final_OAF_set, in_final_oncA_like_set, named_type_call_r1, canonical_small_antigen_r1, nearest_named_type_r1) and
results/antigen_family/family_loci_r1_additions.tsv (final-OAF loci that are not rows of family_loci.tsv; columns
family_class, named_type_call, canonical_small_antigen, nearest_named_type), keyed on coordinates
(locus_key = tag:contig:start-end:strand); both files are command-line arguments. Rows of family_loci.tsv come first,
so the round-0 rows keep their order and values (columns are only ADDED at the end).

Per locus x run:
  exon_fragments        fragments (read pairs, counted once) with >= 1 primary alignment overlapping >= 1 locus
                        exon interval (any MAPQ); exon_fragments_mapq10: same with MAPQ >= 10
  exon_fpm / exon_fpm_mapq10   per million genome-mapped fragments of the run (denominator: primary mapped R1 +
                        primary mapped R2 whose mate is unmapped, first 10 M pairs; module-10 convention)
  per intron (from consecutive, non-overlapping exons; 1-based inclusive first/last intronic base):
  junction_fragments    fragments with a primary, uniquely mapped (NH == 1) alignment whose CIGAR has an N
                        operation spanning exactly the intron, with >= 8 aligned (M/=/X) bases on each side of
                        that N within the same alignment; a pair is counted once per intron
Loci whose 'exons' field holds overlapping alternative ORF intervals (O-loci of the six-frame search) have
no introns; their exon interval is the union.

Genome-wide baseline measured the same way (fix-back C wave 2): featureCounts (subread 2.1.1; -p --countReadPairs -O
-M --primary -s 0 -T 1: every primary alignment counts, multi-mappers included, as in the locus rule) on the same BAMs over the exons of every WBPS19 protein-coding gene (tx2gene of step 1) and, as a
cross-check of the two counting implementations, over the locus exons; gene FPM with the same denominator; the same
DESCRIPTIVE stage rule as for loci.

Usage: python3 -I 06_locus_counts.py <repo_root> [family_loci.tsv] [family_loci_r1_additions.tsv]
Outputs (results/xspecies_expression/): locus_counts.tsv, locus_junctions.tsv, locus_stage_summary.tsv,
  locus_calls_by_revised_class.tsv, genome_genes_hisat2_stage_summary.tsv, locus_featurecounts_crosscheck.tsv
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import csv, gzip, re, subprocess, sys
from pathlib import Path
import pysam

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
loci_f = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "results/antigen_family/family_loci.tsv"
add_f = Path(sys.argv[3]) if len(sys.argv) > 3 else root / "results/antigen_family/family_loci_r1_additions.tsv"
H = root / "data/xspecies_expression/hisat2"
out = root / "results/xspecies_expression"
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = Path(_ap.env_bin("adhesome-quant"))
TAGS = ("tmul", "egra", "emul")
EGG_LIBS = {"tmul": {"adult_gravid_proglottids", "adult_whole"}, "egra": {"adult"}}
GFF = {"tmul": "taenia_multiceps.PRJNA307624", "egra": "echinococcus_granulosus.PRJNA754835",
       "emul": "echinococcus_multilocularis.PRJEB122"}
MIN_ANCHOR = 8
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
NEW_COLS = ["locus_key", "locus_source", "overlapping_loci", "family_class_r1", "in_final_OAF_set", "in_final_oncA_like_set",
            "named_type_call_r1", "canonical_small_antigen_r1", "nearest_named_type_r1", "architecture_r1"]


def parse_exons(s):
    iv = sorted(tuple(map(int, e.split("-"))) for e in s.split(",") if e)
    ordered = all(iv[i][1] + 1 < iv[i + 1][0] for i in range(len(iv) - 1))
    introns = [(iv[i][1] + 1, iv[i + 1][0] - 1) for i in range(len(iv) - 1)] if ordered else []
    merged = []
    for a, b in iv:
        if merged and a <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged, introns


def junctions(read):
    """(start,end) 1-based inclusive introns with >= MIN_ANCHOR aligned bases on each side."""
    ops = [(int(n), op) for n, op in CIG.findall(read.cigarstring)]
    pos = read.reference_start + 1  # 1-based
    res = []
    for i, (n, op) in enumerate(ops):
        if op == "N":
            # anchors measured up to the neighbouring N operation only
            l2 = 0
            for k, o in reversed(ops[:i]):
                if o == "N":
                    break
                if o in "M=X":
                    l2 += k
            r2 = 0
            for k, o in ops[i + 1:]:
                if o == "N":
                    break
                if o in "M=X":
                    r2 += k
            if l2 >= MIN_ANCHOR and r2 >= MIN_ANCHOR:
                res.append((pos, pos + n - 1))
        if op in "MDN=X":
            pos += n
    return res


def load_loci():
    """Union of the two locus files for tmul/egra/emul, normalised to one schema, keyed on coordinates."""
    res, seen = [], set()
    for L in csv.DictReader(open(loci_f), delimiter="\t"):
        if L["assembly_tag"] not in TAGS:
            continue
        res.append(dict(locus=L["locus"], species_tag=L["assembly_tag"], contig=L["contig"], start=L["start"], end=L["end"],
                        strand=L["strand"], exons=L["exons"], subfamily=L.get("subfamily", ""),
                        subfamily_bestseed=L.get("subfamily_bestseed", ""), existing_model=L.get("existing_model", ""),
                        existing_model_class=L.get("existing_model_class", ""), completeness=L.get("completeness", ""),
                        model_tier=L.get("model_tier", ""), locus_source="family_loci",
                        family_class_r1=L.get("family_class_r1", ""), in_final_OAF_set=L.get("in_final_OAF_set", ""),
                        in_final_oncA_like_set=L.get("in_final_oncA_like_set", ""),
                        named_type_call_r1=L.get("named_type_call_r1", ""),
                        canonical_small_antigen_r1=L.get("canonical_small_antigen_r1", ""),
                        nearest_named_type_r1=L.get("nearest_named_type_r1", ""), architecture_r1=L.get("architecture_r1", "")))
    for L in csv.DictReader(open(add_f), delimiter="\t"):
        if L["tag"] not in TAGS:
            continue
        fc = L.get("family_class", "")
        # round-0 columns (subfamily, existing_model, model_tier) do not exist for these loci: left empty
        res.append(dict(locus=L["locus"], species_tag=L["tag"], contig=L["contig"], start=L["start"], end=L["end"],
                        strand=L["strand"], exons=L["exons"], subfamily="", subfamily_bestseed="", existing_model="",
                        existing_model_class="", completeness=L.get("completeness", ""), model_tier="",
                        locus_source="family_loci_r1_additions", family_class_r1=fc,
                        in_final_OAF_set=str(fc in ("OAF_member", "OAF_oncA_mixed")),
                        in_final_oncA_like_set=str(fc in ("oncA_like", "OAF_oncA_mixed")),
                        named_type_call_r1=L.get("named_type_call", ""),
                        canonical_small_antigen_r1=L.get("canonical_small_antigen", ""),
                        nearest_named_type_r1=L.get("nearest_named_type", ""), architecture_r1=L.get("architecture", "")))
    out_ = []
    for L in res:
        L["locus_key"] = f"{L['species_tag']}:{L['contig']}:{L['start']}-{L['end']}:{L['strand']}"
        if L["locus_key"] in seen:   # same coordinates in both files: counted once (first = family_loci row)
            continue
        seen.add(L["locus_key"]); out_.append(L)
    # loci whose spans overlap another locus of the union (their fragments can be counted at both)
    by = {}
    for L in out_:
        by.setdefault((L["species_tag"], L["contig"]), []).append(L)
    for v in by.values():
        v2 = sorted(v, key=lambda x: int(x["start"]))
        for i, a in enumerate(v2):
            a.setdefault("_ov", [])
            for b in v2[i + 1:]:
                if int(b["start"]) > int(a["end"]):
                    break
                a["_ov"].append(b["locus"]); b.setdefault("_ov", []).append(a["locus"])
    for L in out_:
        L["overlapping_loci"] = ",".join(sorted(set(L.pop("_ov", []))))
    return out_


def main():
    runs = [r for r in csv.DictReader(open(root / "manifests/xspecies_samples.tsv"), delimiter="\t")
            if r["species_tag"] in TAGS]
    loci = load_loci()
    rows, jrows, missing = [], [], []
    for rr in runs:
        run, tag = rr["run"], rr["species_tag"]
        bam_f, mf = H / f"{run}.genome.bam", H / f"{run}.mapped_fragments.tsv"
        if not (H / f"{run}.genome.done").exists() or not bam_f.exists() or not mf.exists():
            missing.append(run); continue
        denom = int(list(csv.DictReader(open(mf), delimiter="\t"))[0]["genome_mapped_fragments"])
        bam = pysam.AlignmentFile(str(bam_f))
        for L in (l for l in loci if l["species_tag"] == tag):
            ex, introns = parse_exons(L["exons"])
            ctg = L["contig"]
            names_all, names_q10, jn = set(), set(), {i: set() for i in introns}
            s0, e0 = min(a for a, _ in ex), max(b for _, b in ex)
            for read in bam.fetch(ctg, s0 - 1, e0):
                if read.is_secondary or read.is_supplementary or read.is_unmapped:
                    continue
                blocks = read.get_blocks()  # 0-based half-open aligned blocks
                if any(bs < b and be > a - 1 for bs, be in blocks for a, b in ex):
                    names_all.add(read.query_name)
                    if read.mapping_quality >= 10:
                        names_q10.add(read.query_name)
                if introns and "N" in read.cigarstring and read.has_tag("NH") and read.get_tag("NH") == 1:
                    for j in junctions(read):
                        if j in jn:
                            jn[j].add(read.query_name)
            newv = {k: L[k] for k in NEW_COLS}
            base = dict(locus=L["locus"], species_tag=tag, run=run, stage=rr["stage"], stage_verified=rr["stage_verified"],
                        n_runs_this_stage=rr["n_runs_this_stage"], contig=ctg, start=L["start"], end=L["end"], strand=L["strand"],
                        subfamily=L["subfamily"], subfamily_bestseed=L["subfamily_bestseed"],
                        existing_model=L["existing_model"], existing_model_class=L["existing_model_class"],
                        completeness=L["completeness"], model_tier=L["model_tier"])
            rows.append(dict(base, input_pairs=10_000_000, genome_mapped_fragments=denom,
                             exon_fragments=len(names_all), exon_fragments_mapq10=len(names_q10),
                             exon_fpm=round(len(names_all) / denom * 1e6, 4) if denom else "",
                             exon_fpm_mapq10=round(len(names_q10) / denom * 1e6, 4) if denom else "",
                             n_introns=len(introns), introns_with_junction_support=sum(1 for v in jn.values() if v),
                             junction_fragments_total=sum(len(v) for v in jn.values()), **newv))
            for k, (a, b) in enumerate(introns, 1):
                jrows.append(dict(locus=L["locus"], species_tag=tag, run=run, stage=rr["stage"], intron=k, contig=ctg,
                                  intron_start=a, intron_end=b, length=b - a + 1, junction_fragments_unique=len(jn[(a, b)]),
                                  locus_key=L["locus_key"], locus_source=L["locus_source"]))
    if missing:
        sys.exit(f"genome-wide BAM missing for runs {missing}: run 04_hisat2_loci.sh first")
    for f, rs in [("locus_counts.tsv", rows), ("locus_junctions.tsv", jrows)]:
        with open(out / f, "w", newline="") as o:
            w = csv.DictWriter(o, fieldnames=list(rs[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(rs)
    print(f"locus_counts: {len(loci)} loci, {len(rows)} locus x run rows; junction rows {len(jrows)}", file=sys.stderr)
    gene_fpm = genome_gene_counts(runs, loci)
    stage_summary(runs, gene_fpm)


# ---------------------------------------------------------------- genome-wide baseline (featureCounts)
def tx2gene(tag):
    t = {}
    for r in csv.DictReader(open(root / f"data/xspecies_expression/ref/{tag}/tx2gene.tsv"), delimiter="\t"):
        t[r["transcript_id"]] = r["gene_id"]
    return t


def write_saf(tag, loci):
    """SAF of every protein-coding gene's exons (WBPS19 GFF3 exons whose transcript is in tx2gene) + the locus exons
    (GeneID 'LOCUS|<locus>'). Rewritten only when the content changes."""
    t2g = tx2gene(tag)
    sp = GFF[tag]
    lines = []
    for l in gzip.open(root / f"data/annotation/raw/wbps/{sp}/{sp}.WBPS19.annotations.gff3.gz", "rt"):
        p = l.split("\t")
        if len(p) > 8 and p[2] == "exon":
            par = [a.split("=", 1)[1] for a in p[8].strip().split(";") if a.startswith("Parent=")]
            for tx in (par[0].split(",") if par else []):
                g = t2g.get(tx.replace("transcript:", ""))
                if g:
                    lines.append(f"{g}\t{p[0]}\t{p[3]}\t{p[4]}\t{p[6]}\n")
    for L in loci:
        if L["species_tag"] == tag:
            for a, b in parse_exons(L["exons"])[0]:
                lines.append(f"LOCUS|{L['locus']}\t{L['contig']}\t{a}\t{b}\t{L['strand']}\n")
    txt = "GeneID\tChr\tStart\tEnd\tStrand\n" + "".join(sorted(set(lines)))
    saf = H / f"featurecounts_{tag}.saf"
    if not saf.exists() or saf.read_text() != txt:
        saf.write_text(txt)
    return saf


def genome_gene_counts(runs, loci):
    """featureCounts per run (cached in data/xspecies_expression/hisat2/<run>.featurecounts.tsv; recomputed when the
    SAF or the BAM is newer). Returns {(tag, run): {feature: fpm}} and writes the locus cross-check table."""
    import pandas as pd
    safs = {t: write_saf(t, loci) for t in TAGS}
    res, xrows = {}, []
    lc = pd.read_csv(out / "locus_counts.tsv", sep="\t", usecols=["locus", "run", "exon_fragments"])
    lc = lc.set_index(["run", "locus"]).exon_fragments
    for rr in runs:
        run, tag = rr["run"], rr["species_tag"]
        bam, fc = H / f"{run}.genome.bam", H / f"{run}.featurecounts.tsv"
        args = ["-F", "SAF", "-p", "--countReadPairs", "-O", "-M", "--primary", "-s", "0", "-T", "1"]
        sig = Path(str(fc) + ".args")   # cache key: the options used
        if (not fc.exists() or not sig.exists() or sig.read_text() != " ".join(args)
                or fc.stat().st_mtime < max(bam.stat().st_mtime, safs[tag].stat().st_mtime)):
            tmp = H / f"{run}.fc_tmp"; tmp.mkdir(exist_ok=True)
            subprocess.run([str(ENVBIN / "featureCounts"), "-a", str(safs[tag])] + args +
                           ["--tmpDir", str(tmp), "-o", str(fc) + ".part", str(bam)],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            Path(str(fc) + ".part").replace(fc); Path(str(fc) + ".part.summary").replace(str(fc) + ".summary")
            sig.write_text(" ".join(args)); tmp.rmdir()
        denom = int(list(csv.DictReader(open(H / f"{run}.mapped_fragments.tsv"), delimiter="\t"))[0]["genome_mapped_fragments"])
        d = pd.read_csv(fc, sep="\t", comment="#", usecols=[0, 6]); d.columns = ["feature", "count"]
        res[(tag, run)] = dict(zip(d.feature, d["count"] / denom * 1e6))
        for f_, c in zip(d.feature, d["count"]):
            if f_.startswith("LOCUS|"):
                xrows.append(dict(species_tag=tag, run=run, locus=f_[6:], featurecounts_fragments=int(c),
                                  pysam_exon_fragments=int(lc.get((run, f_[6:]), -1))))
    x = pd.DataFrame(xrows)
    x["difference"] = x.featurecounts_fragments - x.pysam_exon_fragments
    x.to_csv(out / "locus_featurecounts_crosscheck.tsv", sep="\t", index=False)
    return res


# ---------------------------------------------------------------- stage rule (loci and genes alike)
def call_from_means(m, onc, excl_stages=()):
    """m: stage -> mean FPM over usable runs. DESCRIPTIVE rule: >= 1 FPM; >= 2-fold, pseudocount 1."""
    import numpy as np
    oth = {s: v for s, v in m.items() if s not in onc and s not in excl_stages}
    if not oth:
        return None, None, None, "NA (no non-egg comparator library)"
    o = max(v for s, v in m.items() if s in onc)
    om_s = max(oth, key=oth.get); om = oth[om_s]
    e = float(np.log2((o + 1) / (om + 1)))
    mx = max([o] + list(oth.values()))
    call = ("not_detected" if mx < 1 else "oncosphere_enriched" if (o >= 1 and e >= 1) else
            "oncosphere_detected_not_enriched" if (o >= 1 and e > -1) else f"other_stage_max:{om_s}")
    return o, om, (om_s, e), call


def stage_summary(runs, gene_fpm):
    """locus_stage_summary.tsv: per locus, mean exon_fpm per stage (runs with exclude_from_calls = yes in
    qc_summary.tsv left out), the DESCRIPTIVE rule (>= 1 FPM; >= 2-fold, pseudocount 1), the same rule without the
    egg-containing comparator libraries, and whether any run has a junction-supported intron. Also the genome-wide
    gene baseline (same rule on featureCounts gene FPM) and locus_calls_by_revised_class.tsv."""
    import numpy as np
    import pandas as pd
    lc = pd.read_csv(out / "locus_counts.tsv", sep="\t", dtype={"in_final_OAF_set": str, "in_final_oncA_like_set": str,
                                                                "canonical_small_antigen_r1": str})
    qc_f = out / "qc_summary.tsv"
    excl = set(pd.read_csv(qc_f, sep="\t").query("exclude_from_calls == 'yes'").run) if qc_f.exists() else set()
    onc = {r["stage"] for r in runs if r["is_oncosphere"] == "yes"}
    res = []
    for (tag, locus), d in lc.groupby(["species_tag", "locus"], sort=True):
        du = d[~d.run.isin(excl)]
        m = du.groupby("stage").exon_fpm.mean()
        o = m[[s for s in m.index if s in onc]].max(); oth = m[[s for s in m.index if s not in onc]]
        e = np.log2((o + 1) / (oth.max() + 1))
        call = ("not_detected" if m.max() < 1 else "oncosphere_enriched" if (o >= 1 and e >= 1) else
                "oncosphere_detected_not_enriched" if (o >= 1 and e > -1) else f"other_stage_max:{oth.idxmax()}")
        r0 = d.iloc[0]
        row = dict(species_tag=tag, locus=locus, contig=r0.contig, start=r0.start, end=r0.end, subfamily=r0.subfamily,
                   existing_model=r0.existing_model, completeness=r0.completeness, onc_fpm=round(o, 3), other_max_fpm=round(oth.max(), 3),
                   other_max_stage=oth.idxmax(), log2_onc_enrichment=round(e, 3), locus_call=call,
                   any_junction_support=bool((d.introns_with_junction_support > 0).any()), n_introns=int(r0.n_introns),
                   excluded_runs=",".join(sorted(set(d.run) & excl)), inference="DESCRIPTIVE")
        for s_, v in m.items():
            row[f"mean_exon_fpm__{s_}"] = round(v, 3)
        _, _, oe, c_ne = call_from_means(m.to_dict(), onc, EGG_LIBS.get(tag, set()))
        row.update({k: r0[k] for k in NEW_COLS})
        row["log2_onc_enrichment_excl_egg_libs"] = round(oe[1], 3) if oe else np.nan
        row["locus_call_excl_egg_libs"] = c_ne
        res.append(row)
    ls = pd.DataFrame(res)
    tail = NEW_COLS + ["log2_onc_enrichment_excl_egg_libs", "locus_call_excl_egg_libs"]
    ls = ls[[c for c in ls.columns if c not in tail] + tail]
    ls["subfamily"] = ls.subfamily.fillna("")
    ls.to_csv(out / "locus_stage_summary.tsv", sep="\t", index=False)

    # genome-wide gene baseline, same rule on featureCounts gene FPM
    grows = []
    stage_of = {r["run"]: r["stage"] for r in runs}
    for tag in TAGS:
        rr = [r for (t, r) in gene_fpm if t == tag]
        g = pd.DataFrame({r: gene_fpm[(tag, r)] for r in rr})
        g = g[~g.index.str.startswith("LOCUS|")]
        use = [r for r in rr if r not in excl]
        means = g[use].T.groupby([stage_of[r] for r in use]).mean().T
        for gid, m in means.iterrows():
            md = m.to_dict()
            o, om, oe, c = call_from_means(md, onc)
            _, _, oe2, c2 = call_from_means(md, onc, EGG_LIBS.get(tag, set()))
            grows.append(dict(species_tag=tag, gene_id=gid, onc_fpm=round(o, 3), other_max_fpm=round(om, 3), other_max_stage=oe[0],
                              log2_onc_enrichment=round(oe[1], 3), call=c, call_excl_egg_libs=c2,
                              **{f"mean_fpm__{s}": round(v, 3) for s, v in md.items()}, inference="DESCRIPTIVE"))
    gb = pd.DataFrame(grows)
    gb.to_csv(out / "genome_genes_hisat2_stage_summary.tsv", sep="\t", index=False)
    revised_class_table(ls, gb, runs, excl)


def bucket(c):
    return "other_stage_max" if str(c).startswith("other_stage_max") else str(c)


def revised_class_table(ls, gb, runs, excl):
    """locus_calls_by_revised_class.tsv: loci by call per species and grouping, with the genome-wide gene baseline
    (same measurement and rule) next to each group. DESCRIPTIVE."""
    import pandas as pd
    nps = {}
    for r in runs:
        if r["run"] not in excl:
            nps.setdefault(r["species_tag"], {}).setdefault(r["stage"], 0)
            nps[r["species_tag"]][r["stage"]] += 1
    ls = ls.copy()
    ls["final_OAF"] = ls.in_final_OAF_set.astype(str) == "True"
    ls["named_vs_divergent_r1"] = ls.named_type_call_r1.fillna("").map(
        lambda x: "divergent_unnamed" if x == "divergent_unnamed" else ("no_call" if x == "" else "named_type"))
    ls["round0_subfamily_group"] = ls.subfamily.fillna("").map(lambda x: "divergent" if x == "divergent" else ("named" if x else ""))
    groupings = [("all_loci_union", None, None), ("locus_source", "locus_source", None), ("family_class_r1", "family_class_r1", None),
                 ("final_OAF_loci", None, "final"), ("final_OAF:named_vs_divergent_r1", "named_vs_divergent_r1", "final"),
                 ("final_OAF:named_type_call_r1", "named_type_call_r1", "final"),
                 ("final_OAF:canonical_small_antigen_r1", "canonical_small_antigen_r1", "final"),
                 ("final_OAF:nearest_named_type_r1", "nearest_named_type_r1", "final"),
                 ("round0_family_loci:subfamily_group", "round0_subfamily_group", "round0")]
    rows = []
    for tag in sorted(set(ls.species_tag)):
        x = ls[ls.species_tag == tag]
        g = gb[gb.species_tag == tag]
        gdet = g[g.call != "not_detected"]
        g_frac = (gdet.call == "oncosphere_enriched").mean()
        has_noegg = not str(g.call_excl_egg_libs.iloc[0]).startswith("NA")
        g_frac_ne = (gdet.call_excl_egg_libs == "oncosphere_enriched").mean() if has_noegg else float("nan")
        for gname, col, filt in groupings:
            y = x[x.final_OAF] if filt == "final" else x[x.locus_source == "family_loci"] if filt == "round0" else x
            parts = [("all", y)] if col is None else [(str(k), d) for k, d in y.groupby(y[col].fillna("").astype(str))]
            for val, d in parts:
                if filt == "round0" and val == "":
                    continue
                cb = d.locus_call.map(bucket)
                ndet = int((cb != "not_detected").sum()); nen = int((cb == "oncosphere_enriched").sum())
                fr = nen / ndet if ndet else float("nan")
                r = dict(species_tag=tag, grouping=gname, group=val if val else "(empty)", n_loci=len(d), n_detected=ndet,
                         n_oncosphere_enriched=nen, n_oncosphere_detected_not_enriched=int((cb == "oncosphere_detected_not_enriched").sum()),
                         n_other_stage_max=int((cb == "other_stage_max").sum()), n_not_detected=int((cb == "not_detected").sum()),
                         frac_enriched_of_detected=round(fr, 4) if ndet else "",
                         genome_genes_n_detected=len(gdet), genome_genes_frac_enriched_of_detected=round(g_frac, 4),
                         ratio_to_genome=round(fr / g_frac, 3) if ndet and g_frac else "",
                         n_enriched_excl_egg_libs=(int((d.locus_call_excl_egg_libs == "oncosphere_enriched").sum()) if has_noegg
                                                   else "NA (no non-egg comparator library)"),
                         genome_genes_frac_enriched_excl_egg_libs=round(g_frac_ne, 4) if has_noegg else "",
                         n_loci_with_junction_support=int(d.any_junction_support.astype(str).eq("True").sum()),
                         other_stage_max_detail=";".join(f"{k.split(':', 1)[1]}={v}" for k, v in
                                                         d.locus_call[cb == "other_stage_max"].value_counts().sort_index().items()),
                         n_per_stage=";".join(f"{s}={n}" for s, n in sorted(nps[tag].items())), inference="DESCRIPTIVE")
                rows.append(r)
    pd.DataFrame(rows).to_csv(out / "locus_calls_by_revised_class.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
