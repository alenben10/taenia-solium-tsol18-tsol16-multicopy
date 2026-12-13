#!/usr/bin/env python3
"""Brief A, step 16 (R3-21): how much do gene estimates change when pig + human transcripts are added as targets?

Pairs compared (same reads, same salmon settings):
  full depth, nine cyst-type runs:  data/rnaseq/salmon/<run>            vs data/rnaseq/host_decoy/salmon/<run>
  2 M-pair subsamples, other 24:    data/rnaseq/host_decoy/sub_orig/<run> vs data/rnaseq/host_decoy/sub_host/<run>
  noise floor (same index, re-trimmed, re-run): data/rnaseq/salmon/<VERIFY_RUN> vs host_decoy/salmon_origidx_rerun/<run>
Gene reads = sum of salmon NumReads over the gene's parasite transcripts (tx2gene). Parasite TPM is re-normalised
over parasite transcripts only: TPM = 1e6 * (NumReads/EffLen) / sum over parasite transcripts (NumReads/EffLen).
Outputs:
  results/expression/host_decoy_gene_effect.tsv   one row per gene x run (genes with >= 1 read in either)
  results/expression/host_decoy_gene_summary.tsv  one row per gene: effect across the nine full-depth cyst-type runs
  results/expression/host_decoy_summary.tsv       one row per run: reads by target origin, reads moved off parasite
                                                  mRNA, genes losing > 10 % / > 50 % of their reads (genes with >= 10
                                                  reads), overall, by host-similarity class, and split into genes whose
                                                  transcript resembles Taenia rRNA / mtDNA (>= 100 bp, >= 75 % identity,
                                                  minimap2 -k 13 -w 5; their reads move to the added PARASITE rRNA/mtDNA targets)
                                                  and all other genes (the host effect proper)
Usage: python3 -I 16_host_decoy_compare.py
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import json, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
import sys  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "lib"))
import family_membership as fm  # noqa: E402  (frozen family membership, S3-04)
D = ROOT / "data/rnaseq"; HD = D / "host_decoy"; RES = ROOT / "results/expression"
VERIFY_RUN = "SRR28957005"
MINREADS = 10
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = _ap.env_bin("adhesome-quant")


def rrna_mt_like_genes(t2g):
    """parasite transcripts with an alignment of >= 100 bp at >= 75 % identity to Taenia rRNA / T. solium mtDNA (minimap2 -k 13 -w 5):
    their reads can move to the added parasite rRNA/mtDNA targets, which is NOT a host effect."""
    out = HD / "ref/mrna_vs_rRNA_mtDNA.paf"
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        ref = HD / "ref/taenia_rRNA_mtDNA.fa"
        with open(ref, "w") as f:
            for x in ("Taenia_rRNA.fa", "Tsolium_mtDNA.fa"):
                f.write(open(D / "ref/host" / x).read())
        with open(out, "w") as f:
            subprocess.run([f"{ENVBIN}/minimap2", "-c", "-k", "13", "-w", "5", "-t", "1", str(ref),
                            str(D / "ref/taenia_solium.PRJNA170813.WBPS19.mRNA_transcripts.fa.gz")], stdout=f, stderr=subprocess.DEVNULL, check=True)
    genes = set()
    for l in open(out):
        q = l.split("\t")
        if int(q[10]) >= 100 and int(q[9]) / int(q[10]) >= 0.75:
            genes.add(t2g.get(q[0], q[0]))
    return genes


def load(q):
    t = pd.read_csv(q / "quant.sf", sep="\t")
    meta = json.load(open(q / "aux_info/meta_info.json"))
    return t, meta


def gene_level(t, t2g):
    p = t[t.Name.isin(t2g.index)].copy()
    p["gene_id"] = p.Name.map(t2g)
    rpk = np.where(p.EffectiveLength > 0, p.NumReads / p.EffectiveLength, 0)
    p["tpm_p"] = 1e6 * rpk / rpk.sum()
    g = p.groupby("gene_id").agg(reads=("NumReads", "sum"), tpm=("tpm_p", "sum"))
    return g


def best_hits_by_origin(genes, t2g):
    """for the given genes: best alignment (identity x length) of their transcripts against each added target group."""
    import gzip
    if not genes:
        return pd.DataFrame()
    tx = [t for t, g in t2g.items() if g in set(genes)]
    fa = HD / "ref/losing_transcripts.fa"
    keep, w = set(tx), False
    with gzip.open(D / "ref/taenia_solium.PRJNA170813.WBPS19.mRNA_transcripts.fa.gz", "rt") as fh, open(fa, "w") as o:
        for l in fh:
            if l.startswith(">"):
                w = l[1:].split()[0] in keep
            if w:
                o.write(l)
    H = D / "ref/host"
    groups = {"human": ["Homo_sapiens.GRCh38.cdna.all.fa.gz", "Homo_sapiens.GRCh38.ncrna.fa.gz", "Hsapiens_45S_rDNA_U13369.fa"],
              "pig": ["Sus_scrofa.Sscrofa11.1.cdna.all.fa.gz", "Sus_scrofa.Sscrofa11.1.ncrna.fa.gz"],
              "parasite_rRNA_mtDNA": ["Taenia_rRNA.fa", "Tsolium_mtDNA.fa"]}
    rows = {}
    for grp, files in groups.items():
        out = HD / f"ref/losing_vs_{grp}.paf"
        with open(out, "w") as fo:
            for x in files:   # query = added targets (streamed), target index = the few losing transcripts
                subprocess.run([f"{ENVBIN}/minimap2", "-c", "-k", "13", "-w", "5", "-t", "1", "--secondary=no", str(fa), str(H / x)], stdout=fo, stderr=subprocess.DEVNULL, check=True)
        for l in open(out):
            q = l.split("\t")
            g, alen, ident = t2g.get(q[5], q[5]), int(q[10]), int(q[9]) / max(1, int(q[10]))
            k = (g, grp)
            if k not in rows or alen * ident > rows[k][0] * rows[k][1]:
                rows[k] = (alen, ident, q[0])
    d = {}
    for (g, grp), (alen, ident, hit) in rows.items():
        d.setdefault(g, {})[f"best_hit_{grp}"] = f"{hit}:{alen}bp:{ident:.3f}"
    return pd.DataFrame.from_dict(d, orient="index").reindex(genes)


def main():
    t2g = pd.read_csv(D / "ref/tx2gene.tsv", sep="\t").set_index("transcript_id").gene_id
    origin = pd.read_csv(D / "index/salmon_wbps19_hostdecoy.origin.tsv", sep="\t").set_index("target_id").origin
    man = pd.read_csv(ROOT / "manifests/rnaseq_samples.tsv", sep="\t", dtype=str)
    man = man[man.included == "yes"]
    hs = pd.read_csv(ROOT / "results/orthology/tsol_host_similarity.tsv", sep="\t", usecols=["gene_id", "host_similarity_class"]).set_index("gene_id").host_similarity_class
    master = pd.read_csv(ROOT / "results/integrated/tsol_adhesome_master.tsv", sep="\t", dtype=str)
    adh = set(master.gene_id[master.row_type == "adhesome_gene"])
    _gs = fm.gene_sets("tsol_wbps")   # OAF = OAF_only + mixed; oncA_like = oncA_like_only + mixed (as the tables were)
    oaf, onc = _gs["OAF"], _gs["oncA_like"]
    rmt = rrna_mt_like_genes(t2g)
    pairs = []
    for r in man.itertuples():
        if r.study == "Orrego2024_cysttypes":
            pairs.append((r.run, r.study, r.stage_group, "full_depth", D / "salmon" / r.run, HD / "salmon" / r.run))
        else:
            pairs.append((r.run, r.study, r.stage_group, "subsample_2M_pairs", HD / "sub_orig" / r.run, HD / "sub_host" / r.run))
    pairs.append((VERIFY_RUN, "Orrego2024_cysttypes", "racemose_cyst_bladderwall", "noise_floor_same_index_rerun", D / "salmon" / VERIFY_RUN,
                  HD / "salmon_origidx_rerun" / VERIFY_RUN))
    eff, summ = [], []
    for run, study, sg, kind, qo, qh in pairs:
        if not ((qo / "quant.sf").exists() and (qh / "quant.sf").exists() and (qh / ".done").exists()):
            print("missing", run, kind); continue
        to, mo = load(qo); th, mh = load(qh)
        go, gh = gene_level(to, t2g), gene_level(th, t2g)
        g = go.join(gh, lsuffix="_orig", rsuffix="_host", how="outer").fillna(0)
        g = g[(g.reads_orig > 0) | (g.reads_host > 0)]
        g["read_ratio_host_over_orig"] = np.where(g.reads_orig > 0, g.reads_host / g.reads_orig, np.nan)
        g["tpm_log2_ratio"] = np.log2((g.tpm_host + 0.5) / (g.tpm_orig + 0.5))
        g["frac_reads_lost"] = np.where(g.reads_orig > 0, 1 - g.reads_host / g.reads_orig, np.nan)
        g = g.reset_index().assign(run=run, study=study, stage_group=sg, comparison=kind)
        g["host_similarity_class"] = g.gene_id.map(hs).fillna("not_in_table")
        g["rRNA_mtDNA_like_transcript"] = g.gene_id.isin(rmt)
        eff.append(g)
        # reads by origin (host-augmented index)
        th["origin"] = th.Name.map(origin).fillna("unknown")
        by = th.groupby("origin").NumReads.sum()
        e = g[g.reads_orig >= MINREADS]
        s = dict(run=run, study=study, stage_group=sg, comparison=kind, fragments_processed=mh["num_processed"],
                 mapping_rate_orig=round(mo["percent_mapped"], 3), mapping_rate_host_index=round(mh["percent_mapped"], 3),
                 parasite_mRNA_reads_orig=round(to.NumReads.sum(), 1), parasite_mRNA_reads_host_index=round(by.get("parasite_mRNA", 0), 1),
                 reads_moved_off_parasite_mRNA=round(to.NumReads.sum() - by.get("parasite_mRNA", 0), 1),
                 pct_parasite_reads_moved=round(100 * (to.NumReads.sum() - by.get("parasite_mRNA", 0)) / max(1, to.NumReads.sum()), 3))
        for o in ("pig", "human", "human_rDNA", "parasite_rRNA", "parasite_mtDNA"):
            s[f"reads_to_{o}"] = round(by.get(o, 0), 1)
        s["genes_ge10_reads_orig"] = len(e)
        s["genes_losing_gt10pct"] = int((e.frac_reads_lost > 0.10).sum()); s["genes_losing_gt50pct"] = int((e.frac_reads_lost > 0.50).sum())
        s["genes_gaining_gt10pct"] = int((e.frac_reads_lost < -0.10).sum())
        eh = e[~e.rRNA_mtDNA_like_transcript]
        s["genes_losing_gt10pct_rRNA_mtDNA_like"] = int(((e.frac_reads_lost > 0.10) & e.rRNA_mtDNA_like_transcript).sum())
        s["genes_losing_gt10pct_not_rRNA_mtDNA_like"] = int((eh.frac_reads_lost > 0.10).sum())
        s["genes_losing_gt50pct_not_rRNA_mtDNA_like"] = int((eh.frac_reads_lost > 0.50).sum())
        s["genes_losing_gt10pct_not_rRNA_mtDNA_like_list"] = ";".join(f"{a}:{b:.0f}->{c:.0f}" for a, b, c in
                                                                     eh[eh.frac_reads_lost > 0.10].sort_values("frac_reads_lost", ascending=False)[["gene_id", "reads_orig", "reads_host"]].values)
        for c in ("high_identity_full_length", "moderate", "remote_domain_level", "no_detectable_host_homologue"):
            ec = e[e.host_similarity_class == c]
            s[f"losing_gt10pct__{c}"] = f"{int((ec.frac_reads_lost > 0.10).sum())}/{len(ec)}"
            s[f"losing_gt50pct__{c}"] = f"{int((ec.frac_reads_lost > 0.50).sum())}/{len(ec)}"
        for nm, st in (("adhesome", adh), ("OAF", oaf), ("oncA_like", onc)):
            ec = e[e.gene_id.isin(st)]
            s[f"{nm}_losing_gt10pct"] = ";".join(f"{a}({b:.0%})" for a, b in zip(ec.gene_id, ec.frac_reads_lost) if b > 0.10)
        top = e.sort_values("frac_reads_lost", ascending=False).head(10)
        s["top10_losing_genes"] = ";".join(f"{a}:{b:.0f}->{c:.0f}" for a, b, c in zip(top.gene_id, top.reads_orig, top.reads_host))
        summ.append(s)
    E_ = pd.concat(eff)
    cols = ["run", "study", "stage_group", "comparison", "gene_id", "host_similarity_class", "rRNA_mtDNA_like_transcript", "reads_orig", "reads_host", "read_ratio_host_over_orig",
            "frac_reads_lost", "tpm_orig", "tpm_host", "tpm_log2_ratio"]
    E_ = E_[cols]
    for c in ("reads_orig", "reads_host", "tpm_orig", "tpm_host"):
        E_[c] = E_[c].round(3)
    for c in ("read_ratio_host_over_orig", "frac_reads_lost", "tpm_log2_ratio"):
        E_[c] = E_[c].round(4)
    E_.to_csv(RES / "host_decoy_gene_effect.tsv", sep="\t", index=False)
    S_ = pd.DataFrame(summ); S_.to_csv(RES / "host_decoy_summary.tsv", sep="\t", index=False)
    f = E_[E_.comparison == "full_depth"]
    gsum = f.groupby("gene_id").agg(host_similarity_class=("host_similarity_class", "first"),
                                    rRNA_mtDNA_like_transcript=("rRNA_mtDNA_like_transcript", "first"), runs=("run", "nunique"),
                                    reads_orig_total=("reads_orig", "sum"), reads_host_total=("reads_host", "sum"),
                                    max_frac_reads_lost=("frac_reads_lost", "max"), median_abs_tpm_log2_ratio=("tpm_log2_ratio", lambda v: float(np.median(np.abs(v)))))
    r1 = f[f.run == VERIFY_RUN].set_index("gene_id")
    gsum["frac_reads_lost_racemose_r1"] = r1.frac_reads_lost.reindex(gsum.index)
    gsum["frac_reads_lost_total"] = (1 - gsum.reads_host_total / gsum.reads_orig_total).round(4)
    gsum["in_adhesome_356"] = gsum.index.isin(adh); gsum["OAF_gene"] = gsum.index.isin(oaf); gsum["oncA_like_gene"] = gsum.index.isin(onc)
    # where can the reads of the losing genes go? best minimap2 hit of each such transcript in each added target group
    lost = sorted(set(f.gene_id[(f.reads_orig >= MINREADS) & (f.frac_reads_lost > 0.10)]))
    gsum = gsum.join(best_hits_by_origin(lost, t2g), how="left")
    gsum.round(4).reset_index().to_csv(RES / "host_decoy_gene_summary.tsv", sep="\t", index=False)
    print(S_[["run", "comparison", "pct_parasite_reads_moved", "reads_to_human", "reads_to_pig", "genes_ge10_reads_orig", "genes_losing_gt10pct", "genes_losing_gt50pct"]].to_string())


if __name__ == "__main__":
    main()
