#!/usr/bin/env python3
"""Brief B, step 24: collect pass-1 alignment statistics and the genome-wide junction tables.

Inputs: data/rnaseq/hisat2/pass1/<run>.{summary.txt,cmd.txt,done}, data/rnaseq/hisat2/junctions/<label>.*,
        the two existing full-depth egg BAMs' summaries (data/antigen_family/rnaseq/<run>.tsol_wbps.hisat2.txt),
        manifests/rnaseq_samples.tsv.
Outputs:
  manifests/rnaseq_hisat2_runs.tsv                       one row per aligned library (35 = 33 x 10 M + 2 egg full)
  results/expression/splice_evidence/libraries.tsv       library -> run, study, stage_group, depth, n per group
  results/expression/splice_evidence/junctions_genomewide.tsv.gz   long table, all libraries (pass 1)
Usage: python3 -I 24_collect_pass1.py [REPO_ROOT]
"""
import os  # added by rewrite_abs_paths.py (path resolution, R3-02)
import gzip, io, re, subprocess, sys
from pathlib import Path
import pandas as pd

ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))  # workflow/lib
import adhesome_paths as _ap  # noqa: E402  (conda prefix + env name from config/paths.yml, S3-23)
ENVBIN = _ap.env_bin("adhesome-quant")
P1 = ROOT / "data/rnaseq/hisat2/pass1"; J = ROOT / "data/rnaseq/hisat2/junctions"
AFR = ROOT / "data/antigen_family/rnaseq"
OUT = ROOT / "results/expression/splice_evidence"; OUT.mkdir(parents=True, exist_ok=True)
NPAIRS = 10_000_000


def summary(p):
    t = Path(p).read_text()
    g = lambda pat: int(re.search(pat, t).group(1))
    d = dict(pairs_in=g(r"Total pairs: (\d+)"),
             pairs_aligned_0_times=g(r"Aligned concordantly or discordantly 0 time: (\d+)"),
             pairs_concordant_1=g(r"Aligned concordantly 1 time: (\d+)"),
             pairs_concordant_gt1=g(r"Aligned concordantly >1 times: (\d+)"),
             pairs_discordant_1=g(r"Aligned discordantly 1 time: (\d+)"),
             mates_of_unaligned_pairs=g(r"Total unpaired reads: (\d+)"),
             mates_aligned_1=g(r"\n\s+Aligned 1 time: (\d+)"),
             mates_aligned_gt1=g(r"\n\s+Aligned >1 times: (\d+)"),
             overall_alignment_rate_pct=float(re.search(r"Overall alignment rate: ([\d.]+)%", t).group(1)))
    return d


def ver(tool):
    return subprocess.run([f"{ENVBIN}/{tool}", "--version"], capture_output=True, text=True).stdout.split("\n")[0]


def main():
    S = pd.read_csv(ROOT / "manifests/rnaseq_samples.tsv", sep="\t"); S = S[S.included == "yes"].set_index("run")
    hv, sv = ver("hisat2").split()[-1], ver("samtools").split()[-1]
    rows = []
    for run, s in S.iterrows():
        lab = run
        if not ((P1 / f"{run}.done").exists() and (J / f"{run}.done").exists()):
            rows.append(dict(library=lab, run=run, status="pending")); continue
        d = summary(P1 / f"{run}.summary.txt")
        rows.append(dict(library=lab, run=run, status="ok", depth="first_10M_pairs",
                         input_rule="hisat2 -u 10000000 on raw gzipped FASTQ = first 10,000,000 records "
                                    "(first 40,000,000 lines) of each mate",
                         aligner=f"hisat2 {hv}", sorter=f"samtools {sv}",
                         index="data/antigen_family/rnaseq/idx/tsol_wbps (built by hisat2-build 2.2.1; genome == WBPS19)",
                         strandness=("RF" if s.salmon_libtype == "ISR" else "unstranded"),
                         command=(P1 / f"{run}.cmd.txt").read_text().strip().replace(str(ROOT) + "/", ""),
                         bam=f"data/rnaseq/hisat2/pass1/{run}.bam", **d))
    for run in ("SRR14668032", "SRR14668033"):
        d = summary(AFR / f"{run}.tsol_wbps.hisat2.txt")
        rows.append(dict(library=f"{run}_full", run=run, status=("ok" if (J / f"{run}_full.done").exists() else "pending"),
                         depth="full_depth_existing_bam",
                         input_rule="all pairs (existing BAM of workflow/10_antigen_family/07_rnaseq_align.sh, read-only)",
                         aligner="hisat2 2.2.1 (adhesome-antigen env)", sorter="samtools (adhesome-antigen env)",
                         index="data/antigen_family/rnaseq/idx/tsol_wbps", strandness="unstranded",
                         command=("hisat2 -p 4 -x data/antigen_family/rnaseq/idx/tsol_wbps -1 <run>_1.fastq.gz -2 "
                                  "<run>_2.fastq.gz --no-unal --max-intronlen 20000 --new-summary | samtools sort "
                                  "(workflow/10_antigen_family/07_rnaseq_align.sh); no --novel-splicesite-outfile"),
                         bam=f"data/antigen_family/rnaseq/{run}.tsol_wbps.bam", **d))
    M = pd.DataFrame(rows)
    # threads each library ran with (fix-back B): from the recorded command (20_hisat2_pass1.sh chose -p 1 or -p 2 by
    # free CPU slots; the existing full-depth egg BAMs were made with -p 4); see 29b_check_thread_determinism.sh
    M["hisat2_threads"] = [int(re.search(r"hisat2 -p (\d+)", c).group(1)) if isinstance(c, str) and re.search(r"hisat2 -p (\d+)", c)
                           else pd.NA for c in M.get("command", pd.Series([None] * len(M)))]
    fs = []
    for lab in M.library:
        p = J / f"{lab}.fragstats.tsv"
        if p.exists():
            fs.append(pd.read_csv(p, sep="\t").drop(columns=["bam"]))
    if fs:
        M = M.merge(pd.concat(fs), on="library", how="left")
    meta = S[["study", "stage_group", "condition", "replicate", "salmon_libtype"]].reset_index()
    M = M.merge(meta, on="run", how="left")
    is10 = (M.depth == "first_10M_pairs") & (M.status == "ok")
    M["input_check"] = ""
    M.loc[is10, "input_check"] = [("ok" if (a == NPAIRS and (pd.isna(b) or b <= NPAIRS)) else f"FAIL pairs_in={a} max_spot={b}")
                                  for a, b in zip(M.loc[is10, "pairs_in"], M.loc[is10].get("max_spot_number", pd.Series(dtype=float)))]
    M["pairs_concordant_unique_pct"] = (100 * M.pairs_concordant_1 / M.pairs_in).round(2)
    if "primary_mapped_fragments" in M:
        M["fragments_mapped_pct_of_pairs_in"] = (100 * M.primary_mapped_fragments / M.pairs_in).round(2)
        M["fragments_unique_pct_of_pairs_in"] = (100 * M.primary_mapped_fragments_unique / M.pairs_in).round(2)
    first = ["library", "run", "study", "stage_group", "condition", "replicate", "salmon_libtype", "strandness", "depth",
             "status", "input_check", "pairs_in", "overall_alignment_rate_pct", "primary_mapped_fragments",
             "primary_mapped_fragments_unique"]
    # hisat2_threads is appended as the last column (existing column order unchanged)
    M = M[[c for c in M.columns if c != "hisat2_threads"] + ["hisat2_threads"]]
    M = M[[c for c in first if c in M] + [c for c in M.columns if c not in first]]
    M.to_csv(ROOT / "manifests/rnaseq_hisat2_runs.tsv", sep="\t", index=False)
    L = M[["library", "run", "study", "stage_group", "condition", "replicate", "salmon_libtype", "strandness", "depth",
           "status"] + [c for c in ("primary_mapped_fragments", "primary_mapped_fragments_unique") if c in M]].copy()
    L["n_libraries_in_stage_group_10M"] = L.stage_group.map(L[L.depth == "first_10M_pairs"].stage_group.value_counts())
    L.to_csv(OUT / "libraries.tsv", sep="\t", index=False)
    # genome-wide junctions, long
    n = 0
    with gzip.GzipFile(OUT / "junctions_genomewide.tsv.gz.tmp", "wb", mtime=0) as gzout, \
            io.TextIOWrapper(gzout, encoding="utf-8", newline="") as out:   # mtime=0: reproducible bytes
        hdr = False
        for lab in M.library:
            p = J / f"{lab}.junctions.tsv.gz"
            if not (J / f"{lab}.done").exists():
                continue
            with gzip.open(p, "rt") as f:
                h = f.readline()
                if not hdr:
                    out.write(h); hdr = True
                for l in f:
                    out.write(l); n += 1
    (OUT / "junctions_genomewide.tsv.gz.tmp").rename(OUT / "junctions_genomewide.tsv.gz")
    print(M[["library", "stage_group", "status", "input_check", "pairs_in", "overall_alignment_rate_pct"]
            + [c for c in ("primary_mapped_fragments_unique", "junctions") if c in M]].to_string())
    print(f"junction rows written: {n}")


if __name__ == "__main__":
    main()
