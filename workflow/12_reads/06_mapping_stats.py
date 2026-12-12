#!/usr/bin/env python3
"""06_mapping_stats.py <run> [<run> ...]  -- per-run mapping statistics -> results/read_based/mapping_stats.tsv

Run with the adhesome-reads python (-I). Single-threaded apart from one mosdepth process (default threads).
For each run with data/reads/bam/<run>.done:
  * mosdepth (default flags: excludes unmapped/secondary/QC-fail/duplicate reads, -Q 0 = all MAPQ; mate overlap
    counted once) -> data/reads/bam/stats/<run>.mosdepth.*  (-n: no per-base output)
  * nuclear depth = all WBPS contigs except the mitochondrial contigs listed in data/reads/ref/reference_notes.tsv;
    mean = sum(bases)/sum(length) from mosdepth summary; median from the length-weighted per-contig
    mosdepth global distributions
  * MAPQ0 / MAPQ<20 among mapped primary reads: MAPQ histogram of `samtools view -F 0x904` (written to
    data/reads/bam/stats/<run>.mapq_hist.tsv)
  * insert size median / MAD: samtools stats IS histogram (all pair orientations), and the fraction of pairs
    in inward (FR) / outward (RF) orientation
Rows of other runs already in the table are kept (table is rewritten in a fixed run order).
"""
import csv, json, os, subprocess, sys, gzip
import importlib.util
from collections import Counter

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
D = os.path.join(REPO, "data/reads")
ST = os.path.join(D, "bam/stats")
OUT = os.path.join(REPO, "results/read_based/mapping_stats.tsv")
_es = importlib.util.spec_from_file_location("_env", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_env.py"))
_env = importlib.util.module_from_spec(_es)
_es.loader.exec_module(_env)  # ENVBIN; override: ADHESOME_READS_BIN
ENVB = _env.ENVBIN
ORDER = ["SRR14668031", "SRR524725", "SRR646564", "SRR650708", "SRR644531", "SRR522868", "SRR522869", "SRR522870"]


def mito_contigs():
    m = set()
    with open(os.path.join(D, "ref/reference_notes.tsv")) as fh:
        for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
            if r["role"] in ("mito_contig_wbps", "mito_appended"):
                m.add(r["contig"])
    return m


def weighted_median(hist):
    tot = sum(hist.values()); acc = 0
    for k in sorted(hist):
        acc += hist[k]
        if acc >= tot / 2:
            return k
    return float("nan")


def mad(hist, med):
    dev = Counter()
    for k, v in hist.items():
        dev[abs(k - med)] += v
    return weighted_median(dev)


def run_stats(run):
    bam = os.path.join(D, "bam", f"{run}.bam")
    pre = os.path.join(ST, f"{run}.mosdepth")
    if not os.path.exists(pre + ".mosdepth.summary.txt"):
        subprocess.run(["nice", "-n", "10", f"{ENVB}/mosdepth", "-n", pre, bam], check=True)
    mh = os.path.join(ST, f"{run}.mapq_hist.tsv")
    if not os.path.exists(mh):
        p = subprocess.Popen(f"nice -n 10 {ENVB}/samtools view -F 0x904 {bam} | cut -f5", shell=True,
                             stdout=subprocess.PIPE, text=True)
        c = Counter()
        for line in p.stdout:
            c[int(line)] += 1
        p.wait()
        with open(mh, "w") as fh:
            fh.write("mapq\tn_primary_mapped_reads\n")
            for k in sorted(c):
                fh.write(f"{k}\t{c[k]}\n")
    mapq = Counter()
    for r in csv.DictReader(open(mh), delimiter="\t"):
        mapq[int(r["mapq"])] = int(r["n_primary_mapped_reads"])
    nmapped = sum(mapq.values())

    fp = json.load(open(os.path.join(D, "fastp", f"{run}.fastp.json")))
    paired = "paired" in fp["summary"]["sequencing"]
    k = 2 if paired else 1
    bf, af = fp["summary"]["before_filtering"], fp["summary"]["after_filtering"]

    fs = {}
    for line in open(os.path.join(ST, f"{run}.flagstat.tsv")):
        a, b, key = line.rstrip("\n").split("\t")[:3]
        fs[key] = (a, b)
    primary = int(fs["primary"][0])
    prim_mapped = int(fs["primary mapped"][0])
    prim_dup = int(fs["primary duplicates"][0])
    proper = int(fs["properly paired"][0]) if paired else 0
    paired_seq = int(fs["paired in sequencing"][0]) if paired else 0

    sn = {}; ins = Counter(); inward = outward = other = 0
    for line in open(os.path.join(ST, f"{run}.stats.txt")):
        if line.startswith("SN\t"):
            f = line.rstrip("\n").split("\t"); sn[f[1].rstrip(":")] = f[2]
        elif line.startswith("IS\t"):
            f = line.split("\t")
            size, tot = int(f[1]), int(f[2]); ins[size] += tot
            inward += int(f[3]); outward += int(f[4]); other += int(f[5])
    med = weighted_median(ins) if ins else float("nan")
    imad = mad(ins, med) if ins else float("nan")

    mito = mito_contigs()
    summ = {}
    for r in csv.DictReader(open(pre + ".mosdepth.summary.txt"), delimiter="\t"):
        summ[r["chrom"]] = r
    nuc_len = sum(int(r["length"]) for c, r in summ.items() if c not in mito and c != "total")
    nuc_bases = sum(float(r["bases"]) for c, r in summ.items() if c not in mito and c != "total")
    wbps_mito = [c for c in mito if c != "NC_004022.1"]
    mt_len = sum(int(summ[c]["length"]) for c in wbps_mito)
    mt_bases = sum(float(summ[c]["bases"]) for c in wbps_mito)
    nc = summ.get("NC_004022.1")
    # nuclear median from per-contig cumulative distributions (proportion of bases >= depth)
    cum = {}
    with open(pre + ".mosdepth.global.dist.txt") as fh:
        for line in fh:
            c, dpt, prop = line.split("\t")
            if c == "total" or c in mito:
                continue
            cum.setdefault(c, {})[int(dpt)] = float(prop)
    ge = Counter()
    for c, d in cum.items():
        L = int(summ[c]["length"])
        for dpt, prop in d.items():
            ge[dpt] += prop * L
    nuc_median = 0
    for dpt in sorted(ge):
        if ge[dpt] >= nuc_len / 2:
            nuc_median = dpt
    frac_ge = {x: ge.get(x, 0) / nuc_len for x in (1, 5, 10)}

    def pct(a, b):
        return f"{100.0 * a / b:.3f}" if b else "NA"
    return dict(
        run=run, layout="PE" if paired else "SE",
        raw_pairs=bf["total_reads"] // k, raw_bases=bf["total_bases"],
        pairs_after_fastp=af["total_reads"] // k, bases_after_fastp=af["total_bases"],
        pct_pairs_retained=pct(af["total_reads"], bf["total_reads"]),
        mean_read_len_after_trim=f"{(af['read1_mean_length'] + af.get('read2_mean_length', af['read1_mean_length'])) / 2:.1f}",
        reads_in_bam_primary=primary,
        pct_mapped=pct(prim_mapped, primary),
        pct_properly_paired=pct(proper, paired_seq) if paired else "NA",
        pct_duplicates=pct(prim_dup, prim_mapped),
        pct_mapq0=pct(mapq.get(0, 0), nmapped),
        pct_mapq_lt20=pct(sum(v for q, v in mapq.items() if q < 20), nmapped),
        insert_median=med if paired else "NA", insert_mad=imad if paired else "NA",
        pct_pairs_inward_FR=pct(inward, inward + outward + other) if paired else "NA",
        pct_pairs_outward_RF=pct(outward, inward + outward + other) if paired else "NA",
        nuclear_mean_depth=f"{nuc_bases / nuc_len:.2f}", nuclear_median_depth=nuc_median,
        nuclear_frac_ge1x=f"{frac_ge[1]:.4f}", nuclear_frac_ge5x=f"{frac_ge[5]:.4f}", nuclear_frac_ge10x=f"{frac_ge[10]:.4f}",
        mito_wbps_contigs_mean_depth=f"{mt_bases / mt_len:.1f}" if mt_len else "NA",
        mito_NC_004022_mean_depth=nc["mean"] if nc else "NA",
        bases_mapped_cigar=sn.get("bases mapped (cigar)", ""),
        error_rate_samtools=sn.get("error rate", ""),
        depth_definition="mosdepth default: excludes unmapped, secondary, QC-fail and duplicate reads; all MAPQ; nuclear = WBPS contigs minus mito contigs",
    )


def main():
    rows = {}
    if os.path.exists(OUT):
        for r in csv.DictReader(open(OUT), delimiter="\t"):
            rows[r["run"]] = r
    for run in sys.argv[1:]:
        if not os.path.exists(os.path.join(D, "bam", f"{run}.done")):
            print(f"{run}: no .done marker, skipped"); continue
        rows[run] = run_stats(run)
        print(json.dumps(rows[run]))
    if not rows:
        return
    keys = list(next(iter(rows.values())).keys())
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows.values(), key=lambda r: ORDER.index(r["run"]) if r["run"] in ORDER else 99):
            w.writerow(r)


if __name__ == "__main__":
    main()
